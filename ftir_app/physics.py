"""Zero-dependency pure-Python physical spectroscopy engine for EZFTIR v0.4.4.

Implements first-principles optical and chemometric utilities using Python 3.9+ stdlib only:
  1. compute_phase_simplex: Universal bounded 3-axis vibrational phase simplex
     (Phi_L/C, Phi_cond, Phi_C=O) in [0, 1]^3 with biochar NaN/None domain guards.
  2. compute_loi_star: Lignin-decontaminated crystallinity index LOI* alongside classic LOI
     and TCI, with automatic inversion warning and baseline/S-G sensitivity transparency.
  3. inverse_fresnel_kk_atr: Fast radix-2 FFT Hilbert transform + iterative unpolarized
     diamond Fresnel-Kramers-Kronig ATR-to-transmission preview (corrects anomalous
     dispersion peak shifts while explicitly documenting rough-solid ratio limits).
  4. infer_optical_modality_hint: Heuristic optical-mode detector (ATR vs. KBr) from
     O-H peak shift, C-O fingerprint dispersion, and diamond 2-phonon window.
  5. detect_dark_matter_bands: High-information, low-modality-error diagnostic bands
     (BIO06/58/07/62/70) paired with high-distortion "zombie" band cautions (BIO41/24).
  6. audit_ftir_peak_table: Instant pre-review FTIR assignment table linter flagging
     CO2/diamond artifacts, physical impossibilities, softwood-syringyl errors, and
     rounding heaping.
"""

import cmath
import csv
import io
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Basic spectral helpers (pure stdlib)
# ---------------------------------------------------------------------------


def _percentile_sorted(vals_sorted: Sequence[float], q: float) -> float:
    n = len(vals_sorted)
    if n == 0:
        return 0.0
    if n == 1:
        return float(vals_sorted[0])
    pos = max(0.0, min(1.0, q)) * (n - 1)
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return vals_sorted[lo] + frac * (vals_sorted[hi] - vals_sorted[lo])


def _despike_isolated_outliers(ys: List[float]) -> Tuple[List[float], int]:
    """Replace isolated 1-point cosmic-ray impulses without altering real spectral bands."""
    n = len(ys)
    if n < 20:
        return ys, 0
    s = sorted(ys)
    robust_span = _percentile_sorted(s, 0.98) - _percentile_sorted(s, 0.02)
    thresh = max(1.5, 4.0 * robust_span)
    out = list(ys)
    replaced = 0
    for i in range(1, n - 1):
        dl = ys[i] - ys[i - 1]
        dr = ys[i] - ys[i + 1]
        if dl * dr > 0.0 and min(abs(dl), abs(dr)) > thresh:
            out[i] = 0.5 * (ys[i - 1] + ys[i + 1])
            replaced += 1
    return out, replaced


def to_absorbance_asc(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Tuple[List[float], List[float]]:
    """Return sorted ascending (wavenumber_cm1, absorbance_like) lists with finite, valid points only.

    Non-positive transmittance points (%T <= 0 or T <= 0) are omitted rather than silently
    clamped to A = 4.0, matching the 'never silently clamped' Beer-Lambert contract.
    """
    pairs: List[Tuple[float, float]] = []
    for p in points:
        if len(p) < 2:
            continue
        x = float(p[0])
        y = float(p[1])
        if not (math.isfinite(x) and math.isfinite(y)):
            continue
        pairs.append((x, y))
    pairs.sort(key=lambda t: t[0])
    xs: List[float] = []
    ys: List[float] = []
    ym = (y_mode or "absorbance").strip().lower()
    refl_scale = 100.0 if (ym == "reflectance" and pairs and max(y for _, y in pairs) > 1.5) else 1.0
    for x, y in pairs:
        if ym == "transmittance_pct":
            if y <= 0.0:
                continue
            a = -math.log10(y / 100.0)
        elif ym == "transmittance_frac":
            if y <= 0.0:
                continue
            a = -math.log10(y)
        elif ym == "reflectance":
            if y <= 0.0:
                continue
            r = min(0.9999, y / refl_scale)
            a = ((1.0 - r) ** 2) / (2.0 * r)
        else:
            a = y
        if math.isfinite(a):
            xs.append(x)
            ys.append(a)
    if len(ys) >= 20:
        ys, _ = _despike_isolated_outliers(ys)
    return xs, ys


def _robust_fp_span(
    xs: Sequence[float],
    ys: Sequence[float],
    wn_lo: float = 700.0,
    wn_hi: float = 1800.0,
) -> float:
    """Return outlier-resistant fingerprint amplitude span (p99.5 - p0.5 with fallback)."""
    fp_y = [y for x, y in zip(xs, ys) if wn_lo <= x <= wn_hi]
    if len(fp_y) < 5:
        fp_y = list(ys)
    if len(fp_y) < 2:
        return 0.0
    s = sorted(fp_y)
    if len(s) >= 40:
        span = _percentile_sorted(s, 0.995) - _percentile_sorted(s, 0.005)
        if span > 1e-12:
            return span
    return s[-1] - s[0]


def _savgol_quad_weights(m: int) -> List[float]:
    """Exact closed-form quadratic Savitzky-Golay smoothing weights for window 2m+1."""
    denom = float((2 * m - 1) * (2 * m + 1) * (2 * m + 3))
    c0 = 3 * m * m + 3 * m - 1
    return [3.0 * (c0 - 5 * k * k) / denom for k in range(-m, m + 1)]


def _smooth_if_noisy(
    xs: Sequence[float],
    ys: Sequence[float],
    target_width_cm1: float = 18.0,
) -> Tuple[List[float], float, float, float, bool]:
    """Apply quadratic Savitzky-Golay smoothing ONLY when high-frequency noise exceeds 0.2% of fp_span.

    Clean spectra (SNR >= 500) pass through untouched (0.0 numerical bias).
    Returns (ys_eval, fp_span, q_step, sigma_eff, smoothed).
    """
    fp_span, q_step, sigma_hf = _estimate_quant_noise_fp(xs, ys, 700.0, 1800.0)
    n = len(xs)
    if n < 15 or fp_span <= 1e-12 or sigma_hf <= 0.002 * fp_span:
        return list(ys), fp_span, q_step, sigma_hf, False

    steps = sorted(xs[i + 1] - xs[i] for i in range(n - 1) if xs[i + 1] > xs[i])
    dx = steps[len(steps) // 2] if steps else 2.0
    m = max(2, min(10, int(round((0.5 * target_width_cm1) / max(0.25, dx)))))
    if 2 * m + 1 > n:
        m = max(2, (n - 1) // 2)
    weights = _savgol_quad_weights(m)
    out = [0.0] * n
    for i in range(n):
        acc = 0.0
        for k, w in enumerate(weights, -m):
            j = i + k
            if j < 0:
                j = -j
            elif j >= n:
                j = 2 * n - 2 - j
            j = max(0, min(n - 1, j))
            acc += w * ys[j]
        out[i] = acc
    noise_gain = math.sqrt(sum(w * w for w in weights))
    sigma_eff = sigma_hf * noise_gain
    fp_span_s = _robust_fp_span(xs, out, 700.0, 1800.0)
    return out, (fp_span_s if fp_span_s > 1e-12 else fp_span), q_step, sigma_eff, True


def _interp_asc(xs: Sequence[float], ys: Sequence[float], xq: float) -> Optional[float]:
    n = len(xs)
    if n < 2 or xq < xs[0] or xq > xs[-1]:
        return None
    lo = 0
    hi = n - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= xq:
            lo = mid
        else:
            hi = mid
    dx = xs[hi] - xs[lo]
    if dx <= 0.0:
        return ys[lo]
    t = (xq - xs[lo]) / dx
    return ys[lo] + t * (ys[hi] - ys[lo])


def _local_peak_height(
    xs: Sequence[float],
    ys: Sequence[float],
    w_lo: float,
    w_hi: float,
    b_lo: float,
    b_hi: float,
) -> Tuple[Optional[float], Optional[float]]:
    """Return (peak_height_above_local_linear_baseline, peak_wn) inside [w_lo, w_hi]."""
    y_bl = _interp_asc(xs, ys, b_lo)
    y_bh = _interp_asc(xs, ys, b_hi)
    if y_bl is None or y_bh is None or b_hi <= b_lo:
        return None, None
    best_h: Optional[float] = None
    best_x: Optional[float] = None
    slope = (y_bh - y_bl) / (b_hi - b_lo)
    for x, y in zip(xs, ys):
        if x < w_lo:
            continue
        if x > w_hi:
            break
        base = y_bl + slope * (x - b_lo)
        h = y - base
        if best_h is None or h > best_h:
            best_h = h
            best_x = x
    if best_h is None:
        return None, None
    return max(0.0, best_h), best_x


def _local_peak_height_interior(
    xs: Sequence[float],
    ys: Sequence[float],
    w_lo: float,
    w_hi: float,
    b_lo: float,
    b_hi: float,
) -> Tuple[Optional[float], Optional[float], bool]:
    """Return (height, peak_wn, is_interior) above linear chord [b_lo, b_hi].

    is_interior is True iff the maximum inside [w_lo, w_hi] rises strictly above both
    window boundary values (rejecting monotonic skirts of neighboring strong bands).
    """
    y_bl = _interp_asc(xs, ys, b_lo)
    y_bh = _interp_asc(xs, ys, b_hi)
    if y_bl is None or y_bh is None or b_hi <= b_lo:
        return None, None, False
    slope = (y_bh - y_bl) / (b_hi - b_lo)
    wpts = [(x, y - (y_bl + slope * (x - b_lo))) for x, y in zip(xs, ys) if w_lo <= x <= w_hi]
    if not wpts:
        return None, None, False
    best_x, best_h = max(wpts, key=lambda t: t[1])
    is_interior = (
        len(wpts) >= 3
        and best_h > wpts[0][1] + 1e-9
        and best_h > wpts[-1][1] + 1e-9
    )
    return max(0.0, best_h), best_x, is_interior


def _local_min_baseline_height(
    xs: Sequence[float],
    ys: Sequence[float],
    w_lo: float,
    w_hi: float,
    left_lo: float,
    left_hi: float,
    right_lo: float,
    right_hi: float,
) -> Tuple[Optional[float], Optional[float]]:
    """Local-trough linear baseline height (more immune to adjacent shoulder shifts)."""
    left_pts = [(x, y) for x, y in zip(xs, ys) if left_lo <= x <= left_hi]
    right_pts = [(x, y) for x, y in zip(xs, ys) if right_lo <= x <= right_hi]
    if not left_pts or not right_pts:
        return _local_peak_height(xs, ys, w_lo, w_hi, 0.5 * (left_lo + left_hi), 0.5 * (right_lo + right_hi))
    xl, yl = min(left_pts, key=lambda t: t[1])
    xr, yr = min(right_pts, key=lambda t: t[1])
    if xr <= xl:
        return None, None
    slope = (yr - yl) / (xr - xl)
    best_h: Optional[float] = None
    best_x: Optional[float] = None
    for x, y in zip(xs, ys):
        if x < w_lo:
            continue
        if x > w_hi:
            break
        h = y - (yl + slope * (x - xl))
        if best_h is None or h > best_h:
            best_h = h
            best_x = x
    if best_h is None:
        return None, None
    return max(0.0, best_h), best_x


def _local_min_baseline_interior(
    xs: Sequence[float],
    ys: Sequence[float],
    w_lo: float,
    w_hi: float,
    left_lo: float,
    left_hi: float,
    right_lo: float,
    right_hi: float,
) -> Tuple[Optional[float], Optional[float], bool]:
    """Return (height, peak_wn, is_interior) above local-trough linear baseline.

    is_interior is True iff the maximum lies strictly above both boundary values at w_lo and w_hi
    (allowing flat quantization plateaus inside the window, while rejecting monotonic edge skirts).
    """
    left_pts = [(x, y) for x, y in zip(xs, ys) if left_lo <= x <= left_hi]
    right_pts = [(x, y) for x, y in zip(xs, ys) if right_lo <= x <= right_hi]
    if not left_pts or not right_pts:
        h, px = _local_peak_height(
            xs, ys, w_lo, w_hi, 0.5 * (left_lo + left_hi), 0.5 * (right_lo + right_hi)
        )
        return h, px, False
    xl, yl = min(left_pts, key=lambda t: t[1])
    xr, yr = min(right_pts, key=lambda t: t[1])
    if xr <= xl:
        return None, None, False
    slope = (yr - yl) / (xr - xl)
    win_pts = [(x, y - (yl + slope * (x - xl))) for x, y in zip(xs, ys) if w_lo <= x <= w_hi]
    if not win_pts:
        return None, None, False
    best_i = max(range(len(win_pts)), key=lambda idx: win_pts[idx][1])
    best_x, best_h = win_pts[best_i]
    is_interior = (
        len(win_pts) >= 3
        and best_h > win_pts[0][1] + 1e-9
        and best_h > win_pts[-1][1] + 1e-9
    )
    return max(0.0, best_h), best_x, is_interior


def _estimate_quant_noise_fp(
    xs: Sequence[float],
    ys: Sequence[float],
    wn_lo: float = 700.0,
    wn_hi: float = 1800.0,
) -> Tuple[float, float, float]:
    """Return (fp_span, quantization_step, sigma_hf) over the fingerprint window."""
    fp_y = [y for x, y in zip(xs, ys) if wn_lo <= x <= wn_hi]
    if len(fp_y) < 5:
        fp_y = list(ys)
    if len(fp_y) < 5:
        return 0.0, 0.0, 0.0
    fp_span = _robust_fp_span(xs, ys, wn_lo, wn_hi)
    d1_abs = [abs(fp_y[i + 1] - fp_y[i]) for i in range(len(fp_y) - 1)]
    zero_frac = sum(1 for v in d1_abs if v <= 1e-12) / len(d1_abs)
    q_step = 0.0
    if zero_frac >= 0.15:
        nz_d1 = sorted(v for v in d1_abs if v > 1e-12)
        if nz_d1:
            q_step = nz_d1[len(nz_d1) // 10]
    d2_abs = sorted(abs(fp_y[i + 2] - 2.0 * fp_y[i + 1] + fp_y[i]) for i in range(len(fp_y) - 2))
    sigma_hf = 0.6053 * d2_abs[len(d2_abs) // 2]
    return fp_span, q_step, sigma_hf


# ---------------------------------------------------------------------------
# 1. Universal Bounded 3-Axis Vibrational Phase Space (Unit Cube [0, 1]^3)
# ---------------------------------------------------------------------------


def compute_phase_simplex(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Dict[str, Any]:
    """Compute bounded 3-axis phase coordinates (Phi_L/C, Phi_cond, Phi_C=O) in the unit cube [0, 1]^3.

    Note: The three axes have distinct denominators and map onto the bounded unit cube [0, 1]^3
    (not a compositional simplex summing to 1). Function name retained for API backward compatibility
    alongside the alias ``compute_phase_cube``.

    - Phi_L/C  = A_1510 / (A_1510 + A_1158)         (Delignification / fungal decay axis)
    - Phi_cond = A_1600 / (A_1600 + A_1510 + A_1158) (Aromatic condensation / charring axis)
    - Phi_C=O  = A_1735 / (A_1735 + A_1510 + A_1158) (Acetylation / ester / oxidation axis)
    """
    xs, ys_raw = to_absorbance_asc(points, y_mode)
    if len(xs) < 20:
        return {
            "phi_lc": None,
            "phi_cond": None,
            "phi_co": None,
            "regime_code": "insufficient_range",
            "regime_en": "Insufficient spectral coverage for 3-axis phase space",
            "regime_tr": "3-eksenli faz uzayı için spektral kapsam yetersiz",
            "components": {},
        }

    ys, fp_span, _q_step, sigma_eff, _smoothed = _smooth_if_noisy(xs, ys_raw)

    # Narrow local baselines anchored to nearby spectral valleys
    a1510, x1510 = _local_min_baseline_height(xs, ys, 1495.0, 1525.0, 1475.0, 1495.0, 1525.0, 1555.0)
    a1158, x1158 = _local_min_baseline_height(xs, ys, 1142.0, 1176.0, 1122.0, 1142.0, 1176.0, 1198.0)
    a1600, x1600 = _local_min_baseline_height(xs, ys, 1578.0, 1626.0, 1550.0, 1578.0, 1626.0, 1665.0)
    a1735, x1735 = _local_min_baseline_height(xs, ys, 1712.0, 1756.0, 1685.0, 1712.0, 1756.0, 1785.0)

    if any(v is None for v in (a1510, a1158, a1600, a1735)):
        return {
            "phi_lc": None,
            "phi_cond": None,
            "phi_co": None,
            "regime_code": "outside_fingerprint_window",
            "regime_en": "Spectrum does not span 1122-1785 cm-1 required for 3-axis phase space",
            "regime_tr": "Spektrum 3-eksenli faz uzayı için gereken 1122–1785 cm⁻¹ aralığını kapsamıyor",
            "components": {},
        }

    # Global fingerprint amplitude scale to guard against division by noise in high-T biochars
    if fp_span <= 1e-12:
        fp_span = 1.0
    eps = max(1e-7, 0.015 * fp_span, 2.5 * sigma_eff)

    denom_lc = a1510 + a1158
    phi_lc: Optional[float] = round(a1510 / denom_lc, 4) if denom_lc >= eps else None
    denom_cond = a1600 + a1510 + a1158
    phi_cond: Optional[float] = round(a1600 / denom_cond, 4) if denom_cond >= eps else None
    denom_co = a1735 + a1510 + a1158
    phi_co: Optional[float] = round(a1735 / denom_co, 4) if denom_co >= eps else None

    # Physical regime classification
    if phi_lc is None:
        if phi_cond is not None and phi_cond >= 0.70:
            code = "pyrolysis_biochar"
            r_en = "High-temperature pyrolyzed biochar / condensed carbon (lignin 1510 & C-O-C 1158 depleted)"
            r_tr = "Yüksek sıcaklık piroliz biyokömürü / kondanse karbon (1510 lignin ve 1158 C–O–C tükenmiş)"
        else:
            code = "mineral_or_depleted_char"
            r_en = "Heavily carbonized or mineral-dominated sample (native 1510/1158 bands absent)"
            r_tr = "İleri kömürleşmiş veya mineral baskın numune (doğal 1510/1158 bantları yok)"
    elif phi_lc <= 0.12 and (phi_co is None or phi_co <= 0.20):
        code = "cellulose_rich_or_delignified"
        r_en = "Cellulose-rich or strongly delignified fiber (near-zero aromatic 1510 cm-1)"
        r_tr = "Selülozca zengin veya güçlü delignifiye lif (1510 cm⁻¹ aromatik sinyali çok düşük)"
    elif phi_lc >= 0.85:
        code = "lignin_enriched_or_decayed"
        r_en = "Isolated lignin or severely carbohydrate-depleted / brown-rot decayed wood"
        r_tr = "İzole lignin veya ileri karbonhidrat kayıplı / kahverengi çürüklüklü odun"
    elif phi_co is not None and phi_co >= 0.60:
        code = "acetylated_or_oxidized"
        r_en = "Ester/carbonyl-enriched lignocellulose (acetylated, oxidized, or pectin/wax-rich)"
        r_tr = "Ester/karbonilce zengin lignoselüloz (asetillenmiş, oksitlenmiş veya pektin/mum zengin)"
    elif phi_cond is not None and phi_cond >= 0.55:
        code = "thermochemical_hydrochar_torrefied"
        r_en = "Thermochemically condensed biomass (torrefied wood, hydrochar, or mild biochar)"
        r_tr = "Termokimyasal kondanse biyokütle (torrefiye odun, hidrokar veya düşük sıcaklık biyokömürü)"
    else:
        code = "native_lignocellulose"
        r_en = "Native / mildly pretreated lignocellulosic biomass (intact cellulose + lignin framework)"
        r_tr = "Doğal / hafif ön-işlemli lignoselülozik biyokütle (bütün selüloz + lignin iskeleti)"

    return {
        "phi_lc": phi_lc,
        "phi_cond": phi_cond,
        "phi_co": phi_co,
        "regime_code": code,
        "regime_en": r_en,
        "regime_tr": r_tr,
        "components": {
            "A_1510": round(a1510, 5),
            "wn_1510": round(x1510, 1) if x1510 is not None else None,
            "A_1158": round(a1158, 5),
            "wn_1158": round(x1158, 1) if x1158 is not None else None,
            "A_1600": round(a1600, 5),
            "wn_1600": round(x1600, 1) if x1600 is not None else None,
            "A_1735": round(a1735, 5),
            "wn_1735": round(x1735, 1) if x1735 is not None else None,
        },
    }


compute_phase_cube = compute_phase_simplex


# ---------------------------------------------------------------------------
# 2. Lignin-Decontaminated LOI* & Classical Index Inversion Guard
# ---------------------------------------------------------------------------


def detect_carbonate_interference_asc(
    xs: Sequence[float],
    ys: Sequence[float],
    *,
    q_step_override: Optional[float] = None,
    sigma_override: Optional[float] = None,
) -> Dict[str, Any]:
    """Detect carbonate/calcite/dolomite (CaCO3 / CaMg(CO3)2) interference on ascending absorbance.

    Shared single source of truth between Quick Interpret (`compute_loi_star`) and
    Advanced Lab (`biomass_kb.evaluate_biomass_kb`).
    """
    a1420w, x1420w, int1420w = _local_min_baseline_interior(
        xs, ys, 1405.0, 1450.0, 1340.0, 1395.0, 1470.0, 1535.0
    )
    a873, x873, int873 = _local_min_baseline_interior(
        xs, ys, 865.0, 884.0, 842.0, 864.0, 884.0, 896.0
    )
    a712, x712, int712 = _local_min_baseline_interior(
        xs, ys, 704.0, 720.0, 685.0, 704.0, 720.0, 740.0
    )

    fp_span, q_step, sigma_hf = _estimate_quant_noise_fp(xs, ys, 700.0, 1800.0)
    if q_step_override is not None and q_step_override > q_step:
        q_step = float(q_step_override)
    if sigma_override is not None:
        sigma_hf = float(sigma_override)
    if fp_span <= 1e-12:
        fp_span = 1.0
    eps = max(1e-7, 0.01 * fp_span)
    eps_897 = max(eps, 4.0 * q_step, 4.0 * sigma_hf)

    # Detect carbonate/calcite/dolomite (CaCO3 / CaMg(CO3)2 / CO3^2-) interference:
    # strong ~1405-1442 v3 + sharp ~865-884 v2, or dolomite (~1442-1450 v3 + strong 879-884 v2)
    min_873 = max(1e-6, 0.04 * fp_span, 3.0 * q_step, 3.0 * sigma_hf)
    min_1420 = max(2e-6, 0.10 * fp_span, 4.0 * q_step, 4.0 * sigma_hf)
    calcite_pair = bool(
        int873
        and a873 is not None
        and a873 >= min_873
        and int1420w
        and a1420w is not None
        and x1420w is not None
        and 1405.0 <= x1420w <= 1442.0
        and a1420w >= min_1420
    )
    dolomite_pair = bool(
        int873
        and a873 is not None
        and x873 is not None
        and 879.0 <= x873 <= 884.0
        and a873 >= max(2e-6, 0.08 * fp_span, 4.0 * q_step, 4.0 * sigma_hf)
        and int1420w
        and a1420w is not None
        and x1420w is not None
        and 1442.0 < x1420w <= 1450.0
        and a1420w >= min_1420
    )
    carbonate_interference = bool(calcite_pair or dolomite_pair)
    calcite_712_support = bool(
        int712 and a712 is not None and a712 >= max(1e-6, 0.015 * fp_span, 2.5 * q_step, 2.5 * sigma_hf)
    )

    # Anchor 897 cm-1 left trough to the right of any sharp 873 cm-1 peak so baseline never cuts through 873
    has_873_neighbor = bool(
        int873 and a873 is not None and x873 is not None and a873 >= max(1e-6, 0.03 * fp_span, 2.5 * q_step, 2.5 * sigma_hf)
    )
    if has_873_neighbor and x873 is not None:
        left_lo_897 = max(x873 + 4.0, 876.0)
        left_hi_897 = max(890.0, left_lo_897 + 4.0)
        w_lo_897 = max(886.0, left_lo_897 + 1.0)
        a897, x897, int897 = _local_min_baseline_interior(
            xs, ys, w_lo_897, 912.0, left_lo_897, left_hi_897, 906.0, 932.0
        )
    else:
        a897, x897, int897 = _local_min_baseline_interior(
            xs, ys, 882.0, 912.0, 862.0, 882.0, 912.0, 932.0
        )

    valid_897 = bool(a897 is not None and int897 and a897 >= eps_897)
    carbonate_overwhelms_897 = bool(
        carbonate_interference
        and (not valid_897 or (a873 is not None and a897 is not None and a873 >= 2.5 * a897))
    )

    warning_en = ""
    warning_tr = ""
    if carbonate_interference:
        v4_en = (" + weak %.0f cm-1 v4" % x712) if (calcite_712_support and x712 is not None) else ""
        v4_tr = (" + zayıf %.0f cm⁻¹ ν₄" % x712) if (calcite_712_support and x712 is not None) else ""
        if carbonate_overwhelms_897:
            if valid_897:
                warning_en = (
                    "Carbonate/calcite (CaCO3) interference detected (strong %.1f cm-1 v3 + sharp %.1f cm-1 v2%s): "
                    "CO3^2- overlaps the 1429 cm-1 cellulose band while the strong 873 cm-1 carbonate peak overwhelms "
                    "the neighboring 897 cm-1 shoulder. Both LOI and lignin-only LOI* are suppressed to prevent "
                    "artificial inflation; use TCI or acid-demineralized spectra for crystallinity."
                    % (x1420w or 1420.0, x873 or 873.0, v4_en)
                )
                warning_tr = (
                    "Karbonat/kalsit (CaCO₃) girişimi tespit edildi (güçlü %.1f cm⁻¹ ν₃ + keskin %.1f cm⁻¹ ν₂%s): "
                    "CO₃²⁻ bandı 1429 cm⁻¹ selüloz bandıyla örtüşürken güçlü 873 cm⁻¹ karbonat piki komşu 897 cm⁻¹ "
                    "omzunu baskılamaktadır. Yapay oran şişmesini önlemek için LOI ve LOI* bastırıldı; "
                    "kristallik için TCI veya asitle demineralize spektrum kullanın."
                    % (x1420w or 1420.0, x873 or 873.0, v4_tr)
                )
            else:
                warning_en = (
                    "Carbonate/calcite (CaCO3) interference detected (strong %.1f cm-1 v3 + sharp %.1f cm-1 v2%s): "
                    "CO3^2- overlaps the 1429 cm-1 cellulose band while 897 cm-1 is weak/near the noise floor beside the "
                    "873 cm-1 shoulder. Both LOI and lignin-only LOI* are suppressed to prevent artificial blow-up; use TCI "
                    "or acid-demineralized spectra for crystallinity."
                    % (x1420w or 1420.0, x873 or 873.0, v4_en)
                )
                warning_tr = (
                    "Karbonat/kalsit (CaCO₃) girişimi tespit edildi (güçlü %.1f cm⁻¹ ν₃ + keskin %.1f cm⁻¹ ν₂%s): "
                    "CO₃²⁻ bandı 1429 cm⁻¹ selüloz bandıyla örtüşürken 897 cm⁻¹ bandı 873 cm⁻¹ omzunun yanında "
                    "kuantizasyon/gürültü tabanındadır. Yapay oran şişmesini önlemek için LOI ve LOI* bastırıldı; "
                    "kristallik için TCI veya asitle demineralize spektrum kullanın."
                    % (x1420w or 1420.0, x873 or 873.0, v4_tr)
                )
        else:
            warning_en = (
                "Carbonate/calcite (CaCO3) interference detected (%.1f cm-1 v3 + %.1f cm-1 v2%s): "
                "CO3^2- overlaps 1429 cm-1 and inflates both classic LOI and lignin-only LOI*. "
                "Verify crystallinity via TCI or acid-demineralized spectra."
                % (x1420w or 1420.0, x873 or 873.0, v4_en)
            )
            warning_tr = (
                "Karbonat/kalsit (CaCO₃) girişimi tespit edildi (%.1f cm⁻¹ ν₃ + %.1f cm⁻¹ ν₂%s): "
                "CO₃²⁻ bandı 1429 cm⁻¹ ile örtüşerek hem klasik LOI hem de yalnızca lignin arındırmalı LOI* değerini "
                "şişirir. Kristalliği TCI veya asitle demineralize spektrumla doğrulayın."
                % (x1420w or 1420.0, x873 or 873.0, v4_tr)
            )

    return {
        "carbonate_interference": carbonate_interference,
        "carbonate_overwhelms_897": carbonate_overwhelms_897,
        "calcite_712_support": calcite_712_support,
        "a1420w": a1420w,
        "x1420w": x1420w,
        "a873": a873,
        "x873": x873,
        "a712": a712,
        "x712": x712,
        "a897": a897,
        "x897": x897,
        "int897": int897,
        "valid_897": valid_897,
        "fp_span": fp_span,
        "q_step": q_step,
        "sigma_hf": sigma_hf,
        "eps": eps,
        "eps_897": eps_897,
        "warning_en": warning_en,
        "warning_tr": warning_tr,
    }


def compute_loi_star(
    points: Sequence[Sequence[float]],
    y_mode: str = "absorbance",
    alpha_l: float = 0.191,
    alpha_l_wide: float = 0.362,
) -> Dict[str, Any]:
    """Compute classic LOI, TCI, and lignin-decontaminated LOI* with domain, carbonate & weak-897 guards."""
    xs, ys_raw = to_absorbance_asc(points, y_mode)
    ys, fp_span_eval, q_step_raw, sigma_eff, _smoothed = _smooth_if_noisy(xs, ys_raw)

    a1429, x1429, int1429 = _local_min_baseline_interior(
        xs, ys, 1412.0, 1445.0, 1388.0, 1412.0, 1445.0, 1478.0
    )
    a1510, _ = _local_min_baseline_height(xs, ys, 1495.0, 1525.0, 1475.0, 1495.0, 1525.0, 1555.0)
    a1158, _ = _local_min_baseline_height(xs, ys, 1142.0, 1176.0, 1122.0, 1142.0, 1176.0, 1198.0)
    a1600, _ = _local_min_baseline_height(xs, ys, 1578.0, 1626.0, 1550.0, 1578.0, 1626.0, 1665.0)
    a1372, _ = _local_min_baseline_height(xs, ys, 1358.0, 1386.0, 1340.0, 1358.0, 1386.0, 1405.0)
    a2900, _ = _local_min_baseline_height(xs, ys, 2872.0, 2940.0, 2780.0, 2840.0, 2975.0, 3030.0)

    carb = detect_carbonate_interference_asc(
        xs, ys, q_step_override=q_step_raw, sigma_override=sigma_eff
    )
    eps = carb["eps"]
    eps_897 = carb["eps_897"]
    q_step = carb["q_step"]
    a873, x873 = carb["a873"], carb["x873"]
    a712, x712 = carb["a712"], carb["x712"]
    a897, x897, int897 = carb["a897"], carb["x897"], carb["int897"]
    valid_897 = carb["valid_897"]
    carbonate_interference = carb["carbonate_interference"]
    carbonate_overwhelms_897 = carb["carbonate_overwhelms_897"]
    calcite_712_support = carb["calcite_712_support"]

    # Non-cellulosic domain guard (isolated lignin, S/G aromatic monomers, or condensed high-T biochar)
    eps_simplex = max(1e-7, 0.015 * (fp_span_eval if fp_span_eval > 1e-12 else 1.0), 2.5 * sigma_eff)
    phi_lc_val: Optional[float] = None
    phi_cond_val: Optional[float] = None
    if a1510 is not None and a1158 is not None and (a1510 + a1158) >= eps_simplex:
        phi_lc_val = a1510 / (a1510 + a1158)
    if a1600 is not None and a1510 is not None and a1158 is not None and (a1600 + a1510 + a1158) >= eps_simplex:
        phi_cond_val = a1600 / (a1600 + a1510 + a1158)
    non_cellulosic_domain = bool(
        (phi_lc_val is not None and phi_lc_val >= 0.85)
        or (phi_lc_val is None and phi_cond_val is not None and phi_cond_val >= 0.70)
    )

    tci = round(a1372 / a2900, 4) if (a1372 is not None and a2900 is not None and a2900 >= eps) else None

    valid_1429 = bool(a1429 is not None and int1429 and a1429 >= eps)
    weak_quantized_897 = bool(
        valid_1429
        and not non_cellulosic_domain
        and a897 is not None
        and int897
        and eps <= a897 < eps_897
    )

    loi = None
    loi_star = None
    loi_star_wide = None
    lignin_frac_1429 = None
    if (
        valid_1429
        and valid_897
        and not carbonate_overwhelms_897
        and not non_cellulosic_domain
        and a1429 is not None
        and a897 is not None
    ):
        loi = round(a1429 / a897, 4)
        if a1510 is not None:
            loi_star = round(max(0.0, a1429 - alpha_l * a1510) / a897, 4)
            loi_star_wide = round(max(0.0, a1429 - alpha_l_wide * a1510) / a897, 4)
            if a1429 > eps:
                lignin_frac_1429 = round(min(1.0, (alpha_l * a1510) / a1429), 3)

    warning = False
    warning_code = ""
    reason_en = ""
    reason_tr = ""
    if non_cellulosic_domain:
        warning = True
        warning_code = "non_cellulosic_domain"
        carb_en = (
            " Co-occurring carbonate/calcite bands (%.1f + %.1f cm-1) are also present."
            % (carb.get("x1420w") or 1420.0, x873 or 873.0)
            if carbonate_interference
            else ""
        )
        carb_tr = (
            " Eşlik eden karbonat/kalsit bantları (%.1f + %.1f cm⁻¹) da mevcuttur."
            % (carb.get("x1420w") or 1420.0, x873 or 873.0)
            if carbonate_interference
            else ""
        )
        reason_en = (
            "Spectrum falls in a non-cellulosic domain (isolated lignin / aromatic monomer with Phi_L/C >= 0.85, "
            "or condensed biochar with Phi_cond >= 0.70 and depleted 1158 cm-1 C-O-C). Both LOI and LOI* are "
            "suppressed because cellulose crystallinity ratios are undefined outside carbohydrate-bearing matrices."
            + carb_en
        )
        reason_tr = (
            "Spektrum selüloz-dışı bölgededir (izole lignin / aromatik monomer Phi_L/C >= 0.85 veya 1158 cm⁻¹ C–O–C "
            "bandı tükenmiş kondanse biyokömür Phi_cond >= 0.70). Karbonhidrat taşımayan matrislerde kristallik "
            "oranları tanımsız olduğundan hem LOI hem LOI* bastırıldı."
            + carb_tr
        )
    elif carbonate_interference:
        warning = True
        warning_code = "carbonate_1420_873_interference"
        reason_en = carb["warning_en"]
        reason_tr = carb["warning_tr"]
    elif weak_quantized_897:
        warning = True
        warning_code = "weak_quantized_897_denominator"
        reason_en = (
            "Cellulose 897 cm-1 denominator sits near the quantization/noise floor (A897 = %.4f < %.4f); "
            "LOI and LOI* are suppressed to prevent unstable ratio blow-up. Rely on TCI or higher-SNR acquisition."
            % (a897 or 0.0, eps_897)
        )
        reason_tr = (
            "Selüloz 897 cm⁻¹ paydası kuantizasyon/gürültü tabanına çok yakın (A897 = %.4f < %.4f); "
            "kararsız oran şişmesini önlemek için LOI ve LOI* bastırıldı. TCI veya daha yüksek SNR ölçümü kullanın."
            % (a897 or 0.0, eps_897)
        )
    elif not valid_897:
        warning = True
        warning_code = "weak_897_denominator"
        reason_en = (
            "Cellulose 897 cm-1 beta-glycosidic peak is absent, monotonic, or below the local baseline/noise floor "
            "(A897 = %.4f < %.4f); LOI and LOI* are suppressed to prevent unstable denominator blow-up."
            % (a897 or 0.0, eps_897)
        )
        reason_tr = (
            "Selüloz 897 cm⁻¹ β-glikozidik piki eksik, monoton veya yerel taban/gürültü eşiğinin altında "
            "(A897 = %.4f < %.4f); kararsız payda şişmesini önlemek için LOI ve LOI* bastırıldı."
            % (a897 or 0.0, eps_897)
        )
    elif not valid_1429:
        warning = True
        warning_code = "weak_1429_band"
        reason_en = (
            "Cellulose/lignin ~1429 cm-1 peak lacks a valid interior maximum above the local baseline floor "
            "(A1429 = %.4f < %.4f); LOI and LOI* are suppressed."
            % (a1429 or 0.0, eps)
        )
        reason_tr = (
            "Selüloz/lignin ~1429 cm⁻¹ piki yerel taban eşiği üzerinde geçerli bir iç maksimum oluşturmuyor "
            "(A1429 = %.4f < %.4f); LOI ve LOI* bastırıldı."
            % (a1429 or 0.0, eps)
        )
    elif loi is not None and loi_star is not None and lignin_frac_1429 is not None:
        if lignin_frac_1429 >= 0.20:
            warning = True
            warning_code = "lignin_1425_overlap"
            reason_en = (
                "Classic Nelson-O'Connor LOI (A1429/A897) is contaminated by lignin ~1425 cm-1 "
                "aromatic/methoxyl overlap (estimated %.0f%% of A1429) and can falsely invert during "
                "carbohydrate depletion or fungal decay. Inspect LOI* alongside TCI."
                % (100.0 * lignin_frac_1429)
            )
            reason_tr = (
                "Klasik Nelson–O'Connor LOI (A1429/A897), lignin ~1425 cm⁻¹ aromatik/metoksil örtüşmesiyle "
                "kirlenmiştir (A1429'un yaklaşık %%%.0f'i) ve karbonhidrat kaybı/çürüklükte tersine dönebilir. "
                "LOI* değerini TCI ile birlikte yorumlayın."
                % (100.0 * lignin_frac_1429)
            )

    return {
        "loi_classic": loi,
        "tci_classic": tci,
        "loi_star": loi_star,
        "loi_star_wide_alpha": loi_star_wide,
        "alpha_l_tight": alpha_l,
        "alpha_l_wide": alpha_l_wide,
        "estimated_lignin_share_at_1429": lignin_frac_1429,
        "carbonate_interference": carbonate_interference,
        "calcite_712_support": calcite_712_support,
        "non_cellulosic_domain": non_cellulosic_domain,
        "weak_897_denominator": bool(weak_quantized_897 or carbonate_overwhelms_897 or not valid_897),
        "weak_1429_band": bool(not valid_1429),
        "loi_inversion_warning": warning,
        "warning_code": warning_code,
        "warning_en": reason_en,
        "warning_tr": reason_tr,
        "diagnostics": {
            "A_1429": round(a1429, 5) if a1429 is not None else None,
            "wn_1429": round(x1429, 1) if x1429 is not None else None,
            "A_897": round(a897, 5) if a897 is not None else None,
            "wn_897": round(x897, 1) if x897 is not None else None,
            "A_873": round(a873, 5) if a873 is not None else None,
            "wn_873": round(x873, 1) if x873 is not None else None,
            "A_712": round(a712, 5) if a712 is not None else None,
            "wn_712": round(x712, 1) if x712 is not None else None,
            "quantization_step_abs": round(q_step, 5),
        },
        "sensitivity_note_en": (
            "LOI* reduces lignin-induced LOI inversion, but alpha_L depends on baseline window "
            "(0.191 narrow vs. 0.362 wide) and lignin S/G ratio; mineral carbonate (~1420 + 873 cm-1) "
            "invalidates both LOI and LOI*, and neither replaces XRD CrI calibration."
        ),
        "sensitivity_note_tr": (
            "LOI* lignin kaynaklı LOI tersinmesini azaltır; ancak α_L taban penceresine (dar 0.191 vs. geniş 0.362) "
            "ve lignin S/G oranına duyarlıdır; mineral karbonat (~1420 + 873 cm⁻¹) hem LOI hem LOI* değerini bozar "
            "ve hiçbiri XRD CrI kalibrasyonunun yerine geçmez."
        ),
    }


# ---------------------------------------------------------------------------
# 3. Fast Pure-Python Radix-2 FFT + Inverse Maxwell-Fresnel-Kramers-Kronig ATR
# ---------------------------------------------------------------------------


def _fft_radix2(vec: List[complex], inverse: bool = False) -> List[complex]:
    """Iterative Cooley-Tukey radix-2 FFT (len(vec) must be a power of 2)."""
    n = len(vec)
    a = list(vec)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]

    length = 2
    sign = 1.0 if inverse else -1.0
    while length <= n:
        ang = sign * 2.0 * math.pi / length
        wlen = complex(math.cos(ang), math.sin(ang))
        half = length // 2
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * w
                a[i + k] = u + v
                a[i + k + half] = u - v
                w *= wlen
        length <<= 1

    if inverse:
        inv_n = 1.0 / n
        return [z * inv_n for z in a]
    return a


def _hilbert_transform_padded(arr: Sequence[float]) -> List[float]:
    """Compute cosine-tapered padded discrete Hilbert transform H[arr] via radix-2 FFT."""
    n = len(arr)
    m = 1
    while m < 2 * n:
        m <<= 1
    pad_left = (m - n) // 2
    pad_right = m - n - pad_left
    taper_l = min(48, pad_left)
    taper_r = min(48, pad_right)

    buf = [0.0j] * m
    # Smooth half-cosine taper from boundary value to 0 to eliminate step-edge Hilbert ringing
    v0 = float(arr[0])
    v1 = float(arr[-1])
    for i in range(taper_l):
        w = 0.5 * (1.0 + math.cos(math.pi * (i + 1) / (taper_l + 1)))
        buf[pad_left - 1 - i] = complex(v0 * w, 0.0)
    for i in range(n):
        buf[pad_left + i] = complex(float(arr[i]), 0.0)
    for i in range(taper_r):
        w = 0.5 * (1.0 + math.cos(math.pi * (i + 1) / (taper_r + 1)))
        buf[pad_left + n + i] = complex(v1 * w, 0.0)

    spec = _fft_radix2(buf, inverse=False)
    # Hilbert multiplier: -i * sgn(freq)
    half = m // 2
    h_spec = [0.0j] * m
    for k in range(1, half):
        h_spec[k] = -1.0j * spec[k]
    for k in range(half + 1, m):
        h_spec[k] = 1.0j * spec[k]
    out = _fft_radix2(h_spec, inverse=True)
    return [z.real for z in out[pad_left : pad_left + n]]


def _fresnel_atr_absorbance(
    n2_arr: Sequence[float],
    k2_arr: Sequence[float],
    n1: float = 2.40,
    theta_deg: float = 45.0,
) -> List[float]:
    """Exact unpolarized single-bounce Fresnel ATR absorbance -log10((Rs + Rp)/2)."""
    th = math.radians(theta_deg)
    sin_t = math.sin(th)
    cos_t = math.cos(th)
    sin2_t = sin_t * sin_t
    n1_sq = n1 * n1
    out: List[float] = []
    for n2, k2 in zip(n2_arr, k2_arr):
        eps2 = complex(n2, max(0.0, k2)) ** 2
        # Complex cosine in medium 2 with Im(qz) >= 0 (evanescent decay)
        rad = eps2 - n1_sq * sin2_t
        qz = cmath.sqrt(rad)
        if qz.imag < 0.0:
            qz = -qz
        n1_cos = n1 * cos_t
        rs = (n1_cos - qz) / (n1_cos + qz)
        rp = (eps2 * cos_t - n1 * qz) / (eps2 * cos_t + n1 * qz)
        r_unpol = 0.5 * (abs(rs) ** 2 + abs(rp) ** 2)
        r_clamped = max(1e-6, min(1.0, r_unpol))
        out.append(-math.log10(r_clamped))
    return out


def inverse_fresnel_kk_atr(
    points: Sequence[Sequence[float]],
    y_mode: str = "absorbance",
    n1: float = 2.40,
    theta_deg: float = 45.0,
    n_inf: float = 1.50,
    n_iter: int = 6,
    grid_n: int = 2048,
) -> Dict[str, Any]:
    """Bertie-Eysel / Yamamoto-Ishida complex-reflectivity Fresnel-Kramers-Kronig ATR inversion.

    Recovers complex optical constants n2(nu) + i*k2(nu) and transmission-equivalent absorbance
    A_trans(nu) ~ nu * k2(nu) on a uniform 2048-point grid by alternating exact s-polarized
    Kramers-Kronig phase retrieval (phi_s = phi_inf + H[0.5 * ln(R_s)]) with closed-form
    complex Fresnel inversion and unpolarized Rs/Rp partitioning. Works stably even across
    strong-absorption / critical-angle regimes (k_max up to ~0.80, A_ATR > 1.2) while
    explicitly documenting rough-solid contact and intensity-ratio limits.
    """
    xs, ys = to_absorbance_asc(points, y_mode)
    if len(xs) < 40 or (xs[-1] - xs[0]) < 400.0:
        return {"available": False, "reason": "Insufficient spectral range for Fresnel-KK preview."}

    wn_lo = max(400.0, xs[0])
    wn_hi = min(4000.0, xs[-1])
    step = (wn_hi - wn_lo) / (grid_n - 1)
    grid_x = [wn_lo + i * step for i in range(grid_n)]

    # Linear interpolation onto uniform ascending grid
    a_obs: List[float] = []
    j = 0
    n_src = len(xs)
    for gx in grid_x:
        while j + 1 < n_src and xs[j + 1] < gx:
            j += 1
        if j + 1 < n_src and xs[j + 1] > xs[j]:
            t = (gx - xs[j]) / (xs[j + 1] - xs[j])
            val = ys[j] + t * (ys[j + 1] - ys[j])
        else:
            val = ys[j]
        a_obs.append(val)

    # Guard against non-TIR optical geometry before running ATR phase retrieval
    th = math.radians(theta_deg)
    sin_t = math.sin(th)
    cos_t = math.cos(th)
    if n1 <= 0.0 or sin_t <= 0.0 or cos_t <= 0.0 or n_inf >= (n1 * sin_t - 1e-6):
        return {
            "available": False,
            "applicable": False,
            "reason": (
                "Non-TIR ATR geometry: background index n_inf (%.3f) must be strictly below "
                "n1*sin(theta) (%.3f) for total internal reflection." % (n_inf, n1 * sin_t)
            ),
        }

    # Subtract robust 2nd-percentile floor so global negative baselines are preserved while
    # isolated negative edge glitches / baseline dips cannot artificially lift the entire spectrum
    sorted_obs = sorted(a_obs)
    floor = sorted_obs[max(0, int(0.02 * grid_n))]
    a_net = [max(0.0, v - floor) for v in a_obs]
    a_max = max(a_net)
    if a_max < 1e-6:
        return {"available": False, "applicable": False, "reason": "Flat absorbance signal."}

    # Exact Bertie-Eysel / Yamamoto-Ishida complex-reflectivity KK inversion (unscaled physical A_ATR)
    high_abs_warning = bool(a_max > 0.60)
    a_target = [min(3.0, v) for v in a_net]

    n1_sq_sin2 = (n1 * sin_t) ** 2
    n1_cos = n1 * cos_t
    # Lossless TIR baseline phase phi_s,inf for real background refractive index n_inf
    qz_inf = cmath.sqrt(complex(n_inf * n_inf - n1_sq_sin2, 0.0))
    if qz_inf.imag < 0.0:
        qz_inf = -qz_inf
    rs_inf = (n1_cos - qz_inf) / (n1_cos + qz_inf)
    phi_inf = cmath.phase(rs_inf)

    r_obs = [max(1e-6, min(1.0, 10.0 ** (-a))) for a in a_target]
    # By Abeles' optical identity at theta = 45 deg, r_p === r_s^2 (R_p === R_s^2) holds identically
    # for all complex n_2, so R_unpol = 0.5*(R_s + R_s^2) yields the EXACT s-reflectance in one pass.
    # For off-45-degree angles, iterative unpolarized s/p re-partitioning converges the coupling.
    rs2 = [max(1e-6, min(1.0, 0.5 * (-1.0 + math.sqrt(1.0 + 8.0 * r)))) for r in r_obs]
    k_est = [0.0] * grid_n

    is_abeles_45 = abs(theta_deg - 45.0) < 1e-6
    iters = 1 if is_abeles_45 else max(2, min(12, int(n_iter)))
    for it in range(iters):
        h_lnr = _hilbert_transform_padded([0.5 * math.log(r) for r in rs2])
        rs2_next: List[float] = []
        need_next = (it + 1) < iters
        for i in range(grid_n):
            phi = phi_inf + h_lnr[i]
            rs_c = cmath.rect(math.sqrt(rs2[i]), phi)
            denom_rs = 1.0 + rs_c
            if abs(denom_rs) < 1e-9:
                denom_rs = 1e-9 + 0.0j
            qz = n1_cos * (1.0 - rs_c) / denom_rs
            eps2 = qz * qz + n1_sq_sin2
            nk = cmath.sqrt(eps2)
            if nk.imag < 0.0:
                nk = -nk
            n2 = max(0.5, nk.real)
            k2 = max(0.0, nk.imag)
            k_est[i] = k2

            if need_next:
                eps_c = complex(n2, k2) ** 2
                qz_c = cmath.sqrt(eps_c - n1_sq_sin2)
                if qz_c.imag < 0.0:
                    qz_c = -qz_c
                rs_m = (n1_cos - qz_c) / (n1_cos + qz_c)
                rp_m = (eps_c * cos_t - n1 * qz_c) / (eps_c * cos_t + n1 * qz_c)
                rs_m2 = abs(rs_m) ** 2
                rp_m2 = abs(rp_m) ** 2
                r_m = 0.5 * (rs_m2 + rp_m2)
                ratio = rs_m2 / max(1e-9, r_m)
                rs2_next.append(max(1e-6, min(1.0, r_obs[i] * ratio)))
        if need_next:
            rs2 = rs2_next

    # Transmission-equivalent absorbance A_KBr_eq(nu) ~ nu * k(nu), rescaled to observed peak scale
    a_corr_raw = [(grid_x[i] / 1000.0) * k_est[i] for i in range(grid_n)]
    c_max = max(a_corr_raw) or 1.0
    rescale = a_max / c_max
    a_corr = [round(v * rescale, 5) for v in a_corr_raw]

    # Optionally smooth peak-picking view ONLY when high-frequency noise is significant (stabilizes broad O-H)
    a_net_pk, _, _, _, _ = _smooth_if_noisy(grid_x, a_net, target_width_cm1=22.0)
    a_corr_pk, _, _, _, _ = _smooth_if_noisy(grid_x, a_corr, target_width_cm1=22.0)

    # Measure baseline-corrected interior local peak shift in C-O (980..1120) and O-H (3150..3550)
    def _interior_peak_wn(vals: Sequence[float], lo: float, hi: float, b_lo: float, b_hi: float) -> Optional[float]:
        left_pts = [(x, v) for x, v in zip(grid_x, vals) if b_lo <= x <= lo]
        right_pts = [(x, v) for x, v in zip(grid_x, vals) if hi <= x <= b_hi]
        if not left_pts or not right_pts:
            return None
        lx, ly = min(left_pts, key=lambda t: t[1])
        rx, ry = min(right_pts, key=lambda t: t[1])
        dx = (rx - lx) or 1.0

        idxs = [idx for idx, x in enumerate(grid_x) if lo <= x <= hi]
        if len(idxs) < 3:
            return None

        def _bc(idx: int) -> float:
            x = grid_x[idx]
            base = ly + (ry - ly) * ((x - lx) / dx)
            return vals[idx] - base

        best_h: Optional[float] = None
        best_idx: Optional[int] = None
        for idx in idxs[1:-1]:
            h = _bc(idx)
            if h >= _bc(idx - 1) and h >= _bc(idx + 1):
                if best_h is None or h > best_h:
                    best_h = h
                    best_idx = idx
        if best_h is None or best_idx is None or best_h < 0.015 * a_max:
            return None
        # 3-point parabolic vertex interpolation for sub-grid precision
        hl = _bc(best_idx - 1)
        hc = best_h
        hr = _bc(best_idx + 1)
        denom = hl - 2.0 * hc + hr
        offset = 0.0
        if abs(denom) > 1e-12:
            offset = max(-0.5, min(0.5, 0.5 * (hl - hr) / denom))
        return round(grid_x[best_idx] + offset * step, 1)

    co_obs = _interior_peak_wn(a_net_pk, 985.0, 1115.0, 920.0, 1185.0)
    co_corr = _interior_peak_wn(a_corr_pk, 985.0, 1115.0, 920.0, 1185.0)
    oh_obs = _interior_peak_wn(a_net_pk, 3160.0, 3540.0, 3000.0, 3700.0)
    oh_corr = _interior_peak_wn(a_corr_pk, 3160.0, 3540.0, 3000.0, 3700.0)

    # Return descending points (4000 -> 400 cm-1) matching EZFTIR convention
    out_pts = [[round(grid_x[i], 2), a_corr[i]] for i in range(grid_n - 1, -1, -1)]
    return {
        "available": True,
        "applicable": True,
        "parameters": {
            "n1": n1,
            "theta_deg": theta_deg,
            "n_inf": n_inf,
            "n_iter": iters,
            "abeles_exact_45": is_abeles_45,
            "grid_n": grid_n,
            "grid_step_cm1": round(step, 3),
        },
        "high_absorption_warning": high_abs_warning,
        "points": out_pts,
        "co_peak_obs_cm1": co_obs,
        "co_peak_corrected_cm1": co_corr,
        "co_shift_cm1": round(co_corr - co_obs, 1) if (co_obs is not None and co_corr is not None) else None,
        "oh_peak_obs_cm1": oh_obs,
        "oh_peak_corrected_cm1": oh_corr,
        "oh_shift_cm1": round(oh_corr - oh_obs, 1) if (oh_obs is not None and oh_corr is not None) else None,
        "boundary_note_en": (
            "Preview recovers anomalous-dispersion peak positions (notably strong C-O ~1030->1058 cm-1); "
            "however, rough-solid contact geometry, high-k optical saturation (A > 0.60), and particle-size "
            "effects mean intensity ratios such as LOI and LC1 remain mode-sensitive."
        ),
        "boundary_note_tr": (
            "Bu önizleme anomal dispersiyon kaynaklı pik kaymalarını (özellikle güçlü C–O ~1030→1058 cm⁻¹) geri kazanır; "
            "ancak pürüzlü katı temas geometrisi ve yüksek soğurma doyumu (A > 0.60) nedeniyle LOI ve LC1 gibi yoğunluk "
            "oranları yine de optik moda duyarlı kalır."
        ),
    }


# ---------------------------------------------------------------------------
# 4. Blind Optical Modality Hint (Heuristic — never overrides user choice)
# ---------------------------------------------------------------------------


def infer_optical_modality_hint(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Dict[str, Any]:
    """Heuristic optical modality hint calibrated across 2,238 lignocellulosic spectra.

    Never overrides explicit user sampling-mode choice or silences ATR safety guards.
    """
    ym = (y_mode or "absorbance").strip().lower()
    if ym in ("kubelka_munk", "reflectance"):
        return {
            "likely_mode": "DRIFTS",
            "confidence": "high",
            "score_atr_minus_kbr": 0.0,
            "signals": ["y_mode=%s" % ym],
            "note_en": "Input y-axis is Kubelka-Munk / reflectance, consistent with DRIFTS spectroscopy.",
            "note_tr": "Girdi y-ekseni Kubelka–Munk / yansıma formatındadır; DRIFTS modu ile uyumludur.",
        }

    xs, ys_raw = to_absorbance_asc(points, y_mode)
    if len(xs) < 30:
        return {
            "likely_mode": "inconclusive",
            "confidence": "low",
            "score_atr_minus_kbr": 0.0,
            "signals": [],
            "note_en": "Too few spectral points for heuristic modality estimation.",
            "note_tr": "Sezgisel optik mod tahmini için nokta sayısı yetersiz.",
        }

    ys, fp_span, _q_step, _sigma_eff, _smoothed = _smooth_if_noisy(xs, ys_raw)
    if fp_span < 1e-6:
        return {
            "likely_mode": "inconclusive",
            "confidence": "low",
            "score_atr_minus_kbr": 0.0,
            "signals": [],
            "note_en": "Flat fingerprint signal; optical modality cannot be estimated.",
            "note_tr": "Parmak izi sinyali düz; optik mod tahmin edilemiyor.",
        }

    # Check carbohydrate vs lignin/biochar regime so biochars & high-wax needles do not trigger false KBr hints
    sx = compute_phase_simplex(points, y_mode)
    phi_lc = sx.get("phi_lc")
    is_char_or_lignin = (phi_lc is None) or (phi_lc >= 0.72)

    score = 0.0
    signals: List[str] = []

    # Signal 1: O-H peak center (<= 3348 cm-1 favors ATR; >= 3395 cm-1 favors KBr)
    oh_h, oh_x = _local_peak_height(xs, ys, 3180.0, 3520.0, 3020.0, 3720.0)
    if oh_x is not None and oh_h is not None and oh_h > max(1e-7, 0.04 * fp_span):
        if oh_x <= 3348.0:
            score += 1.0
            signals.append("O-H max at %.0f cm-1 (ATR red-shift regime <=3348)" % oh_x)
        elif oh_x >= 3395.0:
            score -= 1.4
            signals.append("O-H max at %.0f cm-1 (KBr regime >=3395)" % oh_x)
        else:
            signals.append("O-H max at %.0f cm-1 (overlap zone)" % oh_x)

    # Signal 2: Strong carbohydrate C-O anomalous dispersion (<= 1035 ATR vs >= 1048 KBr)
    co_h, co_x = _local_peak_height(xs, ys, 995.0, 1085.0, 930.0, 1185.0)
    strong_co = co_x is not None and co_h is not None and co_h >= max(1e-7, 0.22 * fp_span)
    if strong_co and co_x is not None:
        if co_x <= 1035.0:
            score += 1.5
            signals.append("Dominant C-O at %.0f cm-1 (ATR anomalous-dispersion regime)" % co_x)
        elif co_x >= 1048.0:
            score -= 1.6
            signals.append("Dominant C-O at %.0f cm-1 (KBr transmission regime)" % co_x)

    # Signal 3: Penetration-depth slope A(C-O)/A(C-H) (high >= 4.2 strongly favors uncorrected ATR;
    # low <= 2.6 only votes KBr when NOT wax-dominated and NOT biochar/isolated-lignin)
    ch_h, _ = _local_min_baseline_height(xs, ys, 2860.0, 2945.0, 2780.0, 2835.0, 2975.0, 3030.0)
    ch2_wax_h, _ = _local_min_baseline_height(xs, ys, 2905.0, 2940.0, 2875.0, 2900.0, 2955.0, 2990.0)
    wax_heavy = bool(ch2_wax_h is not None and co_h is not None and co_h > 1e-8 and (ch2_wax_h / co_h) >= 0.35)
    if strong_co and co_h is not None and ch_h is not None and ch_h > max(1e-8, 0.005 * fp_span):
        ratio = co_h / ch_h
        if ratio >= 4.2:
            score += 1.8
            signals.append("High A(C-O)/A(C-H) = %.1f (consistent with 1/nu ATR depth weighting)" % ratio)
        elif ratio <= 2.65 and not is_char_or_lignin and not wax_heavy:
            score -= 1.2
            signals.append("Low A(C-O)/A(C-H) = %.1f in non-waxy lignocellulose (consistent with KBr or ATR-corrected)" % ratio)

    if score >= 1.8:
        likely = "ATR_likely"
        conf = "high" if score >= 2.6 else "medium"
        n_en = "Heuristic optical-mode hint: spectral profile resembles uncorrected ATR (low-wavenumber C-O dispersion/boost and/or O-H red-shift). Verify against your spectrometer metadata."
        n_tr = "Sezgisel optik-mod ipucu: spektrum düzeltilmemiş ATR profiline benziyor (düşük dalga sayısı C–O kayması/artışı ve/veya O–H kırmızıya kayması). Cihaz kaydınızla teyit edin."
    elif score <= -1.8:
        likely = "KBr_likely"
        conf = "high" if score <= -2.6 else "medium"
        n_en = "Heuristic optical-mode hint: spectral profile resembles KBr transmission or ATR-corrected absorbance. Verify against your spectrometer metadata."
        n_tr = "Sezgisel optik-mod ipucu: spektrum KBr transmisyon veya ATR-düzeltilmiş absorbans profiline benziyor. Cihaz kaydınızla teyit edin."
    else:
        likely = "inconclusive"
        conf = "low"
        n_en = "Heuristic optical-mode hint: inconclusive (could be ATR-corrected, waxy foliage/husk, biochar, or KBr). Select your actual sampling mode explicitly."
        n_tr = "Sezgisel optik-mod ipucu: kararsız (ATR-düzeltilmiş, mumlu yaprak/kabuk, biyokömür veya KBr olabilir). Gerçek ölçüm modunuzu açıkça seçin."

    return {
        "likely_mode": likely,
        "confidence": conf,
        "score_atr_minus_kbr": round(score, 2),
        "signals": signals,
        "note_en": n_en,
        "note_tr": n_tr,
    }


# ---------------------------------------------------------------------------
# 5. High-Information "Dark Matter" Diagnostic Bands & Zombie Cautions
# ---------------------------------------------------------------------------

DARK_MATTER_SPECS = [
    ("BIO06", 3221.0, 3205.0, 3250.0, 3140.0, 3275.0, "Cellulose I-alpha H-bonded O-H", "Selüloz I-α H-bağlı O–H",
     "High sensitivity to fungal decay & acetylation with low ATR/KBr distortion."),
    ("BIO58", 3491.0, 3465.0, 3520.0, 3435.0, 3570.0, "Cellulose II intramolecular O(3)H", "Selüloz II molekül içi O(3)H",
     "High sensitivity to mercerization, acetylation & decay with lowest modality error."),
    ("BIO07", 3052.0, 3025.0, 3085.0, 2995.0, 3120.0, "Condensed aromatic =C-H stretch", "Kondanse aromatik =C–H gerilmesi",
     "Tracks hydrothermal condensation, delignification & acetylation robustly."),
    ("BIO62", 2650.0, 2580.0, 2720.0, 2510.0, 2780.0, "Carboxylic acid O-H dimer shoulder", "Karboksilik asit O–H dimer omzu",
     "Sensitive to delignification, oxidation & acetylation with low ATR/KBr bias."),
    ("BIO70", 1525.0, 1516.0, 1538.0, 1490.0, 1560.0, "Condensed aromatic / tannin ring", "Kondanse aromatik / tanen halkası",
     "Strong diagnostic marker for fungal decay and hydrothermal carbonization."),
]


def detect_dark_matter_bands(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Dict[str, Any]:
    """Detect high-information, low-modality-error diagnostic bands alongside zombie-band cautions."""
    xs, ys_raw = to_absorbance_asc(points, y_mode)
    ys, fp_span, q_step, sigma_eff, _smoothed = _smooth_if_noisy(xs, ys_raw)
    if fp_span <= 1e-12:
        fp_span = 1.0
    thr = max(1e-6, 0.012 * fp_span, 3.0 * q_step, 4.0 * sigma_eff)

    detected: List[Dict[str, Any]] = []
    for bid, center, lo, hi, blo, bhi, n_en, n_tr, why in DARK_MATTER_SPECS:
        h, px, is_int = _local_peak_height_interior(xs, ys, lo, hi, blo, bhi)
        present = bool(is_int and h is not None and h >= thr)
        detected.append({
            "band_id": bid,
            "wn_center": center,
            "detected_wn": round(px, 1) if (present and px is not None) else None,
            "local_height": round(h, 5) if (is_int and h is not None) else (0.0 if h is not None else None),
            "present": present,
            "name_en": n_en,
            "name_tr": n_tr,
            "diagnostic_note_en": why,
        })

    return {
        "dark_matter_bands": detected,
        "present_count": sum(1 for d in detected if d["present"]),
        "zombie_cautions": [
            {
                "band_id": "BIO41",
                "wn_center": 1032.0,
                "caution_en": "Most cited fingerprint band (235+ SCIE papers) but exhibits severe ATR/KBr intensity distortion (>4x) and weak discrimination in decay/delignification.",
                "caution_tr": "En çok atıf alan parmak izi bandı (235+ SCIE makale) ancak en yüksek ATR/KBr bozunmasına (>4×) ve zayıf ayırt ediciliğe sahiptir.",
            },
            {
                "band_id": "BIO24",
                "wn_center": 1428.0,
                "caution_en": "Heavily cited (215+ SCIE papers) but cellulose loss and lignin enrichment cancel each other near 1428 cm-1; do not interpret alone without LOI* / TCI.",
                "caution_tr": "Çok sık raporlanır (215+ SCIE makale) ancak 1428 cm⁻¹'de selüloz kaybı ile lignin artışı birbirini iptal eder; LOI* / TCI olmadan tek başına yorumlamayın.",
            },
        ],
    }


# ---------------------------------------------------------------------------
# 6. Pre-Review FTIR Peak Table Linter (Bilingual EN/TR, Zero External Deps)
# ---------------------------------------------------------------------------

_LINTER_CO2_MIS_RE = re.compile(r"(c\s*[≡#]\s*c|alkyne|alkin|c\s*[≡#]\s*n|nitrile|nitril|si[-–]h|silane|silan|c\s*=\s*o\s+(?:stretch|geril)|ketene|keten|isocyanate|izosiyanat|isothiocyanate)", re.I)
_LINTER_CO2_RAW_RE = re.compile(r"(o\s*=\s*c\s*=\s*o|carbon\s+dioxide|karbondioksit|\bco2\b)", re.I)
_LINTER_CO2_CAPTURE_RE = re.compile(r"(captur|adsorb|sorpt|sequest|yakala|tutma|desorb|uptake|chemisorb|physisorb)", re.I)
_LINTER_ART_OK_RE = re.compile(r"(artifact|artefakt|background|arka\s*plan|atmospher|atmosfer|noise|g[uü]r[uü]lt[uü]|diamond|elmas|contamin|kirlen)", re.I)
_LINTER_DIAM_RE = re.compile(r"(alkyne|alkin|c\s*[≡#]\s*c|metal\s+carbon\w*|isothiocyanate|izosiyanat|n\s*=\s*c\s*=\s*s|carbodiimide|karbodiimid|allene|allen|c\s*[≡#]\s*n|\bco2\b)", re.I)
_LINTER_NITRILE_OK_RE = re.compile(r"(cyanoethyl|\bpan\b|polyacrylonitrile|acrylonitrile|nitrile[- ]?graft|cyano[- ]?modif|cyano[- ]?group)", re.I)
_LINTER_CH_STRETCH_RE = re.compile(r"(?:c[-–−]h\s+(?:asym\w*\s+|sym\w*\s+|asimetrik\s+|simetrik\s+|alifatik\s+)?(?:stretch|geril\w*)|(?:stretch\w*|geril\w*)\s+(?:of\s+)?c[-–−]h)", re.I)
_LINTER_OH_STRETCH_RE = re.compile(r"(?:(?<!c[-–−])o[-–−]h\s+(?:stretch|geril\w*)|(?:hydroxyl|hidroksil)\s+(?:stretch|geril\w*))", re.I)
_LINTER_OH_COMPARE_RE = re.compile(r"(compare|versus|\bvs\.?\b|instead\s+of|rather\s+than|not\s+o[-–−]h|shifted\s+from)", re.I)
_LINTER_MULTI_PEAK_RE = re.compile(r"\b(?:2[5-9]\d{2}|3\d{3})\b")
_LINTER_SYR_RE = re.compile(r"\bsyringyl\b|\bsiringil\b|\bs[-–]ring\b|\bs[-–]lignin\b|\bs[-–]halka\w*", re.I)
_LINTER_METHOXY_CEL_RE = re.compile(r"(?:methox\w*|metoksil\w*).*(?:cellulose|sel[uü]loz)|(?:cellulose|sel[uü]loz).*(?:methox\w*|metoksil\w*)", re.I)
_LINTER_METHOXY_EX_RE = re.compile(r"(lignin|syringyl|guaiacyl|\bs[-–]unit|\bg[-–]unit|\bh[-–]unit|\bs[-–]ring|\bg[-–]ring|aromatic|aromatik|methyl\s*cellulos|hydroxypropyl|ethyl\s*cellulos)", re.I)
_LINTER_CEL_ESTER_RE = re.compile(r"\b(?:cellulose|sel[uü]loz\w*)\b", re.I)
_LINTER_CEL_ESTER_EX_RE = re.compile(r"(hemicellulos|hemisel[uü]loz|lignin|pectin|pektin|oxid|oksit|acetyl|asetil|acetat|asetat|nitrat|benzoylat|dialdehyd|keton|aldehyd|carboxymethyl|\bcmc\b|holocellulos|holosel[uü]loz|esterif|esterle[sş]|xylan|ksilan|wax|mum|lipid|lipit|carboxy|karboksi|tempo|tocnf|succin|graft|maleat|phthal|modif|derivati|crosslink)", re.I)
_LINTER_FAIX_TYPO_RE = re.compile(r"(hgs\s+lignin|conj\w*\s+ester|konjuge\s+ester)", re.I)
_LINTER_OMe_MUTATION_RE = re.compile(r"(?:ch3.*stretch.*(?<!not\s)in\s+ome|(?<!not\s)stretch\w*\s+in\s+ome|och3.*phen\w*\s+o[-–−]h\s+stretch)", re.I)
_LINTER_LIGNIN1510_WRONG_RE = re.compile(r"(c\s*=\s*o|carbonyl|karbonil|\bamide\b|\bamid\b|\bamine\b|\bamin\b|\bn[-–−]h\b)", re.I)
_LINTER_LIGNIN1510_OK_RE = re.compile(r"(aromatic|aromatik|skeletal|iskelet|c\s*=\s*c|\bring\b|halka|protein|chitin|kitin|chitosan|kitosan|algae|\balg\b|sludge|[çc]amur|manure|g[üu]bre|urea|[üu]re|amino|n[- ]?doped|ammon|peptide|peptit|collagen|nitrogen)", re.I)
_LINTER_CARB_CO_WRONG_RE = re.compile(r"(\bc\s*=\s*o\b|carbonyl|karbonil)", re.I)
_LINTER_CARB_CO_OK_RE = re.compile(r"(c[-–−]o(?!\s*=)|ester\s+c[-–−]o|ether)", re.I)
_LINTER_WN_HDR_RE = re.compile(r"(wavenumber|cm\s*-?\s*1|dalga|freq|band\s*pos|peak\s*pos|\bwn\b|ν)", re.I)
_LINTER_ASSIGN_HDR_RE = re.compile(r"(assign|band\s*assign|functional|group|vibration|description|verbatim|atama|grup|a[çc][ıi]klama)", re.I)
_LINTER_MODE_HDR_RE = re.compile(r"(sampling|opt\w*\s*mode|^\s*mode\s*$|method|y[öo]ntem)", re.I)
_LINTER_META_HDR_RE = re.compile(r"(sampling|opt\w*\s*mode|^\s*mode\s*$|method|correct|audit|cite|doi|journal|year|locator|category|severity|\bref\b|reference|source|citation|note|remark|comment|id$|y[öo]ntem)", re.I)
_LINTER_PURE_MODE_VAL_RE = re.compile(r"^(?:atr(?:[-\s]*(?:diamond|znse|ge|ftir))?|diamond\s*atr|kbr(?:\s*pellet)?|drifts|transmission|gas[-\s]*phase(?:[-\s]*transmission)?|unspecified|n/?a)$", re.I)
_LINTER_RANGE_RE = re.compile(r"(?<![.\d])(\d{3,4}(?:\.\d+)?)\s*(?:[-–−]|to)\s*(\d{3,4}(?:\.\d+)?)(?![.\d])", re.I)


def _extract_wn_cell(text: str) -> Tuple[Optional[float], bool]:
    """Extract a single representative mid-IR wavenumber from a table cell.

    Returns (wavenumber_cm1, is_range). Supports 3+ decimals and treats ranges (e.g. 3400-3200)
    as a single row rather than double-counting.
    """
    cleaned = (text or "").replace("−", "-").replace("–", "-").replace("—", "-")
    cleaned = re.sub(r"cm\s*-\s*1", "", cleaned, flags=re.I)
    cleaned = re.sub(r"\b([1-4]),([0-9]{3})\b", r"\1\2", cleaned)
    mr = _LINTER_RANGE_RE.search(cleaned)
    if mr:
        a, b = float(mr.group(1)), float(mr.group(2))
        if 380.0 <= a <= 4050.0 and 380.0 <= b <= 4050.0:
            return round(0.5 * (a + b), 2), True
    for m in re.finditer(r"(?<![.\d])(\d{3,4}(?:\.\d+)?)(?![.\d])", cleaned):
        v = float(m.group(1))
        if 380.0 <= v <= 4050.0:
            return v, False
    return None, False


def _split_table_row(ln: str) -> Optional[List[str]]:
    if ln.startswith("|") and ln.endswith("|"):
        if set(ln.replace("|", "").replace("-", "").replace(":", "").strip()) == set():
            return None
        return [p.strip() for p in ln.strip("|").split("|")]
    if "\t" in ln:
        return [p.strip() for p in ln.split("\t")]
    # Respect quoted fields before deciding between ',' and ';' delimiters
    in_q = False
    unquoted_comma = 0
    unquoted_semi = 0
    first_delim = ""
    for ch in ln:
        if ch == '"':
            in_q = not in_q
        elif not in_q:
            if ch == ",":
                unquoted_comma += 1
                if not first_delim:
                    first_delim = ","
            elif ch == ";":
                unquoted_semi += 1
                if not first_delim:
                    first_delim = ";"
    if unquoted_semi > 0 and (unquoted_comma == 0 or first_delim == ";"):
        try:
            return [p.strip() for p in next(csv.reader(io.StringIO(ln), delimiter=";"))]
        except Exception:
            return [p.strip() for p in ln.split(";")]
    try:
        return [p.strip() for p in next(csv.reader(io.StringIO(ln)))]
    except Exception:
        return [p.strip() for p in ln.split(",", 1)]


def audit_ftir_peak_table(
    table_text: str,
    feedstock_hint: Optional[str] = None,
    sampling_mode: Optional[str] = None,
) -> Dict[str, Any]:
    """Audit a pasted CSV/TSV/semicolon/pipe FTIR band-assignment table for spectroscopic errors."""
    lines = [ln.strip() for ln in (table_text or "").splitlines() if ln.strip()]
    raw_rows: List[Tuple[int, List[str]]] = []
    for idx, ln in enumerate(lines, 1):
        parts = _split_table_row(ln)
        if parts and len(parts) >= 2:
            raw_rows.append((idx, parts))

    # Determine wavenumber, assignment, mode, and metadata columns across multi-column tables
    wn_col: Optional[int] = None
    assign_col: Optional[int] = None
    mode_col: Optional[int] = None
    meta_cols: set = set()
    has_header = False
    if raw_rows:
        max_cols = max(len(p) for _, p in raw_rows)
        first_parts = raw_rows[0][1]
        for ci, cell in enumerate(first_parts):
            if _LINTER_WN_HDR_RE.search(cell) and wn_col is None:
                wn_col = ci
                has_header = True
            elif _LINTER_ASSIGN_HDR_RE.search(cell) and not re.search(r"correct", cell, re.I) and assign_col is None:
                assign_col = ci
                has_header = True
            elif _LINTER_MODE_HDR_RE.search(cell) and mode_col is None:
                mode_col = ci
                meta_cols.add(ci)
                has_header = True
            elif _LINTER_META_HDR_RE.search(cell):
                meta_cols.add(ci)
                has_header = True
        if wn_col is None:
            best_score = -1.0
            for ci in range(max_cols):
                if ci in meta_cols or ci == assign_col:
                    continue
                wns_in_col: List[float] = []
                for _, parts in raw_rows:
                    if ci < len(parts):
                        v, _ = _extract_wn_cell(parts[ci])
                        if v is not None:
                            wns_in_col.append(v)
                if not wns_in_col:
                    continue
                # Penalize year-only columns (all values inside 1950..2035) when a real wavenumber column exists
                all_years = all(1950.0 <= v <= 2035.0 and abs(v - round(v)) < 1e-6 for v in wns_in_col)
                score_c = len(wns_in_col) * (0.25 if all_years else 1.0)
                if score_c > best_score:
                    best_score = score_c
                    wn_col = ci

    parsed_rows: List[Tuple[int, float, str, bool, str]] = []
    start_idx = 1 if (has_header and raw_rows and (wn_col is None or _extract_wn_cell(raw_rows[0][1][wn_col])[0] is None)) else 0
    for row_no, parts in raw_rows[start_idx:]:
        wn_val: Optional[float] = None
        is_rng = False
        used_ci = wn_col
        if wn_col is not None and wn_col < len(parts):
            wn_val, is_rng = _extract_wn_cell(parts[wn_col])
        if wn_val is None and not has_header:
            for ci, cell in enumerate(parts):
                if ci in meta_cols or ci == assign_col:
                    continue
                cand, cand_rng = _extract_wn_cell(cell)
                if cand is not None:
                    wn_val, is_rng, used_ci = cand, cand_rng, ci
                    break
        if wn_val is None:
            continue

        row_mode = ""
        if mode_col is not None and mode_col < len(parts):
            row_mode = parts[mode_col].strip().lower()

        if assign_col is not None and assign_col < len(parts) and assign_col != used_ci:
            assign = parts[assign_col].strip()
        else:
            text_cells: List[str] = []
            for ci, p in enumerate(parts):
                ps = p.strip()
                if ci == used_ci or ci in meta_cols or not ps:
                    continue
                if re.fullmatch(r"\d{1,4}(?:\.\d+)?", ps):
                    continue
                if _LINTER_PURE_MODE_VAL_RE.fullmatch(ps):
                    if not row_mode:
                        row_mode = ps.lower()
                    continue
                text_cells.append(ps)
            assign = " | ".join(text_cells)
        if len(assign) < 3:
            continue
        parsed_rows.append((row_no, wn_val, assign, is_rng, row_mode))

    flags: List[Dict[str, Any]] = []
    sm = (sampling_mode or "unspecified").strip().lower()
    is_kbr_global = "kbr" in sm or "trans" in sm
    fc = (feedstock_hint or "").strip().lower()
    is_softwood = any(k in fc for k in ("softwood", "wood_softwood_g", "pine", "spruce", "fir", "çam", "ladin", "göknar", "iğne"))

    oh_wns: List[float] = []
    co_wns: List[float] = []
    round05 = 0
    non_range_rows = 0

    for row_no, wn, assign, is_rng, row_mode in parsed_rows:
        is_kbr_mode = is_kbr_global or ("kbr" in row_mode or "trans" in row_mode)
        if not is_rng:
            non_range_rows += 1
            if int(round(wn)) % 5 == 0:
                round05 += 1
        if 3200.0 <= wn <= 3550.0:
            oh_wns.append(wn)
        if 1010.0 <= wn <= 1075.0:
            co_wns.append(wn)

        # Rule 1: CO2 artifact region (2280-2420 cm-1)
        if 2280.0 <= wn <= 2420.0 and not _LINTER_ART_OK_RE.search(assign):
            if _LINTER_CO2_MIS_RE.search(assign) and not _LINTER_NITRILE_OK_RE.search(assign):
                flags.append({
                    "row": row_no, "wn_cm1": wn, "severity": "high", "code": "CO2_ARTIFACT_MISASSIGNED",
                    "assignment": assign,
                    "message_en": "2380-2310 cm-1 is atmospheric CO2 antisymmetric stretching, not an organic alkyne/nitrile/Si-H/carbonyl group.",
                    "message_tr": "2380–2310 cm⁻¹ atmosferik CO₂ asimetrik gerilmesidir; organik alkin/nitril/Si–H/karbonil değildir.",
                })
            elif _LINTER_CO2_RAW_RE.search(assign) and not _LINTER_CO2_CAPTURE_RE.search(assign):
                flags.append({
                    "row": row_no, "wn_cm1": wn, "severity": "medium", "code": "CO2_UNSUBTRACTED",
                    "assignment": assign,
                    "message_en": "Atmospheric CO2 background band tabulated as a sample feature; re-collect background or mask 2380-2310 cm-1.",
                    "message_tr": "Atmosferik CO₂ arka plan bandı numune piki olarak listelenmiş; arka plan yenilenmeli veya maskelenmelidir.",
                })

        # Rule 2: Diamond ATR 2-phonon window (1860-2279 cm-1)
        if (
            1860.0 <= wn <= 2279.0
            and not is_kbr_mode
            and _LINTER_DIAM_RE.search(assign)
            and not _LINTER_ART_OK_RE.search(assign)
            and not _LINTER_NITRILE_OK_RE.search(assign)
        ):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "DIAMOND_ATR_2PHONON",
                "assignment": assign,
                "message_en": "2300-1900 cm-1 is the diamond ATR two-phonon artifact window; native lignocellulose has no alkyne/isothiocyanate/metal-carbonyl bands here.",
                "message_tr": "2300–1900 cm⁻¹ elmas ATR iki-fonon artefakt penceresidir; doğal lignoselülozda burada alkin/izosiyanat bandı bulunmaz.",
            })

        # Rule 3: C-H stretching below 1800 cm-1
        if wn < 1800.0 and _LINTER_CH_STRETCH_RE.search(assign) and not _LINTER_MULTI_PEAK_RE.search(assign):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "CH_STRETCH_BELOW_1800",
                "assignment": assign,
                "message_en": "C-H stretching occurs at 3100-2800 cm-1; bands below 1800 cm-1 are C-H bending/deformation/rocking modes.",
                "message_tr": "C–H gerilmesi 3100–2800 cm⁻¹ aralığındadır; 1800 cm⁻¹ altındaki bantlar C–H eğilme/deformasyon modlarıdır.",
            })

        # Rule 4: O-H stretching below 2500 cm-1 (excluding C-OH, comparative notes, and multi-peak text)
        if (
            wn < 2500.0
            and _LINTER_OH_STRETCH_RE.search(assign)
            and not _LINTER_MULTI_PEAK_RE.search(assign)
            and not _LINTER_OH_COMPARE_RE.search(assign)
        ):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "OH_STRETCH_BELOW_2500",
                "assignment": assign,
                "message_en": "O-H stretching occurs at 3650-3100 cm-1 (or 2700-2500 cm-1 carboxylic dimer), not below 2500 cm-1.",
                "message_tr": "O–H gerilmesi 3650–3100 cm⁻¹ bölgesindedir; 2500 cm⁻¹ altında O–H gerilmesi değil eğilme veya C–O gerilmesi yer alır.",
            })

        # Rule 5: Softwood + Syringyl impossibility
        if is_softwood and _LINTER_SYR_RE.search(assign):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "SOFTWOOD_SYRINGYL_IMPOSSIBLE",
                "assignment": assign,
                "message_en": "Softwood (gymnosperm) lignin is almost exclusively guaiacyl (G-type); syringyl (S-unit) assignments are chemically invalid for pure softwoods.",
                "message_tr": "İğne yapraklı (softwood) lignini neredeyse tamamen guaiasil (G-tipi) yapısındadır; saf softwood için siringil (S) ataması kimyasal olarak geçersizdir.",
            })

        # Rule 6: Cellulose + methoxyl impossibility (exempting lignin / S,G-units / methylcellulose)
        if (
            1310.0 <= wn <= 1355.0
            and _LINTER_METHOXY_CEL_RE.search(assign)
            and not _LINTER_METHOXY_EX_RE.search(assign)
        ):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "METHOXY_IN_CELLULOSE",
                "assignment": assign,
                "message_en": "Native cellulose contains no methoxyl groups (~1335 cm-1 is cellulose C-O-H in-plane bending).",
                "message_tr": "Doğal selüloz metoksil grubu içermez (~1335 cm⁻¹ selüloz C–O–H düzlem içi eğilmesidir).",
            })

        # Rule 7: Native cellulose ester C=O at 1720-1755 (exempting modified/oxidized/esterified celluloses)
        if 1720.0 <= wn <= 1755.0 and _LINTER_CEL_ESTER_RE.search(assign) and not _LINTER_CEL_ESTER_EX_RE.search(assign):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "medium", "code": "NATIVE_CELLULOSE_CARBONYL_1740",
                "assignment": assign,
                "message_en": "Unmodified cellulose has no ester C=O at ~1735 cm-1; this band belongs to hemicellulose xylan acetyls, pectin esters, or waxes.",
                "message_tr": "Modifiye edilmemiş selülozda ~1735 cm⁻¹ ester C=O yoktur; bu bant hemiselüloz ksilan, pektin veya mum esterlerine aittir.",
            })

        # Rule 8: Faix 1116 typo / 1370 citation mutation
        if 1110.0 <= wn <= 1122.0 and _LINTER_FAIX_TYPO_RE.search(assign):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "FAIX_1116_TYPO",
                "assignment": assign,
                "message_en": "Known transcription typo: Faix (1991) conjugated HGS ester band is at 1166 cm-1, not 1116 cm-1.",
                "message_tr": "Bilinen aktarım hatası: Faix (1991) konjuge HGS ester bandı 1116 cm⁻¹ değil 1166 cm⁻¹'dedir.",
            })
        if 1355.0 <= wn <= 1385.0 and _LINTER_OMe_MUTATION_RE.search(assign):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "medium", "code": "FAIX_1370_MUTATION",
                "assignment": assign,
                "message_en": "Known citation-chain mutation: ~1370 cm-1 is aliphatic C-H bending (not stretching) in CH3 (not in OMe) and phenolic O-H bending.",
                "message_tr": "Bilinen atıf-zinciri mutasyonu: ~1370 cm⁻¹ CH₃ (OMe değil) alifatik C–H eğilmesi ve fenolik O–H eğilmesidir (gerilme değil).",
            })

        # Rule 9: Lignin ~1510 cm-1 aromatic skeletal band misassigned as C=O / amide / amine
        if (
            1495.0 <= wn <= 1525.0
            and _LINTER_LIGNIN1510_WRONG_RE.search(assign)
            and not _LINTER_LIGNIN1510_OK_RE.search(assign)
            and not _LINTER_LIGNIN1510_OK_RE.search(fc)
        ):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "LIGNIN_1510_WRONG_BOND",
                "assignment": assign,
                "message_en": "~1510 cm-1 in lignocellulose is lignin aromatic skeletal C=C ring stretching, not a carbonyl C=O or amide/amine band (unless explicitly N-rich/proteinaceous).",
                "message_tr": "Lignoselülozda ~1510 cm⁻¹ lignin aromatik iskelet C=C halka gerilmesidir; karbonil C=O veya amid/amin değildir.",
            })

        # Rule 10: Carbohydrate C-O (~1020-1070 cm-1) misprinted as C=O carbonyl
        if (
            1020.0 <= wn <= 1070.0
            and _LINTER_CARB_CO_WRONG_RE.search(assign)
            and not _LINTER_CARB_CO_OK_RE.search(assign)
        ):
            flags.append({
                "row": row_no, "wn_cm1": wn, "severity": "high", "code": "CARB_CO_AS_CARBONYL",
                "assignment": assign,
                "message_en": "1020-1070 cm-1 is carbohydrate C-O single-bond stretching, not a C=O carbonyl stretch (~1740-1650 cm-1).",
                "message_tr": "1020–1070 cm⁻¹ karbonhidrat C–O tek bağ gerilmesidir; C=O karbonil gerilmesi (~1740–1650 cm⁻¹) değildir.",
            })

    # Table-level metadata & rounding diagnostics
    table_warnings: List[Dict[str, str]] = []
    if sm in ("", "unspecified"):
        table_warnings.append({
            "code": "MISSING_SAMPLING_MODE",
            "message_en": "Optical sampling mode (ATR-Diamond / KBr / DRIFTS) is unspecified. Specify it explicitly because ATR shifts strong O-H (-58 cm-1 paper-weighted median) and C-O (-6 cm-1) bands relative to KBr.",
            "message_tr": "Optik örnekleme modu (ATR-Elmas / KBr / DRIFTS) belirtilmemiş. ATR, KBr'ye göre O–H (−58 cm⁻¹ makale-ağırlıklı medyan) ve C–O (−6 cm⁻¹) bantlarını kaydırdığı için açıkça raporlanmalıdır.",
        })

    n_rows = len(parsed_rows)
    heaping_pct = round(100.0 * round05 / non_range_rows, 1) if non_range_rows > 0 else 0.0
    if non_range_rows >= 6 and heaping_pct >= 55.0:
        table_warnings.append({
            "code": "TERMINAL_DIGIT_HEAPING",
            "message_en": "%.1f%% of tabulated wavenumbers end in 0 or 5 (expected ~20%% for raw instrument readouts), suggesting rounded textbook values rather than measured peak maxima." % heaping_pct,
            "message_tr": "Tablodaki dalga sayılarının %%%.1f'i 0 veya 5 ile bitiyor (ham cihaz okuması ~%%20); ölçülen pikler yerine yuvarlanmış literatür değerleri kullanılmış olabilir." % heaping_pct,
        })

    # Simple blind modality guess from table peaks alone
    table_mode_hint = "inconclusive"
    if oh_wns:
        oh_med = sorted(oh_wns)[len(oh_wns) // 2]
        if oh_med <= 3365.0:
            table_mode_hint = "ATR_likely"
        elif oh_med >= 3395.0:
            table_mode_hint = "KBr_likely"
    elif co_wns:
        co_med = sorted(co_wns)[len(co_wns) // 2]
        if co_med <= 1034.0:
            table_mode_hint = "ATR_likely"
        elif co_med >= 1046.0:
            table_mode_hint = "KBr_likely"

    return {
        "rows_parsed": n_rows,
        "error_count": len(flags),
        "high_severity_count": sum(1 for f in flags if f["severity"] == "high"),
        "terminal_digit_05_pct": heaping_pct,
        "blind_table_modality_hint": table_mode_hint,
        "flags": flags,
        "table_warnings": table_warnings,
        "passed": (len(flags) == 0),
    }
