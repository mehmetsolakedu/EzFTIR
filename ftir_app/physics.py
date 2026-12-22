"""Zero-dependency pure-Python physical spectroscopy engine for EZFTIR v0.5.1.

Implements first-principles optical and chemometric utilities using Python 3.9+ stdlib only:
  1. compute_phase_simplex: Universal Bounded 3-Axis Phase Space ([0,1]^3)
     coordinates (Phi_L/C, Phi_cond, Phi_C=O) with biochar NaN/None domain guards.
  2. compute_loi_star: Lignin-decontaminated crystallinity index LOI* alongside classic LOI
     and 3-tier interlocked TCI governed by six coupled spectral applicability guards
     (G1-G6: non-cellulosic/char corner, carbonate, weak-897/1429, lignin overlap,
     acetylation G5, and cuticular wax G6).
  3. inverse_fresnel_kk_atr: Mid-IR Sellmeier dispersion (Diamond/ZnSe/Ge) + exact ATR-TIR
     anti-Hermitian odd-u Kramers-Kronig phase retrieval + principal-branch complex Fresnel
     inversion + residual-monotone safeguarded Type-II Anderson Acceleration (AA(m=3)) for
     off-45 deg + pre-KK transparent-window scattering screening + full 5-channel optical
     export (n2, k2, alpha, eps_re, eps_im, nu*eps_im, Clausius-Mossotti cm_im).
  4. infer_optical_modality_hint: Heuristic optical-mode detector (ATR vs. KBr) from
     O-H peak shift, C-O fingerprint dispersion, and diamond 2-phonon window.
  5. detect_dark_matter_bands: High-information, low-modality-error diagnostic bands
     (BIO06/58/07/62/70) paired with high-distortion "zombie" band cautions (BIO41/24).
  6. audit_ftir_peak_table: Instant pre-review FTIR assignment table linter bound to the
     single-source PROVENANCE_CONTRACT.
"""

import cmath
import csv
import io
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .metrology import PROVENANCE_CONTRACT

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


def to_absorbance_asc_with_telemetry(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Tuple[List[float], List[float], Dict[str, Any]]:
    """Return sorted ascending (wavenumber_cm1, absorbance_like, telemetry) with zero silent clamping.

    Non-positive transmittance/reflectance points are omitted and counted in telemetry;
    reflectance values > 99.99% (R > 0.9999) are clamped for Kubelka-Munk stability and
    explicitly counted in telemetry['reflectance_clamped_count'] (P-05 / P-07).
    """
    pairs: List[Tuple[float, float]] = []
    nonfinite_omitted = 0
    for p in points:
        if len(p) < 2:
            continue
        x = float(p[0])
        y = float(p[1])
        if not (math.isfinite(x) and math.isfinite(y)):
            nonfinite_omitted += 1
            continue
        pairs.append((x, y))
    pairs.sort(key=lambda t: t[0])
    xs: List[float] = []
    ys: List[float] = []
    ym = (y_mode or "absorbance").strip().lower()
    refl_scale = 100.0 if (ym == "reflectance" and pairs and max(y for _, y in pairs) > 1.5) else 1.0
    nonpositive_omitted = 0
    reflectance_clamped = 0
    for x, y in pairs:
        if ym == "transmittance_pct":
            if y <= 0.0:
                nonpositive_omitted += 1
                continue
            a = -math.log10(y / 100.0)
        elif ym == "transmittance_frac":
            if y <= 0.0:
                nonpositive_omitted += 1
                continue
            a = -math.log10(y)
        elif ym == "reflectance":
            if y <= 0.0:
                nonpositive_omitted += 1
                continue
            r_raw = y / refl_scale
            if r_raw > 0.9999:
                reflectance_clamped += 1
                r = 0.9999
            else:
                r = r_raw
            a = ((1.0 - r) ** 2) / (2.0 * r)
        else:
            # absorbance, kubelka_munk, log_1_over_r
            a = y
        if math.isfinite(a):
            xs.append(x)
            ys.append(a)
    despiked = 0
    if len(ys) >= 20:
        ys, despiked = _despike_isolated_outliers(ys)
    telemetry = {
        "y_mode_input": ym,
        "nonfinite_omitted_count": nonfinite_omitted,
        "nonpositive_omitted_count": nonpositive_omitted,
        "reflectance_clamped_count": reflectance_clamped,
        "despiked_count": despiked,
    }
    return xs, ys, telemetry


def to_absorbance_asc(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Tuple[List[float], List[float]]:
    """Return sorted ascending (wavenumber_cm1, absorbance_like) lists with finite, valid points only.

    Non-positive transmittance points (%T <= 0 or T <= 0) are omitted rather than silently
    clamped to A = 4.0, matching the 'never silently clamped' Beer-Lambert contract.
    """
    xs, ys, _ = to_absorbance_asc_with_telemetry(points, y_mode)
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

    steps_raw = [xs[i + 1] - xs[i] for i in range(n - 1) if xs[i + 1] > xs[i]]
    steps = sorted(steps_raw)
    dx = steps[len(steps) // 2] if steps else 2.0
    m = max(2, min(10, int(round((0.5 * target_width_cm1) / max(0.25, dx)))))
    if 2 * m + 1 > n:
        m = max(2, (n - 1) // 2)
    weights = _savgol_quad_weights(m)

    # P-08: Route non-uniform wavenumber grids (CV > 1%) through metric-aware MGS QR regression
    mean_dx = (sum(steps_raw) / len(steps_raw)) if steps_raw else dx
    cv_dx = (
        math.sqrt(sum((d - mean_dx) ** 2 for d in steps_raw) / len(steps_raw)) / mean_dx
        if (steps_raw and mean_dx > 0.0)
        else 0.0
    )
    if cv_dx > 0.01 and (2 * m + 1) >= 5:
        from .analysis import local_polynomial_filter

        out_qr, _, _, _, _, _, _ = local_polynomial_filter(list(xs), list(ys), window=2 * m + 1, degree=2)
        out = [float(v) if v is not None else float(ys[idx]) for idx, v in enumerate(out_qr)]
    else:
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

    def _fmt_h(v: Optional[float]) -> Optional[float]:
        if v is None:
            return None
        return round(v, 5) if abs(v) >= 1e-3 or v == 0.0 else float("%.6g" % v)

    return {
        "phi_lc": phi_lc,
        "phi_cond": phi_cond,
        "phi_co": phi_co,
        "regime_code": code,
        "regime_en": r_en,
        "regime_tr": r_tr,
        "components": {
            "A_1510": _fmt_h(a1510),
            "wn_1510": round(x1510, 1) if x1510 is not None else None,
            "A_1158": _fmt_h(a1158),
            "wn_1158": round(x1158, 1) if x1158 is not None else None,
            "A_1600": _fmt_h(a1600),
            "wn_1600": round(x1600, 1) if x1600 is not None else None,
            "A_1735": _fmt_h(a1735),
            "wn_1735": round(x1735, 1) if x1735 is not None else None,
            "sigma_hf": round(sigma_eff, 6),
            "sigma_hf_raw": float(sigma_eff),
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
    a1735, _ = _local_min_baseline_height(xs, ys, 1712.0, 1756.0, 1685.0, 1712.0, 1756.0, 1785.0)
    a1372, _ = _local_min_baseline_height(xs, ys, 1358.0, 1386.0, 1340.0, 1358.0, 1386.0, 1405.0)
    a2900, _ = _local_min_baseline_height(xs, ys, 2872.0, 2940.0, 2780.0, 2840.0, 2975.0, 3030.0)
    a1235, _ = _local_min_baseline_height(xs, ys, 1210.0, 1260.0, 1175.0, 1208.0, 1265.0, 1305.0)
    a1055, _ = _local_min_baseline_height(xs, ys, 1000.0, 1085.0, 920.0, 965.0, 1175.0, 1215.0)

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

    # Coupled spectral applicability guards G1-G6: close biochar/activated-carbon corner escapes
    # while preserving carbohydrate-bearing native spruce stem wood / foliage, with TCI interlocks.
    guard_cfg = PROVENANCE_CONTRACT["spectral_guard_thresholds"]
    g1_lc_thr = float(guard_cfg["g1_phi_lc_non_cellulosic"])
    g1_char_thr = float(guard_cfg["g1_phi_cond_char"])
    g1_lc_char_thr = float(guard_cfg["g1_phi_lc_char_coupled"])
    g5_co_thr = float(guard_cfg["g5_acetyl_phi_co"])
    g5_r1235_thr = float(guard_cfg["g5_acetyl_r1235_1055"])
    g6_r2920_thr = float(guard_cfg["g6_wax_h2920_h2900"])
    g6_r2850_thr = float(guard_cfg["g6_wax_h2850_h2900"])

    eps_simplex = max(1e-7, 0.015 * (fp_span_eval if fp_span_eval > 1e-12 else 1.0), 2.5 * sigma_eff)
    phi_lc_val: Optional[float] = None
    phi_cond_val: Optional[float] = None
    phi_co_val: Optional[float] = None
    if a1510 is not None and a1158 is not None and (a1510 + a1158) >= eps_simplex:
        phi_lc_val = a1510 / (a1510 + a1158)
    if a1600 is not None and a1510 is not None and a1158 is not None and (a1600 + a1510 + a1158) >= eps_simplex:
        phi_cond_val = a1600 / (a1600 + a1510 + a1158)
    if a1735 is not None and a1510 is not None and a1158 is not None and (a1735 + a1510 + a1158) >= eps_simplex:
        phi_co_val = a1735 / (a1735 + a1510 + a1158)

    h_g1_lc = (g1_lc_thr - phi_lc_val) if phi_lc_val is not None else 0.0
    if phi_cond_val is not None:
        h_g1_char = (
            (g1_char_thr - phi_cond_val)
            if phi_lc_val is None
            else max(g1_char_thr - phi_cond_val, g1_lc_char_thr - phi_lc_val)
        )
    else:
        h_g1_char = 1.0
    non_cellulosic_domain = bool(
        (phi_lc_val is not None and h_g1_lc <= 0.0)
        or (h_g1_char <= 0.0)
    )

    # Guard 5 (Acetylation guard for TCI): ester C=O (Phi_CO >= 0.55) AND acetate C-O (A1235/A1055 >= 0.12)
    r_acet_1235 = (a1235 / a1055) if (a1235 is not None and a1055 is not None and a1055 > 1e-4) else 0.0
    phi_co_eff = phi_co_val if phi_co_val is not None else 0.0
    h_g5_acet = max(g5_co_thr - phi_co_eff, g5_r1235_thr - r_acet_1235)
    acetylation_tci_interference = bool(h_g5_acet < 0.0)

    # Guard 6 (Cuticular wax / suberin guard for TCI): sharp CH2 2920/2850 dominating 2900 cm-1 C-H
    bl_ch_l = [y for x, y in zip(xs, ys) if 2780.0 <= x <= 2820.0]
    bl_ch_r = [y for x, y in zip(xs, ys) if 2980.0 <= x <= 3030.0]
    y2920 = _interp_asc(xs, ys, 2920.0)
    y2850 = _interp_asc(xs, ys, 2850.0)
    y2900 = _interp_asc(xs, ys, 2900.0)
    if bl_ch_l and bl_ch_r and y2920 is not None and y2850 is not None and y2900 is not None:
        bl_ch = 0.5 * (min(bl_ch_l) + min(bl_ch_r))
        h2920 = max(0.0, y2920 - bl_ch)
        h2850 = max(0.0, y2850 - bl_ch)
        h2900 = max(1e-6, y2900 - bl_ch)
        h_g6_wax = max(g6_r2920_thr - (h2920 / h2900), g6_r2850_thr - (h2850 / h2900))
    else:
        h_g6_wax = 1.0
    cuticular_wax_tci_interference = bool(h_g6_wax < 0.0)

    # 3-tier TCI interlock: SUPPRESSED under G1 or G5, DEGRADED under G6, VALID otherwise
    tci_raw = round(a1372 / a2900, 4) if (a1372 is not None and a2900 is not None and a2900 >= eps) else None
    if non_cellulosic_domain:
        tci_state = "SUPPRESSED"
        tci_warning_code = "tci_suppressed_non_cellulosic"
        tci = None
    elif acetylation_tci_interference:
        tci_state = "SUPPRESSED"
        tci_warning_code = "tci_suppressed_acetyl_1375_overlap"
        tci = None
    elif tci_raw is None:
        tci_state = "UNAVAILABLE"
        tci_warning_code = "tci_missing_bands"
        tci = None
    elif cuticular_wax_tci_interference:
        tci_state = "DEGRADED"
        tci_warning_code = "tci_degraded_cuticular_wax_ch2"
        tci = tci_raw
    else:
        tci_state = "VALID"
        tci_warning_code = ""
        tci = tci_raw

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

    def _fmt_d(v: Optional[float]) -> Optional[float]:
        if v is None:
            return None
        return round(v, 5) if abs(v) >= 1e-3 or v == 0.0 else float("%.6g" % v)

    return {
        "loi_classic": loi,
        "tci_classic": tci,
        "tci_raw_unfiltered": tci_raw,
        "tci_state": tci_state,
        "tci_warning_code": tci_warning_code,
        "loi_star": loi_star,
        "loi_star_wide_alpha": loi_star_wide,
        "alpha_l_tight": alpha_l,
        "alpha_l_wide": alpha_l_wide,
        "estimated_lignin_share_at_1429": lignin_frac_1429,
        "carbonate_interference": carbonate_interference,
        "calcite_712_support": calcite_712_support,
        "non_cellulosic_domain": non_cellulosic_domain,
        "acetylation_tci_interference": acetylation_tci_interference,
        "cuticular_wax_tci_interference": cuticular_wax_tci_interference,
        "guard_margins": {
            "h_g1_lc": round(h_g1_lc, 4) if phi_lc_val is not None else None,
            "h_g1_char": round(h_g1_char, 4),
            "h_g5_acet": round(h_g5_acet, 4),
            "h_g6_wax": round(h_g6_wax, 4),
        },
        "weak_897_denominator": bool(weak_quantized_897 or carbonate_overwhelms_897 or not valid_897),
        "weak_1429_band": bool(not valid_1429),
        "loi_inversion_warning": warning,
        "warning_code": warning_code,
        "warning_en": reason_en,
        "warning_tr": reason_tr,
        "diagnostics": {
            "A_1429": _fmt_d(a1429),
            "wn_1429": round(x1429, 1) if x1429 is not None else None,
            "A_1510": _fmt_d(a1510),
            "A_1372": _fmt_d(a1372),
            "A_2900": _fmt_d(a2900),
            "A_1235": _fmt_d(a1235),
            "A_1055": _fmt_d(a1055),
            "A_897": _fmt_d(a897),
            "wn_897": round(x897, 1) if x897 is not None else None,
            "A_873": _fmt_d(a873),
            "wn_873": round(x873, 1) if x873 is not None else None,
            "A_712": _fmt_d(a712),
            "wn_712": round(x712, 1) if x712 is not None else None,
            "quantization_step_abs": round(q_step, 5),
            "sigma_hf": round(sigma_eff, 6),
            "sigma_hf_raw": float(sigma_eff),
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
# 3. Mid-IR Sellmeier + Anti-Hermitian Odd-u KK + Safeguarded Anderson ATR Solver
# ---------------------------------------------------------------------------

_FFT_PLAN_CACHE: Dict[int, Tuple[List[int], List[List[complex]], List[List[complex]]]] = {}
_RFFT_TWIDDLE_CACHE: Dict[int, Tuple[List[complex], List[complex]]] = {}


def _get_fft_plan(n: int) -> Tuple[List[int], List[List[complex]], List[List[complex]]]:
    plan = _FFT_PLAN_CACHE.get(n)
    if plan is not None:
        return plan
    bitrev = [0] * n
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        bitrev[i] = j
    fwd_stages: List[List[complex]] = []
    inv_stages: List[List[complex]] = []
    length = 2
    while length <= n:
        half = length >> 1
        ang_step = 2.0 * math.pi / length
        fwd_stages.append([complex(math.cos(-ang_step * k), math.sin(-ang_step * k)) for k in range(half)])
        inv_stages.append([complex(math.cos(ang_step * k), math.sin(ang_step * k)) for k in range(half)])
        length <<= 1
    plan = (bitrev, fwd_stages, inv_stages)
    if n <= 32768:
        _FFT_PLAN_CACHE[n] = plan
    return plan


def _get_rfft_twiddles(m: int) -> Tuple[List[complex], List[complex]]:
    tw = _RFFT_TWIDDLE_CACHE.get(m)
    if tw is not None:
        return tw
    half = m >> 1
    ang_step = 2.0 * math.pi / m
    wf = [complex(math.cos(-ang_step * k), math.sin(-ang_step * k)) for k in range(half + 1)]
    wb = [complex(math.cos(ang_step * k), math.sin(ang_step * k)) for k in range(half + 1)]
    tw = (wf, wb)
    if m <= 32768:
        _RFFT_TWIDDLE_CACHE[m] = tw
    return tw


def _fft_radix2(vec: List[complex], inverse: bool = False) -> List[complex]:
    """Iterative Cooley-Tukey radix-2 FFT (len(vec) must be a power of 2)."""
    n = len(vec)
    bitrev, fwd_stages, inv_stages = _get_fft_plan(n)
    a = [vec[idx] for idx in bitrev]
    stages = inv_stages if inverse else fwd_stages

    length = 2
    for twiddles in stages:
        half = length >> 1
        for i in range(0, n, length):
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * twiddles[k]
                a[i + k] = u + v
                a[i + k + half] = u - v
        length <<= 1

    if inverse:
        inv_n = 1.0 / n
        return [z * inv_n for z in a]
    return a


def _hilbert_real_fast(u_real: List[float]) -> List[float]:
    """Exact discrete Hilbert transform of a real power-of-2 signal using half-size packed FFT.

    Packs u[2n] + i*u[2n+1] into a length-M/2 complex FFT (2x speedup, bit-exact to <1e-14).
    """
    m = len(u_real)
    k_len = m >> 1
    wf, wb = _get_rfft_twiddles(m)

    # Pack real length-M array into length-M/2 complex array
    z_in = [complex(u_real[2 * i], u_real[2 * i + 1]) for i in range(k_len)]
    Z = _fft_radix2(z_in, inverse=False)

    # Unpack half-spectrum U[0..K], apply Hilbert multiplier (-i for 1..K-1, 0 at DC & Nyquist)
    H = [0.0j] * (k_len + 1)
    for k in range(1, k_len):
        zk = Z[k]
        zck = Z[k_len - k].conjugate()
        ek = 0.5 * (zk + zck)
        ok = -0.5j * (zk - zck)
        uk = ek + wf[k] * ok
        H[k] = complex(uk.imag, -uk.real)  # -i * U[k]

    # Pack Hermitian half-spectrum H[0..K] back into length-M/2 complex spectrum for inverse FFT
    Zp = [0.0j] * k_len
    for k in range(k_len):
        hk = H[k]
        hck = H[k_len - k].conjugate()
        ep = 0.5 * (hk + hck)
        op = 0.5 * (hk - hck) * wb[k]
        Zp[k] = ep + 1.0j * op

    zp = _fft_radix2(Zp, inverse=True)
    out = [0.0] * m
    for i in range(k_len):
        zi = zp[i]
        out[2 * i] = zi.real
        out[2 * i + 1] = zi.imag
    return out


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
    half = m // 2
    h_spec = [0.0j] * m
    for k in range(1, half):
        h_spec[k] = -1.0j * spec[k]
    for k in range(half + 1, m):
        h_spec[k] = 1.0j * spec[k]
    out = _fft_radix2(h_spec, inverse=True)
    return [z.real for z in out[pad_left : pad_left + n]]


def _canonical_crystal_name(crystal: Optional[str]) -> str:
    c = (crystal or "diamond").strip().lower()
    if "znse" in c:
        return "znse"
    if c in ("ge", "atr-ge", "germanium") or "atr-ge" in c:
        return "ge"
    if "diamond" in c or c == "c":
        return "diamond"
    raise ValueError("Unsupported ATR crystal %r (expected Diamond, ZnSe, or Ge)." % (crystal,))


def sellmeier_n1(wn_list: Sequence[float], crystal: str = "Diamond") -> List[float]:
    """Published mid-IR Sellmeier dispersion n_1(nu) for Diamond, ZnSe, and Ge.

    Sources:
      - Diamond: Peter (1923, Z. Phys. 15, 358-368; UV-Vis 226-644 nm extrapolated to mid-IR;
                 ~0.005 above Edwards & Ochoa 1981 at 10-25 um).
      - ZnSe:    Tatian (1984, Appl. Opt. 23, 4477), valid >= 650 cm-1.
      - Ge:      Barnes & Piltch (1979, JOSA 69, 178-180, fitted to Icenogle et al. 1976
                 2.5-13.5 um data; consistent with Li 1980, JPCRD 9, 561; extrapolated to 650 cm-1).
    """
    c = _canonical_crystal_name(crystal)
    out: List[float] = []
    for wn in wn_list:
        w = max(100.0, float(wn))
        lam = 10000.0 / w  # micrometers
        l2 = lam * lam
        if c == "diamond":
            n2 = 1.0 + 4.3356 * l2 / (l2 - 0.1060 * 0.1060) + 0.3306 * l2 / (l2 - 0.1750 * 0.1750)
        elif c == "znse":
            n2 = (
                1.0
                + 4.45813734 * l2 / (l2 - 0.200859853 * 0.200859853)
                + 0.467216334 * l2 / (l2 - 0.391371166 * 0.391371166)
                + 2.89566290 * l2 / (l2 - 47.1362108 * 47.1362108)
            )
        else:  # ge
            n2 = 9.28156 + 6.72880 * l2 / (l2 - 0.44105) + 0.21307 * l2 / (l2 - 3870.1)
        out.append(math.sqrt(max(1.0, n2)))
    return out


def _atr_anti_hermitian_kk_phase(
    grid_x: Sequence[float],
    rs2: Sequence[float],
    n1_arr: Sequence[float],
    n_inf: float,
    theta_deg: float,
    anchor_n2: Optional[Tuple[float, float]] = None,
) -> Tuple[List[float], int]:
    """ATR-TIR Kramers-Kronig phase retrieval via odd-extended auxiliary log-amplitude.

    Physical causal reflection obeys Hermitian symmetry r_s(-nu) = r_s*(nu) (even |r_s|);
    the positive-frequency ATR-TIR Kramers-Kronig integral
      phi_s(nu) = phi_inf(nu) - (2/pi) P int_0^inf (nu' u(nu'))/(nu'^2 - nu^2) dnu'
    is evaluated identically via the standard Hilbert transform of the odd-extended auxiliary
    signal u_odd(-nu) = -u(nu), where u(nu) = 0.5*ln(R_s(nu)) for nu > 0, giving
      phi_s(nu) = phi_inf(nu) + H[u_odd](nu).
    Never artificially pins phi_s(2050 cm-1) = phi_inf.
    """
    n = len(grid_x)
    dx = float(grid_x[1] - grid_x[0])
    n0 = max(1, int(round(grid_x[0] / dx)))
    n_pos = n0 + n
    m = 1
    target_m = max(4 * n_pos, 2 * (n_pos + 64))
    while m < target_m:
        m <<= 1
    half = m // 2

    u_buf = [0.0] * m
    u_first = 0.0
    u_last = 0.0
    for i in range(n):
        u_i = 0.5 * math.log(max(1e-12, float(rs2[i])))
        if i == 0:
            u_first = u_i
        if i == n - 1:
            u_last = u_i
        idx = n0 + i
        u_buf[idx] = u_i
        u_buf[m - idx] = -u_i

    # Smooth 48-sample odd wing tapers outside measured band
    taper_hi = min(48, max(0, half - (n0 + n) - 1))
    k_max = n0 + n - 1
    for t in range(1, taper_hi + 1):
        w = 0.5 * (1.0 + math.cos(math.pi * t / (taper_hi + 1)))
        k = k_max + t
        v = u_last * w
        u_buf[k] = v
        u_buf[m - k] = -v
    taper_lo = min(48, max(0, n0 - 1))
    for t in range(1, taper_lo + 1):
        w = 0.5 * (1.0 + math.cos(math.pi * t / (taper_lo + 1)))
        k = n0 - t
        v = u_first * w
        u_buf[k] = v
        u_buf[m - k] = -v

    h_real = _hilbert_real_fast(u_buf)

    th = math.radians(theta_deg)
    sin_t = math.sin(th)
    cos_t = math.cos(th)
    n_inf_sq = n_inf * n_inf
    phi_out: List[float] = [0.0] * n
    for i in range(n):
        n1i = n1_arr[i]
        sq = math.sqrt(max(1e-12, (n1i * sin_t) ** 2 - n_inf_sq))
        phi_inf_i = -2.0 * math.atan2(sq, n1i * cos_t)
        phi_out[i] = phi_inf_i + h_real[n0 + i]

    # Optional MSKK shift ONLY when an external verified real refractive-index anchor is provided
    if anchor_n2 is not None and len(anchor_n2) == 2:
        wn_a, n2_a = float(anchor_n2[0]), float(anchor_n2[1])
        if grid_x[0] <= wn_a <= grid_x[-1] and n2_a > 0.5:
            ia = min(range(n), key=lambda idx_k: abs(grid_x[idx_k] - wn_a))
            n1a = n1_arr[ia]
            if n2_a < n1a * sin_t - 1e-6:
                sq_a = math.sqrt((n1a * sin_t) ** 2 - n2_a * n2_a)
                phi_a_true = -2.0 * math.atan2(sq_a, n1a * cos_t)
                shift = phi_a_true - phi_out[ia]
                phi_out = [p + shift for p in phi_out]

    return phi_out, m


def _solve_small_linear(mat: List[List[float]], rhs: List[float]) -> Optional[List[float]]:
    """Pure-Python Gaussian elimination with partial pivoting for small m x m (m <= 4) systems."""
    m = len(rhs)
    a = [list(row) + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(m):
        piv = max(range(col, m), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < 1e-15:
            return None
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
        diag = a[col][col]
        for r in range(col + 1, m):
            factor = a[r][col] / diag
            for c in range(col, m + 1):
                a[r][c] -= factor * a[col][c]
    x = [0.0] * m
    for r in range(m - 1, -1, -1):
        s = a[r][m] - sum(a[r][c] * x[c] for c in range(r + 1, m))
        x[r] = s / a[r][r]
    return x


def _pre_kk_scattering_baseline_screen(
    grid_x: Sequence[float],
    a_net: Sequence[float],
    separate_baseline: bool = True,
) -> Tuple[List[float], Dict[str, Any]]:
    """Transparent-window scattering baseline detector and quadratic baseline separation before KK.

    Evaluates transparent mid-IR residuals (silent window [2000, 2500] cm-1 and
    band-free slope across [1820, 1920] -> [3780, 3980] cm-1) so genuine cellulose/biomass
    far-IR skeletal absorption at 420-480 cm-1 never triggers false baseline subtraction.
    When true scattering is detected (|r_slope_transp| > 0.015 or r_silent > 0.015 AU),
    fits B_scat(u) = b0 + b1*u + b2*u^2 over consistent transparent anchors (including
    [420, 480] only when consistent with linear extrapolation from the band-free region).
    Never applies blind single-spectrum contact-factor f_c correction.
    """
    low_range = (420.0, 480.0)
    transp_ranges = [(1820.0, 1920.0), (2480.0, 2720.0), (3780.0, 3980.0)]

    def _anchor_pt(lo: float, hi: float) -> Optional[Tuple[float, float]]:
        xs_w = [grid_x[i] for i in range(len(grid_x)) if lo <= grid_x[i] <= hi]
        ys_w = [a_net[i] for i in range(len(grid_x)) if lo <= grid_x[i] <= hi]
        if len(xs_w) < 5:
            return None
        return _percentile_sorted(sorted(xs_w), 0.5), _percentile_sorted(sorted(ys_w), 0.15)

    low_pt = _anchor_pt(*low_range)
    transp_pts = [pt for lo, hi in transp_ranges for pt in [_anchor_pt(lo, hi)] if pt is not None]

    sil_vals = sorted(a_net[i] for i in range(len(grid_x)) if 2000.0 <= grid_x[i] <= 2500.0)
    r_silent = _percentile_sorted(sil_vals, 0.5) if sil_vals else 0.0
    r_slope_transp = (
        ((transp_pts[-1][1] - transp_pts[0][1]) / max(1.0, transp_pts[-1][0] - transp_pts[0][0])) * 3600.0
        if len(transp_pts) >= 2
        else 0.0
    )
    detected = bool(abs(r_slope_transp) > 0.015 or r_silent > 0.015)

    # Decide whether low-wavenumber [420, 480] anchor represents scattering or real far-IR skeletal band
    fit_pts: List[Tuple[float, float]] = list(transp_pts)
    if low_pt is not None:
        if len(transp_pts) >= 2:
            x1, y1 = transp_pts[0]
            x2, y2 = transp_pts[-1]
            y_extrap = y1 + (y2 - y1) * ((low_pt[0] - x1) / max(1.0, x2 - x1))
            if low_pt[1] <= max(y_extrap, y1) + 0.04:
                fit_pts.insert(0, low_pt)
        else:
            fit_pts.insert(0, low_pt)

    ax = [p[0] for p in fit_pts]
    ay = [p[1] for p in fit_pts]

    a_out = list(a_net)
    applied = False
    if detected and separate_baseline:
        u_a = [(x - 400.0) / 3600.0 for x in ax]
        if len(ax) >= 3:
            # 3x3 normal equations for quadratic B_scat(u) = b0 + b1*u + b2*u^2
            ata = [[0.0] * 3 for _ in range(3)]
            aty = [0.0] * 3
            for ui, yi in zip(u_a, ay):
                row = (1.0, ui, ui * ui)
                for r in range(3):
                    aty[r] += row[r] * yi
                    for c in range(3):
                        ata[r][c] += row[r] * row[c]
            for d_i in range(3):
                ata[d_i][d_i] += 1e-12
            coef = _solve_small_linear(ata, aty)
            if coef is not None:
                b0, b1, b2 = coef
                a_out = [
                    max(
                        0.0,
                        a_net[i]
                        - max(
                            0.0,
                            b0
                            + b1 * ((grid_x[i] - 400.0) / 3600.0)
                            + b2 * (((grid_x[i] - 400.0) / 3600.0) ** 2),
                        ),
                    )
                    for i in range(len(grid_x))
                ]
                applied = True
        elif len(ax) == 2:
            du = max(1e-9, u_a[1] - u_a[0])
            b1 = (ay[1] - ay[0]) / du
            b0 = ay[0] - b1 * u_a[0]
            a_out = [
                max(0.0, a_net[i] - max(0.0, b0 + b1 * ((grid_x[i] - 400.0) / 3600.0)))
                for i in range(len(grid_x))
            ]
            applied = True

    co_vals = [a_out[i] for i in range(len(grid_x)) if 985.0 <= grid_x[i] <= 1115.0]
    co_max = max(co_vals) if co_vals else max(a_out)
    if co_max < 0.05:
        contact_tier = "low_contact_or_thin_film"
    elif co_max > 0.60:
        contact_tier = "high_absorption_saturation_risk"
    else:
        contact_tier = "nominal_contact"

    screen = {
        "r_silent_level_au": round(r_silent, 5),
        "r_slope_au_per_3600cm1": round(r_slope_transp, 5),
        "scattering_baseline_detected": detected,
        "scattering_baseline_separated": applied,
        "anchors_used": len(ax),
        "contact_risk_tier": contact_tier,
        "blind_single_spectrum_fc_correction_applied": False,
    }
    return a_out, screen


def _fresnel_atr_absorbance(
    n2_arr: Sequence[float],
    k2_arr: Sequence[float],
    n1: Any = 2.40,
    theta_deg: float = 45.0,
) -> List[float]:
    """Exact unpolarized single-bounce Fresnel ATR absorbance -log10((Rs + Rp)/2)."""
    th = math.radians(theta_deg)
    sin_t = math.sin(th)
    cos_t = math.cos(th)
    sin2_t = sin_t * sin_t
    is_seq = isinstance(n1, (list, tuple))
    out: List[float] = []
    for idx, (n2, k2) in enumerate(zip(n2_arr, k2_arr)):
        n1_i = float(n1[idx]) if is_seq else float(n1)
        n1_sq = n1_i * n1_i
        eps2 = complex(n2, max(0.0, k2)) ** 2
        rad = eps2 - n1_sq * sin2_t
        qz = cmath.sqrt(rad)
        if qz.imag < 0.0:
            qz = -qz
        n1_cos = n1_i * cos_t
        rs = (n1_cos - qz) / (n1_cos + qz)
        rp = (eps2 * cos_t - n1_i * qz) / (eps2 * cos_t + n1_i * qz)
        r_unpol = 0.5 * (abs(rs) ** 2 + abs(rp) ** 2)
        r_clamped = max(1e-6, min(1.0, r_unpol))
        out.append(-math.log10(r_clamped))
    return out


def inverse_fresnel_kk_atr(
    points: Sequence[Sequence[float]],
    y_mode: str = "absorbance",
    n1: Optional[float] = None,
    theta_deg: float = 45.0,
    n_inf: float = 1.50,
    n_iter: int = 30,
    grid_n: int = 2048,
    crystal: Optional[str] = None,
    delta_theta_deg: float = 0.0,
    tol: float = 1e-6,
    separate_scattering_baseline: bool = True,
    anchor_n2: Optional[Tuple[float, float]] = None,
) -> Dict[str, Any]:
    """Exact ATR-TIR Anti-Hermitian Odd-u Fresnel-Kramers-Kronig ATR Inversion.

    Features:
      - Mid-IR Sellmeier dispersion n1(nu) for Diamond (Peter 1923), ZnSe (Tatian 1984 >=650 cm-1),
        and Ge (Barnes & Piltch 1979 / Li 1980 >=650 cm-1), with backward-compatible scalar n1 override.
      - Exact ATR-TIR anti-Hermitian odd-u extension (u(-nu) = -u(nu)) with zero artificial
        2050 cm-1 phase pinning.
      - Principal-branch complex Fresnel inversion (Re(n_hat) >= 0) with explicit passivity-violation
        and clipping telemetry.
      - Exact 1-pass Abeles identity at theta = 45 deg, and residual-monotone safeguarded Type-II
        Anderson Acceleration (AA(m=3); Tikhonov-regularized normal equations with partial-pivoted
        Gaussian elimination, L2-squared residual acceptance, damped Picard fallback, default 30 /
        max 40 iterations) for off-45 deg angles.
      - Pre-KK transparent-window scattering baseline screening without blind f_c guesses.
      - Dimensionless converging-cone TIR spillover index Pi_7 = delta_theta / (theta - theta_c).
      - Full 5-channel optical export: n2, k2, alpha_cm1, eps_re, eps_im, nu_eps_im, and cm_im.
    """
    xs, ys, ingest_telemetry = to_absorbance_asc_with_telemetry(points, y_mode)
    if len(xs) < 40 or (xs[-1] - xs[0]) < 400.0:
        return {"available": False, "applicable": False, "reason": "Insufficient spectral range for Fresnel-KK preview."}

    if crystal is not None:
        crystal_key = _canonical_crystal_name(crystal)
        use_sellmeier = True
        crystal_label = {"diamond": "Diamond", "znse": "ZnSe", "ge": "Ge"}[crystal_key]
    elif n1 is None:
        crystal_key = "diamond"
        use_sellmeier = True
        crystal_label = "Diamond"
    else:
        crystal_key = "custom_constant"
        use_sellmeier = False
        crystal_label = "Custom(n1=%.3f)" % float(n1)

    valid_min_map = PROVENANCE_CONTRACT["sellmeier_valid_min_cm1"]
    min_valid_wn = float(valid_min_map.get(crystal_key, 400.0)) if use_sellmeier else 400.0
    crystal_cutoff_warning = bool(use_sellmeier and crystal_key in ("znse", "ge") and xs[0] < min_valid_wn)

    wn_lo = max(min_valid_wn, xs[0])
    wn_hi = min(4000.0, xs[-1])
    if (wn_hi - wn_lo) < 400.0:
        return {
            "available": False,
            "applicable": False,
            "reason": (
                "Insufficient valid spectral range above %.0f cm-1 cutoff for %s ATR crystal."
                % (min_valid_wn, crystal_label)
            ),
        }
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

    # Point-wise TIR geometry guard
    th = math.radians(theta_deg)
    sin_t = math.sin(th)
    cos_t = math.cos(th)
    sin2_t = sin_t * sin_t
    n1_arr = sellmeier_n1(grid_x, crystal_key) if use_sellmeier else [float(n1)] * grid_n
    min_n1 = min(n1_arr)
    max_n1 = max(n1_arr)
    if min_n1 <= 0.0 or sin_t <= 0.0 or cos_t <= 0.0 or n_inf >= (min_n1 * sin_t - 1e-6):
        return {
            "available": False,
            "applicable": False,
            "reason": (
                "Non-TIR ATR geometry: background index n_inf (%.3f) must be strictly below "
                "min(n1(nu))*sin(theta) (%.3f) across [%.0f, %.0f] cm-1 for total internal reflection."
                % (n_inf, min_n1 * sin_t, wn_lo, wn_hi)
            ),
        }

    # High-NA converging-cone spillover dimensionless group Pi_7 = delta_theta / (theta - theta_c)
    theta_c_deg = math.degrees(math.asin(min(0.999999, n_inf / max(1e-9, min_n1))))
    dth = max(0.0, float(delta_theta_deg))
    pi7_val = (dth / max(1e-6, theta_deg - theta_c_deg)) if dth > 0.0 else 0.0
    pi7_cone_spillover = {
        "delta_theta_deg": round(dth, 3),
        "theta_crit_deg": round(theta_c_deg, 2),
        "pi7": round(pi7_val, 4),
        "cone_bias_warning": bool(pi7_val >= 0.5),
        "subcritical_spillover_warning": bool(pi7_val >= 1.0),
    }

    # Subtract robust 2nd-percentile floor first (preserves shifted baselines & resists isolated dips)
    sorted_obs = sorted(a_obs)
    floor = sorted_obs[max(0, int(0.02 * grid_n))]
    a_net = [max(0.0, v - floor) for v in a_obs]
    a_max_raw = max(a_net)
    if a_max_raw < 1e-6:
        return {"available": False, "applicable": False, "reason": "Flat absorbance signal."}

    # Pre-KK transparent-window scattering baseline screening
    a_sep, baseline_screen_info = _pre_kk_scattering_baseline_screen(
        grid_x, a_net, separate_baseline=separate_scattering_baseline
    )
    a_max = max(a_sep)
    if a_max < 1e-6:
        a_sep = a_net
        a_max = a_max_raw
        baseline_screen_info["scattering_baseline_separated"] = False

    high_abs_warning = bool(a_max > 0.60)
    a_high_clamped_count = sum(1 for v in a_sep if v > 3.0)
    a_target = [min(3.0, v) for v in a_sep]

    r_obs_raw = [10.0 ** (-a) for a in a_target]
    r_floor_clamped_count = sum(1 for r in r_obs_raw if r < 1e-8)
    r_obs = [max(1e-8, min(1.0, r)) for r in r_obs_raw]
    rs2 = [max(1e-8, min(1.0, 0.5 * (-1.0 + math.sqrt(1.0 + 8.0 * r)))) for r in r_obs]

    n1_cos_arr = [n1i * cos_t for n1i in n1_arr]
    n1_sq_sin2_arr = [(n1i * sin_t) ** 2 for n1i in n1_arr]

    def _eval_map(rs_in: List[float]) -> Tuple[List[float], List[float], List[float], float, float, int, int, int]:
        phi, m_used = _atr_anti_hermitian_kk_phase(
            grid_x, rs_in, n1_arr, n_inf, theta_deg, anchor_n2=anchor_n2
        )
        n2_l = [0.0] * grid_n
        k2_l = [0.0] * grid_n
        t_rs = [0.0] * grid_n
        res_inf_v = 0.0
        res_l2_v = 0.0
        pv_cnt = 0
        n2_clamp_cnt = 0
        for i in range(grid_n):
            amp = math.sqrt(rs_in[i])
            p_i = phi[i]
            rs_c = complex(amp * math.cos(p_i), amp * math.sin(p_i))
            denom_rs = 1.0 + rs_c
            if abs(denom_rs) < 1e-9:
                denom_rs = 1e-9 + 0.0j
            n1_cos = n1_cos_arr[i]
            n1_sq_sin2 = n1_sq_sin2_arr[i]
            qz = n1_cos * (1.0 - rs_c) / denom_rs
            eps2 = qz * qz + n1_sq_sin2
            # Principal-branch optical root: Re(n_hat) >= 0 (NEVER flip on nk.imag < 0!)
            nk = cmath.sqrt(eps2)
            if nk.real < 0.0:
                nk = -nk
            if nk.imag < -1e-9:
                pv_cnt += 1
            if nk.real < 0.5:
                n2_clamp_cnt += 1
            n2_v = max(0.5, nk.real)
            k2_v = max(0.0, nk.imag)
            n2_l[i] = n2_v
            k2_l[i] = k2_v

            eps_c = complex(n2_v, k2_v) ** 2
            qz_c = cmath.sqrt(eps_c - n1_sq_sin2)
            if qz_c.imag < 0.0:
                qz_c = -qz_c
            n1i = n1_arr[i]
            rs_m = (n1_cos - qz_c) / (n1_cos + qz_c)
            rp_m = (eps_c * cos_t - n1i * qz_c) / (eps_c * cos_t + n1i * qz_c)
            rs_m2 = rs_m.real * rs_m.real + rs_m.imag * rs_m.imag
            rp_m2 = rp_m.real * rp_m.real + rp_m.imag * rp_m.imag
            r_mod_i = 0.5 * (rs_m2 + rp_m2)
            diff_i = abs(r_mod_i - r_obs[i])
            if diff_i > res_inf_v:
                res_inf_v = diff_i
            res_l2_v += diff_i * diff_i
            ratio_ps = rp_m2 / max(1e-12, rs_m2)
            t_rs[i] = max(1e-8, min(1.0, (2.0 * r_obs[i]) / (1.0 + ratio_ps)))
        return t_rs, n2_l, k2_l, res_inf_v, res_l2_v, pv_cnt, n2_clamp_cnt, m_used

    abeles_tol = float(PROVENANCE_CONTRACT["abeles_45_tol_deg"])
    is_abeles_45 = abs(theta_deg - 45.0) < abeles_tol
    t_rs, n2_arr, k2_arr, res_inf, res_l2, passivity_viol, n2_clamped_cnt, m_fft = _eval_map(rs2)
    iters = 1
    if not is_abeles_45:
        max_it = max(2, min(40, int(n_iter)))
        aa_m = 3
        hist_x: List[List[float]] = []
        hist_g: List[List[float]] = []
        iters = 0
        for it in range(1, max_it + 1):
            iters = it
            g = [t_rs[i] - rs2[i] for i in range(grid_n)]
            if res_inf < tol:
                break
            hist_x.append(list(rs2))
            hist_g.append(g)
            if len(hist_x) > aa_m + 1:
                hist_x.pop(0)
                hist_g.pop(0)

            accepted = False
            if len(hist_x) >= 2:
                m_k = len(hist_x) - 1
                dG = [[hist_g[j_k + 1][i] - hist_g[j_k][i] for i in range(grid_n)] for j_k in range(m_k)]
                dX = [[hist_x[j_k + 1][i] - hist_x[j_k][i] for i in range(grid_n)] for j_k in range(m_k)]
                gram = [[0.0] * m_k for _ in range(m_k)]
                rhs_aa = [0.0] * m_k
                dg_norm_sq = 1e-18
                for r_i in range(m_k):
                    dg_r = dG[r_i]
                    rhs_aa[r_i] = sum(dg_r[i] * g[i] for i in range(grid_n))
                    for c_i in range(r_i, m_k):
                        val_g = sum(dg_r[i] * dG[c_i][i] for i in range(grid_n))
                        gram[r_i][c_i] = val_g
                        gram[c_i][r_i] = val_g
                    dg_norm_sq += gram[r_i][r_i]
                reg = 1e-10 * dg_norm_sq
                for r_i in range(m_k):
                    gram[r_i][r_i] += reg
                gamma_aa = _solve_small_linear(gram, rhs_aa)
                if gamma_aa is not None:
                    rs_cand = [0.0] * grid_n
                    for i in range(grid_n):
                        corr = 0.0
                        for j_k in range(m_k):
                            corr += (dX[j_k][i] + dG[j_k][i]) * gamma_aa[j_k]
                        v_c = rs2[i] + g[i] - corr
                        rs_cand[i] = 1e-8 if v_c < 1e-8 else (1.0 if v_c > 1.0 else v_c)
                    t_c, n2_c, k2_c, rinf_c, rl2_c, pv_c, n2cl_c, m_c = _eval_map(rs_cand)
                    if rl2_c < res_l2:
                        rs2, t_rs, n2_arr, k2_arr, res_inf, res_l2, passivity_viol, n2_clamped_cnt, m_fft = (
                            rs_cand, t_c, n2_c, k2_c, rinf_c, rl2_c, pv_c, n2cl_c, m_c
                        )
                        accepted = True

            if not accepted:
                for alpha in (0.6, 0.35, 0.2, 0.1, 0.05):
                    rs_cand = [
                        max(1e-8, min(1.0, rs2[i] + alpha * g[i]))
                        for i in range(grid_n)
                    ]
                    t_c, n2_c, k2_c, rinf_c, rl2_c, pv_c, n2cl_c, m_c = _eval_map(rs_cand)
                    if rl2_c < res_l2:
                        rs2, t_rs, n2_arr, k2_arr, res_inf, res_l2, passivity_viol, n2_clamped_cnt, m_fft = (
                            rs_cand, t_c, n2_c, k2_c, rinf_c, rl2_c, pv_c, n2cl_c, m_c
                        )
                        accepted = True
                        break
                if not accepted:
                    break
        # Ensure off-45 reports at least 2 iterations when invoked on non-45 angle if converged early
        if iters == 0:
            iters = 1

    converged = bool(res_inf < tol)

    # Compute full 5-channel optical constants + Beer-linear nu*eps_im + Clausius-Mossotti cm_im
    alpha_cm1 = [0.0] * grid_n
    eps_re = [0.0] * grid_n
    eps_im = [0.0] * grid_n
    nu_eps_im = [0.0] * grid_n
    cm_im = [0.0] * grid_n
    for i in range(grid_n):
        n2_v = n2_arr[i]
        k2_v = k2_arr[i]
        w_i = grid_x[i]
        alpha_cm1[i] = 4.0 * math.pi * w_i * k2_v
        er = n2_v * n2_v - k2_v * k2_v
        ei = 2.0 * n2_v * k2_v
        eps_re[i] = er
        eps_im[i] = ei
        nu_eps_im[i] = w_i * ei
        ec = complex(er, ei)
        cm_im[i] = ((ec - 1.0) / (ec + 2.0)).imag

    # Backward-compatible transmission-equivalent absorbance A_KBr_eq(nu) ~ nu * k(nu), rescaled to a_max
    a_corr_raw = [(grid_x[i] / 1000.0) * k2_arr[i] for i in range(grid_n)]
    c_max = max(a_corr_raw) or 1.0
    rescale = a_max / c_max
    a_corr = [round(v * rescale, 5) for v in a_corr_raw]

    # Optionally smooth peak-picking view ONLY when high-frequency noise is significant (stabilizes broad O-H)
    a_net_pk, _, _, _, _ = _smooth_if_noisy(grid_x, a_net, target_width_cm1=22.0)
    a_corr_pk, _, _, _, _ = _smooth_if_noisy(grid_x, a_corr, target_width_cm1=22.0)
    nu_eps_max = max(nu_eps_im) or 1.0
    nu_eps_scaled = [v * (a_max / nu_eps_max) for v in nu_eps_im]
    nu_eps_pk, _, _, _, _ = _smooth_if_noisy(grid_x, nu_eps_scaled, target_width_cm1=22.0)

    def _interior_peak_wn(vals: Sequence[float], lo: float, hi: float, b_lo: float, b_hi: float) -> Optional[float]:
        left_pts = [(x, v) for x, v in zip(grid_x, vals) if b_lo <= x <= lo]
        right_pts = [(x, v) for x, v in zip(grid_x, vals) if hi <= x <= b_hi]
        if not left_pts or not right_pts:
            return None
        lx, ly = min(left_pts, key=lambda t: t[1])
        rx, ry = min(right_pts, key=lambda t: t[1])
        dx_s = (rx - lx) or 1.0

        idxs = [idx for idx, x in enumerate(grid_x) if lo <= x <= hi]
        if len(idxs) < 3:
            return None

        def _bc(idx: int) -> float:
            x = grid_x[idx]
            base = ly + (ry - ly) * ((x - lx) / dx_s)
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
    co_eps_im = _interior_peak_wn(nu_eps_pk, 985.0, 1115.0, 920.0, 1185.0)
    oh_obs = _interior_peak_wn(a_net_pk, 3160.0, 3540.0, 3000.0, 3700.0)
    oh_corr = _interior_peak_wn(a_corr_pk, 3160.0, 3540.0, 3000.0, 3700.0)
    oh_eps_im = _interior_peak_wn(nu_eps_pk, 3160.0, 3540.0, 3000.0, 3700.0)

    out_pts = [[round(grid_x[i], 2), a_corr[i]] for i in range(grid_n - 1, -1, -1)]
    return {
        "available": True,
        "applicable": True,
        "parameters": {
            "crystal": crystal_label,
            "sellmeier_applied": use_sellmeier,
            "n1": round(n1_arr[grid_n // 2], 5),
            "n1_range": [round(min_n1, 5), round(max_n1, 5)],
            "theta_deg": theta_deg,
            "n_inf": n_inf,
            "n_iter": iters,
            "abeles_exact_45": is_abeles_45,
            "solver": "abeles_exact_1pass" if is_abeles_45 else "safeguarded_anderson_m3_residual_monotone",
            "kk_symmetry": PROVENANCE_CONTRACT["kk_symmetry"],
            "tol_inf": tol,
            "grid_n": grid_n,
            "m_fft": m_fft,
            "grid_step_cm1": round(step, 3),
        },
        "converged": converged,
        "res_inf": float("%.3e" % res_inf),
        "passivity_violations": passivity_viol,
        "crystal_cutoff_warning": crystal_cutoff_warning,
        "high_absorption_warning": high_abs_warning,
        "pi7_cone_spillover": pi7_cone_spillover,
        "baseline_screening": baseline_screen_info,
        "clipped_points": {
            "absorbance_above_3_count": a_high_clamped_count,
            "reflectance_below_1e8_count": r_floor_clamped_count,
            "n2_below_0p5_count": n2_clamped_cnt,
            "ingest_reflectance_above_99p99_count": ingest_telemetry["reflectance_clamped_count"],
            "ingest_nonpositive_omitted_count": ingest_telemetry["nonpositive_omitted_count"],
        },
        "points": out_pts,
        "optical_constants": {
            "wavenumber_cm1": grid_x,
            "n2": n2_arr,
            "k2": k2_arr,
            "alpha_cm1": alpha_cm1,
            "eps_re": eps_re,
            "eps_im": eps_im,
            "nu_eps_im": nu_eps_im,
            "cm_im": cm_im,
        },
        "co_peak_obs_cm1": co_obs,
        "co_peak_corrected_cm1": co_corr,
        "co_shift_cm1": round(co_corr - co_obs, 1) if (co_obs is not None and co_corr is not None) else None,
        "eps_im_co_peak_cm1": co_eps_im,
        "oh_peak_obs_cm1": oh_obs,
        "oh_peak_corrected_cm1": oh_corr,
        "oh_shift_cm1": round(oh_corr - oh_obs, 1) if (oh_obs is not None and oh_corr is not None) else None,
        "eps_im_oh_peak_cm1": oh_eps_im,
        "boundary_note_en": (
            "Recovers complex optical constants (n2, k2, alpha, eps_re, eps_im) and Beer-linear nu*eps_im "
            "via exact ATR-TIR odd-u Kramers-Kronig inversion with mid-IR Sellmeier crystal dispersion; "
            "rough-solid contact geometry, high-k saturation (A > 0.60), and sub-critical cone spillover "
            "still affect absolute intensities and empirical ratios (LOI, LC1)."
        ),
        "boundary_note_tr": (
            "Orta-IR Sellmeier kristal dispersiyonu ve kesin ATR-TIR tek-u Kramers–Kronig inversiyonu ile "
            "karmaşık optik sabitleri (n2, k2, alpha, eps_re, eps_im) ve Beer-doğrusal nu*eps_im profilini "
            "geri kazanır; pürüzlü katı teması, yüksek soğurma doyumu (A > 0.60) ve alt-kritik koni sızıntısı "
            "mutlak şiddetleri ve ampirik oranları (LOI, LC1) etkilemeye devam eder."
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


_LINTER_WN_MIN, _LINTER_WN_MAX = (
    float(PROVENANCE_CONTRACT["table_linter_wn_range_cm1"][0]),
    float(PROVENANCE_CONTRACT["table_linter_wn_range_cm1"][1]),
)
_CARB_CO_MIN, _CARB_CO_MAX = (
    float(PROVENANCE_CONTRACT["carb_co_rule_window_cm1"][0]),
    float(PROVENANCE_CONTRACT["carb_co_rule_window_cm1"][1]),
)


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
        if _LINTER_WN_MIN <= a <= _LINTER_WN_MAX and _LINTER_WN_MIN <= b <= _LINTER_WN_MAX:
            return round(0.5 * (a + b), 2), True
    for m in re.finditer(r"(?<![.\d])(\d{3,4}(?:\.\d+)?)(?![.\d])", cleaned):
        v = float(m.group(1))
        if _LINTER_WN_MIN <= v <= _LINTER_WN_MAX:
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

        # Rule 10: Carbohydrate C-O (~1020-1070 cm-1) misprinted as C=O carbonyl (P-04 contract)
        if (
            _CARB_CO_MIN <= wn <= _CARB_CO_MAX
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
