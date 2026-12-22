"""Pure-Python stdlib FTIR Metrology, Uncertainty (JCGM 100:2008 GUM), ASTM E1421
Self-Calibration, and Single-Source Provenance Contract for EZFTIR v0.5.1.

Zero external dependencies (Python 3.9+ stdlib only).
"""

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import ENGINE_NAME, VERSION

# ---------------------------------------------------------------------------
# 1. Single-Source-of-Truth Provenance Contract (closes P-01 .. P-10)
# ---------------------------------------------------------------------------
PROVENANCE_CONTRACT: Dict[str, Any] = {
    "engine_name": ENGINE_NAME,
    "engine_version": VERSION,
    "db_schema_version": "4.0.4",
    "asls_default_lambda": 1e6,
    "asls_default_p": 0.01,
    "asls_default_max_iter": 15,
    "asls_default_tol": 1e-6,
    "asls_metric": "sobolev_h2_nonuniform_divided_difference",
    "abeles_45_tol_deg": 1e-6,
    "off45_solver": "safeguarded_anderson_m3_residual_monotone",
    "off45_linear_solver": "regularized_normal_equations_partial_pivot_gaussian",
    "off45_acceptance_metric": "l2_squared_residual_monotone",
    "off45_rs_clip_range": [1e-8, 1.0],
    "off45_default_max_iter": 30,
    "off45_hard_max_iter": 40,
    "off45_residual_tol_inf": 1e-6,
    "kk_symmetry": "atr_anti_hermitian_odd_u_even_phi",
    "sellmeier_valid_min_cm1": {
        "diamond": 400.0,
        "znse": 650.0,
        "ge": 650.0,
    },
    "sellmeier_sources": {
        "diamond": "Peter (1923, Z. Phys. 15, 358-368; UV-Vis 226-644 nm extrapolated to mid-IR; ~0.005 above Edwards & Ochoa 1981 at 10-25 um)",
        "znse": "Tatian (1984, Appl. Opt. 23, 4477), valid >= 650 cm-1",
        "ge": "Barnes & Piltch (1979, JOSA 69, 178-180, fitted to Icenogle et al. 1976 2.5-13.5 um data; consistent with Li 1980, JPCRD 9, 561; extrapolated to 650 cm-1 / 15.38 um)",
    },
    "table_linter_wn_range_cm1": [380.0, 4050.0],
    "carb_co_rule_window_cm1": [1020.0, 1070.0],
    "spectral_guard_thresholds": {
        "g1_phi_lc_non_cellulosic": 0.85,
        "g1_phi_cond_char": 0.70,
        "g1_phi_lc_char_coupled": 0.70,
        "g5_acetyl_phi_co": 0.55,
        "g5_acetyl_r1235_1055": 0.12,
        "g6_wax_h2920_h2900": 1.18,
        "g6_wax_h2850_h2900": 0.65,
    },
    "gum_defaults": {
        "u_alpha_l": 0.049363,  # (0.362 - 0.191) / sqrt(12)
        "k_95": 1.96,
    },
    # Official NIST SRM 1921b Certificate Table 4 certified band minimum wavenumbers (in vacuum, cm-1)
    "nist_srm_1921b_bands_cm1": [
        3025.99, 2849.48, 1601.29, 1582.98, 1154.50, 1028.27, 906.63
    ],
}


def get_provenance_contract() -> Dict[str, Any]:
    """Return an immutable-like shallow copy of the runtime provenance contract."""
    return dict(PROVENANCE_CONTRACT)


# ---------------------------------------------------------------------------
# 2. Fast Pure-Python Analytic Type-A/B GUM Propagation (JCGM 100:2008, <1 ms)
# ---------------------------------------------------------------------------
def _ratio_uc(num: float, den: float, u_num: float, u_den: float) -> Optional[float]:
    if den <= 1e-12:
        return None
    val = num / den
    return math.sqrt((u_num / den) ** 2 + (val * u_den / den) ** 2)


def _simplex2_uc(a: float, b: float, u_a: float, u_b: float) -> Optional[float]:
    s = a + b
    if s <= 1e-12:
        return None
    s2 = s * s
    da = b / s2
    db = -a / s2
    return math.sqrt((da * u_a) ** 2 + (db * u_b) ** 2)


def _simplex3_uc(a: float, b: float, c: float, u_a: float, u_b: float, u_c: float) -> Optional[float]:
    s = a + b + c
    if s <= 1e-12:
        return None
    s2 = s * s
    da = (b + c) / s2
    db = -a / s2
    dc = -a / s2
    return math.sqrt((da * u_a) ** 2 + (db * u_b) ** 2 + (dc * u_c) ** 2)


def analytic_gum_propagate(
    phase_simplex: Dict[str, Any],
    loi_star: Dict[str, Any],
    sigma_hf: Optional[float] = None,
    u_alpha_l: float = 0.049363,
    k_95: float = 1.96,
) -> Dict[str, Any]:
    """Closed-form JCGM 100:2008 first-order Type-A/B GUM propagation (< 1 ms pure Python).

    Propagates high-frequency photometric noise (sigma_hf, Type A; chord-height factor sqrt(1.5))
    and lignin overlap stoichiometry uncertainty (u_alpha_l = (0.362 - 0.191)/sqrt(12), Type B)
    into combined standard uncertainty u_c and expanded 95% uncertainty U_95 = 1.96 * u_c.
    """
    ph_comp = phase_simplex.get("components") or {}
    lo_diag = loi_star.get("diagnostics") or {}

    if sigma_hf is None:
        raw_candidates = (
            ph_comp.get("sigma_hf_raw"),
            lo_diag.get("sigma_hf_raw"),
            ph_comp.get("sigma_hf"),
            lo_diag.get("sigma_hf"),
            lo_diag.get("quantization_step_abs"),
        )
        chosen_sigma: Optional[float] = None
        for cand in raw_candidates:
            if cand is not None:
                c_val = float(cand)
                if math.isfinite(c_val) and c_val > 0.0:
                    chosen_sigma = c_val
                    break
        sigma_hf = chosen_sigma if chosen_sigma is not None else 0.0005
    sigma_hf = max(1e-12, float(sigma_hf))
    # Local chord height subtracts interpolated flank baseline from peak -> variance factor ~1.5
    u_h = sigma_hf * math.sqrt(1.5)

    def _entry(val: Optional[float], uc: Optional[float], notes: str, non_negative: bool = True) -> Dict[str, Any]:
        if val is None or uc is None or not math.isfinite(uc):
            return {"value": val, "u_c": None, "U_95": None, "available": False, "source": notes}
        v_f = float(val)
        lo_ci = v_f - k_95 * uc
        hi_ci = v_f + k_95 * uc
        if non_negative:
            lo_ci = max(0.0, lo_ci)
        return {
            "value": round(v_f, 4),
            "u_c": round(float(uc), 5),
            "U_95": round(float(k_95 * uc), 5),
            "ci95": [round(lo_ci, 4), round(hi_ci, 4)],
            "available": True,
            "source": notes,
        }

    # Phase simplex axes (exact 2-term & 3-term simplex formulas matching physics.py)
    a1510 = ph_comp.get("A_1510")
    a1158 = ph_comp.get("A_1158")
    a1600 = ph_comp.get("A_1600")
    a1735 = ph_comp.get("A_1735")

    uc_lc = _simplex2_uc(a1510, a1158, u_h, u_h) if (a1510 is not None and a1158 is not None) else None
    uc_cond = (
        _simplex3_uc(a1600, a1510, a1158, u_h, u_h, u_h)
        if (a1600 is not None and a1510 is not None and a1158 is not None)
        else None
    )
    uc_co = (
        _simplex3_uc(a1735, a1510, a1158, u_h, u_h, u_h)
        if (a1735 is not None and a1510 is not None and a1158 is not None)
        else None
    )

    # LOI, LOI*, TCI
    a1429 = lo_diag.get("A_1429")
    a897 = lo_diag.get("A_897")
    a1372 = lo_diag.get("A_1372")
    a2900 = lo_diag.get("A_2900")
    a1510_loi = lo_diag.get("A_1510") if lo_diag.get("A_1510") is not None else a1510
    alpha_l = float(loi_star.get("alpha_l_tight") or 0.191)

    uc_loi = (
        _ratio_uc(a1429, a897, u_h, u_h)
        if (loi_star.get("loi_classic") is not None and a1429 is not None and a897 is not None)
        else None
    )

    uc_loi_star = None
    loi_star_shares: Dict[str, float] = {}
    loi_star_boundary_clamped = False
    if (
        loi_star.get("loi_star") is not None
        and a1429 is not None
        and a897 is not None
        and a897 > 1e-12
    ):
        a1510_v = float(a1510_loi if a1510_loi is not None else 0.0)
        raw_num = a1429 - alpha_l * a1510_v
        if raw_num <= 0.0:
            loi_star_boundary_clamped = True
            uc_loi_star = 0.0
            loi_star_shares = {}
        else:
            d_1429 = 1.0 / a897
            d_1510 = -alpha_l / a897
            d_897 = -raw_num / (a897 * a897)
            d_al = -a1510_v / a897
            v_phot = (d_1429 * u_h) ** 2 + (d_1510 * u_h) ** 2 + (d_897 * u_h) ** 2
            v_al = (d_al * u_alpha_l) ** 2
            v_tot = v_phot + v_al
            uc_loi_star = math.sqrt(v_tot)
            if v_tot > 1e-24:
                loi_star_shares = {
                    "alpha_L_pct": round(100.0 * v_al / v_tot, 1),
                    "photometric_sigma_hf_pct": round(100.0 * v_phot / v_tot, 1),
                }

    uc_tci = (
        _ratio_uc(a1372, a2900, u_h, u_h)
        if (loi_star.get("tci_classic") is not None and a1372 is not None and a2900 is not None)
        else None
    )

    return {
        "standard": "JCGM 100:2008 (GUM) first-order analytical propagation (independent-input assumption)",
        "coverage_factor_k": k_95,
        "inputs": {
            "sigma_hf": round(sigma_hf, 6) if sigma_hf >= 1e-5 else float("%.6g" % sigma_hf),
            "u_chord_height": round(u_h, 6) if u_h >= 1e-5 else float("%.6g" % u_h),
            "u_alpha_l": round(u_alpha_l, 6),
        },
        "phi_lc": _entry(phase_simplex.get("phi_lc"), uc_lc, "Type-A sigma_hf"),
        "phi_cond": _entry(phase_simplex.get("phi_cond"), uc_cond, "Type-A sigma_hf"),
        "phi_co": _entry(phase_simplex.get("phi_co"), uc_co, "Type-A sigma_hf"),
        "loi_classic": _entry(loi_star.get("loi_classic"), uc_loi, "Type-A sigma_hf"),
        "loi_star": {
            **_entry(loi_star.get("loi_star"), uc_loi_star, "Type-A sigma_hf + Type-B u(alpha_L)"),
            "variance_shares": loi_star_shares,
            "boundary_clamped": loi_star_boundary_clamped,
        },
        "tci_classic": _entry(loi_star.get("tci_classic"), uc_tci, "Type-A sigma_hf"),
    }


# ---------------------------------------------------------------------------
# 3. ASTM E1421-99(2021) Self-Calibration (Passive CO2 + NIST SRM 1921b Polystyrene)
# ---------------------------------------------------------------------------
def _interp_uniform(xs: Sequence[float], ys: Sequence[float], lo: float, hi: float, step: float = 0.5) -> Tuple[List[float], List[float]]:
    n_pts = int(round((hi - lo) / step)) + 1
    gx = [lo + i * step for i in range(n_pts)]
    gy: List[float] = []
    j = 0
    ns = len(xs)
    for xq in gx:
        while j + 1 < ns and xs[j + 1] < xq:
            j += 1
        if j + 1 < ns and xs[j + 1] > xs[j]:
            t = (xq - xs[j]) / (xs[j + 1] - xs[j])
            gy.append(float(ys[j]) + t * (float(ys[j + 1]) - float(ys[j])))
        else:
            gy.append(float(ys[j]))
    return gx, gy


def astm_e1421_self_check(
    xs: Sequence[float],
    ys: Sequence[float],
    mode: str = "auto",
) -> Dict[str, Any]:
    """ASTM E1421-99(2021) Level-Zero spectrometer diagnostics (pure Python).

    - mode="auto": passive atmospheric CO2 (2360.5 / 2340.5 cm-1) sub-pixel cross-correlation
      with strict SNR > 5 and r_max > 0.75 gate (returns NOT_OBSERVABLE on dry purged spectra,
      zero false alarms) + 2000-2200 cm-1 100%-line RMS noise.
    - mode="polystyrene": verifies NIST SRM 1921b certified polystyrene film bands (540-3125 cm-1).
    """
    if len(xs) < 20:
        return {"available": False, "status": "INSUFFICIENT_POINTS"}

    # Ensure ascending order
    if xs[0] > xs[-1]:
        xs = list(reversed(xs))
        ys = list(reversed(ys))

    # Photometric quiet-window RMS noise (2000-2200 cm-1, excluding diamond/CO2 if possible -> 2480-2680 fallback)
    q_pts = [float(y) for x, y in zip(xs, ys) if 2480.0 <= x <= 2680.0]
    if len(q_pts) < 10:
        q_pts = [float(y) for x, y in zip(xs, ys) if 2000.0 <= x <= 2200.0]
    rms_noise = None
    if len(q_pts) >= 5:
        d2 = [abs(q_pts[i + 1] - 2.0 * q_pts[i] + q_pts[i - 1]) for i in range(1, len(q_pts) - 1)]
        d2.sort()
        rms_noise = round(1.4826 * d2[len(d2) // 2] / math.sqrt(6.0), 6)

    if mode.strip().lower() == "polystyrene":
        certified = PROVENANCE_CONTRACT["nist_srm_1921b_bands_cm1"]
        matched: List[Dict[str, Any]] = []
        shifts: List[float] = []
        for ref_wn in certified:
            if ref_wn < xs[0] + 15.0 or ref_wn > xs[-1] - 15.0:
                continue
            idxs = [i for i, x in enumerate(xs) if ref_wn - 12.0 <= x <= ref_wn + 12.0]
            if len(idxs) < 5:
                continue
            best_i = max(idxs[1:-1], key=lambda i: ys[i])
            local_min = min(float(ys[i]) for i in idxs)
            if float(ys[best_i]) - local_min < 0.005:
                continue
            obs_wn = float(xs[best_i])
            if 0 < best_i < len(xs) - 1:
                y0, y1, y2 = float(ys[best_i - 1]), float(ys[best_i]), float(ys[best_i + 1])
                den = y0 - 2.0 * y1 + y2
                if abs(den) > 1e-12:
                    off = max(-0.5, min(0.5, 0.5 * (y0 - y2) / den))
                    step_loc = 0.5 * (float(xs[best_i + 1]) - float(xs[best_i - 1]))
                    obs_wn = float(xs[best_i]) + off * step_loc
            delta = obs_wn - ref_wn
            shifts.append(delta)
            matched.append({
                "certified_cm1": ref_wn,
                "observed_cm1": round(obs_wn, 3),
                "shift_cm1": round(delta, 3),
                "within_1cm1": abs(delta) <= 1.0,
            })
        med_shift = round(sorted(shifts)[len(shifts) // 2], 3) if shifts else None
        max_abs = round(max(abs(s) for s in shifts), 3) if shifts else None
        min_required_bands = 4
        if len(matched) < min_required_bands:
            ps_status = "INSUFFICIENT_BANDS"
        elif max_abs is not None and max_abs <= 1.0:
            ps_status = "PASS"
        else:
            ps_status = "CHECK_CALIBRATION"
        return {
            "available": True,
            "standard": "ASTM E1421-99(2021) / NIST SRM 1921b (Table 4 vacuum band minima)",
            "mode": "polystyrene",
            "status": ps_status,
            "min_required_bands": min_required_bands,
            "matched_bands": matched,
            "median_shift_cm1": med_shift,
            "max_abs_shift_cm1": max_abs,
            "quiet_rms_noise_au": rms_noise,
        }

    # Passive atmospheric CO2 doublet check in [2250, 2450] cm-1
    if xs[0] > 2260.0 or xs[-1] < 2440.0:
        return {
            "available": True,
            "standard": "ASTM E1421-99(2021) passive atmospheric CO2 check",
            "mode": "passive_co2",
            "status": "NOT_OBSERVABLE",
            "reason": "Spectrum does not cover 2250-2450 cm-1 CO2 doublet window.",
            "est_shift_cm1": None,
            "quiet_rms_noise_au": rms_noise,
        }

    step = 0.5
    gx, sig = _interp_uniform(xs, ys, 2250.0, 2450.0, step=step)
    n_g = len(gx)
    # Remove linear baseline across [2250, 2450]
    y_start, y_end = sig[0], sig[-1]
    sig_dt = [sig[i] - (y_start + (y_end - y_start) * i / (n_g - 1)) for i in range(n_g)]

    # Canonical unresolved benchtop CO2 R/P doublet template (4 cm-1 ILS)
    tmpl = [
        math.exp(-0.5 * ((x - 2360.5) / 5.5) ** 2) + 0.85 * math.exp(-0.5 * ((x - 2340.5) / 5.5) ** 2)
        for x in gx
    ]
    t_mean = sum(tmpl) / n_g
    t_z = [v - t_mean for v in tmpl]
    t_norm = math.sqrt(sum(v * v for v in t_z))

    # Estimate local noise in sig_dt via MAD of 2nd differences
    d2 = sorted(abs(sig_dt[i + 1] - 2.0 * sig_dt[i] + sig_dt[i - 1]) for i in range(1, n_g - 1))
    loc_sigma = max(1e-7, 1.4826 * d2[len(d2) // 2] / math.sqrt(6.0))
    med_sig = sorted(sig_dt)[n_g // 2]
    amp_pos = max(sig_dt) - med_sig
    amp_neg = med_sig - min(sig_dt)
    sign_co2 = 1.0 if amp_pos >= amp_neg else -1.0
    snr = max(amp_pos, amp_neg) / loc_sigma
    sig_oriented = [sign_co2 * v for v in sig_dt]

    s_mean = sum(sig_oriented) / n_g
    s_z = [v - s_mean for v in sig_oriented]
    s_norm = math.sqrt(sum(v * v for v in s_z))
    denom = max(1e-12, s_norm * t_norm)

    lags = list(range(-10, 11))
    corrs: List[float] = []
    for lg in lags:
        acc = 0.0
        for i in range(n_g):
            j = (i + lg) % n_g
            acc += s_z[j] * t_z[i]
        corrs.append(acc / denom)

    best_k = max(range(len(lags)), key=lambda k: corrs[k])
    r_max = corrs[best_k]

    if snr > 5.0 and r_max > 0.75 and 0 < best_k < len(lags) - 1:
        y0, y1, y2 = corrs[best_k - 1], corrs[best_k], corrs[best_k + 1]
        den_p = y0 - 2.0 * y1 + y2
        off = max(-0.5, min(0.5, 0.5 * (y0 - y2) / den_p)) if abs(den_p) > 1e-12 else 0.0
        est_shift = round((lags[best_k] + off) * step, 4)
        status = "OBSERVED"
    else:
        est_shift = None
        status = "NOT_OBSERVABLE"

    return {
        "available": True,
        "standard": "ASTM E1421-99(2021) passive atmospheric CO2 check",
        "mode": "passive_co2",
        "status": status,
        "co2_polarity": ("positive_excess" if sign_co2 > 0 else "negative_purge_overcorrection") if status == "OBSERVED" else None,
        "snr": round(snr, 2),
        "r_max": round(r_max, 4),
        "est_shift_cm1": est_shift,
        "calibration_flag": (abs(est_shift) > 1.0) if est_shift is not None else False,
        "quiet_rms_noise_au": rms_noise,
    }
