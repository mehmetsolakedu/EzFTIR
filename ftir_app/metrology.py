"""Pure-Python stdlib FTIR Metrology, Uncertainty (JCGM 100:2008 GUM), ASTM E1421
Self-Calibration, and Single-Source Provenance Contract for EZFTIR v0.5.0 (v1.5).

Zero external dependencies (Python 3.9+ stdlib only).
"""

import cmath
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
    "off45_solver": "safeguarded_anderson_m3_lyapunov_damped",
    "off45_residual_tol_inf": 1e-6,
    "kk_symmetry": "atr_anti_hermitian_odd_u_even_phi",
    "sellmeier_valid_min_cm1": {
        "diamond": 400.0,
        "znse": 650.0,
        "ge": 650.0,
    },
    "sellmeier_sources": {
        "diamond": "Peter (1923, Z. Phys. 15, 358-368); mid-IR consistent with Edwards & Ochoa (1981, JOSA 71, 607)",
        "znse": "Tatian (1984, Appl. Opt. 23, 4477), valid >= 650 cm-1",
        "ge": "Li (1980, JPCRD 9, 561), 293 K, valid 2-14 um (>= 650 cm-1)",
    },
    "table_linter_wn_range_cm1": [380.0, 4050.0],
    "carb_co_rule_window_cm1": [1020.0, 1070.0],
    "cbf_guard_thresholds": {
        "g1_phi_lc_non_cellulosic": 0.85,
        "g1_phi_cond_char": 0.70,
        "g1_phi_lc_char_coupled": 0.70,
        "g5_acetyl_phi_co": 0.55,
        "g5_acetyl_r1235_1055": 0.12,
        "g6_wax_h2920_h2900": 1.18,
        "g6_wax_h2850_h2900": 0.65,
    },
    "gum_defaults": {
        "u_n_inf": 0.025,
        "u_theta_deg": 1.0,
        "u_f_c": 0.08,
        "u_d_air_nm": 40.0,
        "u_alpha_l": 0.049363,  # (0.362 - 0.191) / sqrt(12)
        "k_95": 1.96,
    },
    "nist_srm_1921b_bands_cm1": [
        3027.1, 2850.7, 1601.4, 1583.1, 1154.3, 1028.0, 906.7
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
        sigma_hf = float(
            ph_comp.get("sigma_hf")
            or lo_diag.get("sigma_hf")
            or lo_diag.get("quantization_step_abs")
            or 0.0005
        )
    sigma_hf = max(1e-7, float(sigma_hf))
    # Local chord height subtracts interpolated flank baseline from peak -> variance factor ~1.5
    u_h = sigma_hf * math.sqrt(1.5)

    def _entry(val: Optional[float], uc: Optional[float], notes: str) -> Dict[str, Any]:
        if val is None or uc is None or not math.isfinite(uc):
            return {"value": val, "u_c": None, "U_95": None, "available": False, "source": notes}
        return {
            "value": round(float(val), 4),
            "u_c": round(float(uc), 5),
            "U_95": round(float(k_95 * uc), 5),
            "ci95": [round(float(val - k_95 * uc), 4), round(float(val + k_95 * uc), 4)],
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
    alpha_l = float(loi_star.get("alpha_l_tight") or 0.191)

    uc_loi = (
        _ratio_uc(a1429, a897, u_h, u_h)
        if (loi_star.get("loi_classic") is not None and a1429 is not None and a897 is not None)
        else None
    )

    uc_loi_star = None
    loi_star_shares: Dict[str, float] = {}
    if (
        loi_star.get("loi_star") is not None
        and a1429 is not None
        and a897 is not None
        and a897 > 1e-12
    ):
        a1510_v = float(a1510 or 0.0)
        num = max(0.0, a1429 - alpha_l * a1510_v)
        d_1429 = 1.0 / a897
        d_1510 = -alpha_l / a897
        d_897 = -num / (a897 * a897)
        d_al = -a1510_v / a897
        v_phot = (d_1429 * u_h) ** 2 + (d_1510 * u_h) ** 2 + (d_897 * u_h) ** 2
        v_al = (d_al * u_alpha_l) ** 2
        v_tot = v_phot + v_al
        uc_loi_star = math.sqrt(v_tot)
        if v_tot > 1e-18:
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
        "standard": "JCGM 100:2008 (GUM) first-order analytical propagation",
        "coverage_factor_k": k_95,
        "inputs": {
            "sigma_hf": round(sigma_hf, 6),
            "u_chord_height": round(u_h, 6),
            "u_alpha_l": round(u_alpha_l, 6),
        },
        "phi_lc": _entry(phase_simplex.get("phi_lc"), uc_lc, "Type-A sigma_hf"),
        "phi_cond": _entry(phase_simplex.get("phi_cond"), uc_cond, "Type-A sigma_hf"),
        "phi_co": _entry(phase_simplex.get("phi_co"), uc_co, "Type-A sigma_hf"),
        "loi_classic": _entry(loi_star.get("loi_classic"), uc_loi, "Type-A sigma_hf"),
        "loi_star": {
            **_entry(loi_star.get("loi_star"), uc_loi_star, "Type-A sigma_hf + Type-B u(alpha_L)"),
            "variance_shares": loi_star_shares,
        },
        "tci_classic": _entry(loi_star.get("tci_classic"), uc_tci, "Type-A sigma_hf"),
    }


# ---------------------------------------------------------------------------
# 3. Opt-In Pure-Python 13-Point (d=6) 1-Pass Unscented Transform Optical GUM
# ---------------------------------------------------------------------------
def _pure_py_fft(a: List[complex]) -> List[complex]:
    n = len(a)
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
    while length <= n:
        ang = -2.0 * math.pi / length
        wlen = complex(math.cos(ang), math.sin(ang))
        half = length >> 1
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * w
                a[i + k] = u + v
                a[i + k + half] = u - v
                w *= wlen
        length <<= 1
    return a


def unscented_gum_1pass(
    xs: Sequence[float],
    a_obs: Sequence[float],
    *,
    crystal: str = "Diamond",
    theta_deg: float = 45.0,
    n_inf: float = 1.50,
    f_c_nom: float = 0.85,
    d_air_nom_nm: float = 80.0,
    alpha_l_nom: float = 0.2765,
    sigma_hf: float = 0.0015,
    u_n_inf: float = 0.025,
    u_theta_deg: float = 1.0,
    u_f_c: float = 0.08,
    u_d_air_nm: float = 40.0,
    u_alpha_l: float = 0.049363,
    k_95: float = 1.96,
    m_fft: int = 2048,
) -> Dict[str, Any]:
    """Pure-Python 2d+1 = 13-point Julier-Uhlmann Unscented Transform (d=6) optical GUM.

    Evaluates nonlinear optical + stoichiometric uncertainty over:
      x = [n_inf, theta_deg, f_c, d_air_nm, alpha_L, z_noise]
    on a compact 500-point fingerprint grid [750, 1750] cm-1 with exact physical wavenumber
    offset n0 = round(750/dx) inside M=2048 (typical ~50 ms pure Python; <100 ms WCET).
    """
    from .physics import _hilbert_real_fast, sellmeier_n1

    if len(xs) < 20 or xs[0] > 850.0 or xs[-1] < 1650.0:
        return {"available": False, "reason": "Insufficient fingerprint range [750, 1750] cm-1 for UT-GUM."}

    wn_lo, wn_hi = max(750.0, float(xs[0])), min(1750.0, float(xs[-1]))
    n_grid = 500
    dx = (wn_hi - wn_lo) / (n_grid - 1)
    wn_l = [wn_lo + i * dx for i in range(n_grid)]
    n0_f = int(round(wn_lo / dx))
    if n0_f + n_grid >= m_fft // 2 - 4:
        m_fft = 4096

    # Linear interpolation onto uniform fingerprint grid
    a_l: List[float] = []
    j = 0
    ns = len(xs)
    for gx in wn_l:
        while j + 1 < ns and xs[j + 1] < gx:
            j += 1
        if j + 1 < ns and xs[j + 1] > xs[j]:
            t = (gx - xs[j]) / (xs[j + 1] - xs[j])
            a_l.append(max(0.0, float(a_obs[j]) + t * (float(a_obs[j + 1]) - float(a_obs[j]))))
        else:
            a_l.append(max(0.0, float(a_obs[j])))

    # Subtract local floor so reflectance is physical
    fl = sorted(a_l)[max(0, int(0.02 * n_grid))]
    r_l = [max(1e-6, min(1.0, 10.0 ** (-max(0.0, v - fl)))) for v in a_l]
    n1_l = sellmeier_n1(wn_l, crystal)

    # Deterministic pseudo-noise sign pattern (cross-OS reproducible, zero PRNG drift)
    noise_u = [math.sin(0.73 * i + 1.1) for i in range(n_grid)]

    def _eval_one(p: List[float]) -> Tuple[float, float]:
        ninf_a, th_a, fc_a, dair_a, al_a, zn = p
        fc_a = max(0.25, min(1.0, fc_a))
        dair_a = max(0.0, dair_a)
        th = math.radians(th_a)
        st, ct = math.sin(th), math.cos(th)
        # Guard TIR safety on perturbed sigma points
        min_nc = min(n1_l) * st
        ninf_a = min(ninf_a, min_nc - 0.01)

        u_buf = [0.0] * m_fft
        rs_arr = [0.0] * n_grid
        for i in range(n_grid):
            rn = min(1.0, max(1e-6, r_l[i] + zn * sigma_hf * noise_u[i]))
            rp = min(1.0, max(1e-6, (rn - (1.0 - fc_a)) / fc_a))
            sqg = math.sqrt(max(1e-9, (n1_l[i] * st) ** 2 - 1.0))
            att = math.exp(-4.0 * math.pi * wn_l[i] * (dair_a * 1e-7) * sqg)
            ap = min(3.0, max(0.0, (-math.log10(rp)) / max(0.15, att)))
            rc = 10.0 ** (-ap)
            rs_i = 0.5 * (math.sqrt(1.0 + 8.0 * rc) - 1.0)
            rs_arr[i] = rs_i
            u_i = 0.5 * math.log(max(1e-12, rs_i))
            idx = n0_f + i
            u_buf[idx] = u_i
            u_buf[m_fft - idx] = -u_i

        h_real = _hilbert_real_fast(u_buf)

        sig = [0.0] * n_grid
        for i in range(n_grid):
            n1i = n1_l[i]
            phi_d = h_real[n0_f + i]
            sq = math.sqrt(max(1e-12, (n1i * st) ** 2 - ninf_a * ninf_a))
            phi = -2.0 * math.atan2(sq, n1i * ct) + phi_d
            amp = math.sqrt(rs_arr[i])
            rs_c = complex(amp * math.cos(phi), amp * math.sin(phi))
            denom = 1.0 + rs_c
            if abs(denom) < 1e-9:
                denom = 1e-9 + 0.0j
            qz2 = n1i * ct * (1.0 - rs_c) / denom
            e2 = qz2 * qz2 + (n1i * st) ** 2
            nk = cmath.sqrt(e2)
            if nk.real < 0.0:
                nk = -nk
            n2 = max(0.5, nk.real)
            k2 = max(0.0, nk.imag)
            sig[i] = wn_l[i] * 2.0 * n2 * k2

        # Parabolic C-O peak in [990, 1090]
        best_i, best_v = -1, -1.0
        a1429, a897, a1510 = 0.0, 0.0, 0.0
        for i in range(1, n_grid - 1):
            w = wn_l[i]
            v = sig[i]
            if 990.0 <= w <= 1090.0 and v > best_v:
                best_v = v
                best_i = i
            if 1416.0 <= w <= 1442.0 and v > a1429:
                a1429 = v
            if 882.0 <= w <= 912.0 and v > a897:
                a897 = v
            if 1495.0 <= w <= 1525.0 and v > a1510:
                a1510 = v

        pk_co = wn_l[best_i] if best_i >= 0 else 1055.0
        if 0 < best_i < n_grid - 1:
            y0, y1, y2 = sig[best_i - 1], sig[best_i], sig[best_i + 1]
            den = y0 - 2.0 * y1 + y2
            if abs(den) > 1e-12:
                off = max(-0.5, min(0.5, 0.5 * (y0 - y2) / den))
                pk_co = wn_l[best_i] + off * dx
        loi_s = max(0.0, (a1429 - al_a * a1510) / max(1e-9, a897)) if a897 > 1e-9 else 0.0
        return pk_co, loi_s

    mu = [n_inf, theta_deg, f_c_nom, d_air_nom_nm, alpha_l_nom, 0.0]
    sigs = [u_n_inf, u_theta_deg, u_f_c, u_d_air_nm, u_alpha_l, 1.0]
    d = len(mu)
    kappa = 1.0
    scale = math.sqrt(d + kappa)

    pts = [list(mu)]
    wts = [kappa / (d + kappa)]
    for i in range(d):
        p_plus = list(mu)
        p_minus = list(mu)
        p_plus[i] += scale * sigs[i]
        p_minus[i] -= scale * sigs[i]
        pts.append(p_plus)
        pts.append(p_minus)
        wts.append(0.5 / (d + kappa))
        wts.append(0.5 / (d + kappa))

    ys_out = [_eval_one(p) for p in pts]
    co_vals = [v[0] for v in ys_out]
    loi_vals = [v[1] for v in ys_out]

    co_mean = sum(w * v for w, v in zip(wts, co_vals))
    co_uc = math.sqrt(sum(w * (v - co_mean) ** 2 for w, v in zip(wts, co_vals)))
    loi_mean = sum(w * v for w, v in zip(wts, loi_vals))
    loi_uc = math.sqrt(sum(w * (v - loi_mean) ** 2 for w, v in zip(wts, loi_vals)))

    # First-order factor sensitivity shares from symmetric +/- sigma pairs
    names = ["n_inf", "theta_deg", "f_c", "d_air_nm", "alpha_L", "sigma_HF"]
    co_contrib: Dict[str, float] = {}
    tot_co_sq = sum(((co_vals[1 + 2 * i] - co_vals[2 + 2 * i]) * 0.5) ** 2 for i in range(d))
    for i, nm in enumerate(names):
        delta = 0.5 * (co_vals[1 + 2 * i] - co_vals[2 + 2 * i])
        co_contrib[nm] = round(100.0 * (delta * delta) / tot_co_sq, 1) if tot_co_sq > 1e-18 else 0.0

    return {
        "available": True,
        "method": "Julier-Uhlmann 13-point (d=6) 1-pass Unscented Transform (pure Python)",
        "m_fft": m_fft,
        "inputs_d": d,
        "n_sigma_points": 2 * d + 1,
        "co_peak_cm1": {
            "mean": round(co_mean, 3),
            "u_c": round(co_uc, 3),
            "U_95": round(k_95 * co_uc, 3),
            "factor_shares_pct": co_contrib,
        },
        "loi_star_optical": {
            "mean": round(loi_mean, 4),
            "u_c": round(loi_uc, 4),
            "U_95": round(k_95 * loi_uc, 4),
        },
    }


# ---------------------------------------------------------------------------
# 4. ASTM E1421-99(2021) Self-Calibration (Passive CO2 + NIST SRM 1921b Polystyrene)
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
        return {
            "available": True,
            "standard": "ASTM E1421-99(2021) / NIST SRM 1921b",
            "mode": "polystyrene",
            "status": "PASS" if (matched and max_abs is not None and max_abs <= 1.0) else "CHECK_CALIBRATION",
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
