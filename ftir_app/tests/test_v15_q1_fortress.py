"""Comprehensive pure-stdlib unit test suite for EZFTIR v0.5.0 (v1.5 Q1 Fortress).

Zero external dependencies (Python 3.9+ stdlib only).
Covers all v1.5 physics, numerical solvers, Sobolev-H2 AsLS, Coupled CBF Guards 1-6,
JCGM 100:2008 GUM, ASTM E1421 self-calibration, JCAMP-DX provenance, P-01..P-10 parity,
HTTP API optical parameter exposure, and pure-Python WCET budgets.
"""

import cmath
import json
import math
import time
import unittest
from urllib.error import HTTPError
from urllib.request import Request, urlopen
import threading

from ftir_app import VERSION
from ftir_app.analysis import (
    DEFAULT_ASLS_LAMBDA,
    DEFAULT_ASLS_MAX_ITER,
    _baseline_asls,
    analyze,
)
from ftir_app.db import BiomassFTIRDB
from ftir_app.formats.jcamp import export_jcamp_dx, parse_jcamp_bytes
from ftir_app.metrology import (
    PROVENANCE_CONTRACT,
    analytic_gum_propagate,
    astm_e1421_self_check,
    get_provenance_contract,
    unscented_gum_1pass,
)
from ftir_app.physics import (
    _fresnel_atr_absorbance,
    _smooth_if_noisy,
    audit_ftir_peak_table,
    compute_loi_star,
    compute_phase_simplex,
    inverse_fresnel_kk_atr,
    sellmeier_n1,
    to_absorbance_asc_with_telemetry,
)
from ftir_app.quick_interpret import run_quick_interpret
from ftir_app.readers import VALID_Y_MODES, auto_parse_spectrum_bytes
from ftir_app.server import EZFTIRServer, Handler, server_config


def _causal_lorentz(
    wn_list,
    nu0: float = 1055.0,
    gamma: float = 35.0,
    k_max: float = 0.50,
    n_inf: float = 1.50,
):
    """Exact pure-Python causal damped-Lorentz complex permittivity & optical constants."""
    lo, hi = 1e-4, 4.0
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        k_pk = 0.0
        for w in wn_list:
            if abs(w - nu0) > 120.0:
                continue
            eps = n_inf * n_inf + (mid * nu0 * nu0) / complex(nu0 * nu0 - w * w, -gamma * w)
            kv = cmath.sqrt(eps).imag
            if kv > k_pk:
                k_pk = kv
        if k_pk < k_max:
            lo = mid
        else:
            hi = mid
    s_osc = 0.5 * (lo + hi)
    n2_arr = []
    k2_arr = []
    eps_im_arr = []
    for w in wn_list:
        eps = n_inf * n_inf + (s_osc * nu0 * nu0) / complex(nu0 * nu0 - w * w, -gamma * w)
        nk = cmath.sqrt(eps)
        if nk.real < 0.0:
            nk = -nk
        n2_arr.append(nk.real)
        k2_arr.append(nk.imag)
        eps_im_arr.append(eps.imag)
    return n2_arr, k2_arr, eps_im_arr


def _parabolic_peak(xs, ys, lo: float = 950.0, hi: float = 1150.0) -> float:
    best_i = -1
    best_v = -1e99
    for i, (x, y) in enumerate(zip(xs, ys)):
        if lo <= x <= hi and y > best_v:
            best_v = y
            best_i = i
    if 0 < best_i < len(xs) - 1:
        y0, y1, y2 = ys[best_i - 1], ys[best_i], ys[best_i + 1]
        denom = y0 - 2.0 * y1 + y2
        if abs(denom) > 1e-15:
            delta = 0.5 * (y0 - y2) / denom
            dx = xs[best_i + 1] - xs[best_i]
            return xs[best_i] + delta * dx
    return xs[best_i]


def _linspace(lo: float, hi: float, n: int):
    step = (hi - lo) / (n - 1)
    return [lo + i * step for i in range(n)]


def _make_lorentz_atr_points(
    crystal: str = "Diamond",
    theta_deg: float = 45.0,
    k_max: float = 0.50,
    wn_lo: float = 400.0,
    wn_hi: float = 4000.0,
    n_pts: int = 2048,
    n_inf: float = 1.50,
    baseline_fn=None,
):
    wn = _linspace(wn_lo, wn_hi, n_pts)
    n2_true, k2_true, eps_im_true = _causal_lorentz(wn, nu0=1055.0, gamma=35.0, k_max=k_max, n_inf=n_inf)
    n1_arr = sellmeier_n1(wn, crystal)
    a_atr = _fresnel_atr_absorbance(n2_true, k2_true, n1=n1_arr, theta_deg=theta_deg)
    if baseline_fn is not None:
        a_atr = [a_atr[i] + baseline_fn(wn[i]) for i in range(n_pts)]
    pts = [[wn[i], a_atr[i]] for i in range(n_pts - 1, -1, -1)]
    return wn, n2_true, k2_true, eps_im_true, pts


class TestSellmeierAndOpticalGeometry(unittest.TestCase):
    def test_01_diamond_peter1923_sellmeier_mid_ir_values(self):
        vals = sellmeier_n1([400.0, 1055.0, 2200.0, 4000.0], "Diamond")
        self.assertAlmostEqual(vals[1], 2.3805, places=3)
        self.assertGreater(vals[3], vals[0])  # normal dispersion in mid-IR

    def test_02_znse_tatian1984_sellmeier_values_and_subcrit_discovery(self):
        vals = sellmeier_n1([400.0, 650.0, 1055.0, 4000.0], "ZnSe")
        self.assertAlmostEqual(vals[0], 2.1892, places=3)
        self.assertAlmostEqual(vals[1], 2.3624, places=3)
        # Sub-critical TIR breach at 400 cm-1 for 42 deg and n_inf=1.50
        self.assertLess(vals[0] * math.sin(math.radians(42.0)), 1.50)
        self.assertGreater(vals[1] * math.sin(math.radians(42.0)), 1.50)

    def test_03_ge_li1980_sellmeier_values_and_650_cutoff_guard(self):
        vals = sellmeier_n1([650.0, 1055.0, 4000.0], "Ge")
        self.assertGreater(vals[0], 3.99)
        self.assertLess(vals[0], 4.02)
        self.assertGreater(vals[2], 4.04)

    def test_04_znse_650_cutoff_warning_and_exclusion(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="ZnSe", theta_deg=45.0, k_max=0.30, wn_lo=400.0)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="ZnSe", theta_deg=45.0, n_inf=1.50)
        self.assertTrue(res["available"])
        self.assertTrue(res["crystal_cutoff_warning"])
        self.assertGreaterEqual(res["optical_constants"]["wavenumber_cm1"][0], 650.0)

    def test_05_pointwise_tir_rejection_near_critical_angle(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Diamond", theta_deg=45.0, k_max=0.20)
        # Critical angle for Diamond (n1~2.3805) and n_inf=1.50 is ~39.06 deg; theta=38 deg violates TIR
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=38.0, n_inf=1.50)
        self.assertFalse(res["available"])
        self.assertIn("Non-TIR", res["reason"])

    def test_06_scalar_n1_backward_compat_override(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Diamond", theta_deg=45.0, k_max=0.25)
        res = inverse_fresnel_kk_atr(pts, "absorbance", n1=2.417, theta_deg=45.0, n_inf=1.50)
        self.assertTrue(res["available"])
        self.assertFalse(res["parameters"]["sellmeier_applied"])
        self.assertAlmostEqual(res["parameters"]["n1"], 2.417, places=3)

    def test_07_pi7_converging_cone_spillover_metrics_and_warnings(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Diamond", theta_deg=45.0, k_max=0.30)
        res_clean = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0, delta_theta_deg=0.0)
        self.assertFalse(res_clean["pi7_cone_spillover"]["cone_bias_warning"])
        self.assertFalse(res_clean["pi7_cone_spillover"]["subcritical_spillover_warning"])

        res_high_na = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0, delta_theta_deg=8.0)
        self.assertGreater(res_high_na["pi7_cone_spillover"]["pi7"], 1.0)
        self.assertTrue(res_high_na["pi7_cone_spillover"]["subcritical_spillover_warning"])

    def test_08_unsupported_crystal_raises_value_error(self):
        with self.assertRaises(ValueError):
            sellmeier_n1([1000.0, 2000.0], "Sapphire_Invalid")


class TestAntiHermitianOddUKKAndPrincipalBranch(unittest.TestCase):
    def test_09_principal_branch_sqrt_eliminates_n2_0p5_cliffs(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Diamond", theta_deg=45.0, k_max=0.30)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0, n_inf=1.50)
        self.assertEqual(res["clipped_points"]["n2_below_0p5_count"], 0)
        self.assertGreater(min(res["optical_constants"]["n2"]), 1.25)

    def test_10_odd_u_kk_45deg_k015_nueps_sub_0p005_cm1(self):
        wn, n2_t, _, eps_t, pts = _make_lorentz_atr_points(k_max=0.15)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0, n_inf=1.50)
        oc = res["optical_constants"]
        pk_nueps = _parabolic_peak(oc["wavenumber_cm1"], oc["nu_eps_im"])
        self.assertLessEqual(abs(pk_nueps - 1055.0), 0.005)
        self.assertEqual(res["passivity_violations"], 0)

    def test_11_odd_u_kk_45deg_k030_nueps_sub_0p005_cm1(self):
        wn, _, _, eps_t, pts = _make_lorentz_atr_points(k_max=0.30)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0, n_inf=1.50)
        oc = res["optical_constants"]
        pk_nueps = _parabolic_peak(oc["wavenumber_cm1"], oc["nu_eps_im"])
        self.assertLessEqual(abs(pk_nueps - 1055.0), 0.005)
        h_err_pct = abs(100.0 * (max(oc["eps_im"]) - max(eps_t)) / max(eps_t))
        self.assertLess(h_err_pct, 0.2)

    def test_12_odd_u_kk_45deg_k050_n2_unpinned_at_2050_and_max_err(self):
        wn, n2_t, _, _, pts = _make_lorentz_atr_points(k_max=0.50)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0, n_inf=1.50)
        oc = res["optical_constants"]
        idx2050 = min(range(len(wn)), key=lambda i: abs(wn[i] - 2050.0))
        # Must preserve true Lorentz dispersion wing n2(2050) ~ 1.4938 (NOT pinned to 1.5000!)
        self.assertLess(oc["n2"][idx2050], 1.496)
        self.assertAlmostEqual(oc["n2"][idx2050], n2_t[idx2050], places=3)
        max_n2_err = max(abs(a - b) for a, b in zip(oc["n2"], n2_t))
        self.assertLessEqual(max_n2_err, 5e-4)

    def test_13_odd_u_kk_45deg_k080_strong_absorption_accuracy(self):
        wn, n2_t, _, eps_t, pts = _make_lorentz_atr_points(k_max=0.80)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0, n_inf=1.50)
        oc = res["optical_constants"]
        pk_nueps = _parabolic_peak(oc["wavenumber_cm1"], oc["nu_eps_im"])
        self.assertLessEqual(abs(pk_nueps - 1055.0), 0.005)
        self.assertTrue(res["converged"])

    def test_14_full_5_channel_optical_constants_and_clausius_mossotti(self):
        _, _, _, _, pts = _make_lorentz_atr_points(k_max=0.35)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)
        oc = res["optical_constants"]
        for key in ("wavenumber_cm1", "n2", "k2", "alpha_cm1", "eps_re", "eps_im", "nu_eps_im", "cm_im"):
            self.assertIn(key, oc)
            self.assertEqual(len(oc[key]), 2048)
        # Check exact identities: alpha = 4*pi*nu*k2, eps_im = 2*n2*k2
        i = 370
        self.assertAlmostEqual(
            oc["alpha_cm1"][i],
            4.0 * math.pi * oc["wavenumber_cm1"][i] * oc["k2"][i],
            places=8,
        )
        self.assertAlmostEqual(oc["eps_im"][i], 2.0 * oc["n2"][i] * oc["k2"][i], places=10)
        self.assertGreater(max(oc["cm_im"]), 0.05)

    def test_15_optional_external_mskk_anchor_shift(self):
        _, n2_t, _, _, pts = _make_lorentz_atr_points(k_max=0.30, n_inf=1.50)
        # Supply deliberate wrong n_inf=1.53 but true external refractive anchor at 2500 cm-1
        wn = _linspace(400.0, 4000.0, 2048)
        idx2500 = min(range(len(wn)), key=lambda i: abs(wn[i] - 2500.0))
        res_mskk = inverse_fresnel_kk_atr(
            pts, "absorbance", crystal="Diamond", theta_deg=45.0, n_inf=1.53,
            anchor_n2=(wn[idx2500], n2_t[idx2500]),
        )
        self.assertTrue(res_mskk["available"])
        self.assertAlmostEqual(res_mskk["optical_constants"]["n2"][idx2500], n2_t[idx2500], places=3)

    def test_16_zero_silent_clamping_telemetry_high_abs_and_reflectance(self):
        pts_r = [[4000.0 - 10.0 * i, 102.0 if i < 5 else 60.0] for i in range(100)]
        xs, ys, tel = to_absorbance_asc_with_telemetry(pts_r, "reflectance")
        self.assertEqual(tel["reflectance_clamped_count"], 5)
        self.assertEqual(len(xs), 100)

        # Absorbance > 3.0 must be explicitly counted in clipped_points
        wn = _linspace(400.0, 4000.0, 400)
        pts_hi = [[w, 3.5 if 1040.0 <= w <= 1070.0 else 0.01] for w in reversed(wn)]
        res = inverse_fresnel_kk_atr(pts_hi, "absorbance", crystal="Diamond", theta_deg=45.0, grid_n=512)
        self.assertGreater(res["clipped_points"]["absorbance_above_3_count"], 0)

    def test_17_abeles_45_exact_single_pass_residual_machine_eps(self):
        _, _, _, _, pts = _make_lorentz_atr_points(k_max=0.50, theta_deg=45.0)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)
        self.assertTrue(res["parameters"]["abeles_exact_45"])
        self.assertEqual(res["parameters"]["n_iter"], 1)
        self.assertLess(res["res_inf"], 1e-12)

    def test_18_non_uniform_noisy_smoothing_routes_to_mgs_qr(self):
        # Construct strongly non-uniform grid with HF noise > 0.2% of fp_span
        xs = sorted(
            [700.0 + 0.5 * i for i in range(100)]
            + [755.0 + 5.0 * i for i in range(100)]
            + [1260.0 + 1.0 * i for i in range(540)]
        )
        ys = [
            0.5 * math.exp(-0.5 * ((x - 1055.0) / 30.0) ** 2) + (0.015 if i % 2 == 0 else -0.015)
            for i, x in enumerate(xs)
        ]
        out, _, _, sigma_eff, smoothed = _smooth_if_noisy(xs, ys)
        self.assertTrue(smoothed)
        self.assertEqual(len(out), len(ys))
        self.assertTrue(all(math.isfinite(v) for v in out))


class TestSafeguardedAndersonOff45AndFDI(unittest.TestCase):
    def test_19_off45_diamond_40deg_k050_converges_sub_1e5(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Diamond", theta_deg=40.0, k_max=0.50)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=40.0, n_inf=1.50)
        self.assertTrue(res["converged"])
        self.assertLess(res["res_inf"], 1e-5)
        pk = _parabolic_peak(res["optical_constants"]["wavenumber_cm1"], res["optical_constants"]["nu_eps_im"])
        self.assertLessEqual(abs(pk - 1055.0), 0.01)

    def test_20_off45_diamond_42deg_k050_converges_sub_1e6(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Diamond", theta_deg=42.0, k_max=0.50)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=42.0, n_inf=1.50)
        self.assertTrue(res["converged"])
        self.assertLess(res["res_inf"], 1e-6)
        self.assertEqual(res["passivity_violations"], 0)

    def test_21_off45_znse_42deg_k050_above_650_converges(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="ZnSe", theta_deg=42.0, k_max=0.50, wn_lo=650.0)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="ZnSe", theta_deg=42.0, n_inf=1.50)
        self.assertTrue(res["converged"])
        self.assertLess(res["res_inf"], 1e-6)

    def test_22_off45_ge_60deg_k080_above_650_converges(self):
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Ge", theta_deg=60.0, k_max=0.80, wn_lo=650.0)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Ge", theta_deg=60.0, n_inf=1.50)
        self.assertTrue(res["converged"])
        self.assertLess(res["res_inf"], 1e-6)

    def test_23_off45_blaschke_subcritical_39p5_k080_honest_nonconvergence(self):
        # Kill-criterion: legal TIR n_inf but Blaschke sub-critical dispersion breach MUST NEVER lie converged=True
        _, _, _, _, pts = _make_lorentz_atr_points(crystal="Diamond", theta_deg=39.5, k_max=0.80)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=39.5, n_inf=1.50)
        self.assertTrue(res["available"])
        self.assertFalse(res["converged"])
        self.assertGreater(res["res_inf"], 1e-4)
        self.assertGreater(res["passivity_violations"], 0)

    def test_24_fdi_flat_baseline_zero_false_trigger(self):
        _, _, _, _, pts = _make_lorentz_atr_points(k_max=0.30)
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)
        self.assertFalse(res["fdi"]["scattering_baseline_detected"])
        self.assertFalse(res["fdi"]["scattering_baseline_separated"])
        self.assertFalse(res["fdi"]["blind_single_spectrum_fc_correction_applied"])

    def test_25_fdi_linear_up_0p08_separation_and_silent_window(self):
        _, _, _, _, pts = _make_lorentz_atr_points(
            k_max=0.30, baseline_fn=lambda w: 0.08 * ((w - 400.0) / 3600.0)
        )
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)
        self.assertTrue(res["fdi"]["scattering_baseline_detected"])
        self.assertTrue(res["fdi"]["scattering_baseline_separated"])
        oc = res["optical_constants"]
        pk = _parabolic_peak(oc["wavenumber_cm1"], oc["nu_eps_im"])
        self.assertLess(abs(pk - 1055.0), 0.04)
        sil = [v for w, v in zip(oc["wavenumber_cm1"], oc["nu_eps_im"]) if 2000.0 <= w <= 2500.0]
        self.assertLess(100.0 * (sum(sil) / len(sil)) / max(oc["nu_eps_im"]), 1.0)

    def test_26_fdi_linear_down_0p12_separation_and_peak_recovery(self):
        _, _, _, _, pts = _make_lorentz_atr_points(
            k_max=0.30, baseline_fn=lambda w: 0.12 * (1.0 - (w - 400.0) / 3600.0)
        )
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)
        self.assertTrue(res["fdi"]["scattering_baseline_detected"])
        self.assertTrue(res["fdi"]["scattering_baseline_separated"])
        oc = res["optical_constants"]
        pk = _parabolic_peak(oc["wavenumber_cm1"], oc["nu_eps_im"])
        self.assertLess(abs(pk - 1055.0), 0.04)
        sil = [v for w, v in zip(oc["wavenumber_cm1"], oc["nu_eps_im"]) if 2000.0 <= w <= 2500.0]
        self.assertLess(100.0 * (sum(sil) / len(sil)) / max(oc["nu_eps_im"]), 1.0)

    def test_27_fdi_mie_power_0p15_separation_and_no_blind_fc(self):
        _, _, _, _, pts = _make_lorentz_atr_points(
            k_max=0.30, baseline_fn=lambda w: 0.15 * (((w - 400.0) / 3600.0) ** 1.5)
        )
        res = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)
        self.assertTrue(res["fdi"]["scattering_baseline_detected"])
        self.assertTrue(res["fdi"]["scattering_baseline_separated"])
        self.assertFalse(res["fdi"]["blind_single_spectrum_fc_correction_applied"])
        oc = res["optical_constants"]
        pk = _parabolic_peak(oc["wavenumber_cm1"], oc["nu_eps_im"])
        self.assertLess(abs(pk - 1055.0), 0.04)
        sil = [v for w, v in zip(oc["wavenumber_cm1"], oc["nu_eps_im"]) if 2000.0 <= w <= 2500.0]
        self.assertLess(100.0 * (sum(sil) / len(sil)) / max(oc["nu_eps_im"]), 1.0)


class TestSobolevH2AsLS(unittest.TestCase):
    def test_28_asls_default_lambda_and_max_iter_contract_parity(self):
        self.assertEqual(DEFAULT_ASLS_LAMBDA, PROVENANCE_CONTRACT["asls_default_lambda"])
        self.assertEqual(DEFAULT_ASLS_MAX_ITER, PROVENANCE_CONTRACT["asls_default_max_iter"])

    def test_29_asls_uniform_grid_parity_sub_1e8_au(self):
        xs = _linspace(400.0, 4000.0, 3601)
        ys = [
            0.05 + 0.08 * ((w - 400.0) / 3600.0) + 0.45 * math.exp(-0.5 * ((w - 1055.0) / 35.0) ** 2)
            for w in xs
        ]
        b_no_x, _ = _baseline_asls(ys, lam=1e6, p=0.01, max_iter=15, x=None)
        b_with_x, _ = _baseline_asls(ys, lam=1e6, p=0.01, max_iter=15, x=xs)
        max_diff = max(abs(a - b) for a, b in zip(b_no_x, b_with_x))
        self.assertLess(max_diff, 1e-8)

    def test_30_asls_nonuniform_99x_grid_recovery_sub_0p012_au(self):
        # 99x step jump: 0.25 cm-1 dense in [900, 1200] vs ~25 cm-1 coarse elsewhere
        xs_coarse_lo = [400.0 + 25.0 * i for i in range(20)]  # 400..875
        xs_dense = [900.0 + 0.25 * i for i in range(1201)]    # 900..1200
        xs_coarse_hi = [1225.0 + 25.0 * i for i in range(112)]  # 1225..4000
        xs = xs_coarse_lo + xs_dense + xs_coarse_hi
        bl_true = [0.05 + 0.12 * ((w - 400.0) / 3600.0) ** 2 for w in xs]
        ys = [bl_true[i] + 0.60 * math.exp(-0.5 * ((xs[i] - 1055.0) / 30.0) ** 2) for i in range(len(xs))]
        b_est, _ = _baseline_asls(ys, lam=1e6, p=0.01, max_iter=15, x=xs)
        errs = [abs(b_est[i] - bl_true[i]) for i in range(len(xs)) if 950.0 <= xs[i] <= 1150.0]
        self.assertLessEqual(max(errs), 0.012)

    def test_31_asls_ascending_and_descending_grid_invariance(self):
        xs = [400.0 + 20.0 * i for i in range(25)] + [900.0 + 1.0 * i for i in range(301)] + [1220.0 + 20.0 * i for i in range(140)]
        ys = [0.04 + 0.10 * ((w - 400.0) / 3600.0) + 0.5 * math.exp(-0.5 * ((w - 1055.0) / 30.0) ** 2) for w in xs]
        b_asc, _ = _baseline_asls(ys, lam=1e6, p=0.01, max_iter=15, x=xs)
        b_desc, _ = _baseline_asls(list(reversed(ys)), lam=1e6, p=0.01, max_iter=15, x=list(reversed(xs)))
        max_diff = max(abs(a - b) for a, b in zip(b_asc, reversed(b_desc)))
        self.assertLess(max_diff, 1e-10)

    def test_32_asls_nonuniform_warning_and_metric_provenance(self):
        xs = [400.0 + 20.0 * i for i in range(25)] + [900.0 + 1.0 * i for i in range(301)] + [1220.0 + 20.0 * i for i in range(140)]
        ys = [0.05 + 0.4 * math.exp(-0.5 * ((w - 1055.0) / 30.0) ** 2) for w in xs]
        series = {"id": "nu_test", "label": "NU", "source_units": {"x": "cm-1", "y": "absorbance"}, "points": [[x, y] for x, y in zip(reversed(xs), reversed(ys))]}
        res = analyze(series, baseline_method="asls", kb_enabled=False)
        self.assertEqual(res["method"]["baseline_diagnostics"]["metric"], "sobolev_h2_nonuniform_divided_difference")
        codes = [w["code"] for w in res["warnings"]]
        self.assertIn("asls_nonuniform_grid", codes)


class TestCoupledCBFGuards1To6(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = BiomassFTIRDB()

    @classmethod
    def tearDownClass(cls):
        cls.db.close()

    def test_33_cbf_g1_closes_spec2230_activated_carbon_corner_escape(self):
        sp = self.db.get_spectrum("SPEC2230", include_points=True)
        lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
        self.assertTrue(lo["non_cellulosic_domain"])
        self.assertIsNone(lo["loi_classic"])
        self.assertIsNone(lo["loi_star"])
        self.assertIsNone(lo["tci_classic"])
        self.assertEqual(lo["tci_state"], "SUPPRESSED")
        self.assertLessEqual(lo["cbf_margins"]["h_g1_char"], 0.0)

    def test_34_cbf_g1_closes_spec2234_500c_biochar_corner_escape(self):
        sp = self.db.get_spectrum("SPEC2234", include_points=True)
        lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
        self.assertTrue(lo["non_cellulosic_domain"])
        self.assertTrue(lo["carbonate_interference"])
        self.assertIsNone(lo["loi_star"])
        self.assertIsNone(lo["tci_classic"])
        self.assertEqual(lo["tci_state"], "SUPPRESSED")

    def test_35_cbf_g1_spares_native_carbohydrate_wood_with_high_phi_cond(self):
        # Synthetic native wood with strong water/C=C 1600 (Phi_cond ~ 0.74) but intact cellulose (Phi_L/C ~ 0.25)
        wn = _linspace(600.0, 3800.0, 1601)
        ys = [
            0.02
            + 0.40 * math.exp(-0.5 * ((w - 1055.0) / 30.0) ** 2)
            + 0.09 * math.exp(-0.5 * ((w - 1158.0) / 14.0) ** 2)
            + 0.03 * math.exp(-0.5 * ((w - 1510.0) / 10.0) ** 2)
            + 0.36 * math.exp(-0.5 * ((w - 1600.0) / 18.0) ** 2)
            + 0.08 * math.exp(-0.5 * ((w - 1429.0) / 12.0) ** 2)
            + 0.06 * math.exp(-0.5 * ((w - 897.0) / 10.0) ** 2)
            + 0.07 * math.exp(-0.5 * ((w - 1372.0) / 10.0) ** 2)
            + 0.08 * math.exp(-0.5 * ((w - 2900.0) / 25.0) ** 2)
            for w in wn
        ]
        pts = [[w, y] for w, y in zip(reversed(wn), reversed(ys))]
        ph = compute_phase_simplex(pts)
        lo = compute_loi_star(pts)
        self.assertGreaterEqual(ph["phi_cond"], 0.70)
        self.assertLess(ph["phi_lc"], 0.35)
        self.assertFalse(lo["non_cellulosic_domain"])
        self.assertGreater(lo["cbf_margins"]["h_g1_char"], 0.0)
        self.assertIsNotNone(lo["loi_star"])
        self.assertEqual(lo["tci_state"], "VALID")

    def test_36_cbf_g5_suppresses_tci_on_acetylated_pine(self):
        sp = self.db.get_spectrum("SPEC0075", include_points=True)
        lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
        self.assertTrue(lo["acetylation_tci_interference"])
        self.assertIsNone(lo["tci_classic"])
        self.assertEqual(lo["tci_state"], "SUPPRESSED")
        self.assertEqual(lo["tci_warning_code"], "tci_suppressed_acetyl_1375_overlap")
        self.assertIsNotNone(lo["tci_raw_unfiltered"])

    def test_37_cbf_g6_degrades_tci_on_cuticular_wax_spruce_needle(self):
        # Find a real Norway spruce needle spectrum in DB v4.0.4
        res = self.db.search_spectra(q="needle", limit=1)
        self.assertGreater(len(res["items"]), 0)
        sp = self.db.get_spectrum(res["items"][0]["spectrum_id"], include_points=True)
        lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
        self.assertTrue(lo["cuticular_wax_tci_interference"] or lo["non_cellulosic_domain"])
        self.assertIn(lo["tci_state"], ("DEGRADED", "SUPPRESSED"))

    def test_38_cbf_clean_avicel_cellulose_valid_tci_and_positive_margins(self):
        sp = self.db.get_spectrum("SPEC0001", include_points=True)
        lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
        self.assertFalse(lo["non_cellulosic_domain"])
        self.assertFalse(lo["acetylation_tci_interference"])
        self.assertFalse(lo["cuticular_wax_tci_interference"])
        self.assertEqual(lo["tci_state"], "VALID")
        self.assertIsNotNone(lo["tci_classic"])
        self.assertIsNotNone(lo["loi_star"])
        self.assertGreater(lo["cbf_margins"]["h_g1_char"], 0.0)

    def test_39_cbf_diagnostics_export_complete_band_heights_for_gum(self):
        sp = self.db.get_spectrum("SPEC0001", include_points=True)
        lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
        ph = compute_phase_simplex(sp["points"], sp["y_mode_orig"])
        for k in ("A_1429", "A_1510", "A_1372", "A_2900", "A_897", "sigma_hf"):
            self.assertIn(k, lo["diagnostics"])
        self.assertIn("sigma_hf", ph["components"])


class TestMetrologyGUMAndASTME1421(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = BiomassFTIRDB()
        cls.avicel = cls.db.get_spectrum("SPEC0001", include_points=True)

    @classmethod
    def tearDownClass(cls):
        cls.db.close()

    def test_40_analytic_gum_propagation_speed_and_variance_shares(self):
        ph = compute_phase_simplex(self.avicel["points"], self.avicel["y_mode_orig"])
        lo = compute_loi_star(self.avicel["points"], self.avicel["y_mode_orig"])
        t0 = time.perf_counter()
        gum = analytic_gum_propagate(ph, lo)
        dt_ms = (time.perf_counter() - t0) * 1000.0
        self.assertLess(dt_ms, 5.0)
        self.assertTrue(gum["loi_star"]["available"])
        self.assertGreater(gum["loi_star"]["u_c"], 0.0)
        self.assertAlmostEqual(gum["loi_star"]["U_95"], 1.96 * gum["loi_star"]["u_c"], places=3)
        shares = gum["loi_star"]["variance_shares"]
        self.assertAlmostEqual(shares["alpha_L_pct"] + shares["photometric_sigma_hf_pct"], 100.0, delta=0.2)

    def test_41_analytic_gum_respects_suppressed_indices(self):
        sp = self.db.get_spectrum("SPEC2230", include_points=True)
        ph = compute_phase_simplex(sp["points"], sp["y_mode_orig"])
        lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
        gum = analytic_gum_propagate(ph, lo)
        self.assertFalse(gum["loi_star"]["available"])
        self.assertFalse(gum["tci_classic"]["available"])
        self.assertIsNone(gum["tci_classic"]["u_c"])

    def test_42_unscented_gum_1pass_13pt_d6_bounded_and_fast(self):
        xs, ys, _ = to_absorbance_asc_with_telemetry(self.avicel["points"], self.avicel["y_mode_orig"])
        t0 = time.perf_counter()
        ut = unscented_gum_1pass(xs, ys, crystal="Diamond", theta_deg=45.0, n_inf=1.50, m_fft=2048)
        dt_ms = (time.perf_counter() - t0) * 1000.0
        self.assertTrue(ut["available"])
        self.assertEqual(ut["n_sigma_points"], 13)
        self.assertEqual(ut["inputs_d"], 6)
        self.assertGreater(ut["co_peak_cm1"]["u_c"], 0.0)
        self.assertLess(ut["co_peak_cm1"]["u_c"], 15.0)
        self.assertLess(dt_ms, 100.0)

    def test_43_astm_e1421_passive_co2_zero_false_alarm_on_dry_spectrum(self):
        xs = _linspace(2200.0, 2500.0, 601)
        ys = [0.0005 * math.sin(1.7 * i) for i in range(len(xs))]
        chk = astm_e1421_self_check(xs, ys, mode="auto")
        self.assertEqual(chk["status"], "NOT_OBSERVABLE")
        self.assertIsNone(chk["est_shift_cm1"])

    def test_44_astm_e1421_passive_co2_drift_recovery_sub_0p15_cm1(self):
        xs = _linspace(2200.0, 2500.0, 601)
        true_shift = +0.65
        ys = [
            0.04 * (
                math.exp(-0.5 * ((x - (2360.5 + true_shift)) / 5.5) ** 2)
                + 0.85 * math.exp(-0.5 * ((x - (2340.5 + true_shift)) / 5.5) ** 2)
            )
            for x in xs
        ]
        chk = astm_e1421_self_check(xs, ys, mode="auto")
        self.assertEqual(chk["status"], "OBSERVED")
        self.assertLess(abs(chk["est_shift_cm1"] - true_shift), 0.15)

    def test_45_astm_e1421_nist_srm_1921b_polystyrene_verification(self):
        xs = _linspace(700.0, 3200.0, 2501)
        bands = PROVENANCE_CONTRACT["nist_srm_1921b_bands_cm1"]
        shift = 0.20
        ys = [
            sum(0.5 * math.exp(-0.5 * ((x - (b + shift)) / 6.0) ** 2) for b in bands)
            for x in xs
        ]
        chk = astm_e1421_self_check(xs, ys, mode="polystyrene")
        self.assertEqual(chk["status"], "PASS")
        self.assertEqual(len(chk["matched_bands"]), len(bands))
        self.assertLess(abs(chk["median_shift_cm1"] - shift), 0.10)


class TestProvenanceJCAMPAPIAndWCET(unittest.TestCase):
    def test_46_provenance_contract_parity_p01_through_p10(self):
        c = get_provenance_contract()
        self.assertEqual(c["engine_version"], VERSION)
        self.assertEqual(c["db_schema_version"], "4.0.4")
        self.assertEqual(c["asls_default_lambda"], 1e6)
        self.assertEqual(c["asls_default_max_iter"], 15)
        self.assertEqual(c["abeles_45_tol_deg"], 1e-6)
        self.assertEqual(c["table_linter_wn_range_cm1"], [380.0, 4050.0])
        self.assertEqual(c["carb_co_rule_window_cm1"], [1020.0, 1070.0])
        # Verify linter rule 10 uses exact [1020, 1070] window
        aud_in = audit_ftir_peak_table("1030,C=O carbonyl stretch")
        aud_out = audit_ftir_peak_table("1015,C=O carbonyl stretch")
        self.assertTrue(any(f["code"] == "CARB_CO_AS_CARBONYL" for f in aud_in["flags"]))
        self.assertFalse(any(f["code"] == "CARB_CO_AS_CARBONYL" for f in aud_out["flags"]))

    def test_47_jcamp_header_extraction_sampling_hint_and_jdx_roundtrip(self):
        pts = [[4000.0 - 10.0 * i, 0.05 + 0.3 * math.exp(-0.5 * ((4000.0 - 10.0 * i - 1055.0) / 30.0) ** 2)] for i in range(360)]
        jdx = export_jcamp_dx(
            pts,
            title="Spruce ATR Test",
            y_mode="absorbance",
            sampling_mode="ATR-Diamond",
            metadata={"RESOLUTION": "4 cm-1"},
        )
        self.assertIn("##YUNITS=ATTENUANCE", jdx)
        self.assertIn("##SAMPLING PROCEDURE=ATR-Diamond", jdx)
        parsed = parse_jcamp_bytes(jdx.encode("utf-8"), "spruce.jdx")
        self.assertEqual(parsed["sampling_mode_hint"], "ATR-Diamond")
        self.assertEqual(parsed["instrument_metadata"]["sampling_procedure"], "ATR-Diamond")
        self.assertEqual(parsed["n_points"], 360)
        auto = auto_parse_spectrum_bytes(jdx.encode("utf-8"), "spruce.jdx")
        self.assertEqual(auto["sampling_mode"], "ATR-Diamond")
        self.assertEqual(auto["y_mode"], "absorbance")

    def test_48_kubelka_munk_reflectance_log1r_provenance_never_falsified(self):
        for ym in ("kubelka_munk", "reflectance", "log_1_over_r"):
            self.assertIn(ym, VALID_Y_MODES)
        xs = _linspace(400.0, 4000.0, 361)
        ys_km = [0.05 + 0.6 * math.exp(-0.5 * ((w - 1055.0) / 30.0) ** 2) for w in xs]
        series_km = {
            "id": "km_test",
            "label": "DRIFTS KM",
            "source_units": {"x": "cm-1", "y": "kubelka_munk"},
            "points": [[x, y] for x, y in zip(reversed(xs), reversed(ys_km))],
        }
        res_km = analyze(series_km, target_y_mode="absorbance", kb_enabled=False)
        self.assertEqual(res_km["metrics"]["working_y_mode"], "kubelka_munk")

        ys_log1r = [0.05 + 0.4 * math.exp(-0.5 * ((w - 1055.0) / 30.0) ** 2) for w in xs]
        series_log = {
            "id": "log1r_test",
            "label": "DRIFTS log(1/R)",
            "source_units": {"x": "cm-1", "y": "log_1_over_r"},
            "points": [[x, y] for x, y in zip(reversed(xs), reversed(ys_log1r))],
        }
        res_log = analyze(series_log, target_y_mode="absorbance", kb_enabled=False)
        self.assertEqual(res_log["metrics"]["working_y_mode"], "log_1_over_r")

    def test_49_api_provenance_and_quick_interpret_off45_optical_params(self):
        cfg = server_config(0)
        srv = EZFTIRServer(("127.0.0.1", 0), Handler, cfg)
        port = srv.server_address[1]
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        try:
            # GET /api/provenance
            req = Request(f"http://127.0.0.1:{port}/api/provenance", headers={"Host": f"127.0.0.1:{port}"})
            with urlopen(req, timeout=10) as resp:
                prov = json.loads(resp.read().decode("utf-8"))
            self.assertEqual(prov["engine_version"], VERSION)
            self.assertEqual(prov["asls_default_lambda"], 1e6)

            # POST /api/quick-interpret with off-45 theta_deg, n_inf, delta_theta_deg, and opt-in UT-GUM
            payload = json.dumps({
                "spectrum_id": "SPEC0001",
                "sampling_mode": "ATR-Diamond",
                "theta_deg": 42.0,
                "n_inf": 1.50,
                "delta_theta_deg": 4.0,
                "include_unscented_gum": True,
            }).encode("utf-8")
            req2 = Request(
                f"http://127.0.0.1:{port}/api/quick-interpret",
                data=payload,
                method="POST",
                headers={"Host": f"127.0.0.1:{port}", "Content-Type": "application/json"},
            )
            with urlopen(req2, timeout=20) as resp2:
                qi = json.loads(resp2.read().decode("utf-8"))
            self.assertTrue(qi["fresnel_kk"]["available"])
            self.assertAlmostEqual(qi["fresnel_kk"]["parameters"]["theta_deg"], 42.0, places=2)
            self.assertFalse(qi["fresnel_kk"]["parameters"]["abeles_exact_45"])
            self.assertTrue(qi["fresnel_kk"]["converged"])
            self.assertIn("gum_uncertainty", qi)
            self.assertIn("optical_unscented_1pass", qi["gum_uncertainty"])
            self.assertIn("astm_e1421", qi)
            self.assertIn("jcamp_dx", qi["exports"])

            # Invalid out-of-range theta_deg rejected with 400
            bad = json.dumps({"spectrum_id": "SPEC0001", "theta_deg": 95.0}).encode("utf-8")
            req_bad = Request(
                f"http://127.0.0.1:{port}/api/quick-interpret",
                data=bad,
                method="POST",
                headers={"Host": f"127.0.0.1:{port}", "Content-Type": "application/json"},
            )
            with self.assertRaises(HTTPError) as ctx:
                urlopen(req_bad, timeout=10)
            self.assertEqual(ctx.exception.code, 400)
        finally:
            srv.shutdown()
            srv.server_close()

    def test_50_pure_python_wcet_budgets_under_100ms(self):
        _, _, _, _, pts = _make_lorentz_atr_points(k_max=0.50, theta_deg=45.0, n_pts=2048)
        # Warm FFT plan cache once
        _ = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)

        t0 = time.perf_counter()
        res_kk = inverse_fresnel_kk_atr(pts, "absorbance", crystal="Diamond", theta_deg=45.0)
        dt_kk_ms = (time.perf_counter() - t0) * 1000.0
        self.assertTrue(res_kk["available"])
        self.assertLess(dt_kk_ms, 100.0)

        xs = _linspace(400.0, 4000.0, 2048)
        ys = [0.05 + 0.4 * math.exp(-0.5 * ((w - 1055.0) / 30.0) ** 2) for w in xs]
        t0 = time.perf_counter()
        _, _ = _baseline_asls(ys, lam=1e6, p=0.01, max_iter=15, x=xs)
        dt_asls_ms = (time.perf_counter() - t0) * 1000.0
        self.assertLess(dt_asls_ms, 100.0)


if __name__ == "__main__":
    unittest.main()
