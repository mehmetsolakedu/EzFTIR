"""Analytical ground-truth & edge-case tests for the EZFTIR numerical analysis engine."""
import math
import unittest

from ftir_app.analysis import analyze


def _series(points, x_unit="cm-1", y_mode="absorbance", label="Synthetic"):
    return {
        "id": "test-1",
        "label": label,
        "source_label": "UnitTest",
        "filename": "test.csv",
        "sha256": None,
        "sheet": "CSV",
        "row_range": [2, len(points) + 1],
        "source_columns": {"x": "A", "y": "B"},
        "source_units": {"x": x_unit, "y": y_mode},
        "conditions": {},
        "notes": [],
        "points": points,
        "point_sha256": None,
    }


class TestAnalysisAnalyticalGroundTruth(unittest.TestCase):
    def test_exact_gaussian_peak_position_fwhm_and_derivatives_both_orders(self):
        # Single isolated Gaussian: center=1720 cm-1, amp=0.80, exact FWHM=40.0 cm-1
        center, amp, fwhm = 1720.0, 0.80, 40.0
        sigma = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))

        def g(x):
            return amp * math.exp(-0.5 * ((x - center) / sigma) ** 2)

        def g1(x):
            return g(x) * (-(x - center) / (sigma * sigma))

        def g2(x):
            u = (x - center) / sigma
            return g(x) * (u * u - 1.0) / (sigma * sigma)

        wns_desc = [2000.0 - 1.0 * k for k in range(601)]  # 2000 -> 1400
        wns_asc = list(reversed(wns_desc))

        for wns, expected_order in ((wns_desc, "strictly_decreasing"), (wns_asc, "strictly_increasing")):
            pts = [[x, g(x)] for x in wns]
            res = analyze(_series(pts), window=1, peak_min_prominence=0.05)
            self.assertEqual(res["method"]["x_order"], expected_order)
            self.assertEqual(len(res["peaks"]), 1)
            pk = res["peaks"][0]
            self.assertAlmostEqual(pk["wavenumber_cm1"], center, places=6)
            self.assertAlmostEqual(pk["intensity"], amp, places=6)
            self.assertAlmostEqual(pk["fwhm_cm1"], fwhm, delta=0.05)
            # Check exact derivative signs & values at x = 1700 (rising side) and x = 1720 (peak)
            idx_1700 = wns.index(1700.0)
            idx_1720 = wns.index(1720.0)
            self.assertAlmostEqual(res["data"]["first_derivative"][idx_1700], g1(1700.0), delta=1e-4)
            self.assertAlmostEqual(res["data"]["first_derivative"][idx_1720], 0.0, delta=1e-9)
            self.assertAlmostEqual(res["data"]["second_derivative"][idx_1720], g2(1720.0), delta=1e-4)

    def test_exact_lorentzian_band_area_and_fwhm(self):
        center, amp, fwhm = 1600.0, 1.0, 24.0
        gamma = fwhm / 2.0
        wns = [2200.0 - 0.5 * k for k in range(2401)]  # 2200 -> 1000
        pts = [[x, amp / (1.0 + ((x - center) / gamma) ** 2)] for x in wns]
        res = analyze(_series(pts), band_window=[1400.0, 1800.0])
        pk = res["peaks"][0]
        self.assertAlmostEqual(pk["wavenumber_cm1"], 1600.0, places=6)
        self.assertAlmostEqual(pk["fwhm_cm1"], fwhm, delta=0.05)
        # Analytical integral of amp/(1 + ((x-c)/gamma)^2) on [c-200, c+200] = 2*amp*gamma*atan(200/gamma)
        exact_area = 2.0 * amp * gamma * math.atan(200.0 / gamma)
        self.assertAlmostEqual(res["band_integration"]["corrected_trapezoidal_area"], exact_area, delta=0.05)

    def test_exact_quadratic_and_cubic_qr_on_nonuniform_grid(self):
        # f(x) = 2 + 0.03*(x-1000) - 5e-5*(x-1000)^2 + 1e-8*(x-1000)^3 on strongly nonuniform grid
        xs = []
        cur = 800.0
        for i in range(120):
            xs.append(cur)
            cur += 2.0 + 1.4 * ((i % 5) / 4.0)
        f = lambda x: 2.0 + 0.03 * (x - 1000.0) - 5e-5 * (x - 1000.0) ** 2 + 1e-8 * (x - 1000.0) ** 3
        df = lambda x: 0.03 - 1e-4 * (x - 1000.0) + 3e-8 * (x - 1000.0) ** 2
        d2f = lambda x: -1e-4 + 6e-8 * (x - 1000.0)

        # Pure quadratic exactness with degree=2, window=11
        fq = lambda x: 1.5 - 0.02 * (x - 1000.0) + 4e-5 * (x - 1000.0) ** 2
        res_q = analyze(_series([[x, fq(x)] for x in xs]), window=11, poly_order=2)
        for i in range(10, 110):
            self.assertAlmostEqual(res_q["data"]["smoothed_y"][i], fq(xs[i]), places=10)
            self.assertAlmostEqual(res_q["data"]["first_derivative"][i], -0.02 + 8e-5 * (xs[i] - 1000.0), places=10)
            self.assertAlmostEqual(res_q["data"]["second_derivative"][i], 8e-5, places=10)

        # Pure cubic exactness with degree=3, window=11
        res_c = analyze(_series([[x, f(x)] for x in xs]), window=11, poly_order=3)
        for i in range(10, 110):
            self.assertAlmostEqual(res_c["data"]["smoothed_y"][i], f(xs[i]), places=9)
            self.assertAlmostEqual(res_c["data"]["first_derivative"][i], df(xs[i]), places=9)
            self.assertAlmostEqual(res_c["data"]["second_derivative"][i], d2f(xs[i]), places=9)

    def test_beer_lambert_roundtrip_and_nonpositive_transmittance_protection(self):
        # Exact %T -> Absorbance roundtrip
        wns = [4000.0 - 20.0 * k for k in range(101)]
        true_a = [0.1 + 0.7 * math.exp(-0.5 * ((x - 3000.0) / 80.0) ** 2) for x in wns]
        t_pct = [100.0 * (10.0 ** (-a)) for a in true_a]
        res = analyze(_series([[x, t] for x, t in zip(wns, t_pct)], y_mode="transmittance_pct"), target_y_mode="absorbance")
        for got, exp in zip(res["data"]["working_y"], true_a):
            self.assertAlmostEqual(got, exp, places=11)
        self.assertAlmostEqual(res["peaks"][0]["wavenumber_cm1"], 3000.0, places=6)

        # Non-positive %T must become None (never silently clamped!) and warn transparently
        bad_t = list(t_pct)
        bad_t[20] = 0.0
        bad_t[21] = -1.5
        res_bad = analyze(
            _series([[x, t] for x, t in zip(wns, bad_t)], y_mode="transmittance_pct"),
            target_y_mode="absorbance",
            baseline_method="asls",
        )
        self.assertIsNone(res_bad["data"]["working_y"][20])
        self.assertIsNone(res_bad["data"]["working_y"][21])
        self.assertEqual(res_bad["method"]["y_conversion_invalid_count"], 2)
        codes = {w["code"] for w in res_bad["warnings"]}
        self.assertIn("y_conversion_undefined_points", codes)
        self.assertIn("baseline_blocked", codes)

    def test_baseline_linear_rubberband_and_asls_recovery(self):
        wns = [4000.0 - 4.0 * k for k in range(901)]  # 4000 -> 400
        # Smooth quadratic baseline + two well-separated Gaussians (centers on 4 cm-1 grid: 2900 & 1648)
        base_true = [0.10 + 0.25 * ((x - 400.0) / 3600.0) ** 2 for x in wns]
        sig_true = [
            0.80 * math.exp(-0.5 * ((x - 2900.0) / 25.0) ** 2)
            + 0.60 * math.exp(-0.5 * ((x - 1648.0) / 20.0) ** 2)
            for x in wns
        ]
        pts = [[x, b + s] for x, b, s in zip(wns, base_true, sig_true)]

        # 1. Linear baseline on purely linear drift
        lin_pts = [[x, 0.05 + 0.0001 * x + s] for x, s in zip(wns, sig_true)]
        res_lin = analyze(_series(lin_pts), baseline_method="linear")
        self.assertAlmostEqual(res_lin["data"]["corrected_y"][0], 0.0, places=10)
        self.assertAlmostEqual(res_lin["data"]["corrected_y"][-1], 0.0, places=10)

        # 2. Rubberband convex hull stays <= raw everywhere in absorbance
        res_rb = analyze(_series(pts), baseline_method="rubberband")
        for yv, bv in zip(res_rb["data"]["working_y"], res_rb["data"]["baseline"]):
            self.assertLessEqual(bv, yv + 1e-12)
        self.assertGreaterEqual(res_rb["method"]["baseline_diagnostics"]["hull_vertex_count"], 3)

        # 3. AsLS recovers smooth baseline closely with tiny solver residual
        res_asls = analyze(_series(pts), baseline_method="asls", asls_lambda=1e6, asls_p=0.005)
        diag = res_asls["method"]["baseline_diagnostics"]
        self.assertTrue(diag["converged"])
        self.assertLess(diag["solver_relative_residual"], 1e-9)
        # Check corrected intensity near peak tops matches true signal within 0.02 A
        idx_2900 = wns.index(2900.0)
        idx_1648 = wns.index(1648.0)
        self.assertAlmostEqual(res_asls["data"]["corrected_y"][idx_2900], 0.80, delta=0.02)
        self.assertAlmostEqual(res_asls["data"]["corrected_y"][idx_1648], 0.60, delta=0.02)

    def test_non_monotonic_blocks_without_reordering(self):
        pts = [
            [4000, 0.1], [3800, 0.15], [3500, 0.2], [3600, 0.5], [3200, 0.3],
            [3000, 0.2], [2800, 0.18], [2600, 0.15], [2500, 0.1], [2400, 0.08],
        ]
        res = analyze(_series(pts), baseline_method="linear", window=5)
        self.assertEqual(res["method"]["x_order"], "non_monotonic")
        self.assertEqual(res["data"]["wavenumber_cm1"], [p[0] for p in pts])
        self.assertEqual(res["peaks"], [])
        self.assertTrue(all(v is None for v in res["data"]["first_derivative"]))
        self.assertIn("non_monotonic_wavenumber", {w["code"] for w in res["warnings"]})

    def test_tied_flat_peak_reported_as_span(self):
        wns = [2000.0 - 10.0 * k for k in range(21)]
        ys = [0.1] * 21
        ys[8] = 0.4
        ys[9] = 0.8
        ys[10] = 0.8
        ys[11] = 0.8
        ys[12] = 0.4
        res = analyze(_series([[x, y] for x, y in zip(wns, ys)]), peak_min_prominence=0.05)
        self.assertEqual(len(res["peaks"]), 0)
        self.assertEqual(len(res["tied_peak_spans"]), 1)
        self.assertEqual(res["tied_peak_spans"][0]["wavenumber_span_cm1"], [1890.0, 1910.0])

    def test_wavelength_um_conversion_preserves_original_x(self):
        # 2.5, 5.0, 10.0, 15.0, 20.0 um -> 4000, 2000, 1000, 666.67, 500 cm-1 (strictly decreasing)
        pts = [[2.5, 0.1], [5.0, 0.2], [10.0, 0.7], [15.0, 0.2], [20.0, 0.1]]
        res = analyze(_series(pts, x_unit="um"), peak_min_prominence=0.1)
        self.assertEqual(res["data"]["original_x"], [2.5, 5.0, 10.0, 15.0, 20.0])
        self.assertAlmostEqual(res["data"]["wavenumber_cm1"][0], 4000.0)
        self.assertAlmostEqual(res["data"]["wavenumber_cm1"][-1], 500.0)
        self.assertEqual(res["peaks"][0]["wavenumber_cm1"], 1000.0)

    def test_kb_disable_and_parameter_validation(self):
        pts = [[4000.0, 0.05], [3000.0, 0.10], [2000.0, 0.08], [1510.0, 0.55], [1000.0, 0.06]]
        res_off = analyze(_series(pts), kb_enabled=False)
        self.assertFalse(res_off["biomass_kb"]["enabled"])
        self.assertEqual(res_off["method"]["chemical_assignment"], "not_performed")
        self.assertEqual(len(res_off["method"]["kb_sha256"]), 64)

        res_on = analyze(_series(pts), kb_enabled=True, kb_profile="wood_softwood_G")
        self.assertTrue(res_on["biomass_kb"]["enabled"])
        self.assertEqual(res_on["method"]["chemical_assignment"], "literature_candidates_only_not_identification")

        with self.assertRaises(ValueError):
            analyze(_series(pts), kb_profile="invalid_profile")
        with self.assertRaises(ValueError):
            analyze(_series(pts), kb_tolerance_cm1=0.2)
        with self.assertRaises(ValueError):
            analyze(_series(pts), sampling_mode_hint="unknown_mode")
        with self.assertRaises(ValueError):
            analyze(_series(pts), kb_enabled="yes")  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            analyze(_series(pts), resolve_tied_plateaus="yes")  # type: ignore[arg-type]

    def test_weak_signal_auto_prominence_and_opt_in_plateau_resolution(self):
        # 1. Narrow flat plateau (20 cm-1) resolved ONLY when resolve_tied_plateaus=True
        wns = [2000.0 - 10.0 * k for k in range(21)]
        ys = [0.1] * 21
        ys[8], ys[9], ys[10], ys[11], ys[12] = 0.4, 0.8, 0.8, 0.8, 0.4
        res_off = analyze(_series([[x, y] for x, y in zip(wns, ys)]), peak_min_prominence=0.05)
        self.assertEqual(len(res_off["peaks"]), 0)
        res_on = analyze(
            _series([[x, y] for x, y in zip(wns, ys)]),
            peak_min_prominence=0.05,
            resolve_tied_plateaus=True,
        )
        self.assertEqual(len(res_on["peaks"]), 1)
        self.assertTrue(res_on["peaks"][0].get("from_tied_plateau"))
        self.assertEqual(res_on["peaks"][0]["plateau_span_cm1"], [1890.0, 1910.0])
        self.assertEqual(len(res_on["tied_peak_spans"]), 0)
        self.assertNotIn("tied_peak_plateaus", {w["code"] for w in res_on["warnings"]})

        # 2. Clipped 100 cm-1 saturation flatline MUST NOT be resolved into a fake peak
        sat_pts = []
        for i in range(601):
            w = 1400.0 - 1.0 * i
            val = 2.0 if 1000.0 <= w <= 1100.0 else (0.05 + 1.95 * math.exp(-0.5 * ((w - 1050.0) / 80.0) ** 2))
            sat_pts.append([w, min(2.0, val)])
        res_sat = analyze(_series(sat_pts), window=1, resolve_tied_plateaus=True, kb_enabled=False)
        self.assertEqual(len(res_sat["peaks"]), 0)
        self.assertEqual(len(res_sat["tied_peak_spans"]), 1)

        # 3. Weak-contact 3-decimal quantized fractional-T spectrum (A_max ~ 0.084)
        # Auto prominence + window=11 must detect all real peaks, whereas pure Gaussian noise gives 0 peaks
        q_pts = []
        for i in range(3501):
            w = 3998.0 - 1.0 * i
            a = (
                0.082 * math.exp(-0.5 * ((w - 1027.0) / 30.0) ** 2)
                + 0.036 * math.exp(-0.5 * ((w - 1420.0) / 38.0) ** 2)
                + 0.014 * math.exp(-0.5 * ((w - 873.0) / 7.0) ** 2)
                + 0.022 * math.exp(-0.5 * ((w - 1632.0) / 28.0) ** 2)
                + 0.012 * math.exp(-0.5 * ((w - 1507.0) / 10.0) ** 2)
            )
            q_pts.append([w, round(10.0 ** (-a), 3)])
        res_weak = analyze(
            _series(q_pts, y_mode="transmittance_frac"),
            target_y_mode="absorbance",
            window=11,
            kb_enabled=False,
            resolve_tied_plateaus=True,
        )
        found_wns = [round(p["wavenumber_cm1"]) for p in res_weak["peaks"]]
        for expected in (1632, 1507, 1420, 1027, 873):
            self.assertTrue(any(abs(w - expected) <= 4 for w in found_wns), f"Missing {expected} in {found_wns}")

        # 4. Broad ultra-weak 3-decimal quantized O-H band (FWHM ~ 260 cm-1) must center cleanly
        #    at 3330 cm-1 without splitting into symmetric SG rabbit-ear edge overshoots
        oh_pts = [
            [
                4000.0 - 1.0 * i,
                round(
                    1.001
                    - 0.050 * math.exp(-0.5 * ((4000.0 - 1.0 * i - 1028.0) / 35.0) ** 2)
                    - 0.020 * math.exp(-0.5 * ((4000.0 - 1.0 * i - 3330.0) / 110.0) ** 2),
                    3,
                ),
            ]
            for i in range(3601)
        ]
        res_oh = analyze(
            _series(oh_pts, y_mode="transmittance_frac"),
            target_y_mode="absorbance",
            window=11,
            kb_enabled=False,
            resolve_tied_plateaus=True,
        )
        oh_wns = [round(p["wavenumber_cm1"]) for p in res_oh["peaks"]]
        self.assertEqual(len(oh_wns), 2, f"Expected 2 centered peaks (3330, 1028), got {oh_wns}")
        self.assertTrue(any(abs(w - 3330) <= 3 for w in oh_wns), f"Broad quantized O-H off-center: {oh_wns}")
        self.assertTrue(any(abs(w - 1028) <= 2 for w in oh_wns), f"C-O peak off-center: {oh_wns}")

        import random
        rng = random.Random(99)
        noise_pts = [[4000.0 - 1.0 * i, 0.02 + rng.gauss(0.0, 0.002)] for i in range(3601)]
        res_noise = analyze(_series(noise_pts), window=11, kb_enabled=False, resolve_tied_plateaus=True)
        self.assertEqual(len(res_noise["peaks"]), 0)

        # 5. Sharp peak (873 cm-1) next to tall broad neighbor (1027 cm-1) must have strictly positive area_above_chord
        adj_pts = [
            [
                1200.0 - 1.0 * i,
                0.084 * math.exp(-0.5 * ((1200.0 - 1.0 * i - 1027.0) / 55.0) ** 2)
                + 0.015 * math.exp(-0.5 * ((1200.0 - 1.0 * i - 873.0) / 6.0) ** 2),
            ]
            for i in range(601)
        ]
        res_adj = analyze(_series(adj_pts), window=11, kb_enabled=False, resolve_tied_plateaus=True)
        pk873 = next((p for p in res_adj["peaks"] if abs(p["wavenumber_cm1"] - 873.0) <= 3.0), None)
        self.assertIsNotNone(pk873)
        self.assertGreater(pk873["area_above_chord"], 0.0)


if __name__ == "__main__":
    unittest.main()
