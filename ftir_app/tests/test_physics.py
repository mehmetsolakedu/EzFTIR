"""Unit tests for ftir_app.physics (Phase Simplex, LOI*, Inverse Fresnel-KK ATR, Modality Hint, Dark Matter, Linter)."""

import time
import unittest

from ftir_app.db import BiomassFTIRDB
from ftir_app.physics import (
    audit_ftir_peak_table,
    compute_loi_star,
    compute_phase_simplex,
    detect_dark_matter_bands,
    infer_optical_modality_hint,
    inverse_fresnel_kk_atr,
)


class PhysicsEngineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.db = BiomassFTIRDB()
        cls.avicel_atr = cls.db.get_spectrum("SPEC0001", include_points=True)
        cls.avicel_kbr = cls.db.get_spectrum("SPEC0002", include_points=True)
        cls.decayed_pine = cls.db.get_spectrum("SPEC0073", include_points=True)
        cls.acetyl_pine = cls.db.get_spectrum("SPEC0075", include_points=True)
        cls.biochar_450 = cls.db.get_spectrum("SPEC0080", include_points=True)
        cls.drifts_beech = cls.db.get_spectrum("SPEC0244", include_points=True)
        cls.flax_pure = cls.db.get_spectrum("SPEC0091", include_points=True)

    @classmethod
    def tearDownClass(cls) -> None:
        cls.db.close()

    def test_phase_simplex_regimes_on_real_spectra(self) -> None:
        sx_av = compute_phase_simplex(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"])
        self.assertEqual(sx_av["regime_code"], "cellulose_rich_or_delignified")
        self.assertIsNotNone(sx_av["phi_lc"])
        self.assertLess(sx_av["phi_lc"], 0.15)
        self.assertLess(sx_av["phi_co"], 0.10)

        sx_ac = compute_phase_simplex(self.acetyl_pine["points"], self.acetyl_pine["y_mode_orig"])
        self.assertGreater(sx_ac["phi_co"], 0.50)

        sx_dec = compute_phase_simplex(self.decayed_pine["points"], self.decayed_pine["y_mode_orig"])
        self.assertGreater(sx_dec["phi_lc"], 0.70)

        sx_bc = compute_phase_simplex(self.biochar_450["points"], self.biochar_450["y_mode_orig"])
        self.assertEqual(sx_bc["regime_code"], "pyrolysis_biochar")
        self.assertIsNone(sx_bc["phi_lc"])
        self.assertGreater(sx_bc["phi_cond"], 0.85)

    def test_loi_star_decontamination_and_no_false_positive_on_pure_cellulose(self) -> None:
        lo_dec = compute_loi_star(self.decayed_pine["points"], self.decayed_pine["y_mode_orig"])
        self.assertIsNotNone(lo_dec["loi_classic"])
        self.assertIsNotNone(lo_dec["loi_star"])
        self.assertTrue(lo_dec["loi_inversion_warning"])
        self.assertLess(lo_dec["loi_star"], lo_dec["loi_classic"])

        lo_av = compute_loi_star(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"])
        self.assertFalse(lo_av["loi_inversion_warning"])

        lo_flax = compute_loi_star(self.flax_pure["points"], self.flax_pure["y_mode_orig"])
        self.assertFalse(lo_flax["loi_inversion_warning"])

    def test_inverse_fresnel_kk_atr_direction_and_speed(self) -> None:
        t0 = time.perf_counter()
        res = inverse_fresnel_kk_atr(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"])
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        self.assertTrue(res["available"])
        self.assertGreater(res["co_shift_cm1"], 10.0)
        self.assertGreaterEqual(res["co_peak_corrected_cm1"], 1045.0)
        self.assertLessEqual(res["co_peak_corrected_cm1"], 1068.0)
        self.assertLess(elapsed_ms, 1500.0)  # generous shared-vCPU CI ceiling; ~54 ms on Apple Silicon / ~330 ms on CX23 vCPU

    def test_optical_modality_hint_on_paired_avicel_and_drifts(self) -> None:
        m_atr = infer_optical_modality_hint(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"])
        self.assertEqual(m_atr["likely_mode"], "ATR_likely")

        m_kbr = infer_optical_modality_hint(self.avicel_kbr["points"], self.avicel_kbr["y_mode_orig"])
        self.assertEqual(m_kbr["likely_mode"], "KBr_likely")

        m_dr = infer_optical_modality_hint(self.drifts_beech["points"], self.drifts_beech["y_mode_orig"])
        self.assertEqual(m_dr["likely_mode"], "DRIFTS")

    def test_dark_matter_bands_structure(self) -> None:
        dm = detect_dark_matter_bands(self.decayed_pine["points"], self.decayed_pine["y_mode_orig"])
        self.assertEqual(len(dm["dark_matter_bands"]), 5)
        self.assertEqual(len(dm["zombie_cautions"]), 2)
        ids = {b["band_id"] for b in dm["dark_matter_bands"]}
        self.assertEqual(ids, {"BIO06", "BIO58", "BIO07", "BIO62", "BIO70"})

    def test_peak_table_auditor_catches_known_errors_and_passes_clean_table(self) -> None:
        faulty = "\n".join([
            "Wavenumber (cm-1),Assignment",
            "3340,O-H stretching vibration",
            "2360,C#C alkyne stretching",
            "2160,Isothiocyanate N=C=S stretching",
            "1735,Native cellulose ester C=O",
            "1425,Aliphatic C-H stretching in CH2",
            "1325,Syringyl ring breathing in softwood pine",
            "1116,Conjugated ester HGS lignin",
            "1030,O-H stretching in cellulose",
        ])
        res = audit_ftir_peak_table(faulty, feedstock_hint="softwood", sampling_mode="unspecified")
        self.assertFalse(res["passed"])
        codes = {f["code"] for f in res["flags"]}
        self.assertIn("CO2_ARTIFACT_MISASSIGNED", codes)
        self.assertIn("DIAMOND_ATR_2PHONON", codes)
        self.assertIn("NATIVE_CELLULOSE_CARBONYL_1740", codes)
        self.assertIn("CH_STRETCH_BELOW_1800", codes)
        self.assertIn("SOFTWOOD_SYRINGYL_IMPOSSIBLE", codes)
        self.assertIn("FAIX_1116_TYPO", codes)
        self.assertIn("OH_STRETCH_BELOW_2500", codes)
        warn_codes = {w["code"] for w in res["table_warnings"]}
        self.assertIn("MISSING_SAMPLING_MODE", warn_codes)
        self.assertIn("TERMINAL_DIGIT_HEAPING", warn_codes)
        self.assertEqual(res["blind_table_modality_hint"], "ATR_likely")

        clean = "\n".join([
            "| Wavenumber | Assignment |",
            "| --- | --- |",
            "| 3341 | O-H stretching of hydrogen-bonded hydroxyls |",
            "| 2897 | Aliphatic C-H stretching of CH/CH2 |",
            "| 1732 | Unconjugated C=O stretching of xylan acetyl esters |",
            "| 1509 | Aromatic skeletal C=C stretching of guaiacyl lignin |",
            "| 1424 | CH2 scissoring and aromatic ring deformation |",
            "| 897 | Beta-(1->4) glycosidic C-H deformation in cellulose |",
        ])
        res_ok = audit_ftir_peak_table(clean, feedstock_hint="softwood", sampling_mode="ATR-Diamond")
        self.assertTrue(res_ok["passed"])
        self.assertEqual(res_ok["error_count"], 0)
        self.assertEqual(len(res_ok["table_warnings"]), 0)

    def test_v041_fresnel_kk_edge_artifact_and_negative_baseline(self) -> None:
        # SPEC0056 (Olive Pomace HTC 250 C) previously had a +77.4 cm-1 edge artifact
        sp56 = self.db.get_spectrum("SPEC0056", include_points=True)
        fk56 = inverse_fresnel_kk_atr(sp56["points"], sp56["y_mode_orig"])
        self.assertTrue(fk56["available"])
        self.assertTrue(fk56["applicable"])
        self.assertIsNotNone(fk56["co_shift_cm1"])
        self.assertLess(abs(fk56["co_shift_cm1"]), 35.0)
        self.assertGreaterEqual(fk56["co_peak_obs_cm1"], 1000.0)
        self.assertLessEqual(fk56["co_peak_obs_cm1"], 1065.0)

        # Negative-baseline ATR spectrum must still recover C-O peak cleanly
        shifted_pts = [[x, y - 0.12] for x, y in self.avicel_atr["points"]]
        fk_neg = inverse_fresnel_kk_atr(shifted_pts, self.avicel_atr["y_mode_orig"])
        self.assertTrue(fk_neg["available"])
        self.assertGreater(fk_neg["co_shift_cm1"], 8.0)

    def test_v041_modality_hint_biochar_and_table_linter_hardening(self) -> None:
        # Biochar SPEC0080 must NOT be misclassified as KBr_likely
        m_bc = infer_optical_modality_hint(self.biochar_450["points"], self.biochar_450["y_mode_orig"])
        self.assertNotEqual(m_bc["likely_mode"], "KBr_likely")

        # Multi-column Markdown with Year column, 3-decimal wn, range row, kbr_transmission, "not in OMe"
        md_tbl = "\n".join([
            "| Band | Year | Position (cm-1) | Assignment |",
            "| --- | --- | --- | --- |",
            "| B1 | 2024 | 3400-3200 | O-H stretching of hydroxyl groups |",
            "| B2 | 2024 | 2917.250 | Aliphatic C-H stretching |",
            "| B3 | 2024 | 1509.125 | Aromatic skeletal C=C vibration |",
            "| B4 | 2024 | 1375.375 | CH3 symmetric deformation not in OMe |",
            "| B5 | 2024 | 897.125 | Beta-(1->4) glycosidic linkage in cellulose |",
        ])
        res_md = audit_ftir_peak_table(md_tbl, feedstock_hint="softwood", sampling_mode="kbr_transmission")
        self.assertEqual(res_md["rows_parsed"], 5)
        self.assertTrue(res_md["passed"])
        self.assertEqual(res_md["error_count"], 0)
        self.assertEqual(res_md["table_warnings"], [])

        # Turkish FTIR peak table linting
        tr_tbl = "\n".join([
            "Dalga sayisi;Atama",
            "2360;Alkin C#C gerilme titresimi",
            "1735;Dogal seluloz ester C=O gerilmesi",
            "1325;Cam odunu siringil halka titresimi",
        ])
        res_tr = audit_ftir_peak_table(tr_tbl, feedstock_hint="softwood", sampling_mode="ATR-Diamond")
        tr_codes = {f["code"] for f in res_tr["flags"]}
        self.assertIn("CO2_ARTIFACT_MISASSIGNED", tr_codes)
        self.assertIn("NATIVE_CELLULOSE_CARBONYL_1740", tr_codes)
        self.assertIn("SOFTWOOD_SYRINGYL_IMPOSSIBLE", tr_codes)

    def test_carbonate_calcite_loi_guard_weak_897_and_weak_contact_modality(self) -> None:
        import math

        def gauss(w: float, c: float, amp: float, fwhm: float) -> float:
            s = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
            return amp * math.exp(-0.5 * ((w - c) / s) ** 2)

        # 1. Quantized weak-contact ATR lignocellulose + calcite (1420 v3 + 873 v2 + 710 v4)
        #    with weak 897 cm-1 next to 873 cm-1 shoulder: LOI/LOI* must be suppressed with carbonate warning
        pts_calc = []
        for i in range(3530):
            w = 3998.0 - 1.02 * i
            a = (
                gauss(w, 3322.0, 0.034, 260.0)
                + gauss(w, 2922.0, 0.018, 70.0)
                + gauss(w, 1632.0, 0.020, 75.0)
                + gauss(w, 1507.0, 0.008, 22.0)
                + gauss(w, 1420.0, 0.036, 95.0)
                + gauss(w, 1372.0, 0.003, 18.0)
                + gauss(w, 1158.0, 0.012, 32.0)  # cellulose C-O-C bridge
                + gauss(w, 1027.0, 0.084, 95.0)
                + gauss(w, 873.0, 0.016, 14.0)
                + gauss(w, 897.0, 0.0018, 12.0)
                + gauss(w, 710.0, 0.0032, 12.0)
            )
            pts_calc.append([round(w, 4), round(10.0 ** (-a), 3)])
        lo_calc = compute_loi_star(pts_calc, "transmittance_frac")
        self.assertTrue(lo_calc["carbonate_interference"])
        self.assertTrue(lo_calc["calcite_712_support"])
        self.assertTrue(lo_calc["loi_inversion_warning"])
        self.assertEqual(lo_calc["warning_code"], "carbonate_1420_873_interference")
        self.assertIsNone(lo_calc["loi_classic"])
        self.assertIsNone(lo_calc["loi_star"])
        self.assertIsNotNone(lo_calc["tci_classic"])

        # 2. High-cellulose + moderate-calcite mixture: LOI still computed (using post-873 valley) WITH carbonate warning
        pts_mix = [
            [
                4000.0 - 1.0 * i,
                0.02
                + gauss(4000.0 - i, 1030.0, 0.45, 55.0)
                + gauss(4000.0 - i, 1422.0, 0.22, 65.0)
                + gauss(4000.0 - i, 874.0, 0.06, 15.0)
                + gauss(4000.0 - i, 897.0, 0.04, 16.0)
                + gauss(4000.0 - i, 1372.0, 0.07, 20.0)
                + gauss(4000.0 - i, 2900.0, 0.14, 50.0),
            ]
            for i in range(3601)
        ]
        lo_mix = compute_loi_star(pts_mix, "absorbance")
        self.assertTrue(lo_mix["carbonate_interference"])
        self.assertTrue(lo_mix["loi_inversion_warning"])
        self.assertIsNotNone(lo_mix["loi_classic"])

        # 3. Quantized weak-897 spectrum WITHOUT calcite: suppresses LOI with weak_quantized_897_denominator
        pts_q897 = [
            [
                4000.0 - 1.0 * i,
                round(
                    10.0
                    ** (
                        -(
                            gauss(4000.0 - i, 1030.0, 0.080, 65.0)
                            + gauss(4000.0 - i, 1428.0, 0.018, 22.0)
                            + gauss(4000.0 - i, 897.0, 0.0014, 16.0)
                        )
                    ),
                    3,
                ),
            ]
            for i in range(3601)
        ]
        lo_q897 = compute_loi_star(pts_q897, "transmittance_frac")
        self.assertFalse(lo_q897["carbonate_interference"])
        self.assertIsNone(lo_q897["loi_classic"])
        self.assertTrue(lo_q897["loi_inversion_warning"])
        self.assertEqual(lo_q897["warning_code"], "weak_quantized_897_denominator")

        # 4. 450 C Biochar (SPEC0080) must NOT report bogus cellulose LOI from edge slopes
        lo_bc = compute_loi_star(self.biochar_450["points"], self.biochar_450["y_mode_orig"])
        self.assertIsNone(lo_bc["loi_classic"])
        self.assertIsNone(lo_bc["loi_star"])

        # 5. Weak-contact ATR (A_max ~ 0.025) must still be recognized as ATR_likely
        weak_atr = [[x, 0.14 * y] for x, y in self.avicel_atr["points"]]
        mh_weak = infer_optical_modality_hint(weak_atr, self.avicel_atr["y_mode_orig"])
        self.assertEqual(mh_weak["likely_mode"], "ATR_likely")

        # 6. Weak-contact calcite (A_max=0.025), dolomite (1445+881), shifted calcite (1425+883), and SPEC2235
        #    must all trigger carbonate_interference, while SPEC0080 pine bark biochar must NOT false-trigger
        pts_weak_calc = [
            [
                4000.0 - 1.0 * i,
                gauss(4000.0 - i, 1030.0, 0.025, 85.0)
                + gauss(4000.0 - i, 1422.0, 0.0038, 55.0)
                + gauss(4000.0 - i, 873.0, 0.0018, 14.0)
                + gauss(4000.0 - i, 897.0, 0.0003, 12.0),
            ]
            for i in range(3601)
        ]
        self.assertTrue(compute_loi_star(pts_weak_calc, "absorbance")["carbonate_interference"])

        pts_dol = [
            [
                4000.0 - 1.0 * i,
                gauss(4000.0 - i, 1030.0, 0.40, 80.0)
                + gauss(4000.0 - i, 1445.0, 0.20, 55.0)
                + gauss(4000.0 - i, 881.0, 0.08, 14.0)
                + gauss(4000.0 - i, 897.0, 0.01, 14.0),
            ]
            for i in range(3601)
        ]
        lo_dol = compute_loi_star(pts_dol, "absorbance")
        self.assertTrue(lo_dol["carbonate_interference"])
        self.assertIsNone(lo_dol["loi_classic"])

        pts_sh883 = [
            [
                4000.0 - 1.0 * i,
                gauss(4000.0 - i, 1030.0, 0.40, 80.0)
                + gauss(4000.0 - i, 1425.0, 0.20, 55.0)
                + gauss(4000.0 - i, 883.0, 0.08, 14.0)
                + gauss(4000.0 - i, 897.0, 0.01, 14.0),
            ]
            for i in range(3601)
        ]
        lo_sh883 = compute_loi_star(pts_sh883, "absorbance")
        self.assertTrue(lo_sh883["carbonate_interference"])
        self.assertIsNone(lo_sh883["loi_classic"])

        sp2235 = self.db.get_spectrum("SPEC2235", include_points=True)
        self.assertTrue(compute_loi_star(sp2235["points"], sp2235["y_mode_orig"])["carbonate_interference"])
        self.assertFalse(lo_bc["carbonate_interference"])

        # 7. Dark Matter BIO70 (1525 cm-1) must NOT falsely fire on the downhill skirt of a 1507 cm-1 lignin peak
        dm_calc = detect_dark_matter_bands(pts_calc, "transmittance_frac")
        bio70 = next(b for b in dm_calc["dark_matter_bands"] if b["band_id"] == "BIO70")
        self.assertFalse(bio70["present"])
        dm_bc = detect_dark_matter_bands(self.biochar_450["points"], self.biochar_450["y_mode_orig"])
        bio07_bc = next(b for b in dm_bc["dark_matter_bands"] if b["band_id"] == "BIO07")
        bio58_bc = next(b for b in dm_bc["dark_matter_bands"] if b["band_id"] == "BIO58")
        self.assertTrue(bio07_bc["present"])
        self.assertFalse(bio58_bc["present"])

    def test_v042_non_cellulosic_domain_pctT_zero_cosmic_ray_and_high_k_kk(self) -> None:
        import cmath
        import math

        # 1. Pure lignin / ADL / syringaldehyde / biochar MUST suppress LOI/LOI* with non_cellulosic_domain
        for sid in ("SPEC0025", "SPEC0085", "SPEC2238", "SPEC0080"):
            sp = self.db.get_spectrum(sid, include_points=True)
            lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
            self.assertIsNone(lo["loi_classic"], f"{sid} must suppress classic LOI")
            self.assertIsNone(lo["loi_star"], f"{sid} must suppress LOI*")
            self.assertTrue(lo["non_cellulosic_domain"], f"{sid} must flag non_cellulosic_domain")
            self.assertEqual(lo["warning_code"], "non_cellulosic_domain")

        # 2. Saturated %T = 0 points must NOT silently clamp to A = 4.0 and collapse LOI*/Simplex/Match
        pts_t = [[x, 100.0 * (10.0 ** (-y))] for x, y in self.decayed_pine["points"]]
        for i, p in enumerate(pts_t):
            if 1026.0 <= p[0] <= 1034.0:
                pts_t[i][1] = 0.0
                break
        sx_clean = compute_phase_simplex(self.decayed_pine["points"], self.decayed_pine["y_mode_orig"])
        sx_zero = compute_phase_simplex(pts_t, "transmittance_pct")
        self.assertEqual(sx_zero["regime_code"], sx_clean["regime_code"])
        self.assertAlmostEqual(sx_zero["phi_lc"], sx_clean["phi_lc"], places=3)
        m_zero = self.db.match_spectrum(pts_t, "transmittance_pct", top_k=1)
        self.assertEqual(m_zero["matches"][0]["spectrum_id"], "SPEC0073")
        self.assertGreater(m_zero["matches"][0]["similarity_d1"], 0.99)

        # 3. Single-point +100 A cosmic ray must NOT collapse Phase Simplex or fingerprint match
        pts_cr = [list(p) for p in self.avicel_atr["points"]]
        pts_cr[len(pts_cr) // 2][1] = 100.0
        sx_cr = compute_phase_simplex(pts_cr, self.avicel_atr["y_mode_orig"])
        self.assertEqual(sx_cr["regime_code"], "cellulose_rich_or_delignified")
        m_cr = self.db.match_spectrum(pts_cr, self.avicel_atr["y_mode_orig"], top_k=1)
        self.assertEqual(m_cr["matches"][0]["spectrum_id"], "SPEC0001")
        self.assertGreater(m_cr["matches"][0]["similarity_d1"], 0.99)

        # 4. Exact Lorentz k_max=0.80 (A_ATR~1.21, -21 cm-1 shift) recovered within +-2 cm-1 by Bertie-Eysel KK
        wns = [400.0 + i * 1.0 for i in range(3601)]
        n_ex, k_ex = [], []
        for nu in wns:
            eps = complex(1.50 * 1.50, 0.0) + (0.092 * 1055.0 * 1055.0) / complex(1055.0 * 1055.0 - nu * nu, -35.0 * nu)
            nk = cmath.sqrt(eps)
            if nk.imag < 0:
                nk = -nk
            n_ex.append(nk.real)
            k_ex.append(nk.imag)
        from ftir_app.physics import _fresnel_atr_absorbance
        a_atr = _fresnel_atr_absorbance(n_ex, k_ex, n1=2.417, theta_deg=45.0)
        true_k_wn = wns[max(range(len(wns)), key=lambda i: k_ex[i])]
        kk = inverse_fresnel_kk_atr([[x, y] for x, y in zip(wns, a_atr)], "absorbance", n1=2.417)
        self.assertTrue(kk["available"])
        self.assertTrue(kk["high_absorption_warning"])
        self.assertLess(abs(kk["co_peak_corrected_cm1"] - true_k_wn), 2.0)

    def test_v043_jcamp_sqz_km_pct_reflectance_ge_atr_csv_and_guard_priority(self) -> None:
        from ftir_app.formats.jcamp import _decode_asdf_line
        from ftir_app.readers import auto_parse_spectrum_bytes
        from ftir_app.physics import to_absorbance_asc
        from ftir_app.quick_interpret import run_quick_interpret

        # 1. JCAMP-DX ASDF SQZ 'E'/'e' (+5/-5) must NOT be swallowed as scientific exponent
        x1, ys1, _ = _decode_asdf_line("4000E123A456", None)
        self.assertEqual(x1, 4000.0)
        self.assertEqual(ys1, [5123.0, 1456.0])
        x2, ys2, _ = _decode_asdf_line("4000 100E123e456", None)
        self.assertEqual(x2, 4000.0)
        self.assertEqual(ys2, [100.0, 5123.0, -5456.0])
        # Scientific AFFN with explicit sign still decodes cleanly
        x3, ys3, _ = _decode_asdf_line("4000 1.25E-02 3.5e+01", None)
        self.assertEqual(x3, 4000.0)
        self.assertAlmostEqual(ys3[0], 0.0125, places=6)
        self.assertAlmostEqual(ys3[1], 35.0, places=6)

        # 2. Live JCAMP-DX & CSV Kubelka-Munk uploads preserve kubelka_munk -> DRIFTS modality hint
        jdx_km = (
            "##TITLE=Synthetic DRIFTS KM\n"
            "##JCAMP-DX=4.24\n"
            "##DATA TYPE=INFRARED SPECTRUM\n"
            "##XUNITS=1/CM\n"
            "##YUNITS=KUBELKA-MUNK\n"
            "##XFACTOR=1.0\n##YFACTOR=1.0\n"
            "##FIRSTX=4000\n##LASTX=600\n##NPOINTS=35\n"
            "##XYPOINTS=(XY..XY)\n"
            + "\n".join(f"{4000 - i * 100}, {0.1 + 0.01 * (i % 5):.4f}" for i in range(35))
            + "\n##END=\n"
        ).encode("utf-8")
        p_km = auto_parse_spectrum_bytes(jdx_km, "test_drifts.jdx")
        self.assertEqual(p_km["y_mode"], "kubelka_munk")
        self.assertEqual(infer_optical_modality_hint(p_km["points"], p_km["y_mode"])["likely_mode"], "DRIFTS")

        csv_km = ("Wavenumber (cm-1),Kubelka-Munk\n" + "\n".join(f"{4000 - i * 100},{0.1 + 0.01 * (i % 5):.4f}" for i in range(35))).encode("utf-8")
        p_csv_km = auto_parse_spectrum_bytes(csv_km, "test_drifts.csv")
        self.assertEqual(p_csv_km["y_mode"], "kubelka_munk")
        self.assertEqual(infer_optical_modality_hint(p_csv_km["points"], p_csv_km["y_mode"])["likely_mode"], "DRIFTS")

        # 3. %R (0-100) reflectance must scale by 100 instead of clamping to flat 5e-9
        pts_pct_r = [[4000.0 - 10.0 * i, 80.0 - 40.0 * (1.0 if 1000 <= 4000 - 10 * i <= 1100 else 0.0)] for i in range(361)]
        _, ys_km = to_absorbance_asc(pts_pct_r, "reflectance")
        self.assertGreater(max(ys_km) - min(ys_km), 0.3)

        # 4. ATR-Ge (Li 1980 Sellmeier ~4.02) vs ATR-Diamond (Peter 1923 Sellmeier ~2.38) and Gas-Phase disables Fresnel-KK
        qi_diam = run_quick_interpret(self.db, self.avicel_atr, sampling_mode="ATR-Diamond")
        qi_ge = run_quick_interpret(self.db, self.avicel_atr, sampling_mode="ATR-Ge")
        self.assertTrue(qi_diam["fresnel_kk"]["available"])
        self.assertTrue(qi_ge["fresnel_kk"]["available"])
        self.assertTrue(qi_diam["fresnel_kk"]["parameters"]["sellmeier_applied"])
        self.assertTrue(qi_ge["fresnel_kk"]["parameters"]["sellmeier_applied"])
        self.assertAlmostEqual(qi_diam["fresnel_kk"]["parameters"]["n1"], 2.381, places=2)
        self.assertAlmostEqual(qi_ge["fresnel_kk"]["parameters"]["n1"], 4.022, places=2)
        self.assertNotAlmostEqual(qi_ge["fresnel_kk"]["co_shift_cm1"], qi_diam["fresnel_kk"]["co_shift_cm1"], places=1)
        sp2238 = self.db.get_spectrum("SPEC2238", include_points=True)
        qi_gas = run_quick_interpret(self.db, sp2238)
        self.assertFalse(qi_gas["fresnel_kk"]["applicable"])

        # 5. CSV quoted semicolons must NOT break row splitting in Table Auditor
        csv_semi = 'Wavenumber,Assignment\n1516,"aromatic C=C; amide II C=O"\n2350,"C#C alkyne; triple bond"\n'
        aud_csv = audit_ftir_peak_table(csv_semi)
        self.assertEqual(aud_csv["rows_parsed"], 2)
        self.assertGreaterEqual(aud_csv["error_count"], 1)
        eu_semi = "Wavenumber;Assignment\n2350;C#C alkyne, nitrile stretch\n"
        aud_eu = audit_ftir_peak_table(eu_semi)
        self.assertEqual(aud_eu["rows_parsed"], 1)
        self.assertGreaterEqual(aud_eu["error_count"], 1)

        # 6. G1 (non_cellulosic_domain) executes BEFORE G2 (carbonate) while preserving carbonate_interference=True
        sp2235 = self.db.get_spectrum("SPEC2235", include_points=True)
        lo2235 = compute_loi_star(sp2235["points"], sp2235["y_mode_orig"])
        self.assertTrue(lo2235["non_cellulosic_domain"])
        self.assertTrue(lo2235["carbonate_interference"])
        self.assertEqual(lo2235["warning_code"], "non_cellulosic_domain")
        self.assertIn("carbonate", lo2235["warning_en"].lower())
        # SPEC2234 (500 C pyrolyzed biochar: Phi_L/C=0.817, Phi_cond=0.862) is caught by v1.5 coupled char barrier h_G1,char <= 0
        # while still preserving carbonate_interference=True and carbonate mention in warning_en!
        sp2234 = self.db.get_spectrum("SPEC2234", include_points=True)
        lo2234 = compute_loi_star(sp2234["points"], sp2234["y_mode_orig"])
        self.assertTrue(lo2234["non_cellulosic_domain"])
        self.assertTrue(lo2234["carbonate_interference"])
        self.assertEqual(lo2234["warning_code"], "non_cellulosic_domain")
        self.assertIn("carbonate", lo2234["warning_en"].lower())
        self.assertIsNone(lo2234["tci_classic"])

    def test_v044_root_cause_audit_fixes(self) -> None:
        from ftir_app.formats.jcamp import parse_jcamp_bytes
        from ftir_app.physics import compute_phase_cube
        from ftir_app.quick_interpret import run_quick_interpret

        # 1. Abeles exact single-pass identity at theta=45 deg vs iterative off-angle theta=60 deg
        kk45 = inverse_fresnel_kk_atr(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"], theta_deg=45.0)
        self.assertTrue(kk45["available"])
        self.assertTrue(kk45["parameters"]["abeles_exact_45"])
        self.assertEqual(kk45["parameters"]["n_iter"], 1)
        kk60 = inverse_fresnel_kk_atr(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"], theta_deg=60.0)
        self.assertTrue(kk60["available"])
        self.assertFalse(kk60["parameters"]["abeles_exact_45"])
        self.assertGreaterEqual(kk60["parameters"]["n_iter"], 2)

        # 2. Non-TIR geometry guard (n_inf >= n1*sin(theta)) must reject cleanly
        kk_nontir = inverse_fresnel_kk_atr(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"], n1=2.40, theta_deg=45.0, n_inf=1.80)
        self.assertFalse(kk_nontir["available"])
        self.assertFalse(kk_nontir["applicable"])

        # 3. Robust 2nd-percentile floor: isolated -0.20 edge glitch must not shift C-O peak
        glitched = [[x, (-0.20 if abs(x - 3990.0) < 3.0 else y)] for x, y in self.avicel_atr["points"]]
        kk_gl = inverse_fresnel_kk_atr(glitched, self.avicel_atr["y_mode_orig"])
        self.assertAlmostEqual(kk_gl["co_peak_corrected_cm1"], kk45["co_peak_corrected_cm1"], delta=0.2)

        # 4. Unlabeled KBr upload (sampling_mode="auto") must NOT run Diamond-ATR KK
        sp6 = self.db.get_spectrum("SPEC0006", include_points=True)
        qi_unlab = run_quick_interpret(
            self.db,
            {"points": sp6["points"], "y_mode_orig": sp6["y_mode_orig"], "label": "unlabeled_kbr"},
            sampling_mode="auto",
        )
        self.assertFalse(qi_unlab["fresnel_kk"]["applicable"])

        # 5. Guard 3 must always emit an explicit non-empty warning_code (never silent)
        sp_bad = self.db.get_spectrum("SPEC0220", include_points=True)
        lo_bad = compute_loi_star(sp_bad["points"], sp_bad["y_mode_orig"])
        if lo_bad["loi_star"] is None:
            self.assertTrue(bool(lo_bad["warning_code"]))
            self.assertTrue(lo_bad["loi_inversion_warning"])

        # 6. Multi-column Table Auditor separation + 10 former FP exemptions + Rules 9 & 10
        tbl_mode = "Wavenumber\tMode\tAssignment\n2180\tATR-Diamond\tC#C alkyne stretching\n2350\tATR-Diamond\tC#C alkyne stretching\n"
        aud_mode = audit_ftir_peak_table(tbl_mode)
        self.assertEqual(aud_mode["error_count"], 2)

        tbl_r9_10 = "Wavenumber\tAssignment\n1516\tC=O stretching in amide II\n1056\tC=O stretching in carbohydrate\n"
        aud_r9_10 = audit_ftir_peak_table(tbl_r9_10)
        codes = {f["code"] for f in aud_r9_10["flags"]}
        self.assertIn("LIGNIN_1510_WRONG_BOND", codes)
        self.assertIn("CARB_CO_AS_CARBONYL", codes)

        tbl_clean = (
            "Wavenumber\tAssignment\n"
            "1740\tCellulose acetate ester C=O stretch\n"
            "1735\tDialdehyde cellulose aldehyde carbonyl\n"
            "1330\tMethoxyl C-O in S-units\n"
            "2350\tAdsorbed CO2 capture peak in biochar\n"
            "2240\tCyanoethylated cellulose nitrile C#N\n"
            "1640\tAdsorbed water H-O-H bend (compare O-H stretching)\n"
        )
        aud_clean = audit_ftir_peak_table(tbl_clean)
        self.assertEqual(aud_clean["error_count"], 0, f"Unexpected FPs: {aud_clean['flags']}")

        # 7. Unsigned scientific decimal float in JCAMP-DX AFFN (1.23E-1 / 1.23E0) + phase cube alias
        sci_lines = "\n".join(
            f"{400 + i * 20} 1.23E-1 2.50E-1 1.10E-1 0.50E-1 1.05E0"
            for i in range(5)
        )
        jdx_sci = (
            "##TITLE=SciFloat\n##JCAMP-DX=4.24\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n"
            "##FIRSTX=400\n##LASTX=1000\n##XFACTOR=1\n##YFACTOR=1\n##NPOINTS=25\n"
            f"##XYDATA=(X++(Y..Y))\n{sci_lines}\n##END=\n"
        ).encode("ascii")
        parsed_sci = parse_jcamp_bytes(jdx_sci, "sci.jdx")
        self.assertEqual(len(parsed_sci["points"]), 25)
        self.assertEqual(compute_phase_cube(self.avicel_atr["points"], self.avicel_atr["y_mode_orig"])["regime_code"], "cellulose_rich_or_delignified")


if __name__ == "__main__":
    unittest.main()
