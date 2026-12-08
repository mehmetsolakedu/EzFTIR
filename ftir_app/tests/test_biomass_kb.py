"""Comprehensive verification tests for the Verified Active-SCIE Biomass FTIR Reading Database."""
import copy
import math
import random
import re
import unittest

from ftir_app.analysis import analyze
from ftir_app.biomass_kb import (
    _escape_bibtex_text,
    canonical_kb_sha256,
    export_bibtex,
    get_kb_catalog,
    get_kb_meta,
    load_kb,
    validate_kb,
)
from ftir_app.db import BiomassFTIRDB
from ftir_app.physics import compute_loi_star, to_absorbance_asc
from ftir_app.server import load_source, source_by_id


def _gauss(wn, center, amp, fwhm):
    sigma = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    return amp * math.exp(-0.5 * ((wn - center) / sigma) ** 2)


def _make_spectrum(bands, wn_start=4000.0, wn_end=400.0, step=1.0, y_mode="absorbance", base_fn=None):
    n = int(round(abs(wn_start - wn_end) / step)) + 1
    sgn = -1.0 if wn_start > wn_end else 1.0
    pts = []
    for k in range(n):
        wn = wn_start + sgn * step * k
        a = base_fn(wn) if base_fn else 0.02
        for c, amp, fwhm in bands:
            a += _gauss(wn, c, amp, fwhm)
        if y_mode == "absorbance":
            y = a
        elif y_mode == "transmittance_pct":
            y = 100.0 * (10.0 ** (-a))
        else:
            y = 10.0 ** (-a)
        pts.append([round(wn, 4), y])
    return {
        "id": "kb-test",
        "label": "KB Test Spectrum",
        "source_label": "UnitTest",
        "filename": "kb_test.csv",
        "sha256": None,
        "sheet": "CSV",
        "row_range": [2, len(pts) + 1],
        "source_columns": {"x": "A", "y": "B"},
        "source_units": {"x": "cm-1", "y": y_mode},
        "conditions": {},
        "notes": [],
        "points": pts,
        "point_sha256": None,
    }


class TestBiomassKBIntegrity(unittest.TestCase):
    def test_kb_schema_counts_active_scie_only_and_zero_orphans(self):
        kb, canon_sha, file_sha = load_kb(force_reload=True)
        stats = validate_kb(kb)
        self.assertEqual(len(canon_sha), 64)
        self.assertEqual(len(file_sha), 64)
        self.assertEqual(canon_sha, canonical_kb_sha256(kb))
        self.assertEqual(stats["kb_version"], "4.0.4")
        self.assertEqual(stats["domain"], "biomass_ftir_only")
        self.assertGreaterEqual(stats["source_count"], 450)
        self.assertGreaterEqual(stats["full_text_undermind_pdf_count"], 55)
        self.assertGreaterEqual(stats["full_text_pmc_xml_count"], 290)
        self.assertGreaterEqual(stats["full_text_verified_count"], 350)
        self.assertGreaterEqual(stats["unique_journal_count"], 95)
        self.assertGreaterEqual(stats["empirical_observation_count"], 8500)
        self.assertGreaterEqual(stats["bands_with_empirical_obs_count"], 100)
        self.assertGreaterEqual(stats["misassignment_audit_count"], 60)
        self.assertEqual(stats["profile_count"], 21)
        self.assertEqual(stats["artifact_count"], 6)
        self.assertEqual(stats["band_count"], 103)
        self.assertEqual(stats["index_count"], 11)
        self.assertEqual(stats["corroboration_rule_count"], 12)
        self.assertEqual(stats["orphan_source_count"], 0)
        self.assertEqual(stats["non_scie_source_count"], 0)

        # Verify Layer 2 empirical literature statistics on flagship bands
        by_id = {b["id"]: b for b in kb["bands"]}
        for bid in ("BIO04", "BIO10", "BIO13", "BIO22", "BIO41", "BIO45"):
            es = by_id[bid]["empirical_stats"]
            self.assertGreater(es["n_observations"], 80)
            self.assertGreater(es["n_papers_empirical"], 60)
            self.assertIsNotNone(es["median_cm1"])
            self.assertIsNotNone(es["q25_cm1"])
            self.assertIsNotNone(es["q75_cm1"])
            self.assertLessEqual(es["q25_cm1"], es["median_cm1"])
            self.assertLessEqual(es["median_cm1"], es["q75_cm1"])
            self.assertIsNotNone(es["atr_minus_kbr_cm1"])
            self.assertGreaterEqual(len(es["sample_observations"]), 3)
        # Validate misassignment audit schema rejection on dangling source
        bad_audit = copy.deepcopy(kb)
        bad_audit["misassignment_audit"][0]["source_id"] = "nonexistent_audit_src"
        with self.assertRaises(ValueError):
            validate_kb(bad_audit)

    def test_validator_rejects_non_scie_dangling_and_orphan_sources(self):
        kb, _, _ = load_kb()

        # Non-SCIE source rejected
        bad_scie = copy.deepcopy(kb)
        bad_scie["sources"][0]["indexing_status"] = "ESCI"
        with self.assertRaises(ValueError):
            validate_kb(bad_scie)

        # Dangling citation rejected
        bad_ref = copy.deepcopy(kb)
        bad_ref["bands"][0]["source_ids"].append("nonexistent_paper_2099")
        with self.assertRaises(ValueError):
            validate_kb(bad_ref)

        # Uncited orphan source rejected
        orphan = copy.deepcopy(kb)
        orphan["sources"].append(
            {
                **orphan["sources"][0],
                "id": "uncited_orphan_2026",
                "cite_key": "Orp26",
            }
        )
        with self.assertRaises(ValueError):
            validate_kb(orphan)

        # Non-biomass domain rejected
        bad_dom = copy.deepcopy(kb)
        bad_dom["meta"]["domain"] = "general_polymers"
        with self.assertRaises(ValueError):
            validate_kb(bad_dom)

        # Invalid index companion window rejected
        bad_comp = copy.deepcopy(kb)
        sg = next(i for i in bad_comp["indices"] if i["id"] == "SG_RATIO")
        sg["companion"]["num_window_cm1"] = [1630.0, 1650.0]  # outside num_base_cm1 [1566, 1626]
        with self.assertRaises(ValueError):
            validate_kb(bad_comp)

        # Invalid index center rejected
        bad_center = copy.deepcopy(kb)
        bad_center["indices"][0]["num_center_cm1"] = 0.0
        with self.assertRaises(ValueError):
            validate_kb(bad_center)

        # Missing corroboration target_windows_cm1 rejected
        bad_corr = copy.deepcopy(kb)
        bad_corr["corroboration_rules"][0]["target_windows_cm1"] = [[1405.0, 1455.0]]
        with self.assertRaises(ValueError):
            validate_kb(bad_corr)

    def test_curator_exclusions_enforced_in_normative_core(self):
        kb, _, _ = load_kb()
        artifacts_by_id = {a["id"]: a for a in kb["artifacts"]}
        # Gogna & Goacher (2018) MUST NOT be cited for diamond 2-phonon or ZnSe cutoff
        self.assertNotIn("gogna2018", artifacts_by_id["ART02_DIAMOND_ATR"]["source_ids"])
        self.assertNotIn("gogna2018", artifacts_by_id["ART04_ATR_CUTOFF"]["source_ids"])

        # Barone 2020: 2958 is asymmetric CH3 (not CH2), 1735 is hemicellulose/ester (not cellulose)
        bands_by_id = {b["id"]: b for b in kb["bands"]}
        self.assertIn("CH₃", bands_by_id["BIO09"]["name_en"])
        self.assertEqual(bands_by_id["BIO13"]["constituent"], "hemicellulose")
        # Mun 2021 typo 1116 rejected: HGS ester sits at BIO35 (1160)
        self.assertEqual(bands_by_id["BIO35"]["wn_center"], 1160.0)
        # Traore 2018 row 23 rejected: 1509 is lignin aromatic skeletal
        self.assertEqual(bands_by_id["BIO22"]["constituent"], "lignin")

    def test_artifact_quarantine_co2_diamond_negative_bg_h2o_and_cutoff(self):
        # Inject CO2 2348, diamond artifact 2100, sharp H2O vapor spike 1660 (FWHM=6),
        # CO2 bend 668, silica 468, and a negative absorbance dip at 1900 cm-1
        sp = _make_spectrum(
            [
                (2348.0, 0.30, 18.0),
                (2100.0, 0.18, 30.0),
                (1660.0, 0.25, 6.0),
                (1510.0, 0.35, 24.0),
                (668.0, 0.22, 16.0),
                (468.0, 0.30, 28.0),
            ],
            base_fn=lambda w: -0.05 if 1880.0 <= w <= 1920.0 else 0.02,
        )
        res = analyze(sp, sampling_mode_hint="atr_diamond_uncorrected", kb_profile="raw_lignocellulosic_general")
        kb = res["biomass_kb"]
        alert_ids = {a["id"] for a in kb["artifact_alerts"]}
        self.assertEqual(
            alert_ids,
            {
                "ART01_CO2_ASYM",
                "ART02_DIAMOND_ATR",
                "ART03_NEGATIVE_BG",
                "ART04_ATR_CUTOFF",
                "ART05_H2O_VAPOR",
                "ART06_CO2_BEND",
            },
        )
        by_wn = {round(fm["wavenumber_cm1"]): fm for fm in kb["feature_matches"]}
        # 2348 and 2100 MUST be quarantined with zero biomass candidates
        self.assertTrue(by_wn[2348]["quarantined_artifact"])
        self.assertEqual(by_wn[2348]["candidates"], [])
        self.assertTrue(by_wn[2100]["quarantined_artifact"])
        self.assertEqual(by_wn[2100]["candidates"], [])
        # 1510 stays clean and matches lignin BIO22
        self.assertFalse(by_wn[1510]["quarantined_artifact"])
        self.assertEqual(by_wn[1510]["candidates"][0]["band_id"], "BIO22")
        # 668 flagged ART06_CO2_BEND but not blindly erased from BIO53 candidate
        self.assertIn("ART06_CO2_BEND", by_wn[668]["artifact_flags"])
        self.assertFalse(by_wn[668]["quarantined_artifact"])

    def test_cooccurrence_corroborations_anti_crosstalk_and_profile_independence(self):
        # Complete calcite + silica + G-lignin + S-lignin (NO oxalate 1317/781/518!)
        sp_mineral_lignin = _make_spectrum(
            [
                (1618.0, 0.30, 18.0),
                (1425.0, 0.40, 24.0),
                (1327.0, 0.24, 16.0),
                (1268.0, 0.24, 16.0),
                (1142.0, 0.20, 14.0),
                (1126.0, 0.22, 14.0),
                (1086.0, 0.50, 26.0),
                (876.0, 0.28, 16.0),
                (856.0, 0.22, 14.0),
                (834.0, 0.22, 14.0),
                (795.0, 0.28, 18.0),
                (712.0, 0.20, 14.0),
                (468.0, 0.35, 24.0),
            ]
        )
        # Calcite & silica MUST corroborate regardless of selected profile (including default raw lignocellulosic)
        for prof in ("pyrolysis_biochar_ash", "raw_lignocellulosic_general"):
            res_p = analyze(sp_mineral_lignin, kb_profile=prof, sampling_mode_hint="kbr_transmission")
            corr_p = {c["id"]: c["status"] for c in res_p["biomass_kb"]["corroborations"]}
            self.assertEqual(corr_p["CORR_CALCITE"], "corroborated")
            self.assertEqual(corr_p["CORR_SILICA"], "corroborated")
            # Silica 795 + 468 MUST NOT falsely corroborate Ca-oxalate (requires 781 / 518)
            self.assertEqual(corr_p["CORR_OXALATE"], "partial")

        res_hw = analyze(sp_mineral_lignin, kb_profile="wood_hardwood_GS", sampling_mode_hint="kbr_transmission")
        corr_h = {c["id"]: c["status"] for c in res_hw["biomass_kb"]["corroborations"]}
        self.assertEqual(corr_h["CORR_G_LIGNIN"], "corroborated")
        self.assertEqual(corr_h["CORR_S_LIGNIN"], "corroborated")

        # True Ca-oxalate (1618 + 1317 + 781 + 518) + C-O (1080) MUST corroborate oxalate and NOT silica (no 468)
        sp_ox = _make_spectrum(
            [(1618.0, 0.35, 18.0), (1317.0, 0.30, 16.0), (1080.0, 0.45, 24.0), (781.0, 0.24, 14.0), (518.0, 0.30, 18.0)]
        )
        corr_ox = {c["id"]: c["status"] for c in analyze(sp_ox, kb_profile="herbaceous_grass_HGS")["biomass_kb"]["corroborations"]}
        self.assertEqual(corr_ox["CORR_OXALATE"], "corroborated")
        self.assertEqual(corr_ox["CORR_SILICA"], "partial")

        # Cellulose I-beta (710) or Calcite (712) + 2920/2850 MUST NOT falsely corroborate cuticular wax (724)
        sp_no_wax = _make_spectrum([(2920.0, 0.30, 28.0), (2850.0, 0.22, 24.0), (710.0, 0.25, 14.0)])
        corr_nw = {c["id"]: c["status"] for c in analyze(sp_no_wax)["biomass_kb"]["corroborations"]}
        self.assertEqual(corr_nw["CORR_WAX"], "partial")

        # Single peak at 1425 cm-1 alone MUST be 'partial', never 'corroborated'
        sp_single = _make_spectrum([(1425.0, 0.40, 24.0)])
        res_s = analyze(sp_single, kb_profile="pyrolysis_biochar_ash")
        corr_s = {c["id"]: c["status"] for c in res_s["biomass_kb"]["corroborations"]}
        self.assertEqual(corr_s["CORR_CALCITE"], "partial")

    def test_strictly_lignocellulosic_no_microalgae_profile_and_tier_priority(self):
        # Strictly lignocellulosic v3.0.0: microalgae_aquatic & BIO31 removed
        kb, _, _ = load_kb()
        self.assertNotIn("microalgae_aquatic", [p["id"] for p in kb["profiles"]])
        self.assertNotIn("BIO31", [b["id"] for b in kb["bands"]])
        sp = _make_spectrum([(1509.0, 0.45, 20.0)])
        with self.assertRaises(ValueError):
            analyze(sp, kb_profile="microalgae_aquatic")
        res = analyze(sp, kb_profile="wood_softwood_G", kb_tolerance_cm1=4.0)
        fm = {round(f["wavenumber_cm1"]): f for f in res["biomass_kb"]["feature_matches"]}
        cands = fm[1509]["candidates"]
        self.assertEqual(cands[0]["band_id"], "BIO22")
        # Full-text tiers (full_text_verified / full_text_pmc_xml_table) must rank above metadata_cross_cited
        sources_by_id = {s["id"]: s for s in kb["sources"]}
        top_tiers = [sources_by_id[sid]["verification_tier"] for sid in cands[0]["source_ids"][:3]]
        self.assertTrue(all(t in ("full_text_verified", "full_text_pmc_xml_table") for t in top_tiers))

    def test_dual_convention_indices_grid_invariance_transmittance_block_and_atr_guard(self):
        bands = [
            (3336.0, 0.50, 180.0),
            (2900.0, 0.25, 45.0),
            (1600.0, 0.30, 26.0),
            (1509.0, 0.30, 20.0),
            (1429.0, 0.24, 18.0),
            (1372.0, 0.20, 18.0),
            (1336.0, 0.16, 16.0),
            (1270.0, 0.15, 16.0),
            (897.0, 0.20, 18.0),
            (670.0, 0.16, 18.0),
        ]
        sp_desc = _make_spectrum(bands, wn_start=4000.0, wn_end=400.0, y_mode="absorbance")
        sp_asc = _make_spectrum(bands, wn_start=400.0, wn_end=4000.0, y_mode="absorbance")

        r_desc = analyze(sp_desc, sampling_mode_hint="atr_diamond_uncorrected", kb_profile="cellulose_pretreated")
        r_asc = analyze(sp_asc, sampling_mode_hint="atr_diamond_uncorrected", kb_profile="cellulose_pretreated")

        idx_desc = {i["id"]: i for i in r_desc["biomass_kb"]["indices"]}
        idx_asc = {i["id"]: i for i in r_asc["biomass_kb"]["indices"]}
        for iid in idx_desc:
            self.assertEqual(idx_desc[iid]["height_ratio"], idx_asc[iid]["height_ratio"])
            self.assertEqual(idx_desc[iid]["area_ratio"], idx_asc[iid]["area_ratio"])

        # ATR penetration-depth bias factors exactness & warning behavior
        self.assertAlmostEqual(idx_desc["TCI"]["atr_depth_bias_factor"], 2900.0 / 1372.0, places=3)
        self.assertTrue(idx_desc["TCI"]["atr_warning_active"])
        self.assertAlmostEqual(idx_desc["HBI"]["atr_depth_bias_factor"], 1336.0 / 3336.0, places=3)
        self.assertTrue(idx_desc["HBI"]["atr_warning_active"])
        self.assertFalse(idx_desc["CLL_CROSSLINKED_LIGNIN"]["atr_warning_active"])  # 1600/1508 = 1.061 -> low

        # In KBr transmission, ATR warnings MUST be False
        r_kbr = analyze(sp_desc, sampling_mode_hint="kbr_transmission")
        for item in r_kbr["biomass_kb"]["indices"]:
            self.assertFalse(item["atr_warning_active"])

        # In %T and 0-1 T, ALL indices MUST be null & blocked
        for y_mode in ("transmittance_pct", "transmittance_frac"):
            sp_t = _make_spectrum(bands, y_mode=y_mode)
            r_t = analyze(sp_t)
            self.assertEqual(r_t["biomass_kb"]["indices_blocked_reason"], "blocked_transmittance_scale")
            for item in r_t["biomass_kb"]["indices"]:
                self.assertIsNone(item["height_ratio"])
                self.assertIsNone(item["area_ratio"])
                self.assertEqual(item["status"], "blocked_transmittance_scale")
            self.assertIn("kb_indices_blocked_transmittance", {w["code"] for w in r_t["warnings"]})

        # Beer-Lambert A > 1.2 saturation risk flagged transparently
        sp_sat = _make_spectrum([(1509.0, 1.45, 22.0), (1372.0, 0.30, 20.0)])
        r_sat = analyze(sp_sat)
        lc1 = next(i for i in r_sat["biomass_kb"]["indices"] if i["id"] == "LC1_LIGNIN_CARB_1372")
        self.assertTrue(lc1["saturation_risk"])

    def test_opt_in_d2_shoulder_detection_resolves_hidden_subband(self):
        # Strong broad band at 1032 + hidden shoulder at 1062 (too close to form a 0th-order maximum)
        sp = _make_spectrum([(1032.0, 0.90, 62.0), (1062.0, 0.16, 20.0)], wn_start=1400.0, wn_end=800.0, step=2.0)
        res_off = analyze(sp, window=11, poly_order=2, detect_d2_shoulders=False)
        self.assertEqual(len(res_off["peaks"]), 1)
        self.assertEqual(res_off["biomass_kb"]["d2_shoulders"], [])

        res_on = analyze(sp, window=11, poly_order=2, detect_d2_shoulders=True)
        shoulders = res_on["biomass_kb"]["d2_shoulders"]
        self.assertGreaterEqual(len(shoulders), 1)
        self.assertTrue(any(abs(s["wavenumber_cm1"] - 1062.0) <= 6.0 for s in shoulders))
        d2_matches = [m for m in res_on["biomass_kb"]["feature_matches"] if m["feature_type"] == "shoulder_d2"]
        self.assertTrue(any(any(c["band_id"] == "BIO40" for c in m["candidates"]) for m in d2_matches))

    def test_catalog_filter_and_bibtex_export_determinism(self):
        meta = get_kb_meta()
        self.assertGreaterEqual(meta["stats"]["source_count"], 450)
        self.assertEqual(meta["stats"]["band_count"], 103)
        self.assertGreaterEqual(meta["stats"]["misassignment_audit_count"], 60)

        cat = get_kb_catalog(query="calcite")
        self.assertTrue(any(b["id"] == "BIO25" for b in cat["bands"]))
        self.assertGreaterEqual(len(cat["misassignment_audit"]), 60)

        # Unicode subscript (SiO2/CaCO3), dash (Si-O-Si), and Turkish İ/I normalization
        cat_sio2 = get_kb_catalog(query="SiO2")
        self.assertTrue({"BIO39", "BIO50", "BIO54"}.issubset({b["id"] for b in cat_sio2["bands"]}))
        self.assertEqual(
            [b["id"] for b in get_kb_catalog(query="LİGNİN")["bands"]],
            [b["id"] for b in get_kb_catalog(query="lignin")["bands"]],
        )
        self.assertEqual(
            [b["id"] for b in get_kb_catalog(query="KALSİT")["bands"]],
            [b["id"] for b in get_kb_catalog(query="kalsit")["bands"]],
        )
        self.assertTrue(any(b["id"] == "BIO25" for b in get_kb_catalog(query="CaCO3")["bands"]))
        self.assertTrue(any(b["id"] == "BIO01" for b in get_kb_catalog(query="YAPISAL")["bands"]))

        cat_wn = get_kb_catalog(wn=1509.0, tolerance_cm1=5.0)
        self.assertTrue(any(b["id"] == "BIO22" for b in cat_wn["bands"]))

        bib1 = export_bibtex(["salem2023", "baker2014", "salem2023", "parikh2014"])
        bib2 = export_bibtex(["parikh2014", "baker2014", "salem2023"])
        self.assertEqual(bib1["bibtex"], bib2["bibtex"])
        self.assertEqual(bib1["count"], 3)
        self.assertIn("@article{Bak14,", bib1["bibtex"])
        self.assertIn("@incollection{Par14,", bib1["bibtex"])
        self.assertIn("@article{Sal23,", bib1["bibtex"])
        self.assertIn("10.1039/d2cs00569g", bib1["bibtex"])

        bib_all = export_bibtex(export_all=True)
        self.assertEqual(bib_all["count"], meta["stats"]["source_count"])

        with self.assertRaises(ValueError):
            export_bibtex(["not_a_real_source"])

    def test_indices_compute_under_qr_smoothing_windows_and_cropped_range(self):
        ser = load_source(source_by_id("ref_lignocellulosic_atr"))["series"][0]
        for win in (5, 11, 15, 21):
            res = analyze(ser, baseline_method="asls", window=win, kb_profile="raw_lignocellulosic_general")
            kb = res["biomass_kb"]
            self.assertIsNone(kb["indices_blocked_reason"], f"window={win} must not block interior indices")
            self.assertGreaterEqual(kb["summary"]["computed_index_count"], 6)
            by_id = {i["id"]: i for i in kb["indices"]}
            self.assertEqual(by_id["LOI"]["status"], "computed")
            self.assertEqual(by_id["TCI"]["status"], "computed")
            self.assertEqual(by_id["LC1_LIGNIN_CARB_1372"]["status"], "computed")

        # Cropped ATR range (4000..650 cm-1) with window=11: CELL_I_TO_II out/undefined, LOI & TCI valid
        sp_crop = _make_spectrum(
            [(2900.0, 0.25, 45.0), (1509.0, 0.30, 20.0), (1429.0, 0.24, 18.0), (1372.0, 0.20, 18.0), (897.0, 0.20, 18.0)],
            wn_start=4000.0,
            wn_end=650.0,
            step=2.0,
        )
        res_c = analyze(sp_crop, window=11, kb_profile="cellulose_pretreated")
        by_id_c = {i["id"]: i for i in res_c["biomass_kb"]["indices"]}
        self.assertIn(by_id_c["CELL_I_TO_II"]["status"], ("out_of_measured_range", "undefined_in_window"))
        self.assertEqual(by_id_c["LOI"]["status"], "computed")
        self.assertEqual(by_id_c["TCI"]["status"], "computed")

    def test_raw_baseline_saturation_edge_slope_and_companion_accounting(self):
        # Raw A = 1.55 (0.90 baseline + 0.65 peak) after linear baseline subtraction (corrected A = 0.65)
        # MUST still trigger Beer-Lambert detector saturation_risk (A > 1.2)
        sp_sat = _make_spectrum([(1509.0, 0.65, 22.0), (1372.0, 0.35, 20.0)], base_fn=lambda w: 0.90)
        res_sat = analyze(sp_sat, baseline_method="linear")
        lc1 = next(i for i in res_sat["biomass_kb"]["indices"] if i["id"] == "LC1_LIGNIN_CARB_1372")
        self.assertTrue(lc1["saturation_risk"])

        # Bundled Biochar + Silica Ash: non-relevant LOI must NOT report bogus 24.7 from 885 edge skirt;
        # Biochar companion (area_only_ratio) must report status="computed" (not "partial_convention")
        ser_bc = load_source(source_by_id("ref_nonuniform_baseline_drift"))["series"][0]
        res_bc = analyze(ser_bc, baseline_method="asls", kb_profile="pyrolysis_biochar_ash")
        by_id_bc = {i["id"]: i for i in res_bc["biomass_kb"]["indices"]}
        self.assertEqual(by_id_bc["LOI"]["status"], "weak_or_missing_band")
        self.assertIsNone(by_id_bc["LOI"]["height_ratio"])
        self.assertTrue(by_id_bc["LOI"]["edge_slope_only"])
        self.assertEqual(by_id_bc["BIOCHAR_AROM_COND"]["status"], "computed")
        self.assertEqual(by_id_bc["BIOCHAR_AROM_COND"]["companion"]["status"], "computed")
        self.assertIsNotNone(by_id_bc["BIOCHAR_AROM_COND"]["companion"]["area_ratio"])

        # Bundled Lignocellulosic & Hardwood: absent 670 cm-1 band must NOT blow up Cell I->II
        for sid, tym in (("ref_lignocellulosic_atr", "source"), ("ref_wood_kbr_transmittance", "absorbance")):
            ser = load_source(source_by_id(sid))["series"][0]
            r = analyze(ser, target_y_mode=tym, baseline_method="asls")
            c12 = next(i for i in r["biomass_kb"]["indices"] if i["id"] == "CELL_I_TO_II")
            self.assertEqual(c12["status"], "weak_or_missing_band")
            self.assertIsNone(c12["height_ratio"])
            self.assertIsNone(c12["area_ratio"])

        # High-T 700C Biochar (no aliphatic 2920): companion Keiluweit ratio alone counts as computed
        sp_700 = _make_spectrum([(1585.0, 0.55, 45.0), (876.0, 0.30, 22.0), (815.0, 0.28, 22.0), (750.0, 0.25, 22.0)])
        r_700 = analyze(sp_700, kb_profile="pyrolysis_biochar_ash")
        ix_700 = next(i for i in r_700["biomass_kb"]["indices"] if i["id"] == "BIOCHAR_AROM_COND")
        self.assertEqual(ix_700["status"], "weak_or_missing_band")
        self.assertEqual(ix_700["companion"]["status"], "computed")
        self.assertEqual(r_700["biomass_kb"]["summary"]["computed_index_count"], 1)
        self.assertIn("keiluweit2010", r_700["biomass_kb"]["matched_source_ids"])

        # Near-edge monotonic skirt in HBI denominator ([1315..1345] on broad 1420 + 1310 shoulder) must NOT
        # produce a blown-up HBI height ratio when 1336 cm-1 is absent (edge_slope_only guard)
        sp_hbi_skirt = _make_spectrum(
            [(3330.0, 0.035, 280.0), (1420.0, 0.038, 100.0), (1314.0, 0.004, 24.0), (1027.0, 0.084, 95.0)],
            step=1.0,
        )
        r_hbi = analyze(sp_hbi_skirt, window=11, kb_profile="raw_lignocellulosic_general")
        ix_hbi = next(i for i in r_hbi["biomass_kb"]["indices"] if i["id"] == "HBI")
        self.assertEqual(ix_hbi["status"], "weak_or_missing_band")
        self.assertIsNone(ix_hbi["height_ratio"])
        self.assertTrue(ix_hbi["edge_slope_only"])

    def test_negative_transmittance_art03_and_noisy_d2_shoulder_guard(self):
        # Negative %T and fractional T must trigger ART03_NEGATIVE_BG
        for y_mode, bad_val in (("transmittance_pct", -5.0), ("transmittance_frac", -0.05)):
            sp = _make_spectrum([], y_mode=y_mode)
            sp["points"][500][1] = bad_val
            res = analyze(sp)
            alert_ids = {a["id"] for a in res["biomass_kb"]["artifact_alerts"]}
            self.assertIn("ART03_NEGATIVE_BG", alert_ids)

        # Realistic noisy 4 cm-1 ATR wood spectrum with hidden shoulder at 1056 on flank of 1032
        rng = random.Random(42)
        sp_noisy = _make_spectrum(
            [
                (3340.0, 0.35, 250.0),
                (2920.0, 0.18, 55.0),
                (1735.0, 0.22, 26.0),
                (1600.0, 0.16, 32.0),
                (1509.0, 0.15, 22.0),
                (1425.0, 0.17, 28.0),
                (1372.0, 0.14, 24.0),
                (1244.0, 0.20, 34.0),
                (1160.0, 0.18, 28.0),
                (1056.0, 0.28, 30.0),
                (1032.0, 0.65, 50.0),
                (897.0, 0.12, 22.0),
            ],
            step=4.0,
        )
        for pt in sp_noisy["points"]:
            pt[1] += rng.gauss(0.0, 0.0025)
        for win in (1, 5, 11):
            r = analyze(
                sp_noisy,
                baseline_method="asls",
                window=win,
                detect_d2_shoulders=True,
                sampling_mode_hint="atr_diamond_uncorrected",
            )
            kb = r["biomass_kb"]
            # Must NOT flood baseline noise or trigger false ART01_CO2_ASYM
            self.assertLessEqual(len(kb["d2_shoulders"]), 4)
            self.assertNotIn("ART01_CO2_ASYM", {a["id"] for a in kb["artifact_alerts"]})
            self.assertTrue(any(abs(s["wavenumber_cm1"] - 1056.0) <= 10.0 for s in kb["d2_shoulders"]))
            self.assertGreaterEqual(kb["summary"]["computed_index_count"], 6)

    def test_bibtex_full_catalog_portable_ascii_syntax_and_required_fields(self):
        bib = export_bibtex(export_all=True)
        text = bib["bibtex"]
        expected_n = get_kb_meta()["stats"]["source_count"]
        self.assertEqual(bib["count"], expected_n)
        self.assertGreaterEqual(bib["count"], 450)
        # Strictly 7-bit ASCII portable across legacy 8-bit bibtex+pdflatex and modern biber+xelatex
        self.assertTrue(all(ord(ch) < 128 for ch in text), "BibTeX export must be 100% portable 7-bit ASCII")

        entries = re.findall(r"@(\w+)\{([^,]+),\n(.*?)\n\}", text, flags=re.S)
        self.assertEqual(len(entries), expected_n)
        for etype, ckey, body in entries:
            self.assertIn(etype, ("article", "incollection"))
            # Balanced braces in every entry body
            depth = 0
            for ch in body:
                if ch == "{":
                    depth += 1
                elif ch == "}":
                    depth -= 1
                self.assertGreaterEqual(depth, 0, f"Unbalanced closing brace in {ckey}")
            self.assertEqual(depth, 0, f"Unbalanced braces in {ckey}")
            for req in ("author", "title", "year", "doi"):
                self.assertRegex(body, rf"(?m)^\s*{req}\s*=", f"{ckey} missing {req}")
            if etype == "incollection":
                for req in ("booktitle", "editor", "publisher"):
                    self.assertRegex(body, rf"(?m)^\s*{req}\s*=", f"@incollection {ckey} missing {req}")
            else:
                self.assertRegex(body, r"(?m)^\s*journal\s*=", f"@article {ckey} missing journal")

        # Specific bibliographic accuracy verifications
        self.assertIn("Capek, P. and Sasinkov{\\'a}, V. and Wellner, N. and Ebringerov{\\'a}, A.", text)
        self.assertIn("publisher = {Academic Press}", text)
        self.assertIn("editor    = {Sparks, Donald L.}", text)
        self.assertIn("D'Elia, Luigi", text)
        self.assertIn("Szyma{\\'n}ska-Chargot, Monika", text)
        self.assertIn("pages     = {1771--1791}", text)

        # Escaping of all LaTeX-sensitive characters
        esc = _escape_bibtex_text(r"$100 & 50% #1 _x ~ ^ {a} \b")
        for tok in (r"\$", r"\&", r"\%", r"\#", r"\_", r"\textasciitilde{}", r"\textasciicircum{}", r"\{", r"\}", r"\textbackslash{}"):
            self.assertIn(tok, esc)

    def test_carbonate_loi_parity_and_denominator_noise_floor_guard(self):
        # 1. High-SNR calcite+cellulose waste (strong 1420 + sharp 875 + 712 + real 897, a873 >= 2.5 * a897):
        #    Quick Interpret AND Advanced Lab biomass_kb MUST both actively suppress LOI with carbonate warning
        sp_calc_high = _make_spectrum(
            [
                (3335.0, 0.35, 250.0),
                (2900.0, 0.16, 55.0),
                (1420.0, 0.35, 65.0),
                (1372.0, 0.08, 20.0),
                (1030.0, 0.50, 60.0),
                (897.0, 0.06, 16.0),
                (875.0, 0.18, 9.0),
                (712.0, 0.045, 12.0),
            ],
            step=1.0,
        )
        lo_hi = compute_loi_star(sp_calc_high["points"], "absorbance")
        self.assertTrue(lo_hi["carbonate_interference"])
        self.assertIsNone(lo_hi["loi_classic"])

        res_hi = analyze(sp_calc_high, kb_profile="herbaceous_grass_HGS")
        kb_hi = res_hi["biomass_kb"]
        self.assertTrue(kb_hi["carbonate_interference"])
        self.assertIsNotNone(kb_hi["carbonate_guard"])
        self.assertTrue(kb_hi["carbonate_guard"]["active"])
        self.assertTrue(kb_hi["carbonate_guard"]["loi_suppressed"])
        self.assertTrue(kb_hi["carbonate_guard"]["calcite_712_support"])
        self.assertIn("kb_loi_carbonate_interference", {w["code"] for w in res_hi["warnings"]})
        by_id_hi = {i["id"]: i for i in kb_hi["indices"]}
        self.assertEqual(by_id_hi["LOI"]["status"], "blocked_carbonate_interference")
        self.assertIsNone(by_id_hi["LOI"]["height_ratio"])
        self.assertIsNone(by_id_hi["LOI"]["area_ratio"])
        self.assertTrue(by_id_hi["LOI"]["carbonate_interference"])
        self.assertTrue(by_id_hi["LOI"]["carbonate_suppressed"])
        self.assertTrue(by_id_hi["LOI"]["carbonate_warning_en"])
        self.assertTrue(by_id_hi["LOI"]["carbonate_warning_tr"])
        # TCI stays valid and unaffected by carbonate guard
        self.assertEqual(by_id_hi["TCI"]["status"], "computed")
        self.assertFalse(by_id_hi["TCI"]["carbonate_interference"])

        # 2. Moderate calcite + strong cellulose (a873 < 2.5 * a897): LOI stays numeric with active warning parity
        sp_calc_mod = _make_spectrum(
            [
                (2900.0, 0.14, 50.0),
                (1422.0, 0.22, 65.0),
                (1372.0, 0.07, 20.0),
                (1030.0, 0.45, 55.0),
                (874.0, 0.06, 15.0),
                (897.0, 0.04, 16.0),
            ],
            step=1.0,
        )
        res_mod = analyze(sp_calc_mod, kb_profile="herbaceous_grass_HGS")
        kb_mod = res_mod["biomass_kb"]
        self.assertTrue(kb_mod["carbonate_interference"])
        self.assertFalse(kb_mod["carbonate_guard"]["loi_suppressed"])
        loi_mod = next(i for i in kb_mod["indices"] if i["id"] == "LOI")
        self.assertEqual(loi_mod["status"], "computed")
        self.assertIsNotNone(loi_mod["height_ratio"])
        self.assertTrue(loi_mod["carbonate_interference"])
        self.assertFalse(loi_mod["carbonate_suppressed"])

        # 3. Clean wood/cellulose spectrum (no calcite) must NOT false-trigger carbonate guard
        sp_clean = _make_spectrum(
            [
                (3336.0, 0.45, 220.0),
                (2900.0, 0.22, 50.0),
                (1429.0, 0.20, 20.0),
                (1372.0, 0.16, 18.0),
                (1336.0, 0.10, 18.0),
                (1030.0, 0.55, 65.0),
                (897.0, 0.14, 18.0),
            ],
            step=1.0,
        )
        res_clean = analyze(sp_clean, kb_profile="cellulose_pretreated")
        self.assertFalse(res_clean["biomass_kb"]["carbonate_interference"])
        self.assertIsNone(res_clean["biomass_kb"]["carbonate_guard"])
        self.assertNotIn("kb_loi_carbonate_interference", {w["code"] for w in res_clean["warnings"]})
        by_id_clean = {i["id"]: i for i in res_clean["biomass_kb"]["indices"]}
        self.assertEqual(by_id_clean["LOI"]["status"], "computed")
        self.assertEqual(by_id_clean["TCI"]["status"], "computed")
        self.assertEqual(by_id_clean["HBI"]["status"], "computed")

        # 4. Large-span spectrum (y_range ~ 1.0) with tiny 0.003 A (0.3% span) bump in 1336 cm-1 denominator:
        #    MUST be suppressed cleanly as weak_or_missing_band (no ratio ~200+ blow-up past fixed 0.002 ceiling)
        sp_tiny_den = _make_spectrum(
            [
                (3336.0, 0.85, 250.0),
                (1336.0, 0.003, 18.0),
                (1030.0, 1.00, 70.0),
            ],
            step=1.0,
        )
        res_tiny = analyze(sp_tiny_den, kb_profile="raw_lignocellulosic_general")
        hbi_tiny = next(i for i in res_tiny["biomass_kb"]["indices"] if i["id"] == "HBI")
        self.assertEqual(hbi_tiny["status"], "weak_or_missing_band")
        self.assertIsNone(hbi_tiny["height_ratio"])
        self.assertIsNone(hbi_tiny["area_ratio"])

        # 5. Canonical 873.0 cm-1 calcite (on the 870 cm-1 chord anchor) + broad 1420 cm-1 v3 under
        #    aggressive AsLS (lambda=1e3) must STILL block LOI as blocked_carbonate_interference (zero bypass)
        sp_calc_broad873 = _make_spectrum(
            [
                (3335.0, 0.35, 250.0),
                (2900.0, 0.16, 55.0),
                (1420.0, 0.35, 110.0),
                (1372.0, 0.08, 20.0),
                (1030.0, 0.50, 60.0),
                (897.0, 0.06, 16.0),
                (873.0, 0.18, 9.0),
                (712.0, 0.045, 12.0),
            ],
            step=1.0,
        )
        for bm, lam, win in (("none", 1e5, 1), ("asls", 1e3, 1), ("asls", 1e3, 11)):
            res_b = analyze(
                sp_calc_broad873,
                kb_profile="herbaceous_grass_HGS",
                baseline_method=bm,
                asls_lambda=lam,
                window=win,
            )
            kb_b = res_b["biomass_kb"]
            loi_b = next(i for i in kb_b["indices"] if i["id"] == "LOI")
            self.assertTrue(kb_b["carbonate_interference"], f"broad873 {bm}/{lam}/{win}")
            self.assertTrue(kb_b["carbonate_guard"]["loi_suppressed"], f"broad873 guard {bm}/{lam}/{win}")
            self.assertEqual(loi_b["status"], "blocked_carbonate_interference", f"broad873 status {bm}/{lam}/{win}")
            self.assertTrue(loi_b["carbonate_suppressed"], f"broad873 row {bm}/{lam}/{win}")
            self.assertIsNone(loi_b["height_ratio"])
            self.assertIsNone(loi_b["area_ratio"])

        # 6. Real DB spectra: SPEC0073 (previously HBI=24.89), SPEC0001 (edge-slope HBI area=44.1),
        #    SPEC0080 (biochar edge-slope LOI area=0.28), SPEC0207 (0.39% flat shelf HBI area=2411.9),
        #    SPEC2186/SPEC2187 (identical specimen scale invariance; previously 57.16 vs None),
        #    SPEC2199 (concave-dip HBI=53.36), SPEC2235 (calcite waste biochar), and SPEC2236 (valid DRIFTS cellulose)
        db = BiomassFTIRDB()
        try:
            for sid, checks in (
                ("SPEC0073", {"HBI": "weak_or_missing_band", "TCI": "computed"}),
                ("SPEC0001", {"HBI": "weak_or_missing_band", "LOI": "computed", "TCI": "computed"}),
                ("SPEC0080", {"HBI": "weak_or_missing_band", "LOI": "weak_or_missing_band", "TCI": "computed"}),
                ("SPEC0207", {"HBI": "weak_or_missing_band"}),
                ("SPEC2186", {"HBI": "weak_or_missing_band", "LOI": "computed", "TCI": "computed"}),
                ("SPEC2187", {"HBI": "weak_or_missing_band", "LOI": "computed", "TCI": "computed"}),
                ("SPEC2199", {"HBI": "weak_or_missing_band", "LOI": "computed", "TCI": "computed"}),
                ("SPEC2235", {"LOI": "weak_or_missing_band"}),
                ("SPEC2236", {"HBI": "computed", "LOI": "computed", "TCI": "computed"}),
            ):
                sp_db = db.get_spectrum(sid, include_points=True)
                ym = sp_db["y_mode_orig"] or "absorbance"
                pts = sp_db["points"]
                an_ym = ym if ym in ("absorbance", "transmittance_pct", "transmittance_frac") else "absorbance"
                if ym == "reflectance":
                    xs_a, ys_a = to_absorbance_asc(pts, "reflectance")
                    pts = [[round(xs_a[k], 4), ys_a[k]] for k in range(len(xs_a) - 1, -1, -1)]
                ser_db = {"id": sid, "label": sid, "source_units": {"x": "cm-1", "y": an_ym}, "points": pts}
                res_db = analyze(ser_db, target_y_mode="absorbance", window=1)
                kb_db = res_db["biomass_kb"]
                idx_db = {i["id"]: i for i in kb_db["indices"]}
                for iid, exp_status in checks.items():
                    self.assertEqual(idx_db[iid]["status"], exp_status, f"{sid} {iid}")
                    if exp_status in ("weak_or_missing_band", "blocked_carbonate_interference"):
                        self.assertIsNone(idx_db[iid]["height_ratio"], f"{sid} {iid} height")
                        self.assertIsNone(idx_db[iid]["area_ratio"], f"{sid} {iid} area")
                    else:
                        self.assertIsNotNone(idx_db[iid]["height_ratio"], f"{sid} {iid} height")
                if sid == "SPEC2235":
                    self.assertTrue(kb_db["carbonate_interference"])
                    self.assertTrue(idx_db["LOI"]["carbonate_interference"])
                    self.assertEqual(kb_db["carbonate_guard"]["loi_suppressed"], idx_db["LOI"]["carbonate_suppressed"])
                    self.assertFalse(idx_db["LOI"]["carbonate_suppressed"])
        finally:
            db.close()


if __name__ == "__main__":
    unittest.main()
