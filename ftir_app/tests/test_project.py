"""Unit tests for EZFTIR portable project persistence and SHA-256 verification."""
import copy
import json
import unittest

from ftir_app.project import make_project, validate_project


def _sample_series():
    return {
        "id": "s1",
        "label": "Benchmark A",
        "source_label": "Test Suite",
        "doi": None,
        "license": "MIT",
        "filename": "bench.csv",
        "sha256": "a" * 64,
        "sheet": "CSV",
        "row_range": [2, 7],
        "source_columns": {"x": "A", "y": "B"},
        "source_units": {"x": "cm-1", "y": "absorbance"},
        "conditions": {"sampling_mode": "ATR"},
        "notes": ["Synthetic test"],
        "points": [[4000.0, 0.1], [3500.0, 0.3], [3000.0, 0.8], [2500.0, 0.2], [2000.0, 0.1], [1500.0, 0.05]],
        "point_sha256": None,
    }


class TestProject(unittest.TestCase):
    def test_project_roundtrip_and_js_integer_float_invariance(self):
        proj = make_project(
            [_sample_series()],
            {"baseline_method": "asls", "asls_lambda": 1e6, "window": 5, "invert_x": True},
        )
        # Simulate JS JSON.stringify turning 4000.0 into 4000
        js_roundtrip = json.loads(json.dumps(proj))
        js_roundtrip["series_list"][0]["points"][0][0] = 4000
        validated = validate_project(js_roundtrip)
        self.assertEqual(validated["kind"], "ezftir-project")
        self.assertEqual(validated["settings"]["baseline_method"], "asls")

    def test_tampered_point_or_metadata_is_rejected(self):
        proj = make_project([_sample_series()], {})
        tampered = copy.deepcopy(proj)
        tampered["series_list"][0]["points"][2][1] = 0.81
        with self.assertRaises(ValueError) as ctx:
            validate_project(tampered)
        self.assertIn("checksum mismatch", str(ctx.exception))

        tampered_meta = copy.deepcopy(proj)
        tampered_meta["series_list"][0]["label"] = "Changed"
        with self.assertRaises(ValueError):
            validate_project(tampered_meta)

    def test_invalid_settings_and_extra_keys_rejected(self):
        with self.assertRaises(ValueError):
            make_project([_sample_series()], {"unknown_key": 1})
        with self.assertRaises(ValueError):
            make_project([_sample_series()], {"window": 5, "poly_order": 3})

        proj = make_project([_sample_series()], {})
        proj["extra_field"] = True
        with self.assertRaises(ValueError):
            validate_project(proj)

    def test_schema_v2_kb_settings_roundtrip_and_validation(self):
        proj = make_project(
            [_sample_series()],
            {
                "kb_enabled": True,
                "kb_profile": "pyrolysis_biochar_ash",
                "kb_tolerance_cm1": 15.0,
                "sampling_mode_hint": "atr_diamond_uncorrected",
                "detect_d2_shoulders": True,
            },
        )
        self.assertEqual(proj["schema_version"], 2)
        self.assertEqual(proj["settings"]["asls_lambda"], 1e6)
        validated = validate_project(proj)
        self.assertEqual(validated["schema_version"], 2)
        self.assertEqual(validated["settings"]["kb_profile"], "pyrolysis_biochar_ash")
        self.assertEqual(validated["settings"]["sampling_mode_hint"], "atr_diamond_uncorrected")
        self.assertTrue(validated["settings"]["detect_d2_shoulders"])

        for bad in (
            {"kb_profile": "plastic_pet"},
            {"kb_tolerance_cm1": 99.0},
            {"sampling_mode_hint": "raman"},
            {"kb_enabled": "true"},
        ):
            with self.assertRaises(ValueError):
                make_project([_sample_series()], bad)

    def test_automatic_backward_compatible_v1_to_v2_migration(self):
        # Construct an authentic schema v1 project (14 settings only, no KB keys)
        v2 = make_project([_sample_series()], {"baseline_method": "rubberband", "window": 5})
        v1 = copy.deepcopy(v2)
        v1["schema_version"] = 1
        v1["engine_version"] = "0.1.0"
        for kb_key in ("kb_enabled", "kb_profile", "kb_tolerance_cm1", "sampling_mode_hint", "detect_d2_shoulders"):
            v1["settings"].pop(kb_key)

        migrated = validate_project(v1)
        self.assertEqual(migrated["schema_version"], 2)
        self.assertEqual(migrated["settings"]["baseline_method"], "rubberband")
        self.assertEqual(migrated["settings"]["window"], 5)
        self.assertTrue(migrated["settings"]["kb_enabled"])
        self.assertEqual(migrated["settings"]["kb_profile"], "raw_lignocellulosic_general")
        self.assertEqual(migrated["settings"]["kb_tolerance_cm1"], 12.0)
        self.assertEqual(migrated["settings"]["sampling_mode_hint"], "unspecified")
        self.assertFalse(migrated["settings"]["detect_d2_shoulders"])

        # Re-validating the migrated v2 object must be idempotent
        revalidated = validate_project(migrated)
        self.assertEqual(revalidated["schema_version"], 2)

        # v1 project with unknown/v2 key mixed in MUST be rejected
        bad_v1 = copy.deepcopy(v1)
        bad_v1["settings"]["kb_profile"] = "wood_softwood_G"
        with self.assertRaises(ValueError):
            validate_project(bad_v1)

        # Tampered v1 project checksum MUST still be rejected
        tampered_v1 = copy.deepcopy(v1)
        tampered_v1["series_list"][0]["points"][0][1] = 0.99
        with self.assertRaises(ValueError):
            validate_project(tampered_v1)


if __name__ == "__main__":
    unittest.main()
