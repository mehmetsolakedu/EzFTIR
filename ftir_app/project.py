"""Portable EZFTIR project files (schema 2, with automatic v1 -> v2 migration): inputs and settings only; results are never trusted.

Checksums detect accidental or uncoordinated changes, not source authenticity.
Opening a project validates all inputs and recomputes analysis with the active engine.
"""
import hashlib
import hmac
import json
import math
import re
from datetime import datetime, timezone
from typing import Any, Dict, List

from . import VERSION
from .analysis import (
    DEFAULT_ASLS_LAMBDA,
    VALID_BASELINE_METHODS,
    VALID_POLY_ORDERS,
    VALID_TARGET_Y_MODES,
    VALID_WINDOWS,
    analyze,
)
from .biomass_kb import (
    DEFAULT_KB_PROFILE,
    DEFAULT_KB_TOLERANCE_CM1,
    MAX_KB_TOLERANCE_CM1,
    MIN_KB_TOLERANCE_CM1,
    VALID_SAMPLING_MODES,
    valid_kb_profiles,
)
from .readers import VALID_X_UNITS, VALID_Y_MODES, column_number

KIND = "ezftir-project"
SCHEMA_VERSION = 2
SUPPORTED_SCHEMA_VERSIONS = (1, 2)
MAX_PROJECT_POINTS = 300_000
METHOD_NOTE = (
    "Checksums detect accidental or uncoordinated changes, not source authenticity; "
    "analyses are recomputed from raw inputs."
)

V1_SETTINGS_KEYS = {
    "target_y_mode",
    "baseline_method",
    "asls_lambda",
    "asls_p",
    "asls_max_iter",
    "window",
    "poly_order",
    "peak_min_prominence",
    "peak_min_distance_cm1",
    "peak_max_count",
    "band_window",
    "invert_x",
    "view_mode",
    "zoom",
}

DEFAULT_SETTINGS: Dict[str, Any] = {
    "target_y_mode": "source",
    "baseline_method": "none",
    "asls_lambda": float(DEFAULT_ASLS_LAMBDA),
    "asls_p": 0.01,
    "asls_max_iter": 15,
    "window": 1,
    "poly_order": 2,
    "peak_min_prominence": None,
    "peak_min_distance_cm1": 10.0,
    "peak_max_count": 25,
    "band_window": None,
    "invert_x": True,
    "view_mode": "spectrum",
    "zoom": None,
    "kb_enabled": True,
    "kb_profile": DEFAULT_KB_PROFILE,
    "kb_tolerance_cm1": float(DEFAULT_KB_TOLERANCE_CM1),
    "sampling_mode_hint": "unspecified",
    "detect_d2_shoulders": False,
}

PROJECT_KEYS = {
    "kind",
    "schema_version",
    "engine_version",
    "created_at_utc",
    "series_list",
    "settings",
    "series_checksums",
    "method_note",
}


def _finite(value: Any) -> bool:
    if type(value) not in (int, float):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def _check_json(value: Any, depth: int = 0) -> None:
    if depth > 64:
        raise ValueError("Project metadata is nested too deeply or contains a cycle.")
    if value is None or type(value) in (str, bool):
        return
    if type(value) in (int, float):
        if not _finite(value):
            raise ValueError("The project cannot contain NaN, infinite numbers, or overflow values.")
        return
    if type(value) is list:
        for item in value:
            _check_json(item, depth + 1)
        return
    if type(value) is dict:
        if any(type(k) is not str for k in value):
            raise ValueError("Project object keys must be strings.")
        for item in value.values():
            _check_json(item, depth + 1)
        return
    raise ValueError("The project may contain only standard JSON types.")


def _json_copy(value: Any) -> Any:
    _check_json(value)
    try:
        return json.loads(json.dumps(value, ensure_ascii=False, allow_nan=False))
    except (ValueError, TypeError, OverflowError, RecursionError) as exc:
        raise ValueError("The project could not be serialized as finite JSON.") from exc


def _canonical_numbers(value: Any) -> Any:
    if type(value) is float and value.is_integer():
        return int(value)
    if type(value) is list:
        return [_canonical_numbers(item) for item in value]
    if type(value) is dict:
        return {k: _canonical_numbers(v) for k, v in value.items()}
    return value


def _series_checksum(series: Dict[str, Any]) -> str:
    canonical = json.dumps(
        _canonical_numbers(series),
        ensure_ascii=False,
        allow_nan=False,
        sort_keys=True,
        separators=(",", ":"),
    )
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def _range_pair(value: Any, label: str) -> None:
    if value is not None and (
        type(value) is not list
        or len(value) != 2
        or not all(_finite(item) for item in value)
        or value[0] >= value[1]
    ):
        raise ValueError("%s must be two finite numbers in increasing order, or null." % label)


def _settings(settings: Any, complete: bool, schema_version: int = SCHEMA_VERSION) -> Dict[str, Any]:
    if type(settings) is not dict:
        raise ValueError("Project settings must be a JSON object.")
    if schema_version == 1:
        if set(settings) - V1_SETTINGS_KEYS or (complete and set(settings) != V1_SETTINGS_KEYS):
            raise ValueError("Schema v1 project settings contain missing or unknown fields.")
    else:
        if set(settings) - set(DEFAULT_SETTINGS) or (complete and set(settings) != set(DEFAULT_SETTINGS)):
            raise ValueError("Project settings contain missing or unknown fields.")
    result = dict(DEFAULT_SETTINGS, **settings)

    if result["target_y_mode"] not in VALID_TARGET_Y_MODES:
        raise ValueError("Invalid target_y_mode in project settings.")
    if result["baseline_method"] not in VALID_BASELINE_METHODS:
        raise ValueError("Invalid baseline_method in project settings.")
    if not _finite(result["asls_lambda"]) or not (1e2 <= float(result["asls_lambda"]) <= 1e9):
        raise ValueError("Project asls_lambda must be between 1e2 and 1e9.")
    if not _finite(result["asls_p"]) or not (1e-4 <= float(result["asls_p"]) <= 0.49):
        raise ValueError("Project asls_p must be between 0.0001 and 0.49.")
    if type(result["asls_max_iter"]) is not int or not (1 <= result["asls_max_iter"] <= 50):
        raise ValueError("Project asls_max_iter must be an integer between 1 and 50.")
    if type(result["window"]) is not int or result["window"] not in VALID_WINDOWS:
        raise ValueError("Invalid smoothing window in project settings.")
    if type(result["poly_order"]) is not int or result["poly_order"] not in VALID_POLY_ORDERS:
        raise ValueError("Invalid polynomial order in project settings.")
    if result["window"] > 1 and result["poly_order"] == 3 and result["window"] < 11:
        raise ValueError("Cubic local polynomial requires window >= 11.")
    if result["peak_min_prominence"] is not None and (
        not _finite(result["peak_min_prominence"]) or float(result["peak_min_prominence"]) < 0
    ):
        raise ValueError("Project peak_min_prominence must be nonnegative or null.")
    if not _finite(result["peak_min_distance_cm1"]) or float(result["peak_min_distance_cm1"]) < 0:
        raise ValueError("Project peak_min_distance_cm1 must be nonnegative.")
    if type(result["peak_max_count"]) is not int or not (1 <= result["peak_max_count"] <= 100):
        raise ValueError("Project peak_max_count must be an integer between 1 and 100.")
    _range_pair(result["band_window"], "Project band_window")
    _range_pair(result["zoom"], "Project zoom range")
    if type(result["invert_x"]) is not bool:
        raise ValueError("Project invert_x must be a boolean.")
    if result["view_mode"] not in ("spectrum", "deriv1", "deriv2"):
        raise ValueError("Project view_mode must be spectrum, deriv1, or deriv2.")
    if type(result["kb_enabled"]) is not bool:
        raise ValueError("Project kb_enabled must be a boolean.")
    if result["kb_profile"] not in valid_kb_profiles():
        raise ValueError("Invalid kb_profile in project settings.")
    if not _finite(result["kb_tolerance_cm1"]) or not (
        MIN_KB_TOLERANCE_CM1 <= float(result["kb_tolerance_cm1"]) <= MAX_KB_TOLERANCE_CM1
    ):
        raise ValueError("Project kb_tolerance_cm1 must be between 1 and 40 cm-1.")
    if result["sampling_mode_hint"] not in VALID_SAMPLING_MODES:
        raise ValueError("Invalid sampling_mode_hint in project settings.")
    if type(result["detect_d2_shoulders"]) is not bool:
        raise ValueError("Project detect_d2_shoulders must be a boolean.")
    return result


def _metadata(series: Dict[str, Any]) -> None:
    for key in ("label", "source_label", "filename", "sheet"):
        if type(series.get(key)) is not str or not series[key].strip():
            raise ValueError("The spectrum %s field must be a non-empty string." % key)
    for key in ("id", "doi", "license"):
        if key in series and series[key] is not None and type(series[key]) is not str:
            raise ValueError("The spectrum %s field must be a string or null." % key)
    for key in ("sha256", "point_sha256"):
        val = series.get(key)
        if val is not None and (type(val) is not str or not re.fullmatch(r"[0-9a-f]{64}", val)):
            raise ValueError("The spectrum %s field must be a 64-hex SHA-256 digest or null." % key)
    rows = series.get("row_range")
    if (
        type(rows) is not list
        or len(rows) != 2
        or any(type(r) is not int for r in rows)
        or rows[0] < 1
        or rows[1] < rows[0]
        or rows[1] - rows[0] + 1 != len(series["points"])
    ):
        raise ValueError("The source row range must contain positive integers matching the point count.")
    cols, units = series.get("source_columns"), series.get("source_units")
    if (
        type(cols) is not dict
        or type(units) is not dict
        or set(cols) != {"x", "y"}
        or set(units) != {"x", "y"}
    ):
        raise ValueError("Source columns and units must contain x and y fields.")
    column_number(cols["x"])
    column_number(cols["y"])
    if cols["x"] == cols["y"]:
        raise ValueError("Source x and y columns must be different.")
    if units["x"] not in VALID_X_UNITS or units["y"] not in VALID_Y_MODES:
        raise ValueError("Invalid source x or y units in spectrum metadata.")
    conds, notes = series.get("conditions"), series.get("notes")
    if type(conds) is not dict or type(notes) is not list or any(type(n) is not str for n in notes):
        raise ValueError("Conditions must be an object and notes must be a list of strings.")


def _series_list(series_list: Any) -> None:
    if type(series_list) is not list or not (1 <= len(series_list) <= 8):
        raise ValueError("The project must contain 1–8 spectra.")
    if any(type(s) is not dict or type(s.get("points")) is not list for s in series_list):
        raise ValueError("Each project spectrum must be an object with a points list.")
    if sum(len(s["points"]) for s in series_list) > MAX_PROJECT_POINTS:
        raise ValueError("The project exceeds the total limit of 300,000 points.")
    for series in series_list:
        for row in series["points"]:
            if type(row) is not list or len(row) != 2 or not (_finite(row[0]) and _finite(row[1])):
                raise ValueError("Points must contain finite [x, y] pairs.")
        _metadata(series)
        try:
            res = analyze(series)
            json.dumps(res, allow_nan=False)
        except (ValueError, TypeError, OverflowError, ZeroDivisionError) as exc:
            raise ValueError("Project spectrum failed validation analysis: %s" % exc) from exc


def make_project(series_list: List[Dict[str, Any]], settings: Dict[str, Any]) -> Dict[str, Any]:
    """Build a portable EZFTIR schema-2 project storing raw inputs, settings, and per-spectrum checksums."""
    _series_list(series_list)
    clean_settings = _settings(settings, complete=False, schema_version=SCHEMA_VERSION)
    inputs = _json_copy(series_list)
    return {
        "kind": KIND,
        "schema_version": SCHEMA_VERSION,
        "engine_version": VERSION,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "series_list": inputs,
        "settings": _json_copy(clean_settings),
        "series_checksums": [_series_checksum(s) for s in inputs],
        "method_note": METHOD_NOTE,
    }


def validate_project(project: Dict[str, Any]) -> Dict[str, Any]:
    """Validate structure, types, settings, and canonical SHA-256 checksums on reopen (auto-migrates v1 -> v2)."""
    if type(project) is not dict or set(project) != PROJECT_KEYS:
        raise ValueError("The project object contains missing required fields or unknown fields.")
    if (
        project["kind"] != KIND
        or type(project["schema_version"]) is not int
        or project["schema_version"] not in SUPPORTED_SCHEMA_VERSIONS
    ):
        raise ValueError("Unsupported EZFTIR project format or schema version.")
    incoming_schema = project["schema_version"]
    if type(project["engine_version"]) is not str or not project["engine_version"].strip():
        raise ValueError("The saving engine version must be a non-empty string.")
    if type(project["created_at_utc"]) is not str:
        raise ValueError("The project timestamp must be a UTC ISO 8601 string.")
    try:
        created = datetime.fromisoformat(project["created_at_utc"].replace("Z", "+00:00"))
        if created.utcoffset() != timezone.utc.utcoffset(created):
            raise ValueError("UTC required")
    except ValueError as exc:
        raise ValueError("The project timestamp must be a UTC ISO 8601 string.") from exc
    if project["method_note"] != METHOD_NOTE:
        raise ValueError("The project validation limitations statement is invalid.")
    _series_list(project["series_list"])
    migrated_settings = _settings(project["settings"], complete=True, schema_version=incoming_schema)
    validated = _json_copy(project)
    checksums = validated["series_checksums"]
    if type(checksums) is not list or len(checksums) != len(validated["series_list"]):
        raise ValueError("A SHA-256 digest is required for every saved spectrum.")
    for idx, (series, expected) in enumerate(zip(validated["series_list"], checksums), 1):
        if (
            type(expected) is not str
            or not re.fullmatch(r"[0-9a-f]{64}", expected)
            or not hmac.compare_digest(expected, _series_checksum(series))
        ):
            raise ValueError(
                "Spectrum %d checksum mismatch; raw points or source metadata were modified." % idx
            )
    validated["schema_version"] = SCHEMA_VERSION
    validated["settings"] = _json_copy(migrated_settings)
    return validated
