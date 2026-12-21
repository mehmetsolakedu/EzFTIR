"""Strict XLSX/CSV/TSV/TXT readers for FTIR spectra.

Design rules inherited from OneShot TGA:
- Read XLSX cell values without executing formulas, macros, DTDs, or external links.
- Reject formula cells as measurements (cached values are never silently treated as raw data).
- Exclude East Asian phonetic runs (<rPh>) when reading shared or inline strings.
- Strict ASCII numeric parsing: reject decimal commas, digit grouping, non-ASCII digits, NaN/Inf.
- Deterministic delimiter auto-detection: requires at least 3 consecutive equal-width rows with
  >= 2 numeric columns; stops with an error if multiple delimiters match ambiguously.
- No silent reordering, gap-filling, interpolation, or preselected spectral units.
"""
import csv
import hashlib
import io
import json
import math
import posixpath
import re
import zipfile
import zlib
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
from xml.etree import ElementTree as ET
from xml.parsers import expat

NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"

from .formats import export_jcamp_dx, parse_jcamp_bytes, parse_spa_bytes
from .formats.spa import SPA_MAGIC

MAX_UPLOAD_BYTES = 24 * 1024 * 1024
PUBLIC_MAX_UPLOAD_BYTES = 8 * 1024 * 1024
MAX_ZIP_ENTRIES = 2000
MAX_ZIP_UNCOMPRESSED_BYTES = 32 * 1024 * 1024
MAX_FILLED_CELLS = 2_000_000
MAX_ROWS = 200_001
MAX_POINTS = 200_000
MAX_COLS = 1024

ASCII_NUMBER_RE = re.compile(
    r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$"
)
DTD_OR_ENTITY_RE = re.compile(rb"<!(?:DOCTYPE|ENTITY)\b", re.IGNORECASE)

VALID_X_UNITS = ("cm-1", "um")
VALID_Y_MODES = (
    "absorbance",
    "transmittance_pct",
    "transmittance_frac",
    "kubelka_munk",
    "reflectance",
    "log_1_over_r",
)
VALID_DELIMITERS = {"auto": None, "comma": ",", "semicolon": ";", "tab": "\t"}


def number(value: Any) -> float:
    """Parse strict ASCII finite float; reject bools, commas, grouping, non-ASCII digits."""
    if value is None or isinstance(value, bool):
        raise ValueError("Empty or non-numeric cell.")
    if isinstance(value, (int, float)):
        result = float(value)
    elif isinstance(value, str):
        text = value.strip()
        if not text or not ASCII_NUMBER_RE.fullmatch(text):
            raise ValueError("Expected an ASCII decimal number: %r" % text[:30])
        try:
            result = float(text)
        except (ValueError, OverflowError) as exc:
            raise ValueError("Expected a finite ASCII number: %r" % text[:30]) from exc
    else:
        raise ValueError("Expected a numeric cell.")
    if not math.isfinite(result):
        raise ValueError("NaN or infinite values are not allowed.")
    return result


def _is_strict_number(value: Any) -> bool:
    try:
        number(value)
        return True
    except ValueError:
        return False


def column_number(name: Any) -> int:
    if not isinstance(name, str) or not re.fullmatch(r"[A-Z]{1,3}", name):
        raise ValueError("Specify the column using an uppercase Excel letter such as A, B or C.")
    value = 0
    for ch in name:
        value = 26 * value + ord(ch) - 64
    if value > 16384:
        raise ValueError("Invalid Excel column letter.")
    return value


def column_name(value: int) -> str:
    result = ""
    while value:
        value, rem = divmod(value - 1, 26)
        result = chr(65 + rem) + result
    return result


def _decode_text_bytes(content: bytes, strict: bool = True) -> str:
    """Decode UTF-8 (with optional BOM) or UTF-16LE/BE (with BOM) text files safely."""
    if content.startswith((b"\xff\xfe", b"\xfe\xff")):
        try:
            return content.decode("utf-16")
        except UnicodeDecodeError as exc:
            if strict:
                raise ValueError("Save the text file using valid UTF-8 or UTF-16 encoding.") from exc
            return content.decode("utf-16", errors="replace")
    try:
        return content.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        if strict:
            raise ValueError("Save the text file using UTF-8 or UTF-16 (with BOM) encoding.") from exc
        return content.decode("latin-1", errors="replace")


def _safe_xml_fromstring(data: bytes) -> ET.Element:
    """Reject DTD and entity declarations structurally across all XML encodings (UTF-8/16/32)."""
    if DTD_OR_ENTITY_RE.search(data):
        raise ValueError("XML DTD and entity declarations are rejected for security.")
    # Encoding-agnostic Expat guard blocks UTF-16/UTF-32/ASCII-evasion DOCTYPE & ENTITY declarations
    parser = expat.ParserCreate()

    def _reject_dtd(*_args: Any) -> None:
        raise ValueError("XML DTD and entity declarations are rejected for security.")

    parser.StartDoctypeDeclHandler = _reject_dtd
    parser.EntityDeclHandler = _reject_dtd
    parser.UnparsedEntityDeclHandler = _reject_dtd
    parser.NotationDeclHandler = _reject_dtd
    try:
        parser.Parse(data, True)
    except ValueError:
        raise
    except expat.ExpatError as exc:
        raise ValueError("Malformed XML inside XLSX archive.") from exc
    return ET.fromstring(data)


def _extract_text_without_phonetic(element: ET.Element) -> str:
    """Extract <t> text from sharedString <si> or inlineStr <is>, ignoring <rPh> phonetic runs."""
    parts: List[str] = []
    for child in element:
        tag = child.tag.rsplit("}", 1)[-1]
        if tag == "t":
            parts.append(child.text or "")
        elif tag == "r":
            for sub in child:
                if sub.tag.rsplit("}", 1)[-1] == "t":
                    parts.append(sub.text or "")
        # <rPh> and <phoneticPr> are intentionally ignored.
    return "".join(parts)


def _detect_delimiter(text: str) -> str:
    """Detect delimiter strictly: require >=3 consecutive equal-width rows with >=2 numeric cols.

    If multiple candidates qualify, stop and ask the user to choose the delimiter explicitly.
    """
    sample_lines = text.splitlines()[:400]
    candidates: List[str] = []
    for delim in (",", ";", "\t"):
        parsed_rows: List[List[str]] = []
        try:
            reader = csv.reader(io.StringIO("\n".join(sample_lines)), delimiter=delim)
            for row in reader:
                if any(cell.strip() for cell in row):
                    parsed_rows.append([cell.strip() for cell in row])
        except csv.Error:
            continue
        streak = 0
        prev_width = 0
        qualified = False
        for row in parsed_rows:
            width = len(row)
            numeric_count = sum(1 for cell in row if cell and _is_strict_number(cell))
            if width >= 2 and numeric_count >= 2:
                if width == prev_width:
                    streak += 1
                else:
                    streak = 1
                    prev_width = width
                if streak >= 3:
                    qualified = True
                    break
            else:
                streak = 0
                prev_width = 0
        if qualified:
            candidates.append(delim)

    if len(candidates) == 1:
        return candidates[0]
    if len(candidates) > 1:
        names = {",": "comma (,)", ";": "semicolon (;)", "\t": "tab (\\t)"}
        listed = ", ".join(names[c] for c in candidates)
        raise ValueError(
            "Ambiguous text delimiter (%s all form >=3 numeric rows). "
            "Select the delimiter explicitly before importing." % listed
        )
    raise ValueError(
        "Could not detect a unique delimiter (, ; or tab) with at least 3 consecutive "
        "equal-width numeric rows. Check the decimal separator (ASCII dot required) "
        "or choose the delimiter explicitly."
    )


def read_workbook(
    content: bytes,
    filename: str,
    selected_specs: Optional[List[Dict[str, Any]]] = None,
    delimiter_choice: str = "auto",
) -> Dict[str, Any]:
    """Read an XLSX, CSV, TSV, or TXT file in memory under strict security and data rules."""
    if not content or len(content) > MAX_UPLOAD_BYTES:
        raise ValueError("The file is empty or exceeds the 24 MiB limit.")
    if delimiter_choice not in VALID_DELIMITERS:
        raise ValueError("Unsupported delimiter option; choose auto, comma, semicolon, or tab.")

    sheets: Dict[str, Dict[str, Any]] = {}
    lower_name = filename.lower()
    detected_delimiter: Optional[str] = None

    if lower_name.endswith((".csv", ".tsv", ".txt")):
        text = _decode_text_bytes(content, strict=True)
        if delimiter_choice == "auto":
            delim = _detect_delimiter(text)
        else:
            delim = VALID_DELIMITERS[delimiter_choice]
        detected_delimiter = delim

        cells: Dict[Tuple[int, str], Any] = {}
        last_row, last_col = 0, 0
        filled = 0
        try:
            reader = csv.reader(io.StringIO(text), delimiter=delim)
            for ri, row in enumerate(reader, 1):
                if ri > MAX_ROWS or len(row) > MAX_COLS:
                    raise ValueError(
                        "The text file exceeds supported limits (%d rows × %d columns)."
                        % (MAX_ROWS, MAX_COLS)
                    )
                for ci, raw_value in enumerate(row, 1):
                    val = raw_value.strip()
                    if val:
                        filled += 1
                        if filled > MAX_FILLED_CELLS:
                            raise ValueError("The file exceeds the 2,000,000 filled-cell limit.")
                        cells[(ri, column_name(ci))] = val
                        last_row = ri
                        if ci > last_col:
                            last_col = ci
        except csv.Error as exc:
            raise ValueError(
                "Could not parse the delimited text file. Check its quoting and delimiter; "
                "each field is limited to %d characters." % csv.field_size_limit()
            ) from exc
        sheets["CSV"] = {
            "cells": cells,
            "formulas": set(),
            "rows": last_row,
            "columns": last_col,
        }

    elif lower_name.endswith(".xlsx"):
        try:
            with zipfile.ZipFile(io.BytesIO(content)) as zf:
                infos = zf.infolist()
                if len(infos) > MAX_ZIP_ENTRIES or sum(i.file_size for i in infos) > MAX_ZIP_UNCOMPRESSED_BYTES:
                    raise ValueError("The XLSX archive exceeds the 32 MiB / 2,000-entry safety limit.")
                for info in infos:
                    if info.flag_bits & 0x1:
                        raise ValueError("Encrypted XLSX workbooks are not supported.")

                bytes_read_total = 0

                def _read_member_bounded(member_path: str) -> bytes:
                    nonlocal bytes_read_total
                    rem = MAX_ZIP_UNCOMPRESSED_BYTES - bytes_read_total
                    if rem <= 0:
                        raise ValueError("The XLSX archive exceeds the 32 MiB decompressed XML safety limit.")
                    with zf.open(member_path) as mf:
                        chunk = mf.read(rem + 1)
                    if len(chunk) > rem:
                        raise ValueError("The XLSX archive exceeds the 32 MiB decompressed XML safety limit.")
                    bytes_read_total += len(chunk)
                    return chunk

                shared: List[str] = []
                if "xl/sharedStrings.xml" in zf.namelist():
                    ss_root = _safe_xml_fromstring(_read_member_bounded("xl/sharedStrings.xml"))
                    shared = [_extract_text_without_phonetic(si) for si in ss_root]

                rels_root = _safe_xml_fromstring(_read_member_bounded("xl/_rels/workbook.xml.rels"))
                rels = {r.attrib["Id"]: r.attrib["Target"] for r in rels_root}
                wb_root = _safe_xml_fromstring(_read_member_bounded("xl/workbook.xml"))
                total_filled = 0

                for sheet_elem in wb_root.findall("s:sheets/s:sheet", NS):
                    sheet_name = sheet_elem.attrib["name"]
                    specs = (
                        [s for s in selected_specs if s["sheet"] == sheet_name]
                        if selected_specs
                        else None
                    )
                    if selected_specs and not specs:
                        continue
                    rel_id = sheet_elem.attrib["{%s}id" % REL]
                    target = rels[rel_id]
                    path = (
                        target.lstrip("/")
                        if target.startswith("/")
                        else posixpath.normpath("xl/" + target)
                    )
                    if not path.startswith("xl/"):
                        raise ValueError("Invalid worksheet path in XLSX archive.")
                    ws_root = _safe_xml_fromstring(_read_member_bounded(path))
                    cells = {}
                    formulas = set()
                    last_row, last_col = 0, 0

                    for cell in ws_root.findall(".//s:sheetData/s:row/s:c", NS):
                        match = re.fullmatch(r"([A-Z]+)([0-9]+)", cell.attrib.get("r", ""))
                        if not match:
                            continue
                        col, row = match[1], int(match[2])
                        if specs and not any(
                            a["start_row"] <= row <= a["end_row"]
                            and col in (a["wavenumber_column"], a["intensity_column"])
                            for a in specs
                        ):
                            continue
                        if row > MAX_ROWS:
                            raise ValueError("The worksheet exceeds the %d-row limit." % MAX_ROWS)
                        col_idx = column_number(col)
                        if col_idx > MAX_COLS:
                            continue

                        raw = cell.find("s:v", NS)
                        value: Any = raw.text if raw is not None else None
                        kind = cell.attrib.get("t")
                        if kind == "s" and value is not None:
                            s_idx = int(value)
                            if s_idx < 0 or s_idx >= len(shared):
                                raise ValueError("Invalid sharedStrings index in XLSX cell.")
                            value = shared[s_idx]
                        elif kind == "inlineStr":
                            inline = cell.find("s:is", NS)
                            value = _extract_text_without_phonetic(inline) if inline is not None else ""
                        elif kind == "b":
                            value = bool(int(value or 0))
                        elif kind in ("str", "e"):
                            pass
                        elif value is not None:
                            # Keep raw numeric string so strict ASCII check still applies cleanly.
                            value = value.strip()

                        if cell.find("s:f", NS) is not None:
                            formulas.add((row, col))
                        if value is not None and value != "":
                            total_filled += 1
                            if total_filled > MAX_FILLED_CELLS:
                                raise ValueError("The workbook exceeds the 2,000,000 filled-cell limit.")
                            cells[(row, col)] = value
                            if row > last_row:
                                last_row = row
                            if col_idx > last_col:
                                last_col = col_idx

                    sheets[sheet_name] = {
                        "cells": cells,
                        "formulas": formulas,
                        "rows": last_row,
                        "columns": last_col,
                    }
        except ValueError:
            raise
        except (
            zipfile.BadZipFile,
            zlib.error,
            RuntimeError,
            NotImplementedError,
            KeyError,
            ET.ParseError,
            IndexError,
            EOFError,
        ) as exc:
            raise ValueError("Could not read a valid XLSX workbook: %s" % type(exc).__name__) from exc
    else:
        raise ValueError("Supported files: .xlsx, .csv, .tsv, .txt. Save legacy .xls files as .xlsx.")

    if not sheets or not any(s["cells"] for s in sheets.values()):
        raise ValueError("No readable cells were found in the file.")

    return {
        "filename": Path(filename).name,
        "sha256": hashlib.sha256(content).hexdigest(),
        "delimiter": detected_delimiter,
        "delimiter_choice": delimiter_choice if detected_delimiter is not None else None,
        "sheets": sheets,
    }


def preview(workbook: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Return a compact preview of up to 12 occupied rows × 10 columns per worksheet."""
    result: List[Dict[str, Any]] = []
    for name, sheet in workbook["sheets"].items():
        occupied = sorted({row for row, _ in sheet["cells"]})[:12]
        max_c = min(sheet["columns"], 10)
        result.append(
            {
                "name": name,
                "rows": sheet["rows"],
                "columns": sheet["columns"],
                "preview": [
                    [row] + [sheet["cells"].get((row, column_name(c)), "") for c in range(1, max_c + 1)]
                    for row in occupied
                ],
            }
        )
    return result


def describe_mapping(workbook: Dict[str, Any], spec: Dict[str, Any]) -> Dict[str, Any]:
    """Inspect a candidate mapping before committing to analysis (like OneShot TGA /api/map/describe).

    Does NOT alter or reorder points; reports raw ranges, monotonicity, direction, non-positive counts,
    and equivalent cm-1 / um preview bounds so the user can verify unit selection before analysis.
    """
    if not isinstance(spec, dict):
        raise ValueError("The column mapping must be a JSON object.")
    name = spec.get("sheet")
    if name not in workbook["sheets"]:
        raise ValueError("The selected worksheet was not found.")
    sheet = workbook["sheets"][name]
    start, end = spec.get("start_row"), spec.get("end_row")
    if type(start) is not int or type(end) is not int:
        raise ValueError("Data row limits must be integers.")
    if not 1 <= start <= end <= sheet["rows"] or end - start + 1 > MAX_POINTS:
        raise ValueError("Check the data row limits (5–200,000 rows within sheet bounds).")
    if end - start + 1 < 5:
        raise ValueError("At least 5 data rows are required.")
    xc = spec.get("wavenumber_column")
    yc = spec.get("intensity_column")
    column_number(xc)
    column_number(yc)
    if xc == yc:
        raise ValueError("Spectral axis (X) and intensity (Y) columns must be different.")

    xs: List[float] = []
    ys: List[float] = []
    for row in range(start, end + 1):
        for col, target in ((xc, xs), (yc, ys)):
            if (row, col) in sheet["formulas"]:
                raise ValueError(
                    "%s!%s%d is a formula cell. Measurements require direct numeric values; "
                    "cached formula results are not used." % (name, col, row)
                )
            try:
                target.append(number(sheet["cells"].get((row, col))))
            except ValueError as exc:
                raise ValueError(
                    "%s!%s%d is not a valid ASCII number. Check the row range; "
                    "missing or invalid rows are never skipped automatically." % (name, col, row)
                ) from exc

    inc = all(b > a for a, b in zip(xs, xs[1:]))
    dec = all(b < a for a, b in zip(xs, xs[1:]))
    x_order = "strictly_increasing" if inc else ("strictly_decreasing" if dec else "non_monotonic")
    x_min, x_max = min(xs), max(xs)
    y_min, y_max = min(ys), max(ys)
    nonpositive_x = sum(1 for v in xs if v <= 0)
    nonpositive_y = sum(1 for v in ys if v <= 0)

    um_to_cm1_range = None
    if nonpositive_x == 0:
        um_to_cm1_range = [10000.0 / x_max, 10000.0 / x_min]

    return {
        "sheet": name,
        "row_range": [start, end],
        "point_count": len(xs),
        "x_first": xs[0],
        "x_last": xs[-1],
        "x_min": x_min,
        "x_max": x_max,
        "x_order": x_order,
        "nonpositive_x_count": nonpositive_x,
        "x_as_um_to_cm1_range": um_to_cm1_range,
        "y_first": ys[0],
        "y_last": ys[-1],
        "y_min": y_min,
        "y_max": y_max,
        "nonpositive_y_count": nonpositive_y,
    }


def extract_spectrum(
    workbook: Dict[str, Any],
    spec: Dict[str, Any],
    source: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Extract a validated raw FTIR spectrum without silent reordering or unit guessing."""
    if not isinstance(spec, dict):
        raise ValueError("The column mapping must be a JSON object.")
    source = source or {}
    name = spec.get("sheet")
    if name not in workbook["sheets"]:
        raise ValueError("The selected worksheet was not found.")
    sheet = workbook["sheets"][name]
    start, end = spec.get("start_row"), spec.get("end_row")
    if type(start) is not int or type(end) is not int:
        raise ValueError("Data row limits must be integers; fractions and booleans are not allowed.")
    if not 1 <= start <= end <= sheet["rows"] or end - start + 1 > MAX_POINTS:
        raise ValueError("Check the data row limits (within sheet bounds, up to 200,000 points).")
    if end - start + 1 < 5:
        raise ValueError("At least 5 data points are required for FTIR analysis.")

    xc = spec.get("wavenumber_column")
    yc = spec.get("intensity_column")
    column_number(xc)
    column_number(yc)
    if xc == yc:
        raise ValueError("Spectral axis (X) and intensity (Y) columns must be different.")

    xu = spec.get("x_unit")
    ym = spec.get("y_mode")
    if xu not in VALID_X_UNITS:
        raise ValueError("Select the X-axis unit explicitly: wavenumber (cm-1) or wavelength (um).")
    if ym not in VALID_Y_MODES:
        raise ValueError(
            "Select the Y-axis measurement scale explicitly: absorbance, "
            "transmittance_pct (%T), or transmittance_frac (0–1 T)."
        )

    points: List[List[float]] = []
    for row in range(start, end + 1):
        vals: List[float] = []
        for col in (xc, yc):
            if (row, col) in sheet["formulas"]:
                raise ValueError(
                    "%s!%s%d is a formula cell. Measurements require direct numeric values; "
                    "cached formula results were not used." % (name, col, row)
                )
            try:
                vals.append(number(sheet["cells"].get((row, col))))
            except ValueError as exc:
                raise ValueError(
                    "%s!%s%d is not a valid ASCII number. Check the data range; "
                    "missing or non-numeric rows are not removed automatically." % (name, col, row)
                ) from exc
        x_val, y_val = vals
        if xu == "um" and x_val <= 0:
            raise ValueError(
                "%s!%s%d has non-positive wavelength (%.6g µm); cannot convert to cm-1."
                % (name, xc, row, x_val)
            )
        points.append([x_val, y_val])

    if spec.get("expected_rows") is not None and len(points) != spec["expected_rows"]:
        raise ValueError("The number of rows read does not match the source manifest.")

    notes = spec.get("notes", [])
    if isinstance(notes, str):
        notes = [notes]
    source_notes = source.get("notes", [])
    if isinstance(source_notes, str):
        source_notes = [source_notes]
    combined_notes = [n for n in list(notes) + list(source_notes) if isinstance(n, str) and n]

    conditions = spec.get("conditions", {})
    if not isinstance(conditions, dict):
        raise ValueError("Experimental conditions must be a JSON object.")

    return {
        "id": spec.get("id", "mapped"),
        "label": spec.get("label") or name,
        "source_label": source.get("label", workbook["filename"]),
        "doi": source.get("doi"),
        "license": source.get("license"),
        "filename": workbook["filename"],
        "sha256": workbook["sha256"],
        "sheet": name,
        "row_range": [start, end],
        "source_columns": {"x": xc, "y": yc},
        "source_units": {"x": xu, "y": ym},
        "conditions": conditions,
        "notes": combined_notes,
        "points": points,
        "point_sha256": hashlib.sha256(
            json.dumps(points, separators=(",", ":"), allow_nan=False).encode("utf-8")
        ).hexdigest(),
    }


def _parse_float_relaxed(token: str, allow_eu_comma: bool = False) -> Optional[float]:
    s = (token or "").strip()
    if not s:
        return None
    if allow_eu_comma and "," in s and "." not in s:
        s = s.replace(",", ".")
    if not ASCII_NUMBER_RE.match(s):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    if not math.isfinite(v):
        return None
    return v


def _infer_x_unit_and_y_mode(
    xs: List[float],
    ys: List[float],
    header_text: str,
    y_mode_override: str = "auto",
) -> Tuple[str, str, List[str]]:
    notes: List[str] = []
    xmin, xmax = min(xs), max(xs)
    if 1.5 <= xmin and xmax <= 35.0:
        x_unit = "um"
        notes.append("Detected wavelength X-axis (%.2f-%.2f um); converted to wavenumber (cm-1)." % (xmin, xmax))
    else:
        x_unit = "cm-1"

    if y_mode_override in ("absorbance", "transmittance_pct", "transmittance_frac", "kubelka_munk"):
        return x_unit, y_mode_override, notes

    h = (header_text or "").lower()
    ymin, ymax = min(ys), max(ys)
    ys_sorted = sorted(ys)
    ymed = ys_sorted[len(ys_sorted) // 2]
    yq90 = ys_sorted[int(0.9 * (len(ys_sorted) - 1))]
    yspan = ymax - ymin

    if "kubelka" in h or "k-m" in h or "km" in h.split():
        y_mode = "kubelka_munk"
        notes.append("Header indicates Kubelka-Munk DRIFTS intensity (treated as absorbance-equivalent positive peaks).")
    elif "%t" in h or "transmittance" in h or "transmission" in h or "% t" in h:
        if ymax > 2.5:
            y_mode = "transmittance_pct"
            notes.append("Detected transmittance (%T) from header and intensity scale.")
        else:
            y_mode = "transmittance_frac"
            notes.append("Detected fractional transmittance (0-1 T) from header and intensity scale.")
    elif "absorbance" in h or "abs" in h.split():
        y_mode = "absorbance"
    elif ymax > 15.0 and ymin >= -10.0 and ymax <= 130.0:
        y_mode = "transmittance_pct"
        notes.append("Auto-detected transmittance (%%T) from intensity scale (max=%.1f)." % ymax)
    elif (
        0.0 <= ymin
        and ymax <= 1.15
        and yspan > 0.015
        and (
            (ymed >= 0.72 and yspan > 0.08 and (ymed - ymin) > 1.2 * max(0.0, ymax - ymed))
            or (ymed >= 0.85 and (ymed - ymin) > 1.5 * max(0.0, ymax - ymed))
            or (
                yq90 >= 0.92
                and ymed >= 0.60
                and (yq90 - ymed) < (ymed - ymin)
                and (ymed - ymin) > 0.8 * max(0.0, ymax - ymed)
            )
        )
    ):
        # Most baseline points near ~0.9-1.0 with downward dips -> fractional transmittance
        y_mode = "transmittance_frac"
        notes.append("Auto-detected fractional transmittance (0-1 T) from baseline near 1.0.")
    else:
        y_mode = "absorbance"
    return x_unit, y_mode, notes


def _finalize_auto_points(
    raw_points: List[Tuple[float, float]],
    x_unit: str,
) -> List[List[float]]:
    pts: List[Tuple[float, float]] = []
    for x, y in raw_points:
        if not (math.isfinite(x) and math.isfinite(y)):
            continue
        if x_unit == "um":
            if x <= 0:
                continue
            x = 10000.0 / x
        elif x_unit == "nm":
            if x <= 0:
                continue
            x = 10_000_000.0 / x
        if 200.0 <= x <= 10000.0:
            pts.append((round(float(x), 4), float(y)))
    if len(pts) < 20:
        raise ValueError("Spectrum contains fewer than 20 valid mid-IR points (found %d)." % len(pts))
    # Ensure strictly monotonic descending wavenumber (4000 -> 400 cm-1) without duplicates
    if pts[0][0] < pts[-1][0]:
        pts.reverse()
    # If unsorted, sort descending
    if any(pts[i][0] <= pts[i + 1][0] for i in range(len(pts) - 1)):
        dedup: Dict[float, float] = {}
        for x, y in pts:
            dedup[x] = y
        pts = sorted(dedup.items(), key=lambda t: -t[0])
    if len(pts) < 20:
        raise ValueError("Spectrum contains fewer than 20 unique wavenumber points.")
    return [[x, y] for x, y in pts]


def _is_jcamp_bytes(content: bytes, lower_name: str) -> bool:
    if lower_name.endswith((".jdx", ".dx")):
        return True
    probe = content[:4096]
    if b"##JCAMP-DX=" in probe:
        return True
    if b"##TITLE=" in content[:512] and (b"##XYDATA=" in probe or b"##XYPOINTS=" in probe):
        return True
    return False


def auto_parse_spectrum_bytes(
    content: bytes,
    filename: str = "spectrum.csv",
    y_mode_override: str = "auto",
    max_bytes: int = MAX_UPLOAD_BYTES,
) -> Dict[str, Any]:
    """One-click unified FTIR spectrum parser for .SPA, .jdx/.dx, .csv/.tsv/.txt/.dpt, and .xlsx.

    Designed for Quick Interpret (zero manual column mapping) while preserving strict security bounds.
    """
    if not content or len(content) > max_bytes:
        raise ValueError("The uploaded file is empty or exceeds the %.1f MiB limit." % (max_bytes / (1024 * 1024)))

    safe_name = Path(filename or "spectrum.csv").name
    low = safe_name.lower()
    sha256_hex = hashlib.sha256(content).hexdigest()
    head = content[:128]

    # 1. Thermo OMNIC .SPA binary
    if low.endswith(".spa") or head.startswith(SPA_MAGIC):
        parsed = parse_spa_bytes(content, safe_name)
        x_u = parsed.get("x_unit", "cm-1")
        notes = list(parsed.get("notes", []))
        if x_u == "nm":
            notes.append("Detected .SPA wavelength axis in nm; converted to wavenumber (1e7 / nm).")
        pts = _finalize_auto_points([(p[0], p[1]) for p in parsed["points"]], x_u)
        ym_raw = parsed["y_mode"] if y_mode_override == "auto" else y_mode_override
        if ym_raw in ("absorbance", "transmittance_pct", "transmittance_frac", "reflectance", "kubelka_munk", "log_1_over_r"):
            ym = ym_raw
        else:
            ym = "absorbance"
        label = (parsed.get("title") or "").strip() or Path(safe_name).stem
        return {
            "id": "quick_upload",
            "label": label,
            "filename": safe_name,
            "format": "thermo_spa",
            "sha256": sha256_hex,
            "source_units": {"x": "cm-1", "y": ym},
            "y_mode": ym,
            "y_mode_orig": ym,
            "points": pts,
            "n_points": len(pts),
            "wn_range": [pts[-1][0], pts[0][0]],
            "notes": notes,
            "point_sha256": hashlib.sha256(
                json.dumps(pts, separators=(",", ":"), allow_nan=False).encode("utf-8")
            ).hexdigest(),
        }

    # 2. IUPAC JCAMP-DX (.jdx / .dx)
    if _is_jcamp_bytes(content, low):
        parsed = parse_jcamp_bytes(content, safe_name)
        pts = _finalize_auto_points([(p[0], p[1]) for p in parsed["points"]], parsed.get("x_unit", "cm-1"))
        ym_raw = parsed["y_mode"] if y_mode_override == "auto" else y_mode_override
        notes = list(parsed.get("notes", []))
        if ym_raw == "kubelka_munk":
            ym = "kubelka_munk"
            notes.append("JCAMP-DX YUNITS is Kubelka-Munk (DRIFTS); preserved as kubelka_munk scale.")
        elif ym_raw == "reflectance":
            ym = "reflectance"
            notes.append("JCAMP-DX YUNITS is reflectance (DRIFTS); Kubelka-Munk applied during analysis/matching.")
        elif ym_raw == "log_1_over_r":
            ym = "log_1_over_r"
            notes.append("JCAMP-DX YUNITS is log(1/R) pseudo-absorbance; preserved as log_1_over_r scale.")
        elif ym_raw in ("absorbance", "transmittance_pct", "transmittance_frac"):
            ym = ym_raw
        else:
            ym = "absorbance"
        label = (parsed.get("title") or "").strip() or Path(safe_name).stem
        out_jcamp: Dict[str, Any] = {
            "id": "quick_upload",
            "label": label,
            "filename": safe_name,
            "format": "jcamp_dx",
            "sha256": sha256_hex,
            "source_units": {"x": "cm-1", "y": ym},
            "y_mode": ym,
            "y_mode_orig": parsed.get("y_mode", ym),
            "points": pts,
            "n_points": len(pts),
            "wn_range": [pts[-1][0], pts[0][0]],
            "instrument_metadata": parsed.get("instrument_metadata", {}),
            "notes": notes,
            "point_sha256": hashlib.sha256(
                json.dumps(pts, separators=(",", ":"), allow_nan=False).encode("utf-8")
            ).hexdigest(),
        }
        if parsed.get("sampling_mode_hint"):
            out_jcamp["sampling_mode"] = parsed["sampling_mode_hint"]
            notes.append("Inferred sampling mode %s from JCAMP-DX ##SAMPLING PROCEDURE header." % parsed["sampling_mode_hint"])
        return out_jcamp

    # 3. Excel .xlsx workbook (safe stdlib zipfile/XML reader; scans all sheets for best contiguous pair)
    if low.endswith(".xlsx") or head[:4] == b"PK\x03\x04":
        wb = read_workbook(content, safe_name if low.endswith(".xlsx") else safe_name + ".xlsx")
        best_xlsx_pairs: List[Tuple[float, float]] = []
        best_xlsx_headers: List[str] = []
        for sheet_name, sheet in wb["sheets"].items():
            max_c = min(sheet["columns"], 8)
            # Pre-index occupied row numbers per column to avoid O(MAX_ROWS) empty scans on sparse sheets
            rows_by_col: Dict[str, List[int]] = {}
            for r_num, c_name in sheet["cells"]:
                rows_by_col.setdefault(c_name, []).append(r_num)
            for c_idx in range(1, max_c):
                cx = column_name(c_idx)
                cy = column_name(c_idx + 1)
                occ_rows = sorted(set(rows_by_col.get(cx, ())) | set(rows_by_col.get(cy, ())))
                if not occ_rows:
                    continue
                cur_streak: List[Tuple[float, float]] = []
                best_col_streak: List[Tuple[float, float]] = []
                hdrs: List[str] = [sheet_name]
                prev_r: Optional[int] = None
                for r in occ_rows:
                    if prev_r is not None and r != prev_r + 1:
                        if len(cur_streak) > len(best_col_streak):
                            best_col_streak = cur_streak
                        cur_streak = []
                    prev_r = r
                    if (r, cx) in sheet["formulas"] or (r, cy) in sheet["formulas"]:
                        if len(cur_streak) > len(best_col_streak):
                            best_col_streak = cur_streak
                        cur_streak = []
                        continue
                    rx = sheet["cells"].get((r, cx))
                    ry = sheet["cells"].get((r, cy))
                    vx = _parse_float_relaxed(str(rx) if rx is not None else "", allow_eu_comma=True)
                    vy = _parse_float_relaxed(str(ry) if ry is not None else "", allow_eu_comma=True)
                    if vx is not None and vy is not None:
                        cur_streak.append((vx, vy))
                    else:
                        if len(cur_streak) > len(best_col_streak):
                            best_col_streak = cur_streak
                        cur_streak = []
                        if not best_col_streak and len(hdrs) < 12:
                            if rx is not None:
                                hdrs.append(str(rx))
                            if ry is not None:
                                hdrs.append(str(ry))
                if len(cur_streak) > len(best_col_streak):
                    best_col_streak = cur_streak
                if len(best_col_streak) > len(best_xlsx_pairs):
                    best_xlsx_pairs = best_col_streak
                    best_xlsx_headers = hdrs
        if len(best_xlsx_pairs) < 20:
            raise ValueError("Could not find at least 20 consecutive numeric (wavenumber, intensity) rows in the XLSX workbook.")
        x_unit, ym, notes = _infer_x_unit_and_y_mode(
            [p[0] for p in best_xlsx_pairs], [p[1] for p in best_xlsx_pairs], " ".join(best_xlsx_headers), y_mode_override
        )
        pts = _finalize_auto_points(best_xlsx_pairs, x_unit)
        return {
            "id": "quick_upload",
            "label": Path(safe_name).stem,
            "filename": safe_name,
            "format": "xlsx",
            "sha256": sha256_hex,
            "source_units": {"x": "cm-1", "y": ym},
            "y_mode": ym,
            "y_mode_orig": ym,
            "points": pts,
            "n_points": len(pts),
            "wn_range": [pts[-1][0], pts[0][0]],
            "notes": notes,
            "point_sha256": hashlib.sha256(
                json.dumps(pts, separators=(",", ":"), allow_nan=False).encode("utf-8")
            ).hexdigest(),
        }

    # 4. Delimited text (.csv, .tsv, .txt, .dpt, .asc) — UTF-8/UTF-16 BOM + RFC-4180 quotes
    text = _decode_text_bytes(content, strict=False)

    lines = text.splitlines()
    if len(lines) > MAX_ROWS:
        raise ValueError("Text spectrum exceeds the %d-row safety limit." % MAX_ROWS)

    header_lines: List[str] = []
    best_pairs: List[Tuple[float, float]] = []
    best_delim = ""
    eu_comma_ambiguity_hit = False

    # Try candidate delimiters: semicolon, tab, whitespace (allow EU decimal comma), and comma (ASCII dot via csv.reader)
    for delim, allow_eu in ((";", True), ("\t", True), (",", False), (None, True)):
        cur_streak: List[Tuple[float, float]] = []
        best_streak: List[Tuple[float, float]] = []
        cur_width: Optional[int] = None
        hdrs: List[str] = []
        four_int_comma_rows = 0

        for ln in lines:
            s = ln.strip()
            if not s or s.startswith("#"):
                if len(cur_streak) > len(best_streak):
                    best_streak = cur_streak
                cur_streak = []
                cur_width = None
                if not best_streak and len(hdrs) < 12:
                    hdrs.append(s)
                continue
            if delim is None:
                parts = s.split()
            else:
                try:
                    parts = [p.strip() for p in next(csv.reader([s], delimiter=delim))]
                except csv.Error:
                    parts = [p.strip() for p in s.split(delim)]
            # Drop trailing empty field caused by trailing delimiter (e.g. "4000,0.12,")
            if len(parts) > 2 and parts[-1] == "":
                parts = parts[:-1]

            if delim == "," and len(parts) == 4 and all(re.fullmatch(r"[+-]?\d+", p) for p in parts):
                # Classic unquoted European decimal-comma inside comma-delimited CSV: e.g. "4000,5,0,12"
                four_int_comma_rows += 1

            if len(parts) < 2:
                if len(cur_streak) > len(best_streak):
                    best_streak = cur_streak
                cur_streak = []
                cur_width = None
                if not best_streak and len(hdrs) < 12:
                    hdrs.append(s)
                continue

            vx = _parse_float_relaxed(parts[0], allow_eu_comma=allow_eu)
            vy = _parse_float_relaxed(parts[1], allow_eu_comma=allow_eu)
            # Require remaining cells (if any) on numeric rows to be numeric or empty so date/metadata rows break streak
            row_ok = (vx is not None and vy is not None) and all(
                (not p or _parse_float_relaxed(p, allow_eu_comma=allow_eu) is not None) for p in parts[2:]
            )
            if row_ok:
                if cur_width is not None and len(parts) != cur_width:
                    if len(cur_streak) > len(best_streak):
                        best_streak = cur_streak
                    cur_streak = []
                cur_width = len(parts)
                cur_streak.append((vx, vy))
            else:
                if len(cur_streak) > len(best_streak):
                    best_streak = cur_streak
                cur_streak = []
                cur_width = None
                if not best_streak and len(hdrs) < 12:
                    hdrs.append(s)

        if len(cur_streak) > len(best_streak):
            best_streak = cur_streak

        if delim == "," and four_int_comma_rows >= 10 and four_int_comma_rows >= int(0.6 * max(1, len(best_streak))):
            eu_comma_ambiguity_hit = True
            continue

        if len(best_streak) > len(best_pairs):
            best_pairs = best_streak
            header_lines = hdrs
            best_delim = delim or "whitespace"

    if len(best_pairs) < 20:
        if eu_comma_ambiguity_hit:
            raise ValueError(
                "Ambiguous unquoted European decimal commas inside a comma-delimited CSV (e.g. '4000,5,0,12'). "
                "Export with semicolon (;), Tab, or ASCII decimal dot (.) instead."
            )
        raise ValueError(
            "Could not parse at least 20 consecutive numeric (wavenumber, intensity) pairs from %s. "
            "Supported formats: .SPA, .jdx/.dx, .csv, .tsv, .txt, .dpt, .xlsx." % safe_name
        )

    x_unit, ym, notes = _infer_x_unit_and_y_mode(
        [p[0] for p in best_pairs], [p[1] for p in best_pairs], " ".join(header_lines), y_mode_override
    )
    if best_delim in (";", "\t"):
        notes.append("Parsed delimited text (%s)." % ("semicolon" if best_delim == ";" else "tab"))
    pts = _finalize_auto_points(best_pairs, x_unit)
    return {
        "id": "quick_upload",
        "label": Path(safe_name).stem,
        "filename": safe_name,
        "format": "delimited_text",
        "sha256": sha256_hex,
        "source_units": {"x": "cm-1", "y": ym},
        "y_mode": ym,
        "y_mode_orig": ym,
        "points": pts,
        "n_points": len(pts),
        "wn_range": [pts[-1][0], pts[0][0]],
        "notes": notes,
        "point_sha256": hashlib.sha256(
            json.dumps(pts, separators=(",", ":"), allow_nan=False).encode("utf-8")
        ).hexdigest(),
    }
