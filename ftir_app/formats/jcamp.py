"""Pure-Python stdlib IUPAC JCAMP-DX (.jdx / .dx / .jcm) spectral file parser & writer.

Supports:
  - Labeled Data Records (##TITLE=, ##XUNITS=, ##YUNITS=, ##FIRSTX=, ##LASTX=,
    ##XFACTOR=, ##YFACTOR=, ##NPOINTS=, ##DELTAX=, ##SAMPLING PROCEDURE=,
    ##SPECTROMETER/DATA SYSTEM=, ##RESOLUTION=)
  - ##XYPOINTS=(XY..XY) uncompressed AFFN format
  - ##XYDATA=(X++(Y..Y)) AFFN & ASDF compressed formats (FIX, PAC, SQZ, DIF, DUP, DIFDUP)
  - Rejects multi-page ##NTUPLES= blocks explicitly rather than silently misreading.
  - Pure-stdlib IUPAC JCAMP-DX 5.01 AFFN writer (export_jcamp_dx) with provenance headers.
"""

import hashlib
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .. import ENGINE_NAME, VERSION

MAX_JCAMP_POINTS = 250_000

# ASDF pseudo-digit lookup tables (IUPAC JCAMP-DX 4.24 / 5.01 standard)
_SQZ_POS = {"@": 0, "A": 1, "B": 2, "C": 3, "D": 4, "E": 5, "F": 6, "G": 7, "H": 8, "I": 9}
_SQZ_NEG = {"a": -1, "b": -2, "c": -3, "d": -4, "e": -5, "f": -6, "g": -7, "h": -8, "i": -9}
_DIF_POS = {"%": 0, "J": 1, "K": 2, "L": 3, "M": 4, "N": 5, "O": 6, "P": 7, "Q": 8, "R": 9}
_DIF_NEG = {"j": -1, "k": -2, "l": -3, "m": -4, "n": -5, "o": -6, "p": -7, "q": -8, "r": -9}
_DUP_MAP = {"S": 1, "T": 2, "U": 3, "V": 4, "W": 5, "X": 6, "Y": 7, "Z": 8, "s": 9}

_NON_E_ASDF_CHARS = set("@ABCDFGHIabcdfghi%JKLMNOPQRjklmnopqrSTUVWXYZs")

# When non-E/e ASDF pseudo-digits appear on the line, disable scientific-notation [eE] matching so
# SQZ +5 ('E') and -5 ('e') are never swallowed as exponents (e.g., 4000E123A456 -> 4000, +5123, +1456).
_ASDF_STRICT_TOKEN_RE = re.compile(
    r"[+-]?\d+(?:\.\d+)?|"
    r"[@A-Ia-i]\d*|"
    r"[%J-Rj-r]\d*|"
    r"[S-Zs]\d*"
)

# When no other ASDF letters appear, accept signed exponents on integers/decimals AND unsigned
# exponents on decimal floats (e.g., 1.23E5) while keeping integer SQZ E/e tokens (4000E123) intact.
_ASDF_AFFN_TOKEN_RE = re.compile(
    r"[+-]?\d+\.\d+(?:[eE][+-]?\d+)?|"
    r"[+-]?\d+(?:[eE][+-]\d+)?|"
    r"[@A-Ia-i]\d*|"
    r"[%J-Rj-r]\d*|"
    r"[S-Zs]\d*"
)


def _normalize_x_unit(raw: str) -> str:
    s = (raw or "").strip().lower()
    if "1/cm" in s or "cm-1" in s or "cm^-1" in s or "wavenumber" in s:
        return "cm-1"
    if "micrometer" in s or "micron" in s or s in ("um", "µm", "μm"):
        return "um"
    return "unknown"


def _normalize_y_mode(raw: str) -> str:
    s = (raw or "").strip().lower()
    if "log(1/r)" in s or "log (1/r)" in s or "log1/r" in s:
        return "log_1_over_r"
    if "absorb" in s or "attenuance" in s:
        return "absorbance"
    if "transmi" in s:
        return "transmittance_pct" if "%" in s or "percent" in s else "transmittance_frac"
    if "kubelka" in s:
        return "kubelka_munk"
    if "reflect" in s:
        return "reflectance"
    return "unknown"


def _infer_sampling_mode_from_headers(headers: Dict[str, str]) -> Optional[str]:
    sp = (headers.get("SAMPLINGPROCEDURE") or "").strip().lower()
    if not sp:
        return None
    if "atr" in sp or "attenuated total" in sp:
        if "znse" in sp:
            return "ATR-ZnSe"
        if "ge" in sp or "germanium" in sp:
            return "ATR-Ge"
        return "ATR-Diamond"
    if "drift" in sp or "diffuse reflect" in sp:
        return "DRIFTS"
    if "kbr" in sp or "pellet" in sp or "transmi" in sp:
        return "KBr-pellet"
    return None


def _decode_asdf_line(
    line: str,
    prev_y_raw: Optional[float],
    max_points: int = MAX_JCAMP_POINTS,
) -> Tuple[Optional[float], List[float], bool]:
    """Decode one ##XYDATA=(X++(Y..Y)) line with strict pre-allocation point budget.

    Returns (x_raw, y_raw_values, used_dif).
    """
    # Strip inline $$ comments
    clean = line.split("$$", 1)[0].strip()
    if not clean:
        return None, [], False
    tok_re = _ASDF_STRICT_TOKEN_RE if any(c in _NON_E_ASDF_CHARS for c in clean) else _ASDF_AFFN_TOKEN_RE
    tokens = tok_re.findall(clean)
    if not tokens:
        return None, [], False

    # First token is starting X for this line
    try:
        x_raw = float(tokens[0])
    except ValueError:
        return None, [], False
    if not math.isfinite(x_raw):
        raise ValueError("JCAMP-DX contains non-finite X coordinate.")

    ys: List[float] = []
    used_dif = False
    last_val: Optional[float] = None
    last_dif: Optional[float] = None

    for tok in tokens[1:]:
        ch = tok[0]
        rest = tok[1:]
        if ch in _SQZ_POS or ch in _SQZ_NEG:
            if len(ys) >= max_points:
                raise ValueError("JCAMP-DX decoded point count exceeds safety limit (%d)." % MAX_JCAMP_POINTS)
            d0 = _SQZ_POS[ch] if ch in _SQZ_POS else _SQZ_NEG[ch]
            sign = -1.0 if ch in _SQZ_NEG else 1.0
            mag = float(str(abs(d0)) + rest)
            val = sign * mag
            ys.append(val)
            last_val = val
            last_dif = None
        elif ch in _DIF_POS or ch in _DIF_NEG:
            if len(ys) >= max_points:
                raise ValueError("JCAMP-DX decoded point count exceeds safety limit (%d)." % MAX_JCAMP_POINTS)
            used_dif = True
            d0 = _DIF_POS[ch] if ch in _DIF_POS else _DIF_NEG[ch]
            sign = -1.0 if ch in _DIF_NEG else 1.0
            mag = float(str(abs(d0)) + rest)
            dif = sign * mag
            if last_val is None:
                if prev_y_raw is None:
                    raise ValueError("JCAMP DIF token encountered without prior Y anchor.")
                last_val = prev_y_raw
            last_val = last_val + dif
            last_dif = dif
            ys.append(last_val)
        elif ch in _DUP_MAP:
            count = int(str(_DUP_MAP[ch]) + rest)
            if count < 1 or count > 50_000:
                raise ValueError("JCAMP DUP count out of bounds: %d" % count)
            if len(ys) + (count - 1) > max_points:
                raise ValueError("JCAMP-DX decoded point count exceeds safety limit (%d)." % MAX_JCAMP_POINTS)
            # DUP repeats the previous value (or previous difference if in DIF mode) (count - 1) additional times
            for _ in range(count - 1):
                if last_dif is not None:
                    if last_val is None:
                        raise ValueError("JCAMP DIFDUP without prior Y anchor.")
                    last_val = last_val + last_dif
                    ys.append(last_val)
                elif last_val is not None:
                    ys.append(last_val)
        else:
            if len(ys) >= max_points:
                raise ValueError("JCAMP-DX decoded point count exceeds safety limit (%d)." % MAX_JCAMP_POINTS)
            val = float(tok)
            ys.append(val)
            last_val = val
            last_dif = None

    return x_raw, ys, used_dif


def _parse_finite_hdr_float(headers: Dict[str, str], key: str, default: Optional[float] = None) -> Optional[float]:
    raw = headers.get(key)
    if raw is None or not str(raw).strip():
        return default
    try:
        val = float(str(raw).strip())
    except ValueError as exc:
        raise ValueError("Invalid numeric JCAMP-DX header ##%s." % key) from exc
    if not math.isfinite(val):
        raise ValueError("Non-finite JCAMP-DX header ##%s." % key)
    return val


def parse_jcamp_bytes(raw: bytes, filename: str = "spectrum.jdx") -> Dict[str, Any]:
    """Parse an IUPAC JCAMP-DX (.jdx / .dx) spectrum file from raw bytes."""
    if not raw or len(raw) < 32:
        raise ValueError("JCAMP-DX file is empty or too short.")
    text = raw.decode("latin-1", errors="replace")
    lines = text.splitlines()

    headers: Dict[str, str] = {}
    in_block: Optional[str] = None
    parsed_data_kind: Optional[str] = None
    data_lines: List[str] = []

    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if s.startswith("##"):
            m = re.match(r"^##([^=]+)=(.*)$", s)
            if not m:
                continue
            key = re.sub(r"[\s\-_/]+", "", m.group(1)).upper()
            val = m.group(2).split("$$", 1)[0].strip()
            if key == "NTUPLES":
                raise ValueError("Multi-page JCAMP-DX ##NTUPLES blocks are not supported; export single-spectrum XYDATA/XYPOINTS.")
            if key in ("XYDATA", "XYPOINTS", "PEAKTABLE"):
                in_block = key
                if parsed_data_kind is None:
                    parsed_data_kind = key
                continue
            if key == "END":
                break
            in_block = None
            headers[key] = val
        elif in_block in ("XYDATA", "XYPOINTS"):
            data_lines.append(s)

    if not data_lines:
        raise ValueError("JCAMP-DX file contains no ##XYDATA or ##XYPOINTS spectral block.")

    xfactor = _parse_finite_hdr_float(headers, "XFACTOR", 1.0)
    yfactor = _parse_finite_hdr_float(headers, "YFACTOR", 1.0)
    assert xfactor is not None and yfactor is not None
    first_x = _parse_finite_hdr_float(headers, "FIRSTX", None)
    last_x = _parse_finite_hdr_float(headers, "LASTX", None)
    deltax_hdr = _parse_finite_hdr_float(headers, "DELTAX", None)
    npoints_f = _parse_finite_hdr_float(headers, "NPOINTS", None)
    if npoints_f is not None:
        if npoints_f < 0 or npoints_f > MAX_JCAMP_POINTS * 2:
            raise ValueError("JCAMP-DX ##NPOINTS out of supported range.")

    points: List[List[float]] = []

    if parsed_data_kind == "XYPOINTS":
        for ln in data_lines:
            clean = ln.split("$$", 1)[0].strip()
            for pair in re.split(r";+", clean):
                parts = [p for p in re.split(r"[,\s]+", pair.strip()) if p]
                if len(parts) >= 2:
                    for i in range(0, len(parts) - 1, 2):
                        if len(points) >= MAX_JCAMP_POINTS:
                            raise ValueError("JCAMP-DX XYPOINTS count exceeds safety limit (%d)." % MAX_JCAMP_POINTS)
                        xv = float(parts[i]) * xfactor
                        yv = float(parts[i + 1]) * yfactor
                        points.append([round(xv, 6), yv])
    else:
        # ##XYDATA=(X++(Y..Y))
        all_y_raw: List[float] = []
        prev_y: Optional[float] = None
        prev_line_was_dif = False
        line_records: List[Tuple[float, List[float], bool]] = []
        for ln in data_lines:
            remaining = MAX_JCAMP_POINTS - len(all_y_raw) + 2
            if remaining <= 0:
                raise ValueError("JCAMP-DX decoded point count exceeds safety limit (%d)." % MAX_JCAMP_POINTS)
            xr, ys, used_dif = _decode_asdf_line(ln, prev_y, max_points=remaining)
            if xr is None or not ys:
                continue
            # In DIF/DIFDUP mode, the first Y of each subsequent line is the Y-check duplicate of the prior line's last Y
            if prev_line_was_dif and all_y_raw and ys:
                # Verify Y-check within tolerance (1% or 2 units), then drop duplicate check point
                if abs(ys[0] - all_y_raw[-1]) <= max(2.0, 0.01 * abs(all_y_raw[-1])):
                    ys = ys[1:]
            if len(all_y_raw) + len(ys) > MAX_JCAMP_POINTS:
                raise ValueError("JCAMP-DX decoded point count exceeds safety limit (%d)." % MAX_JCAMP_POINTS)
            all_y_raw.extend(ys)
            if ys:
                prev_y = ys[-1]
            prev_line_was_dif = used_dif
            line_records.append((xr, ys, used_dif))

        npts = len(all_y_raw)
        if npts < 5 or npts > MAX_JCAMP_POINTS:
            raise ValueError("JCAMP-DX decoded point count out of range: %d" % npts)

        if first_x is not None and last_x is not None and npts > 1:
            step = (last_x - first_x) / float(npts - 1)
            for i, yr in enumerate(all_y_raw):
                points.append([round(first_x + i * step, 6), yr * yfactor])
        elif first_x is not None and deltax_hdr is not None:
            for i, yr in enumerate(all_y_raw):
                points.append([round(first_x + i * deltax_hdr, 6), yr * yfactor])
        elif line_records:
            x0 = line_records[0][0] * xfactor
            x_last_start = line_records[-1][0] * xfactor
            pts_before_last = max(1, npts - len(line_records[-1][1]))
            step = (x_last_start - x0) / float(pts_before_last) if len(line_records) >= 2 else 1.0
            for i, yr in enumerate(all_y_raw):
                points.append([round(x0 + i * step, 6), yr * yfactor])

    if len(points) < 5:
        raise ValueError("JCAMP-DX parsed fewer than 5 valid points.")
    if not all(math.isfinite(p[0]) and math.isfinite(p[1]) for p in points):
        raise ValueError("JCAMP-DX contains non-finite values.")

    x_unit = _normalize_x_unit(headers.get("XUNITS", ""))
    y_mode = _normalize_y_mode(headers.get("YUNITS", ""))
    # Disambiguate transmittance % vs fraction if YUNITS said TRANSMITTANCE without %
    if y_mode == "transmittance_frac":
        ymax = max(p[1] for p in points)
        if ymax > 1.5:
            y_mode = "transmittance_pct"

    instrument_metadata = {
        "sampling_procedure": headers.get("SAMPLINGPROCEDURE", ""),
        "spectrometer_data_system": headers.get("SPECTROMETERDATASYSTEM", ""),
        "resolution": headers.get("RESOLUTION", ""),
        "deltax": headers.get("DELTAX", ""),
        "origin": headers.get("ORIGIN", ""),
        "owner": headers.get("OWNER", ""),
        "data_type": headers.get("DATATYPE", ""),
    }
    inferred_sampling_mode = _infer_sampling_mode_from_headers(headers)

    point_payload = "\n".join("%.6f,%.8g" % (x, y) for x, y in points).encode("ascii")
    return {
        "filename": filename,
        "format": "jcamp_dx",
        "title": headers.get("TITLE", filename),
        "points": points,
        "n_points": len(points),
        "first_x": points[0][0],
        "last_x": points[-1][0],
        "x_unit": x_unit,
        "y_mode": y_mode,
        "sampling_mode_hint": inferred_sampling_mode,
        "instrument_metadata": instrument_metadata,
        "headers": headers,
        "file_sha256": hashlib.sha256(raw).hexdigest(),
        "point_sha256": hashlib.sha256(point_payload).hexdigest(),
    }


def export_jcamp_dx(
    points: Sequence[Sequence[float]],
    title: str = "EZFTIR Spectrum",
    y_mode: str = "absorbance",
    sampling_mode: str = "",
    metadata: Optional[Dict[str, Any]] = None,
) -> str:
    """Serialize a 2D spectrum into standards-compliant IUPAC JCAMP-DX 5.01 AFFN text."""
    clean = [
        (float(p[0]), float(p[1]))
        for p in points
        if len(p) >= 2 and math.isfinite(float(p[0])) and math.isfinite(float(p[1]))
    ]
    if len(clean) < 2:
        raise ValueError("Cannot export JCAMP-DX with fewer than 2 finite points.")

    ym = (y_mode or "absorbance").strip().lower()
    sm = (sampling_mode or "").strip()
    if ym == "absorbance":
        # IUPAC distinguishes ATR attenuance from Beer-Lambert absorbance when ATR is declared
        yunits = "ATTENUANCE" if "atr" in sm.lower() else "ABSORBANCE"
    elif ym == "transmittance_pct":
        yunits = "TRANSMITTANCE (%)"
    elif ym == "transmittance_frac":
        yunits = "TRANSMITTANCE"
    elif ym == "kubelka_munk":
        yunits = "KUBELKA-MUNK"
    elif ym == "reflectance":
        yunits = "REFLECTANCE"
    elif ym == "log_1_over_r":
        yunits = "LOG(1/R)"
    else:
        yunits = "ARBITRARY UNITS"

    xs = [p[0] for p in clean]
    ys = [p[1] for p in clean]
    safe_title = re.sub(r"[\r\n]+", " ", str(title or "EZFTIR Spectrum")).strip()[:160]
    lines = [
        "##TITLE=%s" % safe_title,
        "##JCAMP-DX=5.01",
        "##DATA TYPE=INFRARED SPECTRUM",
        "##ORIGIN=%s v%s (Deterministic Pure-Python Stdlib Engine)" % (ENGINE_NAME, VERSION),
        "##XUNITS=1/CM",
        "##YUNITS=%s" % yunits,
    ]
    if sm:
        lines.append("##SAMPLING PROCEDURE=%s" % re.sub(r"[\r\n]+", " ", sm).strip()[:120])
    if metadata:
        for k_raw, v_raw in metadata.items():
            if v_raw is None or str(v_raw).strip() == "":
                continue
            k_clean = re.sub(r"[^A-Za-z0-9 _/\-]", "", str(k_raw)).strip().upper()
            v_clean = re.sub(r"[\r\n]+", " ", str(v_raw)).strip()[:160]
            if k_clean and v_clean:
                lines.append("##$%s=%s" % (k_clean, v_clean))

    lines.extend([
        "##FIRSTX=%.6f" % xs[0],
        "##LASTX=%.6f" % xs[-1],
        "##MINX=%.6f" % min(xs),
        "##MAXX=%.6f" % max(xs),
        "##MINY=%.8g" % min(ys),
        "##MAXY=%.8g" % max(ys),
        "##XFACTOR=1.0",
        "##YFACTOR=1.0",
        "##NPOINTS=%d" % len(clean),
        "##XYPOINTS=(XY..XY)",
    ])
    for i in range(0, len(clean), 4):
        chunk = clean[i : i + 4]
        lines.append("; ".join("%.6f, %.8g" % (x, y) for x, y in chunk))
    lines.append("##END=")
    return "\n".join(lines) + "\n"
