"""Pure-Python stdlib parser for Thermo Nicolet OMNIC binary .SPA files.

Reads the dynamic 16-byte key table starting at offset 304 (key 0x02 = data header,
key 0x03 = float32 spectral payload) without hardcoding fixed payload offsets.
"""

import hashlib
import math
import struct
from typing import Any, Dict, List, Tuple

SPA_MAGIC = b"Spectral Data File"
MAX_SPA_POINTS = 250_000

# Standard OMNIC header unit codes (verified against SpectroChemPy & real Nicolet files)
X_UNIT_MAP = {
    1: "cm-1",
    2: "unknown",
    3: "um",
    4: "nm",
}

Y_MODE_MAP = {
    16: "transmittance_pct",
    17: "absorbance",
    11: "reflectance",
    15: "kubelka_munk",
    21: "log_1_over_r",
    22: "photoacoustic",
}


def parse_spa_bytes(raw: bytes, filename: str = "spectrum.spa") -> Dict[str, Any]:
    """Parse a Thermo Nicolet OMNIC .SPA file from raw bytes.

    Returns a dictionary containing points [[wn, y], ...], detected x_unit and y_mode,
    embedded title, SHA-256 digests, and header provenance metadata.
    Raises ValueError on malformed, truncated, unsupported, or non-finite files.
    """
    if not raw or len(raw) < 320:
        raise ValueError("SPA file is empty or shorter than minimum OMNIC header (320 bytes).")
    if not raw.startswith(SPA_MAGIC):
        raise ValueError("Not a valid Thermo OMNIC .SPA file (missing 'Spectral Data File' magic).")

    title = raw[30:285].split(b"\x00", 1)[0].decode("latin-1", errors="replace").strip()
    nlines = struct.unpack_from("<H", raw, 294)[0]
    if nlines == 0 or nlines > 512 or 304 + nlines * 16 > len(raw):
        raise ValueError("Invalid OMNIC key-table entry count (%d)." % nlines)

    hdr_off = None
    hdr_len = 0
    data_off = None
    data_len = 0
    found_keys: List[int] = []

    for i in range(nlines):
        off = 304 + i * 16
        ktype, pos, length = struct.unpack_from("<HII", raw, off)
        found_keys.append(ktype)
        if ktype == 2 and hdr_off is None:
            hdr_off, hdr_len = pos, length
        elif ktype == 3 and data_off is None:
            data_off, data_len = pos, length

    if hdr_off is None or data_off is None:
        raise ValueError("SPA file missing required OMNIC header (0x02) or spectral payload (0x03) block.")
    if hdr_off + 24 > len(raw) or data_off + data_len > len(raw):
        raise ValueError("SPA key-table block offsets exceed file length.")

    npts = struct.unpack_from("<I", raw, hdr_off + 4)[0]
    x_code = struct.unpack_from("<B", raw, hdr_off + 8)[0]
    y_code = struct.unpack_from("<B", raw, hdr_off + 12)[0]
    first_x, last_x = struct.unpack_from("<ff", raw, hdr_off + 16)

    if npts < 5 or npts > MAX_SPA_POINTS:
        raise ValueError("SPA point count out of supported range: %d." % npts)
    if data_len < npts * 4 or data_off + npts * 4 > len(raw):
        raise ValueError("SPA spectral payload truncated (need %d bytes, have %d)." % (npts * 4, data_len))
    if not (math.isfinite(first_x) and math.isfinite(last_x)) or first_x == last_x:
        raise ValueError("SPA wavenumber bounds are non-finite or degenerate.")

    y_vals = struct.unpack_from("<%df" % npts, raw, data_off)
    if not all(math.isfinite(v) for v in y_vals):
        raise ValueError("SPA spectral payload contains NaN or Inf values.")

    step = (last_x - first_x) / float(npts - 1)
    points: List[List[float]] = [
        [round(first_x + i * step, 6), float(y_vals[i])] for i in range(npts)
    ]

    x_unit = X_UNIT_MAP.get(x_code, "unknown")
    y_mode = Y_MODE_MAP.get(y_code, "unknown")

    point_payload = "\n".join("%.6f,%.8g" % (x, y) for x, y in points).encode("ascii")
    return {
        "filename": filename,
        "format": "thermo_spa",
        "title": title,
        "points": points,
        "n_points": npts,
        "first_x": float(first_x),
        "last_x": float(last_x),
        "x_unit": x_unit,
        "y_mode": y_mode,
        "x_unit_code": x_code,
        "y_unit_code": y_code,
        "header_keys": found_keys,
        "file_sha256": hashlib.sha256(raw).hexdigest(),
        "point_sha256": hashlib.sha256(point_payload).hexdigest(),
    }
