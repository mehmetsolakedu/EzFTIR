"""Zero-dependency SQLite v4.0.4 Biomass FTIR Reading Database & Fingerprint Similarity Engine.

Uses Python 3.9+ stdlib only (sqlite3 + FTS5 + zlib + struct + math).
Stores and queries:
  - Layer 1: Verified open-access raw (cm-1, I) lignocellulosic biomass spectra
  - Layer 2: Active-SCIE verbatim band-assignment observations, 103 canonical bands,
    empirical ATR/KBr statistics, corroboration rules, indices, artifact guards,
    and quarantined published misassignments.
"""

import json
import math
import operator
import queue
import sqlite3
import struct
import threading
import zlib
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

DB_SCHEMA_VERSION = "4.0.4"
DEFAULT_DB_PATH = Path(__file__).resolve().parent / "data" / "biomass_ftir_db.sqlite"

# Canonical 1st-derivative fingerprint grid: 1800 -> 650 cm-1 in 2.0 cm-1 steps (576 points)
FP_WN_MAX = 1800.0
FP_WN_MIN = 650.0
FP_STEP = 2.0
FP_LEN = int(round((FP_WN_MAX - FP_WN_MIN) / FP_STEP)) + 1  # 576
FP_GRID: Tuple[float, ...] = tuple(FP_WN_MAX - i * FP_STEP for i in range(FP_LEN))

DB_SCHEMA_SQL = """
PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS db_meta (
    key TEXT PRIMARY KEY,
    value TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS sources (
    source_id TEXT PRIMARY KEY,
    cite_key TEXT NOT NULL,
    title TEXT NOT NULL,
    authors TEXT NOT NULL,
    journal TEXT NOT NULL,
    publisher TEXT NOT NULL,
    year INTEGER NOT NULL,
    doi TEXT,
    pmc_id TEXT,
    repo_name TEXT,
    repo_url TEXT,
    license TEXT,
    source_tier TEXT NOT NULL,
    scie_verified INTEGER NOT NULL CHECK (scie_verified IN (0, 1)),
    bibtex_ascii TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS biomass_taxa (
    taxon_id TEXT PRIMARY KEY,
    feedstock_class TEXT NOT NULL,
    species_latin TEXT,
    common_name_en TEXT NOT NULL,
    common_name_tr TEXT NOT NULL,
    plant_part TEXT NOT NULL,
    expected_lignin_type TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS treatments (
    treatment_id TEXT PRIMARY KEY,
    treatment_class TEXT NOT NULL,
    temp_c REAL,
    duration_min REAL,
    reagent TEXT,
    atmosphere TEXT,
    treatment_label_en TEXT NOT NULL,
    treatment_label_tr TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS spectra (
    spectrum_id TEXT PRIMARY KEY,
    source_id TEXT NOT NULL REFERENCES sources(source_id),
    taxon_id TEXT NOT NULL REFERENCES biomass_taxa(taxon_id),
    treatment_id TEXT NOT NULL REFERENCES treatments(treatment_id),
    source_tier TEXT NOT NULL,
    license TEXT NOT NULL,
    sample_label TEXT NOT NULL,
    original_filename TEXT NOT NULL,
    file_sha256 TEXT NOT NULL,
    point_sha256 TEXT NOT NULL UNIQUE,
    sampling_mode TEXT NOT NULL,
    instrument_model TEXT,
    resolution_cm1 REAL,
    x_unit_orig TEXT NOT NULL,
    y_mode_orig TEXT NOT NULL,
    wn_min REAL NOT NULL,
    wn_max REAL NOT NULL,
    n_points INTEGER NOT NULL,
    wn_step_median REAL NOT NULL,
    y_min REAL NOT NULL,
    y_max REAL NOT NULL,
    quality_flags_json TEXT NOT NULL,
    notes TEXT NOT NULL DEFAULT '',
    xy_zlib_blob BLOB NOT NULL,
    fp_d1_blob BLOB NOT NULL,
    fp_wn_min REAL NOT NULL,
    fp_wn_max REAL NOT NULL,
    precomputed_indices_json TEXT NOT NULL DEFAULT '{}'
);

CREATE TABLE IF NOT EXISTS profiles (
    profile_id TEXT PRIMARY KEY,
    name_en TEXT NOT NULL,
    name_tr TEXT NOT NULL,
    description_en TEXT NOT NULL,
    description_tr TEXT NOT NULL,
    is_opt_in INTEGER NOT NULL CHECK (is_opt_in IN (0, 1)),
    applicable_index_ids_json TEXT NOT NULL,
    primary_source_ids_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS canonical_bands (
    band_id TEXT PRIMARY KEY,
    wn_min REAL NOT NULL,
    wn_max REAL NOT NULL,
    wn_center REAL NOT NULL,
    constituent TEXT NOT NULL,
    name_en TEXT NOT NULL,
    name_tr TEXT NOT NULL,
    assignment_en TEXT NOT NULL,
    assignment_tr TEXT NOT NULL,
    overlap_caution_en TEXT NOT NULL DEFAULT '',
    overlap_caution_tr TEXT NOT NULL DEFAULT '',
    profiles_json TEXT NOT NULL,
    source_ids_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS band_observations (
    obs_id TEXT PRIMARY KEY,
    canonical_band_id TEXT NOT NULL REFERENCES canonical_bands(band_id),
    source_id TEXT NOT NULL REFERENCES sources(source_id),
    taxon_id TEXT NOT NULL REFERENCES biomass_taxa(taxon_id),
    treatment_id TEXT NOT NULL REFERENCES treatments(treatment_id),
    table_locator TEXT NOT NULL,
    reported_wn_cm1 REAL NOT NULL,
    reported_wn_min_cm1 REAL,
    reported_wn_max_cm1 REAL,
    sampling_mode TEXT NOT NULL,
    assignment_verbatim TEXT NOT NULL,
    verification_tier TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS band_empirical_stats (
    band_id TEXT PRIMARY KEY REFERENCES canonical_bands(band_id),
    n_obs INTEGER NOT NULL,
    n_sources INTEGER NOT NULL,
    median_wn REAL,
    q25_wn REAL,
    q75_wn REAL,
    min_wn REAL,
    max_wn REAL,
    atr_n INTEGER NOT NULL DEFAULT 0,
    atr_median REAL,
    kbr_n INTEGER NOT NULL DEFAULT 0,
    kbr_median REAL,
    drifts_n INTEGER NOT NULL DEFAULT 0,
    drifts_median REAL,
    atr_minus_kbr_cm1 REAL,
    shift_mechanism_note_en TEXT NOT NULL DEFAULT '',
    shift_mechanism_note_tr TEXT NOT NULL DEFAULT '',
    feedstock_breakdown_json TEXT NOT NULL DEFAULT '{}',
    treatment_breakdown_json TEXT NOT NULL DEFAULT '{}'
);

CREATE TABLE IF NOT EXISTS corroboration_rules (
    rule_id TEXT PRIMARY KEY,
    name_en TEXT NOT NULL,
    name_tr TEXT NOT NULL,
    required_min INTEGER NOT NULL,
    band_ids_json TEXT NOT NULL,
    target_wns_json TEXT NOT NULL,
    target_windows_json TEXT NOT NULL,
    corroborated_en TEXT NOT NULL,
    corroborated_tr TEXT NOT NULL,
    partial_en TEXT NOT NULL,
    partial_tr TEXT NOT NULL,
    source_ids_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS indices_catalog (
    index_id TEXT PRIMARY KEY,
    payload_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS artifact_guards (
    artifact_id TEXT PRIMARY KEY,
    payload_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS misassignment_audit (
    audit_id TEXT PRIMARY KEY,
    source_id TEXT REFERENCES sources(source_id),
    cite_key TEXT,
    doi TEXT,
    journal TEXT,
    year INTEGER,
    table_locator TEXT,
    reported_wn_cm1 REAL NOT NULL,
    sampling_mode TEXT,
    rule_code TEXT NOT NULL,
    assignment_verbatim TEXT NOT NULL,
    reason TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_spectra_taxon ON spectra(taxon_id);
CREATE INDEX IF NOT EXISTS idx_spectra_treatment ON spectra(treatment_id);
CREATE INDEX IF NOT EXISTS idx_spectra_mode ON spectra(sampling_mode);
CREATE INDEX IF NOT EXISTS idx_spectra_tier ON spectra(source_tier);
CREATE INDEX IF NOT EXISTS idx_taxa_class ON biomass_taxa(feedstock_class);
CREATE INDEX IF NOT EXISTS idx_taxa_part ON biomass_taxa(plant_part);
CREATE INDEX IF NOT EXISTS idx_treat_class ON treatments(treatment_class);
CREATE INDEX IF NOT EXISTS idx_treat_temp ON treatments(temp_c);
CREATE INDEX IF NOT EXISTS idx_obs_band ON band_observations(canonical_band_id);
CREATE INDEX IF NOT EXISTS idx_obs_wn ON band_observations(reported_wn_cm1);
CREATE INDEX IF NOT EXISTS idx_obs_mode ON band_observations(sampling_mode);
CREATE INDEX IF NOT EXISTS idx_obs_source ON band_observations(source_id);
CREATE INDEX IF NOT EXISTS idx_obs_taxon ON band_observations(taxon_id);

CREATE VIRTUAL TABLE IF NOT EXISTS fts_search USING fts5(
    entity_type,
    entity_id,
    title_text,
    body_text,
    tokenize='unicode61'
);
"""


def encode_xy_blob(points: Sequence[Sequence[float]]) -> bytes:
    """Compress [[wn, y], ...] into zlib-compressed little-endian float32 [all_x, all_y]."""
    n = len(points)
    xs = [float(p[0]) for p in points]
    ys = [float(p[1]) for p in points]
    raw = struct.pack("<I", n) + struct.pack("<%df" % n, *xs) + struct.pack("<%df" % n, *ys)
    return zlib.compress(raw, level=6)


def decode_xy_blob(blob: bytes) -> List[List[float]]:
    """Decode zlib-compressed float32 spectrum blob back to [[wn, y], ...]."""
    raw = zlib.decompress(blob)
    n = struct.unpack_from("<I", raw, 0)[0]
    xs = struct.unpack_from("<%df" % n, raw, 4)
    ys = struct.unpack_from("<%df" % n, raw, 4 + n * 4)
    return [[round(float(xs[i]), 4), float(ys[i])] for i in range(n)]


def _to_absorbance_pairs_for_fp(
    asc: Sequence[Tuple[float, float]], y_mode: str
) -> Tuple[List[float], List[float]]:
    """Convert ascending (wn, y) pairs to absorbance-like scale without silently clamping %T <= 0."""
    xs: List[float] = []
    ys: List[float] = []
    ym = (y_mode or "absorbance").strip().lower()
    refl_scale = 100.0 if (ym == "reflectance" and asc and max(float(y) for _, y in asc) > 1.5) else 1.0
    for x, y in asc:
        if ym == "transmittance_pct":
            if y <= 0.0:
                continue
            a = -math.log10(y / 100.0)
        elif ym == "transmittance_frac":
            if y <= 0.0:
                continue
            a = -math.log10(y)
        elif ym == "reflectance":
            if y <= 0.0:
                continue
            r = min(0.9999, float(y) / refl_scale)
            a = ((1.0 - r) ** 2) / (2.0 * r)
        else:
            a = float(y)
        if math.isfinite(a):
            xs.append(x)
            ys.append(a)
    # Remove isolated 1-point cosmic-ray impulses before derivative fingerprinting
    n = len(ys)
    if n >= 20:
        s = sorted(ys)
        p02 = s[int(0.02 * (n - 1))]
        p98 = s[int(0.98 * (n - 1))]
        thresh = max(1.5, 4.0 * (p98 - p02))
        ys_clean = list(ys)
        for i in range(1, n - 1):
            dl = ys[i] - ys[i - 1]
            dr = ys[i] - ys[i + 1]
            if dl * dr > 0.0 and min(abs(dl), abs(dr)) > thresh:
                ys_clean[i] = 0.5 * (ys[i - 1] + ys[i + 1])
        ys = ys_clean
    return xs, ys


def compute_fingerprint_d1(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Tuple[bytes, float, float]:
    """Compute a 576-point L2-normalized 1st-derivative fingerprint over 1800..650 cm-1.

    Uses linear interpolation strictly inside the measured wavenumber overlap (zero extrapolation).
    Returns (float32_bytes, overlap_wn_min, overlap_wn_max).
    """
    # Sort ascending in wavenumber for clean binary-like interpolation
    asc = sorted(((float(p[0]), float(p[1])) for p in points if math.isfinite(p[0]) and math.isfinite(p[1])), key=lambda t: t[0])
    xs, ys = _to_absorbance_pairs_for_fp(asc, y_mode)
    if len(xs) < 10:
        return struct.pack("<%df" % FP_LEN, *([0.0] * FP_LEN)), 0.0, 0.0
    lo_x, hi_x = xs[0], xs[-1]
    ov_min = max(FP_WN_MIN, lo_x)
    ov_max = min(FP_WN_MAX, hi_x)
    if ov_max - ov_min < 200.0:
        return struct.pack("<%df" % FP_LEN, *([0.0] * FP_LEN)), ov_min, ov_max

    # Interpolate onto ascending grid matching FP_GRID reversed, then reverse back
    interp_vals: List[Optional[float]] = [None] * FP_LEN
    n = len(xs)
    j = 0
    for idx in range(FP_LEN - 1, -1, -1):
        gx = FP_GRID[idx]
        if gx < lo_x or gx > hi_x:
            continue
        while j + 1 < n and xs[j + 1] < gx:
            j += 1
        if j + 1 < n and xs[j + 1] > xs[j]:
            t = (gx - xs[j]) / (xs[j + 1] - xs[j])
            interp_vals[idx] = ys[j] + t * (ys[j + 1] - ys[j])
        else:
            interp_vals[idx] = ys[j]

    # 5-point degree-2 local-polynomial 1st derivative on uniform 2.0 cm-1 FP_GRID
    # (unified MGS QR engine, sign-matched to precomputed SQLite fp_d1 blobs)
    from .analysis import local_polynomial_filter

    y_filled = [0.0 if v is None else float(v) for v in interp_vals]
    _, d1_qr, _, _, _, _, _ = local_polynomial_filter(list(FP_GRID), y_filled, window=5, degree=2)
    d1 = [0.0] * FP_LEN
    for i in range(2, FP_LEN - 2):
        # Preserve exact window completeness & sign convention matching precomputed SQLite fp_d1
        if (
            interp_vals[i - 2] is None
            or interp_vals[i - 1] is None
            or interp_vals[i] is None
            or interp_vals[i + 1] is None
            or interp_vals[i + 2] is None
            or d1_qr[i] is None
        ):
            continue
        d1[i] = -float(d1_qr[i])

    norm = math.sqrt(sum(v * v for v in d1))
    if norm > 1e-12:
        d1 = [v / norm for v in d1]
    return struct.pack("<%df" % FP_LEN, *d1), round(ov_min, 2), round(ov_max, 2)


def _sampling_family(mode: str) -> str:
    m = (mode or "unspecified").lower()
    if "mixed" in m:
        return "mixed"
    if "gas" in m:
        return "gas"
    if "atr" in m:
        return "atr"
    if "kbr" in m or "trans" in m:
        return "kbr"
    if "drift" in m:
        return "drifts"
    return "unspecified"


MAX_QUERY_OFFSET = 1_000_000


def _safe_fts_query(q: Optional[str]) -> str:
    """Quote every whitespace token as an FTS5 phrase literal so -, =, /, :, *, AND/OR/NOT never break MATCH."""
    if not q or not q.strip():
        return ""
    tokens = [tok.replace('"', "").strip() for tok in q.strip().split()]
    tokens = [t for t in tokens if t]
    if not tokens:
        return ""
    return " ".join('"' + t + '"' for t in tokens[:16])


def _clamp_limit_offset(limit: int, offset: int, max_limit: int = 200) -> Tuple[int, int]:
    lim = max(1, min(max_limit, int(limit)))
    off = max(0, min(MAX_QUERY_OFFSET, int(offset)))
    return lim, off


class BiomassFTIRDB:
    """Thread-safe bounded-pool read-only interface to the portable SQLite Biomass FTIR Database."""

    def __init__(self, db_path: Path = DEFAULT_DB_PATH, pool_size: int = 16) -> None:
        self.db_path = Path(db_path)
        if not self.db_path.exists():
            raise FileNotFoundError("Biomass FTIR SQLite database not found: %s" % self.db_path)
        self._uri = "file:%s?mode=ro&immutable=1" % self.db_path.resolve()
        self._uri_fallback = "file:%s?mode=ro" % self.db_path.resolve()
        self._pool: "queue.LifoQueue[sqlite3.Connection]" = queue.LifoQueue(maxsize=max(2, int(pool_size)))
        self._lock = threading.RLock()
        self._closed = False
        self._fp_cache: Optional[List[Tuple[float, float, Tuple[float, ...], Dict[str, Any]]]] = None
        self._simplex_cache: Optional[List[Dict[str, Any]]] = None
        # Open and pool 1 initial connection to fail fast if unreadable
        init_conn = self._open_conn()
        self._pool.put_nowait(init_conn)

    def _open_conn(self) -> sqlite3.Connection:
        try:
            conn = sqlite3.connect(self._uri, uri=True, check_same_thread=False)
        except sqlite3.Error:
            conn = sqlite3.connect(self._uri_fallback, uri=True, check_same_thread=False)
        conn.row_factory = sqlite3.Row
        return conn

    @contextmanager
    def _borrow_conn(self) -> Iterator[sqlite3.Connection]:
        if self._closed:
            raise RuntimeError("BiomassFTIRDB connection pool is closed.")
        try:
            conn = self._pool.get_nowait()
        except queue.Empty:
            conn = self._open_conn()
        try:
            yield conn
        finally:
            if self._closed:
                try:
                    conn.close()
                except Exception:
                    pass
            else:
                try:
                    self._pool.put_nowait(conn)
                except queue.Full:
                    try:
                        conn.close()
                    except Exception:
                        pass

    @property
    def _conn(self) -> sqlite3.Connection:
        """Backwards-compatible single pooled handle for inspection scripts."""
        try:
            conn = self._pool.get_nowait()
            self._pool.put_nowait(conn)
            return conn
        except Exception:
            return self._open_conn()

    def close(self) -> None:
        self._closed = True
        while True:
            try:
                c = self._pool.get_nowait()
            except queue.Empty:
                break
            try:
                c.close()
            except Exception:
                pass

    def __enter__(self) -> "BiomassFTIRDB":
        return self

    def __exit__(self, *args: Any) -> None:
        self.close()

    def meta(self) -> Dict[str, Any]:
        with self._borrow_conn() as c:
            rows = c.execute("SELECT key, value FROM db_meta").fetchall()
        out: Dict[str, Any] = {}
        for r in rows:
            try:
                out[r["key"]] = json.loads(r["value"])
            except json.JSONDecodeError:
                out[r["key"]] = r["value"]
        return out

    def summary(self) -> Dict[str, Any]:
        meta_obj = self.meta()
        with self._borrow_conn() as c:
            return {
                "meta": meta_obj,
                "counts": {
                    "sources": c.execute("SELECT COUNT(*) FROM sources").fetchone()[0],
                    "spectra": c.execute("SELECT COUNT(*) FROM spectra").fetchone()[0],
                    "canonical_bands": c.execute("SELECT COUNT(*) FROM canonical_bands").fetchone()[0],
                    "band_observations": c.execute("SELECT COUNT(*) FROM band_observations").fetchone()[0],
                    "profiles": c.execute("SELECT COUNT(*) FROM profiles").fetchone()[0],
                    "corroboration_rules": c.execute("SELECT COUNT(*) FROM corroboration_rules").fetchone()[0],
                    "indices": c.execute("SELECT COUNT(*) FROM indices_catalog").fetchone()[0],
                    "artifacts": c.execute("SELECT COUNT(*) FROM artifact_guards").fetchone()[0],
                    "misassignment_audit": c.execute("SELECT COUNT(*) FROM misassignment_audit").fetchone()[0],
                },
                "spectra_by_feedstock": [
                    {"feedstock_class": r[0], "count": r[1]}
                    for r in c.execute(
                        "SELECT t.feedstock_class, COUNT(*) FROM spectra s JOIN biomass_taxa t ON s.taxon_id=t.taxon_id "
                        "GROUP BY t.feedstock_class ORDER BY COUNT(*) DESC"
                    )
                ],
                "spectra_by_treatment": [
                    {"treatment_class": r[0], "count": r[1]}
                    for r in c.execute(
                        "SELECT tr.treatment_class, COUNT(*) FROM spectra s JOIN treatments tr ON s.treatment_id=tr.treatment_id "
                        "GROUP BY tr.treatment_class ORDER BY COUNT(*) DESC"
                    )
                ],
                "spectra_by_mode": [
                    {"sampling_mode": r[0], "count": r[1]}
                    for r in c.execute(
                        "SELECT sampling_mode, COUNT(*) FROM spectra GROUP BY sampling_mode ORDER BY COUNT(*) DESC"
                    )
                ],
                "observations_by_mode": [
                    {"sampling_mode": r[0], "count": r[1]}
                    for r in c.execute(
                        "SELECT sampling_mode, COUNT(*) FROM band_observations GROUP BY sampling_mode ORDER BY COUNT(*) DESC"
                    )
                ],
                "observations_by_publisher": [
                    {"publisher": r[0], "count": r[1]}
                    for r in c.execute(
                        "SELECT src.publisher, COUNT(*) FROM band_observations o JOIN sources src ON o.source_id=src.source_id "
                        "GROUP BY src.publisher ORDER BY COUNT(*) DESC"
                    )
                ],
            }

    def search_spectra(
        self,
        q: Optional[str] = None,
        feedstock_class: Optional[str] = None,
        plant_part: Optional[str] = None,
        treatment_class: Optional[str] = None,
        sampling_mode: Optional[str] = None,
        source_tier: Optional[str] = None,
        temp_min: Optional[float] = None,
        temp_max: Optional[float] = None,
        limit: int = 50,
        offset: int = 0,
    ) -> Dict[str, Any]:
        where = ["1=1"]
        params: List[Any] = []
        if feedstock_class:
            where.append("t.feedstock_class = ?")
            params.append(feedstock_class)
        if plant_part:
            where.append("t.plant_part = ?")
            params.append(plant_part)
        if treatment_class:
            where.append("tr.treatment_class = ?")
            params.append(treatment_class)
        if sampling_mode:
            where.append("s.sampling_mode = ?")
            params.append(sampling_mode)
        if source_tier:
            where.append("s.source_tier = ?")
            params.append(source_tier)
        if temp_min is not None:
            where.append("tr.temp_c >= ?")
            params.append(float(temp_min))
        if temp_max is not None:
            where.append("tr.temp_c <= ?")
            params.append(float(temp_max))
        safe_q = _safe_fts_query(q)
        if safe_q:
            where.append(
                "s.spectrum_id IN (SELECT entity_id FROM fts_search WHERE entity_type='spectrum' AND fts_search MATCH ?)"
            )
            params.append(safe_q)

        base_sql = (
            "FROM spectra s "
            "JOIN biomass_taxa t ON s.taxon_id = t.taxon_id "
            "JOIN treatments tr ON s.treatment_id = tr.treatment_id "
            "JOIN sources src ON s.source_id = src.source_id "
            "WHERE " + " AND ".join(where)
        )
        lim, off = _clamp_limit_offset(limit, offset, max_limit=200)
        with self._borrow_conn() as c:
            total = c.execute("SELECT COUNT(*) " + base_sql, params).fetchone()[0]
            rows = c.execute(
                "SELECT s.spectrum_id, s.sample_label, s.source_tier, s.license, s.sampling_mode, "
                "s.instrument_model, s.resolution_cm1, s.y_mode_orig, s.wn_min, s.wn_max, s.n_points, "
                "s.point_sha256, s.quality_flags_json, "
                "t.feedstock_class, t.species_latin, t.common_name_en, t.common_name_tr, t.plant_part, t.expected_lignin_type, "
                "tr.treatment_class, tr.temp_c, tr.duration_min, tr.reagent, tr.treatment_label_en, tr.treatment_label_tr, "
                "src.cite_key, src.journal, src.year, src.doi, src.repo_url "
                + base_sql
                + " ORDER BY s.spectrum_id LIMIT ? OFFSET ?",
                params + [lim, off],
            ).fetchall()
        items = []
        for r in rows:
            d = dict(r)
            d["quality_flags"] = json.loads(d.pop("quality_flags_json"))
            items.append(d)
        return {"total": total, "items": items}

    def get_spectrum(self, spectrum_id: str, include_points: bool = True) -> Optional[Dict[str, Any]]:
        with self._borrow_conn() as c:
            r = c.execute(
                "SELECT s.*, t.feedstock_class, t.species_latin, t.common_name_en, t.common_name_tr, "
                "t.plant_part, t.expected_lignin_type, "
                "tr.treatment_class, tr.temp_c, tr.duration_min, tr.reagent, tr.atmosphere, "
                "tr.treatment_label_en, tr.treatment_label_tr, "
                "src.cite_key, src.title AS source_title, src.authors, src.journal, src.publisher, "
                "src.year, src.doi, src.repo_name, src.repo_url, src.bibtex_ascii "
                "FROM spectra s "
                "JOIN biomass_taxa t ON s.taxon_id = t.taxon_id "
                "JOIN treatments tr ON s.treatment_id = tr.treatment_id "
                "JOIN sources src ON s.source_id = src.source_id "
                "WHERE s.spectrum_id = ?",
                (spectrum_id,),
            ).fetchone()
        if r is None:
            return None
        d = dict(r)
        blob = d.pop("xy_zlib_blob")
        d.pop("fp_d1_blob", None)
        d["quality_flags"] = json.loads(d.pop("quality_flags_json"))
        d["precomputed_indices"] = json.loads(d.pop("precomputed_indices_json"))
        if include_points:
            d["points"] = decode_xy_blob(blob)
        return d

    def _load_fp_cache(self) -> List[Tuple[float, float, Tuple[float, ...], Dict[str, Any]]]:
        if self._fp_cache is not None:
            return self._fp_cache
        with self._lock:
            if self._fp_cache is not None:
                return self._fp_cache
            with self._borrow_conn() as conn:
                rows = conn.execute(
                    "SELECT s.spectrum_id, s.sample_label, s.sampling_mode, s.source_tier, s.license, "
                    "s.fp_d1_blob, s.fp_wn_min, s.fp_wn_max, "
                    "t.feedstock_class, t.species_latin, t.common_name_en, t.common_name_tr, t.plant_part, "
                    "tr.treatment_class, tr.temp_c, tr.treatment_label_en, tr.treatment_label_tr, "
                    "src.cite_key, src.journal, src.year, src.doi "
                    "FROM spectra s "
                    "JOIN biomass_taxa t ON s.taxon_id = t.taxon_id "
                    "JOIN treatments tr ON s.treatment_id = tr.treatment_id "
                    "JOIN sources src ON s.source_id = src.source_id"
                ).fetchall()
            cache: List[Tuple[float, float, Tuple[float, ...], Dict[str, Any]]] = []
            unpack_fp = struct.Struct("<%df" % FP_LEN).unpack
            for r in rows:
                r_vec = unpack_fp(r["fp_d1_blob"])
                meta = {
                    "spectrum_id": r["spectrum_id"],
                    "sample_label": r["sample_label"],
                    "sampling_mode": r["sampling_mode"],
                    "r_fam": _sampling_family(r["sampling_mode"]),
                    "source_tier": r["source_tier"],
                    "license": r["license"],
                    "feedstock_class": r["feedstock_class"],
                    "species_latin": r["species_latin"],
                    "common_name_en": r["common_name_en"],
                    "common_name_tr": r["common_name_tr"],
                    "plant_part": r["plant_part"],
                    "treatment_class": r["treatment_class"],
                    "temp_c": r["temp_c"],
                    "treatment_label_en": r["treatment_label_en"],
                    "treatment_label_tr": r["treatment_label_tr"],
                    "cite_key": r["cite_key"],
                    "journal": r["journal"],
                    "year": r["year"],
                    "doi": r["doi"],
                }
                cache.append((float(r["fp_wn_min"]), float(r["fp_wn_max"]), r_vec, meta))
            self._fp_cache = cache
            return cache

    def match_spectrum(
        self,
        points: Sequence[Sequence[float]],
        y_mode: str = "absorbance",
        query_sampling_mode: str = "unspecified",
        top_k: int = 5,
        max_per_source: Optional[int] = None,
    ) -> Dict[str, Any]:
        """Find Top-K nearest Layer-1 reference biomass spectra via 1st-derivative fingerprint cosine."""
        q_blob, q_lo, q_hi = compute_fingerprint_d1(points, y_mode)
        q_vec = struct.unpack("<%df" % FP_LEN, q_blob)
        mul = operator.mul
        q_norm = math.sqrt(sum(map(mul, q_vec, q_vec)))
        if q_norm < 1e-12:
            return {
                "query_fp_range_cm1": [q_lo, q_hi],
                "method": "fingerprint_d1_cosine_1800_650",
                "matches": [],
                "honesty_notice_en": "Insufficient wavenumber overlap in 1800-650 cm-1 for spectral similarity search.",
                "honesty_notice_tr": "Spektral benzerlik araması için 1800–650 cm⁻¹ bölgesinde yeterli örtüşme yok.",
            }

        q_fam = _sampling_family(query_sampling_mode)
        full_query = (q_lo <= FP_WN_MIN + 1e-6 and q_hi >= FP_WN_MAX - 1e-6)
        cache = self._load_fp_cache()

        scored: List[Tuple[float, float, float, Dict[str, Any]]] = []
        for r_lo, r_hi, r_vec, meta in cache:
            ov_lo = q_lo if q_lo > r_lo else r_lo
            ov_hi = q_hi if q_hi < r_hi else r_hi
            if ov_hi - ov_lo < 250.0:
                continue
            if full_query and r_lo <= FP_WN_MIN + 1e-6 and r_hi >= FP_WN_MAX - 1e-6:
                # Both vectors are already unit-norm on full 1800..650 cm-1 grid -> single C-speed dot product
                sim = sum(map(mul, q_vec, r_vec))
            else:
                # FP_GRID descends from FP_WN_MAX (idx=0) to FP_WN_MIN (idx=FP_LEN-1) in FP_STEP increments
                i_start = max(0, int(math.ceil((FP_WN_MAX - ov_hi) / FP_STEP)))
                i_end = min(FP_LEN, int(math.floor((FP_WN_MAX - ov_lo) / FP_STEP)) + 1)
                q_sub = q_vec[i_start:i_end]
                r_sub = r_vec[i_start:i_end]
                qn2 = sum(map(mul, q_sub, q_sub))
                rn2 = sum(map(mul, r_sub, r_sub))
                denom = math.sqrt(qn2 * rn2)
                if denom < 1e-12:
                    continue
                sim = sum(map(mul, q_sub, r_sub)) / denom
            if sim > 1.0:
                sim = 1.0
            elif sim < -1.0:
                sim = -1.0
            scored.append((sim, ov_lo, ov_hi, meta))

        scored.sort(key=lambda x: (-x[0], x[3]["spectrum_id"]))
        k = max(1, min(20, int(top_k)))
        selected: List[Dict[str, Any]] = []
        per_src_cnt: Dict[str, int] = {}
        for sim, ov_lo, ov_hi, meta in scored:
            if max_per_source is not None:
                ck = meta["cite_key"]
                if per_src_cnt.get(ck, 0) >= max_per_source:
                    continue
                per_src_cnt[ck] = per_src_cnt.get(ck, 0) + 1
            r_fam = meta["r_fam"]
            if q_fam == "unspecified" or r_fam == "unspecified":
                mode_rel = "unknown"
            elif q_fam == r_fam:
                mode_rel = "exact"
            else:
                mode_rel = "cross_mode_caution"
            item = {key: val for key, val in meta.items() if key != "r_fam"}
            item["similarity_d1"] = round(sim, 4)
            item["overlap_cm1"] = [round(ov_lo, 1), round(ov_hi, 1)]
            item["optical_mode_match"] = mode_rel
            selected.append(item)
            if len(selected) >= k:
                break

        return {
            "query_fp_range_cm1": [q_lo, q_hi],
            "method": "fingerprint_d1_cosine_1800_650",
            "total_compared": len(scored),
            "matches": selected,
            "honesty_notice_en": (
                "Similarity scores reflect 1st-derivative spectral profile likeness in the 1800-650 cm-1 "
                "fingerprint region against curated open-access biomass references, not definitive chemical identification."
            ),
            "honesty_notice_tr": (
                "Benzerlik skorları, 1800–650 cm⁻¹ parmak izi bölgesinde 1. türev profil yakınlığını gösterir; "
                "kesin kimyasal veya tür teşhisi anlamına gelmez."
            ),
        }

    def search_observations(
        self,
        q: Optional[str] = None,
        canonical_band_id: Optional[str] = None,
        wn_min: Optional[float] = None,
        wn_max: Optional[float] = None,
        feedstock_class: Optional[str] = None,
        treatment_class: Optional[str] = None,
        sampling_mode: Optional[str] = None,
        limit: int = 50,
        offset: int = 0,
    ) -> Dict[str, Any]:
        where = ["1=1"]
        params: List[Any] = []
        if canonical_band_id:
            where.append("o.canonical_band_id = ?")
            params.append(canonical_band_id)
        if wn_min is not None:
            where.append("o.reported_wn_cm1 >= ?")
            params.append(float(wn_min))
        if wn_max is not None:
            where.append("o.reported_wn_cm1 <= ?")
            params.append(float(wn_max))
        if feedstock_class:
            where.append("t.feedstock_class = ?")
            params.append(feedstock_class)
        if treatment_class:
            where.append("tr.treatment_class = ?")
            params.append(treatment_class)
        if sampling_mode:
            where.append("o.sampling_mode = ?")
            params.append(sampling_mode)
        safe_q = _safe_fts_query(q)
        if safe_q:
            where.append(
                "o.obs_id IN (SELECT entity_id FROM fts_search WHERE entity_type='observation' AND fts_search MATCH ?)"
            )
            params.append(safe_q)

        base_sql = (
            "FROM band_observations o "
            "JOIN biomass_taxa t ON o.taxon_id = t.taxon_id "
            "JOIN treatments tr ON o.treatment_id = tr.treatment_id "
            "JOIN sources src ON o.source_id = src.source_id "
            "WHERE " + " AND ".join(where)
        )
        lim, off = _clamp_limit_offset(limit, offset, max_limit=200)
        with self._borrow_conn() as c:
            total = c.execute("SELECT COUNT(*) " + base_sql, params).fetchone()[0]
            rows = c.execute(
                "SELECT o.obs_id, o.canonical_band_id, o.reported_wn_cm1, o.reported_wn_min_cm1, o.reported_wn_max_cm1, "
                "o.sampling_mode, o.table_locator, o.assignment_verbatim, o.verification_tier, "
                "t.feedstock_class, t.species_latin, t.plant_part, tr.treatment_class, tr.temp_c, "
                "src.cite_key, src.journal, src.publisher, src.year, src.doi "
                + base_sql
                + " ORDER BY o.reported_wn_cm1 DESC, o.obs_id LIMIT ? OFFSET ?",
                params + [lim, off],
            ).fetchall()
        return {"total": total, "items": [dict(r) for r in rows]}

    def get_simplex_cloud(self) -> List[Dict[str, Any]]:
        """Return cached precomputed 3-axis phase-simplex coordinates for all Layer-1 spectra."""
        if self._simplex_cache is not None:
            return self._simplex_cache
        with self._lock:
            if self._simplex_cache is not None:
                return self._simplex_cache
            with self._borrow_conn() as conn:
                rows = conn.execute(
                    "SELECT s.spectrum_id, s.sample_label, s.sampling_mode, s.precomputed_indices_json, "
                    "t.feedstock_class, tr.treatment_class, tr.temp_c, src.cite_key "
                    "FROM spectra s "
                    "JOIN biomass_taxa t ON s.taxon_id = t.taxon_id "
                    "JOIN treatments tr ON s.treatment_id = tr.treatment_id "
                    "JOIN sources src ON s.source_id = src.source_id "
                    "ORDER BY s.spectrum_id"
                ).fetchall()
            cloud: List[Dict[str, Any]] = []
            for r in rows:
                try:
                    pre = json.loads(r["precomputed_indices_json"] or "{}")
                except json.JSONDecodeError:
                    pre = {}
                cloud.append({
                    "spectrum_id": r["spectrum_id"],
                    "sample_label": r["sample_label"],
                    "sampling_mode": r["sampling_mode"],
                    "feedstock_class": r["feedstock_class"],
                    "treatment_class": r["treatment_class"],
                    "temp_c": r["temp_c"],
                    "cite_key": r["cite_key"],
                    "phi_lc": pre.get("phi_lc"),
                    "phi_cond": pre.get("phi_cond"),
                    "phi_co": pre.get("phi_co"),
                    "regime_code": pre.get("regime_code", "unknown"),
                    "loi_classic": pre.get("loi_classic"),
                    "loi_star": pre.get("loi_star"),
                })
            self._simplex_cache = cloud
            return cloud

    def get_band_summary(self) -> List[Dict[str, Any]]:
        """Return all 103 canonical bands joined with empirical SCIE ATR/KBr statistics."""
        with self._borrow_conn() as c:
            rows = c.execute(
                "SELECT b.band_id, b.wn_min, b.wn_max, b.wn_center, b.constituent, "
                "b.name_en, b.name_tr, b.assignment_en, b.assignment_tr, "
                "b.overlap_caution_en, b.overlap_caution_tr, "
                "st.n_obs, st.n_sources, st.median_wn, st.q25_wn, st.q75_wn, "
                "st.atr_n, st.atr_median, st.kbr_n, st.kbr_median, st.drifts_n, st.drifts_median, "
                "st.atr_minus_kbr_cm1, st.shift_mechanism_note_en, st.shift_mechanism_note_tr "
                "FROM canonical_bands b "
                "LEFT JOIN band_empirical_stats st ON b.band_id = st.band_id "
                "ORDER BY b.wn_center DESC, b.band_id"
            ).fetchall()
        return [dict(r) for r in rows]

    def get_misassignments(self, q: Optional[str] = None, limit: int = 150, offset: int = 0) -> Dict[str, Any]:
        """Return quarantined published SCIE FTIR misassignments."""
        where = ["1=1"]
        params: List[Any] = []
        if q and q.strip():
            like = "%%%s%%" % q.strip()
            where.append(
                "(rule_code LIKE ? OR assignment_verbatim LIKE ? OR reason LIKE ? OR journal LIKE ? OR cite_key LIKE ?)"
            )
            params.extend([like, like, like, like, like])
        base = "FROM misassignment_audit WHERE " + " AND ".join(where)
        lim, off = _clamp_limit_offset(limit, offset, max_limit=250)
        with self._borrow_conn() as c:
            total = c.execute("SELECT COUNT(*) " + base, params).fetchone()[0]
            rows = c.execute(
                "SELECT audit_id, source_id, cite_key, doi, journal, year, table_locator, "
                "reported_wn_cm1, sampling_mode, rule_code, assignment_verbatim, reason "
                + base
                + " ORDER BY audit_id LIMIT ? OFFSET ?",
                params + [lim, off],
            ).fetchall()
        return {"total": total, "items": [dict(r) for r in rows]}

    def get_filter_facets(self) -> Dict[str, List[str]]:
        """Return distinct facet values for UI filter dropdowns."""
        with self._borrow_conn() as c:
            return {
                "spectra_feedstock_classes": [
                    r[0] for r in c.execute(
                        "SELECT DISTINCT t.feedstock_class FROM spectra s JOIN biomass_taxa t ON s.taxon_id=t.taxon_id ORDER BY t.feedstock_class"
                    )
                ],
                "spectra_treatment_classes": [
                    r[0] for r in c.execute(
                        "SELECT DISTINCT tr.treatment_class FROM spectra s JOIN treatments tr ON s.treatment_id=tr.treatment_id ORDER BY tr.treatment_class"
                    )
                ],
                "spectra_sampling_modes": [
                    r[0] for r in c.execute("SELECT DISTINCT sampling_mode FROM spectra ORDER BY sampling_mode")
                ],
                "obs_feedstock_classes": [
                    r[0] for r in c.execute(
                        "SELECT DISTINCT t.feedstock_class FROM band_observations o JOIN biomass_taxa t ON o.taxon_id=t.taxon_id ORDER BY t.feedstock_class"
                    )
                ],
                "obs_sampling_modes": [
                    r[0] for r in c.execute("SELECT DISTINCT sampling_mode FROM band_observations ORDER BY sampling_mode")
                ],
            }
