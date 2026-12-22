"""HTTP/JSON server for EZFTIR — supports local loopback mode and hardened public mode.

Local mode (default):
- Binds 127.0.0.1:<port>, rejects non-loopback Host headers and cross-origin requests.
Public mode (enabled when FTIR_PUBLIC_ORIGIN is set):
- Accepts configured comma-separated origins (e.g. https://ftir.mehmetsolak.cc),
  binds FTIR_BIND (default 0.0.0.0) on PORT, sets strict security headers,
  omits query strings/filenames/client IPs from logs, and never writes uploads to disk.
"""
import argparse
import base64
import hashlib
import ipaddress
import json
import math
import mimetypes
import os
import sqlite3
import sys
import threading
import time
import uuid
from collections import OrderedDict
from datetime import datetime, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
from urllib.parse import parse_qs, unquote, urlparse

from . import ENGINE_NAME, VERSION
from .analysis import DEFAULT_ASLS_LAMBDA, analyze
from .biomass_kb import (
    DEFAULT_KB_PROFILE,
    DEFAULT_KB_TOLERANCE_CM1,
    export_bibtex,
    get_kb_catalog,
    get_kb_meta,
)
from .db import BiomassFTIRDB, DEFAULT_DB_PATH
from .metrology import get_provenance_contract
from .physics import audit_ftir_peak_table, compute_loi_star
from .project import make_project, validate_project
from .quick_interpret import (
    CURATED_PRESETS,
    downsample_preserve_peaks,
    run_quick_interpret,
)
from .readers import (
    MAX_POINTS,
    MAX_UPLOAD_BYTES,
    PUBLIC_MAX_UPLOAD_BYTES,
    VALID_Y_MODES,
    auto_parse_spectrum_bytes,
    describe_mapping,
    extract_spectrum,
    preview,
    read_workbook,
)

APP_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = APP_ROOT.parent
DATA_EXPORT_ROOT = (PROJECT_ROOT / "data").resolve()
SOCKET_TIMEOUT_SECONDS = 30
MAX_INT_DIGITS = 100
MAX_CACHED_WORKBOOKS = 6
MAX_CACHED_WORKBOOK_CELLS = 250_000
WORKBOOK_TTL_SECONDS = 300.0

DEFAULT_TRUSTED_PROXY_NETS: Tuple[Any, ...] = (
    ipaddress.ip_network("127.0.0.0/8"),
    ipaddress.ip_network("::1/128"),
    ipaddress.ip_network("10.0.0.0/8"),
    ipaddress.ip_network("172.16.0.0/12"),
    ipaddress.ip_network("192.168.0.0/16"),
)

ALLOWED_EXPORT_FILES: Dict[str, str] = {
    "biomass_ftir_spectra_manifest.csv": "text/csv; charset=utf-8",
    "scie_biomass_ftir_observations.csv": "text/csv; charset=utf-8",
    "scie_biomass_ftir_band_summary.csv": "text/csv; charset=utf-8",
    "scie_biomass_ftir_misassignment_audit.csv": "text/csv; charset=utf-8",
    "scie_biomass_ftir_sources.bib": "application/x-bibtex; charset=ascii",
}

WORKBOOKS: "OrderedDict[str, Dict[str, Any]]" = OrderedDict()
LOCK = threading.Lock()


def _prune_workbooks_locked(now: Optional[float] = None) -> None:
    """Evict expired workbooks and enforce entry count + total filled-cell RAM budget."""
    ts_now = time.monotonic() if now is None else now
    expired = [k for k, v in WORKBOOKS.items() if (ts_now - v.get("ts", 0.0)) > WORKBOOK_TTL_SECONDS]
    for k in expired:
        WORKBOOKS.pop(k, None)
    while len(WORKBOOKS) > MAX_CACHED_WORKBOOKS:
        WORKBOOKS.popitem(last=False)
    total_cells = sum(v.get("cells", 0) for v in WORKBOOKS.values())
    while len(WORKBOOKS) > 1 and total_cells > MAX_CACHED_WORKBOOK_CELLS:
        _, evicted = WORKBOOKS.popitem(last=False)
        total_cells -= evicted.get("cells", 0)


def _store_workbook(token: str, workbook: Dict[str, Any]) -> None:
    n_cells = sum(len(s.get("cells", {})) for s in workbook.get("sheets", {}).values())
    now = time.monotonic()
    with LOCK:
        WORKBOOKS[token] = {"wb": workbook, "cells": n_cells, "ts": now}
        WORKBOOKS.move_to_end(token)
        _prune_workbooks_locked(now)


def _get_workbook(token: Optional[str]) -> Optional[Dict[str, Any]]:
    if not token:
        return None
    now = time.monotonic()
    with LOCK:
        _prune_workbooks_locked(now)
        entry = WORKBOOKS.get(token)
        if entry is None:
            return None
        entry["ts"] = now
        WORKBOOKS.move_to_end(token)
        return entry["wb"]

_DB_INSTANCE: Optional[BiomassFTIRDB] = None
_DB_LOCK = threading.Lock()


def get_db() -> BiomassFTIRDB:
    """Return process-wide thread-safe read-only BiomassFTIRDB singleton."""
    global _DB_INSTANCE
    if _DB_INSTANCE is None:
        with _DB_LOCK:
            if _DB_INSTANCE is None:
                _DB_INSTANCE = BiomassFTIRDB(DEFAULT_DB_PATH)
    return _DB_INSTANCE


class _RateLimiter:
    """Simple thread-safe in-memory per-IP token bucket for public deployments."""

    def __init__(self, capacity: float = 90.0, refill_per_sec: float = 3.0) -> None:
        self.capacity = capacity
        self.refill_per_sec = refill_per_sec
        self._buckets: "OrderedDict[str, Tuple[float, float]]" = OrderedDict()
        self._lock = threading.Lock()

    def allow(self, key: str, cost: float = 1.0) -> bool:
        now = time.monotonic()
        with self._lock:
            tokens, last = self._buckets.get(key, (self.capacity, now))
            tokens = min(self.capacity, tokens + (now - last) * self.refill_per_sec)
            if tokens < cost:
                self._buckets[key] = (tokens, now)
                self._buckets.move_to_end(key)
                return False
            self._buckets[key] = (tokens - cost, now)
            self._buckets.move_to_end(key)
            while len(self._buckets) > 4096:
                self._buckets.popitem(last=False)
            return True


RATE_LIMITER = _RateLimiter()

CSP_HEADER = (
    "default-src 'self'; script-src 'self'; style-src 'self'; "
    "img-src 'self' data: blob:; connect-src 'self'; "
    "object-src 'none'; base-uri 'none'; frame-ancestors 'none'"
)


def _reject_json_constant(token: str) -> Any:
    raise ValueError("JSON constant %r (NaN/Infinity) is not allowed." % token)


def _parse_bounded_int(token: str) -> int:
    digits = token.lstrip("+-")
    if len(digits) > MAX_INT_DIGITS:
        raise ValueError("JSON integers longer than %d digits are rejected." % MAX_INT_DIGITS)
    return int(token)


def _parse_finite_float(token: str) -> float:
    val = float(token)
    if not math.isfinite(val):
        raise ValueError("Non-finite floating-point value %r is not allowed." % token)
    return val


def decode_json_request(content: bytes) -> Any:
    """Strictly decode JSON rejecting NaN/Infinity/overflow floats, >100-digit ints, and deep nesting."""
    try:
        text = content.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("Request body must be valid UTF-8 JSON.") from exc
    try:
        return json.loads(
            text,
            parse_constant=_reject_json_constant,
            parse_int=_parse_bounded_int,
            parse_float=_parse_finite_float,
        )
    except RecursionError as exc:
        raise ValueError("The JSON input is nested too deeply; reduce its nesting.") from exc
    except json.JSONDecodeError as exc:
        raise ValueError("Invalid JSON request body.") from exc


def _parse_trusted_proxies(raw: Optional[str]) -> Tuple[Any, ...]:
    if raw is None or not raw.strip():
        return DEFAULT_TRUSTED_PROXY_NETS
    if raw.strip().lower() in ("none", "off", "0"):
        return ()
    nets = []
    for item in raw.split(","):
        token = item.strip()
        if not token:
            continue
        nets.append(ipaddress.ip_network(token, strict=False))
    return tuple(nets)


def _ip_in_networks(ip_str: str, nets: Tuple[Any, ...]) -> bool:
    if not ip_str or not nets:
        return False
    try:
        addr = ipaddress.ip_address(ip_str.strip())
    except ValueError:
        return False
    if isinstance(addr, ipaddress.IPv6Address) and addr.ipv4_mapped is not None:
        addr = addr.ipv4_mapped
    return any(addr in net for net in nets)


def _parse_opt_finite_float(qs: Dict[str, List[str]], key: str) -> Optional[float]:
    raw = qs.get(key, [""])[0].strip()
    if not raw:
        return None
    val = float(raw)
    if not math.isfinite(val):
        raise ValueError("Parameter %r must be a finite number." % key)
    return val


def _parse_qs_int(
    qs: Dict[str, List[str]],
    key: str,
    default: int,
    lo: Optional[int] = None,
    hi: Optional[int] = None,
) -> int:
    raw = qs.get(key, [""])[0].strip()
    if not raw:
        return default
    if len(raw.lstrip("+-")) > MAX_INT_DIGITS:
        raise ValueError("Integer parameter %r is too large." % key)
    val = int(raw)
    if lo is not None and val < lo:
        raise ValueError("Parameter %r must be >= %d." % (key, lo))
    if hi is not None and val > hi:
        return hi
    return val


def _parse_payload_int(
    value: Any,
    name: str,
    default: int,
    lo: int,
    hi: int,
) -> int:
    if value is None:
        return default
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError("Field %r must be an integer." % name)
    return max(lo, min(hi, value))


def _parse_payload_float(
    value: Any,
    name: str,
    default: float,
    lo: float,
    hi: float,
) -> float:
    if value is None:
        return default
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("Field %r must be a finite number." % name)
    val = float(value)
    if not math.isfinite(val):
        raise ValueError("Field %r must be finite." % name)
    if val < lo or val > hi:
        raise ValueError("Field %r must be within [%.4g, %.4g]." % (name, lo, hi))
    return val


def _parse_opt_str(value: Any, name: str, default: Optional[str] = None) -> Optional[str]:
    if value is None:
        return default
    if not isinstance(value, str):
        raise ValueError("Field %r must be a string or null." % name)
    return value


def _validate_points_list(
    pts_in: Any,
    min_pts: int = 20,
    max_pts: int = MAX_POINTS,
) -> List[List[float]]:
    if not isinstance(pts_in, list):
        raise ValueError("Expected 'points' to be a JSON list of [wavenumber, intensity] pairs.")
    if len(pts_in) < min_pts:
        raise ValueError("At least %d [wavenumber, intensity] points are required." % min_pts)
    if len(pts_in) > max_pts:
        raise ValueError("Spectrum exceeds maximum allowed point count (%d)." % max_pts)
    out: List[List[float]] = []
    for p in pts_in:
        if not isinstance(p, (list, tuple)) or len(p) < 2:
            raise ValueError("Each point must be a [wavenumber, intensity] 2-element list.")
        x_raw, y_raw = p[0], p[1]
        if isinstance(x_raw, bool) or isinstance(y_raw, bool):
            raise ValueError("Point coordinates must be numeric, not booleans.")
        x = float(x_raw)
        y = float(y_raw)
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError("Point coordinates must be finite numbers.")
        out.append([x, y])
    return out


def _normalize_for_lab(
    points: List[List[float]], y_mode: str
) -> Tuple[List[List[float]], str, Optional[str]]:
    """Map any EZFTIR y_mode onto Advanced Lab's core plotting modes losslessly."""
    ym = (y_mode or "absorbance").strip()
    if ym in ("absorbance", "transmittance_pct", "transmittance_frac"):
        return points, ym, None
    if ym == "reflectance":
        max_y = max((p[1] for p in points), default=1.0)
        scale = 100.0 if max_y > 1.5 else 1.0
        km_pts: List[List[float]] = []
        for p in points:
            y_val = float(p[1])
            if not math.isfinite(y_val) or y_val <= 0.0:
                continue
            r = min(0.9999, max(1e-4, y_val / scale))
            km_pts.append([float(p[0]), ((1.0 - r) ** 2) / (2.0 * r)])
        return (
            km_pts,
            "absorbance",
            "Reflectance transformed to Kubelka-Munk absorbance-equivalent axis for Advanced Lab.",
        )
    if ym == "kubelka_munk":
        return (
            points,
            "absorbance",
            "Kubelka-Munk values labeled as absorbance-equivalent axis for Advanced Lab.",
        )
    return (
        points,
        "absorbance",
        "Unknown source Y-mode %r mapped to absorbance for Advanced Lab." % ym,
    )


def parse_public_origins(raw: Optional[str]) -> Tuple[Set[str], Set[str]]:
    """Return (allowed_origins, allowed_hosts) from comma-separated FTIR_PUBLIC_ORIGIN."""
    if not raw or not raw.strip():
        return set(), set()
    origins: Set[str] = set()
    hosts: Set[str] = set()
    for part in raw.split(","):
        origin = part.strip().rstrip("/")
        if not origin:
            continue
        parsed = urlparse(origin)
        if parsed.scheme not in ("http", "https") or not parsed.netloc or parsed.path or parsed.query:
            raise ValueError("Invalid FTIR_PUBLIC_ORIGIN entry: %r" % origin)
        origins.add(f"{parsed.scheme}://{parsed.netloc.lower()}")
        hosts.add(parsed.netloc.lower())
        default_port = 443 if parsed.scheme == "https" else 80
        if parsed.hostname and (parsed.port is None or parsed.port == default_port):
            hosts.add(parsed.hostname.lower())
    return origins, hosts


def server_config(
    port: int,
    public_mode: bool = False,
    bind_host: Optional[str] = None,
) -> Dict[str, Any]:
    raw_origins = os.environ.get("FTIR_PUBLIC_ORIGIN", "")
    origins, hosts = parse_public_origins(raw_origins)
    is_public = bool(origins) or bool(public_mode)
    allow_loopback_in_public = bool(
        public_mode and not origins and (bind_host in (None, "127.0.0.1", "localhost", "::1"))
    )
    allowed_source_ids_raw = os.environ.get("FTIR_SOURCE_IDS", "").strip()
    allowed_source_ids = (
        {s.strip() for s in allowed_source_ids_raw.split(",") if s.strip()}
        if allowed_source_ids_raw
        else None
    )
    trusted_proxies = _parse_trusted_proxies(os.environ.get("FTIR_TRUSTED_PROXIES"))
    return {
        "mode": "public" if is_public else "local",
        "port": port,
        "public_origins": origins,
        "public_hosts": hosts,
        "allow_loopback_in_public": allow_loopback_in_public,
        "trusted_proxies": trusted_proxies,
        "max_upload_bytes": PUBLIC_MAX_UPLOAD_BYTES if is_public else MAX_UPLOAD_BYTES,
        "allowed_source_ids": allowed_source_ids,
    }


def manifest(allowed_ids: Optional[Set[str]] = None) -> List[Dict[str, Any]]:
    manifest_file = APP_ROOT / "source_manifest.json"
    if not manifest_file.is_file():
        return []
    sources = json.loads(manifest_file.read_text(encoding="utf-8")).get("sources", [])
    if allowed_ids is not None:
        sources = [s for s in sources if s["id"] in allowed_ids]
    return sources


def source_by_id(source_id: str, allowed_ids: Optional[Set[str]] = None) -> Dict[str, Any]:
    for source in manifest(allowed_ids):
        if source["id"] == source_id:
            return source
    raise ValueError("Source not found.")


def load_source(source: Dict[str, Any], content: Optional[bytes] = None) -> Dict[str, Any]:
    path = (PROJECT_ROOT / source["relative_path"]).resolve()
    data_root = (PROJECT_ROOT / "data").resolve()
    if not path.is_relative_to(data_root):
        raise ValueError("Invalid bundled source path.")
    raw = path.read_bytes() if content is None else content
    if hashlib.sha256(raw).hexdigest() != source["sha256"]:
        raise ValueError("The bundled source file SHA-256 does not match the manifest.")
    workbook = read_workbook(raw, path.name, source["series"])
    return {
        "id": source["id"],
        "label": source["label"],
        "label_tr": source.get("label_tr", source["label"]),
        "doi": source.get("doi"),
        "license": source.get("license"),
        "series": [extract_spectrum(workbook, spec, source) for spec in source["series"]],
    }


class EZFTIRServer(ThreadingHTTPServer):
    allow_reuse_address = True
    request_queue_size = 128
    daemon_threads = True

    def __init__(self, server_address, handler_class, config: Dict[str, Any]):
        self.ftir_config = config
        super().__init__(server_address, handler_class)

    def handle_error(self, request: Any, client_address: Any) -> None:
        if self.ftir_config.get("mode") == "public":
            exc = sys.exc_info()[1]
            print(
                "EZFTIR connection error: %s" % (type(exc).__name__ if exc else "UnknownError"),
                file=sys.stderr,
                flush=True,
            )
            return
        super().handle_error(request, client_address)


class Handler(BaseHTTPRequestHandler):
    server_version = f"{ENGINE_NAME}/{VERSION}"
    sys_version = ""

    def version_string(self) -> str:
        return f"{ENGINE_NAME}/{VERSION}"

    def setup(self):
        super().setup()
        self.connection.settimeout(SOCKET_TIMEOUT_SECONDS)

    @property
    def cfg(self) -> Dict[str, Any]:
        return getattr(self.server, "ftir_config", server_config(8766))

    def _peer_ip(self) -> str:
        return str(self.client_address[0]) if self.client_address else ""

    def _is_trusted_proxy(self) -> bool:
        trusted = self.cfg.get("trusted_proxies", DEFAULT_TRUSTED_PROXY_NETS)
        return _ip_in_networks(self._peer_ip(), trusted)

    def _host_allowed(self) -> bool:
        hosts = self.headers.get_all("Host") or []
        if len(hosts) != 1:
            return False
        host = hosts[0].strip().lower()
        if not host:
            return False
        port = self.server.server_port
        if self.cfg["mode"] == "local" or self.cfg.get("allow_loopback_in_public"):
            if host in (f"127.0.0.1:{port}", f"localhost:{port}"):
                return True
            if self.cfg["mode"] == "local":
                return False
        forwarded = self.headers.get_all("X-Forwarded-Host") or []
        if host in self.cfg["public_hosts"]:
            if forwarded and self._is_trusted_proxy():
                return len(forwarded) == 1 and forwarded[0].strip().lower() in self.cfg["public_hosts"]
            return True
        # Only honor X-Forwarded-Host from a trusted reverse proxy when Host is an internal upstream target
        internal_hosts = (f"127.0.0.1:{port}", f"localhost:{port}", f"ezftir:{port}")
        if (
            self._is_trusted_proxy()
            and host in internal_hosts
            and len(forwarded) == 1
            and forwarded[0].strip().lower() in self.cfg["public_hosts"]
        ):
            return True
        return False

    def _origin_allowed(self) -> bool:
        origins = self.headers.get_all("Origin") or []
        if not origins:
            return True
        if len(origins) > 1:
            return False
        origin = origins[0].strip().rstrip("/").lower()
        if self.cfg["mode"] == "local" or self.cfg.get("allow_loopback_in_public"):
            host = (self.headers.get("Host") or "").strip().lower()
            if origin == f"http://{host}":
                return True
            if self.cfg["mode"] == "local":
                return False
        # Strict match against configured public_origins (no port-stripping bypass)
        return origin in self.cfg["public_origins"]

    def _client_rate_key(self) -> str:
        peer = self._peer_ip() or "unknown"
        trusted_nets = self.cfg.get("trusted_proxies", DEFAULT_TRUSTED_PROXY_NETS)
        if not _ip_in_networks(peer, trusted_nets):
            return peer
        xri = (self.headers.get("X-Real-IP") or "").strip()
        if xri:
            try:
                ipaddress.ip_address(xri)
                return xri
            except ValueError:
                pass
        xff_raw = self.headers.get("X-Forwarded-For") or ""
        if xff_raw:
            hops = [h.strip() for h in xff_raw.split(",") if h.strip()]
            for hop in reversed(hops):
                try:
                    ipaddress.ip_address(hop)
                except ValueError:
                    continue
                if not _ip_in_networks(hop, trusted_nets):
                    return hop
            for hop in reversed(hops):
                try:
                    ipaddress.ip_address(hop)
                    return hop
                except ValueError:
                    continue
        return peer

    def _rate_limit_ok(self, path: str, cost: float = 1.0) -> bool:
        if self.cfg["mode"] != "public" or not path.startswith("/api/"):
            return True
        return RATE_LIMITER.allow(self._client_rate_key(), cost=cost)

    def _sec_fetch_allowed(self, path: str) -> bool:
        if not path.startswith("/api/"):
            return True
        sfs = (self.headers.get("Sec-Fetch-Site") or "").strip().lower()
        return sfs in ("", "same-origin", "none")

    def send_data(
        self,
        status: int,
        body: Any,
        content_type: str = "application/json; charset=utf-8",
        cache_control: str = "no-store",
        extra_headers: Optional[Dict[str, str]] = None,
    ) -> None:
        if not isinstance(body, bytes):
            body = json.dumps(body, ensure_ascii=False, allow_nan=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", cache_control)
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Permissions-Policy", "camera=(), microphone=(), geolocation=()")
        self.send_header("Content-Security-Policy", CSP_HEADER)
        if extra_headers:
            for k, v in extra_headers.items():
                self.send_header(k, v)
        self.end_headers()
        if not getattr(self, "_head_only", False):
            self.wfile.write(body)

    def _reject_method(self) -> None:
        self._head_only = False
        self.send_data(
            405,
            {"error": "Method not allowed; use GET, HEAD, or POST."},
            extra_headers={"Allow": "GET, HEAD, POST"},
        )

    def do_HEAD(self) -> None:
        self._head_only = True
        try:
            self.do_GET()
        finally:
            self._head_only = False

    def do_OPTIONS(self) -> None:
        self._reject_method()

    def do_PUT(self) -> None:
        self._reject_method()

    def do_DELETE(self) -> None:
        self._reject_method()

    def do_PATCH(self) -> None:
        self._reject_method()

    def do_TRACE(self) -> None:
        self._reject_method()

    def do_GET(self) -> None:
        try:
            parsed = urlparse(self.path)
            if self.headers.get("Transfer-Encoding") is not None:
                self.send_data(400, {"error": "Transfer-Encoding header is not supported."})
                return
            if not self._host_allowed():
                self.send_data(403, {"error": "Host header rejected."})
                return
            if not self._sec_fetch_allowed(parsed.path):
                self.send_data(403, {"error": "Cross-site API request rejected."})
                return
            if not self._rate_limit_ok(parsed.path, cost=1.0):
                self.send_data(429, {"error": "Rate limit exceeded; retry shortly."}, extra_headers={"Retry-After": "10"})
                return

            if parsed.path == "/api/health":
                kb_meta = get_kb_meta()
                db_meta = get_db().meta()
                counts = db_meta.get("counts", {}) if isinstance(db_meta.get("counts"), dict) else {}
                self.send_data(
                    200,
                    {
                        "status": "ok",
                        "engine": ENGINE_NAME,
                        "version": VERSION,
                        "mode": self.cfg["mode"],
                        "kb_id": kb_meta["meta"]["kb_id"],
                        "kb_version": kb_meta["meta"]["kb_version"],
                        "kb_sha256": kb_meta["kb_sha256"],
                        "db_version": db_meta.get("db_version", "4.0.4"),
                        "spectra_count": counts.get("spectra", 0),
                        "observations_count": counts.get("band_observations", 0),
                        "max_upload_mib": max(1, self.cfg.get("max_upload_bytes", MAX_UPLOAD_BYTES) // (1024 * 1024)),
                        "provenance_contract": get_provenance_contract(),
                    },
                )
            elif parsed.path == "/api/provenance":
                self.send_data(200, get_provenance_contract())
            elif parsed.path == "/api/presets":
                db = get_db()
                enriched = []
                for pr in CURATED_PRESETS:
                    sp = db.get_spectrum(pr["spectrum_id"], include_points=True)
                    item = dict(pr)
                    if sp:
                        item["sampling_mode"] = sp["sampling_mode"]
                        item["feedstock_class"] = sp["feedstock_class"]
                        item["treatment_class"] = sp["treatment_class"]
                        item["cite_key"] = sp["cite_key"]
                        item["year"] = sp["year"]
                        item["license"] = sp["license"]
                        pre_idx = dict(sp.get("precomputed_indices") or {})
                        live_lo = compute_loi_star(sp["points"], sp["y_mode_orig"])
                        pre_idx["loi_classic"] = live_lo.get("loi_classic")
                        pre_idx["loi_star"] = live_lo.get("loi_star")
                        pre_idx["tci_classic"] = live_lo.get("tci_classic")
                        pre_idx["tci_state"] = live_lo.get("tci_state")
                        pre_idx["warning_code"] = live_lo.get("warning_code")
                        item["precomputed_indices"] = pre_idx
                    enriched.append(item)
                self.send_data(200, {"presets": enriched})
            elif parsed.path == "/api/db/summary":
                db = get_db()
                summ = db.summary()
                summ["facets"] = db.get_filter_facets()
                summ["exports"] = [
                    {
                        "filename": fname,
                        "url": "/api/db/export/" + fname,
                        "size_bytes": (DATA_EXPORT_ROOT / fname).stat().st_size if (DATA_EXPORT_ROOT / fname).is_file() else 0,
                    }
                    for fname in ALLOWED_EXPORT_FILES
                ]
                self.send_data(200, summ)
            elif parsed.path == "/api/db/spectra":
                qs = parse_qs(parsed.query)
                res = get_db().search_spectra(
                    q=qs.get("q", [""])[0] or None,
                    feedstock_class=qs.get("feedstock", [""])[0] or None,
                    plant_part=qs.get("plant_part", [""])[0] or None,
                    treatment_class=qs.get("treatment", [""])[0] or None,
                    sampling_mode=qs.get("mode", [""])[0] or None,
                    source_tier=qs.get("tier", [""])[0] or None,
                    temp_min=_parse_opt_finite_float(qs, "temp_min"),
                    temp_max=_parse_opt_finite_float(qs, "temp_max"),
                    limit=_parse_qs_int(qs, "limit", 40, lo=1, hi=200),
                    offset=_parse_qs_int(qs, "offset", 0, lo=0, hi=1_000_000),
                )
                self.send_data(200, res)
            elif parsed.path.startswith("/api/db/spectra/"):
                sid = unquote(parsed.path[len("/api/db/spectra/"):]).strip()
                if not sid or "/" in sid:
                    self.send_data(400, {"error": "Invalid spectrum_id."})
                    return
                qs = parse_qs(parsed.query)
                want_pts = qs.get("points", ["0"])[0] in ("1", "true", "yes")
                want_full = qs.get("full", ["0"])[0] in ("1", "true", "yes")
                max_pts = (
                    0
                    if (not want_pts or want_full)
                    else _parse_qs_int(qs, "max_points", 700, lo=20, hi=5000)
                )
                sp = get_db().get_spectrum(sid, include_points=want_pts)
                if sp is None:
                    self.send_data(404, {"error": "Spectrum not found."})
                    return
                if want_pts and want_full:
                    lab_pts, lab_ym, lab_note = _normalize_for_lab(
                        sp.get("points", []), sp.get("y_mode_orig", "absorbance")
                    )
                    sp["lab_y_mode"] = lab_ym
                    sp["lab_points"] = lab_pts
                    if lab_note:
                        sp["lab_note"] = lab_note
                elif want_pts and max_pts > 0 and len(sp.get("points", [])) > max_pts:
                    sp["points"] = downsample_preserve_peaks(sp["points"], max_pts=max_pts)
                self.send_data(200, sp)
            elif parsed.path == "/api/db/observations":
                qs = parse_qs(parsed.query)
                res = get_db().search_observations(
                    q=qs.get("q", [""])[0] or None,
                    canonical_band_id=qs.get("band_id", [""])[0] or None,
                    wn_min=_parse_opt_finite_float(qs, "wn_min"),
                    wn_max=_parse_opt_finite_float(qs, "wn_max"),
                    feedstock_class=qs.get("feedstock", [""])[0] or None,
                    treatment_class=qs.get("treatment", [""])[0] or None,
                    sampling_mode=qs.get("mode", [""])[0] or None,
                    limit=_parse_qs_int(qs, "limit", 50, lo=1, hi=250),
                    offset=_parse_qs_int(qs, "offset", 0, lo=0, hi=1_000_000),
                )
                self.send_data(200, res)
            elif parsed.path == "/api/db/bands":
                bands = get_db().get_band_summary()
                self.send_data(200, {"total": len(bands), "items": bands})
            elif parsed.path == "/api/db/misassignments":
                qs = parse_qs(parsed.query)
                res = get_db().get_misassignments(
                    q=qs.get("q", [""])[0] or None,
                    limit=_parse_qs_int(qs, "limit", 120, lo=1, hi=250),
                    offset=_parse_qs_int(qs, "offset", 0, lo=0, hi=1_000_000),
                )
                self.send_data(200, res)
            elif parsed.path == "/api/db/simplex-cloud":
                cloud = get_db().get_simplex_cloud()
                cache = "public, max-age=300" if self.cfg["mode"] == "public" else "no-store"
                self.send_data(200, {"count": len(cloud), "items": cloud}, cache_control=cache)
            elif parsed.path.startswith("/api/db/export/"):
                fname = unquote(parsed.path[len("/api/db/export/"):]).strip()
                if fname not in ALLOWED_EXPORT_FILES or "/" in fname or "\\" in fname:
                    self.send_data(404, {"error": "Requested export dataset is not available."})
                    return
                fpath = (DATA_EXPORT_ROOT / fname).resolve()
                if not fpath.is_relative_to(DATA_EXPORT_ROOT) or not fpath.is_file():
                    self.send_data(404, {"error": "Export file missing on server."})
                    return
                self.send_data(
                    200,
                    fpath.read_bytes(),
                    content_type=ALLOWED_EXPORT_FILES[fname],
                    cache_control="public, max-age=300" if self.cfg["mode"] == "public" else "no-store",
                    extra_headers={"Content-Disposition": 'attachment; filename="%s"' % fname},
                )
            elif parsed.path == "/api/kb/meta":
                self.send_data(200, get_kb_meta())
            elif parsed.path == "/api/kb/catalog":
                qs = parse_qs(parsed.query)
                wn_val: Optional[float] = None
                if "wn" in qs and qs["wn"][0].strip():
                    try:
                        wn_val = float(qs["wn"][0].strip())
                    except ValueError as exc:
                        raise ValueError("Invalid wavenumber filter parameter.") from exc
                    if not (400.0 <= wn_val <= 4000.0):
                        raise ValueError("Wavenumber filter must be between 400 and 4000 cm-1.")
                tol_val = DEFAULT_KB_TOLERANCE_CM1
                if "tol" in qs and qs["tol"][0].strip():
                    try:
                        tol_val = float(qs["tol"][0].strip())
                    except ValueError as exc:
                        raise ValueError("Invalid tolerance parameter.") from exc
                    if not (1.0 <= tol_val <= 40.0):
                        raise ValueError("Tolerance must be between 1 and 40 cm-1.")
                catalog = get_kb_catalog(
                    query=qs.get("q", [""])[0] or None,
                    profile=qs.get("profile", [""])[0] or None,
                    constituent=qs.get("constituent", [""])[0] or None,
                    wn=wn_val,
                    tolerance_cm1=tol_val,
                )
                self.send_data(200, catalog)
            elif parsed.path == "/api/sources":
                allowed = self.cfg["allowed_source_ids"]
                items = [
                    {
                        "id": s["id"],
                        "label": s["label"],
                        "label_tr": s.get("label_tr", s["label"]),
                        "short_name": s.get("short_name", s["label"]),
                        "short_name_tr": s.get("short_name_tr", s.get("short_name", s["label"])),
                        "subtitle": s.get("subtitle", ""),
                        "subtitle_tr": s.get("subtitle_tr", s.get("subtitle", "")),
                        "doi": s.get("doi"),
                        "license": s.get("license"),
                        "series_count": len(s["series"]),
                        "point_count": sum(x["expected_rows"] for x in s["series"]),
                    }
                    for s in manifest(allowed)
                ]
                self.send_data(200, items)
            elif parsed.path == "/api/source":
                source_id = parse_qs(parsed.query).get("id", [""])[0]
                src = source_by_id(source_id, self.cfg["allowed_source_ids"])
                self.send_data(200, load_source(src))
            else:
                relative = "index.html" if parsed.path == "/" else parsed.path.lstrip("/")
                static_root = (APP_ROOT / "static").resolve()
                path = (static_root / relative).resolve()
                if not path.is_relative_to(static_root) or not path.is_file():
                    self.send_data(404, {"error": "File not found."})
                    return
                mime = mimetypes.guess_type(str(path))[0] or "application/octet-stream"
                if mime.startswith("text/") or mime in ("application/javascript", "image/svg+xml"):
                    mime += "; charset=utf-8"
                cache = "public, max-age=300" if (self.cfg["mode"] == "public" and relative != "index.html") else "no-store"
                self.send_data(200, path.read_bytes(), content_type=mime, cache_control=cache)
        except (ValueError, KeyError, TypeError, OverflowError, IndexError) as exc:
            self.send_data(400, {"error": str(exc)})
        except sqlite3.Error:
            self.send_data(400, {"error": "Invalid database query syntax or parameters."})
        except OSError:
            self.send_data(400, {"error": "Could not read requested resource."})
        except Exception as exc:
            if self.cfg["mode"] != "public":
                print("GET unhandled error: %s: %s" % (type(exc).__name__, exc), file=sys.stderr, flush=True)
            self.send_data(500, {"error": "Internal server error."})

    def do_POST(self) -> None:
        self._head_only = False
        try:
            parsed = urlparse(self.path)
            if self.headers.get("Transfer-Encoding") is not None:
                self.send_data(400, {"error": "Transfer-Encoding header is not supported."})
                return
            if not self._host_allowed():
                self.send_data(403, {"error": "Host header rejected."})
                return
            if not self._origin_allowed() or not self._sec_fetch_allowed(parsed.path):
                self.send_data(403, {"error": "Cross-origin request rejected."})
                return
            if not self._rate_limit_ok(parsed.path, cost=2.0):
                self.send_data(429, {"error": "Rate limit exceeded; retry shortly."}, extra_headers={"Retry-After": "10"})
                return

            cl_headers = self.headers.get_all("Content-Length") or []
            if len(cl_headers) > 1:
                self.send_data(400, {"error": "Multiple Content-Length headers are not allowed."})
                return
            try:
                length = int(cl_headers[0] if cl_headers else "0")
            except ValueError:
                raise ValueError("Invalid Content-Length header.")
            max_raw = self.cfg.get("max_upload_bytes", MAX_UPLOAD_BYTES)
            # Base64 JSON envelope expands raw bytes by ~4/3 on quick upload endpoints
            max_body = (
                (int(max_raw * 1.4) + 65536)
                if parsed.path in ("/api/quick-interpret", "/api/quick-parse")
                else max_raw
            )
            if not (0 < length <= max_body):
                raise ValueError("The request is empty or exceeds the upload size limit.")
            content = self.rfile.read(length)

            if parsed.path == "/api/quick-parse":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                y_mode_ovr = _parse_opt_str(payload.get("y_mode"), "y_mode", "auto") or "auto"
                if payload.get("content_base64"):
                    if not isinstance(payload["content_base64"], str):
                        raise ValueError("Field 'content_base64' must be a base64 string.")
                    try:
                        raw_bytes = base64.b64decode(payload["content_base64"], validate=True)
                    except Exception as exc:
                        raise ValueError("Invalid base64 file content.") from exc
                    fname = _parse_opt_str(payload.get("filename"), "filename", "upload.csv") or "upload.csv"
                    spectrum_dict = auto_parse_spectrum_bytes(
                        raw_bytes, fname, y_mode_override=y_mode_ovr, max_bytes=max_raw
                    )
                elif payload.get("text"):
                    if not isinstance(payload["text"], str):
                        raise ValueError("Field 'text' must be a string.")
                    raw_bytes = payload["text"].encode("utf-8")
                    fname = _parse_opt_str(payload.get("filename"), "filename", "pasted.csv") or "pasted.csv"
                    spectrum_dict = auto_parse_spectrum_bytes(
                        raw_bytes, fname, y_mode_override=y_mode_ovr, max_bytes=max_raw
                    )
                else:
                    raise ValueError("Provide content_base64 or text for /api/quick-parse.")
                lab_pts, lab_ym, lab_note = _normalize_for_lab(
                    spectrum_dict["points"], spectrum_dict.get("y_mode", "absorbance")
                )
                notes = [str(n) for n in (spectrum_dict.get("notes") or [])]
                if lab_note:
                    notes.append(lab_note)
                self.send_data(
                    200,
                    {
                        "id": spectrum_dict.get("id") or "upload",
                        "label": spectrum_dict.get("label") or fname,
                        "filename": spectrum_dict.get("filename") or fname,
                        "format": spectrum_dict.get("format", "unknown"),
                        "y_mode": lab_ym,
                        "y_mode_orig": spectrum_dict.get("y_mode_orig") or spectrum_dict.get("y_mode", "absorbance"),
                        "points": lab_pts,
                        "n_points": len(lab_pts),
                        "point_sha256": spectrum_dict.get("point_sha256"),
                        "notes": notes,
                    },
                )

            elif parsed.path == "/api/quick-interpret":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                db = get_db()
                y_mode_ovr = _parse_opt_str(payload.get("y_mode"), "y_mode", "auto") or "auto"
                if payload.get("spectrum_id"):
                    sid_raw = _parse_opt_str(payload.get("spectrum_id"), "spectrum_id") or ""
                    sp = db.get_spectrum(sid_raw.strip(), include_points=True)
                    if sp is None:
                        raise ValueError("Requested spectrum_id was not found in EZFTIR DB.")
                    spectrum_dict = {
                        "id": sp["spectrum_id"],
                        "spectrum_id": sp["spectrum_id"],
                        "label": sp["sample_label"],
                        "filename": sp["original_filename"],
                        "format": "database_spectrum",
                        "sampling_mode": sp["sampling_mode"],
                        "y_mode": sp["y_mode_orig"],
                        "y_mode_orig": sp["y_mode_orig"],
                        "points": sp["points"],
                        "point_sha256": sp["point_sha256"],
                        "notes": [sp["notes"]] if sp.get("notes") else [],
                    }
                elif payload.get("content_base64"):
                    if not isinstance(payload["content_base64"], str):
                        raise ValueError("Field 'content_base64' must be a base64 string.")
                    try:
                        raw_bytes = base64.b64decode(payload["content_base64"], validate=True)
                    except Exception as exc:
                        raise ValueError("Invalid base64 file content.") from exc
                    fname = _parse_opt_str(payload.get("filename"), "filename", "upload.csv") or "upload.csv"
                    spectrum_dict = auto_parse_spectrum_bytes(
                        raw_bytes, fname, y_mode_override=y_mode_ovr, max_bytes=max_raw
                    )
                elif payload.get("text"):
                    if not isinstance(payload["text"], str):
                        raise ValueError("Field 'text' must be a string.")
                    raw_bytes = payload["text"].encode("utf-8")
                    fname = _parse_opt_str(payload.get("filename"), "filename", "pasted.csv") or "pasted.csv"
                    spectrum_dict = auto_parse_spectrum_bytes(
                        raw_bytes, fname, y_mode_override=y_mode_ovr, max_bytes=max_raw
                    )
                elif "points" in payload and payload["points"] is not None:
                    pts_clean = _validate_points_list(payload["points"], min_pts=20, max_pts=MAX_POINTS)
                    ym = y_mode_ovr if y_mode_ovr != "auto" else "absorbance"
                    spectrum_dict = {
                        "id": "quick_points",
                        "label": _parse_opt_str(payload.get("label"), "label", "Custom Spectrum") or "Custom Spectrum",
                        "filename": _parse_opt_str(payload.get("filename"), "filename", "") or "",
                        "format": "json_points",
                        "y_mode": ym,
                        "y_mode_orig": ym,
                        "points": pts_clean,
                        "notes": [],
                    }
                else:
                    raise ValueError("Provide spectrum_id, content_base64, text, or points.")

                sm_val = _parse_opt_str(payload.get("sampling_mode"), "sampling_mode", "auto") or "auto"
                kb_val = _parse_opt_str(payload.get("kb_profile"), "kb_profile", "auto") or "auto"
                top_k_val = _parse_payload_int(payload.get("top_k"), "top_k", 5, 1, 20)
                inc_kk = payload.get("include_fresnel_kk", True)
                if not isinstance(inc_kk, bool):
                    raise ValueError("Field 'include_fresnel_kk' must be a boolean.")
                theta_val = _parse_payload_float(payload.get("theta_deg"), "theta_deg", 45.0, 15.0, 85.0)
                n_inf_val = _parse_payload_float(payload.get("n_inf"), "n_inf", 1.50, 1.0, 3.5)
                dtheta_val = _parse_payload_float(payload.get("delta_theta_deg"), "delta_theta_deg", 0.0, 0.0, 30.0)
                crystal_val = _parse_opt_str(payload.get("crystal"), "crystal", None)
                if crystal_val is not None:
                    c_low = crystal_val.strip().lower()
                    if c_low not in ("diamond", "znse", "ge", "atr-diamond", "atr-znse", "atr-ge"):
                        raise ValueError("Field 'crystal' must be one of Diamond, ZnSe, or Ge.")
                res = run_quick_interpret(
                    db,
                    spectrum_dict=spectrum_dict,
                    sampling_mode=sm_val,
                    kb_profile=kb_val,
                    include_fresnel_kk=inc_kk,
                    top_k=top_k_val,
                    theta_deg=theta_val,
                    n_inf=n_inf_val,
                    delta_theta_deg=dtheta_val,
                    crystal_override=crystal_val,
                )
                self.send_data(200, res)

            elif parsed.path == "/api/db/match":
                payload = decode_json_request(content)
                if not isinstance(payload, dict) or "points" not in payload:
                    raise ValueError("Expected JSON object with 'points' list.")
                pts_clean = _validate_points_list(payload["points"], min_pts=20, max_pts=MAX_POINTS)
                res = get_db().match_spectrum(
                    pts_clean,
                    y_mode=_parse_opt_str(payload.get("y_mode"), "y_mode", "absorbance") or "absorbance",
                    query_sampling_mode=_parse_opt_str(payload.get("sampling_mode"), "sampling_mode", "unspecified") or "unspecified",
                    top_k=_parse_payload_int(payload.get("top_k"), "top_k", 5, 1, 20),
                    max_per_source=_parse_payload_int(payload.get("max_per_source"), "max_per_source", 1, 1, 20),
                )
                self.send_data(200, res)

            elif parsed.path == "/api/audit-table":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("Expected JSON object with 'table_text'.")
                table_text = _parse_opt_str(payload.get("table_text"), "table_text", "") or ""
                if len(table_text) > 512_000:
                    raise ValueError("Table text exceeds the 512 KB safety limit.")
                feedstock_hint = _parse_opt_str(payload.get("feedstock_hint"), "feedstock_hint", None)
                sampling_mode = _parse_opt_str(payload.get("sampling_mode"), "sampling_mode", None)
                res = audit_ftir_peak_table(
                    table_text,
                    feedstock_hint=feedstock_hint,
                    sampling_mode=sampling_mode,
                )
                self.send_data(200, res)

            elif parsed.path == "/api/import":
                qs = parse_qs(parsed.query)
                filename = qs.get("name", ["upload.csv"])[0]
                delimiter_choice = qs.get("delimiter", ["auto"])[0]
                digest = hashlib.sha256(content).hexdigest()
                known = next(
                    (s for s in manifest(self.cfg["allowed_source_ids"]) if s["sha256"] == digest),
                    None,
                )
                if known and delimiter_choice == "auto":
                    self.send_data(200, {"kind": "source", "source": load_source(known, content)})
                    return
                workbook = read_workbook(content, filename, delimiter_choice=delimiter_choice)
                token = uuid.uuid4().hex
                _store_workbook(token, workbook)
                self.send_data(
                    200,
                    {
                        "kind": "mapping",
                        "workbook_id": token,
                        "filename": workbook["filename"],
                        "delimiter": workbook["delimiter"],
                        "sheets": preview(workbook),
                    },
                )

            elif parsed.path == "/api/map/describe":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                workbook = _get_workbook(payload.get("workbook_id"))
                if workbook is None:
                    raise ValueError("The file is no longer available in memory; upload it again.")
                summary = describe_mapping(workbook, payload.get("mapping"))
                self.send_data(200, summary)

            elif parsed.path == "/api/map":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                workbook = _get_workbook(payload.get("workbook_id"))
                if workbook is None:
                    raise ValueError("The file is no longer available in memory; upload it again.")
                spectrum = extract_spectrum(workbook, payload.get("mapping"))
                self.send_data(
                    200,
                    {"id": "upload", "label": workbook["filename"], "series": [spectrum]},
                )

            elif parsed.path == "/api/analyze":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                result = analyze(
                    payload["series"],
                    target_y_mode=payload.get("target_y_mode", "source"),
                    baseline_method=payload.get("baseline_method", "none"),
                    asls_lambda=payload.get("asls_lambda", DEFAULT_ASLS_LAMBDA),
                    asls_p=payload.get("asls_p", 0.01),
                    asls_max_iter=payload.get("asls_max_iter", 15),
                    window=payload.get("window", 1),
                    poly_order=payload.get("poly_order", 2),
                    peak_min_prominence=payload.get("peak_min_prominence"),
                    peak_min_distance_cm1=payload.get("peak_min_distance_cm1", 10.0),
                    peak_max_count=payload.get("peak_max_count", 25),
                    band_window=payload.get("band_window"),
                    kb_enabled=payload.get("kb_enabled", True),
                    kb_profile=payload.get("kb_profile", DEFAULT_KB_PROFILE),
                    kb_tolerance_cm1=payload.get("kb_tolerance_cm1", DEFAULT_KB_TOLERANCE_CM1),
                    sampling_mode_hint=payload.get("sampling_mode_hint", "unspecified"),
                    detect_d2_shoulders=payload.get("detect_d2_shoulders", False),
                    resolve_tied_plateaus=payload.get("resolve_tied_plateaus", False),
                )
                result["created_at_utc"] = datetime.now(timezone.utc).isoformat()
                self.send_data(200, result)

            elif parsed.path == "/api/kb/bibtex":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                export_all = bool(payload.get("all", False))
                if "all" in payload and type(payload["all"]) is not bool:
                    raise ValueError("Field 'all' must be a boolean.")
                bib = export_bibtex(
                    source_ids=None if export_all else payload.get("source_ids"),
                    export_all=export_all,
                )
                self.send_data(200, bib)

            elif parsed.path == "/api/project/export":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                project = make_project(payload["series_list"], payload.get("settings", {}))
                reopen_body = json.dumps(
                    {"project": project},
                    ensure_ascii=False,
                    allow_nan=False,
                    separators=(",", ":"),
                ).encode("utf-8")
                if len(reopen_body) > max_raw:
                    limit_mib = max(1, max_raw // (1024 * 1024))
                    raise ValueError(
                        "The project exceeds the %d MiB reopen limit; reduce selected points or metadata."
                        % limit_mib
                    )
                self.send_data(200, project)

            elif parsed.path == "/api/project/validate":
                payload = decode_json_request(content)
                if not isinstance(payload, dict):
                    raise ValueError("The request must be a JSON object.")
                validated = validate_project(payload["project"])
                self.send_data(200, validated)

            else:
                self.send_data(404, {"error": "Endpoint not found."})

        except RecursionError:
            self.send_data(
                400,
                {"error": "The request data is nested too deeply to process; reduce its nesting."},
            )
        except (ValueError, KeyError, TypeError, OverflowError, IndexError) as exc:
            self.send_data(400, {"error": str(exc)})
        except sqlite3.Error:
            self.send_data(400, {"error": "Invalid database query syntax or parameters."})
        except OSError:
            self.send_data(400, {"error": "I/O error while handling request."})
        except Exception as exc:
            if self.cfg["mode"] != "public":
                print("POST unhandled error: %s: %s" % (type(exc).__name__, exc), file=sys.stderr, flush=True)
            self.send_data(500, {"error": "Internal server error."})

    def log_error(self, fmt: str, *args: Any) -> None:
        # Privacy guard: never print raw malformed request lines/tokens to stdout/stderr in public mode.
        if self.cfg["mode"] == "public":
            code = args[0] if args and isinstance(args[0], int) else "ERR"
            print("HTTP_ERROR %s" % code, flush=True)
            return
        super().log_error(fmt, *args)

    def log_message(self, fmt: str, *args: Any) -> None:
        # Privacy guard: never log query strings, filenames, file contents, or client IP in public mode.
        path_only = urlparse(getattr(self, "path", "") or "").path or "/"
        method = getattr(self, "command", "-") or "-"
        status = args[1] if len(args) >= 2 else "-"
        if self.cfg["mode"] == "public":
            status_safe = str(status) if str(status).isdigit() else "-"
            print("%s %s %s" % (method, path_only, status_safe), flush=True)
        else:
            print("%s %s %s %s" % (self.address_string(), method, path_only, status), flush=True)


def create_server(
    port: int = 8766,
    bind: Optional[str] = None,
    public_mode: bool = False,
) -> EZFTIRServer:
    raw_origins = os.environ.get("FTIR_PUBLIC_ORIGIN", "")
    is_public = bool(raw_origins.strip()) or bool(public_mode)
    resolved_bind = (
        bind
        if bind is not None
        else (os.environ.get("FTIR_BIND") or ("0.0.0.0" if is_public else "127.0.0.1"))
    )
    cfg = server_config(port, public_mode=public_mode, bind_host=resolved_bind)
    if cfg["mode"] == "public" and not cfg["public_origins"] and not cfg["allow_loopback_in_public"]:
        raise ValueError(
            "Refusing to start public mode on non-loopback address %r without FTIR_PUBLIC_ORIGIN configured."
            % resolved_bind
        )
    return EZFTIRServer((resolved_bind, port), Handler, cfg)


def main() -> None:
    parser = argparse.ArgumentParser(description="EZFTIR v0.5.1 — Physics-Aware Biomass FTIR Server")
    default_port = int(os.environ.get("PORT", "8766"))
    parser.add_argument("--port", type=int, default=default_port)
    parser.add_argument("--host", type=str, default=None, help="Bind address (default 127.0.0.1 local, 0.0.0.0 public)")
    parser.add_argument("--public", action="store_true", help="Enable hardened public mode (8 MiB limit, rate limit, privacy logs)")
    args = parser.parse_args()
    srv = create_server(port=args.port, bind=args.host, public_mode=args.public)
    host, actual_port = srv.server_address[:2]
    # Pre-warm DB fingerprint & simplex caches so first user request is instant
    try:
        db = get_db()
        db._load_fp_cache()
        db.get_simplex_cloud()
    except Exception:
        pass
    print(
        "%s %s (%s): http://%s:%d" % (ENGINE_NAME, VERSION, srv.ftir_config["mode"], host, actual_port),
        flush=True,
    )
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
