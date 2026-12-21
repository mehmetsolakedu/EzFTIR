"""Verified active-SCIE Biomass FTIR Reading Database engine (zero external dependencies).

Provides:
- Canonical loading, SHA-256 provenance, and strict referential-integrity validation
  of `ftir_app/data/biomass_ftir_kb.json` (synchronized with `biomass_ftir_db.sqlite` v4.0.4:
  strictly lignocellulosic biomass — 103 canonical bands, 21 profiles, 6 artifact guards,
  11 dual-convention ATR-guarded indices, 12 corroboration diagnostics, and published SCIE
  misassignment audit).
- Deterministic multi-candidate matching for detected 0th-order peaks and opt-in
  2nd-derivative shoulders (never forced single-band chemical identification).
- Artifact quarantine (CO2 2350/668, diamond ATR 2-phonon, negative background,
  low-wavenumber IRE/MCT cutoff, sharp H2O vapor lines).
- Dual-convention (local chord height + chord-integrated area) Beer-Lambert and
  ATR penetration-depth (wn_den / wn_num) guarded biomass spectral indices; returns
  explicit null + warning in transmittance (%T / 0-1 T) scales.
- Deterministic BibTeX (.bib) export scoped strictly to active matched references
  or the complete catalog.
"""
import bisect
import hashlib
import json
import math
import re
import threading
import unicodedata
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .physics import detect_carbonate_interference_asc

KB_PATH = Path(__file__).resolve().parent / "data" / "biomass_ftir_kb.json"

VALID_SAMPLING_MODES = (
    "unspecified",
    "kbr_transmission",
    "atr_diamond_uncorrected",
    "atr_znse_ge_uncorrected",
    "atr_corrected",
    "drifts",
)
VALID_INDEX_TRANSFORMS = ("ratio", "log10_ratio", "area_only_ratio")
DEFAULT_KB_PROFILE = "raw_lignocellulosic_general"
DEFAULT_KB_TOLERANCE_CM1 = 12.0
MIN_KB_TOLERANCE_CM1 = 1.0
MAX_KB_TOLERANCE_CM1 = 40.0

DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")
PAGE_RANGE_RE = re.compile(r"^(\d+)-(\d+)$")

_KB_CACHE: Optional[Dict[str, Any]] = None
_KB_HASH_CACHE: Optional[Tuple[str, str]] = None
_KB_STATS_CACHE: Optional[Dict[str, Any]] = None
_KB_LOCK = threading.Lock()


def _finite(value: Any) -> bool:
    return type(value) in (int, float) and math.isfinite(value)


def canonical_kb_sha256(kb: Dict[str, Any]) -> str:
    """Deterministic SHA-256 over canonical sorted-key UTF-8 JSON."""
    payload = json.dumps(kb, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def load_kb(force_reload: bool = False) -> Tuple[Dict[str, Any], str, str]:
    """Return (kb_dict, canonical_kb_sha256, raw_file_sha256)."""
    global _KB_CACHE, _KB_HASH_CACHE, _KB_STATS_CACHE
    if not force_reload and _KB_CACHE is not None and _KB_HASH_CACHE is not None:
        return _KB_CACHE, _KB_HASH_CACHE[0], _KB_HASH_CACHE[1]
    with _KB_LOCK:
        if not force_reload and _KB_CACHE is not None and _KB_HASH_CACHE is not None:
            return _KB_CACHE, _KB_HASH_CACHE[0], _KB_HASH_CACHE[1]
        raw_bytes = KB_PATH.read_bytes()
        file_sha = hashlib.sha256(raw_bytes).hexdigest()
        kb = json.loads(raw_bytes.decode("utf-8"))
        stats = validate_kb(kb)
        canon_sha = canonical_kb_sha256(kb)
        _KB_CACHE = kb
        _KB_HASH_CACHE = (canon_sha, file_sha)
        _KB_STATS_CACHE = stats
        return kb, canon_sha, file_sha


def valid_kb_profiles() -> Tuple[str, ...]:
    kb, _, _ = load_kb()
    return tuple(p["id"] for p in kb["profiles"])


def validate_kb(kb: Dict[str, Any]) -> Dict[str, Any]:
    """Strictly validate schema, active-SCIE policy, bilingual text, and zero-orphan citations."""
    required_top = {"meta", "profiles", "artifacts", "bands", "indices", "corroboration_rules", "sources"}
    if not isinstance(kb, dict) or not required_top.issubset(kb.keys()):
        raise ValueError("Biomass FTIR KB is missing required top-level sections.")

    meta = kb["meta"]
    for key in ("kb_id", "kb_version", "domain", "editorial_policy_en", "editorial_policy_tr"):
        if not isinstance(meta.get(key), str) or not meta[key].strip():
            raise ValueError("KB meta.%s must be a non-empty string." % key)
    if meta["domain"] != "biomass_ftir_only":
        raise ValueError("KB domain must be strictly 'biomass_ftir_only'.")
    sm_list = meta.get("sampling_modes")
    if not isinstance(sm_list, list) or {m.get("id") for m in sm_list if isinstance(m, dict)} != set(VALID_SAMPLING_MODES):
        raise ValueError("KB meta.sampling_modes must match VALID_SAMPLING_MODES exactly.")

    # 1. Validate sources (strictly SCIE_active, valid DOI, unique ID & cite_key)
    sources = kb["sources"]
    if not isinstance(sources, list) or not sources:
        raise ValueError("KB sources list cannot be empty.")
    source_ids: Set[str] = set()
    cite_keys: Set[str] = set()
    ft_pdf_count = 0
    ft_pmc_count = 0
    mc_count = 0
    exclusion_source_count = 0
    journals_seen: Set[str] = set()
    for s in sources:
        sid = s.get("id")
        ckey = s.get("cite_key")
        if not isinstance(sid, str) or not sid or sid in source_ids:
            raise ValueError("Duplicate or invalid source id: %r" % (sid,))
        if not isinstance(ckey, str) or not ckey or ckey in cite_keys:
            raise ValueError("Duplicate or invalid cite_key: %r" % (ckey,))
        if s.get("indexing_status") != "SCIE_active":
            raise ValueError("Non-SCIE source rejected from normative core: %s" % sid)
        tier = s.get("verification_tier")
        if tier == "full_text_verified":
            ft_pdf_count += 1
        elif tier == "full_text_pmc_xml_table":
            ft_pmc_count += 1
        elif tier == "metadata_cross_cited":
            mc_count += 1
        else:
            raise ValueError("Invalid verification_tier on %s: %r" % (sid, tier))
        doi = s.get("doi")
        if not isinstance(doi, str) or not DOI_RE.fullmatch(doi):
            raise ValueError("Invalid or missing DOI on source %s: %r" % (sid, doi))
        if not isinstance(s.get("authors"), list) or not s["authors"]:
            raise ValueError("Missing authors on source %s." % sid)
        if type(s.get("year")) is not int or not (1950 <= s["year"] <= 2030):
            raise ValueError("Invalid publication year on source %s." % sid)
        for text_key in ("title", "journal", "short_authors", "verified_scope_en", "verified_scope_tr"):
            if not isinstance(s.get(text_key), str) or not s[text_key].strip():
                raise ValueError("Source %s missing non-empty %s." % (sid, text_key))
        journals_seen.add(s["journal"].strip())
        if s.get("curator_exclusions"):
            exclusion_source_count += 1
        source_ids.add(sid)
        cite_keys.add(ckey)

    cited_sources: Set[str] = set()

    def _check_citations(owner: str, sids: Any) -> None:
        if not isinstance(sids, list) or not sids:
            raise ValueError("%s must cite at least one verified SCIE source." % owner)
        for sid in sids:
            if sid not in source_ids:
                raise ValueError("Dangling citation %r in %s." % (sid, owner))
            cited_sources.add(sid)

    # 2. Validate profiles
    profile_ids: Set[str] = set()
    for p in kb["profiles"]:
        pid = p.get("id")
        if not isinstance(pid, str) or not pid or pid in profile_ids:
            raise ValueError("Duplicate or invalid profile id: %r" % (pid,))
        for k in ("name_en", "name_tr", "description_en", "description_tr"):
            if not isinstance(p.get(k), str) or not p[k].strip():
                raise ValueError("Profile %s missing %s." % (pid, k))
        _check_citations("profile:" + pid, p.get("primary_source_ids"))
        profile_ids.add(pid)

    # 3. Validate artifacts
    artifact_ids: Set[str] = set()
    for a in kb["artifacts"]:
        aid = a.get("id")
        if not isinstance(aid, str) or not aid or aid in artifact_ids:
            raise ValueError("Duplicate or invalid artifact id: %r" % (aid,))
        if a.get("severity") not in ("high", "medium", "low"):
            raise ValueError("Artifact %s has invalid severity." % aid)
        if type(a.get("quarantine_matches")) is not bool:
            raise ValueError("Artifact %s quarantine_matches must be boolean." % aid)
        wins = a.get("windows_cm1")
        if not isinstance(wins, list) or not wins:
            raise ValueError("Artifact %s missing windows_cm1." % aid)
        for w in wins:
            if not isinstance(w, list) or len(w) != 2 or not (_finite(w[0]) and _finite(w[1])) or not (400.0 <= w[0] < w[1] <= 4000.0):
                raise ValueError("Artifact %s has invalid window %r." % (aid, w))
        for k in ("name_en", "name_tr", "explanation_en", "explanation_tr", "remediation_en", "remediation_tr"):
            if not isinstance(a.get(k), str) or not a[k].strip():
                raise ValueError("Artifact %s missing %s." % (aid, k))
        _check_citations("artifact:" + aid, a.get("source_ids"))
        artifact_ids.add(aid)

    # 4. Validate bands
    band_ids: Set[str] = set()
    for b in kb["bands"]:
        bid = b.get("id")
        if not isinstance(bid, str) or not bid or bid in band_ids:
            raise ValueError("Duplicate or invalid band id: %r" % (bid,))
        lo, hi, center = b.get("wn_min"), b.get("wn_max"), b.get("wn_center")
        if not (_finite(lo) and _finite(hi) and _finite(center)) or not (400.0 <= lo < hi <= 4000.0):
            raise ValueError("Invalid wavenumber bounds on band %s." % bid)
        if not (lo <= center <= hi):
            raise ValueError("Band %s wn_center %.2f outside [%.2f, %.2f]." % (bid, center, lo, hi))
        for k in ("constituent", "name_en", "name_tr", "assignment_en", "assignment_tr"):
            if not isinstance(b.get(k), str) or not b[k].strip():
                raise ValueError("Band %s missing %s." % (bid, k))
        profs = b.get("profiles")
        if not isinstance(profs, list) or not profs or any(pr not in profile_ids for pr in profs):
            raise ValueError("Band %s has invalid profiles list." % bid)
        _check_citations("band:" + bid, b.get("source_ids"))
        band_ids.add(bid)

    def _validate_ratio_spec(owner: str, spec: Dict[str, Any]) -> None:
        tr = spec.get("transform", "ratio")
        if tr not in VALID_INDEX_TRANSFORMS:
            raise ValueError("%s has invalid transform %r." % (owner, tr))
        for ck in ("num_center_cm1", "den_center_cm1"):
            cv = spec.get(ck)
            if not _finite(cv) or not (400.0 <= float(cv) <= 4000.0):
                raise ValueError("%s has invalid %s." % (owner, ck))
        for w_key, b_key in (("num_window_cm1", "num_base_cm1"), ("den_window_cm1", "den_base_cm1")):
            w = spec.get(w_key)
            b = spec.get(b_key)
            if not isinstance(w, list) or len(w) != 2 or not (_finite(w[0]) and _finite(w[1])) or w[0] >= w[1]:
                raise ValueError("%s has invalid %s." % (owner, w_key))
            if not isinstance(b, list) or len(b) != 2 or not (_finite(b[0]) and _finite(b[1])) or b[0] >= b[1]:
                raise ValueError("%s has invalid %s." % (owner, b_key))
            if not (400.0 <= b[0] <= w[0] < w[1] <= b[1] <= 4000.0):
                raise ValueError("%s window %s must lie inside baseline %s within [400, 4000]." % (owner, w_key, b_key))

    # 5. Validate indices
    index_ids: Set[str] = set()
    for idx in kb["indices"]:
        iid = idx.get("id")
        if not isinstance(iid, str) or not iid or iid in index_ids:
            raise ValueError("Duplicate or invalid index id: %r" % (iid,))
        for k in ("code", "name_en", "name_tr", "formula_display", "method_caveat_en", "method_caveat_tr"):
            if not isinstance(idx.get(k), str) or not idx[k].strip():
                raise ValueError("Index %s missing %s." % (iid, k))
        _validate_ratio_spec("Index " + iid, idx)
        if "companion" in idx:
            comp = idx["companion"]
            if not isinstance(comp, dict) or not isinstance(comp.get("label"), str) or not comp["label"].strip():
                raise ValueError("Index %s has invalid companion object." % iid)
            _validate_ratio_spec("Index " + iid + " companion", comp)
        profs = idx.get("profiles")
        if not isinstance(profs, list) or not profs or any(pr not in profile_ids for pr in profs):
            raise ValueError("Index %s has invalid profiles list." % iid)
        _check_citations("index:" + iid, idx.get("source_ids"))
        index_ids.add(iid)

    for p in kb["profiles"]:
        for iid in p.get("applicable_index_ids", []):
            if iid not in index_ids:
                raise ValueError("Profile %s references unknown index %r." % (p["id"], iid))

    # 6. Validate corroboration rules
    corr_ids: Set[str] = set()
    for c in kb["corroboration_rules"]:
        cid = c.get("id")
        if not isinstance(cid, str) or not cid or cid in corr_ids:
            raise ValueError("Duplicate or invalid corroboration id: %r" % (cid,))
        for k in ("name_en", "name_tr", "corroborated_en", "corroborated_tr", "partial_en", "partial_tr"):
            if not isinstance(c.get(k), str) or not c[k].strip():
                raise ValueError("Corroboration %s missing %s." % (cid, k))
        bids = c.get("band_ids")
        if not isinstance(bids, list) or not bids or any(bid not in band_ids for bid in bids):
            raise ValueError("Corroboration %s references unknown band_id." % cid)
        req_min = c.get("required_min")
        if type(req_min) is not int or not (1 <= req_min <= len(bids)):
            raise ValueError("Corroboration %s has invalid required_min." % cid)
        twns = c.get("target_wns_cm1")
        if not isinstance(twns, list) or len(twns) != len(bids) or any(not _finite(v) or not (400.0 <= float(v) <= 4000.0) for v in twns):
            raise ValueError("Corroboration %s has invalid target_wns_cm1." % cid)
        twins = c.get("target_windows_cm1")
        if not isinstance(twins, list) or len(twins) != len(bids):
            raise ValueError("Corroboration %s missing target_windows_cm1 matching band_ids." % cid)
        for tw in twins:
            if not isinstance(tw, list) or len(tw) != 2 or not (_finite(tw[0]) and _finite(tw[1])) or not (400.0 <= tw[0] < tw[1] <= 4000.0):
                raise ValueError("Corroboration %s has invalid target window %r." % (cid, tw))
        _check_citations("corroboration:" + cid, c.get("source_ids"))
        corr_ids.add(cid)

    # 6b. Validate optional misassignment_audit records (v2.0.0+)
    audit_list = kb.get("misassignment_audit", [])
    if not isinstance(audit_list, list):
        raise ValueError("KB misassignment_audit must be a list.")
    audit_ids: Set[str] = set()
    for aud in audit_list:
        aid = aud.get("audit_id")
        if not isinstance(aid, str) or not aid or aid in audit_ids:
            raise ValueError("Duplicate or invalid misassignment audit_id: %r" % (aid,))
        asid = aud.get("source_id")
        if not isinstance(asid, str) or asid not in source_ids:
            raise ValueError("Misassignment audit %s references unknown source_id %r." % (aid, asid))
        cited_sources.add(asid)
        for k in ("doi", "journal", "locator", "verbatim_claim", "error_category", "correction_en", "correction_tr"):
            if not isinstance(aud.get(k), str) or not aud[k].strip():
                raise ValueError("Misassignment audit %s missing %s." % (aid, k))
        audit_ids.add(aid)

    # 7. Bidirectional zero-orphan citation check
    orphan_sources = sorted(source_ids - cited_sources)
    if orphan_sources:
        raise ValueError("Uncited orphan SCIE sources in KB: %s" % orphan_sources)

    total_emp_obs = sum(
        int((b.get("empirical_stats") or {}).get("n_observations", 0))
        for b in kb["bands"]
    )
    bands_with_emp = sum(
        1 for b in kb["bands"] if int((b.get("empirical_stats") or {}).get("n_observations", 0)) > 0
    )

    return {
        "kb_id": meta["kb_id"],
        "kb_version": meta["kb_version"],
        "domain": meta["domain"],
        "source_count": len(sources),
        "full_text_verified_count": ft_pdf_count + ft_pmc_count,
        "full_text_undermind_pdf_count": ft_pdf_count,
        "full_text_pmc_xml_count": ft_pmc_count,
        "metadata_cross_cited_count": mc_count,
        "unique_journal_count": len(journals_seen),
        "curator_exclusion_source_count": exclusion_source_count,
        "empirical_observation_count": total_emp_obs,
        "bands_with_empirical_obs_count": bands_with_emp,
        "misassignment_audit_count": len(audit_list),
        "profile_count": len(profile_ids),
        "artifact_count": len(artifact_ids),
        "band_count": len(band_ids),
        "index_count": len(index_ids),
        "corroboration_rule_count": len(corr_ids),
        "orphan_source_count": 0,
        "non_scie_source_count": 0,
    }


def get_kb_meta() -> Dict[str, Any]:
    kb, canon_sha, file_sha = load_kb()
    stats = dict(_KB_STATS_CACHE) if _KB_STATS_CACHE is not None else validate_kb(kb)
    return {
        "meta": kb["meta"],
        "kb_sha256": canon_sha,
        "kb_file_sha256": file_sha,
        "stats": stats,
        "profiles": [
            {
                "id": p["id"],
                "name_en": p["name_en"],
                "name_tr": p["name_tr"],
                "description_en": p["description_en"],
                "description_tr": p["description_tr"],
                "is_opt_in": bool(p.get("is_opt_in", False)),
            }
            for p in kb["profiles"]
        ],
        "sampling_modes": kb["meta"]["sampling_modes"],
    }


def _norm_search_text(text: str) -> str:
    """Fold Unicode subscripts/dashes and Turkish dotted/dotless I for search."""
    norm = unicodedata.normalize("NFKC", text or "")
    norm = re.sub(r"[\u2013\u2014\u2212]", "-", norm)
    return norm.lower().replace("\u0307", "").replace("ı", "i")


def get_kb_catalog(
    *,
    query: Optional[str] = None,
    profile: Optional[str] = None,
    constituent: Optional[str] = None,
    wn: Optional[float] = None,
    tolerance_cm1: float = DEFAULT_KB_TOLERANCE_CM1,
) -> Dict[str, Any]:
    """Return full or filtered searchable SCIE biomass band catalog."""
    kb, canon_sha, file_sha = load_kb()
    sources_by_id = {s["id"]: s for s in kb["sources"]}
    q = _norm_search_text((query or "").strip())

    filtered_bands = []
    for b in kb["bands"]:
        if profile and profile != "all" and profile not in b["profiles"]:
            continue
        if constituent and constituent != "all" and b["constituent"] != constituent:
            continue
        if wn is not None:
            if not (b["wn_min"] - tolerance_cm1 <= wn <= b["wn_max"] + tolerance_cm1):
                continue
        if q:
            haystack = _norm_search_text(
                " ".join(
                    [
                        b["id"],
                        b["constituent"],
                        b["name_en"],
                        b["name_tr"],
                        b["assignment_en"],
                        b["assignment_tr"],
                        b.get("overlap_caution_en", ""),
                        b.get("overlap_caution_tr", ""),
                        f"{int(b['wn_center'])} {int(b['wn_min'])} {int(b['wn_max'])}",
                    ]
                    + [
                        f"{sources_by_id[sid]['short_authors']} {sources_by_id[sid]['year']} {sources_by_id[sid]['doi']}"
                        for sid in b["source_ids"]
                    ]
                )
            )
            if q not in haystack:
                continue
        filtered_bands.append(b)

    constituents = sorted({b["constituent"] for b in kb["bands"]})
    stats = dict(_KB_STATS_CACHE) if _KB_STATS_CACHE is not None else validate_kb(kb)
    return {
        "meta": kb["meta"],
        "kb_sha256": canon_sha,
        "kb_file_sha256": file_sha,
        "stats": stats,
        "constituents": constituents,
        "profiles": kb["profiles"],
        "artifacts": kb["artifacts"],
        "bands": filtered_bands,
        "indices": kb["indices"],
        "corroboration_rules": kb["corroboration_rules"],
        "misassignment_audit": kb.get("misassignment_audit", []),
        "sources": kb["sources"],
    }


# ---------------------------------------------------------------------------
# 2nd-Derivative Shoulder Detection (Opt-In)
# ---------------------------------------------------------------------------
def detect_d2_shoulders(
    wn: List[float],
    second_deriv: List[Optional[float]],
    existing_peaks: List[Dict[str, Any]],
    peaks_up: bool,
    active_y: Optional[List[Optional[float]]] = None,
    min_distance_cm1: float = 10.0,
    max_shoulders: int = 20,
) -> List[Dict[str, Any]]:
    """Detect distinct unresolved shoulders from d²Y/dν̃² local curvature extrema.

    In absorbance (peaks_up=True), absorption shoulders appear as negative local minima
    in d²A/dν̃²; in transmittance (peaks_up=False), absorption shoulders appear as
    positive local maxima in d²T/dν̃². Features close to an already-detected 0th-order
    peak are excluded, and a robust MAD curvature noise floor plus absorption-envelope
    check guards against flat-baseline noise spikes on real noisy FTIR scans.
    """
    n = len(wn)
    sig: List[Optional[float]] = [
        None if v is None or not math.isfinite(v) else (-v if peaks_up else v)
        for v in second_deriv
    ]
    finite_d2 = [v for v in sig if v is not None]
    pos_vals = [v for v in finite_d2 if v > 0.0]
    if len(pos_vals) < 3:
        return []

    max_curv = max(pos_vals)
    # Robust MAD curvature noise estimate guards flat noisy baselines
    sorted_d2 = sorted(finite_d2)
    med_d2 = sorted_d2[len(sorted_d2) // 2]
    abs_dev = sorted(abs(v - med_d2) for v in sorted_d2)
    mad_sigma = 1.4826 * abs_dev[len(abs_dev) // 2]
    min_prom = max(0.08 * max_curv, 6.0 * mad_sigma, 1e-9)
    tol = 64.0 * math.ulp(1.0) * max(1.0, max_curv)

    # Absorption-envelope guard: shoulders must lie on a real band flank, not flat baseline noise
    y_sig: Optional[List[Optional[float]]] = None
    y_floor = -float("inf")
    if active_y is not None and len(active_y) == n:
        y_sig = [None if v is None or not math.isfinite(v) else (v if peaks_up else -v) for v in active_y]
        finite_y = [v for v in y_sig if v is not None]
        if len(finite_y) >= 3:
            y_min_val = min(finite_y)
            y_span = max(finite_y) - y_min_val
            if y_span > 0.0:
                y_floor = y_min_val + 0.04 * y_span

    candidates: List[Dict[str, Any]] = []
    for i in range(1, n - 1):
        v = sig[i]
        vp = sig[i - 1]
        vn = sig[i + 1]
        if v is None or vp is None or vn is None or v <= 0.0:
            continue
        if not (v - vp > tol and v - vn > tol):
            continue
        if y_sig is not None:
            yi = y_sig[i]
            if yi is None or yi < y_floor:
                continue

        # Exact topographic prominence on positive curvature signal
        min_l = v
        j = i - 1
        while j >= 0 and sig[j] is not None:
            vj = sig[j]
            if vj > v:
                break
            if vj < min_l:
                min_l = vj
            j -= 1

        min_r = v
        j = i + 1
        while j < n and sig[j] is not None:
            vj = sig[j]
            if vj > v:
                break
            if vj < min_r:
                min_r = vj
            j += 1

        prom = v - max(min_l, min_r)
        if prom < min_prom:
            continue
        candidates.append(
            {
                "index": i,
                "wavenumber_cm1": wn[i],
                "second_derivative": second_deriv[i],
                "curvature_magnitude": v,
                "curvature_prominence": prom,
            }
        )

    exclude_radius = max(8.0, 0.6 * float(min_distance_cm1))
    peak_wns = [p["wavenumber_cm1"] for p in existing_peaks]

    candidates.sort(key=lambda c: (-c["curvature_prominence"], -c["wavenumber_cm1"]))
    selected: List[Dict[str, Any]] = []
    for cand in candidates:
        w = cand["wavenumber_cm1"]
        if any(abs(w - pw) < exclude_radius for pw in peak_wns):
            continue
        if any(abs(w - kept["wavenumber_cm1"]) < min_distance_cm1 for kept in selected):
            continue
        selected.append(cand)
        if len(selected) >= max_shoulders:
            break

    selected.sort(key=lambda c: -c["wavenumber_cm1"])
    for rank, item in enumerate(selected, 1):
        item["shoulder_number"] = rank
        item["feature_type"] = "shoulder_d2"
    return selected


# ---------------------------------------------------------------------------
# Dual-Convention (Height & Area) ATR-Guarded Semi-Quantitative Indices
# ---------------------------------------------------------------------------
def _ascending_view(
    wn: List[float], y: List[Optional[float]]
) -> Optional[Tuple[List[float], List[Optional[float]]]]:
    """Build grid-order-invariant ascending view without rejecting spectra with filter-edge None values."""
    if len(wn) < 5 or len(wn) != len(y):
        return None
    if wn[0] > wn[-1]:
        xs = list(reversed(wn))
        ys = [float(v) if (v is not None and math.isfinite(v)) else None for v in reversed(y)]
    else:
        xs = list(wn)
        ys = [float(v) if (v is not None and math.isfinite(v)) else None for v in y]
    return xs, ys


def _interp_asc(xs: List[float], ys: List[Optional[float]], target: float) -> Optional[float]:
    if target < xs[0] or target > xs[-1]:
        return None
    if target == xs[0]:
        return ys[0]
    if target == xs[-1]:
        return ys[-1]
    hi = bisect.bisect_left(xs, target)
    if xs[hi] == target:
        return ys[hi]
    lo = hi - 1
    y0, y1 = ys[lo], ys[hi]
    if y0 is None or y1 is None:
        return None
    dx = xs[hi] - xs[lo]
    if dx == 0.0:
        return y0
    return y0 + (y1 - y0) * (target - xs[lo]) / dx


def _measure_band_window(
    xs: List[float],
    ys: List[Optional[float]],
    raw_ys: Optional[List[Optional[float]]],
    win: Sequence[float],
    base: Sequence[float],
    min_height_abs: float = 0.002,
    min_area_abs: float = 0.02,
    is_denominator: bool = False,
    area_only: bool = False,
) -> Dict[str, Any]:
    """Compute local chord-subtracted peak height and chord-integrated band area without extrapolation.

    Checks finiteness per band window (so smoothing filter edge None values outside the band
    never block valid interior indices), flags monotonic edge-slope skirts from adjacent peaks,
    enforces a minimum physical band floor (with stricter denominator noise/concavity guards),
    and checks raw working_y for A > 1.2 saturation.
    """
    w_lo, w_hi = float(win[0]), float(win[1])
    b_lo, b_hi = float(base[0]), float(base[1])
    if b_lo < xs[0] or b_hi > xs[-1]:
        return {
            "status": "out_of_range",
            "height": None,
            "area": None,
            "peak_cm1": None,
            "peak_abs": None,
            "edge_slope_only": False,
        }

    # Check exact local finiteness over [b_lo, b_hi] including interpolation brackets
    pos_lo = bisect.bisect_left(xs, b_lo)
    idx_start = pos_lo if (pos_lo < len(xs) and xs[pos_lo] == b_lo) else max(0, pos_lo - 1)
    pos_hi = bisect.bisect_left(xs, b_hi)
    idx_end = min(len(xs) - 1, pos_hi)
    for k in range(idx_start, idx_end + 1):
        if ys[k] is None:
            return {
                "status": "undefined_in_window",
                "height": None,
                "area": None,
                "peak_cm1": None,
                "peak_abs": None,
                "edge_slope_only": False,
            }

    yb_lo = _interp_asc(xs, ys, b_lo)
    yb_hi = _interp_asc(xs, ys, b_hi)
    if yb_lo is None or yb_hi is None:
        return {
            "status": "undefined_in_window",
            "height": None,
            "area": None,
            "peak_cm1": None,
            "peak_abs": None,
            "edge_slope_only": False,
        }
    span_b = b_hi - b_lo

    def chord(x_val: float) -> float:
        return yb_lo + (yb_hi - yb_lo) * (x_val - b_lo) / span_b

    # Build exact sub-array over [b_lo, b_hi] with linear endpoint interpolation
    sub_x = [b_lo]
    sub_y = [yb_lo]
    for k in range(idx_start, idx_end + 1):
        xi = xs[k]
        yi = ys[k]
        if b_lo < xi < b_hi and yi is not None:
            sub_x.append(xi)
            sub_y.append(yi)
    sub_x.append(b_hi)
    sub_y.append(yb_hi)

    # Exact trapezoidal area above chord
    area = 0.0
    for k in range(len(sub_x) - 1):
        dx = sub_x[k + 1] - sub_x[k]
        d0 = sub_y[k] - chord(sub_x[k])
        d1 = sub_y[k + 1] - chord(sub_x[k + 1])
        area += 0.5 * (d0 + d1) * dx

    # Build ordered samples over [w_lo, w_hi] including exact interpolated window edges
    h_pts: List[Tuple[float, float, float]] = []
    yw_lo = _interp_asc(xs, ys, w_lo)
    if yw_lo is not None:
        h_pts.append((w_lo, yw_lo - chord(w_lo), yw_lo))
    for xi, yi in zip(sub_x, sub_y):
        if w_lo < xi < w_hi:
            h_pts.append((xi, yi - chord(xi), yi))
    yw_hi = _interp_asc(xs, ys, w_hi)
    if yw_hi is not None:
        h_pts.append((w_hi, yw_hi - chord(w_hi), yw_hi))

    if not h_pts:
        return {
            "status": "undefined_in_window",
            "height": None,
            "area": None,
            "peak_cm1": None,
            "peak_abs": None,
            "edge_slope_only": False,
        }

    best_idx = max(range(len(h_pts)), key=lambda idx: h_pts[idx][1])
    best_wn, best_h, best_abs = h_pts[best_idx]

    # Guard against monotonic neighboring-peak skirts (max at or barely inside window boundary without a real interior band)
    at_edge = best_idx == 0 or best_idx == len(h_pts) - 1
    edge_h = max(h_pts[0][1], h_pts[-1][1])
    edge_margin = min(2.0, 0.1 * (w_hi - w_lo))
    near_edge_skirt = bool(
        best_h > 0.0
        and (best_wn - w_lo <= edge_margin or w_hi - best_wn <= edge_margin)
        and (best_h - edge_h) < 0.05 * best_h
    )
    has_significant_interior_max = any(
        h_pts[k][1] >= h_pts[k - 1][1]
        and h_pts[k][1] >= h_pts[k + 1][1]
        and h_pts[k][1] >= min_height_abs
        and h_pts[k][1] >= 0.5 * best_h
        and (
            (h_pts[k][0] - w_lo > edge_margin and w_hi - h_pts[k][0] > edge_margin)
            or (h_pts[k][1] - edge_h) >= 0.05 * best_h
        )
        for k in range(1, len(h_pts) - 1)
    )
    edge_slope_only = bool(
        len(h_pts) >= 3
        and (at_edge or near_edge_skirt)
        and (area < min_area_abs or not has_significant_interior_max)
    )

    # Evaluate raw detector absorbance (working_y) at peak wavenumber for Beer-Lambert A > 1.2 check
    peak_abs_eff = best_abs
    if raw_ys is not None:
        raw_at_peak = _interp_asc(xs, raw_ys, best_wn)
        if raw_at_peak is not None and math.isfinite(raw_at_peak):
            peak_abs_eff = max(best_abs, raw_at_peak)

    # For single-band denominators, a non-positive net chord area or tiny equivalent width
    # (area / best_h < min(3.5, 0.10 * span_b) cm-1) indicates a concave valley rather than
    # a real condensed-phase absorption band; suppress residual bumps to prevent ratio blow-ups.
    min_den_eqw = min(3.5, 0.10 * span_b)
    den_concave_valley = bool(
        is_denominator
        and not area_only
        and (
            not math.isfinite(area)
            or area <= 0.0
            or (best_h > 0.0 and (area / best_h) < min_den_eqw)
        )
    )
    valid_height = (
        best_h
        if (
            not edge_slope_only
            and not den_concave_valley
            and math.isfinite(best_h)
            and best_h >= min_height_abs
        )
        else None
    )
    valid_area = (
        area
        if (
            (area_only or valid_height is not None)
            and math.isfinite(area)
            and area >= min_area_abs
        )
        else None
    )

    return {
        "status": "ok",
        "height": valid_height,
        "area": valid_area,
        "peak_cm1": best_wn if (valid_height is not None or valid_area is not None) else None,
        "peak_abs": peak_abs_eff,
        "edge_slope_only": edge_slope_only,
    }


def _atr_bias_info(
    num_center: float, den_center: float, sampling_mode_hint: str
) -> Tuple[float, float, str, bool]:
    factor = den_center / num_center
    bias_pct = (factor - 1.0) * 100.0
    dev = abs(factor - 1.0)
    if dev < 0.10:
        sev = "low"
    elif dev < 0.30:
        sev = "moderate"
    else:
        sev = "high"
    uncorrected_atr_risk = sampling_mode_hint in (
        "atr_diamond_uncorrected",
        "atr_znse_ge_uncorrected",
        "unspecified",
    )
    return round(factor, 4), round(bias_pct, 1), sev, (uncorrected_atr_risk and sev != "low")


def _compute_ratio_pair(
    xs: List[float],
    ys: List[Optional[float]],
    raw_ys: Optional[List[Optional[float]]],
    num_win: Sequence[float],
    num_base: Sequence[float],
    den_win: Sequence[float],
    den_base: Sequence[float],
    transform: str,
    min_height_abs: float = 0.002,
    min_area_abs: float = 0.02,
    den_min_height_abs: Optional[float] = None,
    den_min_area_abs: Optional[float] = None,
) -> Dict[str, Any]:
    is_area_only = transform == "area_only_ratio"
    eff_den_h = min_height_abs if den_min_height_abs is None else den_min_height_abs
    eff_den_a = min_area_abs if den_min_area_abs is None else den_min_area_abs
    num_m = _measure_band_window(
        xs, ys, raw_ys, num_win, num_base, min_height_abs, min_area_abs,
        is_denominator=False, area_only=is_area_only,
    )
    den_m = _measure_band_window(
        xs, ys, raw_ys, den_win, den_base, eff_den_h, eff_den_a,
        is_denominator=True, area_only=is_area_only,
    )
    if num_m["status"] == "out_of_range" or den_m["status"] == "out_of_range":
        return {
            "status": "out_of_measured_range",
            "height_ratio": None,
            "area_ratio": None,
            "num_peak_cm1": num_m["peak_cm1"],
            "den_peak_cm1": den_m["peak_cm1"],
            "saturation_risk": False,
            "edge_slope_only": False,
        }
    if num_m["status"] == "undefined_in_window" or den_m["status"] == "undefined_in_window":
        return {
            "status": "undefined_in_window",
            "height_ratio": None,
            "area_ratio": None,
            "num_peak_cm1": num_m["peak_cm1"],
            "den_peak_cm1": den_m["peak_cm1"],
            "saturation_risk": False,
            "edge_slope_only": False,
        }

    sat_risk = bool(
        (num_m["peak_abs"] is not None and num_m["peak_abs"] > 1.2)
        or (den_m["peak_abs"] is not None and den_m["peak_abs"] > 1.2)
    )
    edge_only = bool(num_m["edge_slope_only"] or den_m["edge_slope_only"])

    h_ratio: Optional[float] = None
    a_ratio: Optional[float] = None
    if transform != "area_only_ratio" and num_m["height"] is not None and den_m["height"] is not None:
        raw_hr = num_m["height"] / den_m["height"]
        h_ratio = math.log10(raw_hr) if transform == "log10_ratio" else raw_hr
    if num_m["area"] is not None and den_m["area"] is not None:
        raw_ar = num_m["area"] / den_m["area"]
        a_ratio = math.log10(raw_ar) if transform == "log10_ratio" else raw_ar

    if transform == "area_only_ratio":
        st = "computed" if a_ratio is not None else "weak_or_missing_band"
    elif h_ratio is None and a_ratio is None:
        st = "weak_or_missing_band"
    elif h_ratio is None or a_ratio is None:
        st = "partial_convention"
    else:
        st = "computed"

    return {
        "status": st,
        "height_ratio": round(h_ratio, 4) if h_ratio is not None and math.isfinite(h_ratio) else None,
        "area_ratio": round(a_ratio, 4) if a_ratio is not None and math.isfinite(a_ratio) else None,
        "num_peak_cm1": round(num_m["peak_cm1"], 2) if num_m["peak_cm1"] is not None else None,
        "den_peak_cm1": round(den_m["peak_cm1"], 2) if den_m["peak_cm1"] is not None else None,
        "saturation_risk": sat_risk,
        "edge_slope_only": edge_only,
    }


# ---------------------------------------------------------------------------
# Main Evaluation Entrypoint
# ---------------------------------------------------------------------------
def evaluate_biomass_kb(
    *,
    wn: List[float],
    working_y: List[Optional[float]],
    active_y: List[Optional[float]],
    second_deriv: List[Optional[float]],
    peaks: List[Dict[str, Any]],
    working_y_mode: str,
    monotonic_x: bool,
    peaks_up: bool,
    window: int,
    peak_min_distance_cm1: float,
    kb_profile: str = DEFAULT_KB_PROFILE,
    kb_tolerance_cm1: float = DEFAULT_KB_TOLERANCE_CM1,
    sampling_mode_hint: str = "unspecified",
    detect_shoulders: bool = False,
) -> Dict[str, Any]:
    """Evaluate verified SCIE biomass reading DB against an analyzed FTIR spectrum."""
    kb, canon_sha, file_sha = load_kb()
    profiles_by_id = {p["id"]: p for p in kb["profiles"]}
    sources_by_id = {s["id"]: s for s in kb["sources"]}
    artifacts_by_id = {a["id"]: a for a in kb["artifacts"]}
    bands = kb["bands"]

    if kb_profile not in profiles_by_id:
        raise ValueError("Unknown biomass KB profile: %r" % (kb_profile,))
    if sampling_mode_hint not in VALID_SAMPLING_MODES:
        raise ValueError("Invalid sampling_mode_hint: %r" % (sampling_mode_hint,))
    if not _finite(kb_tolerance_cm1) or not (MIN_KB_TOLERANCE_CM1 <= float(kb_tolerance_cm1) <= MAX_KB_TOLERANCE_CM1):
        raise ValueError(
            "kb_tolerance_cm1 must be a finite number between %.1f and %.1f cm-1."
            % (MIN_KB_TOLERANCE_CM1, MAX_KB_TOLERANCE_CM1)
        )
    tol = float(kb_tolerance_cm1)

    # Step 1: Assemble features (0th-order peaks + opt-in 2nd-derivative shoulders)
    d2_shoulders: List[Dict[str, Any]] = []
    if detect_shoulders and monotonic_x:
        d2_shoulders = detect_d2_shoulders(
            wn=wn,
            second_deriv=second_deriv,
            existing_peaks=peaks,
            peaks_up=peaks_up,
            active_y=active_y,
            min_distance_cm1=peak_min_distance_cm1,
        )

    features: List[Dict[str, Any]] = []
    for p in peaks:
        features.append(
            {
                "feature_id": f"P{p['peak_number']}",
                "feature_type": "peak_0th",
                "peak_number": p["peak_number"],
                "index": p["index"],
                "wavenumber_cm1": p["wavenumber_cm1"],
                "intensity": p["intensity"],
                "prominence": p["prominence"],
                "fwhm_cm1": p["fwhm_cm1"],
                "second_derivative": p["second_derivative"],
            }
        )
    for sh in d2_shoulders:
        idx = sh["index"]
        features.append(
            {
                "feature_id": f"D2-{sh['shoulder_number']}",
                "feature_type": "shoulder_d2",
                "peak_number": None,
                "index": idx,
                "wavenumber_cm1": sh["wavenumber_cm1"],
                "intensity": active_y[idx] if 0 <= idx < len(active_y) else None,
                "prominence": sh["curvature_prominence"],
                "fwhm_cm1": None,
                "second_derivative": sh["second_derivative"],
            }
        )
    features.sort(key=lambda f: (-f["wavenumber_cm1"], f["feature_id"]))

    # Step 2: Evaluate all 6 Artifact Guards
    triggered_artifacts: Dict[str, Dict[str, Any]] = {}
    feature_artifact_flags: Dict[str, List[str]] = {f["feature_id"]: [] for f in features}
    quarantined_ids: Set[str] = set()

    def _record_artifact(aid: str, feat_id: Optional[str], wn_val: Optional[float], detail_en: str = "", detail_tr: str = "") -> None:
        if aid not in triggered_artifacts:
            art = artifacts_by_id[aid]
            triggered_artifacts[aid] = {
                "id": aid,
                "severity": art["severity"],
                "quarantine_matches": bool(art["quarantine_matches"]),
                "name_en": art["name_en"],
                "name_tr": art["name_tr"],
                "explanation_en": art["explanation_en"],
                "explanation_tr": art["explanation_tr"],
                "remediation_en": art["remediation_en"],
                "remediation_tr": art["remediation_tr"],
                "affected_feature_ids": [],
                "affected_wavenumbers_cm1": [],
                "detail_en": detail_en,
                "detail_tr": detail_tr,
                "source_ids": list(art["source_ids"]),
            }
        entry = triggered_artifacts[aid]
        if feat_id and feat_id not in entry["affected_feature_ids"]:
            entry["affected_feature_ids"].append(feat_id)
        if wn_val is not None:
            w_round = round(float(wn_val), 2)
            if w_round not in entry["affected_wavenumbers_cm1"]:
                entry["affected_wavenumbers_cm1"].append(w_round)
        if feat_id:
            if aid not in feature_artifact_flags[feat_id]:
                feature_artifact_flags[feat_id].append(aid)
            if artifacts_by_id[aid]["quarantine_matches"]:
                quarantined_ids.add(feat_id)

    # ART03: Negative absorbance or out-of-envelope transmittance (<0% or >102%T) on working_y
    abs_like_modes = ("absorbance", "kubelka_munk", "log_1_over_r")
    neg_indices = []
    if working_y_mode in abs_like_modes:
        neg_indices = [i for i, v in enumerate(working_y) if v is not None and v < -0.01]
    elif working_y_mode == "transmittance_pct":
        neg_indices = [i for i, v in enumerate(working_y) if v is not None and (v < 0.0 or v > 102.0)]
    elif working_y_mode == "transmittance_frac":
        neg_indices = [i for i, v in enumerate(working_y) if v is not None and (v < 0.0 or v > 1.02)]
    if neg_indices:
        if working_y_mode in abs_like_modes:
            worst_idx = min(neg_indices, key=lambda i: working_y[i])
        elif working_y_mode == "transmittance_pct":
            worst_idx = max(neg_indices, key=lambda i: -working_y[i] if working_y[i] < 0.0 else working_y[i] - 100.0)
        else:
            worst_idx = max(neg_indices, key=lambda i: -working_y[i] if working_y[i] < 0.0 else working_y[i] - 1.0)
        _record_artifact(
            "ART03_NEGATIVE_BG",
            None,
            wn[worst_idx],
            detail_en="%d points outside physical baseline envelope (worst %.4f at %.1f cm⁻¹)."
            % (len(neg_indices), working_y[worst_idx], wn[worst_idx]),
            detail_tr="%d nokta fiziksel taban zarfı dışında (en uç %.4f @ %.1f cm⁻¹)."
            % (len(neg_indices), working_y[worst_idx], wn[worst_idx]),
        )

    # ART02 spectrum-level advisory if user explicitly declared diamond ATR
    if sampling_mode_hint == "atr_diamond_uncorrected":
        wn_min_all, wn_max_all = min(wn), max(wn)
        if wn_max_all >= 1850.0 and wn_min_all <= 2600.0:
            _record_artifact(
                "ART02_DIAMOND_ATR",
                None,
                None,
                detail_en="Diamond ATR mode selected: intrinsic 2-phonon attenuation spans 2600–1600 cm⁻¹ (~20× background drop).",
                detail_tr="Elmas ATR kipi seçili: içsel iki-fonon zayıflaması 2600–1600 cm⁻¹ aralığını kapsar (~20× arka plan düşüşü).",
            )

    # Feature-level artifact checks
    for f in features:
        fw = f["wavenumber_cm1"]
        fid = f["feature_id"]
        # ART01: CO2 asymmetric stretch 2310-2380
        if 2310.0 <= fw <= 2380.0:
            _record_artifact("ART01_CO2_ASYM", fid, fw)
        # ART02: Diamond ATR two-phonon zone 1850-2600 (excluding CO2 which is already ART01, or co-flagged)
        if 1850.0 <= fw <= 2600.0 and sampling_mode_hint in ("atr_diamond_uncorrected", "unspecified"):
            _record_artifact("ART02_DIAMOND_ATR", fid, fw)
        # ART04: Low-wavenumber ATR/MCT cutoff (<700 cm-1)
        if fw <= 700.0 and sampling_mode_hint in ("atr_znse_ge_uncorrected", "atr_diamond_uncorrected", "unspecified"):
            _record_artifact("ART04_ATR_CUTOFF", fid, fw)
        # ART05: Sharp H2O vapor rotational-vibrational lines
        if (
            f["feature_type"] == "peak_0th"
            and f["fwhm_cm1"] is not None
            and f["fwhm_cm1"] < 12.0
            and ((3550.0 <= fw <= 3950.0) or (1350.0 <= fw <= 1950.0))
        ):
            _record_artifact("ART05_H2O_VAPOR", fid, fw)
        # ART06: CO2 bending 658-678 cm-1
        if 658.0 <= fw <= 678.0:
            co2_asym_also = "ART01_CO2_ASYM" in triggered_artifacts
            _record_artifact(
                "ART06_CO2_BEND",
                fid,
                fw,
                detail_en="CO₂ asymmetric stretch (2350 cm⁻¹) also detected!" if co2_asym_also else "Check 2350 cm⁻¹ region to confirm whether 668 cm⁻¹ is CO₂ or Cellulose I (670 cm⁻¹).",
                detail_tr="CO₂ asimetrik gerilmesi (2350 cm⁻¹) de tespit edildi!" if co2_asym_also else "668 cm⁻¹ bandının CO₂ mi yoksa Selüloz I (670 cm⁻¹) mi olduğunu doğrulamak için 2350 cm⁻¹ bölgesini kontrol edin.",
            )

    # Step 3: Deterministic Multi-Candidate Peak & Shoulder Matching
    matched_source_ids: Set[str] = set()
    feature_matches: List[Dict[str, Any]] = []
    matched_0th_count = 0
    unmatched_0th_count = 0

    for art_entry in triggered_artifacts.values():
        matched_source_ids.update(art_entry["source_ids"])

    for f in features:
        fid = f["feature_id"]
        fw = f["wavenumber_cm1"]
        is_quarantined = fid in quarantined_ids
        candidates: List[Dict[str, Any]] = []

        if not is_quarantined:
            # Primary matches: bands belonging to the selected profile (core or within tolerance)
            primary_cands = []
            for b in bands:
                if kb_profile not in b["profiles"]:
                    continue
                if b["wn_min"] <= fw <= b["wn_max"]:
                    zone = "core"
                    dist_out = 0.0
                elif b["wn_min"] - tol <= fw <= b["wn_max"] + tol:
                    zone = "tolerance_margin"
                    dist_out = min(abs(fw - b["wn_min"]), abs(fw - b["wn_max"]))
                else:
                    continue
                delta = fw - b["wn_center"]
                half_w = max(0.5 * (b["wn_max"] - b["wn_min"]), 1.0)
                prox = max(0.0, 1.0 - dist_out / tol) * (1.0 - 0.15 * min(1.0, abs(delta) / (half_w + tol)))
                primary_cands.append((True, zone, abs(delta), b["id"], delta, prox, b))

            # Cross-profile core diagnostics ONLY if no primary core match exists
            has_primary_core = any(c[1] == "core" for c in primary_cands)
            secondary_cands = []
            if not has_primary_core:
                for b in bands:
                    if kb_profile in b["profiles"]:
                        continue
                    if b["wn_min"] <= fw <= b["wn_max"]:
                        delta = fw - b["wn_center"]
                        half_w = max(0.5 * (b["wn_max"] - b["wn_min"]), 1.0)
                        prox = 0.85 * (1.0 - 0.15 * min(1.0, abs(delta) / half_w))
                        secondary_cands.append((False, "core", abs(delta), b["id"], delta, prox, b))

            all_cands = primary_cands + secondary_cands
            all_cands.sort(key=lambda c: (not c[0], 0 if c[1] == "core" else 1, c[2], c[3]))

            for rank, (in_prof, zone, abs_d, bid, delta, prox, b) in enumerate(all_cands[:5], 1):
                matched_source_ids.update(b["source_ids"])
                prioritized_sids = sorted(
                    b["source_ids"],
                    key=lambda sid: (
                        0 if sources_by_id[sid]["verification_tier"] == "full_text_verified"
                        else (1 if sources_by_id[sid]["verification_tier"] == "full_text_pmc_xml_table" else 2),
                        -sources_by_id[sid]["year"],
                        sources_by_id[sid]["cite_key"],
                    ),
                )
                candidates.append(
                    {
                        "rank": rank,
                        "band_id": bid,
                        "constituent": b["constituent"],
                        "name_en": b["name_en"],
                        "name_tr": b["name_tr"],
                        "assignment_en": b["assignment_en"],
                        "assignment_tr": b["assignment_tr"],
                        "overlap_caution_en": b.get("overlap_caution_en", ""),
                        "overlap_caution_tr": b.get("overlap_caution_tr", ""),
                        "wn_min": b["wn_min"],
                        "wn_max": b["wn_max"],
                        "wn_center": b["wn_center"],
                        "delta_cm1": round(delta, 2),
                        "match_zone": zone,
                        "in_selected_profile": in_prof,
                        "proximity": round(prox, 3),
                        "empirical_stats": b.get("empirical_stats"),
                        "total_citation_count": len(b["source_ids"]),
                        "source_ids": list(b["source_ids"]),
                        "citations": [
                            {
                                "id": sid,
                                "cite_key": sources_by_id[sid]["cite_key"],
                                "short": f"{sources_by_id[sid]['short_authors']} ({sources_by_id[sid]['year']})",
                                "doi": sources_by_id[sid]["doi"],
                                "verification_tier": sources_by_id[sid]["verification_tier"],
                            }
                            for sid in prioritized_sids[:12]
                        ],
                    }
                )

        if f["feature_type"] == "peak_0th":
            if candidates:
                matched_0th_count += 1
            elif not is_quarantined:
                unmatched_0th_count += 1

        feature_matches.append(
            {
                **f,
                "quarantined_artifact": is_quarantined,
                "artifact_flags": feature_artifact_flags[fid],
                "candidates": candidates,
            }
        )

    # Step 4: Co-occurrence Corroboration Diagnostics (exact tight spectroscopic windows, profile-independent)
    active_feature_wns = [f["wavenumber_cm1"] for f in features if f["feature_id"] not in quarantined_ids]
    corroborations: List[Dict[str, Any]] = []
    corroborated_count = 0
    for rule in kb["corroboration_rules"]:
        matched_bids: List[str] = []
        missing_bids: List[str] = []
        matched_wns: List[float] = []
        for bid, target_wn, win_bounds in zip(
            rule["band_ids"], rule["target_wns_cm1"], rule["target_windows_cm1"]
        ):
            w_lo, w_hi = float(win_bounds[0]), float(win_bounds[1])
            hits = [fw for fw in active_feature_wns if w_lo <= fw <= w_hi]
            if hits:
                best_hit = min(hits, key=lambda fw: abs(fw - float(target_wn)))
                matched_bids.append(bid)
                matched_wns.append(round(best_hit, 2))
            else:
                missing_bids.append(bid)
        mc = len(matched_bids)
        if mc >= rule["required_min"]:
            st = "corroborated"
            corroborated_count += 1
            msg_en = rule["corroborated_en"]
            msg_tr = rule["corroborated_tr"]
            matched_source_ids.update(rule["source_ids"])
        elif mc > 0:
            st = "partial"
            msg_en = rule["partial_en"]
            msg_tr = rule["partial_tr"]
        else:
            st = "not_observed"
            msg_en = "None of the diagnostic triad/quartet bands were observed."
            msg_tr = "Tanısal üçlü/dörtlü bantlardan hiçbiri gözlenmedi."

        corroborations.append(
            {
                "id": rule["id"],
                "name_en": rule["name_en"],
                "name_tr": rule["name_tr"],
                "status": st,
                "matched_count": mc,
                "total_bands": len(rule["band_ids"]),
                "required_min": rule["required_min"],
                "band_ids": list(rule["band_ids"]),
                "target_wns_cm1": list(rule["target_wns_cm1"]),
                "matched_band_ids": matched_bids,
                "missing_band_ids": missing_bids,
                "matched_wavenumbers_cm1": matched_wns,
                "message_en": msg_en,
                "message_tr": msg_tr,
                "source_ids": list(rule["source_ids"]),
            }
        )

    # Step 5: Dual-Convention ATR-Guarded Semi-Quantitative Biomass Indices
    index_results: List[Dict[str, Any]] = []
    computed_index_count = 0
    is_abs_like = working_y_mode in ("absorbance", "kubelka_munk", "log_1_over_r")
    asc_active = _ascending_view(wn, active_y) if (monotonic_x and is_abs_like) else None
    asc_raw = _ascending_view(wn, working_y) if (monotonic_x and is_abs_like) else None

    finite_active_vals: List[float] = []
    if asc_active is not None:
        finite_active_vals = [v for v in asc_active[1] if v is not None]

    block_reason: Optional[str] = None
    if not monotonic_x:
        block_reason = "blocked_non_monotonic"
    elif not is_abs_like:
        block_reason = "blocked_transmittance_scale"
    elif asc_active is None or len(finite_active_vals) < 5:
        block_reason = "blocked_undefined_points"

    y_range = (max(finite_active_vals) - min(finite_active_vals)) if finite_active_vals else 0.0
    q_step = 0.0
    sigma_hf = 0.0
    if asc_raw is not None:
        raw_fin = [v for v in asc_raw[1] if v is not None]
        if len(raw_fin) >= 10:
            d1_abs = [abs(raw_fin[i + 1] - raw_fin[i]) for i in range(len(raw_fin) - 1)]
            zero_frac = sum(1 for v in d1_abs if v <= 1e-12) / len(d1_abs)
            if zero_frac >= 0.15:
                nz_d1 = sorted(v for v in d1_abs if v > 1e-12)
                if nz_d1:
                    q_step = nz_d1[len(nz_d1) // 10]
            d2_abs = sorted(
                abs(raw_fin[i + 2] - 2.0 * raw_fin[i + 1] + raw_fin[i])
                for i in range(len(raw_fin) - 2)
            )
            if d2_abs:
                sigma_hf = 0.6053 * d2_abs[len(d2_abs) // 2]
    sigma_hf_eff = sigma_hf / math.sqrt(max(1.0, float(window)))
    # Scale-invariant numerator band floor + stricter error-propagation denominator signal floor
    min_h_abs = max(1e-4, 3.0 * q_step, 4.0 * sigma_hf_eff, 0.005 * y_range) if y_range > 0.0 else 0.002
    min_a_abs = max(1e-3, 30.0 * q_step, 40.0 * sigma_hf_eff, 0.05 * y_range) if y_range > 0.0 else 0.02
    den_min_h_abs = max(min_h_abs, 3.0 * q_step, 6.0 * sigma_hf_eff, 0.015 * y_range) if y_range > 0.0 else 0.002
    den_min_a_abs = max(min_a_abs, 30.0 * q_step, 60.0 * sigma_hf_eff, 0.10 * y_range) if y_range > 0.0 else 0.02

    # Shared carbonate/calcite/dolomite LOI interference guard (single source of truth with physics.compute_loi_star).
    # Evaluate both active_y and raw working_y (when distinct) so aggressive baseline subtraction (e.g. AsLS lambda=1e3)
    # cannot silently flatten a broad ~1420 cm-1 calcite v3 band and bypass LOI suppression.
    carb_info: Optional[Dict[str, Any]] = None
    carbonate_guard: Optional[Dict[str, Any]] = None
    if block_reason is None and asc_active is not None:
        fin_pairs = [(x, y) for x, y in zip(asc_active[0], asc_active[1]) if y is not None]
        if len(fin_pairs) >= 10:
            carb_active = detect_carbonate_interference_asc(
                [p[0] for p in fin_pairs],
                [p[1] for p in fin_pairs],
                q_step_override=q_step,
            )
            carb_raw: Optional[Dict[str, Any]] = None
            if asc_raw is not None and asc_raw[1] != asc_active[1]:
                raw_pairs = [(x, y) for x, y in zip(asc_raw[0], asc_raw[1]) if y is not None]
                if len(raw_pairs) >= 10:
                    carb_raw = detect_carbonate_interference_asc(
                        [p[0] for p in raw_pairs],
                        [p[1] for p in raw_pairs],
                        q_step_override=q_step,
                    )
            if carb_active["carbonate_interference"] and carb_raw is not None and carb_raw["carbonate_interference"]:
                # Both views detect carbonate; keep the stricter overwhelm decision and preserve 712 support
                if carb_raw["carbonate_overwhelms_897"] and not carb_active["carbonate_overwhelms_897"]:
                    carb_info = dict(carb_raw)
                else:
                    carb_info = dict(carb_active)
                carb_info["calcite_712_support"] = bool(
                    carb_active["calcite_712_support"] or carb_raw["calcite_712_support"]
                )
            elif carb_active["carbonate_interference"]:
                carb_info = carb_active
            elif carb_raw is not None and carb_raw["carbonate_interference"]:
                carb_info = carb_raw
            else:
                carb_info = carb_active

            if carb_info["carbonate_interference"]:
                carbonate_guard = {
                    "active": True,
                    "loi_suppressed": False,
                    "calcite_712_support": bool(carb_info["calcite_712_support"]),
                    "wn_1420_cm1": round(carb_info["x1420w"], 1) if carb_info["x1420w"] is not None else None,
                    "wn_873_cm1": round(carb_info["x873"], 1) if carb_info["x873"] is not None else None,
                    "wn_712_cm1": round(carb_info["x712"], 1) if carb_info["x712"] is not None else None,
                    "warning_en": carb_info["warning_en"],
                    "warning_tr": carb_info["warning_tr"],
                }

    for idx_def in kb["indices"]:
        atr_factor, atr_pct, atr_sev, atr_warn = _atr_bias_info(
            idx_def["num_center_cm1"], idx_def["den_center_cm1"], sampling_mode_hint
        )
        profile_relevant = kb_profile in idx_def["profiles"]

        if block_reason is not None:
            comp_res = None
            if "companion" in idx_def:
                c_def = idx_def["companion"]
                cf, cp, cs, cw = _atr_bias_info(c_def["num_center_cm1"], c_def["den_center_cm1"], sampling_mode_hint)
                comp_res = {
                    "label": c_def["label"],
                    "status": block_reason,
                    "height_ratio": None,
                    "area_ratio": None,
                    "num_peak_cm1": None,
                    "den_peak_cm1": None,
                    "saturation_risk": False,
                    "edge_slope_only": False,
                    "atr_depth_bias_factor": cf,
                    "atr_bias_pct": cp,
                    "atr_bias_severity": cs,
                    "atr_warning_active": cw,
                }
            index_results.append(
                {
                    "id": idx_def["id"],
                    "code": idx_def["code"],
                    "name_en": idx_def["name_en"],
                    "name_tr": idx_def["name_tr"],
                    "formula_display": idx_def["formula_display"],
                    "profile_relevant": profile_relevant,
                    "status": block_reason,
                    "height_ratio": None,
                    "area_ratio": None,
                    "num_peak_cm1": None,
                    "den_peak_cm1": None,
                    "saturation_risk": False,
                    "edge_slope_only": False,
                    "carbonate_interference": False,
                    "carbonate_suppressed": False,
                    "carbonate_warning_en": "",
                    "carbonate_warning_tr": "",
                    "atr_depth_bias_factor": atr_factor,
                    "atr_bias_pct": atr_pct,
                    "atr_bias_severity": atr_sev,
                    "atr_warning_active": atr_warn,
                    "companion": comp_res,
                    "method_caveat_en": idx_def["method_caveat_en"],
                    "method_caveat_tr": idx_def["method_caveat_tr"],
                    "source_ids": list(idx_def["source_ids"]),
                }
            )
            continue

        assert asc_active is not None
        xs, ys = asc_active
        raw_ys = asc_raw[1] if asc_raw is not None else None
        primary = _compute_ratio_pair(
            xs,
            ys,
            raw_ys,
            idx_def["num_window_cm1"],
            idx_def["num_base_cm1"],
            idx_def["den_window_cm1"],
            idx_def["den_base_cm1"],
            idx_def.get("transform", "ratio"),
            min_height_abs=min_h_abs,
            min_area_abs=min_a_abs,
            den_min_height_abs=den_min_h_abs,
            den_min_area_abs=den_min_a_abs,
        )

        loi_carb_active = bool(
            idx_def["id"] == "LOI"
            and carb_info is not None
            and carb_info["carbonate_interference"]
            and primary["status"] not in ("out_of_measured_range", "undefined_in_window")
        )
        loi_carb_suppressed = bool(
            loi_carb_active
            and carb_info is not None
            and carb_info["carbonate_overwhelms_897"]
            and (
                primary["status"] in ("computed", "partial_convention")
                or bool(carb_info.get("valid_897"))
            )
        )
        if idx_def["id"] == "LOI" and carbonate_guard is not None:
            carbonate_guard["loi_suppressed"] = loi_carb_suppressed
        if loi_carb_suppressed:
            primary = {
                **primary,
                "status": "blocked_carbonate_interference",
                "height_ratio": None,
                "area_ratio": None,
            }
        loi_carb_warn_en = (carb_info["warning_en"] if (loi_carb_active and carb_info is not None) else "")
        loi_carb_warn_tr = (carb_info["warning_tr"] if (loi_carb_active and carb_info is not None) else "")

        comp_res = None
        if "companion" in idx_def:
            c_def = idx_def["companion"]
            c_calc = _compute_ratio_pair(
                xs,
                ys,
                raw_ys,
                c_def["num_window_cm1"],
                c_def["num_base_cm1"],
                c_def["den_window_cm1"],
                c_def["den_base_cm1"],
                c_def.get("transform", "ratio"),
                min_height_abs=min_h_abs,
                min_area_abs=min_a_abs,
                den_min_height_abs=den_min_h_abs,
                den_min_area_abs=den_min_a_abs,
            )
            cf, cp, cs, cw = _atr_bias_info(c_def["num_center_cm1"], c_def["den_center_cm1"], sampling_mode_hint)
            comp_res = {
                "label": c_def["label"],
                **c_calc,
                "atr_depth_bias_factor": cf,
                "atr_bias_pct": cp,
                "atr_bias_severity": cs,
                "atr_warning_active": cw,
            }

        primary_ok = primary["status"] in ("computed", "partial_convention")
        comp_ok = comp_res is not None and comp_res["status"] in ("computed", "partial_convention")
        if primary_ok or comp_ok:
            computed_index_count += 1
            if profile_relevant:
                matched_source_ids.update(idx_def["source_ids"])

        index_results.append(
            {
                "id": idx_def["id"],
                "code": idx_def["code"],
                "name_en": idx_def["name_en"],
                "name_tr": idx_def["name_tr"],
                "formula_display": idx_def["formula_display"],
                "profile_relevant": profile_relevant,
                **primary,
                "carbonate_interference": loi_carb_active,
                "carbonate_suppressed": loi_carb_suppressed,
                "carbonate_warning_en": loi_carb_warn_en,
                "carbonate_warning_tr": loi_carb_warn_tr,
                "atr_depth_bias_factor": atr_factor,
                "atr_bias_pct": atr_pct,
                "atr_bias_severity": atr_sev,
                "atr_warning_active": atr_warn,
                "companion": comp_res,
                "method_caveat_en": idx_def["method_caveat_en"],
                "method_caveat_tr": idx_def["method_caveat_tr"],
                "source_ids": list(idx_def["source_ids"]),
            }
        )

    # Always include optical foundation references if ATR bias warning active on primary or companion
    if any(
        ir["atr_warning_active"] or (ir.get("companion") and ir["companion"].get("atr_warning_active"))
        for ir in index_results
    ):
        matched_source_ids.update(["mayerhofer2020", "averett2008", "milosevic2013"])

    sorted_source_ids = sorted(
        matched_source_ids,
        key=lambda sid: (sources_by_id[sid]["year"], sources_by_id[sid]["cite_key"], sid),
    )
    matched_sources = [sources_by_id[sid] for sid in sorted_source_ids]

    artifact_alerts = sorted(
        triggered_artifacts.values(),
        key=lambda a: (0 if a["severity"] == "high" else 1, a["id"]),
    )

    profile_obj = profiles_by_id[kb_profile]
    d2_raw_warning = bool(detect_shoulders and window == 1)

    return {
        "enabled": True,
        "kb_id": kb["meta"]["kb_id"],
        "kb_version": kb["meta"]["kb_version"],
        "kb_sha256": canon_sha,
        "kb_file_sha256": file_sha,
        "profile": {
            "id": profile_obj["id"],
            "name_en": profile_obj["name_en"],
            "name_tr": profile_obj["name_tr"],
            "is_opt_in": bool(profile_obj.get("is_opt_in", False)),
        },
        "sampling_mode_hint": sampling_mode_hint,
        "tolerance_cm1": tol,
        "detect_d2_shoulders": bool(detect_shoulders),
        "d2_raw_noise_caution": d2_raw_warning,
        "indices_blocked_reason": block_reason,
        "carbonate_interference": bool(carbonate_guard is not None),
        "carbonate_guard": carbonate_guard,
        "artifact_alerts": artifact_alerts,
        "feature_matches": feature_matches,
        "d2_shoulders": d2_shoulders,
        "corroborations": corroborations,
        "indices": index_results,
        "matched_source_ids": sorted_source_ids,
        "matched_sources": matched_sources,
        "summary": {
            "total_peaks_0th": len(peaks),
            "matched_peaks_0th": matched_0th_count,
            "unmatched_peaks_0th": unmatched_0th_count,
            "quarantined_features": len(quarantined_ids),
            "d2_shoulder_count": len(d2_shoulders),
            "artifact_alert_count": len(artifact_alerts),
            "corroborated_count": corroborated_count,
            "computed_index_count": computed_index_count,
            "matched_source_count": len(sorted_source_ids),
        },
        "scope_boundary": {
            "en": "Matches represent peer-reviewed active-SCIE biomass literature candidates ranked by wavenumber proximity — NOT automated chemical identification. Semi-quantitative ratios are relative within matched sampling mode, baseline, and height/area convention.",
            "tr": "Eşleşmeler, dalga sayısı yakınlığına göre sıralanmış hakemli aktif-SCIE biyokütle literatür adaylarıdır — otomatik kimyasal tanımlama DEĞİLDİR. Yarı-nicel oranlar yalnızca aynı ölçüm kipi, taban çizgisi ve yükseklik/alan kuralı içinde görelidir.",
        },
    }


# ---------------------------------------------------------------------------
# Deterministic Scoped BibTeX Exporter (100% Portable 7-bit ASCII LaTeX-Safe)
# ---------------------------------------------------------------------------
_LATEX_DIACRITICS = {
    "Á": r"{\'A}",
    "á": r"{\'a}",
    "À": r"{\`A}",
    "à": r"{\`a}",
    "Ä": r'{\"A}',
    "ä": r'{\"a}',
    "Â": r"{\^A}",
    "â": r"{\^a}",
    "É": r"{\'E}",
    "é": r"{\'e}",
    "È": r"{\`E}",
    "è": r"{\`e}",
    "Ë": r'{\"E}',
    "ë": r'{\"e}',
    "Ê": r"{\^E}",
    "ê": r"{\^e}",
    "Í": r"{\'I}",
    "í": r"{\'i}",
    "Î": r"{\^I}",
    "î": r"{\^i}",
    "Ï": r'{\"I}',
    "ï": r'{\"i}',
    "Ó": r"{\'O}",
    "ó": r"{\'o}",
    "Ò": r"{\`O}",
    "ò": r"{\`o}",
    "Ô": r"{\^O}",
    "ô": r"{\^o}",
    "Ö": r'{\"O}',
    "ö": r'{\"o}',
    "Ú": r"{\'U}",
    "ú": r"{\'u}",
    "Ù": r"{\`U}",
    "ù": r"{\`u}",
    "Ü": r'{\"U}',
    "ü": r'{\"u}',
    "Ý": r"{\'Y}",
    "ý": r"{\'y}",
    "Ć": r"{\'C}",
    "ć": r"{\'c}",
    "Č": r"{\v{C}}",
    "č": r"{\v{c}}",
    "Ç": r"{\c{C}}",
    "ç": r"{\c{c}}",
    "Ğ": r"{\u{G}}",
    "ğ": r"{\u{g}}",
    "İ": r"{\.{I}}",
    "ı": r"{\i}",
    "Ł": r"{\L}",
    "ł": r"{\l}",
    "Ń": r"{\'N}",
    "ń": r"{\'n}",
    "Ñ": r"{\~N}",
    "ñ": r"{\~n}",
    "Š": r"{\v{S}}",
    "š": r"{\v{s}}",
    "Ş": r"{\c{S}}",
    "ş": r"{\c{s}}",
    "Ž": r"{\v{Z}}",
    "ž": r"{\v{z}}",
    "Ő": r"{\H{O}}",
    "ő": r"{\H{o}}",
    "Ű": r"{\H{U}}",
    "ű": r"{\H{u}}",
    "Ř": r"{\v{R}}",
    "ř": r"{\v{r}}",
    "Ě": r"{\v{E}}",
    "ě": r"{\v{e}}",
    "Ů": r"{\r{U}}",
    "ů": r"{\r{u}}",
    "Ą": r"{\k{A}}",
    "ą": r"{\k{a}}",
    "Ę": r"{\k{E}}",
    "ę": r"{\k{e}}",
    "Ś": r"{\'S}",
    "ś": r"{\'s}",
    "Ź": r"{\'Z}",
    "ź": r"{\'z}",
    "Ż": r"{\.{Z}}",
    "ż": r"{\.{z}}",
    "Ă": r"{\u{A}}",
    "ă": r"{\u{a}}",
    "Ș": r"{\c{S}}",
    "ș": r"{\c{s}}",
    "Ț": r"{\c{T}}",
    "ț": r"{\c{t}}",
    "Ø": r"{\O}",
    "ø": r"{\o}",
    "Å": r"{\AA}",
    "å": r"{\aa}",
    "Æ": r"{\AE}",
    "æ": r"{\ae}",
    "ß": r"{\ss}",
    "Ã": r"{\~A}",
    "ã": r"{\~a}",
    "Õ": r"{\~O}",
    "õ": r"{\~o}",
    "Đ": r"{\DJ}",
    "đ": r"{\dj}",
    "Ð": r"{\DH}",
    "ð": r"{\dh}",
    "α": r"$\alpha$",
    "β": r"$\beta$",
    "γ": r"$\gamma$",
    "δ": r"$\delta$",
    "µ": r"$\mu$",
    "μ": r"$\mu$",
    "ν": r"$\nu$",
    "π": r"$\pi$",
    "×": r"$\times$",
    "±": r"$\pm$",
    "≥": r"$\ge$",
    "≤": r"$\le$",
    "→": r"$\rightarrow$",
    "°": r"$^\circ$",
    "−": "-",
    "·": ".",
    "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4", "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
    "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9",
    "⁻": "-", "⁺": "+",
    "\u2013": "--",
    "\u2014": "---",
    "\u2018": "'",
    "\u2019": "'",
    "\u201c": "``",
    "\u201d": "''",
    "\u00a0": " ",
    "\u2009": " ",
    "\u202f": " ",
}


def _escape_bibtex_text(text: str) -> str:
    """Escape LaTeX-sensitive characters and convert all Unicode to portable 7-bit ASCII LaTeX."""
    out: List[str] = []
    for ch in text:
        if ch == "\\":
            out.append(r"\textbackslash{}")
        elif ch == "{":
            out.append(r"\{")
        elif ch == "}":
            out.append(r"\}")
        elif ch == "&":
            out.append(r"\&")
        elif ch == "%":
            out.append(r"\%")
        elif ch == "#":
            out.append(r"\#")
        elif ch == "_":
            out.append(r"\_")
        elif ch == "$":
            out.append(r"\$")
        elif ch == "~":
            out.append(r"\textasciitilde{}")
        elif ch == "^":
            out.append(r"\textasciicircum{}")
        elif ch in _LATEX_DIACRITICS:
            out.append(_LATEX_DIACRITICS[ch])
        elif ord(ch) < 128:
            out.append(ch)
        else:
            # NFKD ASCII fallback guarantees 100% portable 7-bit ASCII BibTeX output
            decomposed = "".join(c for c in unicodedata.normalize("NFKD", ch) if ord(c) < 128)
            if decomposed:
                out.append(decomposed)
    return "".join(out)


def _format_bibtex_pages(pages: str) -> str:
    m = PAGE_RANGE_RE.fullmatch(pages.strip())
    if m:
        return f"{m.group(1)}--{m.group(2)}"
    return _escape_bibtex_text(pages)


def export_bibtex(source_ids: Optional[Sequence[str]] = None, export_all: bool = False) -> Dict[str, Any]:
    """Generate deterministic, portable ASCII BibTeX entries for requested active-SCIE source IDs."""
    kb, canon_sha, _ = load_kb()
    sources_by_id = {s["id"]: s for s in kb["sources"]}

    if export_all:
        selected_ids = list(sources_by_id.keys())
    else:
        if not isinstance(source_ids, (list, tuple)):
            raise ValueError("source_ids must be a list of verified KB source identifiers.")
        selected_ids = []
        seen: Set[str] = set()
        for sid in source_ids:
            if type(sid) is not str or sid not in sources_by_id:
                raise ValueError("Unknown biomass KB source_id: %r" % (sid,))
            if sid not in seen:
                seen.add(sid)
                selected_ids.append(sid)

    selected_ids.sort(key=lambda sid: (sources_by_id[sid]["year"], sources_by_id[sid]["cite_key"], sid))

    lines = [
        f"% EZFTIR Verified Active-SCIE Biomass FTIR Reading Database ({kb['meta']['kb_id']} v{kb['meta']['kb_version']})",
        f"% Canonical KB SHA-256: {canon_sha}",
        f"% Entries exported: {len(selected_ids)} (strictly active-SCIE peer-reviewed biomass FTIR literature)",
        "",
    ]

    for sid in selected_ids:
        s = sources_by_id[sid]
        etype = s.get("entry_type", "article")
        authors_str = " and ".join(_escape_bibtex_text(a) for a in s["authors"])
        title_str = _escape_bibtex_text(s["title"])
        journal_str = _escape_bibtex_text(s["journal"])
        journal_field = "booktitle" if etype == "incollection" else "journal"

        lines.append(f"@{etype}{{{s['cite_key']},")
        lines.append(f"  author    = {{{authors_str}}},")
        lines.append(f"  title     = {{{{{title_str}}}}},")
        lines.append(f"  {journal_field:<9s} = {{{journal_str}}},")
        if s.get("editor"):
            lines.append(f"  editor    = {{{_escape_bibtex_text(str(s['editor']))}}},")
        if s.get("publisher"):
            lines.append(f"  publisher = {{{_escape_bibtex_text(str(s['publisher']))}}},")
        lines.append(f"  year      = {{{s['year']}}},")
        if s.get("volume"):
            lines.append(f"  volume    = {{{_escape_bibtex_text(str(s['volume']))}}},")
        if s.get("issue"):
            lines.append(f"  number    = {{{_escape_bibtex_text(str(s['issue']))}}},")
        if s.get("pages"):
            lines.append(f"  pages     = {{{_format_bibtex_pages(str(s['pages']))}}},")
        lines.append(f"  doi       = {{{s['doi']}}},")
        lines.append(
            f"  note      = {{EZFTIR SCIE Biomass KB v{kb['meta']['kb_version']}; verification\\_tier={_escape_bibtex_text(s['verification_tier'])}}}"
        )
        lines.append("}")
        lines.append("")

    return {
        "kb_id": kb["meta"]["kb_id"],
        "kb_version": kb["meta"]["kb_version"],
        "kb_sha256": canon_sha,
        "count": len(selected_ids),
        "source_ids": selected_ids,
        "bibtex": "\n".join(lines),
    }
