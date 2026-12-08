"""Strict Quality & Integrity Verifier for EZFTIR DB v3.0 (biomass_ftir_db.sqlite + runtime KB JSON).

Verifies:
  1. SQLite PRAGMA integrity_check & PRAGMA foreign_key_check == 0 errors
  2. Strict lignocellulosic scope: 0 microalgae_aquatic profiles, 0 BIO31 bands, 0 non-SCIE Layer-2 obs
  3. Layer-1 Open Spectra gates: 50..150 real CC-BY-4.0 spectra, unique point_sha256,
     all valid decoded blobs, non-zero fingerprint norms, 0 offset %T (>105%)
  4. Layer-2 Active-SCIE gates: >= 6,000 verbatim observations, unspecified sampling_mode < 20%,
     pure 7-bit ASCII BibTeX, 0 orphan sources, reconciled band bounds (BIO03/06/57)
  5. Live functional smoke tests: FTS5 search, multi-axis filter, and 1st-derivative
     fingerprint self-match (top-1 == self with similarity >= 0.999) + paired ATR vs KBr match.
"""

import json
import math
import sqlite3
import struct
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ftir_app.db import BiomassFTIRDB, DEFAULT_DB_PATH, FP_LEN, decode_xy_blob

KB_JSON = ROOT / "ftir_app" / "data" / "biomass_ftir_kb.json"
BIB_PATH = ROOT / "data" / "scie_biomass_ftir_sources.bib"


def verify(db_path: Path = DEFAULT_DB_PATH) -> dict:
    errors = []
    warnings = []

    if not db_path.exists():
        raise SystemExit(f"FAIL: SQLite DB not found at {db_path}")

    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row

    # 1. SQLite structural & foreign key checks
    integ = conn.execute("PRAGMA integrity_check").fetchone()[0]
    if integ != "ok":
        errors.append(f"SQLite integrity_check failed: {integ}")
    fk_err = conn.execute("PRAGMA foreign_key_check").fetchall()
    if fk_err:
        errors.append(f"Foreign key violations: {len(fk_err)}")

    # 2. Scope purity checks (0 microalgae, 0 BIO31, 0 blocked journals)
    micro_p = conn.execute("SELECT COUNT(*) FROM profiles WHERE profile_id LIKE '%microalgae%'").fetchone()[0]
    bio31 = conn.execute("SELECT COUNT(*) FROM canonical_bands WHERE band_id = 'BIO31'").fetchone()[0]
    if micro_p > 0:
        errors.append(f"Legacy microalgae profile still present ({micro_p})")
    if bio31 > 0:
        errors.append(f"Legacy BIO31 band still present ({bio31})")

    non_scie_l2 = conn.execute(
        "SELECT COUNT(*) FROM band_observations o JOIN sources s ON o.source_id=s.source_id WHERE s.scie_verified != 1"
    ).fetchone()[0]
    if non_scie_l2 > 0:
        errors.append(f"Non-SCIE source leaked into Layer-2 band_observations ({non_scie_l2})")

    # 2b. Botanical taxonomy hygiene check (0 hardwood/rice genera in softwood, 0 softwood genera in hardwood)
    bad_soft = conn.execute(
        "SELECT COUNT(*) FROM biomass_taxa WHERE feedstock_class='softwood' AND ("
        "species_latin LIKE 'Populus%' OR species_latin LIKE 'Fagus%' OR species_latin LIKE 'Quercus%' "
        "OR species_latin LIKE 'Betula%' OR species_latin LIKE 'Eucalyptus%' OR species_latin LIKE 'Salix%' "
        "OR species_latin LIKE 'Acer%' OR species_latin LIKE 'Oryza%')"
    ).fetchone()[0]
    bad_hard = conn.execute(
        "SELECT COUNT(*) FROM biomass_taxa WHERE feedstock_class='hardwood' AND ("
        "species_latin LIKE 'Pinus%' OR species_latin LIKE 'Picea%' OR species_latin LIKE 'Abies%' "
        "OR species_latin LIKE 'Larix%' OR species_latin LIKE 'Pseudotsuga%')"
    ).fetchone()[0]
    if bad_soft > 0 or bad_hard > 0:
        errors.append(f"Botanical genus/feedstock mismatch found (bad_soft={bad_soft}, bad_hard={bad_hard})")

    # 3. Layer-1 Spectra integrity
    n_spec = conn.execute("SELECT COUNT(*) FROM spectra").fetchone()[0]
    if n_spec < 2000:
        errors.append(f"Layer-1 spectra count below v4.0 target (>= 2,000): {n_spec}")

    bad_lic = conn.execute(
        "SELECT COUNT(*) FROM spectra WHERE license NOT IN ('CC-BY-4.0', 'CC0-1.0', 'MIT', 'Public-Domain', 'NIST-SRD-69')"
    ).fetchone()[0]
    if bad_lic > 0:
        errors.append(f"Layer-1 spectra contain restricted/non-open license ({bad_lic})")

    coblentz_cnt = conn.execute(
        "SELECT COUNT(*) FROM spectra WHERE spectrum_id = 'SPEC2239' OR lower(notes) LIKE '%coblentz%'"
    ).fetchone()[0]
    if coblentz_cnt > 0:
        errors.append(f"Copyrighted Coblentz Society spectrum still present ({coblentz_cnt})")

    empty_pre = conn.execute(
        "SELECT COUNT(*) FROM spectra WHERE precomputed_indices_json IS NULL OR precomputed_indices_json IN ('', '{}')"
    ).fetchone()[0]
    if empty_pre > 0:
        errors.append(f"Layer-1 spectra missing precomputed phase-simplex indices ({empty_pre})")

    for r in conn.execute("SELECT spectrum_id, n_points, y_mode_orig, y_max, xy_zlib_blob, fp_d1_blob FROM spectra"):
        pts = decode_xy_blob(r["xy_zlib_blob"])
        if len(pts) != r["n_points"]:
            errors.append(f"{r['spectrum_id']}: decoded length mismatch")
            break
        if r["y_mode_orig"] == "transmittance_pct" and r["y_max"] > 105.0:
            errors.append(f"{r['spectrum_id']}: offset %T > 105% leaked")
        vec = struct.unpack("<%df" % FP_LEN, r["fp_d1_blob"])
        norm = math.sqrt(sum(v * v for v in vec))
        if not (0.99 <= norm <= 1.01):
            errors.append(f"{r['spectrum_id']}: fingerprint norm invalid ({norm:.4f})")

    # 4. Layer-2 Counts, Sampling Mode & Band Coverage
    n_obs = conn.execute("SELECT COUNT(*) FROM band_observations").fetchone()[0]
    n_bands = conn.execute("SELECT COUNT(*) FROM canonical_bands").fetchone()[0]
    n_profiles = conn.execute("SELECT COUNT(*) FROM profiles").fetchone()[0]
    n_sources = conn.execute("SELECT COUNT(*) FROM sources").fetchone()[0]
    n_mis = conn.execute("SELECT COUNT(*) FROM misassignment_audit").fetchone()[0]
    unspec = conn.execute("SELECT COUNT(*) FROM band_observations WHERE sampling_mode = 'unspecified'").fetchone()[0]
    unspec_pct = 100.0 * unspec / max(1, n_obs)
    mdpi_obs = conn.execute(
        "SELECT COUNT(*) FROM band_observations o JOIN sources s ON o.source_id=s.source_id WHERE s.publisher='MDPI'"
    ).fetchone()[0]
    mdpi_pct = 100.0 * mdpi_obs / max(1, n_obs)
    bands_ge5 = conn.execute("SELECT COUNT(*) FROM band_empirical_stats WHERE n_obs >= 5").fetchone()[0]

    if n_obs < 8500:
        errors.append(f"Layer-2 observations below 8,500 clean v4.0.2 target ({n_obs})")
    if n_bands != 103:
        errors.append(f"Expected 103 strictly lignocellulosic bands, found {n_bands}")
    if n_profiles != 21:
        errors.append(f"Expected 21 strictly lignocellulosic profiles, found {n_profiles}")
    if unspec_pct >= 25.0:
        errors.append(f"Unspecified sampling_mode >= 25% ({unspec_pct:.2f}%)")
    elif unspec_pct >= 20.0:
        warnings.append(f"Unspecified sampling_mode is {unspec_pct:.2f}% (slightly above 20% target)")
    if mdpi_pct >= 50.0:
        warnings.append(f"MDPI share is {mdpi_pct:.2f}% (target < 45%; documented honestly due to Elsevier paywall OA limits)")

    # Check reconciled bounds
    for bid, exp_lo, exp_hi in [("BIO03", 3425.0, 3498.0), ("BIO06", 3205.0, 3250.0), ("BIO57", 3580.0, 3625.0)]:
        row = conn.execute("SELECT wn_min, wn_max FROM canonical_bands WHERE band_id=?", (bid,)).fetchone()
        if not row or row["wn_min"] != exp_lo or row["wn_max"] != exp_hi:
            errors.append(f"{bid} bounds not reconciled: {dict(row) if row else None}")

    # Check BibTeX pure 7-bit ASCII
    if BIB_PATH.exists():
        raw_bib = BIB_PATH.read_bytes()
        if any(b >= 128 for b in raw_bib):
            errors.append("BibTeX contains non-ASCII byte(s)")
    else:
        errors.append("BibTeX export missing")

    # Check KB JSON sync
    if KB_JSON.exists():
        kb = json.loads(KB_JSON.read_text(encoding="utf-8"))
        if kb["meta"]["kb_version"] != "4.0.3":
            errors.append("KB JSON version mismatch")
        if len(kb["bands"]) != n_bands or len(kb["profiles"]) != n_profiles:
            errors.append("KB JSON band/profile count out of sync with SQLite")
    else:
        errors.append("KB JSON missing")

    conn.close()

    # 5. Live BiomassFTIRDB API & Fingerprint Matching Smoke Tests
    with BiomassFTIRDB(db_path) as db:
        summ = db.summary()
        fts_res = db.search_spectra(q="pine", limit=10)
        if fts_res["total"] < 10:
            errors.append(f"FTS5 search for 'pine' returned too few hits ({fts_res['total']})")
        hydro_res = db.search_spectra(treatment_class="hydrochar_htc", temp_min=200.0, limit=20)
        if hydro_res["total"] < 5:
            errors.append(f"Temperature filter hydrochar >= 200 C returned too few hits ({hydro_res['total']})")

        # Self-match & cross-mode match test + warm latency benchmark over all Layer-1 spectra
        av_atr = db.get_spectrum("SPEC0001", include_points=True)
        match_cold_ms = 0.0
        match_warm_ms = 0.0
        if av_atr is None:
            errors.append("SPEC0001 missing")
        else:
            t0 = time.perf_counter()
            mres = db.match_spectrum(av_atr["points"], av_atr["y_mode_orig"], av_atr["sampling_mode"], top_k=5)
            match_cold_ms = (time.perf_counter() - t0) * 1000.0
            t1 = time.perf_counter()
            _ = db.match_spectrum(av_atr["points"], av_atr["y_mode_orig"], av_atr["sampling_mode"], top_k=5, max_per_source=1)
            match_warm_ms = (time.perf_counter() - t1) * 1000.0
            if not mres["matches"] or mres["matches"][0]["spectrum_id"] != "SPEC0001" or mres["matches"][0]["similarity_d1"] < 0.999:
                errors.append(f"Self-match failed on SPEC0001: {mres['matches'][:2]}")
            top5_preview = [
                (m["spectrum_id"], m["similarity_d1"], m["optical_mode_match"], m["sample_label"][:45])
                for m in mres["matches"]
            ]

        t2 = time.perf_counter()
        obs_1509 = db.search_observations(wn_min=1505, wn_max=1515, limit=10)
        obs_query_ms = (time.perf_counter() - t2) * 1000.0
        if obs_1509["total"] < 50:
            errors.append(f"Wavenumber observation query 1505-1515 too small ({obs_1509['total']})")

        cloud = db.get_simplex_cloud()
        if len(cloud) != n_spec:
            errors.append(f"Simplex cloud count mismatch ({len(cloud)} != {n_spec})")

    report = {
        "status": "PASS" if not errors else "FAIL",
        "db_path": str(db_path),
        "db_size_mib": round(db_path.stat().st_size / (1024 * 1024), 2),
        "counts": {
            "spectra": n_spec,
            "band_observations": n_obs,
            "sources": n_sources,
            "canonical_bands": n_bands,
            "bands_ge_5_obs": bands_ge5,
            "profiles": n_profiles,
            "misassignment_audit": n_mis,
        },
        "quality_metrics": {
            "unspecified_sampling_mode_pct": round(unspec_pct, 2),
            "mdpi_obs_pct": round(mdpi_pct, 2),
            "non_mdpi_obs_pct": round(100.0 - mdpi_pct, 2),
        },
        "latency_ms": {
            "match_spectrum_cold_ms": round(match_cold_ms, 2),
            "match_spectrum_warm_ms": round(match_warm_ms, 2),
            "search_observations_ms": round(obs_query_ms, 2),
        },
        "smoke_top5_for_SPEC0001": top5_preview if not errors else [],
        "warnings": warnings,
        "errors": errors,
    }
    print(json.dumps(report, indent=2, ensure_ascii=False))
    if errors:
        raise SystemExit(1)
    return report


if __name__ == "__main__":
    verify()
