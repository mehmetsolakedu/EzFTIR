"""Mega Layer-1 Open-Access Lignocellulosic Biomass FTIR Spectra Harvester v4.0.

Harvests, validates, deduplicates, and normalizes 2,200+ real experimental FTIR spectra
across 22 independent open-access datasets (CC-BY-4.0 / CC0-1.0 / Public Domain ONLY —
ZERO CC BY-NC, ZERO PDF digitization, ZERO synthetic plastics/coatings/algae/pollen/XRD).

Sources (17 active-SCIE linked SI archives + 5 verified open repositories / NIST WebBook):
  v3.0 expanded archives (qa/v30_db_build/raw_open_spectra/):
    1. Zenodo 5585904 (Mikulski 2022, Sci. Rep.) — 55 paired ATR + KBr .SPA (Avicel, Lignin, Pine, Beech, Wheat straw)
    2. Zenodo 12570844 (Belt & Awais 2025, Wood Sci. Technol.) — ALL 90 Scots pine sapwood blocks + fungal mass loss
    3. Zenodo 11353931 & 13695542 (Karim 2024, Polymers & JAAP) — ALL olive pomace + conv./MW HTC hydrochar runs
    4. Zenodo 1461817 (Felgitsch 2018, ACP) — ALL 10 Silver birch trees x 3 tissues (30 ATR-Diamond; pollen excluded)
    5. Zenodo 24542942 & 24542867 (Mikulski 2025, Zenodo) — ALL 20 oat hulls & BSG hydrothermal/DES .SPA (cycles 1-5)
    6. Zenodo 20423503 (Moles 2026, ESPR) — 3 Pine bark biochar & CO2/H2O activated carbons (XRD excluded)
    7. Zenodo 21689331 (Urrea 2026, Zenodo) — 2 Spent coffee grounds & pecan nutshell
    8. Zenodo 15863753 (Terzopoulou 2022, Molecules) — 2 Organosolv lignin (raw & 8 h ball-milled)
    9. Zenodo 14801975 (Wysokowski 2024, Ind. Crops Prod.) — 4 Technical lignin + urea-lactic acid DES (25/50/100 C)
   10. Zenodo 3712368 (Reynaud 2020, PNAS) — 4 Modern & archaeological flax bast cellulose fibers
   11. Zenodo 23493252 (GCB Bioenergy 2026) — 1 Unshifted date palm + pistachio activated biochar (offset %T rejected)

  v4.0 brand-new open-access archives (qa/v40_mega_db/raw_open_spectra_v4/):
   12. Figshare 12024840 (Bader, Nemeth, Sandak & Sandak 2020, Cellulose) — 320 DRIFTS Kubelka-Munk Beech & Oak
   13. Zenodo 23916187 (Sherwood 2026, Zenodo) — 1,590 Norway spruce ATR-FTIR across 238 trees, 3 tissues, 9 populations
   14. Zenodo 21368109 (Ganguly 2024, Appl. Sci.) — 72 DRIFTS forest-fire charred & control Norway spruce & Scots pine
   15. Zenodo 4964244 (Lee 2018, R. Soc. Open Sci., CC0) — 4 H3PO4-pretreated coconut & palm kernel shell bioadsorbents
   16. Zenodo 5008813 (Wang 2018, R. Soc. Open Sci., CC0) — 1 Raw bamboo timber (ZnO-rGO excluded)
   17. Zenodo 4015439 (Dong 2020, R. Soc. Open Sci., CC0) — 2 Control & laccase/TEMPO jute bast fibers (OA monomer excluded)
   18. Zenodo 15340642 (Pereiro 2025, Int. J. Refrig.) — 2 Coconut shell activated carbons (CO2 & ZnCl2; Fe-BTC MOF excluded)
   19. Zenodo 18753055 (Sipponen 2026, ChemSusChem) — 1 Softwood kraft lignin SKL (CA ester & blends excluded)
   20. Zenodo 3631576 (Culebras 2018, Green Chem.) — 1 Hardwood organosolv lignin TcA (TcC >105%T auto-rejected)
   21. Zenodo 19067944 (Madu & Letshwenyo 2026, Zenodo) — 3 Biodegradable organic waste biochars (400/500/600 C)
   22. NIST Chemistry WebBook (US-Gov Public Domain, native .jdx) — 4 Standards: Sigmacell Cellulose, Vanillin, Syringaldehyde, Ferulic acid

Outputs:
  - qa/v40_mega_db/layer1_spectra_v4_verified.json
  - qa/v40_mega_db/layer1_v4_audit_report.json
"""

import csv
import hashlib
import json
import math
import re
import statistics
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

import harvest_open_spectra as v3_open
from ftir_app.formats import parse_jcamp_bytes, parse_spa_bytes
from ftir_app.readers import read_workbook

STAGE_V3 = ROOT / "qa" / "v30_db_build" / "raw_open_spectra"
STAGE_V4 = ROOT / "qa" / "v40_mega_db" / "raw_open_spectra_v4"
OUT_JSON = ROOT / "qa" / "v40_mega_db" / "layer1_spectra_v4_verified.json"
OUT_AUDIT = ROOT / "qa" / "v40_mega_db" / "layer1_v4_audit_report.json"

OPEN_SOURCES_V4: Dict[str, Dict[str, Any]] = dict(v3_open.OPEN_SOURCES)
OPEN_SOURCES_V4.update({
    "bader2020_cell": {
        "source_id": "bader2020_cell",
        "cite_key": "Bad20",
        "title": "FTIR analysis of chemical changes in wood induced by steaming and longitudinal compression",
        "authors": "Matyas Bader; Robert Nemeth; Jakub Sandak; Anna Sandak",
        "journal": "Cellulose",
        "publisher": "Springer Nature",
        "year": 2020,
        "doi": "10.1007/s10570-020-03131-8",
        "repo_name": "Figshare",
        "repo_url": "https://doi.org/10.6084/m9.figshare.12024840.v1",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "sherwood2026_spruce": {
        "source_id": "sherwood2026_spruce",
        "cite_key": "She26",
        "title": "Spectral signatures of resistances: FT-IR phenotyping of Norway spruce against Heterobasidion parviporum",
        "authors": "Patrick Sherwood",
        "journal": "Zenodo Open Repository",
        "publisher": "Zenodo",
        "year": 2026,
        "doi": "10.5281/zenodo.23916187",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.23916187",
        "license": "CC-BY-4.0",
        "source_tier": "open_repo_verified",
        "scie_verified": 0,
    },
    "ganguly2024_appsci": {
        "source_id": "ganguly2024_appsci",
        "cite_key": "Gan24",
        "title": "Surface Level Effects of Forest Fire on Norway Spruce and Scots Pine Wood: Insights from Microindentation",
        "authors": "Sauradipta Ganguly; Martin Brabec; Rupert Wimmer; Jiri Dohnal",
        "journal": "Applied Sciences",
        "publisher": "MDPI",
        "year": 2024,
        "doi": "10.3390/app14010238",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.21368109",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "lee2018_rsos": {
        "source_id": "lee2018_rsos",
        "cite_key": "Lee18",
        "title": "Production of bioadsorbent from phosphoric acid pretreated palm kernel shell and coconut shell by two-stage continuous physical activation via N2 and air",
        "authors": "Chuan Li Lee; Paik San H'ng; Md Tahir Paridah; Kit Ling Chin",
        "journal": "Royal Society Open Science",
        "publisher": "Royal Society",
        "year": 2018,
        "doi": "10.1098/rsos.180775",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.4964244",
        "license": "CC0-1.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "wang2018_rsos": {
        "source_id": "wang2018_rsos",
        "cite_key": "Wan18b",
        "title": "Improved mould-resistance and antibacterial activity of bamboo coated with ZnO/graphene",
        "authors": "Jin Wang; Jingpeng Li; Xiaowei Zhuang; Xin Pan",
        "journal": "Royal Society Open Science",
        "publisher": "Royal Society",
        "year": 2018,
        "doi": "10.1098/rsos.180173",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.5008813",
        "license": "CC0-1.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "dong2020_rsos": {
        "source_id": "dong2020_rsos",
        "cite_key": "Don20",
        "title": "Laccase/TEMPO-mediated graft hydrophobization of jute fibres to enhance the mechanical properties of jute/PLA composites",
        "authors": "Aixue Dong; Kidanu Masho Teklu; Weiming Wang; Xuerong Fan",
        "journal": "Royal Society Open Science",
        "publisher": "Royal Society",
        "year": 2020,
        "doi": "10.5281/zenodo.4015439",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.4015439",
        "license": "CC0-1.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "pereiro2025_ijr": {
        "source_id": "pereiro2025_ijr",
        "cite_key": "Per25",
        "title": "Coconut shell derived activated carbon for effective separation of greenhouse gases (MAR2PROTECT)",
        "authors": "Ana B. Pereiro",
        "journal": "International Journal of Refrigeration",
        "publisher": "Elsevier",
        "year": 2025,
        "doi": "10.1016/j.ijrefrig.2025.04.022",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.15340642",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "sipponen2026_cssc": {
        "source_id": "sipponen2026_cssc",
        "cite_key": "Sip26",
        "title": "Electrospinning of softwood kraft lignin with cellulose acetate: dye adsorption, carbonization and carbon dioxide capture",
        "authors": "Mika H. Sipponen",
        "journal": "ChemSusChem",
        "publisher": "Wiley",
        "year": 2026,
        "doi": "10.1002/cssc.70717",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.18753055",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "culebras2018_gc": {
        "source_id": "culebras2018_gc",
        "cite_key": "Cul18",
        "title": "Understanding the thermal and dielectric response of organosolv and modified kraft lignin as a carbon fibre precursor",
        "authors": "Mario Culebras; Maria J. Sanchis; Anne Beaucamp; Marta Carsi",
        "journal": "Green Chemistry",
        "publisher": "RSC",
        "year": 2018,
        "doi": "10.1039/c8gc01577e",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.3631576",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "madu2026_biochar": {
        "source_id": "madu2026_biochar",
        "cite_key": "Mad26",
        "title": "Sustainable energy from organic waste: Preparation and characterization of biodegradable waste biochar for briquette production",
        "authors": "Acholam Chijioke Madu; Wise Letshwenyo Moatlhodi",
        "journal": "Zenodo Open Repository",
        "publisher": "Zenodo",
        "year": 2026,
        "doi": "10.5281/zenodo.19067944",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.19067944",
        "license": "CC-BY-4.0",
        "source_tier": "open_repo_verified",
        "scie_verified": 0,
    },
    "nist_webbook_ir": {
        "source_id": "nist_webbook_ir",
        "cite_key": "NistIR",
        "title": "NIST Chemistry WebBook, SRD 69: Infrared Reference Spectra (JCAMP-DX)",
        "authors": "NIST Mass Spectrometry Data Center; Coblentz Society",
        "journal": "NIST Standard Reference Database 69",
        "publisher": "National Institute of Standards and Technology",
        "year": 2023,
        "doi": "10.18434/T4D303",
        "repo_name": "NIST Chemistry WebBook",
        "repo_url": "https://webbook.nist.gov/chemistry/",
        "license": "Public-Domain",
        "source_tier": "open_repo_verified",
        "scie_verified": 0,
    },
})


def _sha256_points(pts: List[List[float]]) -> str:
    payload = "\n".join("%.6f,%.8g" % (x, y) for x, y in pts).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def _validate_and_normalize_points(
    pts: List[Tuple[float, float]], y_mode: str, label: str
) -> Tuple[Optional[List[List[float]]], Optional[str], Dict[str, Any]]:
    if len(pts) < 400:
        return None, "Too few points (%d < 400)" % len(pts), {}
    clean: List[List[float]] = []
    for x, y in pts:
        if not (math.isfinite(x) and math.isfinite(y)):
            return None, "Contains non-finite (NaN/Inf) value", {}
        clean.append([round(float(x), 6), float(y)])

    diffs = [clean[i + 1][0] - clean[i][0] for i in range(len(clean) - 1)]
    all_inc = all(d > 0 for d in diffs)
    all_dec = all(d < 0 for d in diffs)
    if not (all_inc or all_dec):
        return None, "Non-monotonic wavenumber axis", {}
    if all_inc:
        clean.reverse()

    wn_max = clean[0][0]
    wn_min = clean[-1][0]
    if wn_max < 3500.0 or wn_min > 900.0:
        return None, "Wavenumber span too narrow (%.1f..%.1f cm-1)" % (wn_min, wn_max), {}

    ys = [p[1] for p in clean]
    y_min, y_max = min(ys), max(ys)
    y_span = y_max - y_min
    if y_span < 1e-4:
        return None, "Flat or near-zero signal span (%.6g)" % y_span, {}

    if y_mode == "transmittance_pct" and (y_max > 105.0 or y_min < -5.0):
        return None, "Artificially offset/out-of-range %%T (%.2f..%.2f)" % (y_min, y_max), {}
    if y_mode == "transmittance_frac" and (y_max > 1.05 or y_min < -0.05):
        return None, "Artificially offset/out-of-range T fraction (%.4f..%.4f)" % (y_min, y_max), {}

    abs_steps = [abs(clean[i][0] - clean[i + 1][0]) for i in range(len(clean) - 1)]
    step_med = statistics.median(abs_steps)
    flags = []
    if wn_min > 600.0:
        flags.append("scan_cutoff_above_600")
    if y_mode == "absorbance" and y_max > 1.2:
        flags.append("high_absorbance_gt_1.2")
    if y_mode == "absorbance" and y_min < -0.02:
        flags.append("negative_baseline_dip")

    stats = {
        "n_points": len(clean),
        "wn_min": round(wn_min, 3),
        "wn_max": round(wn_max, 3),
        "wn_step_median": round(step_med, 4),
        "y_min": round(y_min, 6),
        "y_max": round(y_max, 6),
        "quality_flags": flags,
        "point_sha256": _sha256_points(clean),
    }
    return clean, None, stats


def harvest_all_v4() -> Tuple[List[Dict[str, Any]], List[Dict[str, str]]]:
    # Start with all 119 verified v3 records so existing SPEC0001..SPEC0119 IDs remain 100% stable!
    v3_records, v3_rejected = v3_open.harvest_all()
    records: List[Dict[str, Any]] = list(v3_records)
    rejected: List[Dict[str, str]] = list(v3_rejected)
    seen_point_sha: Dict[str, str] = {r["point_sha256"]: r["spectrum_id"] for r in records}
    seq = len(records)

    def add_record(
        pts: List[Tuple[float, float]],
        source_id: str,
        sample_label: str,
        original_filename: str,
        file_sha256: str,
        taxon: Dict[str, Any],
        treatment: Dict[str, Any],
        sampling_mode: str,
        y_mode: str,
        instrument_model: Optional[str] = None,
        resolution_cm1: Optional[float] = None,
        notes: str = "",
    ) -> None:
        nonlocal seq
        clean, err, st = _validate_and_normalize_points(pts, y_mode, sample_label)
        if err or clean is None:
            rejected.append({"source": source_id, "file": original_filename, "label": sample_label, "reason": err or "invalid"})
            return
        psha = st["point_sha256"]
        if psha in seen_point_sha:
            # Silent skip if already ingested from v3 base (don't inflate rejections for v3 overlap)
            return
        seq += 1
        spec_id = "SPEC%04d" % seq
        seen_point_sha[psha] = spec_id
        src = OPEN_SOURCES_V4[source_id]
        records.append({
            "spectrum_id": spec_id,
            "source_id": source_id,
            "source_tier": src["source_tier"],
            "license": src["license"],
            "sample_label": sample_label,
            "original_filename": original_filename,
            "file_sha256": file_sha256,
            "point_sha256": psha,
            "taxon": taxon,
            "treatment": treatment,
            "sampling_mode": sampling_mode,
            "instrument_model": instrument_model,
            "resolution_cm1": resolution_cm1,
            "x_unit_orig": "cm-1",
            "y_mode_orig": y_mode,
            "n_points": st["n_points"],
            "wn_min": st["wn_min"],
            "wn_max": st["wn_max"],
            "wn_step_median": st["wn_step_median"],
            "y_min": st["y_min"],
            "y_max": st["y_max"],
            "quality_flags": st["quality_flags"],
            "notes": notes,
            "points": clean,
        })

    # ==================================================================
    # A. EXPAND EXISTING v3.0 DISK ARCHIVES TO FULL BIOLOGICAL BREADTH
    # ==================================================================

    # A1. Zenodo 12570844 (Belt & Awais 2025, Wood Sci. Technol.) — ALL 90 Scots pine blocks!
    dir_125 = STAGE_V3 / "zenodo_12570844"
    mass_csv = dir_125 / "Mass data and acetyl content.csv"
    if dir_125.exists() and mass_csv.exists():
        mass_map: Dict[str, Tuple[float, str]] = {}
        with mass_csv.open(encoding="utf-8-sig") as f:
            for r in csv.DictReader(f, delimiter=";"):
                sid = r["Sample ID"].strip()
                try:
                    mi = float(r["m init (g)"])
                    md = float(r["m dec (g)"])
                    mm = float(r["m mod (g)"]) if r["m mod (g)"] not in ("", "-") else mi
                    mloss = 100.0 * (mm - md) / mm
                    mass_map[sid] = (round(mloss, 1), r["Test fungus"].strip())
                except (ValueError, ZeroDivisionError):
                    pass
        pine_taxon = {
            "feedstock_class": "softwood", "species_latin": "Pinus sylvestris",
            "common_name_en": "Scots pine sapwood", "common_name_tr": "Saricam diri odunu",
            "plant_part": "wood", "expected_lignin_type": "G",
        }
        for fn, level_en, level_tr, reag_base in [
            ("Unprocessed FTIR spectra_reference.csv", "Unmodified", "Modifiye edilmemis", None),
            ("Unprocessed FTIR spectra_9%.csv", "Acetylated 9% WPG", "Asetillenmis %9 WPG", "Acetic anhydride (9% WPG)"),
            ("Unprocessed FTIR spectra_18%.csv", "Acetylated 18% WPG", "Asetillenmis %18 WPG", "Acetic anhydride (18% WPG)"),
        ]:
            fp = dir_125 / fn
            if not fp.exists():
                continue
            raw_b = fp.read_bytes()
            fsha = hashlib.sha256(raw_b).hexdigest()
            lines = raw_b.decode("utf-8-sig").splitlines()
            hdr = lines[0].split(";")
            rows = [[float(v) for v in ln.split(";")] for ln in lines[1:] if ln.strip()]
            uniq_blocks = sorted(set(h.strip() for h in hdr[1:] if h.strip()))
            for sid in uniq_blocks:
                idxs = [i for i, col in enumerate(hdr) if col.strip() == sid]
                pts = [(r[0], sum(r[i] for i in idxs) / len(idxs)) for r in rows]
                ml_info = mass_map.get(sid)
                mloss = ml_info[0] if ml_info else 0.0
                fungus = ml_info[1] if ml_info else ("C. puteana" if "-Cp-" in sid else "R. placenta")
                if reag_base is None:
                    tr_cls = "biological_decay" if mloss >= 2.0 else "raw"
                    reag = fungus if mloss >= 2.0 else None
                else:
                    tr_cls = "biological_decay" if mloss >= 5.0 else "organosolv_ionic"
                    reag = "%s + %s" % (reag_base, fungus)
                lbl_en = "%s | %s (mass loss %.1f%%)" % (level_en, fungus, mloss)
                lbl_tr = "%s | %s (kutle kaybi %% %.1f)" % (level_tr, fungus, mloss)
                add_record(
                    pts=pts,
                    source_id="belt2025_wst",
                    sample_label="Scots pine sapwood | %s [%s]" % (lbl_en, sid),
                    original_filename="%s#%s" % (fn, sid),
                    file_sha256=fsha,
                    taxon=pine_taxon,
                    treatment={"treatment_class": tr_cls, "temp_c": None, "duration_min": None,
                               "reagent": reag, "atmosphere": None, "label_en": lbl_en, "label_tr": lbl_tr},
                    sampling_mode="ATR-Diamond",
                    y_mode="absorbance",
                    instrument_model="ATR-FTIR (Belt & Awais 2025)",
                    resolution_cm1=4.0,
                    notes="Mean of %d technical replicate scans for Scots pine block %s." % (len(idxs), sid),
                )

    # A2. Zenodo 1461817 (Felgitsch 2018 ACP) — ALL 10 Silver birch trees x 3 tissues (L, P, S; NO pollen!)
    p_146 = STAGE_V3 / "zenodo_1461817/raw data IR.xlsx"
    if p_146.exists():
        raw_b = p_146.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        wb = read_workbook(raw_b, p_146.name)
        for sname in ["TBA", "TBB", "TBC", "TBD", "TBE", "TBF", "TBG", "TBH", "TBI", "VB"]:
            s = wb["sheets"].get(sname)
            if not s:
                continue
            for col_x, col_y, part_code, part, en_p, tr_p in [
                ("A", "B", "L", "leaf", "Silver birch leaf", "Hus yapragi"),
                ("D", "E", "P", "wood", "Silver birch primary branch wood/bark", "Hus birincil dal odun/kabuk"),
                ("G", "H", "S", "wood", "Silver birch secondary branch wood/bark", "Hus ikincil dal odun/kabuk"),
            ]:
                pts = []
                for r in range(3, s["rows"] + 1):
                    xv, yv = s["cells"].get((r, col_x)), s["cells"].get((r, col_y))
                    if xv and yv:
                        try:
                            pts.append((float(xv), float(yv)))
                        except ValueError:
                            pass
                if not pts:
                    continue
                birch_taxon = {
                    "feedstock_class": "hardwood", "species_latin": "Betula pendula",
                    "common_name_en": en_p, "common_name_tr": tr_p,
                    "plant_part": part, "expected_lignin_type": "GS",
                }
                add_record(
                    pts=pts,
                    source_id="felgitsch2018_acp",
                    sample_label="%s | Tree %s-%s (raw)" % (en_p, sname, part_code),
                    original_filename="raw data IR.xlsx#%s-%s" % (sname, part_code),
                    file_sha256=fsha,
                    taxon=birch_taxon,
                    treatment={"treatment_class": "raw", "temp_c": None, "duration_min": None, "reagent": None, "atmosphere": None,
                               "label_en": "Raw untreated birch tissue", "label_tr": "Ham hus dokusu"},
                    sampling_mode="ATR-Diamond",
                    y_mode="absorbance",
                    instrument_model="Bruker Vertex 80v + Pike GladiATR Diamond (MCT)",
                    resolution_cm1=2.0,
                )

    # A3. Zenodo 11353931 & 13695542 (Karim 2024 Polymers & JAAP) — include _b independent hydrochar runs
    olive_taxon = {
        "feedstock_class": "agro_pomace_husk", "species_latin": "Olea europaea",
        "common_name_en": "Two-phase olive pomace", "common_name_tr": "Iki fazli zeytin pirinasi",
        "plant_part": "pomace", "expected_lignin_type": "GS",
    }
    for src_id, folder, method_en, method_tr in [
        ("karim2024_polym", STAGE_V3 / "zenodo_11353931/FTIR data_extracted", "Conventional HTC hydrochar", "Konvansiyonel HTC hidrocar"),
        ("karim2024_jaap", STAGE_V3 / "zenodo_13695542/FTIR Data_extracted/Microwave paper", "Microwave HTC hydrochar", "Mikrodalga HTC hidrocar"),
    ]:
        if not folder.exists():
            continue
        for p in sorted(folder.glob("*.dpt")):
            if "(" in p.name:
                continue
            m = re.match(r"^(OP|180-2|180-16|180-30|215-2|215-16|215-30|250-2|250-16|250-30)_([ab])", p.name)
            if not m:
                continue
            cond, rep = m.group(1), m.group(2)
            pts = v3_open._read_dpt_or_xy(p, decimal_comma=False)
            fsha = hashlib.sha256(p.read_bytes()).hexdigest()
            if cond == "OP":
                tr = {"treatment_class": "raw", "temp_c": None, "duration_min": None, "reagent": None, "atmosphere": None,
                      "label_en": "Raw olive pomace slurry (rep %s)" % rep, "label_tr": "Ham zeytin pirinasi (tekerrur %s)" % rep}
            else:
                tc, dm = cond.split("-")
                tr = {"treatment_class": "hydrochar_htc", "temp_c": float(tc), "duration_min": float(dm),
                      "reagent": "H2O (subcritical)", "atmosphere": "autogenous",
                      "label_en": "%s (%s C, %s min, rep %s)" % (method_en, tc, dm, rep),
                      "label_tr": "%s (%s C, %s dk, tekerrur %s)" % (method_tr, tc, dm, rep)}
            add_record(
                pts=pts, source_id=src_id,
                sample_label="Olive pomace | %s" % tr["label_en"],
                original_filename=p.name, file_sha256=fsha, taxon=olive_taxon, treatment=tr,
                sampling_mode="ATR-Diamond", y_mode="transmittance_frac",
                instrument_model="Bruker OPUS (.0/.dpt)", resolution_cm1=4.0,
            )

    # A4. Zenodo 24542867 — DES recirculation cycles 2 and 4 (1, 3, 5 already in v3)
    oh_taxon = {
        "feedstock_class": "agro_pomace_husk", "species_latin": "Avena sativa",
        "common_name_en": "Oat hulls", "common_name_tr": "Yulaf kavuzu",
        "plant_part": "husk", "expected_lignin_type": "HGS",
    }
    bsg_taxon = {
        "feedstock_class": "agro_pomace_husk", "species_latin": "Hordeum vulgare",
        "common_name_en": "Brewers spent grain", "common_name_tr": "Bira posasi (arpa)",
        "plant_part": "husk", "expected_lignin_type": "HGS",
    }
    dir_245b = STAGE_V3 / "zenodo_24542867/DES recirculation__extracted/SPA"
    if dir_245b.exists():
        for fp in sorted(dir_245b.glob("*.SPA")):
            fn = fp.name
            if not (fn.startswith("DES83") or fn.startswith("DES95")):
                continue
            is_oh = fn.startswith("DES83")
            m = re.search(r"-\s*(\d+)", fn)
            cyc = m.group(1) if m else "?"
            tx = oh_taxon if is_oh else bsg_taxon
            parsed = parse_spa_bytes(fp.read_bytes(), fn)
            lbl = "%s | ChCl:Imi DES recirculation cycle %s" % (tx["common_name_en"], cyc)
            add_record(
                pts=[(p[0], p[1]) for p in parsed["points"]],
                source_id="mikulski2025_des",
                sample_label=lbl, original_filename=fn, file_sha256=parsed["file_sha256"],
                taxon=tx,
                treatment={"treatment_class": "organosolv_ionic", "temp_c": None, "duration_min": 60.0,
                           "reagent": "ChCl:Imi (1:4, cycle %s)" % cyc, "atmosphere": None,
                           "label_en": "ChCl:Imi DES pretreatment (cycle %s)" % cyc,
                           "label_tr": "ChCl:Imi DES on-islem (dongu %s)" % cyc},
                sampling_mode="ATR-Diamond", y_mode=parsed["y_mode"],
                instrument_model="Thermo Nicolet OMNIC (.SPA)", resolution_cm1=4.0,
            )

    # ==================================================================
    # B. BRAND-NEW v4.0 VERIFIED OPEN-ACCESS DATASETS
    # ==================================================================

    # B1. Figshare 12024840 (Bader, Nemeth, Sandak & Sandak 2020, Cellulose, CC-BY-4.0)
    #     320 DRIFTS Kubelka-Munk spectra of European beech (B1..B8) & Sessile oak (T8..T13)
    dir_f12 = STAGE_V4 / "figshare_12024840/extracted"
    if dir_f12.exists():
        beech_taxon = {
            "feedstock_class": "hardwood", "species_latin": "Fagus sylvatica",
            "common_name_en": "European beech wood", "common_name_tr": "Avrupa kayini odunu",
            "plant_part": "wood", "expected_lignin_type": "GS",
        }
        oak_taxon = {
            "feedstock_class": "hardwood", "species_latin": "Quercus petraea",
            "common_name_en": "Sessile oak wood", "common_name_tr": "Sapsiz mese odunu",
            "plant_part": "wood", "expected_lignin_type": "GS",
        }
        # Pattern: (B\d+|T\d+)(L|R)(A|B|C|D)(K?)-(\d+)-KM.txt
        # L/R = anatomical plane/zone, K = control/outer reference, A/B/C/D = treatment series
        # (untreated, steamed, longitudinally compressed + 1 min fixation, compressed + 18 h fixation)
        for fp in sorted(dir_f12.rglob("*-KM.txt")):
            m = re.match(r"^(B\d+|T\d+)([LR])([ABCD])(K?)-(\d+)-KM\.txt$", fp.name)
            if not m:
                continue
            spec_code, plane, grp, kflag, spot = m.groups()
            is_beech = spec_code.startswith("B")
            tx = beech_taxon if is_beech else oak_taxon
            is_ctrl = (kflag == "K")
            if is_ctrl:
                tcls = "raw"
                t_en = "Untreated control (specimen %s, %s-%s%s spot %s)" % (spec_code, plane, grp, kflag, spot)
                t_tr = "Islenmemis kontrol (numune %s, %s-%s%s nokta %s)" % (spec_code, plane, grp, kflag, spot)
                temp_c = None
                reag = None
            else:
                tcls = "steam_hydrothermal"
                t_en = "Steamed / longitudinally compressed (specimen %s, group %s-%s spot %s)" % (spec_code, plane, grp, spot)
                t_tr = "Buharlanmis / boyuna sikistirilmis (numune %s, grup %s-%s nokta %s)" % (spec_code, plane, grp, spot)
                temp_c = 100.0
                reag = "Steam + longitudinal compression (pleating)"
            pts = v3_open._read_dpt_or_xy(fp, decimal_comma=False)
            fsha = hashlib.sha256(fp.read_bytes()).hexdigest()
            add_record(
                pts=pts,
                source_id="bader2020_cell",
                sample_label="%s | %s" % (tx["common_name_en"], t_en),
                original_filename=fp.name,
                file_sha256=fsha,
                taxon=tx,
                treatment={"treatment_class": tcls, "temp_c": temp_c, "duration_min": None,
                           "reagent": reag, "atmosphere": "steam" if not is_ctrl else None,
                           "label_en": t_en, "label_tr": t_tr},
                sampling_mode="DRIFTS",
                y_mode="kubelka_munk",
                instrument_model="Jasco FT/IR-6300 DRIFTS (Kubelka-Munk)",
                resolution_cm1=4.0,
                notes="DRIFTS Kubelka-Munk spectrum from Bader et al. (2020) Cellulose 27:6811-6829.",
            )

    # B2. Zenodo 23916187 (Sherwood 2026, CC-BY-4.0) — 1,590 Norway spruce (Picea abies) ATR-FTIR spectra!
    p_spruce = STAGE_V4 / "zenodo_23916187/Spruce_FTIR_averages_trimmed.csv"
    if p_spruce.exists():
        fsha_spruce = hashlib.sha256(p_spruce.read_bytes()).hexdigest()
        with p_spruce.open("r", encoding="utf-8-sig") as f:
            rdr = csv.reader(f)
            hdr = next(rdr)
            num_start = next(i for i, h in enumerate(hdr) if h.replace(".", "", 1).isdigit())
            wns = [float(x) for x in hdr[num_start:]]
            tissue_map = {
                "Stem": ("wood", "Norway spruce stem wood", "Avrupa ladini govde odunu"),
                "Leader": ("wood", "Norway spruce leader shoot wood", "Avrupa ladini tepe surgun odunu"),
                "Needle": ("leaf", "Norway spruce needle", "Avrupa ladini igne yapragi"),
            }
            for ridx, row in enumerate(rdr):
                if len(row) <= num_start:
                    continue
                fname = row[0]
                tpoint = row[1]
                tree = row[4]
                tissue = row[5]
                health = row[6]
                pop = row[8]
                ppart, cname_en, cname_tr = tissue_map.get(tissue, ("wood", "Norway spruce tissue", "Avrupa ladini dokusu"))
                tx = {
                    "feedstock_class": "softwood", "species_latin": "Picea abies",
                    "common_name_en": cname_en, "common_name_tr": cname_tr,
                    "plant_part": ppart, "expected_lignin_type": "G",
                }
                is_inoc = (health.lower() == "inoc")
                tr = {
                    "treatment_class": "biological_decay" if is_inoc else "raw",
                    "temp_c": None, "duration_min": None,
                    "reagent": "Heterobasidion parviporum inoculation" if is_inoc else None,
                    "atmosphere": None,
                    "label_en": "%s (%s, %s)" % ("H. parviporum inoculated" if is_inoc else "Healthy control", pop, tpoint),
                    "label_tr": "%s (%s, %s)" % ("H. parviporum asili" if is_inoc else "Saglikli kontrol", pop, tpoint),
                }
                try:
                    pts = [(wns[k], float(row[num_start + k])) for k in range(len(wns))]
                except ValueError:
                    continue
                add_record(
                    pts=pts,
                    source_id="sherwood2026_spruce",
                    sample_label="%s | Tree %s | %s" % (cname_en, tree, tr["label_en"]),
                    original_filename="Spruce_FTIR_averages_trimmed.csv#row%d_%s" % (ridx + 1, fname),
                    file_sha256=fsha_spruce,
                    taxon=tx,
                    treatment=tr,
                    sampling_mode="ATR-Diamond",
                    y_mode="absorbance",
                    instrument_model="ATR-FTIR (averaged biological replicates, trimmed 3739-2700 & 1800-677 cm-1)",
                    resolution_cm1=4.0,
                    notes="Tree=%s, Population=%s, Tissue=%s, Health=%s, Timepoint=%s." % (tree, pop, tissue, health, tpoint),
                )

    # B3. Zenodo 21368109 (Ganguly 2024, Appl. Sci., CC-BY-4.0) — 72 Forest-fire charred & control Pine/Spruce DRIFTS
    gdir = STAGE_V4 / "zenodo_21368109/FTIR_Ganguly_zip_extracted/FTIR_Ganguly_zip/FTIR_spectra_Excell"
    if gdir.exists():
        for fp in sorted(gdir.glob("*.csv")):
            name = fp.name
            code = name[:2].upper()
            if code not in ("PB", "PC", "SB", "SC"):
                continue
            is_pine = code.startswith("P")
            is_burned = code.endswith("B")
            if "SD" in name:
                zone_en, zone_tr = "stem surface depth", "govde yuzey derinligi"
            elif re.search(r"\dH\b", name):
                zone_en, zone_tr = "heartwood", "oz odun"
            else:
                zone_en, zone_tr = "sapwood", "diri odun"
            tx = {
                "feedstock_class": "softwood",
                "species_latin": "Pinus sylvestris" if is_pine else "Picea abies",
                "common_name_en": ("Scots pine %s" if is_pine else "Norway spruce %s") % zone_en,
                "common_name_tr": ("Saricam %s" if is_pine else "Avrupa ladini %s") % zone_tr,
                "plant_part": "wood",
                "expected_lignin_type": "char_ash" if is_burned else "G",
            }
            tr = {
                "treatment_class": "pyrolysis_biochar" if is_burned else "raw",
                "temp_c": None, "duration_min": None,
                "reagent": "Surface wildfire / forest fire exposure" if is_burned else None,
                "atmosphere": "air" if is_burned else None,
                "label_en": "Forest-fire surface charred (%s)" % fp.stem if is_burned else "Unburned forest control (%s)" % fp.stem,
                "label_tr": "Orman yangini yuzey komurlesmis (%s)" % fp.stem if is_burned else "Yanmamis kontrol (%s)" % fp.stem,
            }
            pts = v3_open._read_dpt_or_xy(fp, decimal_comma=True)
            fsha = hashlib.sha256(fp.read_bytes()).hexdigest()
            add_record(
                pts=pts,
                source_id="ganguly2024_appsci",
                sample_label="%s | %s" % (tx["common_name_en"], tr["label_en"]),
                original_filename=name,
                file_sha256=fsha,
                taxon=tx,
                treatment=tr,
                sampling_mode="DRIFTS",
                y_mode="absorbance",
                instrument_model="PerkinElmer DRIFTS-FTIR (Ganguly et al. 2024)",
                resolution_cm1=4.0,
            )

    # B4. Zenodo 4964244 (Lee 2018, R. Soc. Open Sci., CC0-1.0) — H3PO4-pretreated Coconut & Palm Kernel Shell
    p_496 = STAGE_V4 / "zenodo_4964244/Book6.xlsx"
    if p_496.exists():
        raw_b = p_496.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        wb = read_workbook(raw_b, p_496.name)
        s = wb["sheets"].get("FTIR")
        if s:
            cs_taxon = {
                "feedstock_class": "nutshell_fruit_stone", "species_latin": "Cocos nucifera",
                "common_name_en": "Coconut shell", "common_name_tr": "Hindistan cevizi kabugu",
                "plant_part": "shell", "expected_lignin_type": "char_ash",
            }
            pks_taxon = {
                "feedstock_class": "nutshell_fruit_stone", "species_latin": "Elaeis guineensis",
                "common_name_en": "Oil palm kernel shell", "common_name_tr": "Palmiye cekirdek kabugu",
                "plant_part": "shell", "expected_lignin_type": "char_ash",
            }
            for col_y, tx, atm, dur, lbl_en, lbl_tr in [
                ("B", cs_taxon, "N2", 75.0, "H3PO4 + N2 activation (75 min)", "H3PO4 + N2 aktivasyonu (75 dk)"),
                ("C", pks_taxon, "N2", 75.0, "H3PO4 + N2 activation (75 min)", "H3PO4 + N2 aktivasyonu (75 dk)"),
                ("D", cs_taxon, "N2->Air", 105.0, "H3PO4 + N2/Air two-stage activation (105 min)", "H3PO4 + N2/Hava iki asamali aktivasyon (105 dk)"),
                ("E", pks_taxon, "N2->Air", 105.0, "H3PO4 + N2/Air two-stage activation (105 min)", "H3PO4 + N2/Hava iki asamali aktivasyon (105 dk)"),
            ]:
                pts = []
                for r in range(2, s["rows"] + 1):
                    xv, yv = s["cells"].get((r, "A")), s["cells"].get((r, col_y))
                    if xv and yv:
                        try:
                            pts.append((float(xv), float(yv)))
                        except ValueError:
                            pass
                add_record(
                    pts=pts, source_id="lee2018_rsos",
                    sample_label="%s | %s" % (tx["common_name_en"], lbl_en),
                    original_filename="Book6.xlsx#FTIR_%s" % col_y, file_sha256=fsha,
                    taxon=tx,
                    treatment={"treatment_class": "activated_carbon", "temp_c": None, "duration_min": dur,
                               "reagent": "H3PO4 pretreatment + physical activation", "atmosphere": atm,
                               "label_en": lbl_en, "label_tr": lbl_tr},
                    sampling_mode="KBr", y_mode="transmittance_pct",
                    instrument_model="FTIR (%T, Lee et al. RSOS 2018)", resolution_cm1=4.0,
                )

    # B5. Zenodo 5008813 (Wang 2018, R. Soc. Open Sci., CC0-1.0) — Raw Bamboo Timber (BT.CSV only!)
    p_500 = STAGE_V4 / "zenodo_5008813/FTIR_extracted/FTIR/BT.CSV"
    if p_500.exists():
        pts = v3_open._read_dpt_or_xy(p_500, decimal_comma=False)
        bamboo_taxon = {
            "feedstock_class": "bamboo", "species_latin": "Phyllostachys edulis",
            "common_name_en": "Moso bamboo timber", "common_name_tr": "Bambu odunu",
            "plant_part": "stalk", "expected_lignin_type": "HGS",
        }
        add_record(
            pts=pts, source_id="wang2018_rsos",
            sample_label="Moso bamboo timber | Untreated control",
            original_filename="BT.CSV", file_sha256=hashlib.sha256(p_500.read_bytes()).hexdigest(),
            taxon=bamboo_taxon,
            treatment={"treatment_class": "raw", "temp_c": None, "duration_min": None, "reagent": None, "atmosphere": None,
                       "label_en": "Raw untreated bamboo timber", "label_tr": "Ham islenmemis bambu"},
            sampling_mode="KBr", y_mode="transmittance_pct",
            instrument_model="FTIR (%T, Wang et al. RSOS 2018)", resolution_cm1=4.0,
            notes="ZnO-RGOBT.CSV (inorganic ZnO/rGO coating) explicitly excluded.",
        )

    # B6. Zenodo 4015439 (Dong 2020, R. Soc. Open Sci., CC0-1.0) — Control & Laccase/TEMPO Jute bast fibers
    p_401 = STAGE_V4 / "zenodo_4015439/Data_RSOS-.xlsx"
    if p_401.exists():
        raw_b = p_401.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        wb = read_workbook(raw_b, p_401.name)
        s = wb["sheets"].get("Sheet2")
        if s:
            jute_taxon = {
                "feedstock_class": "bast_leaf_fiber", "species_latin": "Corchorus spp.",
                "common_name_en": "Jute bast fiber", "common_name_tr": "Jut kabuk lifi",
                "plant_part": "fiber", "expected_lignin_type": "GS",
            }
            for col_y, tcls, reag, lbl_en, lbl_tr in [
                ("C", "raw", None, "Control untreated jute fibers", "Kontrol islenmemis jut lifi"),
                ("B", "biological_decay", "Laccase / TEMPO enzymatic graft modification",
                 "Laccase/TEMPO-mediated modified jute fibers", "Lakkaz/TEMPO modifiye jut lifi"),
            ]:
                pts = []
                for r in range(5, s["rows"] + 1):
                    xv, yv = s["cells"].get((r, "A")), s["cells"].get((r, col_y))
                    if xv and yv:
                        try:
                            pts.append((float(xv), float(yv)))
                        except ValueError:
                            pass
                add_record(
                    pts=pts, source_id="dong2020_rsos",
                    sample_label="Jute bast fiber | %s" % lbl_en,
                    original_filename="Data_RSOS-.xlsx#Sheet2_%s" % col_y, file_sha256=fsha,
                    taxon=jute_taxon,
                    treatment={"treatment_class": tcls, "temp_c": None, "duration_min": None,
                               "reagent": reag, "atmosphere": None, "label_en": lbl_en, "label_tr": lbl_tr},
                    sampling_mode="KBr", y_mode="transmittance_pct",
                    instrument_model="FTIR (%T, Dong et al. RSOS 2020)", resolution_cm1=4.0,
                    notes="Column D (pure OA monomers) explicitly excluded.",
                )

    # B7. Zenodo 15340642 (Pereiro 2025, Int. J. Refrig., CC-BY-4.0) — Coconut shell activated carbons
    cs_ac_taxon = {
        "feedstock_class": "nutshell_fruit_stone", "species_latin": "Cocos nucifera",
        "common_name_en": "Coconut shell", "common_name_tr": "Hindistan cevizi kabugu",
        "plant_part": "shell", "expected_lignin_type": "char_ash",
    }
    for fn, reag, atm, lbl_en, lbl_tr in [
        ("Materials_GHGs _FTIR_ CS-CO2.csv", "CO2 physical activation", "CO2",
         "Coconut shell CO2-activated carbon", "Hindistan cevizi kabugu CO2-aktif karbon"),
        ("Materials_GHGs _FTIR_CS-ZnCl2.csv", "ZnCl2 chemical activation", "N2",
         "Coconut shell ZnCl2-activated carbon", "Hindistan cevizi kabugu ZnCl2-aktif karbon"),
    ]:
        fp = STAGE_V4 / "zenodo_15340642" / fn
        if fp.exists():
            pts = v3_open._read_dpt_or_xy(fp, decimal_comma=False)
            add_record(
                pts=pts, source_id="pereiro2025_ijr",
                sample_label=lbl_en, original_filename=fn,
                file_sha256=hashlib.sha256(fp.read_bytes()).hexdigest(),
                taxon=cs_ac_taxon,
                treatment={"treatment_class": "activated_carbon", "temp_c": None, "duration_min": None,
                           "reagent": reag, "atmosphere": atm, "label_en": lbl_en, "label_tr": lbl_tr},
                sampling_mode="KBr", y_mode="transmittance_pct",
                instrument_model="PerkinElmer FTIR (%T, MAR2PROTECT 2025)", resolution_cm1=4.0,
                notes="Fe-BTC MOF explicitly excluded.",
            )

    # B8. Zenodo 18753055 (Sipponen 2026, ChemSusChem, CC-BY-4.0) — Softwood Kraft Lignin (SKL only!)
    p_187 = STAGE_V4 / "zenodo_18753055/Figure 3b.csv"
    if p_187.exists():
        raw_b = p_187.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        pts = []
        for ln in raw_b.decode("latin-1").splitlines()[3:]:
            parts = ln.strip().split(";")
            if len(parts) >= 3:
                try:
                    pts.append((float(parts[0].replace(",", ".")), float(parts[2].replace(",", "."))))
                except ValueError:
                    pass
        skl_taxon = {
            "feedstock_class": "isolated_lignocellulosic_polymer", "species_latin": None,
            "common_name_en": "Softwood kraft lignin (SKL)", "common_name_tr": "Igne yaprakli kraft lignini (SKL)",
            "plant_part": "isolated_polymer", "expected_lignin_type": "G",
        }
        add_record(
            pts=pts, source_id="sipponen2026_cssc",
            sample_label="Softwood kraft lignin (SKL) | Pristine technical lignin",
            original_filename="Figure 3b.csv#SKL", file_sha256=fsha, taxon=skl_taxon,
            treatment={"treatment_class": "alkali", "temp_c": None, "duration_min": None,
                       "reagent": "Kraft pulping isolation", "atmosphere": None,
                       "label_en": "Kraft-isolated softwood lignin", "label_tr": "Kraft izolasyonlu igne yaprakli lignin"},
            sampling_mode="ATR-Diamond", y_mode="absorbance",
            instrument_model="ATR-FTIR (Sipponen 2026 ChemSusChem)", resolution_cm1=4.0,
            notes="Cellulose acetate (synthetic ester) and SKL-CA blends explicitly excluded.",
        )

    # B9. Zenodo 3631576 (Culebras 2018, Green Chem., CC-BY-4.0) — Hardwood Organosolv Lignin (TcA)
    p_363 = STAGE_V4 / "zenodo_3631576/Understandi.xlsx"
    if p_363.exists():
        raw_b = p_363.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        wb = read_workbook(raw_b, p_363.name)
        s = wb["sheets"].get("Sheet4")
        if s:
            hw_lig_taxon = {
                "feedstock_class": "isolated_lignocellulosic_polymer", "species_latin": None,
                "common_name_en": "Hardwood organosolv lignin", "common_name_tr": "Genis yaprakli organosolv lignini",
                "plant_part": "isolated_polymer", "expected_lignin_type": "GS",
            }
            for col_y, code, lbl_en, lbl_tr in [
                ("B", "TcA", "Hardwood organosolv lignin (as-isolated TcA)", "Genis yaprakli organosolv lignini (TcA)"),
                ("C", "TcC", "Hardwood organosolv lignin (thermally conditioned TcC)", "Genis yaprakli organosolv lignini (TcC)"),
            ]:
                pts = []
                for r in range(3, s["rows"] + 1):
                    xv, yv = s["cells"].get((r, "A")), s["cells"].get((r, col_y))
                    if xv and yv:
                        try:
                            pts.append((float(xv), float(yv)))
                        except ValueError:
                            pass
                add_record(
                    pts=pts, source_id="culebras2018_gc",
                    sample_label=lbl_en, original_filename="Understandi.xlsx#Sheet4_%s" % code,
                    file_sha256=fsha, taxon=hw_lig_taxon,
                    treatment={"treatment_class": "organosolv_ionic", "temp_c": None, "duration_min": None,
                               "reagent": "Alcell/organosolv extraction", "atmosphere": None,
                               "label_en": lbl_en, "label_tr": lbl_tr},
                    sampling_mode="KBr", y_mode="transmittance_pct",
                    instrument_model="FTIR (%T, Culebras et al. Green Chem. 2018)", resolution_cm1=4.0,
                )

    # B10. Zenodo 19067944 (Madu & Letshwenyo 2026, CC-BY-4.0) — Organic waste biochars 400/500/600 C
    bc_dir = STAGE_V4 / "zenodo_19067944"
    bc_taxon = {
        "feedstock_class": "lignocellulosic_general", "species_latin": None,
        "common_name_en": "Biodegradable organic biomass waste", "common_name_tr": "Biyobozunur organik biyokutle atigi",
        "plant_part": "whole_biomass", "expected_lignin_type": "char_ash",
    }
    for temp_c, fname in [(400.0, "BC400.dpt"), (500.0, "BC500.dpt"), (600.0, "BC600.dpt")]:
        matches = list(bc_dir.rglob(fname))
        if not matches:
            continue
        fp = matches[0]
        pts = v3_open._read_dpt_or_xy(fp, decimal_comma=False)
        add_record(
            pts=pts, source_id="madu2026_biochar",
            sample_label="Biomass waste biochar | Pyrolyzed %d C" % int(temp_c),
            original_filename=fname, file_sha256=hashlib.sha256(fp.read_bytes()).hexdigest(),
            taxon=bc_taxon,
            treatment={"treatment_class": "pyrolysis_biochar", "temp_c": temp_c, "duration_min": None,
                       "reagent": None, "atmosphere": "N2 / oxygen-limited",
                       "label_en": "Slow pyrolysis biochar (%d C)" % int(temp_c),
                       "label_tr": "Yavas piroliz biyokomuru (%d C)" % int(temp_c)},
            sampling_mode="ATR-Diamond", y_mode="transmittance_frac",
            instrument_model="Bruker ATR-FTIR (.dpt)", resolution_cm1=4.0,
        )

    # B11. NIST Chemistry WebBook Public Domain JCAMP-DX Reference Standards (.jdx)
    nist_dir = STAGE_V4 / "nist_webbook_jcamp"
    nist_specs = [
        ("cellulose_nist_C9004346.jdx", "Sigmacell microcrystalline cellulose (20 um, NIST C9004346)",
         "Sigmacell mikrokristalin seluloz (NIST C9004346)", "isolated", "DRIFTS", True),
        ("vanillin_nist_C121335.jdx", "Vanillin (Guaiacyl G-lignin model monomer, NIST C121335)",
         "Vanilin (Guaiasil G-lignin model monomeri, NIST C121335)", "G", "KBr", False),
        ("syringaldehyde_nist_C134963.jdx", "Syringaldehyde (Syringyl S-lignin model monomer, NIST C134963)",
         "Siringaldehit (Siringil S-lignin model monomeri, NIST C134963)", "GS", "KBr", False),
        ("ferulic_acid_nist_C1135246.jdx", "Ferulic acid (Grass HGS cell-wall hydroxycinnamate, NIST C1135246)",
         "Ferulik asit (Otsu HGS hucre duvari hidroksisinnamati, NIST C1135246)", "HGS", "KBr", False),
    ]
    for fn, cname_en, cname_tr, ltype, smode, trim_midir in nist_specs:
        fp = nist_dir / fn
        if not fp.exists():
            continue
        parsed = parse_jcamp_bytes(fp.read_bytes(), fn)
        pts = [(p[0], p[1]) for p in parsed["points"]]
        if trim_midir:
            # Trim NIR extension (> 4000 cm-1) on Sigmacell reflectance file to standard mid-IR
            pts = [(x, y) for x, y in pts if 400.0 <= x <= 4000.0]
        tx = {
            "feedstock_class": "isolated_lignocellulosic_polymer", "species_latin": None,
            "common_name_en": cname_en, "common_name_tr": cname_tr,
            "plant_part": "isolated_polymer", "expected_lignin_type": ltype,
        }
        add_record(
            pts=pts, source_id="nist_webbook_ir",
            sample_label="%s | NIST Reference Standard" % cname_en,
            original_filename=fn, file_sha256=parsed["file_sha256"],
            taxon=tx,
            treatment={"treatment_class": "raw", "temp_c": None, "duration_min": None,
                       "reagent": "Analytical standard", "atmosphere": None,
                       "label_en": "Analytical reference standard (NIST SRD 69)",
                       "label_tr": "Analitik referans standardi (NIST SRD 69)"},
            sampling_mode=smode, y_mode=parsed["y_mode"],
            instrument_model="NIST / Coblentz Society IR Reference (JCAMP-DX)",
            resolution_cm1=None,
            notes="Native IUPAC JCAMP-DX (.jdx) parsed by pure-Python ftir_app.formats.jcamp.",
        )

    return records, rejected


def main() -> None:
    records, rejected = harvest_all_v4()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "sources": list(OPEN_SOURCES_V4.values()),
        "spectra": records,
    }
    OUT_JSON.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")

    audit = {
        "accepted_count": len(records),
        "rejected_count": len(rejected),
        "unique_sources": len(set(r["source_id"] for r in records)),
        "by_source": Counter(r["source_id"] for r in records).most_common(),
        "by_tier": Counter(r["source_tier"] for r in records).most_common(),
        "by_license": Counter(r["license"] for r in records).most_common(),
        "by_feedstock_class": Counter(r["taxon"]["feedstock_class"] for r in records).most_common(),
        "by_treatment_class": Counter(r["treatment"]["treatment_class"] for r in records).most_common(),
        "by_sampling_mode": Counter(r["sampling_mode"] for r in records).most_common(),
        "by_y_mode": Counter(r["y_mode_orig"] for r in records).most_common(),
        "rejected_items": rejected,
    }
    OUT_AUDIT.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print("=== Layer-1 Mega Open Spectra Harvest v4.0 COMPLETE ===")
    print("  Accepted:", audit["accepted_count"], "| Rejected:", audit["rejected_count"], "| Unique open sources:", audit["unique_sources"])
    print("  By tier:", audit["by_tier"])
    print("  By license:", audit["by_license"])
    print("  By feedstock_class:", audit["by_feedstock_class"])
    print("  By treatment_class:", audit["by_treatment_class"])
    print("  By sampling_mode:", audit["by_sampling_mode"])
    print("  By y_mode:", audit["by_y_mode"])
    print("  By source (top 15):", audit["by_source"][:15])


if __name__ == "__main__":
    main()
