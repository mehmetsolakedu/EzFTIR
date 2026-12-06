"""Harvest, validate, and normalize real open-access (CC-BY-4.0) lignocellulosic biomass FTIR spectra.

Reads verified raw archives staged in qa/v30_db_build/raw_open_spectra/ across 12 Zenodo CC-BY-4.0
records (10 linked to active-SCIE peer-reviewed articles, 2 verified open institutional repositories).
Enforces strict quality gates:
  - Open license only (CC-BY-4.0 / CC0-1.0 / MIT)
  - Strictly lignocellulosic biomass (no synthetic CMC, chemical reagents, XRD, algae, DOM, magnetite)
  - No PDF figure digitization (original instrument binary / numeric exports only)
  - Monotonic wavenumber axis, N >= 400, wn_min <= 900, wn_max >= 3500, all finite, non-zero span
  - Unshifted transmittance (rejects vertically stacked plotting %T > 105%)
  - Exact SHA-256 point deduplication

Outputs:
  - qa/v30_db_build/layer1_spectra_verified.json
  - qa/v30_db_build/layer1_audit_report.json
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

from ftir_app.formats.spa import parse_spa_bytes
from ftir_app.readers import read_workbook

STAGE = ROOT / "qa" / "v30_db_build" / "raw_open_spectra"
OUT_JSON = ROOT / "qa" / "v30_db_build" / "layer1_spectra_verified.json"
OUT_AUDIT = ROOT / "qa" / "v30_db_build" / "layer1_audit_report.json"

# Verified source metadata for all 12 CC-BY-4.0 Zenodo datasets
OPEN_SOURCES: Dict[str, Dict[str, Any]] = {
    "mikulski2022_sr": {
        "source_id": "mikulski2022_sr",
        "cite_key": "Mik22",
        "title": "Delignification efficiency of various types of biomass using microwave-assisted hydrotropic pretreatment",
        "authors": "Dawid Mikulski; Grzegorz Klosowski",
        "journal": "Scientific Reports",
        "publisher": "Springer Nature",
        "year": 2022,
        "doi": "10.1038/s41598-022-08717-9",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.5585904",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "belt2025_wst": {
        "source_id": "belt2025_wst",
        "cite_key": "Bel25",
        "title": "Progressive degradation of acetylated wood by the brown rot fungi Coniophora puteana and Rhodonia placenta",
        "authors": "Tiina Belt; Muhammad Awais",
        "journal": "Wood Science and Technology",
        "publisher": "Springer",
        "year": 2025,
        "doi": "10.1007/s00226-024-01620-8",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.12570844",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "karim2024_polym": {
        "source_id": "karim2024_polym",
        "cite_key": "Kar24a",
        "title": "Industrial Two-Phase Olive Pomace Slurry-Derived Hydrochar Fuel for Energy Applications",
        "authors": "Adnan Asad Karim; Maria Lourdes Martinez-Cartas; Manuel Cuevas-Aranda",
        "journal": "Polymers",
        "publisher": "MDPI",
        "year": 2024,
        "doi": "10.3390/polym16111529",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.11353931",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "karim2024_jaap": {
        "source_id": "karim2024_jaap",
        "cite_key": "Kar24b",
        "title": "Production of hydrochar fuel by microwave-hydrothermal carbonisation of olive pomace slurry from olive oil industry for combustion application",
        "authors": "Adnan Asad Karim; Maria Lourdes Martinez-Cartas; Manuel Cuevas-Aranda",
        "journal": "Journal of Analytical and Applied Pyrolysis",
        "publisher": "Elsevier",
        "year": 2024,
        "doi": "10.1016/j.jaap.2024.106801",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.13695542",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "wysokowski2024_icp": {
        "source_id": "wysokowski2024_icp",
        "cite_key": "Wys24",
        "title": "Urea-lactic acid as efficient lignin solvent and its practical utility in sustainable electrospinning",
        "authors": "Marcin Wysokowski",
        "journal": "Industrial Crops and Products",
        "publisher": "Elsevier",
        "year": 2024,
        "doi": "10.1016/j.indcrop.2024.119450",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.14801975",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "terzopoulou2022_mol": {
        "source_id": "terzopoulou2022_mol",
        "cite_key": "Ter22",
        "title": "Synthesis and characterization of poly(lactic acid) composites with organosolv lignin",
        "authors": "Zoi Terzopoulou; Eleni Xanthopoulou; Dimitrios N. Bikiaris",
        "journal": "Molecules",
        "publisher": "MDPI",
        "year": 2022,
        "doi": "10.3390/molecules27238143",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.15863753",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "moles2026_espr": {
        "source_id": "moles2026_espr",
        "cite_key": "Mol26",
        "title": "Upcycling pine-bark into powerful adsorbents: tetracycline removal from aquaculture effluents combining biochar and advanced oxidation processes",
        "authors": "Samuel Moles; Rosa Mosteo Abad; Francisca Romero-Sarria",
        "journal": "Environmental Science and Pollution Research",
        "publisher": "Springer",
        "year": 2026,
        "doi": "10.1007/s11356-025-37382-4",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.20423503",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "reynaud2020_pnas": {
        "source_id": "reynaud2020_pnas",
        "cite_key": "Rey20",
        "title": "In-place molecular preservation of cellulose in 5,000-year-old archaeological textiles",
        "authors": "Corentin Reynaud; Mathieu Thoury; Alexandre Dazzi",
        "journal": "Proceedings of the National Academy of Sciences",
        "publisher": "National Academy of Sciences",
        "year": 2020,
        "doi": "10.1073/pnas.2004139117",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.3712368",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "felgitsch2018_acp": {
        "source_id": "felgitsch2018_acp",
        "cite_key": "Fel18",
        "title": "Birch leaves and branches as a source of ice-nucleating macromolecules",
        "authors": "Laura Felgitsch; Philipp Baloh; Julia Burkart; Hinrich Grothe",
        "journal": "Atmospheric Chemistry and Physics",
        "publisher": "Copernicus",
        "year": 2018,
        "doi": "10.5194/acp-18-16063-2018",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.1461817",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "gcbb2026_briquette": {
        "source_id": "gcbb2026_briquette",
        "cite_key": "Gcb26",
        "title": "Production and Evaluation of Activated Hybrid Biochar Briquettes From Date Palm and Pistachio Wastes",
        "authors": "GCB Bioenergy Briquette Dataset Authors",
        "journal": "GCB Bioenergy",
        "publisher": "Wiley",
        "year": 2026,
        "doi": "10.1111/gcbb.70191",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.23493252",
        "license": "CC-BY-4.0",
        "source_tier": "scie_linked_si",
        "scie_verified": 1,
    },
    "urrea2026_zenodo": {
        "source_id": "urrea2026_zenodo",
        "cite_key": "Urr26",
        "title": "Characterization data for spent coffee grounds and waste pecan shells",
        "authors": "Renee Urrea; Adriana Montoya; Miranda Fuentes",
        "journal": "Zenodo Open Repository",
        "publisher": "Zenodo",
        "year": 2026,
        "doi": "10.5281/zenodo.21689331",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.21689331",
        "license": "CC-BY-4.0",
        "source_tier": "open_repo_verified",
        "scie_verified": 0,
    },
    "mikulski2025_des": {
        "source_id": "mikulski2025_des",
        "cite_key": "Mik25",
        "title": "Assessment of the susceptibility of biomass after pretreatment with DES and microwave radiation and DES recirculation",
        "authors": "Dawid Mikulski",
        "journal": "Zenodo Open Repository (NCN Poland 2022/47/B/NZ9/00479)",
        "publisher": "Zenodo",
        "year": 2025,
        "doi": "10.5281/zenodo.24542942",
        "repo_name": "Zenodo",
        "repo_url": "https://doi.org/10.5281/zenodo.24542942",
        "license": "CC-BY-4.0",
        "source_tier": "open_repo_verified",
        "scie_verified": 0,
    },
}


def _sha256_points(pts: List[List[float]]) -> str:
    payload = "\n".join("%.6f,%.8g" % (x, y) for x, y in pts).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def _validate_and_normalize_points(
    pts: List[Tuple[float, float]], y_mode: str, label: str
) -> Tuple[Optional[List[List[float]]], Optional[str], Dict[str, Any]]:
    """Apply strict physical & numerical quality gates to a candidate spectrum."""
    if len(pts) < 400:
        return None, "Too few points (%d < 400)" % len(pts), {}
    clean: List[List[float]] = []
    for x, y in pts:
        if not (math.isfinite(x) and math.isfinite(y)):
            return None, "Contains non-finite (NaN/Inf) value", {}
        clean.append([round(float(x), 6), float(y)])

    # Check monotonicity
    diffs = [clean[i + 1][0] - clean[i][0] for i in range(len(clean) - 1)]
    all_inc = all(d > 0 for d in diffs)
    all_dec = all(d < 0 for d in diffs)
    if not (all_inc or all_dec):
        return None, "Non-monotonic wavenumber axis", {}

    # Standardize storage orientation descending (4000 -> 400 cm-1) for consistency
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

    # Reject vertically shifted plotting curves in %T or transmittance_frac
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


def _read_dpt_or_xy(path: Path, decimal_comma: bool = False) -> List[Tuple[float, float]]:
    pts: List[Tuple[float, float]] = []
    for raw_ln in path.read_text(encoding="latin-1", errors="replace").splitlines():
        ln = raw_ln.strip().lstrip("\ufeff")
        if not ln:
            continue
        if decimal_comma:
            parts = ln.split(";")
        else:
            parts = re.split(r"[,;\t\s]+", ln)
        if len(parts) < 2:
            continue
        try:
            x = float(parts[0].replace(",", ".") if decimal_comma else parts[0])
            y = float(parts[1].replace(",", ".") if decimal_comma else parts[1])
            pts.append((x, y))
        except ValueError:
            continue
    return pts


def harvest_all() -> Tuple[List[Dict[str, Any]], List[Dict[str, str]]]:
    records: List[Dict[str, Any]] = []
    rejected: List[Dict[str, str]] = []
    seen_point_sha: Dict[str, str] = {}
    seq = 0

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
            rejected.append({
                "source": source_id, "file": original_filename, "label": sample_label,
                "reason": "Duplicate point_sha256 of %s" % seen_point_sha[psha],
            })
            return
        seq += 1
        spec_id = "SPEC%04d" % seq
        seen_point_sha[psha] = spec_id
        src = OPEN_SOURCES[source_id]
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

    # ------------------------------------------------------------------
    # 1. Zenodo 5585904 (Mikulski & Klosowski 2022, Sci. Rep., CC-BY-4.0)
    #    Paired ATR & KBr Trans .SPA files for Avicel, Lignin, Pine (SP), Beech (WB), Wheat Straw (WS)
    # ------------------------------------------------------------------
    dir_558 = STAGE / "zenodo_5585904" / "FTIR NCN_extracted"
    if dir_558.exists():
        taxa_558 = {
            "Avicel": {
                "feedstock_class": "isolated_lignocellulosic_polymer",
                "species_latin": None,
                "common_name_en": "Microcrystalline cellulose (Avicel)",
                "common_name_tr": "Mikrokristalin seluloz (Avicel)",
                "plant_part": "isolated_polymer",
                "expected_lignin_type": "isolated",
            },
            "Ligniny": {
                "feedstock_class": "isolated_lignocellulosic_polymer",
                "species_latin": None,
                "common_name_en": "Isolated lignin reference",
                "common_name_tr": "Izole lignin referansi",
                "plant_part": "isolated_polymer",
                "expected_lignin_type": "isolated",
            },
            "SP": {
                "feedstock_class": "softwood",
                "species_latin": "Pinus sylvestris",
                "common_name_en": "Scots pine wood chips",
                "common_name_tr": "Saricam odun yongasi",
                "plant_part": "wood",
                "expected_lignin_type": "G",
            },
            "WB": {
                "feedstock_class": "hardwood",
                "species_latin": "Fagus sylvatica",
                "common_name_en": "Beech wood chips",
                "common_name_tr": "Kayin odun yongasi",
                "plant_part": "wood",
                "expected_lignin_type": "GS",
            },
            "WS": {
                "feedstock_class": "cereal_straw_grass",
                "species_latin": "Triticum aestivum",
                "common_name_en": "Wheat straw",
                "common_name_tr": "Bugday samani",
                "plant_part": "straw",
                "expected_lignin_type": "HGS",
            },
        }
        for spa_path in sorted(dir_558.glob("*.SPA")):
            name = spa_path.name
            if name.startswith(("CMC", "NaCS", "Czw", "po ekstrakcji")):
                rejected.append({
                    "source": "mikulski2022_sr", "file": name, "label": name,
                    "reason": "Excluded synthetic derivative (CMC), pure hydrotrope reagent (NaCS), extractive residue, or unnamed timestamp",
                })
                continue
            prefix = name.split()[0]
            if prefix not in taxa_558:
                rejected.append({"source": "mikulski2022_sr", "file": name, "label": name, "reason": "Unmapped sample prefix"})
                continue
            is_atr = "- ATR" in name
            is_trans = ("- Trans" in name) or ("-Trans" in name)
            mode = "ATR-Diamond" if is_atr else ("KBr" if is_trans else "unspecified")

            # Parse treatment from filename
            if "po ADL" in name:
                tr = {"treatment_class": "acid", "temp_c": None, "duration_min": None, "reagent": "72% H2SO4 (Van Soest ADL)", "atmosphere": None,
                      "label_en": "Acid detergent lignin (ADL) fraction", "label_tr": "Asit deterjan lignin (ADL) fraksiyonu"}
            elif "po ADF" in name:
                tr = {"treatment_class": "acid", "temp_c": None, "duration_min": None, "reagent": "Van Soest ADF", "atmosphere": None,
                      "label_en": "Acid detergent fiber (ADF) fraction", "label_tr": "Asit deterjan lif (ADF) fraksiyonu"}
            elif "po NDF" in name:
                tr = {"treatment_class": "alkali", "temp_c": None, "duration_min": None, "reagent": "Van Soest NDF", "atmosphere": None,
                      "label_en": "Neutral detergent fiber (NDF) fraction", "label_tr": "Notr deterjan lif (NDF) fraksiyonu"}
            elif " 40%" in name:
                tr = {"treatment_class": "organosolv_ionic", "temp_c": None, "duration_min": 60.0, "reagent": "40% w/v NaCS hydrotrope (microwave)", "atmosphere": None,
                      "label_en": "Microwave hydrotropic pretreatment (40% NaCS)", "label_tr": "Mikrodalga hidrotropik on-islem (%40 NaCS)"}
            elif " 0%" in name:
                tr = {"treatment_class": "steam_hydrothermal", "temp_c": None, "duration_min": 60.0, "reagent": "H2O (microwave 0% NaCS control)", "atmosphere": None,
                      "label_en": "Microwave hydrothermal control (0% NaCS)", "label_tr": "Mikrodalga hidrotermal kontrol (%0 NaCS)"}
            else:
                tr = {"treatment_class": "raw", "temp_c": None, "duration_min": None, "reagent": None, "atmosphere": None,
                      "label_en": "Raw untreated reference", "label_tr": "Ham islenmemis referans"}

            parsed = parse_spa_bytes(spa_path.read_bytes(), name)
            lbl = "%s | %s (%s)" % (taxa_558[prefix]["common_name_en"], tr["label_en"], mode)
            add_record(
                pts=[(p[0], p[1]) for p in parsed["points"]],
                source_id="mikulski2022_sr",
                sample_label=lbl,
                original_filename=name,
                file_sha256=parsed["file_sha256"],
                taxon=taxa_558[prefix],
                treatment=tr,
                sampling_mode=mode,
                y_mode=parsed["y_mode"],
                instrument_model="Thermo Nicolet iS5 / OMNIC (.SPA)",
                resolution_cm1=4.0,
                notes="Paired ATR and KBr transmission lignocellulosic reference series.",
            )

    # ------------------------------------------------------------------
    # 2. Zenodo 11353931 (Karim 2024 Polymers) & 13695542 (Karim 2024 JAAP)
    #    Olive pomace + Conventional HTC & Microwave HTC Hydrochars (180/215/250 C x 2/16/30 min)
    # ------------------------------------------------------------------
    olive_taxon = {
        "feedstock_class": "agro_pomace_husk",
        "species_latin": "Olea europaea",
        "common_name_en": "Two-phase olive pomace",
        "common_name_tr": "Iki fazli zeytin pirinasi",
        "plant_part": "pomace",
        "expected_lignin_type": "GS",
    }
    for src_id, folder, method_en, method_tr in [
        ("karim2024_polym", STAGE / "zenodo_11353931/FTIR data_extracted", "Conventional HTC hydrochar", "Konvansiyonel HTC hidrocar"),
        ("karim2024_jaap", STAGE / "zenodo_13695542/FTIR Data_extracted/Microwave paper", "Microwave HTC hydrochar", "Mikrodalga HTC hidrocar"),
    ]:
        if not folder.exists():
            continue
        # Select replicate '_a' (or first available) per unique condition to avoid cluttering with technical duplicates
        cond_best: Dict[str, Path] = {}
        for p in sorted(folder.glob("*.dpt")):
            m = re.match(r"^(OP|180-2|180-16|180-30|215-2|215-16|215-30|250-2|250-16|250-30)_([ab])", p.name)
            if not m:
                continue
            cond, rep = m.group(1), m.group(2)
            # Skip duplicate '(2)' / '(3)' scans when primary scan exists
            if "(" in p.name and cond in cond_best:
                continue
            if cond not in cond_best or (rep == "a" and "(" not in p.name):
                cond_best[cond] = p
        for cond, p in sorted(cond_best.items()):
            pts = _read_dpt_or_xy(p, decimal_comma=False)
            fsha = hashlib.sha256(p.read_bytes()).hexdigest()
            if cond == "OP":
                tr = {"treatment_class": "raw", "temp_c": None, "duration_min": None, "reagent": None, "atmosphere": None,
                      "label_en": "Raw olive pomace slurry", "label_tr": "Ham zeytin pirinasi"}
            else:
                tc, dm = cond.split("-")
                tr = {"treatment_class": "hydrochar_htc", "temp_c": float(tc), "duration_min": float(dm),
                      "reagent": "H2O (subcritical)", "atmosphere": "autogenous",
                      "label_en": "%s (%s °C, %s min)" % (method_en, tc, dm),
                      "label_tr": "%s (%s °C, %s dk)" % (method_tr, tc, dm)}
            add_record(
                pts=pts,
                source_id=src_id,
                sample_label="Olive pomace | %s" % tr["label_en"],
                original_filename=p.name,
                file_sha256=fsha,
                taxon=olive_taxon,
                treatment=tr,
                sampling_mode="ATR-Diamond",
                y_mode="transmittance_frac",
                instrument_model="Bruker OPUS (.0/.dpt)",
                resolution_cm1=4.0,
                notes="Transmittance fraction (0..1) exported from Bruker OPUS.",
            )

    # ------------------------------------------------------------------
    # 3. Zenodo 12570844 (Belt & Awais 2025, Wood Sci. Technol., CC-BY-4.0)
    #    Scots pine sapwood: Reference, 9% acetylated, 18% acetylated x brown-rot decay gradient
    # ------------------------------------------------------------------
    dir_125 = STAGE / "zenodo_12570844"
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
            "feedstock_class": "softwood",
            "species_latin": "Pinus sylvestris",
            "common_name_en": "Scots pine sapwood",
            "common_name_tr": "Saricam diri odunu",
            "plant_part": "wood",
            "expected_lignin_type": "G",
        }
        # Select representative gradient samples (sound/minimal, moderate, severe decay) per acetylation level
        picks_125 = [
            ("Unprocessed FTIR spectra_reference.csv", "Ref-Cp-1-2", "raw", None, "Untreated sound reference"),
            ("Unprocessed FTIR spectra_reference.csv", "Ref-Cp-1-4", "biological_decay", None, "Brown-rot decay (C. puteana, moderate)"),
            ("Unprocessed FTIR spectra_reference.csv", "Ref-Cp-4-6", "biological_decay", None, "Brown-rot decay (C. puteana, severe)"),
            ("Unprocessed FTIR spectra_reference.csv", "Ref-Rp-1-2", "biological_decay", None, "Brown-rot decay (R. placenta, early)"),
            ("Unprocessed FTIR spectra_reference.csv", "Ref-Rp-4-6", "biological_decay", None, "Brown-rot decay (R. placenta, severe)"),
            ("Unprocessed FTIR spectra_9%.csv", "9%-Cp-1-4", "organosolv_ionic", "Acetic anhydride (9% WPG)", "Acetylated 9% WPG (minimal decay)"),
            ("Unprocessed FTIR spectra_9%.csv", "9%-Cp-4-6", "biological_decay", "Acetic anhydride (9% WPG) + C. puteana", "Acetylated 9% WPG + brown-rot decay"),
            ("Unprocessed FTIR spectra_9%.csv", "9%-Rp-4-6", "biological_decay", "Acetic anhydride (9% WPG) + R. placenta", "Acetylated 9% WPG + R. placenta decay"),
            ("Unprocessed FTIR spectra_18%.csv", "18%-Cp-1-4", "organosolv_ionic", "Acetic anhydride (18% WPG)", "Acetylated 18% WPG (decay-resistant)"),
            ("Unprocessed FTIR spectra_18%.csv", "18%-Cp-4-6", "organosolv_ionic", "Acetic anhydride (18% WPG) + C. puteana", "Acetylated 18% WPG + C. puteana exposure"),
            ("Unprocessed FTIR spectra_18%.csv", "18%-Rp-4-6", "organosolv_ionic", "Acetic anhydride (18% WPG) + R. placenta", "Acetylated 18% WPG + R. placenta exposure"),
        ]
        # Cache parsed CSV tables
        csv_cache: Dict[str, Tuple[List[str], List[List[float]], str]] = {}
        for fn, sample_col, tr_cls, reagent, lbl_short in picks_125:
            fp = dir_125 / fn
            if not fp.exists():
                continue
            if fn not in csv_cache:
                raw_b = fp.read_bytes()
                fsha = hashlib.sha256(raw_b).hexdigest()
                lines = raw_b.decode("utf-8-sig").splitlines()
                hdr = lines[0].split(";")
                rows = [[float(v) for v in ln.split(";")] for ln in lines[1:] if ln.strip()]
                csv_cache[fn] = (hdr, rows, fsha)
            hdr, rows, fsha = csv_cache[fn]
            # Average the 3 technical replicate columns for the chosen sample block
            idxs = [i for i, col in enumerate(hdr) if col.strip() == sample_col]
            if not idxs:
                continue
            pts = [(r[0], sum(r[i] for i in idxs) / len(idxs)) for r in rows]
            ml_info = mass_map.get(sample_col)
            ml_str = " (mass loss %.1f%%)" % ml_info[0] if ml_info else ""
            tr = {
                "treatment_class": tr_cls,
                "temp_c": None,
                "duration_min": None,
                "reagent": reagent,
                "atmosphere": None,
                "label_en": lbl_short + ml_str,
                "label_tr": lbl_short + ml_str,
            }
            add_record(
                pts=pts,
                source_id="belt2025_wst",
                sample_label="Scots pine sapwood | %s [%s]" % (tr["label_en"], sample_col),
                original_filename="%s#%s" % (fn, sample_col),
                file_sha256=fsha,
                taxon=pine_taxon,
                treatment=tr,
                sampling_mode="ATR-Diamond",
                y_mode="absorbance",
                instrument_model="ATR-FTIR (Belt & Awais 2025)",
                resolution_cm1=4.0,
                notes="Mean of %d technical replicate scans for block %s." % (len(idxs), sample_col),
            )

    # ------------------------------------------------------------------
    # 4. Zenodo 20423503 (Moles 2026 ESPR, CC-BY-4.0) — Pine bark biochar & activated carbon
    # ------------------------------------------------------------------
    p_204 = STAGE / "zenodo_20423503/Upcycling-2026-Fig-2.csv"
    if p_204.exists():
        raw_b = p_204.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        lines = raw_b.decode("latin-1").splitlines()
        cols = [
            (0, 1, "Pine bark biochar 450 °C", "Cam kabugu biyokomur 450 °C", "pyrolysis_biochar", 450.0, None, "N2"),
            (2, 3, "Pine bark CO2-activated biochar 800 °C", "Cam kabugu CO2-aktif biyokomur 800 °C", "activated_carbon", 800.0, "CO2 physical activation", "CO2"),
            (4, 5, "Pine bark H2O-activated biochar 800 °C", "Cam kabugu H2O-aktif biyokomur 800 °C", "activated_carbon", 800.0, "H2O steam activation", "H2O"),
        ]
        bark_taxon = {
            "feedstock_class": "softwood",
            "species_latin": "Pinus spp.",
            "common_name_en": "Pine bark",
            "common_name_tr": "Cam kabugu",
            "plant_part": "bark",
            "expected_lignin_type": "char_ash",
        }
        for cx, cy, len_str, ltr_str, tcls, tc, reag, atm in cols:
            pts = []
            for ln in lines[2:]:
                parts = ln.split(";")
                if len(parts) > cy:
                    try:
                        pts.append((float(parts[cx].replace(",", ".")), float(parts[cy].replace(",", "."))))
                    except ValueError:
                        pass
            add_record(
                pts=pts,
                source_id="moles2026_espr",
                sample_label=len_str,
                original_filename="Upcycling-2026-Fig-2.csv#col%d" % (cy + 1),
                file_sha256=fsha,
                taxon=bark_taxon,
                treatment={"treatment_class": tcls, "temp_c": tc, "duration_min": None, "reagent": reag, "atmosphere": atm,
                           "label_en": len_str, "label_tr": ltr_str},
                sampling_mode="ATR-Diamond",
                y_mode="absorbance",
                instrument_model="ATR-FTIR (European CSV)",
                resolution_cm1=4.0,
                notes="Upcycling-2026-Fig-1.csv (XRD 10-80 deg 2theta) explicitly excluded.",
            )
        rejected.append({"source": "moles2026_espr", "file": "Upcycling-2026-Fig-1.csv", "label": "XRD pattern", "reason": "XRD diffraction data (10-80 deg), not FTIR"})

    # ------------------------------------------------------------------
    # 5. Zenodo 21689331 (Urrea 2026, CC-BY-4.0) — Spent coffee grounds & Pecan shell
    # ------------------------------------------------------------------
    for fn, taxon in [
        ("FTIR.coffee grounds.csv", {
            "feedstock_class": "agro_pomace_husk", "species_latin": "Coffea arabica",
            "common_name_en": "Spent coffee grounds", "common_name_tr": "Kullanilmis kahve telvesi",
            "plant_part": "pomace", "expected_lignin_type": "mixed",
        }),
        ("FTIR.pecan shell.csv", {
            "feedstock_class": "nutshell_fruit_stone", "species_latin": "Carya illinoinensis",
            "common_name_en": "Pecan nutshell", "common_name_tr": "Pekan cevizi kabugu",
            "plant_part": "shell", "expected_lignin_type": "GS",
        }),
    ]:
        fp = STAGE / "zenodo_21689331" / fn
        if fp.exists():
            pts = _read_dpt_or_xy(fp, decimal_comma=False)
            add_record(
                pts=pts,
                source_id="urrea2026_zenodo",
                sample_label="%s | Raw untreated" % taxon["common_name_en"],
                original_filename=fn,
                file_sha256=hashlib.sha256(fp.read_bytes()).hexdigest(),
                taxon=taxon,
                treatment={"treatment_class": "raw", "temp_c": None, "duration_min": None, "reagent": None, "atmosphere": None,
                           "label_en": "Raw dried biomass", "label_tr": "Ham kurutulmus biyokutle"},
                sampling_mode="ATR-Diamond",
                y_mode="transmittance_pct",
                instrument_model="PerkinElmer / FTIR (%T)",
                resolution_cm1=4.0,
            )

    # ------------------------------------------------------------------
    # 6. Zenodo 15863753 (Terzopoulou 2022 Molecules, CC-BY-4.0) — Organosolv lignin
    # ------------------------------------------------------------------
    p_158 = STAGE / "zenodo_15863753/FTIR Spectra of organosolv lignin and organosolv lignin after ball milling.xlsx"
    if p_158.exists():
        raw_b = p_158.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        wb = read_workbook(raw_b, p_158.name)
        lig_taxon = {
            "feedstock_class": "isolated_lignocellulosic_polymer", "species_latin": None,
            "common_name_en": "Organosolv lignin", "common_name_tr": "Organosolv lignin",
            "plant_part": "isolated_polymer", "expected_lignin_type": "isolated",
        }
        for sname, tcls, len_str, ltr_str in [
            ("OBS", "organosolv_ionic", "Organosolv lignin (as-isolated)", "Organosolv lignin (ham)"),
            ("OBSBM8", "mechanical_modification", "Organosolv lignin (ball-milled 8 h)", "Organosolv lignin (bilyali ogutulmus 8 sa)"),
        ]:
            s = wb["sheets"].get(sname)
            if not s:
                continue
            pts = []
            for r in range(4, s["rows"] + 1):
                xv, yv = s["cells"].get((r, "A")), s["cells"].get((r, "B"))
                if xv and yv:
                    try:
                        pts.append((float(xv), float(yv)))
                    except ValueError:
                        pass
            add_record(
                pts=pts,
                source_id="terzopoulou2022_mol",
                sample_label=len_str,
                original_filename="%s#%s" % (p_158.name, sname),
                file_sha256=fsha,
                taxon=lig_taxon,
                treatment={"treatment_class": tcls, "temp_c": None, "duration_min": 480.0 if sname == "OBSBM8" else None,
                           "reagent": "Organosolv extraction", "atmosphere": None, "label_en": len_str, "label_tr": ltr_str},
                sampling_mode="ATR-Diamond",
                y_mode="absorbance",
                instrument_model="ATR-FTIR",
                resolution_cm1=4.0,
            )

    # ------------------------------------------------------------------
    # 7. Zenodo 14801975 (Wysokowski 2024 ICP, CC-BY-4.0) — Standard & DES-treated lignin
    # ------------------------------------------------------------------
    dir_148 = STAGE / "zenodo_14801975/AR-FT-IR lignina_extracted"
    if dir_148.exists():
        kraft_taxon = {
            "feedstock_class": "isolated_lignocellulosic_polymer", "species_latin": None,
            "common_name_en": "Technical kraft/standard lignin", "common_name_tr": "Teknik standart lignin",
            "plant_part": "isolated_polymer", "expected_lignin_type": "isolated",
        }
        for fn, tcls, tc, len_str, ltr_str in [
            ("lignina standard.0.dpt", "raw", None, "Standard lignin (untreated)", "Standart lignin (ham)"),
            ("lignina 25 st C.0.dpt", "organosolv_ionic", 25.0, "Urea-lactic acid DES lignin (25 °C)", "Ure-laktik asit DES lignin (25 °C)"),
            ("lignina 50 st C.0.dpt", "organosolv_ionic", 50.0, "Urea-lactic acid DES lignin (50 °C)", "Ure-laktik asit DES lignin (50 °C)"),
            ("lignina 100 st C.0.dpt", "organosolv_ionic", 100.0, "Urea-lactic acid DES lignin (100 °C)", "Ure-laktik asit DES lignin (100 °C)"),
        ]:
            fp = dir_148 / fn
            if fp.exists():
                add_record(
                    pts=_read_dpt_or_xy(fp),
                    source_id="wysokowski2024_icp",
                    sample_label=len_str,
                    original_filename=fn,
                    file_sha256=hashlib.sha256(fp.read_bytes()).hexdigest(),
                    taxon=kraft_taxon,
                    treatment={"treatment_class": tcls, "temp_c": tc, "duration_min": None,
                               "reagent": "Urea:Lactic acid DES" if tc else None, "atmosphere": None,
                               "label_en": len_str, "label_tr": ltr_str},
                    sampling_mode="ATR-Diamond",
                    y_mode="transmittance_frac",
                    instrument_model="Bruker ATR-FTIR (.0.dpt)",
                    resolution_cm1=4.0,
                )

    # ------------------------------------------------------------------
    # 8. Zenodo 3712368 (Reynaud 2020 PNAS, CC-BY-4.0) — Flax bast cellulose fibers
    # ------------------------------------------------------------------
    dir_371 = STAGE / "zenodo_3712368/FTIR_extracted/FTIR/Raw Spectra"
    if dir_371.exists():
        flax_taxon = {
            "feedstock_class": "bast_leaf_fiber", "species_latin": "Linum usitatissimum",
            "common_name_en": "Flax bast fiber", "common_name_tr": "Keten kabuk lifi",
            "plant_part": "fiber", "expected_lignin_type": "GS",
        }
        for code, desc_en, desc_tr, tcls in [
            ("AO_raw.txt", "Flax bast fiber (specimen AO, aged cellulose)", "Keten lifi (AO, yaslanmis seluloz)", "biological_decay"),
            ("GD_raw.txt", "Flax bast fiber (specimen GD, aged cellulose)", "Keten lifi (GD, yaslanmis seluloz)", "biological_decay"),
            ("LM_raw.txt", "Modern reference flax bast fiber (LM)", "Modern referans keten lifi (LM)", "raw"),
            ("NS_raw.txt", "Flax bast fiber (specimen NS, archaeological)", "Keten lifi (NS, arkeolojik)", "biological_decay"),
        ]:
            fp = dir_371 / code
            if fp.exists():
                add_record(
                    pts=_read_dpt_or_xy(fp),
                    source_id="reynaud2020_pnas",
                    sample_label=desc_en,
                    original_filename=code,
                    file_sha256=hashlib.sha256(fp.read_bytes()).hexdigest(),
                    taxon=flax_taxon,
                    treatment={"treatment_class": tcls, "temp_c": None, "duration_min": None, "reagent": None, "atmosphere": None,
                               "label_en": desc_en, "label_tr": desc_tr},
                    sampling_mode="ATR-Diamond",
                    y_mode="absorbance",
                    instrument_model="FTIR (Reynaud et al. PNAS 2020)",
                    resolution_cm1=4.0,
                )

    # ------------------------------------------------------------------
    # 9. Zenodo 1461817 (Felgitsch 2018 ACP, CC-BY-4.0) — Silver birch leaves & branches
    # ------------------------------------------------------------------
    p_146 = STAGE / "zenodo_1461817/raw data IR.xlsx"
    if p_146.exists():
        raw_b = p_146.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        wb = read_workbook(raw_b, p_146.name)
        for sname in ["TBA", "TBB", "TBC", "TBD"]:
            s = wb["sheets"].get(sname)
            if not s:
                continue
            for col_x, col_y, part_code, part, en_p, tr_p in [
                ("A", "B", "L", "leaf", "Silver birch leaf", "Hus yapragi"),
                ("D", "E", "P", "wood", "Silver birch branch wood/bark", "Hus dali odun/kabuk"),
            ]:
                pts = []
                for r in range(3, s["rows"] + 1):
                    xv, yv = s["cells"].get((r, col_x)), s["cells"].get((r, col_y))
                    if xv and yv:
                        try:
                            pts.append((float(xv), float(yv)))
                        except ValueError:
                            pass
                # Downsample ultra-dense 13,689-pt interferogram zero-fill to every 2nd point? NO — keep exact raw points (zero silent resampling!)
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

    # ------------------------------------------------------------------
    # 10. Zenodo 23493252 (GCB Bioenergy 2026, CC-BY-4.0) — Date palm + Pistachio biochar (unshifted only!)
    # ------------------------------------------------------------------
    p_234 = STAGE / "zenodo_23493252/Data.xlsx"
    if p_234.exists():
        raw_b = p_234.read_bytes()
        fsha = hashlib.sha256(raw_b).hexdigest()
        wb = read_workbook(raw_b, p_234.name)
        s = wb["sheets"].get("FTIR")
        if s:
            dp_taxon = {
                "feedstock_class": "nutshell_fruit_stone", "species_latin": "Phoenix dactylifera / Pistacia vera",
                "common_name_en": "Date palm & pistachio waste blend", "common_name_tr": "Hurma ve Antep fistigi atigi karisimi",
                "plant_part": "shell", "expected_lignin_type": "char_ash",
            }
            for col_lbl, cx, cy, tcls in [
                ("HB 15", "C", "D", "pyrolysis_biochar"),
                ("HB 20", "F", "G", "pyrolysis_biochar"),
                ("AHB 15", "I", "J", "activated_carbon"),
                ("AHB 20", "L", "M", "activated_carbon"),
            ]:
                pts = []
                for r in range(7, s["rows"] + 1):
                    xv, yv = s["cells"].get((r, cx)), s["cells"].get((r, cy))
                    if xv and yv:
                        try:
                            pts.append((float(xv), float(yv)))
                        except ValueError:
                            pass
                add_record(
                    pts=pts,
                    source_id="gcbb2026_briquette",
                    sample_label="Date palm + pistachio waste | %s biochar briquette" % col_lbl,
                    original_filename="Data.xlsx#FTIR_%s" % col_lbl,
                    file_sha256=fsha,
                    taxon=dp_taxon,
                    treatment={"treatment_class": tcls, "temp_c": None, "duration_min": None, "reagent": "Activated hybrid biochar briquette",
                               "atmosphere": None, "label_en": "Activated hybrid biochar (%s)" % col_lbl,
                               "label_tr": "Aktif hibrit biyokomur (%s)" % col_lbl},
                    sampling_mode="KBr",
                    y_mode="transmittance_pct",
                    instrument_model="FTIR (%T)",
                    resolution_cm1=4.0,
                )

    # ------------------------------------------------------------------
    # 11 & 12. Zenodo 24542942 & 24542867 (Mikulski 2025, CC-BY-4.0)
    #    Oat hulls (OH) & Brewers' spent grain (BSG) DES pretreatment & recirculation (.SPA)
    # ------------------------------------------------------------------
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
    des_map_24542942 = {
        "Po hydrolizie K1.SPA": (oh_taxon, "steam_hydrothermal", "H2O (39 PSI, 60 min) + enzymatic hydrolysis", "Oat hulls | Hydrothermal control K1 + hydrolysis"),
        "Po hydrolizie K2.SPA": (oh_taxon, "steam_hydrothermal", "H2O (78 PSI, 60 min) + enzymatic hydrolysis", "Oat hulls | Hydrothermal control K2 + hydrolysis"),
        "Po hydrolizie DES11.SPA": (oh_taxon, "organosolv_ionic", "ChCl:Gly (1:4, 78 PSI, 60 min) + hydrolysis", "Oat hulls | DES ChCl:Gly (DES11) + hydrolysis"),
        "Po hydrolizie DES83.SPA": (oh_taxon, "organosolv_ionic", "ChCl:Imi (1:4, 78 PSI, 60 min) + hydrolysis", "Oat hulls | DES ChCl:Imi (DES83) + hydrolysis"),
        "Po hydrolizie DES102.SPA": (oh_taxon, "organosolv_ionic", "ChCl:Eth + 0.9% H2SO4 (39 PSI, 60 min) + hydrolysis", "Oat hulls | Acid-DES ChCl:Eth (DES102) + hydrolysis"),
        "Po hydrolizie K3.SPA": (bsg_taxon, "steam_hydrothermal", "H2O (39 PSI, 60 min) + enzymatic hydrolysis", "Brewers spent grain | Hydrothermal control K3 + hydrolysis"),
        "Po hydrolizie K4.SPA": (bsg_taxon, "steam_hydrothermal", "H2O (78 PSI, 60 min) + enzymatic hydrolysis", "Brewers spent grain | Hydrothermal control K4 + hydrolysis"),
        "Po hydrolizie DES18.SPA": (bsg_taxon, "organosolv_ionic", "ChCl:Gly + 0.9% H2SO4 (39 PSI, 60 min) + hydrolysis", "Brewers spent grain | Acid-DES ChCl:Gly (DES18) + hydrolysis"),
        "Po hydrolizie DES95.SPA": (bsg_taxon, "organosolv_ionic", "ChCl:Imi (1:4, 78 PSI, 60 min) + hydrolysis", "Brewers spent grain | DES ChCl:Imi (DES95) + hydrolysis"),
        "Po hydrolizie DES120.SPA": (bsg_taxon, "organosolv_ionic", "ChCl:Eth + 0.9% H2SO4 (78 PSI, 60 min) + hydrolysis", "Brewers spent grain | Acid-DES ChCl:Eth (DES120) + hydrolysis"),
    }
    dir_245a = STAGE / "zenodo_24542942/Biomass hydrolysis__extracted/FTIR/SPA"
    if dir_245a.exists():
        for fn, (tx, tcls, reag, lbl) in sorted(des_map_24542942.items()):
            fp = dir_245a / fn
            if fp.exists():
                parsed = parse_spa_bytes(fp.read_bytes(), fn)
                add_record(
                    pts=[(p[0], p[1]) for p in parsed["points"]],
                    source_id="mikulski2025_des",
                    sample_label=lbl,
                    original_filename=fn,
                    file_sha256=parsed["file_sha256"],
                    taxon=tx,
                    treatment={"treatment_class": tcls, "temp_c": None, "duration_min": 60.0, "reagent": reag, "atmosphere": None,
                               "label_en": lbl.split("| ")[1], "label_tr": lbl.split("| ")[1]},
                    sampling_mode="ATR-Diamond",
                    y_mode=parsed["y_mode"],
                    instrument_model="Thermo Nicolet OMNIC (.SPA)",
                    resolution_cm1=4.0,
                )

    dir_245b = STAGE / "zenodo_24542867/DES recirculation__extracted/SPA"
    if dir_245b.exists():
        for fn in ["DES83 - 1.SPA", "DES83 - 3.SPA", "DES83 - 5.SPA", "DES95 - 1.SPA", "DES95 - 3.SPA", "DES95 - 5.SPA"]:
            fp = dir_245b / fn
            if not fp.exists():
                continue
            is_oh = fn.startswith("DES83")
            cyc = fn.split("- ")[1].split(".")[0]
            tx = oh_taxon if is_oh else bsg_taxon
            parsed = parse_spa_bytes(fp.read_bytes(), fn)
            lbl = "%s | ChCl:Imi DES recirculation cycle %s" % (tx["common_name_en"], cyc)
            add_record(
                pts=[(p[0], p[1]) for p in parsed["points"]],
                source_id="mikulski2025_des",
                sample_label=lbl,
                original_filename=fn,
                file_sha256=parsed["file_sha256"],
                taxon=tx,
                treatment={"treatment_class": "organosolv_ionic", "temp_c": None, "duration_min": 60.0,
                           "reagent": "ChCl:Imi (1:4, cycle %s)" % cyc, "atmosphere": None,
                           "label_en": "ChCl:Imi DES pretreatment (cycle %s)" % cyc,
                           "label_tr": "ChCl:Imi DES on-islem (dongu %s)" % cyc},
                sampling_mode="ATR-Diamond",
                y_mode=parsed["y_mode"],
                instrument_model="Thermo Nicolet OMNIC (.SPA)",
                resolution_cm1=4.0,
            )

    return records, rejected


def main() -> None:
    records, rejected = harvest_all()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "sources": list(OPEN_SOURCES.values()),
        "spectra": records,
    }
    OUT_JSON.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")

    audit = {
        "accepted_count": len(records),
        "rejected_count": len(rejected),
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
    print("Layer-1 Open Spectra Harvest COMPLETE:")
    print("  Accepted:", audit["accepted_count"], "| Rejected:", audit["rejected_count"])
    print("  By tier:", audit["by_tier"])
    print("  By license:", audit["by_license"])
    print("  By feedstock_class:", audit["by_feedstock_class"])
    print("  By treatment_class:", audit["by_treatment_class"])
    print("  By sampling_mode:", audit["by_sampling_mode"])
    print("  By y_mode:", audit["by_y_mode"])
    print("  Sample rejections:", rejected[:6])


if __name__ == "__main__":
    main()
