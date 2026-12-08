"""Build EZFTIR v3.0 Dual-Core Hybrid SQLite Biomass FTIR Reading Database + Research Datasets.

Combines:
  Layer 1 (Open-Access Raw Spectra):
    - qa/v30_db_build/layer1_spectra_verified.json (verified CC-BY-4.0 experimental lignocellulosic spectra)
  Layer 2 (Active-SCIE Verbatim Literature Observations & Knowledge Graph):
    - qa/v03_flagship_scie_kb_2026-11-25/biomass_ftir_kb_v1_backup.json + scripts/flagship_kb_spec.py
      (strictly lignocellulosic: removes microalgae_aquatic profile & BIO31 band -> 21 profiles, 103 bands;
       reconciles BIO03/06/57 bounds & BIO54/103 SiO2 distinction)
    - qa/v30_db_build/undermind_ft_v3_observations.json (32 Undermind full-text classic PDFs)
    - qa/v30_db_build/pmc_harvest_v3.json (rebalanced active-SCIE PMC JATS XML tables with full-article
      sampling_mode & 3-layer taxonomy)

Outputs:
  - ftir_app/data/biomass_ftir_db.sqlite (portable single-file SQLite v3.0 + FTS5 + zlib float32 + d1 FP)
  - ftir_app/data/biomass_ftir_kb.json (synchronized runtime KB v3.0.0)
  - data/biomass_ftir_spectra_manifest.csv (Layer-1 verified open spectra manifest)
  - data/scie_biomass_ftir_observations.csv (Layer-2 flat active-SCIE empirical observations)
  - data/scie_biomass_ftir_band_summary.csv (103-band empirical summary + ATR-KBr physical notes)
  - data/scie_biomass_ftir_misassignment_audit.csv (quarantined published SCIE misassignments)
  - data/scie_biomass_ftir_sources.bib (pure 7-bit ASCII LaTeX BibTeX for all sources)
"""

import csv
import hashlib
import json
import math
import re
import sqlite3
import statistics
import sys
import unicodedata
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

import build_flagship_kb_v2 as kbv2
from flagship_kb_spec import (
    MANUAL_MISASSIGNMENT_AUDIT,
    NEW_CANONICAL_BANDS,
    NEW_CORROBORATION_RULES,
    NEW_INDICES,
    NEW_PROFILES,
    UNDERMIND_FULLTEXT_OBSERVATIONS,
    UNDERMIND_NEW_SOURCES,
)
from ftir_app.biomass_kb import _escape_bibtex_text, _format_bibtex_pages
from ftir_app.db import (
    DB_SCHEMA_SQL,
    DB_SCHEMA_VERSION,
    compute_fingerprint_d1,
    decode_xy_blob,
    encode_xy_blob,
)
from ftir_app.physics import audit_ftir_peak_table, compute_loi_star, compute_phase_simplex

KB_V1_BACKUP = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "biomass_ftir_kb_v1_backup.json"
LAYER1_JSON = ROOT / "qa" / "v40_mega_db" / "layer1_spectra_v4_verified.json"
PMC_V3_JSON = ROOT / "qa" / "v40_mega_db" / "pmc_harvest_v4.json"
UNDERMIND_V3_JSON = ROOT / "qa" / "v30_db_build" / "undermind_ft_v3_observations.json"
UNDERMIND_V4_JSON = ROOT / "qa" / "v40_mega_db" / "undermind_ft_v4_additions.json"

SQLITE_OUT = ROOT / "ftir_app" / "data" / "biomass_ftir_db.sqlite"
KB_JSON_OUT = ROOT / "ftir_app" / "data" / "biomass_ftir_kb.json"
DATA_DIR = ROOT / "data"

# Strict lignocellulosic scope: remove legacy microalgae opt-in completely
REMOVED_PROFILES = {"microalgae_aquatic"}
REMOVED_BANDS = {"BIO31"}

# Genuinely non-lignocellulosic / off-topic sources excluded from clean Layer-2 band_observations
# (nanoparticles, geopolymers, sludge/fat, insect chitin, synthetic plastics/PVA/PBS/PHBV, dyes,
#  pharmaceutical tablets, Portland cement bricks, microalgae, microbiological/selenium studies)
EXCLUDED_L2_SOURCES: Set[str] = {
    "dehghani2024", "manjarrezpaba2025", "carrillobeltran2025", "picazocamilo2025",
    "das2025", "kamnev2021", "sanchezosorno2022", "bulak2023", "tondi2019",
    "altohamy2020", "li2023", "cerdan2022", "ferreira2022", "dintcheva2025",
    "pangan2021", "martinez2016", "ferreira2021", "visco2026", "estradaurbina2018",
    "zhou2022", "eltanbouly2025", "anwaar2024", "hazzam2025", "molla2022_rsos",
    "abdelhamied2022", "salgado2024", "salgado2024_2", "dawwam2022", "coman2024",
    "abbasi2022", "lazar2024", "stanciu2023", "ji2021", "barone2020",
    "creteanu2025", "calvani2020", "ospanov2025",
}

# Broken, negative-finding, dye, or XML column-header-bleed verbatim strings rejected from clean Layer-2
BROKEN_OBS_RE = re.compile(
    r"(absent\s+peak|no\s+peaks?\s+in|not\s+detected|not\s+observed|"
    r"distribution\s+of\s+functional\s+groups|crystal\s+violet|methylene\s+blue|"
    r"from\s+cv\s+or\s+mb|\bch3\s*[–-]\s*n\+)",
    re.I,
)

# Verified false-positive or non-lignocellulosic quarantine exclusions (DB-01 reverse audit)
EXCLUDED_MANUAL_AUDIT_IDS: Set[str] = {"AUD05", "AUD06"}  # microalgae Galdieria sulphuraria
EXCLUDED_AUTO_MIS_RULES_BY_CITEKEY: Set[Tuple[str, str]] = {
    ("Zhu21", "MIS_CELLULOSE_ESTER_1740"),      # XML column-header bleed, not author error
    ("Kaz22", "MIS_CH3_AS_CH2_2960"),           # DFT-verified betulin alkene =CH2
    ("Kru24", "MIS_CH3_AS_CH2_2960"),           # Valid cellulose-amine -CH2- shift
    ("Nak24", "MIS_CH3_AS_CH2_2960"),           # Valid carboxymethyl -O-CH2-COO- shift
    ("Moh26", "MIS_CO2_UNSUBTRACTED_AS_SAMPLE"),  # CO2 capture study measuring adsorbed CO2
    ("Bar20a", "MIS_XYLAN_1230_AS_CARBONYL"),   # Faix (1991) Table 2 coupled C-C+C-O+C=O notation
    ("Ion20", "MIS_XYLAN_1230_AS_CARBONYL"),    # Faix (1991) Table 2 coupled notation
    ("Bar21a", "MIS_XYLAN_1230_AS_CARBONYL"),   # Faix (1991) Table 2 coupled notation
    ("Lia23", "MIS_XYLAN_1230_AS_CARBONYL"),    # Faix (1991) Table 2 coupled notation
}

# Bel25 acetylated pine + brown-rot decay spectra mislabeled as organosolv_ionic (DB-04)
BEL25_DECAY_SPEC_IDS: Set[str] = {"SPEC0074", "SPEC0077", "SPEC0078", "SPEC0079"}

# Layer-1 license & physical-state forensic overrides (DB v4.0.3):
# - SPEC2239 (ferulic_acid_nist_C1135246.jdx) carries 'Copyright (C) 1987 by the Coblentz Society' -> EXCLUDED.
# - SPEC2237 (vanillin) and SPEC2238 (syringaldehyde) carry '##STATE=gas' and '##OWNER=NIST Standard Reference Data Program'.
EXCLUDED_L1_SPEC_IDS: Set[str] = {"SPEC2239"}
L1_SAMPLING_MODE_OVERRIDES: Dict[str, str] = {
    "SPEC2237": "Gas-Phase-Transmission",
    "SPEC2238": "Gas-Phase-Transmission",
}
L1_LICENSE_OVERRIDES: Dict[str, str] = {
    "SPEC2237": "NIST-SRD-69",
    "SPEC2238": "NIST-SRD-69",
}

# Crossref/DataCite-verified metadata patches for Layer-1/2 key sources (synced with manuscript refs.bib)
CROSSREF_SOURCE_PATCHES: Dict[str, Dict[str, Any]] = {
    "Ter22": {
        "authors_list": [
            "Terzopoulou, Zoi", "Xanthopoulou, Eleftheria", "Pardalis, Nikolaos",
            "Pappa, Christina P.", "Torofias, Stylianos", "Triantafyllidis, Konstantinos S.",
            "Bikiaris, Dimitrios N.",
        ],
        "volume": "27", "issue": "23", "pages": "8143",
    },
    "Mol26": {
        "authors_list": [
            "Moles, Samuel", "Mosteo, Rosa", "Romero-Sarria, Francisca",
            "García-Muñoz, Patricia", "Rodríguez-Chueca, Jorge",
        ],
        "volume": "33", "issue": "4", "pages": "1237-1249",
    },
    "Mik22": {
        "authors_list": ["Mikulski, Dawid", "Kłosowski, Grzegorz"],
        "volume": "12", "issue": "1", "pages": "4561",
    },
    "Bel25": {
        "authors_list": ["Belt, Tiina", "Awais, Muhammad"],
        "volume": "59", "issue": "1", "pages": "13",
    },
    "Kar24a": {
        "authors_list": ["Karim, Adnan Asad", "Martínez-Cartas, María Lourdes", "Cuevas-Aranda, Manuel"],
        "volume": "16", "issue": "11", "pages": "1529",
    },
    "Kar24b": {
        "authors_list": ["Karim, Adnan Asad", "Martínez-Cartas, María Lourdes", "Cuevas-Aranda, Manuel"],
        "volume": "183", "issue": "", "pages": "106801",
    },
    "Bad20": {
        "authors_list": ["Báder, Mátyás", "Németh, Róbert", "Sandak, Jakub", "Sandak, Anna"],
        "volume": "27", "issue": "12", "pages": "6811-6829",
    },
    "Kex12": {
        "volume": "5", "issue": "1", "pages": "11",
    },
    "Mad26": {
        "authors_list": ["Madu, Acholam Chijioke", "Letshwenyo, Moatlhodi Wise"],
    },
    "She26": {
        "authors_list": ["Sherwood, Patrick"],
    },
    "Pop07": {
        "authors_list": [
            "Popescu, Carmen-Mihaela", "Popescu, Maria-Cristina", "Singurel, Ghiță",
            "Vasile, Cornelia", "Argyropoulos, Dimitris S.", "Willför, Stefan",
        ],
    },
    "Zha24": {
        "year": 2025,
    },
    "Gcb26": {
        "authors_list": ["Nikkhah Shahmirzadi, Azadeh", "Najafi, Saeed Kazemi", "Younesi, Habibollah"],
        "title": "Production and Evaluation of Activated Hybrid Biochar Briquettes From Date Palm and Pistachio Wastes: Thermochemical, Physical, and Mechanical Behavior",
    },
    "NistIR": {
        "authors_list": ["NIST Mass Spectrometry Data Center"],
    },
}

# Reconciled empirical band bounds & physical shift mechanism notes
BOUND_FIXES: Dict[str, Tuple[float, float]] = {
    "BIO03": (3425.0, 3498.0),
    "BIO06": (3205.0, 3250.0),
    "BIO57": (3580.0, 3625.0),
}

SHIFT_MECHANISM_NOTES: Dict[str, Tuple[str, str]] = {
    "BIO04": (
        "Composite shift (~55-61 cm-1): combines hygroscopic KBr adsorbed water (~3420-3450 cm-1), "
        "ATR penetration-depth weighting (dp ~ 1/v) + anomalous dispersion across the 400 cm-1 O-H envelope, "
        "and KBr pressing H-bond effects. Do NOT attribute solely to anomalous dispersion.",
        "Bilesik kayma (~55-61 cm-1): higroskopik KBr adsorbe suyu (~3420-3450 cm-1), 400 cm-1 genisligindeki O-H "
        "zarfinda ATR nufuz derinligi (dp ~ 1/v) + anomal dispersiyon ve KBr presleme H-bagi etkilerinin toplamidir.",
    ),
    "BIO40": (
        "Diamond-ATR anomalous dispersion and penetration-depth shift (-5 to -8 cm-1) typical of intense carbohydrate C-O stretches.",
        "Guclu karbonhidrat C-O gerilmelerinde tipik elmas-ATR anomal dispersiyon ve nufuz derinligi kaymasi (-5 ile -8 cm-1).",
    ),
    "BIO38": (
        "Diamond-ATR anomalous dispersion and penetration-depth shift (-4 to -7 cm-1) on strong pyranose ring/C-O-C mode.",
        "Guclu piranoz halka/C-O-C modunda elmas-ATR anomal dispersiyon ve nufuz derinligi kaymasi (-4 ile -7 cm-1).",
    ),
    "BIO22": (
        "Spectroscopically stable aromatic skeletal anchor (~0 cm-1 ATR vs KBr offset); ideal internal reference band.",
        "Spektroskopik olarak kararli aromatik iskelet capasi (~0 cm-1 ATR-KBr farki); ideal ic referans bandi.",
    ),
    "BIO45": (
        "Spectroscopically stable beta-(1->4) glycosidic anchor (~0 cm-1 ATR vs KBr offset); reliable in both ATR and KBr.",
        "Spektroskopik olarak kararli beta-(1->4) glikozidik capa (~0 cm-1 ATR-KBr farki); hem ATR hem KBr'de guvenilir.",
    ),
}

# Publisher inference from DOI prefix or journal name
def infer_publisher(doi: str, journal: str) -> str:
    d = (doi or "").lower()
    j = (journal or "").lower()
    if d.startswith("10.3390/"):
        return "MDPI"
    if d.startswith("10.1016/"):
        return "Elsevier"
    if d.startswith(("10.1007/", "10.1186/", "10.1038/")):
        return "Springer Nature"
    if d.startswith("10.1021/"):
        return "ACS"
    if d.startswith("10.1039/"):
        return "RSC"
    if d.startswith("10.1371/"):
        return "PLOS"
    if d.startswith("10.3389/"):
        return "Frontiers"
    if d.startswith(("10.1002/", "10.1111/")):
        return "Wiley"
    if d.startswith("10.1515/"):
        return "De Gruyter"
    if d.startswith("10.1080/"):
        return "Taylor & Francis"
    if d.startswith("10.15376/"):
        return "BioResources (NCSU)"
    if d.startswith("10.1073/"):
        return "PNAS"
    if d.startswith("10.1098/"):
        return "Royal Society"
    if d.startswith("10.5194/"):
        return "Copernicus"
    if d.startswith("10.5281/"):
        return "Zenodo"
    if d.startswith("10.6084/"):
        return "Figshare"
    if d.startswith("10.18434/"):
        return "NIST"
    if "elsevier" in j or "bioresource technology" in j or "carbohydrate polymers" in j or "fuel" == j:
        return "Elsevier"
    return "Academic Publisher"


def to_ascii_latex(text: str) -> str:
    """Convert Unicode text to pure 7-bit ASCII safe for BibTeX."""
    if not text:
        return ""
    repl = {
        "\u2013": "--", "\u2014": "---", "\u2212": "-", "\u00b0": " deg ",
        "\u00b1": "+/-", "\u00d7": "x", "\u2018": "'", "\u2019": "'",
        "\u201c": '"', "\u201d": '"', "\u03b1": "alpha", "\u03b2": "beta",
        "\u03b3": "gamma", "\u03bc": "u", "\u00b5": "u", "\u00b2": "2",
        "\u00b3": "3", "\u207b": "-", "\u00b9": "1", "\u2082": "2",
        "\u2083": "3", "\u2084": "4", "\u0142": "l", "\u0141": "L",
        "\u0131": "i", "\u0130": "I", "\u015f": "s", "\u015e": "S",
        "\u011f": "g", "\u011e": "G", "\u00e7": "c", "\u00c7": "C",
        "\u00f6": "o", "\u00d6": "O", "\u00fc": "u", "\u00dc": "U",
    }
    s = text
    for k, v in repl.items():
        s = s.replace(k, v)
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode("ascii")
    s = re.sub(r"\s+", " ", s).strip()
    return s


def make_bibtex_entry(src: Dict[str, Any]) -> str:
    ck = to_ascii_latex(src["cite_key"])
    authors_raw = src.get("authors_list") or [
        a.strip() for a in str(src.get("authors") or "Unknown").split(";") if a.strip()
    ]
    authors = " and ".join(_escape_bibtex_text(a) for a in authors_raw) if authors_raw else "Unknown"
    title_raw = (src.get("title") or "").replace("ofEucalyptus globulusWood", "of Eucalyptus globulus Wood")
    title = _escape_bibtex_text(title_raw)
    journal = _escape_bibtex_text(src.get("journal") or "")
    year = int(src.get("year") or 2024)
    doi = to_ascii_latex(src.get("doi") or "")
    vol = _escape_bibtex_text(str(src.get("volume") or ""))
    num = _escape_bibtex_text(str(src.get("issue") or ""))
    pages_raw = str(src.get("pages") or "")
    pages = _format_bibtex_pages(pages_raw) if pages_raw else ""
    is_repo = src.get("source_tier") == "open_repo_verified"
    etype = src.get("entry_type") or ("misc" if is_repo else "article")
    lines = [f"@{etype}{{{ck},"]
    lines.append(f"  author = {{{authors}}},")
    lines.append(f"  title = {{{{{title}}}}},")
    if is_repo:
        lines.append(f"  howpublished = {{{journal}}},")
    elif etype == "incollection":
        lines.append(f"  booktitle = {{{journal}}},")
    else:
        lines.append(f"  journal = {{{journal}}},")
    lines.append(f"  year = {{{year}}},")
    if vol:
        lines.append(f"  volume = {{{vol}}},")
    if num:
        lines.append(f"  number = {{{num}}},")
    if pages:
        lines.append(f"  pages = {{{pages}}},")
    if doi:
        lines.append(f"  doi = {{{doi}}},")
    lines.append("}")
    return "\n".join(lines)


def normalize_sampling_mode_std(m: str) -> str:
    low = (m or "unspecified").strip().lower()
    if low in ("atr-diamond", "atr_diamond", "diamond_atr"):
        return "ATR-Diamond"
    if low in ("atr-znse", "atr_znse"):
        return "ATR-ZnSe"
    if low in ("atr-ge", "atr_ge"):
        return "ATR-Ge"
    if low == "atr":
        return "ATR"
    if low == "kbr":
        return "KBr"
    if low == "drifts":
        return "DRIFTS"
    if low == "pas":
        return "PAS"
    if low in ("transmission-film", "transmission", "trans"):
        return "Transmission-Film"
    if low.startswith("mixed"):
        return m
    return "unspecified"


def normalize_treatment_class(raw_tr: Any) -> str:
    s = (";".join(raw_tr) if isinstance(raw_tr, list) else str(raw_tr or "")).lower()
    if "activated_carbon" in s:
        return "activated_carbon"
    if "hydrochar" in s or "htc" in s:
        return "hydrochar_htc"
    if "biochar" in s or "pyroly" in s:
        return "pyrolysis_biochar"
    if "torref" in s:
        return "torrefaction"
    if "alkali" in s or "mercer" in s:
        return "alkali"
    if "organosolv" in s or "ionic" in s or "des" in s:
        return "organosolv_ionic"
    if "steam" in s or "hydrothermal" in s:
        return "steam_hydrothermal"
    if "acid" in s:
        return "acid"
    if "biological" in s or "decay" in s or "weather" in s:
        return "biological_decay"
    if "mechanical" in s or "milling" in s:
        return "mechanical_modification"
    if "ash" in s:
        return "ash"
    return "raw"


HARDWOOD_GENERA = ("populus", "fagus", "quercus", "betula", "eucalyptus", "salix", "acer", "alnus", "fraxinus", "tectona")
SOFTWOOD_GENERA = ("pinus", "picea", "abies", "larix", "pseudotsuga", "tsuga", "cedrus", "cryptomeria", "cunninghamia")
RICE_GENERA = ("oryza",)
BAMBOO_GENERA = ("phyllostachys", "bambusa", "dendrocalamus")
GRASS_CEREAL_GENERA = ("triticum", "zea", "hordeum", "saccharum", "miscanthus", "panicum", "avena")


def reconcile_feedstock_class_from_species(fc: str, species_latin: Optional[str]) -> str:
    """Prevent botanical genus/feedstock mismatches in multi-species literature tables."""
    fc_norm = (fc or "lignocellulosic_general").strip()
    if not species_latin or fc_norm in ("isolated_lignocellulosic_polymer", "char_ash"):
        return fc_norm
    genus = species_latin.strip().lower().split()[0]
    if genus in HARDWOOD_GENERA and fc_norm in ("softwood", "bamboo", "cereal_straw_grass", "rice_husk_straw", "lignocellulosic_general"):
        return "hardwood"
    if genus in SOFTWOOD_GENERA and fc_norm in ("hardwood", "bamboo", "cereal_straw_grass", "rice_husk_straw", "lignocellulosic_general"):
        return "softwood"
    if genus in RICE_GENERA and fc_norm in ("softwood", "hardwood", "bamboo", "lignocellulosic_general"):
        return "rice_husk_straw"
    if genus in BAMBOO_GENERA and fc_norm in ("softwood", "hardwood", "lignocellulosic_general"):
        return "bamboo"
    if genus in GRASS_CEREAL_GENERA and fc_norm in ("softwood", "hardwood", "bamboo"):
        return "cereal_straw_grass"
    return fc_norm


def expected_lignin_from_class(fc: str) -> str:
    if fc == "softwood":
        return "G"
    if fc in ("hardwood", "nutshell_fruit_stone"):
        return "GS"
    if fc in ("cereal_straw_grass", "rice_husk_straw", "bamboo", "agro_pomace_husk"):
        return "HGS"
    if fc == "isolated_lignocellulosic_polymer":
        return "isolated"
    return "mixed"


def main() -> None:
    kb_v1 = json.loads(KB_V1_BACKUP.read_text(encoding="utf-8"))
    layer1 = json.loads(LAYER1_JSON.read_text(encoding="utf-8"))
    pmc_v3 = json.loads(PMC_V3_JSON.read_text(encoding="utf-8"))
    undermind_v3 = json.loads(UNDERMIND_V3_JSON.read_text(encoding="utf-8"))
    if UNDERMIND_V4_JSON.exists():
        um4 = json.loads(UNDERMIND_V4_JSON.read_text(encoding="utf-8"))
        undermind_v3["extra_sources"] = list(undermind_v3.get("extra_sources", [])) + list(um4.get("extra_sources", []))
        undermind_v3["observations"] = list(undermind_v3.get("observations", [])) + list(um4.get("observations", []))

    # 1. Build 21 strictly lignocellulosic profiles (removing microalgae_aquatic)
    profiles: List[Dict[str, Any]] = []
    for p in kb_v1["profiles"] + list(NEW_PROFILES):
        if p["id"] in REMOVED_PROFILES:
            continue
        pc = json.loads(json.dumps(p))
        if pc["id"] in ("raw_lignocellulosic_general", "wood_softwood_G", "wood_hardwood_GS", "herbaceous_grass_HGS", "thermochemical_torrefied_hydrochar"):
            if "ACETYL_HEMI_INDEX" not in pc["applicable_index_ids"]:
                pc["applicable_index_ids"].append("ACETYL_HEMI_INDEX")
        if pc["id"] in ("wood_softwood_G", "wood_hardwood_GS", "thermochemical_torrefied_hydrochar"):
            if "UNCONJ_TO_CONJ_CO" not in pc["applicable_index_ids"]:
                pc["applicable_index_ids"].append("UNCONJ_TO_CONJ_CO")
        profiles.append(pc)
    valid_profile_ids = {p["id"] for p in profiles}

    # 2. Build 103 strictly lignocellulosic canonical bands (removing BIO31 + reconciling bounds)
    bands: List[Dict[str, Any]] = []
    for b in kb_v1["bands"]:
        if b["id"] in REMOVED_BANDS:
            continue
        bc = json.loads(json.dumps(b))
        bc["name_tr"] = bc["name_tr"].replace("(kar)", "(kömür)").replace("alifatik kar)", "alifatik kömür)")
        bc["assignment_tr"] = bc["assignment_tr"].replace("sıcaklık karlarındaki", "sıcaklık biyokömürlerindeki")
        prof_set = [pid for pid in bc["profiles"] if pid in valid_profile_ids]
        for old_p, added_ps in kbv2.PROFILE_EXPANSION_MAP.items():
            if old_p in prof_set:
                for np in added_ps:
                    if np in valid_profile_ids and np not in prof_set:
                        prof_set.append(np)
        if bc["id"] == "BIO25" and "raw_lignocellulosic_general" not in prof_set:
            prof_set.append("raw_lignocellulosic_general")
        bc["profiles"] = prof_set
        bands.append(bc)

    for nb in NEW_CANONICAL_BANDS:
        if nb["id"] in REMOVED_BANDS:
            continue
        bc = json.loads(json.dumps(nb))
        bc["profiles"] = [pid for pid in bc["profiles"] if pid in valid_profile_ids]
        bands.append(bc)

    # Apply empirical bound reconciliations & clarify BIO54 vs BIO103 SiO2 roles
    for b in bands:
        if b["id"] in BOUND_FIXES:
            b["wn_min"], b["wn_max"] = BOUND_FIXES[b["id"]]
        if b["id"] == "BIO54":
            b["name_en"] = "Biogenic / Amorphous Silica (SiO₂) Si–O–Si Bending"
            b["name_tr"] = "Biyojenik / Amorf Silika (SiO₂) Si–O–Si Eğilmesi"
        elif b["id"] == "BIO103":
            b["name_en"] = "Crystalline Quartz / Silicate (SiO₂) O–Si–O Lattice Bend"
            b["name_tr"] = "Kristal Kuvars / Silikat (SiO₂) O–Si–O Örgüsü Eğilmesi"

    bands.sort(key=lambda b: (-float(b["wn_center"]), b["id"]))
    bands_by_id = {b["id"]: b for b in bands}

    # 3. Unified Sources Registry (v1 classics + Undermind new + Undermind v3 extras + Layer-1 open sources + PMC v3)
    sources_by_id: Dict[str, Dict[str, Any]] = {}
    doi_to_sid: Dict[str, str] = {}
    used_ids: Set[str] = set()
    used_keys: Set[str] = set()

    def register_source(s_in: Dict[str, Any], default_tier: str = "full_text_verified") -> str:
        doi_low = (s_in.get("doi") or "").strip().lower()
        if doi_low and doi_low in doi_to_sid:
            # Upgrade tier if new entry is stronger
            sid_existing = doi_to_sid[doi_low]
            ex = sources_by_id[sid_existing]
            if s_in.get("repo_url") and not ex.get("repo_url"):
                ex["repo_url"] = s_in["repo_url"]
                ex["repo_name"] = s_in.get("repo_name", "Zenodo")
                ex["license"] = s_in.get("license", ex.get("license"))
            return sid_existing

        sid = s_in.get("id") or s_in.get("source_id")
        ck = s_in.get("cite_key")
        if not sid or sid in used_ids or not ck or ck in used_keys:
            authors_list = s_in.get("authors_list") or [a.strip() for a in str(s_in.get("authors") or "Unknown").split(";")]
            sid, ck = kbv2.make_unique_id_and_key(authors_list, int(s_in.get("year") or 2024), used_ids, used_keys)
        else:
            used_ids.add(sid)
            used_keys.add(ck)

        authors_raw = s_in.get("authors")
        if isinstance(authors_raw, list):
            authors_list_val = [str(a).strip() for a in authors_raw if str(a).strip()]
            authors_str = "; ".join(authors_list_val)
            short_auth = s_in.get("short_authors") or kbv2.make_short_authors(authors_list_val)
        else:
            authors_str = str(authors_raw or "Unknown")
            authors_list_val = [a.strip() for a in authors_str.split(";") if a.strip()]
            short_auth = s_in.get("short_authors") or kbv2.make_short_authors(authors_list_val)

        tier = s_in.get("source_tier") or s_in.get("verification_tier") or default_tier
        tier_map = {
            "full_text_verified": "scie_full_text_pdf",
            "full_text_pmc_xml_table": "scie_pmc_xml_table",
            "metadata_cross_cited": "scie_metadata_cross_cited",
            "scie_linked_si": "scie_linked_si",
            "open_repo_verified": "open_repo_verified",
        }
        norm_tier = tier_map.get(tier, tier)
        scie_ver = 0 if norm_tier == "open_repo_verified" else 1
        doi_val = (s_in.get("doi") or "").strip()
        journal_val = (s_in.get("journal") or "").strip()
        pub_val = s_in.get("publisher") or infer_publisher(doi_val, journal_val)
        scope_en = (s_in.get("verified_scope_en") or (
            "Active-SCIE peer-reviewed lignocellulosic biomass FTIR study (%s, %d)." % (journal_val or "SCIE", int(s_in.get("year") or 2024))
        )).strip()
        scope_tr = (s_in.get("verified_scope_tr") or (
            "Aktif-SCIE hakemli lignoselulozik biyokutle FTIR calismasi (%s, %d)." % (journal_val or "SCIE", int(s_in.get("year") or 2024))
        )).strip()

        entry = {
            "id": sid,
            "cite_key": ck,
            "title": (s_in.get("title") or "").strip(),
            "authors": authors_str,
            "authors_list": authors_list_val,
            "short_authors": short_auth,
            "journal": journal_val,
            "publisher": pub_val,
            "year": int(s_in.get("year") or 2024),
            "volume": str(s_in.get("volume") or ""),
            "issue": str(s_in.get("issue") or ""),
            "pages": str(s_in.get("pages") or ""),
            "doi": doi_val,
            "pmc_id": (s_in.get("pmc_id") or "").strip(),
            "repo_name": s_in.get("repo_name") or "",
            "repo_url": s_in.get("repo_url") or "",
            "license": s_in.get("license") or "",
            "indexing_status": "SCIE_active" if scie_ver == 1 else "open_repo_verified",
            "source_tier": norm_tier,
            "verification_tier": (
                "full_text_verified" if norm_tier in ("scie_full_text_pdf", "scie_linked_si")
                else ("full_text_pmc_xml_table" if norm_tier == "scie_pmc_xml_table" else ("open_repo_verified" if norm_tier == "open_repo_verified" else "metadata_cross_cited"))
            ),
            "verified_scope_en": scope_en,
            "verified_scope_tr": scope_tr,
            "scie_verified": scie_ver,
            "issn": s_in.get("issn") or "",
            "topic_tags": s_in.get("topic_tags") or ["biomass", "ftir"],
            "sampling_mode": normalize_sampling_mode_std(s_in.get("sampling_mode", "unspecified")),
            "feedstock_class": s_in.get("feedstock_class") or "lignocellulosic_general",
            "observation_count": 0,
            "entry_type": s_in.get("entry_type"),
            "booktitle": s_in.get("booktitle"),
            "editor": s_in.get("editor"),
            "curator_exclusions": s_in.get("curator_exclusions"),
        }
        entry["bibtex_ascii"] = make_bibtex_entry(entry)
        sources_by_id[sid] = entry
        if doi_low:
            doi_to_sid[doi_low] = sid
        return sid

    # Register v1 sources (excluding microalgae-only sources that have no lignocellulosic links)
    for s in kb_v1["sources"]:
        register_source(s)
    for ns in UNDERMIND_NEW_SOURCES:
        register_source(ns)
    for es in undermind_v3.get("extra_sources", []):
        register_source(es)

    # Register Layer-1 Open-Access Spectrum sources (map original source_id -> canonical sid)
    l1_sid_map: Dict[str, str] = {}
    for os_rec in layer1["sources"]:
        orig_sid = os_rec["source_id"]
        canon_sid = register_source(os_rec, default_tier=os_rec["source_tier"])
        l1_sid_map[orig_sid] = canon_sid

    # Register PMC v3 sources
    pmc_sid_map: Dict[str, str] = {}
    for p in pmc_v3["papers"]:
        s_in = {
            "title": p["title"],
            "authors": p["authors"],
            "authors_list": p["authors"],
            "journal": p["journal"],
            "year": p["year"],
            "volume": p.get("volume", ""),
            "issue": p.get("issue", ""),
            "pages": p.get("pages", ""),
            "doi": p["doi"],
            "pmc_id": p.get("pmc_id", ""),
            "source_tier": "scie_pmc_xml_table",
            "sampling_mode": p["sampling_mode"],
            "feedstock_class": p["feedstock_class"],
        }
        canon_sid = register_source(s_in, default_tier="scie_pmc_xml_table")
        pmc_sid_map[p["doi"].lower()] = canon_sid

    # 4. Assemble Misassignment Audit FIRST (so clean band_observations can strictly exclude collisions)
    mis_records: List[Dict[str, Any]] = []

    def _is_dup_mis(doi_low: str, wn_val: float) -> bool:
        for existing in mis_records:
            if (existing.get("doi") or "").strip().lower() == doi_low and abs(float(existing["reported_wn_cm1"]) - wn_val) <= 12.0:
                return True
        return False

    for m in MANUAL_MISASSIGNMENT_AUDIT:
        if m.get("audit_id") in EXCLUDED_MANUAL_AUDIT_IDS:
            continue
        sid = doi_to_sid.get(m["doi"].lower()) or m.get("source_id")
        if sid in EXCLUDED_L2_SOURCES:
            continue
        wn_val = round(float(m["reported_wn_cm1"]), 2)
        if _is_dup_mis(m["doi"].lower(), wn_val):
            continue
        rec = dict(m)
        rec["source_id"] = sid
        src_obj = sources_by_id.get(sid) if sid else None
        rec["cite_key"] = rec.get("cite_key") or (src_obj["cite_key"] if src_obj else "")
        rec["sampling_mode"] = normalize_sampling_mode_std(
            rec.get("sampling_mode") or (src_obj["sampling_mode"] if src_obj else "unspecified")
        )
        rec["reported_wn_cm1"] = wn_val
        rec["assignment_verbatim"] = rec.get("assignment_verbatim") or rec.get("reported_assignment") or rec.get("verbatim_claim", "")
        rec["verbatim_claim"] = rec.get("verbatim_claim") or rec["assignment_verbatim"]
        rec["locator"] = rec.get("locator") or rec.get("table_locator") or "Table"
        rec["table_locator"] = rec.get("table_locator") or rec["locator"]
        mis_records.append(rec)

    aud_seq = 20
    for src_mis_list in (
        undermind_v3.get("misassignments", []),
        [
            dict(pm, source_id=pmc_sid_map[p["doi"].lower()], cite_key=sources_by_id[pmc_sid_map[p["doi"].lower()]]["cite_key"],
                 doi=p["doi"], journal=p["journal"], year=p["year"], sampling_mode=p["sampling_mode"])
            for p in pmc_v3["papers"] for pm in p.get("misassignments", [])
        ],
    ):
        for pm in src_mis_list:
            sid = pm.get("source_id")
            if sid in EXCLUDED_L2_SOURCES:
                continue
            rule_code = pm.get("rule_code") or pm.get("misassignment_code") or "MISC"
            ck = pm.get("cite_key", "")
            if (ck, rule_code) in EXCLUDED_AUTO_MIS_RULES_BY_CITEKEY:
                continue
            wn_val = round(float(pm["reported_wn_cm1"]), 2)
            doi_low = (pm.get("doi") or "").strip().lower()
            if doi_low and _is_dup_mis(doi_low, wn_val):
                continue
            cat, sev, corr_en, corr_tr = kbv2.MIS_RULE_META.get(
                rule_code, ("spectroscopic_error", "medium", pm.get("reason") or pm.get("misassignment_reason") or "", pm.get("reason") or pm.get("misassignment_reason") or "")
            )
            aud_seq += 1
            mis_records.append({
                "audit_id": "AUD%03d" % aud_seq,
                "source_id": sid,
                "cite_key": ck,
                "doi": pm.get("doi", ""),
                "journal": pm.get("journal", ""),
                "year": pm.get("year"),
                "table_locator": pm.get("table_locator", "Table"),
                "locator": pm.get("table_locator", "Table"),
                "reported_wn_cm1": wn_val,
                "sampling_mode": normalize_sampling_mode_std(pm.get("sampling_mode", "unspecified")),
                "rule_code": rule_code,
                "error_category": cat,
                "severity": sev,
                "assignment_verbatim": pm.get("assignment_verbatim", ""),
                "verbatim_claim": pm.get("assignment_verbatim", ""),
                "reason": pm.get("reason") or pm.get("misassignment_reason") or corr_en,
                "correction_en": corr_en,
                "correction_tr": corr_tr,
            })

    # Index quarantined (source_id, wn) pairs to prevent exact collisions in clean band_observations
    mis_by_sid: Dict[str, List[float]] = defaultdict(list)
    for m in mis_records:
        if m.get("source_id"):
            mis_by_sid[m["source_id"]].append(float(m["reported_wn_cm1"]))

    # 4b. Assemble Layer-2 Active-SCIE Verbatim Observations (strictly lignocellulosic & linter-clean)
    all_obs: List[Dict[str, Any]] = []
    seen_obs_dedup: Set[Tuple[str, str, int, str]] = set()
    obs_seq = 0
    obs_drop_counts: Counter = Counter()

    def add_obs(
        sid: str,
        wn: float,
        wn_lo: Optional[float],
        wn_hi: Optional[float],
        assign: str,
        locator: str,
        mode: str,
        fc: str,
        species_latin: Optional[str],
        common_en: Optional[str],
        plant_part: str,
        tr_class: str,
        temp_c: Optional[float],
        ver_tier: str,
    ) -> None:
        nonlocal obs_seq
        if sid in EXCLUDED_L2_SOURCES:
            obs_drop_counts["excluded_offtopic_source"] += 1
            return
        assign_clean = (assign or "").strip()
        if not assign_clean or BROKEN_OBS_RE.search(assign_clean):
            obs_drop_counts["broken_absent_or_dye"] += 1
            return
        # Guard against quarantine collision on same (source_id, wavenumber +-2.5 cm-1)
        wn_f = float(wn)
        if any(abs(wn_f - mwn) <= 2.5 for mwn in mis_by_sid.get(sid, ())):
            obs_drop_counts["quarantine_collision"] += 1
            return
        bid = kbv2.map_obs_to_band(wn_f, assign_clean, bands)
        if not bid or bid in REMOVED_BANDS:
            return
        fc_fixed = reconcile_feedstock_class_from_species(fc, species_latin)
        norm_mode = normalize_sampling_mode_std(mode)
        # Enforce EZFTIR's own Pre-Review Peak Table Linter so clean Layer-2 has 0 self-contradictions
        lint_res = audit_ftir_peak_table(
            "%.2f\t%s" % (wn_f, assign_clean),
            feedstock_hint=fc_fixed,
            sampling_mode=norm_mode,
        )
        if lint_res["flags"]:
            obs_drop_counts["linter_" + lint_res["flags"][0]["code"]] += 1
            return
        dkey = (sid, bid, int(round(wn_f)), assign_clean.lower()[:45])
        if dkey in seen_obs_dedup:
            return
        seen_obs_dedup.add(dkey)
        obs_seq += 1
        src = sources_by_id[sid]
        src["observation_count"] += 1
        all_obs.append({
            "obs_id": "OBS%05d" % obs_seq,
            "canonical_band_id": bid,
            "source_id": sid,
            "cite_key": src["cite_key"],
            "doi": src["doi"],
            "pmc_id": src["pmc_id"],
            "journal": src["journal"],
            "publisher": src["publisher"],
            "year": src["year"],
            "table_locator": locator or "Table",
            "reported_wn_cm1": round(wn_f, 2),
            "reported_wn_min_cm1": round(float(wn_lo if wn_lo is not None else wn_f), 2),
            "reported_wn_max_cm1": round(float(wn_hi if wn_hi is not None else wn_f), 2),
            "sampling_mode": norm_mode,
            "feedstock_class": fc_fixed,
            "species_latin": species_latin,
            "common_name_en": common_en or fc_fixed.replace("_", " ").title(),
            "plant_part": plant_part or "whole_biomass",
            "treatment_class": normalize_treatment_class(tr_class),
            "temp_c": temp_c,
            "assignment_verbatim": assign_clean,
            "verification_tier": ver_tier,
        })

    # 4c. Existing curated non-PMC Undermind full-text observations (flagship_kb_spec.py)
    for uo in UNDERMIND_FULLTEXT_OBSERVATIONS:
        sid = uo["source_id"]
        if sid not in sources_by_id:
            continue
        add_obs(
            sid=sid, wn=uo["wn"], wn_lo=uo.get("wn_min"), wn_hi=uo.get("wn_max"),
            assign=uo["assignment"], locator=uo["table_locator"], mode=uo["sampling_mode"],
            fc=uo["feedstock_class"], species_latin=None, common_en=None,
            plant_part="whole_biomass", tr_class="raw", temp_c=None, ver_tier="scie_full_text_pdf",
        )

    # 4d. Newly extracted Undermind full-text classic PDF observations
    for uo in undermind_v3["observations"]:
        sid = uo["source_id"]
        if sid not in sources_by_id:
            sid = doi_to_sid.get((uo.get("doi") or "").lower())
        if not sid or sid not in sources_by_id:
            continue
        add_obs(
            sid=sid, wn=uo["reported_wn_cm1"], wn_lo=uo.get("reported_wn_min_cm1"), wn_hi=uo.get("reported_wn_max_cm1"),
            assign=uo["assignment_verbatim"], locator=uo["table_locator"], mode=uo["sampling_mode"],
            fc=uo["feedstock_class"], species_latin=uo.get("species_latin"), common_en=uo.get("common_name_en"),
            plant_part=uo.get("plant_part", "whole_biomass"), tr_class=uo.get("treatments", "raw"),
            temp_c=uo.get("temp_c"), ver_tier="scie_full_text_pdf",
        )

    # 4e. PMC v4 rebalanced active-SCIE table observations
    for p in pmc_v3["papers"]:
        sid = pmc_sid_map[p["doi"].lower()]
        for po in p["observations"]:
            add_obs(
                sid=sid, wn=po["reported_wn_cm1"], wn_lo=po.get("reported_wn_min_cm1"), wn_hi=po.get("reported_wn_max_cm1"),
                assign=po["assignment_verbatim"], locator=po.get("table_locator", "Table"), mode=p["sampling_mode"],
                fc=p["feedstock_class"], species_latin=p.get("species_latin"), common_en=p.get("common_name_en"),
                plant_part=p.get("plant_part", "whole_biomass"), tr_class=p.get("treatments", "raw"),
                temp_c=p.get("temp_c"), ver_tier="scie_pmc_xml_table",
            )

    # 5. Compute Layer-2 Empirical Stats per Canonical Band (103 bands)
    obs_by_band: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for o in all_obs:
        obs_by_band[o["canonical_band_id"]].append(o)

    band_stats_map: Dict[str, Dict[str, Any]] = {}
    for b in bands:
        bid = b["id"]
        rows_b = obs_by_band.get(bid, [])
        # Link all observing SCIE sources into canonical band source_ids
        sids_set = set(b.get("source_ids", []))
        for r in rows_b:
            sids_set.add(r["source_id"])
        # Keep only sources that exist in sources_by_id
        b["source_ids"] = sorted(s for s in sids_set if s in sources_by_id)

        wns = sorted(r["reported_wn_cm1"] for r in rows_b)
        atr_wns = sorted(r["reported_wn_cm1"] for r in rows_b if r["sampling_mode"].startswith("ATR"))
        kbr_wns = sorted(r["reported_wn_cm1"] for r in rows_b if r["sampling_mode"] == "KBr")
        dr_wns = sorted(r["reported_wn_cm1"] for r in rows_b if r["sampling_mode"] == "DRIFTS")

        med = round(kbv2.quantile_linear(wns, 0.5), 2) if wns else None
        q25 = round(kbv2.quantile_linear(wns, 0.25), 2) if wns else None
        q75 = round(kbv2.quantile_linear(wns, 0.75), 2) if wns else None
        atr_med = round(kbv2.quantile_linear(atr_wns, 0.5), 2) if atr_wns else None
        kbr_med = round(kbv2.quantile_linear(kbr_wns, 0.5), 2) if kbr_wns else None
        dr_med = round(kbv2.quantile_linear(dr_wns, 0.5), 2) if dr_wns else None
        delta_ak = round(atr_med - kbr_med, 2) if (atr_med is not None and kbr_med is not None and len(atr_wns) >= 3 and len(kbr_wns) >= 3) else None

        # Article-weighted (1 median vote per source_id) statistics to guard against multi-row paper clustering
        by_src_all: Dict[str, List[float]] = defaultdict(list)
        by_src_atr: Dict[str, List[float]] = defaultdict(list)
        by_src_kbr: Dict[str, List[float]] = defaultdict(list)
        for r in rows_b:
            by_src_all[r["source_id"]].append(r["reported_wn_cm1"])
            if r["sampling_mode"].startswith("ATR"):
                by_src_atr[r["source_id"]].append(r["reported_wn_cm1"])
            elif r["sampling_mode"] == "KBr":
                by_src_kbr[r["source_id"]].append(r["reported_wn_cm1"])
        pw_all = sorted(kbv2.quantile_linear(sorted(vs), 0.5) for vs in by_src_all.values())
        pw_atr = sorted(kbv2.quantile_linear(sorted(vs), 0.5) for vs in by_src_atr.values())
        pw_kbr = sorted(kbv2.quantile_linear(sorted(vs), 0.5) for vs in by_src_kbr.values())
        pw_med = round(kbv2.quantile_linear(pw_all, 0.5), 2) if pw_all else None
        pw_atr_med = round(kbv2.quantile_linear(pw_atr, 0.5), 2) if pw_atr else None
        pw_kbr_med = round(kbv2.quantile_linear(pw_kbr, 0.5), 2) if pw_kbr else None
        pw_delta_ak = (
            round(pw_atr_med - pw_kbr_med, 2)
            if (pw_atr_med is not None and pw_kbr_med is not None and len(pw_atr) >= 3 and len(pw_kbr) >= 3)
            else None
        )

        mech_en, mech_tr = SHIFT_MECHANISM_NOTES.get(bid, ("", ""))
        fc_counts = dict(Counter(r["feedstock_class"] for r in rows_b).most_common())
        tr_counts = dict(Counter(r["treatment_class"] for r in rows_b).most_common())

        st = {
            "n_obs": len(rows_b),
            "n_observations": len(rows_b),
            "n_sources": len({r["source_id"] for r in rows_b}),
            "n_papers_empirical": len({r["source_id"] for r in rows_b}),
            "n_papers_total": len(b["source_ids"]),
            "median_wn": med,
            "median_cm1": med,
            "paper_weighted_median_wn": pw_med,
            "q25_wn": q25,
            "q25_cm1": q25,
            "q75_wn": q75,
            "q75_cm1": q75,
            "min_wn": round(wns[0], 2) if wns else None,
            "min_cm1": round(wns[0], 2) if wns else None,
            "max_wn": round(wns[-1], 2) if wns else None,
            "max_cm1": round(wns[-1], 2) if wns else None,
            "atr_n": len(atr_wns),
            "atr_n_sources": len(pw_atr),
            "atr_median": atr_med,
            "atr_median_cm1": atr_med,
            "paper_weighted_atr_median": pw_atr_med,
            "kbr_n": len(kbr_wns),
            "kbr_n_sources": len(pw_kbr),
            "kbr_median": kbr_med,
            "kbr_median_cm1": kbr_med,
            "paper_weighted_kbr_median": pw_kbr_med,
            "drifts_n": len(dr_wns),
            "drifts_median": dr_med,
            "drifts_median_cm1": dr_med,
            "atr_minus_kbr_cm1": delta_ak,
            "paper_weighted_atr_minus_kbr_cm1": pw_delta_ak,
            "shift_mechanism_note_en": mech_en,
            "shift_mechanism_note_tr": mech_tr,
            "feedstock_breakdown": fc_counts,
            "treatment_breakdown": tr_counts,
            "sample_observations": [
                {
                    "obs_id": r["obs_id"],
                    "cite_key": r["cite_key"],
                    "doi": r["doi"],
                    "year": r["year"],
                    "wn_cm1": r["reported_wn_cm1"],
                    "reported_wn_cm1": r["reported_wn_cm1"],
                    "table_locator": r["table_locator"],
                    "sampling_mode": r["sampling_mode"],
                    "feedstock_class": r["feedstock_class"],
                    "assignment_verbatim": r["assignment_verbatim"][:200],
                }
                for r in sorted(
                    rows_b,
                    key=lambda x: (0 if x["verification_tier"] == "scie_full_text_pdf" else 1, -x["year"], x["obs_id"]),
                )[:8]
            ],
        }
        band_stats_map[bid] = st
        b["empirical_stats"] = st

    # 6. Build Corroboration Rules, Indices, Artifacts (pruning microalgae_aquatic & orphan source_ids)
    corroboration_rules = [json.loads(json.dumps(r)) for r in (kb_v1["corroboration_rules"] + list(NEW_CORROBORATION_RULES))]
    indices = []
    for x in (kb_v1["indices"] + list(NEW_INDICES)):
        xc = json.loads(json.dumps(x))
        xc["profiles"] = [pid for pid in xc["profiles"] if pid in valid_profile_ids]
        indices.append(xc)
    artifacts = [json.loads(json.dumps(x)) for x in kb_v1["artifacts"]]

    # Prune unused sources (ensure 0 orphan sources across Layer 1 + Layer 2 + Rules/Indices/Profiles/Audit)
    referenced_sids: Set[str] = set()
    for sp in layer1["spectra"]:
        referenced_sids.add(l1_sid_map[sp["source_id"]])
    for o in all_obs:
        referenced_sids.add(o["source_id"])
    for b in bands:
        referenced_sids.update(b["source_ids"])
    for p in profiles:
        p["primary_source_ids"] = [s for s in p["primary_source_ids"] if s in sources_by_id]
        referenced_sids.update(p["primary_source_ids"])
    for r in corroboration_rules:
        r["source_ids"] = [s for s in r["source_ids"] if s in sources_by_id]
        referenced_sids.update(r["source_ids"])
    for idx_rec in indices:
        idx_rec["source_ids"] = [s for s in idx_rec.get("source_ids", []) if s in sources_by_id]
        referenced_sids.update(idx_rec["source_ids"])
    for art_rec in artifacts:
        art_rec["source_ids"] = [s for s in art_rec.get("source_ids", []) if s in sources_by_id]
        referenced_sids.update(art_rec["source_ids"])
    for m in mis_records:
        if m.get("source_id") in sources_by_id:
            referenced_sids.add(m["source_id"])

    active_sources = [sources_by_id[s] for s in sorted(referenced_sids) if s in sources_by_id]
    # Apply Crossref/DataCite-verified metadata patches and regenerate pure-ASCII BibTeX
    for s in active_sources:
        patch = CROSSREF_SOURCE_PATCHES.get(s.get("cite_key") or "")
        if patch:
            if "authors_list" in patch:
                s["authors_list"] = list(patch["authors_list"])
                s["authors"] = "; ".join(patch["authors_list"])
            for fld in ("volume", "issue", "pages", "title"):
                if fld in patch:
                    s[fld] = patch[fld]
            if "year" in patch:
                s["year"] = int(patch["year"])
            s["bibtex_ascii"] = make_bibtex_entry(s)
    active_sids_set = {s["id"] for s in active_sources}

    # 7. Build Normalized Taxa & Treatments tables deterministically
    taxa_map: Dict[Tuple[Any, ...], str] = {}
    taxa_rows: List[Tuple[Any, ...]] = []

    def get_taxon_id(fc: str, sp_latin: Optional[str], c_en: str, c_tr: str, part: str, lig_t: str) -> str:
        key = (fc, sp_latin or "", c_en, part)
        if key not in taxa_map:
            tid = "TAX%04d" % (len(taxa_map) + 1)
            taxa_map[key] = tid
            taxa_rows.append((tid, fc, sp_latin, c_en, c_tr or c_en, part, lig_t))
        return taxa_map[key]

    treat_map: Dict[Tuple[Any, ...], str] = {}
    treat_rows: List[Tuple[Any, ...]] = []

    def get_treatment_id(
        tcls: str, temp_c: Optional[float], dur: Optional[float], reag: Optional[str], atm: Optional[str], l_en: str, l_tr: str
    ) -> str:
        key = (tcls, round(temp_c, 1) if temp_c is not None else None, round(dur, 1) if dur is not None else None, reag or "", atm or "", l_en)
        if key not in treat_map:
            tid = "TRT%04d" % (len(treat_map) + 1)
            treat_map[key] = tid
            treat_rows.append((tid, tcls, temp_c, dur, reag, atm, l_en, l_tr or l_en))
        return treat_map[key]

    # 8. Write Portable SQLite v3.0 Database
    SQLITE_OUT.parent.mkdir(parents=True, exist_ok=True)
    if SQLITE_OUT.exists():
        SQLITE_OUT.unlink()
    conn = sqlite3.connect(str(SQLITE_OUT))
    conn.executescript(DB_SCHEMA_SQL)

    # Insert sources
    conn.executemany(
        "INSERT INTO sources VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                s["id"], s["cite_key"], s["title"], s["authors"], s["journal"], s["publisher"],
                s["year"], s["doi"], s["pmc_id"], s["repo_name"], s["repo_url"], s["license"],
                s["source_tier"], s["scie_verified"], s["bibtex_ascii"],
            )
            for s in active_sources
        ],
    )

    # Insert profiles
    conn.executemany(
        "INSERT INTO profiles VALUES (?,?,?,?,?,?,?,?)",
        [
            (
                p["id"], p["name_en"], p["name_tr"], p["description_en"], p["description_tr"],
                1 if p.get("is_opt_in") else 0,
                json.dumps(p["applicable_index_ids"]),
                json.dumps(p["primary_source_ids"]),
            )
            for p in profiles
        ],
    )

    # Insert canonical_bands & band_empirical_stats
    conn.executemany(
        "INSERT INTO canonical_bands VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                b["id"], float(b["wn_min"]), float(b["wn_max"]), float(b["wn_center"]), b["constituent"],
                b["name_en"], b["name_tr"], b["assignment_en"], b["assignment_tr"],
                b.get("overlap_caution_en", ""), b.get("overlap_caution_tr", ""),
                json.dumps(b["profiles"]), json.dumps(b["source_ids"]),
            )
            for b in bands
        ],
    )
    conn.executemany(
        "INSERT INTO band_empirical_stats VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                bid, st["n_obs"], st["n_sources"], st["median_wn"], st["q25_wn"], st["q75_wn"],
                st["min_wn"], st["max_wn"], st["atr_n"], st["atr_median"], st["kbr_n"], st["kbr_median"],
                st["drifts_n"], st["drifts_median"], st["atr_minus_kbr_cm1"],
                st["shift_mechanism_note_en"], st["shift_mechanism_note_tr"],
                json.dumps(st["feedstock_breakdown"]), json.dumps(st["treatment_breakdown"]),
            )
            for bid, st in band_stats_map.items()
        ],
    )

    # Insert corroborations, indices, artifacts
    conn.executemany(
        "INSERT INTO corroboration_rules VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                r["id"], r["name_en"], r["name_tr"], int(r["required_min"]),
                json.dumps(r["band_ids"]), json.dumps(r["target_wns_cm1"]), json.dumps(r["target_windows_cm1"]),
                r["corroborated_en"], r["corroborated_tr"], r["partial_en"], r["partial_tr"],
                json.dumps(r["source_ids"]),
            )
            for r in corroboration_rules
        ],
    )
    conn.executemany(
        "INSERT INTO indices_catalog VALUES (?,?)",
        [(x["id"], json.dumps(x, ensure_ascii=False)) for x in indices],
    )
    conn.executemany(
        "INSERT INTO artifact_guards VALUES (?,?)",
        [(x["id"], json.dumps(x, ensure_ascii=False)) for x in artifacts],
    )

    # Prepare Layer-1 Spectra rows & Layer-2 Observation rows (populating taxa_rows and treat_rows)
    spectra_db_rows = []
    manifest_rows = []
    fts_rows = []

    for sp_raw in layer1["spectra"]:
        if sp_raw["spectrum_id"] in EXCLUDED_L1_SPEC_IDS:
            continue
        sp = dict(sp_raw)
        if sp["spectrum_id"] in L1_SAMPLING_MODE_OVERRIDES:
            sp["sampling_mode"] = L1_SAMPLING_MODE_OVERRIDES[sp["spectrum_id"]]
        if sp["spectrum_id"] in L1_LICENSE_OVERRIDES:
            sp["license"] = L1_LICENSE_OVERRIDES[sp["spectrum_id"]]
        tx = sp["taxon"]
        tr = dict(sp["treatment"])
        if sp["spectrum_id"] in BEL25_DECAY_SPEC_IDS:
            tr["treatment_class"] = "biological_decay"
        sid = l1_sid_map[sp["source_id"]]
        tid = get_taxon_id(
            tx["feedstock_class"], tx.get("species_latin"), tx["common_name_en"],
            tx["common_name_tr"], tx["plant_part"], tx["expected_lignin_type"],
        )
        tr_id = get_treatment_id(
            tr["treatment_class"], tr.get("temp_c"), tr.get("duration_min"),
            tr.get("reagent"), tr.get("atmosphere"), tr["label_en"], tr["label_tr"],
        )
        xy_blob = encode_xy_blob(sp["points"])
        # Compute fingerprint & precomputed indices on exact float32-decoded points (0.0000 drift)
        pts_f32 = decode_xy_blob(xy_blob)
        fp_blob, fp_lo, fp_hi = compute_fingerprint_d1(pts_f32, sp["y_mode_orig"])
        simplex = compute_phase_simplex(pts_f32, sp["y_mode_orig"])
        loi_info = compute_loi_star(pts_f32, sp["y_mode_orig"])
        precomp_json = json.dumps(
            {
                "phi_lc": simplex["phi_lc"],
                "phi_cond": simplex["phi_cond"],
                "phi_co": simplex["phi_co"],
                "regime_code": simplex["regime_code"],
                "loi_classic": loi_info["loi_classic"],
                "loi_star": loi_info["loi_star"],
                "tci_classic": loi_info["tci_classic"],
            },
            separators=(",", ":"),
        )
        spectra_db_rows.append((
            sp["spectrum_id"], sid, tid, tr_id, sp["source_tier"], sp["license"],
            sp["sample_label"], sp["original_filename"], sp["file_sha256"], sp["point_sha256"],
            sp["sampling_mode"], sp.get("instrument_model"), sp.get("resolution_cm1"),
            sp["x_unit_orig"], sp["y_mode_orig"], sp["wn_min"], sp["wn_max"], sp["n_points"],
            sp["wn_step_median"], sp["y_min"], sp["y_max"], json.dumps(sp["quality_flags"]),
            sp.get("notes", ""), xy_blob, fp_blob, fp_lo, fp_hi, precomp_json,
        ))
        src = sources_by_id[sid]
        manifest_rows.append({
            "spectrum_id": sp["spectrum_id"],
            "source_tier": sp["source_tier"],
            "license": sp["license"],
            "cite_key": src["cite_key"],
            "doi": src["doi"],
            "repo_url": src["repo_url"],
            "sample_label": sp["sample_label"],
            "feedstock_class": tx["feedstock_class"],
            "species_latin": tx.get("species_latin") or "",
            "common_name_en": tx["common_name_en"],
            "plant_part": tx["plant_part"],
            "treatment_class": tr["treatment_class"],
            "temp_c": "" if tr.get("temp_c") is None else tr["temp_c"],
            "sampling_mode": sp["sampling_mode"],
            "y_mode_orig": sp["y_mode_orig"],
            "wn_min": sp["wn_min"],
            "wn_max": sp["wn_max"],
            "n_points": sp["n_points"],
            "point_sha256": sp["point_sha256"],
        })
        fts_rows.append((
            "spectrum",
            sp["spectrum_id"],
            sp["sample_label"],
            " ".join(filter(None, [
                tx["feedstock_class"], tx.get("species_latin"), tx["common_name_en"], tx["common_name_tr"],
                tx["plant_part"], tr["treatment_class"], tr["label_en"], tr["label_tr"],
                str(tr.get("temp_c") or ""), sp["sampling_mode"], src["journal"], src["cite_key"],
            ])),
        ))

    obs_db_rows = []
    for o in all_obs:
        tid = get_taxon_id(
            o["feedstock_class"], o["species_latin"], o["common_name_en"], o["common_name_en"],
            o["plant_part"], expected_lignin_from_class(o["feedstock_class"]),
        )
        tr_lbl = o["treatment_class"].replace("_", " ").title()
        if o["temp_c"] is not None:
            tr_lbl = "%s (%.0f C)" % (tr_lbl, o["temp_c"])
        tr_id = get_treatment_id(o["treatment_class"], o["temp_c"], None, None, None, tr_lbl, tr_lbl)
        obs_db_rows.append((
            o["obs_id"], o["canonical_band_id"], o["source_id"], tid, tr_id,
            o["table_locator"], o["reported_wn_cm1"], o["reported_wn_min_cm1"], o["reported_wn_max_cm1"],
            o["sampling_mode"], o["assignment_verbatim"], o["verification_tier"],
        ))
        fts_rows.append((
            "observation",
            o["obs_id"],
            "%s %.1f cm-1 %s" % (o["canonical_band_id"], o["reported_wn_cm1"], o["feedstock_class"]),
            " ".join(filter(None, [
                o["assignment_verbatim"], o["species_latin"], o["plant_part"],
                o["treatment_class"], o["sampling_mode"], o["journal"], o["cite_key"],
            ])),
        ))

    for b in bands:
        fts_rows.append((
            "band", b["id"], "%s %.0f cm-1 %s %s" % (b["id"], b["wn_center"], b["name_en"], b["name_tr"]),
            " ".join([b["constituent"], b["assignment_en"], b["assignment_tr"], b.get("overlap_caution_en", "")]),
        ))

    # Insert taxa, treatments, spectra, band_observations, misassignment_audit, FTS5
    conn.executemany("INSERT INTO biomass_taxa VALUES (?,?,?,?,?,?,?)", taxa_rows)
    conn.executemany("INSERT INTO treatments VALUES (?,?,?,?,?,?,?,?)", treat_rows)
    conn.executemany("INSERT INTO spectra VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", spectra_db_rows)
    conn.executemany("INSERT INTO band_observations VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", obs_db_rows)
    conn.executemany(
        "INSERT INTO misassignment_audit VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                m["audit_id"], m["source_id"] if m.get("source_id") in active_sids_set else None,
                m.get("cite_key"), m.get("doi"), m.get("journal"), m.get("year"),
                m.get("table_locator"), float(m["reported_wn_cm1"]), m.get("sampling_mode"),
                m.get("rule_code", m.get("error_category", "audit")), m["assignment_verbatim"],
                m.get("reason", m.get("correction_en", "")),
            )
            for m in mis_records
        ],
    )
    conn.executemany("INSERT INTO fts_search VALUES (?,?,?,?)", fts_rows)

    # Metadata & stats
    built_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    pub_counts = Counter(o["publisher"] for o in all_obs)
    mode_counts = Counter(o["sampling_mode"] for o in all_obs)
    unspec_pct = round(100.0 * mode_counts.get("unspecified", 0) / max(1, len(all_obs)), 2)
    mdpi_pct = round(100.0 * pub_counts.get("MDPI", 0) / max(1, len(all_obs)), 2)
    bands_ge5 = sum(1 for st in band_stats_map.values() if st["n_obs"] >= 5)

    meta_kv = {
        "schema_version": DB_SCHEMA_VERSION,
        "db_version": "4.0.4",
        "built_utc": built_utc,
        "scope": "strictly_lignocellulosic_biomass",
        "license_code": "MIT",
        "license_spectra": "CC-BY-4.0 / CC0-1.0 / Public-Domain / NIST-SRD-69",
        "counts": json.dumps({
            "sources": len(active_sources),
            "spectra": len(spectra_db_rows),
            "canonical_bands": len(bands),
            "band_observations": len(all_obs),
            "profiles": len(profiles),
            "corroboration_rules": len(corroboration_rules),
            "indices": len(indices),
            "artifacts": len(artifacts),
            "misassignment_audit": len(mis_records),
            "bands_with_ge_5_obs": bands_ge5,
            "unspecified_sampling_mode_pct": unspec_pct,
            "mdpi_obs_pct": mdpi_pct,
        }),
    }
    conn.executemany("INSERT INTO db_meta VALUES (?,?)", list(meta_kv.items()))
    conn.commit()
    conn.execute("VACUUM")
    conn.close()

    db_sha = hashlib.sha256(SQLITE_OUT.read_bytes()).hexdigest()

    # 9. Export Synchronized Runtime KB JSON v3.0.0 (strictly SCIE_active normative core matching biomass_kb.validate_kb)
    kb_cited_sids: Set[str] = set()
    for b in bands:
        kb_cited_sids.update(b["source_ids"])
    for p in profiles:
        kb_cited_sids.update(p["primary_source_ids"])
    for r in corroboration_rules:
        kb_cited_sids.update(r["source_ids"])
    for x in indices:
        kb_cited_sids.update(x["source_ids"])
    for a in artifacts:
        kb_cited_sids.update(a["source_ids"])
    kb_mis_records = [m for m in mis_records if m.get("source_id") in sources_by_id and sources_by_id[m["source_id"]]["scie_verified"] == 1]
    for m in kb_mis_records:
        kb_cited_sids.add(m["source_id"])

    kb_scie_sources = [sources_by_id[s] for s in sorted(kb_cited_sids) if s in sources_by_id and sources_by_id[s]["scie_verified"] == 1]
    unique_journals = sorted({s["journal"] for s in kb_scie_sources if s["journal"]})

    n_pdf = sum(1 for s in kb_scie_sources if s.get("verification_tier") == "full_text_verified")
    n_xml = sum(1 for s in kb_scie_sources if s.get("verification_tier") == "full_text_pmc_xml_table")
    n_cls = sum(1 for s in kb_scie_sources if s.get("verification_tier") == "metadata_cross_cited")
    assert n_pdf + n_xml + n_cls == len(kb_scie_sources), (
        f"Unexpected verification_tier counts: {n_pdf}+{n_xml}+{n_cls} != {len(kb_scie_sources)}"
    )

    kb_meta = json.loads(json.dumps(kb_v1["meta"]))
    kb_meta.update({
        "kb_version": "4.0.4",
        "schema_version": DB_SCHEMA_VERSION,
        "release_date": "2026-12-08",
        "built_utc": built_utc,
        "scope": "strictly_lignocellulosic_biomass",
        "editorial_policy_en": (
            f"Strictly active-SCIE peer-reviewed lignocellulosic biomass FTIR knowledge base compiled from "
            f"{len(kb_scie_sources)} active-SCIE articles across {len(unique_journals)} journals "
            f"({n_pdf} full-text PDFs, {n_xml} PMC JATS XML full texts, and {n_cls} cross-cited classics), "
            f"bundling {len(all_obs):,} rule-screened verbatim band observations across {len(bands)} canonical bands "
            f"and {len(kb_mis_records)} deduplicated verified quarantined misassignments. Zero ESCI, delisted, or "
            f"non-peer-reviewed sources in the normative core. Provides ranked literature candidates and "
            f"optical/domain-guarded semi-quantitative diagnostics only — never automated chemical identification."
        ),
        "editorial_policy_tr": (
            f"{len(unique_journals)} dergide yayımlanmış {len(kb_scie_sources)} aktif-SCIE hakemli makaleden "
            f"({n_pdf} tam metin PDF, {n_xml} PMC JATS XML tam metin ve {n_cls} çapraz atıflı klasik) derlenen "
            f"kesin lignoselülozik biyokütle FTIR bilgi tabanı; {len(bands)} kanonik bantta {len(all_obs):,} "
            f"kural-denetimli birebir gözlem ve {len(kb_mis_records)} doğrulanmış karantina kaydı içerir. "
            f"Normatif çekirdekte sıfır ESCI veya hakemsiz kaynak vardır. Yalnızca sıralı literatür adayları ve "
            f"optik/alan korumalı yarı-nicel tanılar sunar — asla otomatik kimyasal tanımlama değildir."
        ),
        "sqlite_db_filename": SQLITE_OUT.name,
        "sqlite_db_sha256": db_sha,
        "source_count": len(kb_scie_sources),
        "scie_journal_count": len(unique_journals),
        "spectra_count": len(spectra_db_rows),
        "observation_count": len(all_obs),
        "band_count": len(bands),
        "profile_count": len(profiles),
        "misassignment_count": len(kb_mis_records),
    })

    kb_runtime = {
        "meta": kb_meta,
        "profiles": profiles,
        "artifacts": artifacts,
        "bands": bands,
        "indices": indices,
        "corroboration_rules": corroboration_rules,
        "misassignment_audit": kb_mis_records,
        "sources": [
            {
                "id": s["id"],
                "cite_key": s["cite_key"],
                "authors": s["authors_list"],
                "short_authors": s["short_authors"],
                "year": s["year"],
                "title": s["title"],
                "journal": s["journal"],
                "publisher": s["publisher"],
                "volume": s["volume"],
                "issue": s["issue"],
                "pages": s["pages"],
                "doi": s["doi"],
                "pmc_id": s["pmc_id"],
                "repo_url": s["repo_url"],
                "license": s["license"],
                "issn": s["issn"],
                "indexing_status": "SCIE_active",
                "verification_tier": s["verification_tier"],
                "source_tier": s["source_tier"],
                "verified_scope_en": s["verified_scope_en"],
                "verified_scope_tr": s["verified_scope_tr"],
                "sampling_mode": s["sampling_mode"],
                "feedstock_class": s["feedstock_class"],
                "observation_count": s["observation_count"],
                "topic_tags": s["topic_tags"],
                **({k: s[k] for k in ("entry_type", "booktitle", "editor", "curator_exclusions") if s.get(k)}),
            }
            for s in kb_scie_sources
        ],
    }
    KB_JSON_OUT.write_text(json.dumps(kb_runtime, indent=2, ensure_ascii=False), encoding="utf-8")

    # 10. Export Open Distribution CSVs & 7-Bit ASCII BibTeX into data/ (CSV formula-injection guarded)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    def _csv_safe_row(row: Dict[str, Any]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in row.items():
            if isinstance(v, str) and v and v[0] in ("=", "+", "-", "@", "\t", "\r"):
                out[k] = "'" + v
            else:
                out[k] = v
        return out

    with (DATA_DIR / "biomass_ftir_spectra_manifest.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(manifest_rows[0].keys()))
        w.writeheader()
        w.writerows(_csv_safe_row(r) for r in manifest_rows)

    obs_fields = [
        "obs_id", "canonical_band_id", "source_id", "cite_key", "doi", "pmc_id",
        "journal", "publisher", "year", "table_locator", "reported_wn_cm1",
        "reported_wn_min_cm1", "reported_wn_max_cm1", "sampling_mode",
        "feedstock_class", "species_latin", "plant_part", "treatment_class",
        "temp_c", "assignment_verbatim", "verification_tier",
    ]
    with (DATA_DIR / "scie_biomass_ftir_observations.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=obs_fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(_csv_safe_row(r) for r in all_obs)

    sum_fields = [
        "band_id", "wn_min", "wn_max", "wn_center", "constituent", "name_en",
        "n_obs", "n_sources", "median_wn", "paper_weighted_median_wn",
        "q25_wn", "q75_wn", "min_wn", "max_wn",
        "atr_n", "atr_n_sources", "atr_median", "paper_weighted_atr_median",
        "kbr_n", "kbr_n_sources", "kbr_median", "paper_weighted_kbr_median",
        "drifts_n", "drifts_median",
        "atr_minus_kbr_cm1", "paper_weighted_atr_minus_kbr_cm1", "shift_mechanism_note_en",
    ]
    with (DATA_DIR / "scie_biomass_ftir_band_summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=sum_fields)
        w.writeheader()
        for b in bands:
            st = band_stats_map[b["id"]]
            row = {"band_id": b["id"], "wn_min": b["wn_min"], "wn_max": b["wn_max"],
                   "wn_center": b["wn_center"], "constituent": b["constituent"], "name_en": b["name_en"]}
            for k in sum_fields[6:]:
                row[k] = "" if st.get(k) is None else st.get(k)
            w.writerow(_csv_safe_row(row))

    mis_fields = [
        "audit_id", "cite_key", "doi", "journal", "year", "table_locator",
        "reported_wn_cm1", "sampling_mode", "error_category", "severity",
        "assignment_verbatim", "correction_en",
    ]
    with (DATA_DIR / "scie_biomass_ftir_misassignment_audit.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=mis_fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(_csv_safe_row(r) for r in mis_records)

    bib_text = "\n\n".join(s["bibtex_ascii"] for s in active_sources) + "\n"
    assert all(ord(ch) < 128 for ch in bib_text), "Non-ASCII character leaked into BibTeX!"
    (DATA_DIR / "scie_biomass_ftir_sources.bib").write_text(bib_text, encoding="ascii")

    print("\n=== EZFTIR DB v4.0.4 BUILD COMPLETE ===")
    print("  SQLite file:", SQLITE_OUT, "(%.2f MiB, SHA256=%s)" % (SQLITE_OUT.stat().st_size / (1024 * 1024), db_sha[:16]))
    print("  Layer 1 Real Open-Access Spectra:", len(spectra_db_rows))
    print("  Layer 2 Active-SCIE Observations:", len(all_obs))
    print("  Layer 2 Dropped Observations:", dict(obs_drop_counts.most_common()))
    print("  Active Sources:", len(active_sources), "| Unique SCIE Journals:", len(unique_journals))
    print("  Canonical Bands:", len(bands), "(with N_obs >= 5: %d / %d)" % (bands_ge5, len(bands)))
    print("  Profiles:", len(profiles), "(microalgae_aquatic removed)")
    print("  Quarantined Misassignments:", len(mis_records))
    print("  Unspecified sampling_mode: %.2f%%" % unspec_pct)
    print("  MDPI obs share: %.2f%%" % mdpi_pct)
    print("  Publisher breakdown (obs):", pub_counts.most_common())
    sparse = [(b["id"], band_stats_map[b["id"]]["n_obs"], b["name_en"]) for b in bands if band_stats_map[b["id"]]["n_obs"] < 5]
    print("  Bands with N_obs < 5 (%d):" % len(sparse), sparse)


if __name__ == "__main__":
    main()
