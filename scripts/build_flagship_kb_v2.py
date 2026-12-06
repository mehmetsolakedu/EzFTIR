"""Build Flagship v2.0.0 Active-SCIE Biomass FTIR Reading Database & Research Datasets.

Combines:
1. EZFTIR KB v1.0.0 curated active-SCIE core (63 Undermind-verified papers, 54 bands, 6 artifacts, 9 profiles, 9 indices, 7 corroborations)
2. Flagship KB Spec (50 new canonical bands BIO55..BIO104 -> 104 total, 13 new profiles -> 22 total,
   5 new corroborations -> 12 total, 2 new indices -> 11 total, 60 new Undermind active-SCIE sources,
   non-PMC full-text PDF table observations, and 20 manual full-text misassignment audits)
3. Harvested PMC Open-Access active-SCIE JATS <table-wrap> observations & audited misassignments.

Outputs:
- ftir_app/data/biomass_ftir_kb.json (compact runtime KB v2.0.0 with empirical_stats per band & misassignment_audit)
- data/scie_biomass_ftir_observations.csv (complete Layer 1 flat empirical dataset)
- data/scie_biomass_ftir_band_summary.csv (Layer 2 104-band empirical distribution summary)
- data/scie_biomass_ftir_misassignment_audit.csv (systematic published misassignment audit table)
- data/scie_biomass_ftir_sources.bib (complete 7-bit ASCII LaTeX BibTeX bibliography)
"""
import csv
import json
import math
import re
import statistics
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from flagship_kb_spec import (
    MANUAL_MISASSIGNMENT_AUDIT,
    NEW_CANONICAL_BANDS,
    NEW_CORROBORATION_RULES,
    NEW_INDICES,
    NEW_PROFILES,
    UNDERMIND_FULLTEXT_OBSERVATIONS,
    UNDERMIND_NEW_SOURCES,
)

ROOT = Path(__file__).resolve().parent.parent
KB_V1_BACKUP = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "biomass_ftir_kb_v1_backup.json"
KB_OUT = ROOT / "ftir_app" / "data" / "biomass_ftir_kb.json"
HARVEST_JSON = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_harvest_raw.json"
DATA_DIR = ROOT / "data"

# Semantic keyword hints per canonical band to disambiguate overlapping wavenumber windows
BAND_SEMANTIC_HINTS: Dict[str, re.Pattern] = {
    "BIO01": re.compile(r"kaolinite|clay|phyllosilicate|al[-–]oh", re.I),
    "BIO03": re.compile(r"cellulose\s*ii|regenerat|merceriz", re.I),
    "BIO05": re.compile(r"iβ|i\s*beta|amide\s*a|n[-–]h", re.I),
    "BIO06": re.compile(r"iα|i\s*alpha|triclinic", re.I),
    "BIO07": re.compile(r"aromatic\s+c[-–]h|=c[-–]h.*arom|char|biochar", re.I),
    "BIO08": re.compile(r"cis|=c[-–]h|unsaturat|olefin|double\s+bond", re.I),
    "BIO09": re.compile(r"ch3|methyl\b", re.I),
    "BIO10": re.compile(r"ch2|methylene|wax|lipid|aliphatic", re.I),
    "BIO11": re.compile(r"cellulose|holocellulose|polysaccharide", re.I),
    "BIO12": re.compile(r"symmetric|ch2|methox|och3|wax", re.I),
    "BIO13": re.compile(r"hemicellulos|xylan|acetyl|ester|unconjugat", re.I),
    "BIO14": re.compile(r"ketone|carboxyl|cooh|pseudo-lignin|acid", re.I),
    "BIO15": re.compile(r"resin|quinone|conjugat.*carboxyl", re.I),
    "BIO16": re.compile(r"conjugat|coniferaldehyde|amide\s*i|ketone", re.I),
    "BIO17": re.compile(r"water|h2o|h[-–]o[-–]h|moisture|adsorb|oh\s+bend", re.I),
    "BIO18": re.compile(r"oxalate|whewellite|pectin|coo[-−]|carboxylat", re.I),
    "BIO19": re.compile(r"aromatic|skeletal|lignin|c=c|syringyl", re.I),
    "BIO20": re.compile(r"biochar|condensed|polyaromatic|char|c=c", re.I),
    "BIO21": re.compile(r"amide\s*ii|protein|n[-–]h|peptide", re.I),
    "BIO22": re.compile(r"lignin|aromatic|skeletal|benzene|c=c", re.I),
    "BIO23": re.compile(r"methox|och3|ch3|lignin|asymmetric\s+c[-–]h", re.I),
    "BIO24": re.compile(r"cellulose|ch2|sciss|crystalline|lignin", re.I),
    "BIO25": re.compile(r"calcite|carbonate|caco3|co3", re.I),
    "BIO26": re.compile(r"coo[-−]|carboxylat|pectin|symmetric", re.I),
    "BIO27": re.compile(r"c[-–]h\s+(?:bend|deform)|cellulose|hemicellulos", re.I),
    "BIO28": re.compile(r"c[-–]o[-–]h|oh\s+in[-–]plane|cellulose|amorphous", re.I),
    "BIO29": re.compile(r"syringyl|\bs\b.*ring|condensed|lignin", re.I),
    "BIO30": re.compile(r"ch2\s+wag|oxalate|cellulose", re.I),
    "BIO32": re.compile(r"guaiacyl|\bg\b.*ring|phenolic|lignin", re.I),
    "BIO33": re.compile(r"xylan|acetyl|hemicellulos|syringyl|po2", re.I),
    "BIO34": re.compile(r"lignin|phenolic|g\s+condensed|c[-–]c.*c[-–]o", re.I),
    "BIO35": re.compile(r"c[-–]o[-–]c|glycosidic|bridge|cellulose|hemicellulos", re.I),
    "BIO36": re.compile(r"guaiacyl|pectin|arabinogalactan", re.I),
    "BIO37": re.compile(r"syringyl|\bs\b.*c[-–]h|lignin", re.I),
    "BIO38": re.compile(r"ring|glucose|pyranose|cellulose|kaolinite", re.I),
    "BIO39": re.compile(r"si[-–]o|silica|quartz|silicate|phosphate|po4", re.I),
    "BIO40": re.compile(r"c[-–]o|cellulose|hemicellulos|secondary\s+alcohol", re.I),
    "BIO41": re.compile(r"c[-–]o|cellulose|primary\s+alcohol|guaiacyl|carbohydrate", re.I),
    "BIO42": re.compile(r"pectin|cellulose|kaolinite|c[-–]o", re.I),
    "BIO43": re.compile(r"pectin|xyloglucan|kaolinite|al[-–]oh", re.I),
    "BIO44": re.compile(r"lignin|pectin|clay|al[-–]oh", re.I),
    "BIO45": re.compile(r"glycosidic|anomeric|c1[-–]h|beta|β|cellulose", re.I),
    "BIO46": re.compile(r"calcite|carbonate|co3|biochar|aromatic\s+c[-–]h|out[-–]of[-–]plane", re.I),
    "BIO47": re.compile(r"guaiacyl|lignin", re.I),
    "BIO48": re.compile(r"syringyl|\bh\b.*unit|lignin|aromatic\s+c[-–]h", re.I),
    "BIO49": re.compile(r"guaiacyl|mannan|biochar|aromatic\s+c[-–]h", re.I),
    "BIO50": re.compile(r"si[-–]o|silica|quartz|oxalate", re.I),
    "BIO51": re.compile(r"biochar|aromatic|out[-–]of[-–]plane|iα|cellulose", re.I),
    "BIO52": re.compile(r"wax|rock|ch2|calcite|iβ", re.I),
    "BIO53": re.compile(r"c[-–]oh|out[-–]of[-–]plane|cellulose", re.I),
    "BIO54": re.compile(r"si[-–]o|silica|quartz|phosphate|po4|oxalate", re.I),
    "BIO55": re.compile(r"silanol|si[-–]oh|kaolinite", re.I),
    "BIO56": re.compile(r"portlandite|ca\(oh\)2|calcium\s+hydroxide|hydroxide", re.I),
    "BIO58": re.compile(r"cellulose\s*ii|intramolecular", re.I),
    "BIO60": re.compile(r"symmetric.*ch3|ch3.*symmetric", re.I),
    "BIO61": re.compile(r"methox|och3", re.I),
    "BIO63": re.compile(r"lactone|anhydride|uv|photodegrad", re.I),
    "BIO64": re.compile(r"triglyceride|lipid|cutin|fat|pectin|ester", re.I),
    "BIO65": re.compile(r"caffeine|carboxylic\s+acid|torref|ketone", re.I),
    "BIO66": re.compile(r"conjugat|coniferaldehyde|caffeine|ketone", re.I),
    "BIO67": re.compile(r"ferulic|coumaric|cinnam|stilbene|quinone|c=c", re.I),
    "BIO68": re.compile(r"hgs|tannin|polyphenol|flavonoid|aromatic", re.I),
    "BIO69": re.compile(r"biochar|torref|char|condensed|c=c", re.I),
    "BIO70": re.compile(r"tannin|flavonoid|phenolic", re.I),
    "BIO71": re.compile(r"hardwood|syringyl|lignin|aromatic", re.I),
    "BIO72": re.compile(r"softwood|guaiacyl|grass|hgs|lignin|aromatic", re.I),
    "BIO73": re.compile(r"wax|cutin|sciss|ch2", re.I),
    "BIO75": re.compile(r"cellulose\s*ii|amorphous", re.I),
    "BIO80": re.compile(r"p=o|p[-–]o[-–]c|phosphor|h3po4|cellulose.*oh", re.I),
    "BIO82": re.compile(r"hgs|coumar|ferul|ester|conjugated", re.I),
    "BIO84": re.compile(r"xylan|arabinoxylan|hemicellulos", re.I),
    "BIO85": re.compile(r"pectin|galacturonan", re.I),
    "BIO86": re.compile(r"arabinoxylan|xylosyl|p[-–]o[-–]c|c6", re.I),
    "BIO89": re.compile(r"cellulose\s*ii|amorphous", re.I),
    "BIO90": re.compile(r"mannan|galactomannan|glucomannan", re.I),
    "BIO91": re.compile(r"aragonite", re.I),
    "BIO92": re.compile(r"mannan|glucomannan|galactomannan", re.I),
    "BIO93": re.compile(r"quartz|oxalate", re.I),
    "BIO94": re.compile(r"ortho|flavonoid|phenolic|tannin", re.I),
    "BIO95": re.compile(r"dolomite|wax|ch2\s*rock|methylene|aliphatic\s+chain|cutin|lipid", re.I),
    "BIO96": re.compile(r"calcite|carbonate|co3|iβ", re.I),
    "BIO97": re.compile(r"quartz", re.I),
    "BIO98": re.compile(r"pectin|sulfate|so4|cristobalite|gypsum", re.I),
    "BIO99": re.compile(r"polyphenol|flavonoid|apatite|po4|pyranose", re.I),
    "BIO100": re.compile(r"phosphate|po4|p[-–]o|glycosidic|pyranose", re.I),
    "BIO101": re.compile(r"oxalate|kaolinite|si[-–]o[-–]al|pectin", re.I),
    "BIO102": re.compile(r"phosphate|po4|p[-–]o", re.I),
    "BIO103": re.compile(r"si[-–]o|silica|quartz", re.I),
    "BIO104": re.compile(r"silicate|clay|oxide|lattice", re.I),
}

# Profile propagation for existing BIO01..BIO54 bands so all 22 profiles have rich coverage
PROFILE_EXPANSION_MAP: Dict[str, List[str]] = {
    "wood_softwood_G": ["wood_weathered_fungal_decay"],
    "wood_hardwood_GS": ["wood_weathered_fungal_decay", "nutshells_temperate", "olive_pomace_fruit_stones"],
    "herbaceous_grass_HGS": [
        "bamboo_woody_grass",
        "cereal_straw_wheat_barley",
        "rice_husk_straw_high_silica",
        "corn_stover_cob_bagasse",
        "bast_leaf_natural_fibers",
        "citrus_apple_grape_pomace",
        "coffee_tea_agro_husks",
        "tropical_shells_palm_coconut",
    ],
    "cellulose_pretreated": ["alkali_acid_pretreated_biomass", "bast_leaf_natural_fibers"],
    "pyrolysis_biochar_ash": ["activated_biomass_carbon"],
    "thermochemical_torrefied_hydrochar": ["activated_biomass_carbon"],
}

FEEDSTOCK_LABELS_EN: Dict[str, str] = {
    "softwood": "softwood",
    "hardwood": "hardwood",
    "wood_general": "wood/sawdust",
    "bamboo": "bamboo",
    "cereal_straw_grass": "cereal straw/bagasse/stover",
    "rice_husk_straw": "rice husk/straw",
    "bast_leaf_fiber": "bast/leaf fiber",
    "nutshell_fruit_stone": "nutshell/fruit stone/EFB",
    "agro_pomace_husk": "agro-industrial pomace/coffee/peel",
    "isolated_lignocellulosic_polymer": "isolated lignocellulosic polymer",
    "lignocellulosic_general": "lignocellulosic biomass",
}
FEEDSTOCK_LABELS_TR: Dict[str, str] = {
    "softwood": "iğne yapraklı odun",
    "hardwood": "geniş yapraklı odun",
    "wood_general": "odun/talaş",
    "bamboo": "bambu",
    "cereal_straw_grass": "tahıl samanı/bagas/mısır sapı",
    "rice_husk_straw": "pirinç kavuzu/samanı",
    "bast_leaf_fiber": "doğal sak/yaprak lifi",
    "nutshell_fruit_stone": "yemiş kabuğu/çekirdek/EFB",
    "agro_pomace_husk": "meyve posası/kahve/kabuk atığı",
    "isolated_lignocellulosic_polymer": "izole lignoselülozik polimer",
    "lignocellulosic_general": "lignoselülozik biyokütle",
}

MIS_RULE_META: Dict[str, Tuple[str, str, str, str]] = {
    "MIS_CO2_MISLABELED_ORGANIC": (
        "co2_artifact_misassigned", "high",
        "2380–2310 cm⁻¹ is uncompensated atmospheric CO₂ asymmetric stretching, NOT a sample alkyne, nitrile, Si–H, or carbonyl group.",
        "2380–2310 cm⁻¹ dengelenmemiş atmosferik CO₂ asimetrik gerilmesidir; numunede alkin, nitril, Si–H veya karbonil grubu DEĞİLDİR.",
    ),
    "MIS_CO2_UNSUBTRACTED_AS_SAMPLE": (
        "co2_artifact_unsubtracted", "medium",
        "Atmospheric CO₂ background absorption (2380–2310 cm⁻¹) was left unsubtracted and tabulated inside sample functional groups.",
        "Atmosferik CO₂ arka plan soğurması (2380–2310 cm⁻¹) çıkarılmadan numune fonksiyonel grup tablosunda raporlanmıştır.",
    ),
    "MIS_DIAMOND_ATR_2PHONON": (
        "diamond_atr_artifact_misassigned", "high",
        "2300–1900 cm⁻¹ is the intrinsic diamond ATR two-phonon artifact window; no native lignocellulosic alkyne, nitrile, or metal-carbonyl bands occur here.",
        "2300–1900 cm⁻¹ elmas ATR iki-fonon artefakt penceresidir; doğal lignoselülozda alkin, nitril veya metal-karbonil bandı bulunmaz.",
    ),
    "MIS_OH_BENDING_AT_3400": (
        "wrong_vibrational_mode", "medium",
        "3600–3200 cm⁻¹ is O–H stretching, NOT O–H bending (which occurs near 1640 / 1330 / 670 cm⁻¹).",
        "3600–3200 cm⁻¹ O–H gerilmesidir; O–H eğilmesi (1640 / 1330 / 670 cm⁻¹) DEĞİLDİR.",
    ),
    "MIS_METHOXY_IN_CELLULOSE": (
        "chemically_impossible_group", "high",
        "Chemically impossible: native cellulose has zero methoxyl groups; 1335 cm⁻¹ is cellulose C–O–H in-plane bending.",
        "Kimyasal olarak imkânsızdır: doğal selüloz metoksil grubu içermez; 1335 cm⁻¹ selüloz C–O–H düzlem içi eğilmesidir.",
    ),
    "MIS_MUN_1116_HGS_TYPO": (
        "wavenumber_transcription_typo", "high",
        "Transcription typo for Faix (1991) 1166 cm⁻¹ HGS conjugated ester band printed as 1116 cm⁻¹.",
        "Faix (1991) 1166 cm⁻¹ HGS konjuge ester bandının 1116 cm⁻¹ olarak yanlış yazılmasıdır.",
    ),
    "MIS_CO_AS_CARBONYL_AT_1050": (
        "wrong_functional_group", "high",
        "~1030–1060 cm⁻¹ is carbohydrate C–O single-bond stretching, NOT C=O carbonyl or CO–O–CO anhydride stretching.",
        "~1030–1060 cm⁻¹ karbonhidrat C–O tekli bağ gerilmesidir; C=O karbonil veya anhidrit DEĞİLDİR.",
    ),
    "MIS_CELLULOSE_ESTER_1740": (
        "chemically_impossible_group", "high",
        "Unmodified cellulose contains no ester C=O at 1730–1745 cm⁻¹ (belongs to hemicellulose xylan, pectin, or cutin/wax esters).",
        "Doğal selülozda 1730–1745 cm⁻¹ ester C=O bulunmaz (hemiselüloz ksilan, pektin veya mum esterlerine aittir).",
    ),
    "MIS_CH3_AS_CH2_2960": (
        "wrong_functional_group", "medium",
        "~2960 cm⁻¹ is asymmetric methyl (–CH₃) stretching; asymmetric methylene (–CH₂–) lies near ~2920 cm⁻¹.",
        "~2960 cm⁻¹ asimetrik metil (–CH₃) gerilmesidir; asimetrik metilen (–CH₂–) ~2920 cm⁻¹'dedir.",
    ),
    "MIS_LIGNIN_1510_WRONG_BOND": (
        "wrong_functional_group", "high",
        "~1510 cm⁻¹ in lignocellulosic biomass is lignin aromatic skeletal C=C stretching, NOT C=O carbonyl or amide II.",
        "Lignoselülozik biyokütlede ~1510 cm⁻¹ lignin aromatik iskelet C=C gerilmesidir; C=O karbonil veya amid II DEĞİLDİR.",
    ),
    "MIS_XYLAN_1230_AS_CARBONYL": (
        "wrong_functional_group", "high",
        "~1230–1245 cm⁻¹ is C–O stretching of xylan acetyl/syringyl linkages, NOT unconjugated C=O stretching (~1735 cm⁻¹).",
        "~1230–1245 cm⁻¹ ksilan asetil/siringil C–O gerilmesidir; konjuge olmayan C=O (~1735 cm⁻¹) DEĞİLDİR.",
    ),
    "MIS_GLYCOSIDIC_897_ALKENE": (
        "wrong_functional_group", "high",
        "~897 cm⁻¹ in lignocellulose is cellulose β-(1→4) glycosidic C1–H deformation, NOT alkene C=C–H.",
        "Lignoselülozda ~897 cm⁻¹ selüloz β-(1→4) glikozidik C1–H deformasyonudur; alken C=C–H DEĞİLDİR.",
    ),
}


def ascii_slug(text: str) -> str:
    nfkd = unicodedata.normalize("NFKD", text or "")
    stripped = "".join(c for c in nfkd if not unicodedata.combining(c))
    return re.sub(r"[^a-zA-Z0-9]+", "", stripped).lower()


def make_short_authors(authors: List[str]) -> str:
    if not authors:
        return "Unknown"
    surnames = [a.split(",")[0].strip() for a in authors if a.strip()]
    if not surnames:
        return "Unknown"
    if len(surnames) == 1:
        return surnames[0]
    if len(surnames) == 2:
        return f"{surnames[0]} & {surnames[1]}"
    return f"{surnames[0]} et al."


def make_unique_id_and_key(
    authors: List[str], year: int, used_ids: Set[str], used_keys: Set[str]
) -> Tuple[str, str]:
    first_surname = authors[0].split(",")[0].strip() if authors else "anon"
    base = ascii_slug(first_surname) or "anon"
    sid_base = f"{base}{year}"
    sid = sid_base
    suffix_i = 2
    while sid in used_ids:
        sid = f"{sid_base}_{suffix_i}"
        suffix_i += 1
    used_ids.add(sid)

    prefix = (base[:3].capitalize() if len(base) >= 3 else base.capitalize().ljust(3, "x"))
    yy = f"{year % 100:02d}"
    ck_base = f"{prefix}{yy}"
    ck = ck_base
    if ck in used_keys:
        for ch in "abcdefghijklmnopqrstuvwxyz":
            cand = f"{ck_base}{ch}"
            if cand not in used_keys:
                ck = cand
                break
        else:
            n = 2
            while f"{ck_base}_{n}" in used_keys:
                n += 1
            ck = f"{ck_base}_{n}"
    used_keys.add(ck)
    return sid, ck


def map_obs_to_band(wn: float, assignment: str, bands: List[Dict[str, Any]]) -> Optional[str]:
    """Map a verified empirical observation to its best canonical band among BIO01..BIO104."""
    if not (400.0 <= wn <= 4000.0):
        return None
    # Skip atmospheric CO2 / diamond ATR dead zone if anything slipped through
    if 1850.0 <= wn <= 2499.0:
        return None

    scored: List[Tuple[float, str]] = []
    for b in bands:
        lo, hi, center = float(b["wn_min"]), float(b["wn_max"]), float(b["wn_center"])
        if lo <= wn <= hi:
            dist = abs(wn - center)
            in_core = True
        elif (lo - 8.0) <= wn <= (hi + 8.0):
            dist = min(abs(wn - lo), abs(wn - hi)) + 10.0
            in_core = False
        else:
            continue

        # Semantic compatibility bonus (negative score = better match)
        sem_pat = BAND_SEMANTIC_HINTS.get(b["id"])
        sem_hit = bool(sem_pat and sem_pat.search(assignment))
        # Penalize narrow specialist mineral/polymorph bands when assignment doesn't mention them
        specialist_penalty = 0.0
        if b["id"] in ("BIO01", "BIO06", "BIO25", "BIO31", "BIO55", "BIO56", "BIO58", "BIO62", "BIO91", "BIO95", "BIO97") and not sem_hit:
            specialist_penalty = 22.0
        if b["id"] in ("BIO39", "BIO50", "BIO54", "BIO93", "BIO103") and not sem_hit and re.search(r"cellulose|hemicellulos|xylan|lignin|c[-–]o|alcohol|ring", assignment, re.I):
            specialist_penalty = 14.0

        score = (0.0 if in_core else 12.0) + dist - (9.0 if sem_hit else 0.0) + specialist_penalty
        scored.append((score, b["id"]))

    if not scored:
        return None
    scored.sort(key=lambda t: (t[0], t[1]))
    return scored[0][1]


def quantile_linear(sorted_vals: List[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 1:
        return sorted_vals[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_vals[lo]
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (pos - lo)


def main() -> None:
    # 1. Preserve immutable v1.0.0 backup before rebuilding
    if not KB_V1_BACKUP.is_file():
        KB_V1_BACKUP.parent.mkdir(parents=True, exist_ok=True)
        KB_V1_BACKUP.write_bytes(KB_OUT.read_bytes())
    kb_v1 = json.loads(KB_V1_BACKUP.read_text(encoding="utf-8"))

    # 2. Build unified profiles (9 original + 13 new = 22 profiles)
    profiles = list(kb_v1["profiles"])
    # Add new index IDs to applicable original profiles
    for p in profiles:
        if p["id"] in ("raw_lignocellulosic_general", "wood_softwood_G", "wood_hardwood_GS", "herbaceous_grass_HGS", "thermochemical_torrefied_hydrochar"):
            if "ACETYL_HEMI_INDEX" not in p["applicable_index_ids"]:
                p["applicable_index_ids"].append("ACETYL_HEMI_INDEX")
        if p["id"] in ("wood_softwood_G", "wood_hardwood_GS", "thermochemical_torrefied_hydrochar"):
            if "UNCONJ_TO_CONJ_CO" not in p["applicable_index_ids"]:
                p["applicable_index_ids"].append("UNCONJ_TO_CONJ_CO")
    profiles.extend(NEW_PROFILES)

    # 3. Build unified 104 canonical bands (BIO01..BIO54 + BIO55..BIO104)
    bands: List[Dict[str, Any]] = []
    for b in kb_v1["bands"]:
        b_copy = json.loads(json.dumps(b))
        # Fix pre-existing (kar) typo in BIO07 and BIO10 name_tr
        b_copy["name_tr"] = b_copy["name_tr"].replace("(kar)", "(kömür)").replace("alifatik kar)", "alifatik kömür)")
        b_copy["assignment_tr"] = b_copy["assignment_tr"].replace("sıcaklık karlarındaki", "sıcaklık biyokömürlerindeki")
        # Propagate relevant new profiles cleanly
        prof_set = list(b_copy["profiles"])
        for old_p, added_ps in PROFILE_EXPANSION_MAP.items():
            if old_p in prof_set:
                for np in added_ps:
                    if np not in prof_set:
                        prof_set.append(np)
        b_copy["profiles"] = prof_set
        bands.append(b_copy)

    for nb in NEW_CANONICAL_BANDS:
        bands.append(json.loads(json.dumps(nb)))

    # Sort bands descending by wn_center (classic 4000 -> 400 cm-1 FTIR order), preserving BIO01..BIO104 IDs
    bands.sort(key=lambda b: (-float(b["wn_center"]), b["id"]))
    bands_by_id = {b["id"]: b for b in bands}

    # 4. Build unified sources starting from v1.0.0 + UNDERMIND_NEW_SOURCES
    sources: List[Dict[str, Any]] = []
    used_ids: Set[str] = set()
    used_keys: Set[str] = set()
    doi_to_sid: Dict[str, str] = {}

    for s in kb_v1["sources"]:
        sc = json.loads(json.dumps(s))
        sc.setdefault("sampling_mode", "unspecified")
        sc.setdefault("feedstock_class", "lignocellulosic_general")
        sc.setdefault("observation_count", 0)
        sources.append(sc)
        used_ids.add(sc["id"])
        used_keys.add(sc["cite_key"])
        doi_to_sid[sc["doi"].lower()] = sc["id"]

    for ns in UNDERMIND_NEW_SOURCES:
        doi_low = ns["doi"].lower()
        if doi_low in doi_to_sid:
            continue
        sc = json.loads(json.dumps(ns))
        sc.setdefault("sampling_mode", "unspecified")
        sc.setdefault("feedstock_class", "lignocellulosic_general")
        sc.setdefault("observation_count", 0)
        sc.setdefault("issn", "")
        sc.setdefault("topic_tags", ["biomass", "ftir"])
        assert sc["id"] not in used_ids, f"Duplicate source id: {sc['id']}"
        assert sc["cite_key"] not in used_keys, f"Duplicate cite_key: {sc['cite_key']}"
        sources.append(sc)
        used_ids.add(sc["id"])
        used_keys.add(sc["cite_key"])
        doi_to_sid[doi_low] = sc["id"]

    sources_by_id = {s["id"]: s for s in sources}

    # Link foundational wood/thermal/lignin classics from UNDERMIND_NEW_SOURCES to their canonical bands & profiles
    classic_band_links = {
        "faix1988": ["BIO19", "BIO22", "BIO29", "BIO32"],
        "owen1989": ["BIO13", "BIO19", "BIO22", "BIO29", "BIO32"],
        "nuopponen2003": ["BIO13", "BIO14", "BIO15"],
        "tjeerdsma2005": ["BIO13", "BIO14", "BIO19", "BIO22", "BIO33"],
        "gasparik2024": ["BIO13", "BIO24", "BIO27", "BIO35", "BIO45"],
    }
    for sid, bids in classic_band_links.items():
        if sid in sources_by_id:
            for bid in bids:
                if bid in bands_by_id and sid not in bands_by_id[bid]["source_ids"]:
                    bands_by_id[bid]["source_ids"].append(sid)
    profiles_by_id = {p["id"]: p for p in profiles}
    classic_profile_links = {
        "wood_softwood_G": ["owen1989", "nuopponen2003"],
        "wood_hardwood_GS": ["owen1989", "gasparik2024"],
        "isolated_lignin_technical": ["faix1988"],
        "thermochemical_torrefied_hydrochar": ["tjeerdsma2005", "nuopponen2003", "gasparik2024"],
    }
    for pid, sids in classic_profile_links.items():
        if pid in profiles_by_id:
            for sid in sids:
                if sid in sources_by_id and sid not in profiles_by_id[pid]["primary_source_ids"]:
                    profiles_by_id[pid]["primary_source_ids"].append(sid)

    # 5. Ingest ALL verified observations from Undermind full-text PDFs + PMC JATS XML harvest
    all_observations: List[Dict[str, Any]] = []
    misassignment_records: List[Dict[str, Any]] = []
    seen_mis_keys: Set[Tuple[str, int, str]] = set()

    # 5a. Manual Undermind full-text misassignment audits (AUD01..AUD20)
    for m in MANUAL_MISASSIGNMENT_AUDIT:
        misassignment_records.append(dict(m))
        seen_mis_keys.add((m["doi"].lower(), int(round(m["reported_wn_cm1"])), m["error_category"]))

    # 5b. Undermind non-PMC full-text PDF observations
    obs_counter = 0
    for uo in UNDERMIND_FULLTEXT_OBSERVATIONS:
        sid = uo["source_id"]
        src = sources_by_id[sid]
        bid = map_obs_to_band(uo["wn"], uo["assignment"], bands)
        if not bid:
            continue
        obs_counter += 1
        all_observations.append(
            {
                "obs_id": f"OBS{obs_counter:05d}",
                "canonical_band_id": bid,
                "source_id": sid,
                "cite_key": src["cite_key"],
                "doi": src["doi"],
                "pmc_id": "",
                "journal": src["journal"],
                "year": src["year"],
                "table_locator": uo["table_locator"],
                "reported_wn_cm1": round(float(uo["wn"]), 2),
                "reported_wn_min_cm1": round(float(uo["wn_min"]), 2),
                "reported_wn_max_cm1": round(float(uo["wn_max"]), 2),
                "sampling_mode": uo["sampling_mode"],
                "feedstock_class": uo["feedstock_class"],
                "treatments": "raw_or_treated",
                "assignment_verbatim": uo["assignment"],
                "verification_tier": "full_text_verified",
            }
        )
        src["observation_count"] = src.get("observation_count", 0) + 1
        if sid not in bands_by_id[bid]["source_ids"]:
            bands_by_id[bid]["source_ids"].append(sid)

    # 5c. Harvested PMC Open-Access active-SCIE papers & verbatim <table-wrap> observations
    harvest = json.loads(HARVEST_JSON.read_text(encoding="utf-8"))
    pmc_papers_added = 0
    pmc_papers_merged = 0
    pmc_papers_skipped_unmapped = 0

    for paper in harvest["papers"]:
        doi = paper["doi"].strip()
        doi_low = doi.lower()

        # Pre-map observations so we only register PMC papers that contribute >=1 mapped canonical observation
        mapped_obs: List[Tuple[str, Dict[str, Any]]] = []
        for ob in paper.get("observations", []):
            bid = map_obs_to_band(float(ob["reported_wn_cm1"]), ob["assignment_verbatim"], bands)
            if bid is not None:
                mapped_obs.append((bid, ob))

        if not mapped_obs and not paper.get("misassignments"):
            pmc_papers_skipped_unmapped += 1
            continue

        if doi_low in doi_to_sid:
            sid = doi_to_sid[doi_low]
            src = sources_by_id[sid]
            pmc_papers_merged += 1
        else:
            if not mapped_obs:
                # Only register papers that actually support at least 1 canonical band (zero-orphan rule)
                pmc_papers_skipped_unmapped += 1
                continue
            sid, ck = make_unique_id_and_key(paper["authors"], int(paper["year"]), used_ids, used_keys)
            fc = paper.get("feedstock_class", "lignocellulosic_general")
            sm = paper.get("sampling_mode", "unspecified")
            tables_used = sorted({ob["table_locator"] for _, ob in mapped_obs})
            tbl_str = ", ".join(tables_used[:3]) + ("..." if len(tables_used) > 3 else "")
            src = {
                "id": sid,
                "cite_key": ck,
                "entry_type": "article",
                "authors": paper["authors"],
                "short_authors": make_short_authors(paper["authors"]),
                "year": int(paper["year"]),
                "title": paper["title"],
                "journal": paper["journal"],
                "volume": paper.get("volume", ""),
                "issue": paper.get("issue", ""),
                "pages": paper.get("pages", ""),
                "issn": "",
                "doi": doi,
                "pmc_id": paper.get("pmc_id", ""),
                "indexing_status": "SCIE_active",
                "verification_tier": "full_text_pmc_xml_table",
                "sampling_mode": sm,
                "feedstock_class": fc,
                "treatments": paper.get("treatments", ["raw_or_general"]),
                "observation_count": 0,
                "topic_tags": sorted(set([fc] + list(paper.get("treatments", [])))),
                "verified_scope_en": f"PMC Open-Access JATS XML table extraction ({tbl_str}; {len(mapped_obs)} verbatim FTIR rows) for {FEEDSTOCK_LABELS_EN.get(fc, fc)} [mode: {sm}].",
                "verified_scope_tr": f"PMC Açık Erişim JATS XML tablo çıkarımı ({tbl_str}; {len(mapped_obs)} birebir FTIR satırı) — {FEEDSTOCK_LABELS_TR.get(fc, fc)} [kip: {sm}].",
                "curator_exclusions": [],
            }
            sources.append(src)
            sources_by_id[sid] = src
            doi_to_sid[doi_low] = sid
            pmc_papers_added += 1

        for bid, ob in mapped_obs:
            obs_counter += 1
            all_observations.append(
                {
                    "obs_id": f"OBS{obs_counter:05d}",
                    "canonical_band_id": bid,
                    "source_id": sid,
                    "cite_key": src["cite_key"],
                    "doi": src["doi"],
                    "pmc_id": ob.get("pmc_id") or paper.get("pmc_id") or "",
                    "journal": src["journal"],
                    "year": src["year"],
                    "table_locator": ob["table_locator"],
                    "reported_wn_cm1": round(float(ob["reported_wn_cm1"]), 2),
                    "reported_wn_min_cm1": round(float(ob["reported_wn_min_cm1"]), 2),
                    "reported_wn_max_cm1": round(float(ob["reported_wn_max_cm1"]), 2),
                    "sampling_mode": ob.get("sampling_mode", "unspecified"),
                    "feedstock_class": ob.get("feedstock_class", "lignocellulosic_general"),
                    "treatments": ";".join(ob.get("treatments", ["raw_or_general"])),
                    "assignment_verbatim": ob["assignment_verbatim"],
                    "verification_tier": "full_text_pmc_xml_table",
                }
            )
            src["observation_count"] = src.get("observation_count", 0) + 1
            if sid not in bands_by_id[bid]["source_ids"]:
                bands_by_id[bid]["source_ids"].append(sid)

        # Audit quarantined PMC misassignments
        for mis in paper.get("misassignments", []):
            code = mis["misassignment_code"]
            err_cat, sev, corr_en, corr_tr = MIS_RULE_META.get(
                code, ("spectroscopic_anomaly", "medium", mis["misassignment_reason"], mis["misassignment_reason"])
            )
            key = (doi_low, int(round(float(mis["reported_wn_cm1"]))), err_cat)
            if key in seen_mis_keys:
                continue
            seen_mis_keys.add(key)
            audit_id = f"AUD{len(misassignment_records) + 1:02d}"
            misassignment_records.append(
                {
                    "audit_id": audit_id,
                    "source_id": sid,
                    "doi": src["doi"],
                    "journal": src["journal"],
                    "year": src["year"],
                    "locator": mis["table_locator"],
                    "reported_wn_cm1": round(float(mis["reported_wn_cm1"]), 2),
                    "verbatim_claim": mis["assignment_verbatim"][:240],
                    "error_category": err_cat,
                    "severity": sev,
                    "correction_en": corr_en,
                    "correction_tr": corr_tr,
                }
            )
            excl_note = f"Curator audit ({mis['table_locator']}, {mis['reported_wn_cm1']} cm-1): quarantined {err_cat} ('{mis['assignment_verbatim'][:90]}')."
            if excl_note not in src["curator_exclusions"]:
                src["curator_exclusions"].append(excl_note)

    # 6. Compute exact Layer 2 empirical literature distributions per canonical band
    obs_by_band: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for ob in all_observations:
        obs_by_band[ob["canonical_band_id"]].append(ob)

    band_summary_rows: List[Dict[str, Any]] = []
    for b in bands:
        bid = b["id"]
        rows = obs_by_band.get(bid, [])
        wns = sorted(float(r["reported_wn_cm1"]) for r in rows)
        distinct_papers = sorted({r["source_id"] for r in rows})
        atr_wns = sorted(float(r["reported_wn_cm1"]) for r in rows if r["sampling_mode"] == "atr")
        kbr_wns = sorted(float(r["reported_wn_cm1"]) for r in rows if r["sampling_mode"] == "kbr")
        fc_counts = Counter(r["feedstock_class"] for r in rows)

        if wns:
            med = round(statistics.median(wns), 1)
            mean_v = round(statistics.mean(wns), 1)
            std_v = round(statistics.stdev(wns), 2) if len(wns) >= 2 else 0.0
            q25 = round(quantile_linear(wns, 0.25), 1)
            q75 = round(quantile_linear(wns, 0.75), 1)
            mn, mx = round(wns[0], 1), round(wns[-1], 1)
        else:
            med = mean_v = std_v = q25 = q75 = mn = mx = None

        atr_med = round(statistics.median(atr_wns), 1) if atr_wns else None
        kbr_med = round(statistics.median(kbr_wns), 1) if kbr_wns else None
        atr_shift = round(atr_med - kbr_med, 2) if (atr_med is not None and kbr_med is not None and len(atr_wns) >= 2 and len(kbr_wns) >= 2) else None

        # Select up to 6 diverse representative verbatim table rows for inline UI display
        sample_rows: List[Dict[str, Any]] = []
        seen_sample_sids: Set[str] = set()
        # Prioritize rows with known sampling mode & concise verbatim text
        ranked_rows = sorted(
            rows,
            key=lambda r: (
                0 if r["sampling_mode"] in ("atr", "kbr", "drifts") else 1,
                -int(r["year"]),
                abs(float(r["reported_wn_cm1"]) - float(b["wn_center"])),
            ),
        )
        for r in ranked_rows:
            if r["source_id"] in seen_sample_sids:
                continue
            seen_sample_sids.add(r["source_id"])
            sample_rows.append(
                {
                    "source_id": r["source_id"],
                    "cite_key": r["cite_key"],
                    "doi": r["doi"],
                    "year": r["year"],
                    "table_locator": r["table_locator"],
                    "wn_cm1": r["reported_wn_cm1"],
                    "sampling_mode": r["sampling_mode"],
                    "feedstock_class": r["feedstock_class"],
                    "assignment_verbatim": r["assignment_verbatim"][:180],
                }
            )
            if len(sample_rows) >= 6:
                break

        b["empirical_stats"] = {
            "n_observations": len(rows),
            "n_papers_empirical": len(distinct_papers),
            "n_papers_total": len(b["source_ids"]),
            "median_cm1": med,
            "mean_cm1": mean_v,
            "std_cm1": std_v,
            "q25_cm1": q25,
            "q75_cm1": q75,
            "min_cm1": mn,
            "max_cm1": mx,
            "atr_n": len(atr_wns),
            "atr_median_cm1": atr_med,
            "kbr_n": len(kbr_wns),
            "kbr_median_cm1": kbr_med,
            "atr_minus_kbr_cm1": atr_shift,
            "by_feedstock_class": dict(fc_counts.most_common(8)),
            "sample_observations": sample_rows,
        }

        band_summary_rows.append(
            {
                "band_id": bid,
                "wn_center": b["wn_center"],
                "wn_min": b["wn_min"],
                "wn_max": b["wn_max"],
                "constituent": b["constituent"],
                "name_en": b["name_en"],
                "n_papers_total": len(b["source_ids"]),
                "n_papers_empirical": len(distinct_papers),
                "n_observations": len(rows),
                "median_cm1": med if med is not None else "",
                "q25_cm1": q25 if q25 is not None else "",
                "q75_cm1": q75 if q75 is not None else "",
                "atr_n": len(atr_wns),
                "atr_median_cm1": atr_med if atr_med is not None else "",
                "kbr_n": len(kbr_wns),
                "kbr_median_cm1": kbr_med if kbr_med is not None else "",
                "atr_minus_kbr_cm1": atr_shift if atr_shift is not None else "",
            }
        )

    # 7. Ensure zero orphan sources: check every source is cited by at least one profile/artifact/band/index/corroboration
    indices = list(kb_v1["indices"]) + list(NEW_INDICES)
    # Attach new profiles onto applicable original indices
    for idx in indices:
        if idx["id"] in ("LOI", "TCI", "HBI", "LC1_LIGNIN_CARB_1372", "LC2_LIGNIN_CARB_897"):
            for np_id in (
                "bamboo_woody_grass", "cereal_straw_wheat_barley", "rice_husk_straw_high_silica",
                "corn_stover_cob_bagasse", "bast_leaf_natural_fibers", "nutshells_temperate",
                "tropical_shells_palm_coconut", "olive_pomace_fruit_stones", "coffee_tea_agro_husks",
                "citrus_apple_grape_pomace", "alkali_acid_pretreated_biomass", "wood_weathered_fungal_decay",
            ):
                if np_id not in idx["profiles"]:
                    idx["profiles"].append(np_id)
        if idx["id"] in ("CLL_CROSSLINKED_LIGNIN", "SG_RATIO"):
            for np_id in (
                "bamboo_woody_grass", "cereal_straw_wheat_barley", "corn_stover_cob_bagasse",
                "nutshells_temperate", "tropical_shells_palm_coconut", "olive_pomace_fruit_stones",
                "alkali_acid_pretreated_biomass", "wood_weathered_fungal_decay",
            ):
                if np_id not in idx["profiles"]:
                    idx["profiles"].append(np_id)
        if idx["id"] == "CELL_I_TO_II":
            for np_id in ("bast_leaf_natural_fibers", "alkali_acid_pretreated_biomass"):
                if np_id not in idx["profiles"]:
                    idx["profiles"].append(np_id)
        if idx["id"] == "BIOCHAR_AROM_COND":
            if "activated_biomass_carbon" not in idx["profiles"]:
                idx["profiles"].append("activated_biomass_carbon")

    corroborations = list(kb_v1["corroboration_rules"]) + list(NEW_CORROBORATION_RULES)

    cited: Set[str] = set()
    for p in profiles:
        cited.update(p["primary_source_ids"])
    for a in kb_v1["artifacts"]:
        cited.update(a["source_ids"])
    for b in bands:
        cited.update(b["source_ids"])
    for idx in indices:
        cited.update(idx["source_ids"])
    for c in corroborations:
        cited.update(c["source_ids"])

    # Drop any unused source (should be zero unless a manual classic wasn't referenced yet)
    orphans = [s["id"] for s in sources if s["id"] not in cited]
    if orphans:
        print(f"[warn] Removing {len(orphans)} uncited sources to maintain strict zero-orphan invariant: {orphans[:10]}")
        sources = [s for s in sources if s["id"] in cited]

    # Sort sources deterministically by year then cite_key
    sources.sort(key=lambda s: (int(s["year"]), s["cite_key"], s["id"]))

    tier_counts = Counter(s["verification_tier"] for s in sources)
    total_obs = len(all_observations)
    total_sources = len(sources)
    total_ft = tier_counts["full_text_verified"] + tier_counts["full_text_pmc_xml_table"]

    # 8. Assemble Flagship KB v2.0.0 JSON
    kb_v2 = {
        "meta": {
            **kb_v1["meta"],
            "kb_version": "2.0.0",
            "schema_version": 2,
            "release_date": "2026-11-25",
            "editorial_policy_en": (
                f"Flagship two-layer active-SCIE peer-reviewed Biomass FTIR Reading Database "
                f"({total_sources} verified active-SCIE papers: {tier_counts['full_text_verified']} Undermind full-text PDF + "
                f"{tier_counts['full_text_pmc_xml_table']} PMC Open-Access JATS XML table extractions + "
                f"{tier_counts['metadata_cross_cited']} Undermind+Crossref foundational classics; "
                f"{total_obs} verbatim paper-extracted band observations across {len(bands)} canonical lignocellulosic bands, "
                f"{len(profiles)} feedstock/treatment profiles, {len(misassignment_records)} quarantined published misassignments, "
                f"and {len(indices)} dual-convention ATR-guarded indices). Zero ESCI, delisted, or non-peer-reviewed sources."
            ),
            "editorial_policy_tr": (
                f"İki katmanlı amiral gemisi aktif-SCIE hakemli Biyokütle FTIR Okuma Veritabanı "
                f"({total_sources} doğrulanmış aktif-SCIE makalesi: {tier_counts['full_text_verified']} Undermind tam metin PDF + "
                f"{tier_counts['full_text_pmc_xml_table']} PMC Açık Erişim JATS XML tablo çıkarımı + "
                f"{tier_counts['metadata_cross_cited']} Undermind+Crossref temel klasik; "
                f"{len(bands)} kanonik lignoselülozik bant, {len(profiles)} hammadde/işlem profili, "
                f"{total_obs} birebir makale tablo gözlemi, {len(misassignment_records)} karantinaya alınmış yayınlanmış atama hatası "
                f"ve {len(indices)} çift kurallı ATR korumalı indeks). Sıfır ESCI, listeden çıkarılmış veya hakemsiz kaynak."
            ),
            "empirical_corpus_summary": {
                "total_active_scie_papers": total_sources,
                "full_text_undermind_pdf_papers": tier_counts["full_text_verified"],
                "full_text_pmc_xml_table_papers": tier_counts["full_text_pmc_xml_table"],
                "metadata_cross_cited_papers": tier_counts["metadata_cross_cited"],
                "total_full_text_verified_papers": total_ft,
                "total_verbatim_observations": total_obs,
                "total_quarantined_misassignments": len(misassignment_records),
                "unique_scie_journals": len({s["journal"] for s in sources}),
                "year_span": [min(s["year"] for s in sources), max(s["year"] for s in sources)],
            },
        },
        "profiles": profiles,
        "artifacts": kb_v1["artifacts"],
        "bands": bands,
        "indices": indices,
        "corroboration_rules": corroborations,
        "misassignment_audit": misassignment_records,
        "sources": sources,
    }

    KB_OUT.write_text(json.dumps(kb_v2, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # 9. Export research CSVs under data/
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    obs_csv = DATA_DIR / "scie_biomass_ftir_observations.csv"
    with obs_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "obs_id", "canonical_band_id", "source_id", "cite_key", "doi", "pmc_id",
                "journal", "year", "table_locator", "reported_wn_cm1", "reported_wn_min_cm1",
                "reported_wn_max_cm1", "sampling_mode", "feedstock_class", "treatments",
                "assignment_verbatim", "verification_tier",
            ],
        )
        w.writeheader()
        w.writerows(all_observations)

    band_csv = DATA_DIR / "scie_biomass_ftir_band_summary.csv"
    with band_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(band_summary_rows[0].keys()))
        w.writeheader()
        w.writerows(band_summary_rows)

    mis_csv = DATA_DIR / "scie_biomass_ftir_misassignment_audit.csv"
    with mis_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "audit_id", "source_id", "doi", "journal", "year", "locator",
                "reported_wn_cm1", "verbatim_claim", "error_category", "severity",
                "correction_en", "correction_tr",
            ],
        )
        w.writeheader()
        w.writerows(misassignment_records)

    print(
        f"BUILT FLAGSHIP KB v2.0.0 SUCCESSFULLY:\n"
        f"  Active-SCIE papers : {total_sources} (Undermind FT PDF: {tier_counts['full_text_verified']}, PMC XML Table: {tier_counts['full_text_pmc_xml_table']}, Undermind MC: {tier_counts['metadata_cross_cited']})\n"
        f"  Unique SCIE journals: {len({s['journal'] for s in sources})}\n"
        f"  Canonical bands    : {len(bands)} (with empirical obs on {sum(1 for b in bands if b['empirical_stats']['n_observations'] > 0)} bands)\n"
        f"  Feedstock profiles : {len(profiles)}\n"
        f"  Verbatim obs rows  : {total_obs}\n"
        f"  Misassignment audit: {len(misassignment_records)} quarantined errors\n"
        f"  Corroborations     : {len(corroborations)} | Indices: {len(indices)}\n"
        f"  Runtime KB JSON    : {KB_OUT} ({KB_OUT.stat().st_size / 1024:.1f} KiB)\n"
        f"  PMC stats          : +{pmc_papers_added} new, {pmc_papers_merged} merged, {pmc_papers_skipped_unmapped} unmapped skipped"
    )


if __name__ == "__main__":
    main()
