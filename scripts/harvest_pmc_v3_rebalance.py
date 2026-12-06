"""PMC v3 Active-SCIE Rebalance & Metadata Enrichment Harvester for EZFTIR DB v3.0.

Extends harvest_pmc_scie_ftir.py with:
1. Full-article (body + captions + floats) optical sampling-mode detection
   (ATR-Diamond, ATR-ZnSe, ATR-Ge, ATR, KBr, DRIFTS, PAS, Transmission-Film, mixed, unspecified)
2. 3-Layer biomass taxonomy extraction (species_latin, common_name_en, plant_part, temp_c)
3. Re-parsing all 211 existing cached PMC XML batches in qa/v03_flagship_scie_kb_2026-11-25/pmc_xml_cache/
4. Targeted fresh harvesting of non-MDPI active-SCIE journals (Elsevier, Springer, ACS, RSC,
   Nature, BMC, Frontiers, PLOS) + sparse mineral/polymorph bands & regional feedstocks.

Zero external runtime dependencies (Python 3.9+ stdlib).
"""

import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import harvest_pmc_scie_ftir as base

OLD_CACHE = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
NEW_CACHE = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
OUT_JSON = ROOT / "qa" / "v30_db_build" / "pmc_harvest_v3.json"

NEW_QUERIES: List[Tuple[str, str, int]] = [
    (
        "v3_elsevier_all",
        '("Bioresour Technol"[Journal] OR "Carbohydr Polym"[Journal] OR "Int J Biol Macromol"[Journal] OR '
        '"Ind Crops Prod"[Journal] OR "Fuel"[Journal] OR "J Clean Prod"[Journal] OR "Sci Total Environ"[Journal] OR '
        '"Biomass Bioenergy"[Journal] OR "J Anal Appl Pyrolysis"[Journal] OR "Spectrochim Acta A Mol Biomol Spectrosc"[Journal] OR '
        '"Food Chem"[Journal] OR "Food Hydrocoll"[Journal] OR "Chemosphere"[Journal] OR "Waste Manag"[Journal] OR '
        '"J Environ Manage"[Journal] OR "Carbon"[Journal] OR "Renew Energy"[Journal] OR "Appl Energy"[Journal] OR '
        '"Chem Eng J"[Journal] OR "J Hazard Mater"[Journal] OR "Polym Degrad Stab"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("wavenumber" OR "cm-1" OR "assignment") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "biomass")',
        250,
    ),
    (
        "v3_springer_wood_cellulose_biotech",
        '("Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR "Biotechnol Biofuels"[Journal] OR '
        '"Biotechnol Biofuels Bioprod"[Journal] OR "Biomass Convers Biorefin"[Journal] OR '
        '"Environ Sci Pollut Res Int"[Journal] OR "J Wood Sci"[Journal] OR "Bioenergy Res"[Journal] OR '
        '"Waste Biomass Valorization"[Journal] OR "Eur J Wood Wood Prod"[Journal] OR "Trees (Berl West)"[Journal] OR '
        '"Bioresour Bioprocess"[Journal] OR "BMC Plant Biol"[Journal] OR "BMC Biotechnol"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] '
        'AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4" OR "assignment") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "biomass")',
        650,
    ),
    (
        "v3_acs_rsc_nature_plos_frontiers",
        '("ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR "RSC Adv"[Journal] OR "Green Chem"[Journal] OR '
        '"Sci Rep"[Journal] OR "PLoS One"[Journal] OR "R Soc Open Sci"[Journal] OR "Front Plant Sci"[Journal] OR '
        '"Front Chem"[Journal] OR "Front Energy Res"[Journal] OR "Front Bioeng Biotechnol"[Journal] OR '
        '"Front Mater"[Journal] OR "Nat Commun"[Journal] OR "Commun Chem"[Journal] OR "Biomacromolecules"[Journal] OR '
        '"J Agric Food Chem"[Journal] OR "Energy Fuels"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] '
        'AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4" OR "assignment") '
        'AND ("lignin" AND ("cellulose" OR "hemicellulose" OR "biochar"))',
        750,
    ),
    (
        "v3_ash_minerals_polymorphs",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] '
        'AND ("biochar" OR "biomass ash" OR "wood ash" OR "rice husk" OR "cellulose II" OR "mercerized" OR "alkali-treated") '
        'AND ("portlandite" OR "dolomite" OR "aragonite" OR "calcite" OR "biogenic silica" OR "3644" OR "1086" OR "3445" OR "3488" OR "1425")',
        350,
    ),
    (
        "v3_regional_torref_hydrochar",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("assignment" OR "Table 1" OR "Table 2" OR "Table 3") '
        'AND ("torrefaction" OR "torrefied" OR "hydrochar" OR "hazelnut shell" OR "pistachio shell" OR "walnut shell" OR '
        '"olive pomace" OR "olive stone" OR "cotton stalk" OR "sunflower" OR "citrus peel" OR "orange peel")',
        350,
    ),
]

# Expanded full-article sampling mode detector
ATR_DIAMOND_RE = re.compile(
    r"\b(diamond\s+(?:crystal|atr|prism|anvil|single[- ]bounce|internal\s+reflection)|"
    r"atr[^.]{0,60}diamond|gladiatr|smart\s+itr|golden\s+gate|uat[r]|universal\s+atr|platinum\s+atr|miracle\s+atr)\b",
    re.I,
)
ATR_ZNSE_RE = re.compile(r"\b(znse\s+(?:crystal|atr|prism)|atr[^.]{0,60}znse|zinc\s+selenide\s+(?:crystal|atr))\b", re.I)
ATR_GE_RE = re.compile(r"\b(germanium\s+(?:crystal|atr)|ge\s+(?:crystal|atr)|atr[^.]{0,40}\bge\b)\b", re.I)
ATR_ANY_RE = re.compile(
    r"\b(atr[-– ]?ft[-– ]?ir|ft[-– ]?ir[-– ]?atr|attenuated\s+total\s+reflect\w*|"
    r"in\s+atr\s+mode|atr\s+mode|atr\s+accessor\w*|atr\s+unit|atr\s+attachment|atr\s+module|atr\s+cell|"
    r"equipped\s+with\s+(?:an?\s+)?atr|using\s+(?:an?\s+)?atr|diamond[- ]atr|znse[- ]atr)\b",
    re.I,
)
KBR_RE = re.compile(
    r"\b(kbr\s+(?:pellet|disc|disk|tablet|method|matrix|powder|window|wafer|dilut|press|mix|ft-?ir|mode|technique|ratio|background)|"
    r"potassium\s+bromide|pressed\s+(?:with|into)\s+kbr|mixed\s+with\s+(?:dried\s+|spectroscopic[- ]grade\s+)?kbr|"
    r"ground\s+with\s+kbr|diluted\s+(?:with|in)\s+kbr|using\s+kbr|in\s+kbr|with\s+kbr\s*\(|kbr[-– ]?ft[-– ]?ir|"
    r"1\s*:\s*(?:50|100|150|200)\s*(?:\(w/w\)\s*)?kbr|kbr\s*(?:1\s*:\s*(?:50|100|150|200)))\b",
    re.I,
)
DRIFTS_RE = re.compile(r"\b(drifts?|diffuse\s+reflectance\s+(?:infrared|ft-?ir)|kubelka[-– ]munk)\b", re.I)
PAS_RE = re.compile(r"\b(ft-?ir[-– ]?pas|photoacoustic\s+(?:infrared|ft-?ir|spectroscopy))\b", re.I)
TRANS_FILM_RE = re.compile(r"\b(transmission\s+mode[^.]{0,50}(?:film|slice|section|wafer|nacl|caf2|znse\s+window))\b", re.I)

# Controlled species & plant-part extraction dictionary (strictly grounded in text mentions)
SPECIES_CATALOG: List[Tuple[re.Pattern, str, str, str]] = [
    (re.compile(r"\b(pinus\s+sylvestris|scots?\s+pine)\b", re.I), "Pinus sylvestris", "Scots pine", "softwood"),
    (re.compile(r"\b(pinus\s+radiata|radiata\s+pine)\b", re.I), "Pinus radiata", "Radiata pine", "softwood"),
    (re.compile(r"\b(pinus\s+ponderosa|ponderosa\s+pine)\b", re.I), "Pinus ponderosa", "Ponderosa pine", "softwood"),
    (re.compile(r"\b(pinus\s+taeda|loblolly\s+pine)\b", re.I), "Pinus taeda", "Loblolly pine", "softwood"),
    (re.compile(r"\b(picea\s+abies|norway\s+spruce)\b", re.I), "Picea abies", "Norway spruce", "softwood"),
    (re.compile(r"\b(pseudotsuga\s+menziesii|douglas\s+fir)\b", re.I), "Pseudotsuga menziesii", "Douglas fir", "softwood"),
    (re.compile(r"\b(fagus\s+sylvatica|european\s+beech|beech\s+wood)\b", re.I), "Fagus sylvatica", "Beech", "hardwood"),
    (re.compile(r"\b(quercus\s+(?:robur|petraea|alba|rubra)|oak\s+wood)\b", re.I), "Quercus spp.", "Oak", "hardwood"),
    (re.compile(r"\b(populus\s+(?:tremula|trichocarpa|deltoides|nigra|alba|\w+)|poplar\s+wood|poplar)\b", re.I), "Populus spp.", "Poplar", "hardwood"),
    (re.compile(r"\b(eucalyptus\s+(?:globulus|grandis|urophylla|\w+)|eucalypt\w*)\b", re.I), "Eucalyptus spp.", "Eucalyptus", "hardwood"),
    (re.compile(r"\b(betula\s+(?:pendula|pubescens|\w+)|silver\s+birch|birch\s+wood)\b", re.I), "Betula spp.", "Birch", "hardwood"),
    (re.compile(r"\b(salix\s+\w+|willow\s+wood)\b", re.I), "Salix spp.", "Willow", "hardwood"),
    (re.compile(r"\b(phyllostachys\s+(?:edulis|pubescens|\w+)|moso\s+bamboo|bamboo)\b", re.I), "Phyllostachys spp.", "Bamboo", "bamboo"),
    (re.compile(r"\b(oryza\s+sativa|rice\s+husk|rice\s+hull|rice\s+straw)\b", re.I), "Oryza sativa", "Rice", "rice_husk_straw"),
    (re.compile(r"\b(triticum\s+aestivum|wheat\s+straw|wheat\s+bran)\b", re.I), "Triticum aestivum", "Wheat", "cereal_straw_grass"),
    (re.compile(r"\b(zea\s+mays|corn\s+stover|corn\s*cob|corn\s+stalk|maize\s+stover|maize\s+stalk)\b", re.I), "Zea mays", "Maize / Corn", "cereal_straw_grass"),
    (re.compile(r"\b(saccharum\s+officinarum|sugarcane\s+bagasse|bagasse)\b", re.I), "Saccharum officinarum", "Sugarcane", "cereal_straw_grass"),
    (re.compile(r"\b(hordeum\s+vulgare|barley\s+straw|brewer.?s\s+spent)\b", re.I), "Hordeum vulgare", "Barley", "cereal_straw_grass"),
    (re.compile(r"\b(avena\s+sativa|oat\s+straw|oat\s+hull|oat\s+husk)\b", re.I), "Avena sativa", "Oat", "cereal_straw_grass"),
    (re.compile(r"\b(miscanthus\s+\w+|miscanthus)\b", re.I), "Miscanthus spp.", "Miscanthus", "cereal_straw_grass"),
    (re.compile(r"\b(panicum\s+virgatum|switchgrass)\b", re.I), "Panicum virgatum", "Switchgrass", "cereal_straw_grass"),
    (re.compile(r"\b(gossypium\s+\w+|cotton\s+stalk|cotton\s+linter)\b", re.I), "Gossypium spp.", "Cotton", "cereal_straw_grass"),
    (re.compile(r"\b(helianthus\s+annuus|sunflower\s+(?:stalk|husk|seed\s+hull))\b", re.I), "Helianthus annuus", "Sunflower", "cereal_straw_grass"),
    (re.compile(r"\b(cannabis\s+sativa|hemp\s+(?:fiber|fibre|hurd|shiv|stalk))\b", re.I), "Cannabis sativa", "Hemp", "bast_leaf_fiber"),
    (re.compile(r"\b(linum\s+usitatissimum|flax\s+(?:fiber|fibre|shiv|straw))\b", re.I), "Linum usitatissimum", "Flax", "bast_leaf_fiber"),
    (re.compile(r"\b(corchorus\s+\w+|jute\s+(?:fiber|fibre))\b", re.I), "Corchorus spp.", "Jute", "bast_leaf_fiber"),
    (re.compile(r"\b(hibiscus\s+cannabinus|kenaf)\b", re.I), "Hibiscus cannabinus", "Kenaf", "bast_leaf_fiber"),
    (re.compile(r"\b(agave\s+sisalana|sisal)\b", re.I), "Agave sisalana", "Sisal", "bast_leaf_fiber"),
    (re.compile(r"\b(musa\s+\w+|banana\s+(?:fiber|fibre|pseudostem|peel))\b", re.I), "Musa spp.", "Banana", "bast_leaf_fiber"),
    (re.compile(r"\b(pistacia\s+vera|pistachio\s+shell)\b", re.I), "Pistacia vera", "Pistachio", "nutshell_fruit_stone"),
    (re.compile(r"\b(corylus\s+avellana|hazelnut\s+shell)\b", re.I), "Corylus avellana", "Hazelnut", "nutshell_fruit_stone"),
    (re.compile(r"\b(juglans\s+regia|walnut\s+shell)\b", re.I), "Juglans regia", "Walnut", "nutshell_fruit_stone"),
    (re.compile(r"\b(prunus\s+dulcis|almond\s+(?:shell|hull))\b", re.I), "Prunus dulcis", "Almond", "nutshell_fruit_stone"),
    (re.compile(r"\b(arachis\s+hypogaea|peanut\s+shell|groundnut\s+shell)\b", re.I), "Arachis hypogaea", "Peanut", "nutshell_fruit_stone"),
    (re.compile(r"\b(cocos\s+nucifera|coconut\s+(?:shell|husk|coir))\b", re.I), "Cocos nucifera", "Coconut", "nutshell_fruit_stone"),
    (re.compile(r"\b(elaeis\s+guineensis|oil\s+palm|palm\s+kernel\s+shell|empty\s+fruit\s+bunch)\b", re.I), "Elaeis guineensis", "Oil palm", "nutshell_fruit_stone"),
    (re.compile(r"\b(olea\s+europaea|olive\s+(?:pomace|stone|pit|mill|pruning))\b", re.I), "Olea europaea", "Olive", "nutshell_fruit_stone"),
    (re.compile(r"\b(coffea\s+\w+|coffee\s+(?:husk|grounds|silverskin))\b", re.I), "Coffea spp.", "Coffee", "agro_pomace_husk"),
    (re.compile(r"\b(citrus\s+\w+|orange\s+peel|lemon\s+peel|citrus\s+peel)\b", re.I), "Citrus spp.", "Citrus", "agro_pomace_husk"),
    (re.compile(r"\b(vitis\s+vinifera|grape\s+(?:pomace|marc|vine))\b", re.I), "Vitis vinifera", "Grape", "agro_pomace_husk"),
    (re.compile(r"\b(malus\s+domestica|apple\s+pomace)\b", re.I), "Malus domestica", "Apple", "agro_pomace_husk"),
]

PLANT_PART_PATTERNS: List[Tuple[str, re.Pattern]] = [
    ("shell", re.compile(r"\b(nutshell|nut\s+shell|pistachio\s+shell|hazelnut\s+shell|walnut\s+shell|almond\s+shell|coconut\s+shell|peanut\s+shell|palm\s+kernel\s+shell|pecan\s+shell)\b", re.I)),
    ("stone", re.compile(r"\b(olive\s+stone|peach\s+stone|apricot\s+stone|cherry\s+stone|fruit\s+stone|date\s+pit)\b", re.I)),
    ("husk", re.compile(r"\b(rice\s+husk|rice\s+hull|oat\s+hull|oat\s+husk|coffee\s+husk|cocoa\s+husk|coconut\s+husk|almond\s+hull)\b", re.I)),
    ("pomace", re.compile(r"\b(olive\s+pomace|grape\s+pomace|apple\s+pomace|tomato\s+pomace|spent\s+coffee|brewer.?s\s+spent|sugar\s+beet\s+pulp|citrus\s+peel|orange\s+peel|bagasse)\b", re.I)),
    ("straw", re.compile(r"\b(straw|stover)\b", re.I)),
    ("stalk", re.compile(r"\b(stalk|corncob|corn\s+cob|stem|culm)\b", re.I)),
    ("fiber", re.compile(r"\b(bast\s+fib(?:er|re)|natural\s+fib(?:er|re)|flax\s+fib(?:er|re)|hemp\s+fib(?:er|re)|jute|sisal|coir|ramie|kenaf|banana\s+fib(?:er|re))\b", re.I)),
    ("bark", re.compile(r"\b(bark)\b", re.I)),
    ("leaf", re.compile(r"\b(leaf|leaves|needle|needles|frond)\b", re.I)),
    ("isolated_polymer", re.compile(r"\b(microcrystalline\s+cellulose|nanocellulose|cellulose\s+nanocrystal|kraft\s+lignin|organosolv\s+lignin|milled\s+wood\s+lignin|alkali\s+lignin|soda\s+lignin|xylan|pectin|holocellulose)\b", re.I)),
    ("wood", re.compile(r"\b(wood|sawdust|xylem|sapwood|heartwood|timber|chip)\b", re.I)),
]

THERMAL_TEMP_RE = re.compile(
    r"(?:pyrolys\w*|torref\w*|hydrochar|hydrothermal|carboniz\w*|heat[- ]treat\w*|calcined|charred|anneal\w*|thermal\w*\s+modif\w*)"
    r"[^.;]{0,65}?\b([1-9]\d{2}|1000|1100|1200)\s*(?:°\s*C|º\s*C|\u00b0C|deg\s*C)\b",
    re.I,
)


def detect_sampling_mode_v3(full_article_text: str) -> str:
    has_diam = bool(ATR_DIAMOND_RE.search(full_article_text))
    has_znse = bool(ATR_ZNSE_RE.search(full_article_text))
    has_ge = bool(ATR_GE_RE.search(full_article_text))
    has_atr = has_diam or has_znse or has_ge or bool(ATR_ANY_RE.search(full_article_text))
    has_kbr = bool(KBR_RE.search(full_article_text))
    has_drifts = bool(DRIFTS_RE.search(full_article_text))
    has_pas = bool(PAS_RE.search(full_article_text))
    has_trans = bool(TRANS_FILM_RE.search(full_article_text))

    atr_label = "ATR-Diamond" if has_diam else ("ATR-ZnSe" if has_znse else ("ATR-Ge" if has_ge else "ATR"))
    modes: List[str] = []
    if has_atr:
        modes.append(atr_label)
    if has_kbr:
        modes.append("KBr")
    if has_drifts:
        modes.append("DRIFTS")
    if has_pas:
        modes.append("PAS")
    if not modes and has_trans:
        modes.append("Transmission-Film")

    if len(modes) == 1:
        return modes[0]
    if len(modes) > 1:
        return "mixed_" + "_".join(modes[:2])
    return "unspecified"


def extract_taxonomy_v3(title_abs: str, feedstock_class: str) -> Dict[str, Any]:
    species_latin = None
    common_name = None
    for pat, latin, common, _cls in SPECIES_CATALOG:
        if pat.search(title_abs):
            species_latin = latin
            common_name = common
            break
    plant_part = "whole_biomass"
    for part, pat in PLANT_PART_PATTERNS:
        if pat.search(title_abs):
            plant_part = part
            break
    temps = [float(m.group(1)) for m in THERMAL_TEMP_RE.finditer(title_abs) if 120.0 <= float(m.group(1)) <= 1200.0]
    temp_c = round(max(temps), 1) if temps else None
    return {
        "species_latin": species_latin,
        "common_name_en": common_name,
        "plant_part": plant_part,
        "temp_c": temp_c,
    }


def parse_article_v3(article: ET.Element) -> Optional[Dict[str, Any]]:
    rec = base.parse_article_xml(article)
    if rec is None:
        return None
    # Re-evaluate sampling_mode using the ENTIRE article (body + floats + abstract)
    full_txt = base.clean_text(article)
    rec["sampling_mode"] = detect_sampling_mode_v3(full_txt)

    title_abs = rec["title"] + " " + base.clean_text(article.find(".//front/article-meta/abstract"))
    tax = extract_taxonomy_v3(title_abs, rec["feedstock_class"])
    rec["species_latin"] = tax["species_latin"]
    rec["common_name_en"] = tax["common_name_en"]
    rec["plant_part"] = tax["plant_part"]
    rec["temp_c"] = tax["temp_c"]

    # Re-evaluate diamond-ATR misassignment exemption if mode became KBr
    if rec["sampling_mode"] == "KBr":
        rec["misassignments"] = [
            m for m in rec.get("misassignments", [])
            if m.get("rule_code") != "MIS_DIAMOND_ATR_2PHONON"
        ]
        rec["misassignment_count"] = len(rec["misassignments"])
    return rec


def fetch_new_pmc_batches(existing_pmcids: Set[str]) -> List[Path]:
    NEW_CACHE.mkdir(parents=True, exist_ok=True)
    new_ids: List[str] = []
    seen: Set[str] = set(existing_pmcids)
    q_stats: Dict[str, int] = {}

    for qname, qterm, retmax in NEW_QUERIES:
        try:
            ids = base.esearch_pmc(qterm, retmax)
            added = 0
            for pid in ids:
                if pid not in seen:
                    seen.add(pid)
                    new_ids.append(pid)
                    added += 1
            q_stats[qname] = added
            print("  esearch %-35s -> %d returned, %d new" % (qname, len(ids), added), flush=True)
            time.sleep(0.35)
        except Exception as exc:
            print("  esearch %-35s ERR: %s" % (qname, exc), flush=True)

    print("Total NEW PMC IDs to fetch: %d" % len(new_ids), flush=True)
    batch_files: List[Path] = []
    batch_size = 25
    for idx in range(0, len(new_ids), batch_size):
        chunk = new_ids[idx: idx + batch_size]
        bfile = NEW_CACHE / ("v3_batch_%04d.xml" % (idx // batch_size))
        if not bfile.exists():
            url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="
                + ",".join(chunk)
                + "&retmode=xml"
            )
            try:
                raw = base.http_get(url, retries=3)
                bfile.write_bytes(raw)
                time.sleep(0.4)
            except Exception as exc:
                print("  efetch batch %d ERR: %s" % (idx // batch_size, exc), flush=True)
                continue
        batch_files.append(bfile)
    return batch_files


def main() -> None:
    NEW_CACHE.mkdir(parents=True, exist_ok=True)
    all_xml_files: List[Path] = []
    existing_pmcids: Set[str] = set()

    if OLD_CACHE.exists():
        old_files = sorted(OLD_CACHE.glob("*.xml"))
        all_xml_files.extend(old_files)
        print("Scanning %d existing cached XML batches..." % len(old_files), flush=True)
        for xf in old_files:
            try:
                raw = xf.read_text(encoding="utf-8", errors="ignore")
                for m in re.finditer(r'pub-id-type="pmcid?"[^>]*>(?:PMC)?(\d+)<', raw):
                    existing_pmcids.add(m.group(1))
            except Exception:
                pass
    print("Known cached PMC IDs: %d" % len(existing_pmcids), flush=True)

    # Check if v3_batch_*.xml already cached locally; if not, fetch fresh non-MDPI/mineral batches
    existing_v3 = sorted(NEW_CACHE.glob("v3_batch_*.xml"))
    if existing_v3:
        print("Reusing %d already-fetched v3 XML batches in %s" % (len(existing_v3), NEW_CACHE), flush=True)
        all_xml_files.extend(existing_v3)
    else:
        new_files = fetch_new_pmc_batches(existing_pmcids)
        all_xml_files.extend(new_files)

    papers_by_doi: Dict[str, Dict[str, Any]] = {}
    scanned = 0
    for xf in all_xml_files:
        try:
            root = ET.fromstring(xf.read_bytes())
        except Exception:
            continue
        for art in root.findall(".//article"):
            scanned += 1
            rec = parse_article_v3(art)
            if rec is None:
                continue
            doi_key = rec["doi"].lower()
            prev = papers_by_doi.get(doi_key)
            if prev is None or rec["observation_count"] > prev["observation_count"]:
                papers_by_doi[doi_key] = rec

    papers = sorted(papers_by_doi.values(), key=lambda p: (p["year"], p["doi"]))
    tot_obs = sum(p["observation_count"] for p in papers)
    tot_mis = sum(p["misassignment_count"] for p in papers)

    mode_obs = Counter()
    pub_obs = Counter()
    for p in papers:
        mode_obs[p["sampling_mode"]] += p["observation_count"]
        doi = p["doi"]
        if doi.startswith("10.3390/"):
            pub = "MDPI"
        elif doi.startswith("10.1016/"):
            pub = "Elsevier"
        elif doi.startswith(("10.1007/", "10.1186/", "10.1038/")):
            pub = "SpringerNature"
        elif doi.startswith("10.1021/"):
            pub = "ACS"
        elif doi.startswith("10.1039/"):
            pub = "RSC"
        elif doi.startswith("10.1371/"):
            pub = "PLOS"
        elif doi.startswith("10.3389/"):
            pub = "Frontiers"
        elif doi.startswith("10.1002/") or doi.startswith("10.1111/"):
            pub = "Wiley"
        else:
            pub = "Other"
        pub_obs[pub] += p["observation_count"]

    out = {
        "harvested_at_utc": datetime.now(timezone.utc).isoformat(),
        "unique_articles_scanned": scanned,
        "active_scie_papers_with_tables": len(papers),
        "total_verified_observations": tot_obs,
        "total_quarantined_misassignments": tot_mis,
        "sampling_mode_obs_distribution": mode_obs.most_common(),
        "publisher_obs_distribution": pub_obs.most_common(),
        "papers": papers,
    }
    OUT_JSON.write_text(json.dumps(out, ensure_ascii=False), encoding="utf-8")
    print("\n=== PMC v3 REBALANCE HARVEST COMPLETE ===")
    print("  Articles scanned:", scanned)
    print("  Active-SCIE papers with FTIR tables:", len(papers))
    print("  Total verbatim observations:", tot_obs)
    print("  Total quarantined misassignments:", tot_mis)
    unspec = mode_obs.get("unspecified", 0)
    print("  Unspecified sampling_mode obs: %d / %d (%.1f%%)" % (unspec, tot_obs, 100.0 * unspec / max(1, tot_obs)))
    print("  By sampling_mode (obs):", mode_obs.most_common(10))
    print("  By publisher (obs):", pub_obs.most_common(10))


if __name__ == "__main__":
    main()
