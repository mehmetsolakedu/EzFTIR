"""Mega Active-SCIE PMC v4 Wave 2 Harvester for EZFTIR DB v4.0 (Target: 15,000-30,000+ Verbatim Observations).

Fixes two critical recall bottlenecks discovered in Wave 1:
  1. True article-meta PMCID deduplication (NOT regexing <ref-list> cited PMCIDs, which previously
     falsely skipped ~40,000 highly-cited biomass FTIR articles!).
  2. Plural-aware & biopolymer-aware BIOMASS_POSITIVE_RE (recovering 'corn stalks', 'walnut shells',
     'rice husks', 'lignins', 'hemicelluloses', 'fruit pomace', etc.) while maintaining STRICT
     OFF_TOPIC_TITLE_RE / OFF_TOPIC_CAPTION_RE purity (ZERO plastics, algae, manure, coal, biomedical,
     Raman-only, retracted) and 100% strictly audited active Web of Science SCIE journals (ZERO ESCI,
     ZERO delisted/on-hold).
  3. Table-targeted high-precision NCBI PMC queries prioritizing non-MDPI active-SCIE flagships and
     biomass-ash / carbonate / mineral bands (BIO25, BIO56, BIO91, BIO95) alongside comprehensive
     lignocellulosic feedstock & thermochemical classes.

Zero external dependencies (Python 3.9+ stdlib).
"""

import json
import re
import sys
import time
import urllib.parse
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import harvest_pmc_scie_ftir as base
import harvest_pmc_v3_rebalance as v3
import harvest_pmc_v3_nonmdpi_wave2 as w2

# Strictly verified active Web of Science SCIE journals ONLY (ZERO ESCI, ZERO delisted/on-hold)
STRICT_EXTRA_SCIE_JOURNALS: Set[str] = {
    # Multidisciplinary & OA SCIE flagships
    "scientific reports",
    "plos one",
    "nature communications",
    "communications chemistry",
    "communications materials",
    "npj materials degradation",
    "royal society open science",
    "peerj",
    "proceedings of the national academy of sciences of the united states of america",
    "philosophical transactions. series a, mathematical, physical, and engineering sciences",
    "philosophical transactions of the royal society a: mathematical, physical and engineering sciences",
    # ACS / RSC / Springer / Wiley / Elsevier / Frontiers active SCIE
    "acs omega",
    "acs applied bio materials",
    "acs applied nano materials",
    "acs biomaterials science & engineering",
    "acs biomaterials science and engineering",
    "environmental science & technology letters",
    "environmental science and technology letters",
    "journal of agricultural and food chemistry",
    "industrial & engineering chemistry research",
    "rsc advances",
    "sustainable energy & fuels",
    "sustainable energy and fuels",
    "journal of materials chemistry a",
    "new journal of chemistry",
    "physical chemistry chemical physics",
    "chemcomm",
    "chemical communications",
    "environmental science: nano",
    "environmental science: water research & technology",
    "chemistryopen",
    "biofuels, bioproducts and biorefining",
    "european polymer journal",
    "macromolecules",
    "biopolymers",
    "starch - starke",
    "starch/starke",
    "macromolecular materials and engineering",
    "macromolecular chemistry and physics",
    "journal of applied polymer science",
    "polymer degradation and stability",
    "journal of polymers and the environment",
    "journal of polymer research",
    "iranian polymer journal",
    "express polymer letters",
    "biomass conversion and biorefinery",
    "waste and biomass valorization",
    "bioenergy research",
    "journal of wood science",
    "journal of wood chemistry and technology",
    "european journal of wood and wood products",
    "cellulose chemistry and technology",
    "wood research",
    "annals of forest science",
    "forest ecology and management",
    "agricultural and forest meteorology",
    "science of the total environment",
    "environmental research",
    "environmental pollution",
    "fuel processing technology",
    "chemical engineering journal",
    "journal of environmental chemical engineering",
    "journal of cleaner production",
    "journal of hazardous materials",
    "journal of environmental sciences",
    "sustainable chemistry and pharmacy",
    "journal of supercritical fluids",
    "applied surface science",
    "colloids and surfaces a: physicochemical and engineering aspects",
    "microporous and mesoporous materials",
    "separation and purification technology",
    "journal of thermal analysis and calorimetry",
    "thermochimica acta",
    "analytical and bioanalytical chemistry",
    "talanta",
    "analytica chimica acta",
    "food research international",
    "innovative food science & emerging technologies",
    "postharvest biology and technology",
    "journal of cereal science",
    "food technology and biotechnology",
    "industrial crops and products",
    "plant cell",
    "the plant cell",
    "plant science",
    "physiologia plantarum",
    "botany",
    "journal of plant physiology",
    "plant phenomics",
    "soil biology & biochemistry",
    "soil biology and biochemistry",
    "journal of soil science and plant nutrition",
    "organic geochemistry",
    "biodegradation",
    "enzyme and microbial technology",
    "journal of biotechnology",
    "clean technologies and environmental policy",
    "environmental monitoring and assessment",
    "water, air, & soil pollution",
    "journal of material cycles and waste management",
    "international journal of environmental science and technology",
    "arabian journal of chemistry",
    "journal of saudi chemical society",
    "frontiers in microbiology",
    "frontiers in molecular biosciences",
    "international journal of analytical chemistry",
    # MDPI active SCIE ONLY (verified in Master Journal List SCIE; excludes ESCI titles)
    "horticulturae",
    "crystals",
    "chemosensors",
    "journal of functional biomaterials",
    "international journal of molecular sciences",
    "metabolites",
    "biology",
    "cells",
    "toxins",
    "journal of fungi",
}
STRICT_EXTRA_SCIE_JOURNALS -= base.BLOCKED_JOURNALS
base.ACTIVE_SCIE_JOURNALS |= STRICT_EXTRA_SCIE_JOURNALS

# Plural-aware & biopolymer-aware lignocellulosic biomass positive matcher
IMPROVED_BIOMASS_POSITIVE_RE = re.compile(
    r"\b("
    r"lignocellulos\w*|biomass\w*|softwood\w*|hardwood\w*|wood\s+flour|sawdust|wood\s+chip\w*|wood\s+bark|wood\s+pulp|woody|"
    r"lignin\w*|hemicellulos\w*|holocellulos\w*|nanocellulos\w*|microcrystalline\s+cellulose|cellulose\s+nanocrystal\w*|cellulose\s+nanofib\w*|"
    r"xylan\w*|arabinoxylan\w*|glucuronoxylan\w*|glucomannan\w*|xyloglucan\w*|pectin\w*|suberin|plant\s+cell\s+wall\w*|"
    r"pine|pinus|spruce|picea|fir\b|cedar|larch|oak\b|quercus|beech|fagus|poplar|populus|eucalypt\w*|birch|betula|willow|salix|maple|acacia|chestnut|teak|bamboo|phyllostachys|ash\s+wood|lime\s+wood|rubberwood|aspen|alder|"
    r"wheat\s+straw\w*|rice\s+straw\w*|rice\s+husk\w*|rice\s+hull\w*|barley\s+straw\w*|oat\s+straw\w*|oat\s+hull\w*|rye\s+straw\w*|triticale\s+straw\w*|rapeseed\s+straw\w*|soybean\s+straw\w*|"
    r"corn\s+stover\w*|corn\s*cob\w*|corn\s+stalk\w*|maize\s+stalk\w*|maize\s+stover\w*|sugarcane\s+bagasse|bagasse|miscanthus|switchgrass|sorghum|"
    r"cotton\s+stalk\w*|cotton\s+linter\w*|sunflower\s+stalk\w*|sunflower\s+husk\w*|tobacco\s+stalk\w*|wheat\s+bran\w*|oat\s+bran\w*|spelt\s+bran\w*|"
    r"hemp|flax|kenaf|jute|sisal|coir|ramie|abaca|kapok|banana\s+(?:fiber|fibre|pseudostem|trunk|peel)\w*|pineapple\s+leaf|lignocellulosic\s+fib(?:er|re)\w*|bast\s+fib(?:er|re)\w*|natural\s+fib(?:er|re)\w*|"
    r"pistachio\s+shell\w*|hazelnut\s+shell\w*|walnut\s+shell\w*|almond\s+shell\w*|almond\s+hull\w*|peanut\s+shell\w*|groundnut\s+shell\w*|pecan\s+shell\w*|macadamia\s+shell\w*|coconut\s+shell\w*|coconut\s+husk\w*|nut\s*shell\w*|"
    r"palm\s+kernel\s+shell\w*|empty\s+fruit\s+bunch\w*|oil\s+palm|date\s+palm|date\s+pit\w*|olive\s+pomace|olive\s+stone\w*|olive\s+mill|olive\s+pruning\w*|peach\s+stone\w*|apricot\s+stone\w*|cherry\s+stone\w*|"
    r"coffee\s+husk\w*|spent\s+coffee|coffee\s+grounds?|coffee\s+silverskin|cocoa\s+husk\w*|citrus\s+peel\w*|orange\s+peel\w*|lemon\s+peel\w*|pomelo\s+peel\w*|pomegranate\s+peel\w*|"
    r"grape\s+pomace|apple\s+pomace|raspberry\s+pomace|blackcurrant\s+pomace|berry\s+pomace|tomato\s+pomace|fruit\s+pomace|tea\s+waste|sugar\s+beet\s+pulp|brewer.?s\s+spent|"
    r"biochar\w*|hydrochar\w*|pyrochar\w*|torref\w+|wood\s+charcoal|charcoal|biomass\s+ash|wood\s+ash|rice\s+husk\s+ash"
    r")\b",
    re.IGNORECASE,
)
base.BIOMASS_POSITIVE_RE = IMPROVED_BIOMASS_POSITIVE_RE

# Also add extra off-topic guards against non-biomass metallic nanoparticles / fungal-only / synthetic foams
EXTRA_OFF_TOPIC_RE = re.compile(
    r"\b("
    r"zno\s+nanoparticle\w*|silver\s+nanoparticle\w*|agnp\w*|gold\s+nanoparticle\w*|au\s+nanoparticle\w*|"
    r"tio2\s+nanoparticle\w*|fe3o4\s+nanoparticle\w*|magnetic\s+nanoparticle\w*|quantum\s+dot\w*|"
    r"porcelain|ceramic\s+restoration|acrylic\s+resin|3d[- ]dlp|photopolymer|"
    r"cellulose\s+nitrate\w*|nitrocellulose|gunpowder|propellant|"
    r"asphalt\s+binder|sbs\s+modified\s+asphalt|bitumen\s+aging|"
    r"rose\s+petal\w*|flower\s+petal\w*|edible\s+floral|cosmetic\s+cream"
    r")\b",
    re.IGNORECASE,
)

OLD_CACHE_V2 = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
OLD_CACHE_V3 = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
MEGA_DIR = ROOT / "qa" / "v40_mega_db"
MEGA_CACHE = MEGA_DIR / "pmc_v4_cache"
OUT_JSON = MEGA_DIR / "pmc_harvest_v4.json"

# High-precision table-targeted queries (prioritizing NON-MDPI active-SCIE flagships first!)
WAVE2_QUERIES: List[Tuple[str, str, int]] = [
    (
        "w2_nonmdpi_scirep_plos_acs_rsc",
        '("Sci Rep"[Journal] OR "PLoS One"[Journal] OR "ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR '
        '"RSC Adv"[Journal] OR "Green Chem"[Journal] OR "R Soc Open Sci"[Journal] OR "PeerJ"[Journal] OR '
        '"Nat Commun"[Journal] OR "Commun Chem"[Journal] OR "J Agric Food Chem"[Journal] OR "Biomacromolecules"[Journal] OR '
        '"Energy Fuels"[Journal] OR "Ind Eng Chem Res"[Journal] OR "Environ Sci Technol"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4" OR "Table 5") '
        'AND ("wavenumber" OR "cm-1") AND ("stretching" OR "vibration" OR "assignment") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "hydrochar" OR "biomass" OR "wood" OR "straw" OR "husk" OR "bagasse" OR "bamboo" OR "shell")',
        2500,
    ),
    (
        "w2_nonmdpi_springer_frontiers_wiley",
        '("Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR "Eur J Wood Wood Prod"[Journal] OR '
        '"J Wood Sci"[Journal] OR "Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR '
        '"Biomass Convers Biorefin"[Journal] OR "Waste Biomass Valorization"[Journal] OR "Bioenergy Res"[Journal] OR '
        '"Environ Sci Pollut Res Int"[Journal] OR "Bioresour Bioprocess"[Journal] OR "Front Plant Sci"[Journal] OR '
        '"Front Chem"[Journal] OR "Front Energy Res"[Journal] OR "Front Bioeng Biotechnol"[Journal] OR '
        '"Front Mater"[Journal] OR "Front Microbiol"[Journal] OR "ChemSusChem"[Journal] OR "GCB Bioenergy"[Journal] OR '
        '"Plant Methods"[Journal] OR "BMC Plant Biol"[Journal] OR "BMC Biotechnol"[Journal] OR "BMC Chem"[Journal] OR '
        '"3 Biotech"[Journal] OR "AMB Express"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4" OR "Table 5") '
        'AND ("wavenumber" OR "cm-1") AND ("stretching" OR "vibration" OR "assignment") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "hydrochar" OR "biomass" OR "wood" OR "straw" OR "husk" OR "bagasse" OR "bamboo")',
        2500,
    ),
    (
        "w2_ash_carbonate_portlandite_silica",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("wavenumber" OR "cm-1") '
        'AND ("biomass" OR "biochar" OR "wood ash" OR "biomass ash" OR "rice husk" OR "straw" OR "shell" OR "lignocellulosic") '
        'AND ("calcite" OR "aragonite" OR "dolomite" OR "portlandite" OR "carbonate" OR "CaCO3" OR "Ca(OH)2" OR "Si-O-Si" OR "silica" OR "oxalate" OR "1425" OR "875" OR "855" OR "728" OR "3644")',
        1200,
    ),
    (
        "w2_wood_lignin_table_exact",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("wavenumber" OR "cm-1") AND ("stretching" AND ("bending" OR "vibration" OR "aromatic")) '
        'AND ("wood"[Title/Abstract] OR "softwood"[Title/Abstract] OR "hardwood"[Title/Abstract] OR "lignin"[Title/Abstract] OR '
        '"sawdust"[Title/Abstract] OR "pine"[Title/Abstract] OR "spruce"[Title/Abstract] OR "oak"[Title/Abstract] OR '
        '"beech"[Title/Abstract] OR "poplar"[Title/Abstract] OR "eucalyptus"[Title/Abstract] OR "birch"[Title/Abstract] OR "bamboo"[Title/Abstract])',
        2200,
    ),
    (
        "w2_straw_husk_bagasse_fiber_table",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("wavenumber" OR "cm-1") AND ("stretching" AND ("bending" OR "vibration" OR "assignment")) '
        'AND ("straw"[Title/Abstract] OR "husk"[Title/Abstract] OR "bagasse"[Title/Abstract] OR "stover"[Title/Abstract] OR '
        '"corncob"[Title/Abstract] OR "stalk"[Title/Abstract] OR "hemp"[Title/Abstract] OR "flax"[Title/Abstract] OR '
        '"jute"[Title/Abstract] OR "sisal"[Title/Abstract] OR "kenaf"[Title/Abstract] OR "coir"[Title/Abstract] OR '
        '"ramie"[Title/Abstract] OR "bast fiber"[Title/Abstract] OR "natural fiber"[Title/Abstract])',
        2000,
    ),
    (
        "w2_biochar_hydrochar_torref_ac_table",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("wavenumber" OR "cm-1") AND ("stretching" AND ("bending" OR "vibration" OR "functional groups")) '
        'AND ("biochar"[Title/Abstract] OR "hydrochar"[Title/Abstract] OR "torrefaction"[Title/Abstract] OR '
        '"torrefied"[Title/Abstract] OR "activated carbon"[Title/Abstract] OR "charcoal"[Title/Abstract] OR "pyrolysis"[Title/Abstract]) '
        'AND ("biomass" OR "wood" OR "straw" OR "husk" OR "shell" OR "bagasse" OR "bamboo" OR "lignocellulosic")',
        2200,
    ),
    (
        "w2_shells_stones_pomace_peel_table",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("wavenumber" OR "cm-1") AND ("stretching" AND ("bending" OR "vibration" OR "assignment")) '
        'AND ("nutshell"[Title/Abstract] OR "walnut"[Title/Abstract] OR "hazelnut"[Title/Abstract] OR "pistachio"[Title/Abstract] OR '
        '"almond"[Title/Abstract] OR "peanut shell"[Title/Abstract] OR "coconut shell"[Title/Abstract] OR "palm kernel"[Title/Abstract] OR '
        '"olive pomace"[Title/Abstract] OR "olive stone"[Title/Abstract] OR "coffee"[Title/Abstract] OR "citrus peel"[Title/Abstract] OR '
        '"orange peel"[Title/Abstract] OR "grape pomace"[Title/Abstract] OR "apple pomace"[Title/Abstract] OR "tea waste"[Title/Abstract] OR "sugar beet pulp"[Title/Abstract])',
        1400,
    ),
    (
        "w2_cellulose_xylan_pectin_pretreat_table",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("wavenumber" OR "cm-1") AND ("stretching" AND ("bending" OR "glycosidic" OR "crystallinity")) '
        'AND ("nanocellulose"[Title/Abstract] OR "microcrystalline cellulose"[Title/Abstract] OR "cellulose nanocrystal"[Title/Abstract] OR '
        '"hemicellulose"[Title/Abstract] OR "xylan"[Title/Abstract] OR "pectin"[Title/Abstract] OR "holocellulose"[Title/Abstract] OR '
        '"kraft lignin"[Title/Abstract] OR "organosolv"[Title/Abstract] OR "alkali pretreatment"[Title/Abstract] OR '
        '"steam explosion"[Title/Abstract] OR "deep eutectic"[Title/Abstract] OR "ionic liquid"[Title/Abstract])',
        1800,
    ),
]


def esearch_paginated(term: str, max_ids: int) -> List[str]:
    out: List[str] = []
    retstart = 0
    page = 500
    while retstart < max_ids:
        take = min(page, max_ids - retstart)
        params = urllib.parse.urlencode({
            "db": "pmc",
            "term": term,
            "retstart": str(retstart),
            "retmax": str(take),
            "retmode": "json",
            "sort": "relevance",
        })
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{params}"
        data = json.loads(base.http_get(url, retries=3).decode("utf-8"))
        idlist = [str(x) for x in data.get("esearchresult", {}).get("idlist", [])]
        if not idlist:
            break
        out.extend(idlist)
        if len(idlist) < take:
            break
        retstart += take
        time.sleep(0.35)
    return out


def extract_true_article_pmcids(xml_files: List[Path]) -> Set[str]:
    """Extract ONLY true <front><article-meta><article-id pub-id-type="pmc|pmcid"> IDs (never <ref-list>!)."""
    true_ids: Set[str] = set()
    for xf in xml_files:
        try:
            root = ET.fromstring(xf.read_bytes())
        except Exception:
            continue
        for art in root.findall(".//article"):
            for aid in art.findall(".//front/article-meta/article-id"):
                if aid.attrib.get("pub-id-type") in ("pmc", "pmcid") and aid.text:
                    true_ids.add(re.sub(r"^PMC", "", aid.text.strip(), flags=re.I))
                    break
    return true_ids


def parse_article_v4(art: ET.Element) -> Optional[Dict[str, Any]]:
    t_el = art.find(".//front/article-meta/title-group/article-title")
    title = base.clean_text(t_el)
    if EXTRA_OFF_TOPIC_RE.search(title):
        return None
    rec = v3.parse_article_v3(art)
    if rec is None:
        return None
    full_txt = base.clean_text(art)
    if w2.CTX_TGFTIR_RE.search(rec["title"]) and rec["sampling_mode"] == "unspecified":
        return None
    rec["sampling_mode"] = w2.detect_sampling_mode_v3_plus(full_txt)
    if rec["sampling_mode"] == "KBr":
        rec["misassignments"] = [
            m for m in rec.get("misassignments", [])
            if m.get("rule_code") != "MIS_DIAMOND_ATR_2PHONON" and m.get("misassignment_code") != "MIS_DIAMOND_ATR_2PHONON"
        ]
        rec["misassignment_count"] = len(rec["misassignments"])
    return rec


def main() -> None:
    MEGA_CACHE.mkdir(parents=True, exist_ok=True)
    cache_only = "--cache-only" in sys.argv

    # 1. Index TRUE cached article PMCIDs across v2, v3, and v4 caches (NEVER <ref-list>!)
    all_xml: List[Path] = []
    for d in (OLD_CACHE_V2, OLD_CACHE_V3, MEGA_CACHE):
        if d.exists():
            all_xml.extend(sorted(d.glob("*.xml")))
    existing_pmcids = extract_true_article_pmcids(all_xml)
    print(f"Existing cached XML batches: {len(all_xml)} (TRUE cached article PMCIDs: {len(existing_pmcids)})", flush=True)

    # 2. Discover & fetch Wave 2 new PMC IDs (resumable per batch file!)
    if not cache_only:
        id_manifest = MEGA_DIR / "wave2_pmcids.json"
        if id_manifest.exists():
            new_ids = json.loads(id_manifest.read_text(encoding="utf-8"))
            print(f"Loaded {len(new_ids)} Wave-2 PMC IDs from manifest", flush=True)
        else:
            new_ids = []
            seen = set(existing_pmcids)
            for qname, qterm, max_n in WAVE2_QUERIES:
                try:
                    ids = esearch_paginated(qterm, max_n)
                    added = 0
                    for pid in ids:
                        if pid not in seen:
                            seen.add(pid)
                            new_ids.append(pid)
                            added += 1
                    print(f"  esearch {qname:42s} -> {len(ids):4d} returned, {added:4d} new", flush=True)
                except Exception as exc:
                    print(f"  esearch {qname:42s} ERR: {exc}", flush=True)

            # Cap at 8,000 highest-relevance new table-targeted articles (~160 fast batches)
            MAX_FETCH = 8000
            if len(new_ids) > MAX_FETCH:
                print(f"Total new Wave-2 PMC IDs discovered: {len(new_ids)} (fetching top {MAX_FETCH})", flush=True)
                new_ids = new_ids[:MAX_FETCH]
            else:
                print(f"Total new Wave-2 PMC IDs to fetch: {len(new_ids)}", flush=True)
            id_manifest.write_text(json.dumps(new_ids), encoding="utf-8")

        batch_size = 50
        total_batches = (len(new_ids) + batch_size - 1) // batch_size
        fetched_now = 0
        for bi, idx in enumerate(range(0, len(new_ids), batch_size)):
            chunk = new_ids[idx: idx + batch_size]
            bfile = MEGA_CACHE / f"w2_batch_{bi:04d}.xml"
            if not bfile.exists():
                url = (
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="
                    + ",".join(chunk)
                    + "&retmode=xml"
                )
                try:
                    raw = base.http_get(url, retries=3)
                    bfile.write_bytes(raw)
                    fetched_now += 1
                except Exception as exc:
                    print(f"  efetch w2 batch {bi + 1}/{total_batches} ERR: {exc}", flush=True)
                time.sleep(0.36)
            if bfile.exists():
                all_xml.append(bfile)
            if (bi + 1) % 20 == 0 or (bi + 1) == total_batches:
                print(
                    f"  wave2 progress: {bi + 1}/{total_batches} batches "
                    f"({min(len(new_ids), (bi + 1) * batch_size)}/{len(new_ids)} articles, newly fetched={fetched_now})",
                    flush=True,
                )

    # 3. Parse ALL cached XML batches cleanly
    all_xml = sorted(set(all_xml))
    print(f"Parsing {len(all_xml)} total XML batch files with strict SCIE + v4 parser...", flush=True)
    papers_by_doi: Dict[str, Dict[str, Any]] = {}
    scanned = 0
    seen_art_pmc: Set[str] = set()
    for xf in all_xml:
        try:
            root = ET.fromstring(xf.read_bytes())
        except Exception:
            continue
        for art in root.findall(".//article"):
            pmcid = ""
            for aid in art.findall(".//front/article-meta/article-id"):
                if aid.attrib.get("pub-id-type") in ("pmc", "pmcid") and aid.text:
                    pmcid = re.sub(r"^PMC", "", aid.text.strip(), flags=re.I)
                    break
            if pmcid and pmcid in seen_art_pmc:
                continue
            if pmcid:
                seen_art_pmc.add(pmcid)
            scanned += 1
            rec = parse_article_v4(art)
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
    j_set = set()
    for p in papers:
        j_set.add(p["journal"])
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
        elif doi.startswith(("10.1002/", "10.1111/")):
            pub = "Wiley"
        else:
            pub = "Other"
        pub_obs[pub] += p["observation_count"]

    out = {
        "harvested_at_utc": datetime.now(timezone.utc).isoformat(),
        "unique_articles_scanned": scanned,
        "active_scie_papers_with_tables": len(papers),
        "unique_journals_in_pmc": len(j_set),
        "total_verified_observations": tot_obs,
        "total_quarantined_misassignments": tot_mis,
        "sampling_mode_obs_distribution": mode_obs.most_common(),
        "publisher_obs_distribution": pub_obs.most_common(),
        "papers": papers,
    }
    OUT_JSON.write_text(json.dumps(out, ensure_ascii=False), encoding="utf-8")
    unspec = mode_obs.get("unspecified", 0)
    mdpi = pub_obs.get("MDPI", 0)
    print("\n=== PMC v4 WAVE-2 MEGA HARVEST COMPLETE ===")
    print("  Unique XML articles scanned:", scanned)
    print("  Active-SCIE papers with verified FTIR tables:", len(papers))
    print("  Unique active-SCIE journals:", len(j_set))
    print("  Total verbatim observations:", tot_obs)
    print("  Total quarantined misassignments:", tot_mis)
    print(f"  Unspecified sampling_mode: {unspec} / {tot_obs} ({100.0 * unspec / max(1, tot_obs):.1f}%)")
    print(f"  MDPI share: {mdpi} / {tot_obs} ({100.0 * mdpi / max(1, tot_obs):.1f}%)")
    print("  By publisher (obs):", pub_obs.most_common(12))
    print("  By sampling_mode (obs):", mode_obs.most_common(10))


if __name__ == "__main__":
    main()
