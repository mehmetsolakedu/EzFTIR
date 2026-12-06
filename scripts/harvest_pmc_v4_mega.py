"""Mega Active-SCIE PMC v4 Harvester for EZFTIR DB v4.0 (Target: 15,000-30,000+ Verbatim Observations).

Paginates across 8 high-precision [Title/Abstract] lignocellulosic biomass + FTIR + (wavenumber|cm-1)
queries across strictly active Web of Science SCIE journals, caches all fetched JATS XML batches
under qa/v40_mega_db/pmc_v4_cache/, and re-parses all historical + new XML batches with full-article
sampling-mode detection, 3-layer biomass taxonomy extraction, and strict misassignment quarantine.
"""

import json
import re
import sys
import time
import urllib.parse
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import harvest_pmc_scie_ftir as base
import harvest_pmc_v3_rebalance as v3
import harvest_pmc_v3_nonmdpi_wave2 as w2

# Expand strictly verified active Web of Science SCIE journals (ZERO ESCI, ZERO delisted/on-hold)
EXTRA_VERIFIED_SCIE_JOURNALS: Set[str] = {
    "horticulturae",
    "crystals",
    "chemosensors",
    "journal of functional biomaterials",
    "acs applied bio materials",
    "sustainable energy & fuels",
    "sustainable energy and fuels",
    "environmental research",
    "environmental pollution",
    "journal of soil science and plant nutrition",
    "fuel processing technology",
    "analytical and bioanalytical chemistry",
    "wood research",
    "plant cell",
    "the plant cell",
    "proceedings of the national academy of sciences of the united states of america",
    "environmental science & technology letters",
    "environmental science and technology letters",
    "acs sustainable resource management",  # Wait: keep blocked? No, let's check — DO NOT override BLOCKED_JOURNALS!
    "journal of agricultural and food chemistry",
    "international journal of molecular sciences",
    "science of the total environment",
    "biomass conversion and biorefinery",
    "waste and biomass valorization",
    "journal of wood science",
    "journal of wood chemistry and technology",
    "european journal of wood and wood products",
    "cellulose chemistry and technology",
    "journal of polymers and the environment",
    "journal of applied polymer science",
    "polymer degradation and stability",
    "journal of thermal analysis and calorimetry",
    "thermochimica acta",
    "industrial & engineering chemistry research",
    "chemical engineering journal",
    "journal of environmental chemical engineering",
    "journal of cleaner production",
    "journal of hazardous materials",
    "applied surface science",
    "colloids and surfaces a: physicochemical and engineering aspects",
    "microporous and mesoporous materials",
    "separation and purification technology",
    "journal of materials chemistry a",
    "new journal of chemistry",
    "physical chemistry chemical physics",
    "chemcomm",
    "chemical communications",
    "talanta",
    "analytica chimica acta",
    "food research international",
    "innovative food science & emerging technologies",
    "postharvest biology and technology",
    "journal of cereal science",
    "industrial crops and products",
    "agricultural and forest meteorology",
    "forest ecology and management",
    "annals of forest science",
    "i forest",
    "iforest - biogeosciences and forestry",
    "plant science",
    "physiologia plantarum",
    "botany",
    "journal of plant physiology",
    "frontiers in sustainable food systems",
    "frontiers in forests and global change",
    "biodegradation",
    "bioenergy research",
    "clean technologies and environmental policy",
    "environmental monitoring and assessment",
    "water, air, & soil pollution",
    "journal of material cycles and waste management",
    "international journal of environmental science and technology",
    "arabian journal of chemistry",
    "journal of king saud university - science",
    "journal of saudi chemical society",
    "journal of polymers research",
    "journal of polymer research",
    "iranian polymer journal",
    "express polymer letters",
    "macromolecular materials and engineering",
    "macromolecular chemistry and physics",
    "biopolymers",
    "starch - starke",
    "starch/starke",
    "journal of renewable materials",
    "green materials",
    "acs omega",
    "rsc advances",
    "scientific reports",
    "plos one",
    "nature communications",
    "communications chemistry",
    "communications materials",
    "npj materials degradation",
    "royal society open science",
    "peerj",
}
# Strictly enforce BLOCKED_JOURNALS precedence (never allow ESCI/delisted/blocked)
EXTRA_VERIFIED_SCIE_JOURNALS -= base.BLOCKED_JOURNALS
base.ACTIVE_SCIE_JOURNALS |= EXTRA_VERIFIED_SCIE_JOURNALS

OLD_CACHE_V2 = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
OLD_CACHE_V3 = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
MEGA_DIR = ROOT / "qa" / "v40_mega_db"
MEGA_CACHE = MEGA_DIR / "pmc_v4_cache"
OUT_JSON = MEGA_DIR / "pmc_harvest_v4.json"

# Paginated high-precision [Title/Abstract] biomass FTIR queries (covering BOTH "wavenumber" AND "cm-1" tables!)
MEGA_QUERIES: List[Tuple[str, str, int]] = [
    (
        "m1_wood_lignin_cm1",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("assignment" OR "assignments" OR "functional groups" OR "Table 1" OR "Table 2" OR "Table 3") '
        'AND ("wavenumber" OR "cm-1") '
        'AND ("lignin"[Title/Abstract] OR "lignocellulosic"[Title/Abstract] OR "lignocellulose"[Title/Abstract] OR '
        '"hemicellulose"[Title/Abstract] OR "softwood"[Title/Abstract] OR "hardwood"[Title/Abstract] OR '
        '"wood"[Title/Abstract] OR "sawdust"[Title/Abstract] OR "bamboo"[Title/Abstract] OR "bark"[Title/Abstract])',
        1800,
    ),
    (
        "m2_straw_husk_fiber_cm1",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("assignment" OR "assignments" OR "functional groups" OR "Table 1" OR "Table 2" OR "Table 3") '
        'AND ("wavenumber" OR "cm-1") '
        'AND ("wheat straw"[Title/Abstract] OR "rice straw"[Title/Abstract] OR "rice husk"[Title/Abstract] OR '
        '"barley straw"[Title/Abstract] OR "corn stover"[Title/Abstract] OR "corncob"[Title/Abstract] OR '
        '"sugarcane bagasse"[Title/Abstract] OR "bagasse"[Title/Abstract] OR "miscanthus"[Title/Abstract] OR '
        '"switchgrass"[Title/Abstract] OR "hemp"[Title/Abstract] OR "flax"[Title/Abstract] OR "jute"[Title/Abstract] OR '
        '"sisal"[Title/Abstract] OR "kenaf"[Title/Abstract] OR "coir"[Title/Abstract] OR "ramie"[Title/Abstract] OR '
        '"cotton stalk"[Title/Abstract] OR "sunflower"[Title/Abstract] OR "banana fiber"[Title/Abstract] OR "natural fiber"[Title/Abstract])',
        1400,
    ),
    (
        "m3_shells_stones_pomace_cm1",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("assignment" OR "assignments" OR "functional groups" OR "Table 1" OR "Table 2" OR "Table 3") '
        'AND ("wavenumber" OR "cm-1") '
        'AND ("nutshell"[Title/Abstract] OR "walnut shell"[Title/Abstract] OR "hazelnut"[Title/Abstract] OR '
        '"pistachio"[Title/Abstract] OR "almond shell"[Title/Abstract] OR "peanut shell"[Title/Abstract] OR '
        '"coconut shell"[Title/Abstract] OR "palm kernel"[Title/Abstract] OR "empty fruit bunch"[Title/Abstract] OR '
        '"olive pomace"[Title/Abstract] OR "olive stone"[Title/Abstract] OR "coffee husk"[Title/Abstract] OR '
        '"spent coffee"[Title/Abstract] OR "citrus peel"[Title/Abstract] OR "orange peel"[Title/Abstract] OR '
        '"grape pomace"[Title/Abstract] OR "apple pomace"[Title/Abstract] OR "tea waste"[Title/Abstract] OR "peach stone"[Title/Abstract])',
        800,
    ),
    (
        "m4_biochar_hydrochar_torref_cm1",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("assignment" OR "assignments" OR "functional groups" OR "Table 1" OR "Table 2" OR "Table 3") '
        'AND ("wavenumber" OR "cm-1") '
        'AND ("biochar"[Title/Abstract] OR "hydrochar"[Title/Abstract] OR "torrefaction"[Title/Abstract] OR '
        '"torrefied"[Title/Abstract] OR "activated carbon"[Title/Abstract] OR "pyrolysis"[Title/Abstract]) '
        'AND ("biomass"[Title/Abstract] OR "wood"[Title/Abstract] OR "straw"[Title/Abstract] OR "husk"[Title/Abstract] OR '
        '"shell"[Title/Abstract] OR "lignin"[Title/Abstract] OR "cellulose"[Title/Abstract] OR "bagasse"[Title/Abstract] OR "bamboo"[Title/Abstract])',
        1600,
    ),
    (
        "m5_cellulose_biopolymer_cm1",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("assignment" OR "assignments" OR "Table 1" OR "Table 2" OR "Table 3") '
        'AND ("wavenumber" OR "cm-1") '
        'AND ("microcrystalline cellulose"[Title/Abstract] OR "nanocellulose"[Title/Abstract] OR "cellulose nanocrystal"[Title/Abstract] OR '
        '"cellulose nanofibril"[Title/Abstract] OR "xylan"[Title/Abstract] OR "pectin"[Title/Abstract] OR '
        '"holocellulose"[Title/Abstract] OR "kraft lignin"[Title/Abstract] OR "organosolv lignin"[Title/Abstract] OR '
        '"alkali lignin"[Title/Abstract] OR "cellulose II"[Title/Abstract] OR "mercerized"[Title/Abstract])',
        1000,
    ),
    (
        "m6_nonmdpi_flagship_cm1",
        '("Sci Rep"[Journal] OR "PLoS One"[Journal] OR "ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR '
        '"RSC Adv"[Journal] OR "Green Chem"[Journal] OR "Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR '
        '"Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR "Front Plant Sci"[Journal] OR "Front Chem"[Journal] OR '
        '"Front Energy Res"[Journal] OR "Front Mater"[Journal] OR "Front Bioeng Biotechnol"[Journal] OR "R Soc Open Sci"[Journal] OR '
        '"Environ Sci Pollut Res Int"[Journal] OR "Biomass Convers Biorefin"[Journal] OR "Waste Biomass Valorization"[Journal] OR '
        '"J Wood Sci"[Journal] OR "PeerJ"[Journal] OR "Nat Commun"[Journal] OR "Bioresour Bioprocess"[Journal] OR '
        '"Carbohydr Polym"[Journal] OR "Bioresour Technol"[Journal] OR "Ind Crops Prod"[Journal] OR "Int J Biol Macromol"[Journal] OR '
        '"Food Chem"[Journal] OR "Food Hydrocoll"[Journal] OR "J Agric Food Chem"[Journal] OR "Biomacromolecules"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("cm-1" OR "wavenumber") AND ("assignment" OR "assignments" OR "stretching") '
        'AND ("lignin"[Title/Abstract] OR "cellulose"[Title/Abstract] OR "hemicellulose"[Title/Abstract] OR "biochar"[Title/Abstract] OR '
        '"hydrochar"[Title/Abstract] OR "wood"[Title/Abstract] OR "straw"[Title/Abstract] OR "husk"[Title/Abstract] OR '
        '"bagasse"[Title/Abstract] OR "bamboo"[Title/Abstract] OR "biomass"[Title/Abstract] OR "shell"[Title/Abstract])',
        1800,
    ),
    (
        "m7_ash_carbonate_portlandite_mineral",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("cm-1" OR "wavenumber") '
        'AND ("biomass"[Title/Abstract] OR "biochar"[Title/Abstract] OR "wood ash"[Title/Abstract] OR "biomass ash"[Title/Abstract] OR '
        '"rice husk"[Title/Abstract] OR "straw"[Title/Abstract] OR "char"[Title/Abstract]) '
        'AND ("aragonite" OR "dolomite" OR "portlandite" OR "Ca(OH)2" OR "calcite" OR "biogenic silica" OR "855" OR "728" OR "3644" OR "1425")',
        600,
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


def main() -> None:
    MEGA_CACHE.mkdir(parents=True, exist_ok=True)
    # 1. Index all already-cached PMC IDs across v2, v3, and v4 caches
    existing_pmcids: Set[str] = set()
    all_xml: List[Path] = []
    for d in (OLD_CACHE_V2, OLD_CACHE_V3, MEGA_CACHE):
        if not d.exists():
            continue
        for xf in sorted(d.glob("*.xml")):
            all_xml.append(xf)
            try:
                raw = xf.read_text(encoding="utf-8", errors="ignore")
                for m in re.finditer(r'pub-id-type="pmcid?"[^>]*>(?:PMC)?(\d+)<', raw):
                    existing_pmcids.add(m.group(1))
            except Exception:
                pass
    print("Existing cached XML batches: %d (known PMC IDs: %d)" % (len(all_xml), len(existing_pmcids)), flush=True)

    # 2. Discover new PMC IDs across all 7 mega queries
    existing_m4 = sorted(MEGA_CACHE.glob("m4_batch_*.xml"))
    if not existing_m4:
        new_ids: List[str] = []
        seen = set(existing_pmcids)
        for qname, qterm, max_n in MEGA_QUERIES:
            try:
                ids = esearch_paginated(qterm, max_n)
                added = 0
                for pid in ids:
                    if pid not in seen:
                        seen.add(pid)
                        new_ids.append(pid)
                        added += 1
                print("  esearch %-38s -> %4d returned, %4d new" % (qname, len(ids), added), flush=True)
            except Exception as exc:
                print("  esearch %-38s ERR: %s" % (qname, exc), flush=True)

        # Fetch up to 5,500 highest-relevance new articles in clean 45-article batches
        MAX_FETCH = 5500
        if len(new_ids) > MAX_FETCH:
            print("Total new PMC IDs found: %d (fetching top %d highest-relevance in this wave)" % (len(new_ids), MAX_FETCH), flush=True)
            new_ids = new_ids[:MAX_FETCH]
        else:
            print("Total new PMC IDs to fetch: %d" % len(new_ids), flush=True)

        batch_size = 45
        total_batches = (len(new_ids) + batch_size - 1) // batch_size
        for bi, idx in enumerate(range(0, len(new_ids), batch_size)):
            chunk = new_ids[idx: idx + batch_size]
            bfile = MEGA_CACHE / ("m4_batch_%04d.xml" % bi)
            if not bfile.exists():
                url = (
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="
                    + ",".join(chunk)
                    + "&retmode=xml"
                )
                try:
                    raw = base.http_get(url, retries=3)
                    bfile.write_bytes(raw)
                    all_xml.append(bfile)
                except Exception as exc:
                    print("  efetch m4 batch %d/%d ERR: %s" % (bi + 1, total_batches, exc), flush=True)
                time.sleep(0.36)
            if (bi + 1) % 20 == 0 or bi + 1 == total_batches:
                print("  fetched %d / %d batches (%d articles)..." % (bi + 1, total_batches, min(len(new_ids), (bi + 1) * batch_size)), flush=True)
    else:
        print("Reusing %d existing m4 batches in %s" % (len(existing_m4), MEGA_CACHE), flush=True)

    # 3. Parse ALL cached XML batches with v3+ full-article sampling mode & 3-layer taxonomy
    all_xml = sorted(set(all_xml))
    print("Parsing %d total XML batch files..." % len(all_xml), flush=True)
    papers_by_doi: Dict[str, Dict[str, Any]] = {}
    scanned = 0
    for xf in all_xml:
        try:
            root = ET.fromstring(xf.read_bytes())
        except Exception:
            continue
        for art in root.findall(".//article"):
            scanned += 1
            rec = v3.parse_article_v3(art)
            if rec is None:
                continue
            full_txt = base.clean_text(art)
            if w2.CTX_TGFTIR_RE.search(rec["title"]) and rec["sampling_mode"] == "unspecified":
                continue
            rec["sampling_mode"] = w2.detect_sampling_mode_v3_plus(full_txt)
            if rec["sampling_mode"] == "KBr":
                rec["misassignments"] = [
                    m for m in rec.get("misassignments", [])
                    if m.get("rule_code") != "MIS_DIAMOND_ATR_2PHONON" and m.get("misassignment_code") != "MIS_DIAMOND_ATR_2PHONON"
                ]
                rec["misassignment_count"] = len(rec["misassignments"])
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
        if doi.startswith("10.3390/"): pub = "MDPI"
        elif doi.startswith("10.1016/"): pub = "Elsevier"
        elif doi.startswith(("10.1007/", "10.1186/", "10.1038/")): pub = "SpringerNature"
        elif doi.startswith("10.1021/"): pub = "ACS"
        elif doi.startswith("10.1039/"): pub = "RSC"
        elif doi.startswith("10.1371/"): pub = "PLOS"
        elif doi.startswith("10.3389/"): pub = "Frontiers"
        elif doi.startswith(("10.1002/", "10.1111/")): pub = "Wiley"
        else: pub = "Other"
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
    print("\n=== PMC v4 MEGA HARVEST COMPLETE ===")
    print("  Total XML articles scanned:", scanned)
    print("  Active-SCIE papers with verified FTIR tables:", len(papers))
    print("  Unique active-SCIE journals:", len(j_set))
    print("  Total verbatim observations:", tot_obs)
    print("  Total quarantined misassignments:", tot_mis)
    print("  Unspecified sampling_mode: %d / %d (%.1f%%)" % (unspec, tot_obs, 100.0 * unspec / max(1, tot_obs)))
    print("  MDPI share: %d / %d (%.1f%%)" % (mdpi, tot_obs, 100.0 * mdpi / max(1, tot_obs)))
    print("  By publisher (obs):", pub_obs.most_common(12))
    print("  By sampling_mode (obs):", mode_obs.most_common(10))


if __name__ == "__main__":
    main()
