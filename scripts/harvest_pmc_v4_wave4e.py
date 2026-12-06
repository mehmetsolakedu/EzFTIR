"""Fast Wave-4E Non-MDPI Active-SCIE Booster (pushes Layer 2 cleanly past 10,000+ verified obs).

Targets strictly NON-MDPI active-SCIE journals on NCBI PMC across biorefinery, delignification,
pulp/cellulose, wood chemistry, biochar, hydrochar, activated carbon, and agro-residue FTIR tables
that were not retrieved in earlier waves (using single-keyword 'stretching' OR 'vibration' + 'Table').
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
import harvest_pmc_v4_wave2 as w42
import harvest_pmc_v4_wave3 as w43
import harvest_pmc_v4_wave4 as w44

OLD_CACHE_V2 = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
OLD_CACHE_V3 = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
MEGA_DIR = ROOT / "qa" / "v40_mega_db"
MEGA_CACHE = MEGA_DIR / "pmc_v4_cache"
OUT_JSON = MEGA_DIR / "pmc_harvest_v4.json"

WAVE4E_QUERIES: List[Tuple[str, str, int]] = [
    (
        "w4e_nonmdpi_biorefinery_delignif_pulp",
        '("Sci Rep"[Journal] OR "PLoS One"[Journal] OR "ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR '
        '"RSC Adv"[Journal] OR "Green Chem"[Journal] OR "Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR '
        '"Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR "Front Plant Sci"[Journal] OR '
        '"Front Chem"[Journal] OR "Front Energy Res"[Journal] OR "Front Mater"[Journal] OR "Front Bioeng Biotechnol"[Journal] OR '
        '"Biomass Convers Biorefin"[Journal] OR "Waste Biomass Valorization"[Journal] OR "Environ Sci Pollut Res Int"[Journal] OR '
        '"R Soc Open Sci"[Journal] OR "PeerJ"[Journal] OR "J Wood Sci"[Journal] OR "Eur J Wood Wood Prod"[Journal] OR '
        '"Bioenergy Res"[Journal] OR "Bioresour Bioprocess"[Journal] OR "BMC Plant Biol"[Journal] OR "BMC Biotechnol"[Journal] OR '
        '"BMC Chem"[Journal] OR "3 Biotech"[Journal] OR "AMB Express"[Journal] OR "ChemSusChem"[Journal] OR '
        '"Biomacromolecules"[Journal] OR "J Agric Food Chem"[Journal] OR "Energy Fuels"[Journal] OR '
        '"Carbohydr Polym"[Journal] OR "Bioresour Technol"[Journal] OR "Ind Crops Prod"[Journal] OR "Int J Biol Macromol"[Journal] OR '
        '"Food Chem"[Journal] OR "Food Hydrocoll"[Journal] OR "Fuel"[Journal] OR "J Clean Prod"[Journal] OR "Ultrason Sonochem"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("cm-1" OR "wavenumber") AND ("stretching" OR "vibration" OR "vibrations") '
        'AND ("delignification" OR "biorefinery" OR "wood pulp" OR "kraft pulp" OR "cellulose fiber" OR "cellulose fibre" OR '
        '"lignocellulose" OR "lignocellulosic" OR "biochar" OR "hydrochar" OR "activated carbon" OR "torrefaction" OR '
        '"pyrolysis" OR "pretreatment" OR "pectin" OR "xylan" OR "hemicellulose" OR "nanocellulose")',
        3500,
    ),
    (
        "w4e_broad_scie_ftir_table_2023_2026",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("cm-1" OR "wavenumber") AND ("band" OR "peak") AND ("stretching" OR "bending") '
        'AND ("wood"[Title/Abstract] OR "lignin"[Title/Abstract] OR "cellulose"[Title/Abstract] OR "biochar"[Title/Abstract] OR '
        '"biomass"[Title/Abstract] OR "straw"[Title/Abstract] OR "husk"[Title/Abstract] OR "bagasse"[Title/Abstract] OR '
        '"bamboo"[Title/Abstract] OR "shell"[Title/Abstract] OR "pomace"[Title/Abstract] OR "fiber"[Title/Abstract]) '
        'AND 2023:2026[DP]',
        2500,
    ),
]


def main() -> None:
    MEGA_CACHE.mkdir(parents=True, exist_ok=True)
    all_xml: List[Path] = []
    for d in (OLD_CACHE_V2, OLD_CACHE_V3, MEGA_CACHE):
        if d.exists():
            all_xml.extend(sorted(d.glob("*.xml")))
    existing_pmcids = w42.extract_true_article_pmcids(all_xml)
    print(f"Existing cached XML batches: {len(all_xml)} (TRUE cached article PMCIDs: {len(existing_pmcids)})", flush=True)

    new_ids: List[str] = []
    seen = set(existing_pmcids)
    for qname, qterm, max_n in WAVE4E_QUERIES:
        try:
            ids = w44.esearch_range(qterm, 0, max_n)
            added = 0
            for pid in ids:
                if pid not in seen:
                    seen.add(pid)
                    new_ids.append(pid)
                    added += 1
            print(f"  esearch {qname:42s} -> {len(ids):4d} returned, {added:4d} new", flush=True)
        except Exception as exc:
            print(f"  esearch {qname:42s} ERR: {exc}", flush=True)

    MAX_FETCH = 2500
    if len(new_ids) > MAX_FETCH:
        print(f"Total new Wave-4E PMC IDs discovered: {len(new_ids)} (fetching top {MAX_FETCH})", flush=True)
        new_ids = new_ids[:MAX_FETCH]
    else:
        print(f"Total new Wave-4E PMC IDs to fetch: {len(new_ids)}", flush=True)

    batch_size = 50
    total_batches = (len(new_ids) + batch_size - 1) // batch_size
    for bi, idx in enumerate(range(0, len(new_ids), batch_size)):
        chunk = new_ids[idx: idx + batch_size]
        bfile = MEGA_CACHE / f"w4e_batch_{bi:04d}.xml"
        if not bfile.exists():
            url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="
                + ",".join(chunk)
                + "&retmode=xml"
            )
            try:
                raw = base.http_get(url, retries=3)
                bfile.write_bytes(raw)
            except Exception as exc:
                print(f"  efetch w4e batch {bi + 1}/{total_batches} ERR: {exc}", flush=True)
            time.sleep(0.36)
        if bfile.exists():
            all_xml.append(bfile)
        if (bi + 1) % 15 == 0 or (bi + 1) == total_batches:
            print(f"  wave4e progress: {bi + 1}/{total_batches} batches ({min(len(new_ids), (bi + 1) * batch_size)}/{len(new_ids)} articles)", flush=True)

    all_xml = sorted(set(all_xml))
    t0 = time.perf_counter()
    print(f"Parsing {len(all_xml)} total XML batch files...", flush=True)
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
            rec = w43.parse_article_v43(art)
            if rec is None:
                continue
            doi_key = rec["doi"].lower()
            prev = papers_by_doi.get(doi_key)
            if prev is None or rec["observation_count"] > prev["observation_count"]:
                papers_by_doi[doi_key] = rec

    parse_sec = time.perf_counter() - t0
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
    print(f"\n=== PMC v4 WAVE-4E COMPLETE (parsed in {parse_sec:.1f}s) ===")
    print("  Unique XML articles scanned:", scanned)
    print("  Active-SCIE papers with verified FTIR tables:", len(papers))
    print("  Unique active-SCIE journals:", len(j_set))
    print("  Total verbatim observations:", tot_obs)
    print("  Total quarantined misassignments:", tot_mis)
    print(f"  Unspecified sampling_mode: {unspec} / {tot_obs} ({100.0 * unspec / max(1, tot_obs):.1f}%)")
    print(f"  MDPI share: {mdpi} / {tot_obs} ({100.0 * mdpi / max(1, tot_obs):.1f}%)")
    print("  By publisher (obs):", pub_obs.most_common(12))


if __name__ == "__main__":
    main()
