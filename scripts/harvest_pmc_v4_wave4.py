"""Fast Wave-4D High-Precision Active-SCIE PMC Harvester (Non-MDPI + Broad Biomass Table Yield).

Uses non-overlapping queries targeting active-SCIE papers reporting FTIR tables with
explicit stretching + bending/deformation vibrational assignments (without requiring
exact caption phrases, plus deeper pagination retstart=2500..6000 on major active-SCIE
flagships). Uses the O(N) anchor-first sampling-mode detector from harvest_pmc_v4_wave3.py.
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

# Also catch "Wave no." header phrasing (e.g. PMC8339218 Ultrasonics Sonochemistry!)
base.FTIR_TABLE_HINT_RE = re.compile(
    r"\b(ft-?ir|atr-?ft-?ir|drifts?|infrared|wavenumber|wave\s*number|wave\s*no\.?|cm\s*[-−–]\s*1|"
    r"band\s+assign\w*|peak\s+assign\w*|absorption\s+band\w*|characteristic\s+(?:band|peak)\w*|"
    r"functional\s+group\w*|vibrational\s+mode\w*)\b",
    re.I,
)

OLD_CACHE_V2 = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
OLD_CACHE_V3 = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
MEGA_DIR = ROOT / "qa" / "v40_mega_db"
MEGA_CACHE = MEGA_DIR / "pmc_v4_cache"
OUT_JSON = MEGA_DIR / "pmc_harvest_v4.json"

WAVE4_QUERIES: List[Tuple[str, str, int, int]] = [
    # (name, query, retstart, max_ids)
    (
        "w4_nonmdpi_deep_page2",
        '("Sci Rep"[Journal] OR "PLoS One"[Journal] OR "ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR '
        '"RSC Adv"[Journal] OR "Green Chem"[Journal] OR "Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR '
        '"Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR "Front Plant Sci"[Journal] OR '
        '"Front Chem"[Journal] OR "Front Energy Res"[Journal] OR "Front Mater"[Journal] OR "Front Bioeng Biotechnol"[Journal] OR '
        '"Biomass Convers Biorefin"[Journal] OR "Waste Biomass Valorization"[Journal] OR "Environ Sci Pollut Res Int"[Journal] OR '
        '"R Soc Open Sci"[Journal] OR "PeerJ"[Journal] OR "J Wood Sci"[Journal] OR "Eur J Wood Wood Prod"[Journal] OR '
        '"Bioresour Bioprocess"[Journal] OR "Carbohydr Polym"[Journal] OR "Bioresour Technol"[Journal] OR "Ind Crops Prod"[Journal] OR '
        '"Int J Biol Macromol"[Journal] OR "Ultrason Sonochem"[Journal] OR "Food Chem"[Journal] OR "Food Hydrocoll"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("stretching" AND ("bending" OR "deformation" OR "vibrations")) '
        'AND ("wavenumber" OR "cm-1") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4" OR "Table 5") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "hydrochar" OR "biomass" OR "wood" OR "straw" OR "husk" OR "bagasse" OR "bamboo" OR "fiber" OR "fibre" OR "shell" OR "pomace")',
        0,
        3500,
    ),
    (
        "w4_biomass_stretching_bending_recent_2022_2026",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("stretching" AND ("bending" OR "deformation")) '
        'AND ("wavenumber" OR "cm-1") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("lignocellulosic" OR "lignin" OR "hemicellulose" OR "biochar" OR "hydrochar" OR "torrefaction" OR '
        '"sawdust" OR "rice husk" OR "wheat straw" OR "sugarcane bagasse" OR "bamboo" OR "nutshell" OR "olive pomace") '
        'AND 2022:2026[DP]',
        0,
        3000,
    ),
    (
        "w4_biomass_stretching_bending_2010_2021",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("stretching" AND ("bending" OR "deformation")) '
        'AND ("wavenumber" OR "cm-1") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("lignocellulosic" OR "lignin" OR "hemicellulose" OR "biochar" OR "hydrochar" OR "torrefaction" OR '
        '"sawdust" OR "rice husk" OR "wheat straw" OR "sugarcane bagasse" OR "bamboo" OR "nutshell" OR "olive pomace") '
        'AND 2010:2021[DP]',
        0,
        2500,
    ),
    (
        "w4_natural_fibers_cellulose_pectin_xylan",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("stretching" AND ("bending" OR "glycosidic" OR "crystallinity")) '
        'AND ("wavenumber" OR "cm-1") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4") '
        'AND ("hemp" OR "flax" OR "jute" OR "sisal" OR "kenaf" OR "coir" OR "ramie" OR "agave" OR "banana fiber" OR '
        '"pineapple leaf" OR "bast fiber" OR "natural fiber" OR "nanocellulose" OR "xylan" OR "pectin" OR "holocellulose")',
        0,
        2000,
    ),
]


def esearch_range(term: str, start: int, max_ids: int) -> List[str]:
    out: List[str] = []
    retstart = start
    end = start + max_ids
    page = 500
    while retstart < end:
        take = min(page, end - retstart)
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
    all_xml: List[Path] = []
    for d in (OLD_CACHE_V2, OLD_CACHE_V3, MEGA_CACHE):
        if d.exists():
            all_xml.extend(sorted(d.glob("*.xml")))
    existing_pmcids = w42.extract_true_article_pmcids(all_xml)
    print(f"Existing cached XML batches: {len(all_xml)} (TRUE cached article PMCIDs: {len(existing_pmcids)})", flush=True)

    new_ids: List[str] = []
    seen = set(existing_pmcids)
    for qname, qterm, rstart, max_n in WAVE4_QUERIES:
        try:
            ids = esearch_range(qterm, rstart, max_n)
            added = 0
            for pid in ids:
                if pid not in seen:
                    seen.add(pid)
                    new_ids.append(pid)
                    added += 1
            print(f"  esearch {qname:46s} -> {len(ids):4d} returned, {added:4d} new", flush=True)
        except Exception as exc:
            print(f"  esearch {qname:46s} ERR: {exc}", flush=True)

    MAX_FETCH = 4000
    if len(new_ids) > MAX_FETCH:
        print(f"Total new Wave-4D PMC IDs discovered: {len(new_ids)} (fetching top {MAX_FETCH})", flush=True)
        new_ids = new_ids[:MAX_FETCH]
    else:
        print(f"Total new Wave-4D PMC IDs to fetch: {len(new_ids)}", flush=True)

    batch_size = 50
    total_batches = (len(new_ids) + batch_size - 1) // batch_size
    for bi, idx in enumerate(range(0, len(new_ids), batch_size)):
        chunk = new_ids[idx: idx + batch_size]
        bfile = MEGA_CACHE / f"w4_batch_{bi:04d}.xml"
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
                print(f"  efetch w4 batch {bi + 1}/{total_batches} ERR: {exc}", flush=True)
            time.sleep(0.36)
        if bfile.exists():
            all_xml.append(bfile)
        if (bi + 1) % 20 == 0 or (bi + 1) == total_batches:
            print(f"  wave4 progress: {bi + 1}/{total_batches} batches ({min(len(new_ids), (bi + 1) * batch_size)}/{len(new_ids)} articles)", flush=True)

    all_xml = sorted(set(all_xml))
    t0 = time.perf_counter()
    print(f"Parsing {len(all_xml)} total XML batch files with O(N) strict SCIE v4.3 parser...", flush=True)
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
    print(f"\n=== PMC v4 WAVE-4D MEGA HARVEST COMPLETE (parsed in {parse_sec:.1f}s) ===")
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
