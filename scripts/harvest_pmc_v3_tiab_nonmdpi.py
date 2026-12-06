"""High-precision [Title/Abstract] Non-MDPI Active-SCIE & Sparse-Band PMC Harvester (Wave 3)."""

import json
import re
import sys
import time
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

OLD_CACHE = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
NEW_CACHE = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
OUT_JSON = ROOT / "qa" / "v30_db_build" / "pmc_harvest_v3.json"

BIOMASS_TIAB = (
    '("lignocellulosic"[Title/Abstract] OR "lignocellulose"[Title/Abstract] OR "lignin"[Title/Abstract] OR '
    '"biochar"[Title/Abstract] OR "hydrochar"[Title/Abstract] OR "torrefaction"[Title/Abstract] OR '
    '"wheat straw"[Title/Abstract] OR "rice husk"[Title/Abstract] OR "rice straw"[Title/Abstract] OR '
    '"sugarcane bagasse"[Title/Abstract] OR "bagasse"[Title/Abstract] OR "corn stover"[Title/Abstract] OR '
    '"sawdust"[Title/Abstract] OR "softwood"[Title/Abstract] OR "hardwood"[Title/Abstract] OR '
    '"bamboo"[Title/Abstract] OR "hemp"[Title/Abstract] OR "flax"[Title/Abstract] OR '
    '"coconut shell"[Title/Abstract] OR "walnut shell"[Title/Abstract] OR "hazelnut shell"[Title/Abstract] OR '
    '"pistachio shell"[Title/Abstract] OR "olive pomace"[Title/Abstract] OR "coffee husk"[Title/Abstract] OR '
    '"wood"[Title/Abstract] OR "biomass"[Title/Abstract])'
)

WAVE3_QUERIES: List[Tuple[str, str, int]] = [
    (
        "w3_scirep_tiab",
        f'"Sci Rep"[Journal] AND {BIOMASS_TIAB} AND ("FTIR"[Text Word] OR "FT-IR"[Text Word]) AND "wavenumber"[Text Word]',
        600,
    ),
    (
        "w3_acs_rsc_tiab",
        f'("ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR "RSC Adv"[Journal] OR "Green Chem"[Journal] OR "Biomacromolecules"[Journal] OR "J Agric Food Chem"[Journal] OR "Energy Fuels"[Journal] OR "Environ Sci Technol"[Journal]) AND {BIOMASS_TIAB} AND ("FTIR"[Text Word] OR "FT-IR"[Text Word]) AND "wavenumber"[Text Word]',
        650,
    ),
    (
        "w3_plos_frontiers_springer_tiab",
        f'("PLoS One"[Journal] OR "Front Plant Sci"[Journal] OR "Front Chem"[Journal] OR "Front Energy Res"[Journal] OR "Front Bioeng Biotechnol"[Journal] OR "Front Mater"[Journal] OR "Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR "Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR "Environ Sci Pollut Res Int"[Journal] OR "Biomass Convers Biorefin"[Journal] OR "R Soc Open Sci"[Journal] OR "Bioresour Bioprocess"[Journal] OR "PeerJ"[Journal] OR "BMC Biotechnol"[Journal] OR "BMC Plant Biol"[Journal]) AND {BIOMASS_TIAB} AND ("FTIR"[Text Word] OR "FT-IR"[Text Word]) AND "wavenumber"[Text Word]',
        650,
    ),
    (
        "w3_elsevier_wiley_tiab",
        f'("Bioresour Technol"[Journal] OR "Carbohydr Polym"[Journal] OR "Int J Biol Macromol"[Journal] OR "Ind Crops Prod"[Journal] OR "Fuel"[Journal] OR "J Clean Prod"[Journal] OR "Sci Total Environ"[Journal] OR "Biomass Bioenergy"[Journal] OR "J Anal Appl Pyrolysis"[Journal] OR "Spectrochim Acta A Mol Biomol Spectrosc"[Journal] OR "Food Chem"[Journal] OR "Food Hydrocoll"[Journal] OR "Chemosphere"[Journal] OR "Waste Manag"[Journal] OR "Carbon"[Journal] OR "GCB Bioenergy"[Journal] OR "ChemSusChem"[Journal] OR "J Appl Polym Sci"[Journal] OR "Nat Commun"[Journal]) AND {BIOMASS_TIAB} AND ("FTIR"[Text Word] OR "FT-IR"[Text Word]) AND ("wavenumber"[Text Word] OR "cm-1"[Text Word])',
        400,
    ),
    (
        "w3_ash_minerals_cel2_tiab",
        f'{BIOMASS_TIAB} AND ("FTIR"[Text Word] OR "FT-IR"[Text Word]) AND "wavenumber"[Text Word] AND ("aragonite"[Text Word] OR "dolomite"[Text Word] OR "portlandite"[Text Word] OR "Ca(OH)2"[Text Word] OR "calcite"[Text Word] OR "biogenic silica"[Text Word] OR "cellulose II"[Text Word] OR "mercerized"[Text Word] OR "wood ash"[Text Word] OR "biomass ash"[Text Word])',
        450,
    ),
]


def main() -> None:
    NEW_CACHE.mkdir(parents=True, exist_ok=True)
    existing_pmcids: Set[str] = set()
    all_xml: List[Path] = []
    for d in (OLD_CACHE, NEW_CACHE):
        if not d.exists():
            continue
        for xf in sorted(d.glob("*.xml")):
            all_xml.append(xf)
            raw = xf.read_text(encoding="utf-8", errors="ignore")
            for m in re.finditer(r'pub-id-type="pmcid?"[^>]*>(?:PMC)?(\d+)<', raw):
                existing_pmcids.add(m.group(1))
    print("Existing cached XML batches: %d (known PMC IDs: %d)" % (len(all_xml), len(existing_pmcids)), flush=True)

    existing_w3 = sorted(NEW_CACHE.glob("w3_batch_*.xml"))
    if not existing_w3:
        new_ids: List[str] = []
        seen = set(existing_pmcids)
        for qname, qterm, retmax in WAVE3_QUERIES:
            try:
                ids = base.esearch_pmc(qterm, retmax)
                added = 0
                for pid in ids:
                    if pid not in seen:
                        seen.add(pid)
                        new_ids.append(pid)
                        added += 1
                print("  esearch %-32s -> %d returned, %d new" % (qname, len(ids), added), flush=True)
                time.sleep(0.35)
            except Exception as exc:
                print("  esearch %-32s ERR: %s" % (qname, exc), flush=True)
        print("Total Wave 3 NEW PMC IDs to fetch: %d" % len(new_ids), flush=True)
        batch_size = 25
        for idx in range(0, len(new_ids), batch_size):
            chunk = new_ids[idx: idx + batch_size]
            bfile = NEW_CACHE / ("w3_batch_%04d.xml" % (idx // batch_size))
            url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="
                + ",".join(chunk)
                + "&retmode=xml"
            )
            try:
                bfile.write_bytes(base.http_get(url, retries=3))
                all_xml.append(bfile)
                time.sleep(0.38)
            except Exception as exc:
                print("  efetch w3 batch %d ERR: %s" % (idx // batch_size, exc), flush=True)
    else:
        print("Reusing %d existing w3 batches." % len(existing_w3), flush=True)

    all_xml = sorted(set(all_xml))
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
                    if m.get("rule_code") != "MIS_DIAMOND_ATR_2PHONON"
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
        elif doi.startswith(("10.1002/", "10.1111/")):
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
    unspec = mode_obs.get("unspecified", 0)
    mdpi = pub_obs.get("MDPI", 0)
    print("\n=== PMC v3 WAVE 3 (TIAB HIGH-PRECISION) COMPLETE ===")
    print("  Articles scanned:", scanned)
    print("  Active-SCIE papers with FTIR tables:", len(papers))
    print("  Total verbatim observations:", tot_obs)
    print("  Total quarantined misassignments:", tot_mis)
    print("  Unspecified sampling_mode obs: %d / %d (%.1f%%)" % (unspec, tot_obs, 100.0 * unspec / max(1, tot_obs)))
    print("  MDPI share: %d / %d (%.1f%%)" % (mdpi, tot_obs, 100.0 * mdpi / max(1, tot_obs)))
    print("  By publisher (obs):", pub_obs.most_common(10))
    print("  By sampling_mode (obs):", mode_obs.most_common(10))


if __name__ == "__main__":
    main()
