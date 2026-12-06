"""Wave 2 Non-MDPI Active-SCIE Rebalance & Sparse-Band Harvester + Context-Aware Sampling Mode Upgrade.

Appends new non-MDPI active-SCIE PMC XML batches (SpringerNature, ACS, RSC, PLOS, Frontiers,
Wiley, Elsevier, BMC) and sparse mineral/polymorph tables into qa/v30_db_build/pmc_v3_cache/
and produces the consolidated qa/v30_db_build/pmc_harvest_v3.json.
"""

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

OLD_CACHE = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
NEW_CACHE = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
OUT_JSON = ROOT / "qa" / "v30_db_build" / "pmc_harvest_v3.json"

WAVE2_QUERIES: List[Tuple[str, str, int]] = [
    (
        "w2_scirep_biomass_ftir",
        '"Sci Rep"[Journal] AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] '
        'AND ("assignment" OR "stretching" OR "functional group") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "wood" OR "straw" OR "husk" OR "shell" OR "bagasse")',
        650,
    ),
    (
        "w2_acs_omega_sustain_rsc",
        '("ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR "RSC Adv"[Journal] OR "Green Chem"[Journal] OR "Biomacromolecules"[Journal] OR "J Agric Food Chem"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] '
        'AND ("assignment" OR "stretching" OR "vibrations") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "wood" OR "straw" OR "husk" OR "shell" OR "bagasse" OR "bamboo")',
        650,
    ),
    (
        "w2_plos_frontiers_bmc_springer",
        '("PLoS One"[Journal] OR "Front Plant Sci"[Journal] OR "Front Chem"[Journal] OR "Front Energy Res"[Journal] OR '
        '"Front Bioeng Biotechnol"[Journal] OR "Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR '
        '"Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR "R Soc Open Sci"[Journal] OR '
        '"Environ Sci Pollut Res Int"[Journal] OR "Biomass Convers Biorefin"[Journal] OR "Bioresour Bioprocess"[Journal] OR "PeerJ"[Journal]) '
        'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] '
        'AND ("assignment" OR "stretching" OR "band") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "wood" OR "straw" OR "husk" OR "shell" OR "bagasse")',
        650,
    ),
    (
        "w2_sparse_minerals_cel2",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] '
        'AND ("biochar" OR "biomass" OR "ash" OR "rice husk" OR "wood" OR "cellulose") '
        'AND ("aragonite" OR "dolomite" OR "portlandite" OR "Ca(OH)2" OR "calcite" OR "1425" OR "1086" OR "3644" OR "3445" OR "cellulose II")',
        450,
    ),
]

# Context-window FTIR accessory matcher (strictly within 160 chars of FTIR/infrared/spectrometer)
FTIR_CTX_RE = re.compile(
    r".{0,160}(?:ft[-– ]?ir|infrared\s+spectr|spectrometer|nicolet|bruker|perkin\s*elmer|shimadzu|jasco|agilent|varian|thermo\s+scientific).{0,220}",
    re.I,
)
CTX_KBR_RE = re.compile(r"\b(kbr|potassium\s+bromide|pellet|disc|disk|tablet)\b", re.I)
CTX_ATR_RE = re.compile(r"\b(atr|attenuated\s+total|diamond|znse|germanium|gladiatr|golden\s+gate|uat[r])\b", re.I)
CTX_DRIFTS_RE = re.compile(r"\b(drifts?|diffuse\s+reflectance|kubelka)\b", re.I)
CTX_TGFTIR_RE = re.compile(r"\b(tg[-– ]?ft[-– ]?ir|tga[-– ]?ft[-– ]?ir|evolved\s+gas)\b", re.I)
CTX_TRANS_RE = re.compile(r"\b(transmi(?:ssion|ttance)\s+mode|in\s+transmission)\b", re.I)


def detect_sampling_mode_v3_plus(full_article_text: str) -> str:
    mode = v3.detect_sampling_mode_v3(full_article_text)
    if mode != "unspecified":
        return mode
    # Inspect strictly within FTIR instrumentation context windows
    ctxs = " ".join(m.group(0) for m in FTIR_CTX_RE.finditer(full_article_text))
    if not ctxs:
        return "unspecified"
    has_atr = bool(CTX_ATR_RE.search(ctxs))
    has_kbr = bool(CTX_KBR_RE.search(ctxs))
    has_drifts = bool(CTX_DRIFTS_RE.search(ctxs))
    has_trans = bool(CTX_TRANS_RE.search(ctxs))
    if has_atr and not has_kbr:
        if re.search(r"\bdiamond\b", ctxs, re.I):
            return "ATR-Diamond"
        if re.search(r"\bznse\b", ctxs, re.I):
            return "ATR-ZnSe"
        return "ATR"
    if has_kbr and not has_atr:
        return "KBr"
    if has_atr and has_kbr:
        return "mixed_ATR_KBr"
    if has_drifts:
        return "DRIFTS"
    if has_trans:
        return "Transmission-Film"
    return "unspecified"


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

    existing_w2 = sorted(NEW_CACHE.glob("w2_batch_*.xml"))
    if not existing_w2:
        new_ids: List[str] = []
        seen = set(existing_pmcids)
        for qname, qterm, retmax in WAVE2_QUERIES:
            try:
                ids = base.esearch_pmc(qterm, retmax)
                added = 0
                for pid in ids:
                    if pid not in seen:
                        seen.add(pid)
                        new_ids.append(pid)
                        added += 1
                print("  esearch %-30s -> %d returned, %d new" % (qname, len(ids), added), flush=True)
                time.sleep(0.35)
            except Exception as exc:
                print("  esearch %-30s ERR: %s" % (qname, exc), flush=True)
        print("Total Wave 2 NEW PMC IDs to fetch: %d" % len(new_ids), flush=True)
        batch_size = 25
        for idx in range(0, len(new_ids), batch_size):
            chunk = new_ids[idx: idx + batch_size]
            bfile = NEW_CACHE / ("w2_batch_%04d.xml" % (idx // batch_size))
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
                print("  efetch w2 batch %d ERR: %s" % (idx // batch_size, exc), flush=True)
    else:
        print("Reusing %d existing w2 batches." % len(existing_w2), flush=True)

    # Deduplicate XML file list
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
            # Exclude pure gas-phase TG-FTIR evolved gas papers when no solid ATR/KBr is used
            if CTX_TGFTIR_RE.search(rec["title"]) and rec["sampling_mode"] == "unspecified":
                continue
            rec["sampling_mode"] = detect_sampling_mode_v3_plus(full_txt)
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
    print("\n=== PMC v3 WAVE 2 COMPLETE ===")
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
