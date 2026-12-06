"""Mega Active-SCIE PMC v4 Wave 3 (Caption-Phrase Precision Harvester) for EZFTIR DB v4.0.

Targets articles containing explicit FTIR table-caption phrases ("characteristic bands",
"absorption bands", "band assignments", "peak assignments", "vibrational modes",
"FTIR bands", "FT-IR bands", "functional group assignments") across strictly audited
active Web of Science SCIE journals, prioritizing non-MDPI flagships first and enforcing
strict solid-lignocellulosic-biomass purity (zero TG-FTIR evolved gas, zero biofilms/MFCs,
zero clay/mycotoxin adsorbents, zero electrodes/capacitors, zero synthetic plastics/coatings,
zero microalgae/manure/coal, zero ESCI/delisted journals).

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
import harvest_pmc_v4_wave2 as w42

# Strictly audited active WoS SCIE journals (exclude non-biomass microbiology/toxins)
STRICT_SCIE_V43: Set[str] = set(w42.STRICT_EXTRA_SCIE_JOURNALS) - {
    "frontiers in microbiology",
    "toxins",
    "cells",
    "journal of fungi",
}
STRICT_SCIE_V43 -= base.BLOCKED_JOURNALS
base.ACTIVE_SCIE_JOURNALS |= STRICT_SCIE_V43
base.ACTIVE_SCIE_JOURNALS -= {"frontiers in microbiology", "toxins", "cells", "journal of fungi"}
base.BIOMASS_POSITIVE_RE = w42.IMPROVED_BIOMASS_POSITIVE_RE

# Tightened off-topic filter: strictly solid lignocellulosic biomass & thermochemical derivatives
STRICT_OFF_TOPIC_TITLE_RE = re.compile(
    r"\b("
    r"zno\s+nanoparticle\w*|silver\s+nanoparticle\w*|agnp\w*|gold\s+nanoparticle\w*|au\s+nanoparticle\w*|"
    r"tio2\s+nanoparticle\w*|fe3o4\s+nanoparticle\w*|magnetic\s+nanoparticle\w*|quantum\s+dot\w*|"
    r"porcelain|ceramic\s+restoration|acrylic\s+resin|3d[- ]dlp|photopolymer|"
    r"cellulose\s+nitrate\w*|nitrocellulose|gunpowder|propellant|"
    r"asphalt\s+binder|sbs\s+modified\s+asphalt|bitumen\s+aging|"
    r"rose\s+petal\w*|flower\s+petal\w*|edible\s+floral|cosmetic\s+cream|"
    r"microbial\s+fuel\s+cell\w*|\bmfc\b|biofilm\w*|biomineralization|mycotoxin\w*|"
    r"montmorillonite|bentonite|kaolin\w*|vermiculite|sepiolite|attapulgite|halloysite|"
    r"electrode\w*|supercapacitor\w*|capacitor\w*|cathode\w*|anode\w*|electrocataly\w*|"
    r"tg[-– ]?ft[-– ]?ir|tga[-– ]?ft[-– ]?ir|py[-– ]?gc[-– ]?ms.*evolved\s+gas"
    r")\b",
    re.IGNORECASE,
)

TG_GAS_CAPTION_RE = re.compile(
    r"\b(tg[-– ]?ft[-– ]?ir|tga[-– ]?ft[-– ]?ir|evolved\s+gas\w*|pyrolysis\s+gas\w*|gas[- ]phase\s+product\w*|volatile\s+product\w*)\b",
    re.IGNORECASE,
)

# High-precision explicit optical-mode context detector (anchor-first slicing: O(N), zero backtracking!)
FTIR_ANCHOR_RE = re.compile(
    r"\b(?:ft[-– ]?ir|fourier\s+transform\s+infrared|infrared\s+spectr\w*|spectrometer|spectrophotometer|"
    r"nicolet|bruker|perkin\s*elmer|shimadzu|jasco|agilent|varian|thermo\s+scientific|cary\s+630|vertex\s+\d+|tensor\s+\d+|alpha\s+ii)\b",
    re.I,
)
STRICT_ATR_DIAM_RE = re.compile(r"\b(diamond\s+(?:crystal|atr|prism|cell|anvil)|gladiatr|golden\s+gate|platinum\s+atr|smart\s+itr|id5|id7|uatr|universal\s+atr)\b", re.I)
STRICT_ATR_ZNSE_RE = re.compile(r"\b(znse\s+(?:crystal|atr|prism|cell)|zinc\s+selenide)\b", re.I)
STRICT_ATR_GE_RE = re.compile(r"\b(germanium\s+(?:crystal|atr|prism)|ge\s+(?:crystal|atr))\b", re.I)
STRICT_ATR_GEN_RE = re.compile(r"\b(atr|attenuated\s+total\s+reflect\w*|total\s+reflectance|miracle\s+atr|single[- ]bounce\s+atr|smart\s+orbit)\b", re.I)
STRICT_KBR_RE = re.compile(r"\b(kbr|potassium\s+bromide|pressed\s+(?:pellet|disc|disk|tablet)|hydraulic\s+press[^.]{0,60}pellet)\b", re.I)
STRICT_DRIFTS_RE = re.compile(r"\b(drifts?|diffuse\s+reflectance|kubelka[-– ]munk)\b", re.I)
STRICT_PAS_RE = re.compile(r"\b(ft[-– ]?ir[-– ]?pas|photoacoustic)\b", re.I)
STRICT_TRANS_RE = re.compile(r"\b(transmi(?:ssion|ttance)\s+mode|in\s+transmission|thin\s+film\s+transmission|nacl\s+window|caf2\s+window|baf2\s+window)\b", re.I)


def detect_sampling_mode_v4(full_article_text: str) -> str:
    mode = v3.detect_sampling_mode_v3(full_article_text)
    if mode != "unspecified":
        return mode
    n_len = len(full_article_text)
    chunks: List[str] = []
    for m in FTIR_ANCHOR_RE.finditer(full_article_text):
        chunks.append(full_article_text[max(0, m.start() - 240): min(n_len, m.end() + 320)])
        if len(chunks) >= 25:
            break
    ctxs = " ".join(chunks)
    if not ctxs:
        return "unspecified"
    has_diam = bool(STRICT_ATR_DIAM_RE.search(ctxs))
    has_znse = bool(STRICT_ATR_ZNSE_RE.search(ctxs))
    has_ge = bool(STRICT_ATR_GE_RE.search(ctxs))
    has_atr = has_diam or has_znse or has_ge or bool(STRICT_ATR_GEN_RE.search(ctxs))
    has_kbr = bool(STRICT_KBR_RE.search(ctxs))
    has_drifts = bool(STRICT_DRIFTS_RE.search(ctxs))
    has_pas = bool(STRICT_PAS_RE.search(ctxs))
    has_trans = bool(STRICT_TRANS_RE.search(ctxs))

    atr_lbl = "ATR-Diamond" if has_diam else ("ATR-ZnSe" if has_znse else ("ATR-Ge" if has_ge else "ATR"))
    modes: List[str] = []
    if has_atr:
        modes.append(atr_lbl)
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


OLD_CACHE_V2 = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25" / "pmc_xml_cache"
OLD_CACHE_V3 = ROOT / "qa" / "v30_db_build" / "pmc_v3_cache"
MEGA_DIR = ROOT / "qa" / "v40_mega_db"
MEGA_CACHE = MEGA_DIR / "pmc_v4_cache"
OUT_JSON = MEGA_DIR / "pmc_harvest_v4.json"

CAPTION_PHRASES = (
    '("characteristic bands" OR "absorption bands" OR "band assignments" OR "peak assignments" OR '
    '"vibrational modes" OR "FTIR bands" OR "FT-IR bands" OR "IR bands" OR "functional group assignments" OR '
    '"main bands" OR "major bands" OR "spectral bands")'
)

WAVE3_QUERIES: List[Tuple[str, str, int]] = [
    (
        "w3_nonmdpi_caption_flagships",
        '("Sci Rep"[Journal] OR "PLoS One"[Journal] OR "ACS Omega"[Journal] OR "ACS Sustain Chem Eng"[Journal] OR '
        '"RSC Adv"[Journal] OR "Green Chem"[Journal] OR "Cellulose (Lond)"[Journal] OR "Wood Sci Technol"[Journal] OR '
        '"Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR "Front Plant Sci"[Journal] OR '
        '"Front Chem"[Journal] OR "Front Energy Res"[Journal] OR "Front Mater"[Journal] OR "Front Bioeng Biotechnol"[Journal] OR '
        '"Biomass Convers Biorefin"[Journal] OR "Waste Biomass Valorization"[Journal] OR "Environ Sci Pollut Res Int"[Journal] OR '
        '"R Soc Open Sci"[Journal] OR "PeerJ"[Journal] OR "J Wood Sci"[Journal] OR "Eur J Wood Wood Prod"[Journal] OR '
        '"Bioenergy Res"[Journal] OR "Bioresour Bioprocess"[Journal] OR "BMC Plant Biol"[Journal] OR "BMC Biotechnol"[Journal] OR '
        '"BMC Chem"[Journal] OR "3 Biotech"[Journal] OR "AMB Express"[Journal] OR "Plant Methods"[Journal] OR '
        '"ChemSusChem"[Journal] OR "Biomacromolecules"[Journal] OR "J Agric Food Chem"[Journal] OR "Energy Fuels"[Journal] OR '
        '"Carbohydr Polym"[Journal] OR "Bioresour Technol"[Journal] OR "Ind Crops Prod"[Journal] OR "Int J Biol Macromol"[Journal] OR '
        '"Food Chem"[Journal] OR "Food Hydrocoll"[Journal] OR "Fuel"[Journal] OR "J Clean Prod"[Journal] OR "Nat Commun"[Journal]) '
        f'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND {CAPTION_PHRASES} AND ("wavenumber" OR "cm-1") '
        'AND ("lignin" OR "cellulose" OR "hemicellulose" OR "biochar" OR "hydrochar" OR "biomass" OR "wood" OR "straw" OR "husk" OR "bagasse" OR "bamboo" OR "sawdust" OR "shell" OR "pomace")',
        3500,
    ),
    (
        "w3_mdpi_caption_wood_lignin_straw",
        '("Polymers (Basel)"[Journal] OR "Materials (Basel)"[Journal] OR "Molecules"[Journal] OR "Int J Mol Sci"[Journal] OR '
        '"Forests"[Journal] OR "Energies"[Journal] OR "Processes"[Journal] OR "Sustainability"[Journal] OR "Foods"[Journal] OR '
        '"Agronomy"[Journal] OR "Plants (Basel)"[Journal] OR "Nanomaterials (Basel)"[Journal] OR "Appl Sci"[Journal] OR '
        '"Coatings"[Journal] OR "Membranes"[Journal] OR "Fibers"[Journal] OR "Separations"[Journal] OR "Gels"[Journal] OR '
        '"Catalysts"[Journal] OR "Biomolecules"[Journal] OR "Antioxidants (Basel)"[Journal]) '
        f'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND {CAPTION_PHRASES} AND ("wavenumber" OR "cm-1") '
        'AND ("lignin"[Title/Abstract] OR "hemicellulose"[Title/Abstract] OR "lignocellulosic"[Title/Abstract] OR '
        '"wood"[Title/Abstract] OR "straw"[Title/Abstract] OR "husk"[Title/Abstract] OR "bagasse"[Title/Abstract] OR '
        '"bamboo"[Title/Abstract] OR "sawdust"[Title/Abstract] OR "bark"[Title/Abstract] OR "hemp"[Title/Abstract] OR '
        '"flax"[Title/Abstract] OR "jute"[Title/Abstract] OR "sisal"[Title/Abstract] OR "kenaf"[Title/Abstract])',
        2500,
    ),
    (
        "w3_mdpi_caption_biochar_shells_pomace",
        '("Polymers (Basel)"[Journal] OR "Materials (Basel)"[Journal] OR "Molecules"[Journal] OR "Int J Mol Sci"[Journal] OR '
        '"Forests"[Journal] OR "Energies"[Journal] OR "Processes"[Journal] OR "Sustainability"[Journal] OR "Foods"[Journal] OR '
        '"Agronomy"[Journal] OR "Plants (Basel)"[Journal] OR "Nanomaterials (Basel)"[Journal] OR "Appl Sci"[Journal]) '
        f'AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND {CAPTION_PHRASES} AND ("wavenumber" OR "cm-1") '
        'AND ("biochar"[Title/Abstract] OR "hydrochar"[Title/Abstract] OR "torrefaction"[Title/Abstract] OR '
        '"activated carbon"[Title/Abstract] OR "nutshell"[Title/Abstract] OR "walnut"[Title/Abstract] OR "hazelnut"[Title/Abstract] OR '
        '"pistachio"[Title/Abstract] OR "coconut shell"[Title/Abstract] OR "palm kernel"[Title/Abstract] OR '
        '"olive pomace"[Title/Abstract] OR "coffee"[Title/Abstract] OR "citrus peel"[Title/Abstract] OR "orange peel"[Title/Abstract] OR '
        '"grape pomace"[Title/Abstract] OR "apple pomace"[Title/Abstract] OR "nanocellulose"[Title/Abstract] OR "pectin"[Title/Abstract])',
        2000,
    ),
    (
        "w3_ash_portlandite_aragonite_dolomite",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND ("Table 1" OR "Table 2" OR "Table 3" OR "Table 4" OR "band assignments" OR "absorption bands") '
        'AND ("wavenumber" OR "cm-1") '
        'AND ("wood ash" OR "biomass ash" OR "straw ash" OR "rice husk ash" OR "biochar" OR "lignocellulosic") '
        'AND ("portlandite" OR "Ca(OH)2" OR "aragonite" OR "dolomite" OR "calcite" OR "3644" OR "855" OR "728" OR "712" OR "875")',
        800,
    ),
]


def parse_article_v43(art: ET.Element) -> Optional[Dict[str, Any]]:
    t_el = art.find(".//front/article-meta/title-group/article-title")
    title = base.clean_text(t_el)
    if STRICT_OFF_TOPIC_TITLE_RE.search(title):
        return None
    # Strip evolved-gas TG-FTIR tables before parsing if any
    rec = v3.parse_article_v3(art)
    if rec is None:
        return None
    full_txt = base.clean_text(art)
    # Reject gas-phase TG-FTIR papers (solid biomass only)
    if w2.CTX_TGFTIR_RE.search(rec["title"]):
        return None
    # Filter out individual observations coming from TG-FTIR evolved-gas tables
    tg_locs: Set[str] = set()
    for tw in art.findall(".//table-wrap"):
        cap = base.clean_text(tw.find("caption"))
        if TG_GAS_CAPTION_RE.search(cap):
            lbl = base.clean_text(tw.find("label")) or tw.attrib.get("id", "Table")
            tg_locs.add(lbl)
    if tg_locs:
        rec["observations"] = [o for o in rec["observations"] if o.get("table_locator") not in tg_locs]
        rec["observation_count"] = len(rec["observations"])
        if rec["observation_count"] < 3:
            return None

    rec["sampling_mode"] = detect_sampling_mode_v4(full_txt)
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

    all_xml: List[Path] = []
    for d in (OLD_CACHE_V2, OLD_CACHE_V3, MEGA_CACHE):
        if d.exists():
            all_xml.extend(sorted(d.glob("*.xml")))
    existing_pmcids = w42.extract_true_article_pmcids(all_xml)
    print(f"Existing cached XML batches: {len(all_xml)} (TRUE cached article PMCIDs: {len(existing_pmcids)})", flush=True)

    if not cache_only:
        id_manifest = MEGA_DIR / "wave3_pmcids.json"
        if id_manifest.exists():
            new_ids = json.loads(id_manifest.read_text(encoding="utf-8"))
            print(f"Loaded {len(new_ids)} Wave-3 PMC IDs from manifest", flush=True)
        else:
            new_ids = []
            seen = set(existing_pmcids)
            for qname, qterm, max_n in WAVE3_QUERIES:
                try:
                    ids = w42.esearch_paginated(qterm, max_n)
                    added = 0
                    for pid in ids:
                        if pid not in seen:
                            seen.add(pid)
                            new_ids.append(pid)
                            added += 1
                    print(f"  esearch {qname:42s} -> {len(ids):4d} returned, {added:4d} new", flush=True)
                except Exception as exc:
                    print(f"  esearch {qname:42s} ERR: {exc}", flush=True)

            MAX_FETCH = 7500
            if len(new_ids) > MAX_FETCH:
                print(f"Total new Wave-3 PMC IDs discovered: {len(new_ids)} (fetching top {MAX_FETCH})", flush=True)
                new_ids = new_ids[:MAX_FETCH]
            else:
                print(f"Total new Wave-3 PMC IDs to fetch: {len(new_ids)}", flush=True)
            id_manifest.write_text(json.dumps(new_ids), encoding="utf-8")

        batch_size = 50
        total_batches = (len(new_ids) + batch_size - 1) // batch_size
        fetched_now = 0
        for bi, idx in enumerate(range(0, len(new_ids), batch_size)):
            chunk = new_ids[idx: idx + batch_size]
            bfile = MEGA_CACHE / f"w3_batch_{bi:04d}.xml"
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
                    print(f"  efetch w3 batch {bi + 1}/{total_batches} ERR: {exc}", flush=True)
                time.sleep(0.36)
            if bfile.exists():
                all_xml.append(bfile)
            if (bi + 1) % 25 == 0 or (bi + 1) == total_batches:
                print(
                    f"  wave3 progress: {bi + 1}/{total_batches} batches "
                    f"({min(len(new_ids), (bi + 1) * batch_size)}/{len(new_ids)} articles, newly fetched={fetched_now})",
                    flush=True,
                )

    all_xml = sorted(set(all_xml))
    print(f"Parsing {len(all_xml)} total XML batch files with strict SCIE + v4.3 parser...", flush=True)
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
            rec = parse_article_v43(art)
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
    print("\n=== PMC v4 WAVE-3 MEGA HARVEST COMPLETE ===")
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
