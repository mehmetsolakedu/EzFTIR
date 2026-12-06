"""Parse verbatim full-text PDF FTIR band assignments extracted via Undermind read_pdfs.

Reads the saved Undermind read_pdfs outputs (24 classic active-SCIE full-text PDFs)
and converts both markdown tables and structured bullet entries into standardized
Layer-2 observation records with exact source_id, cite_key, table_locator, sampling_mode,
species/plant_part/temp_c, and verbatim assignment text.
"""

import json
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import harvest_pmc_scie_ftir as base
import harvest_pmc_v3_rebalance as v3

STEPS_DIR = Path(
    "/Users/mehmetprom4/.gemini/antigravity/brain/cf73d29b-413d-4b42-a230-d227f431cc84/.system_generated/steps"
)
STEP_IDS = ["768", "769", "772", "773", "841", "842", "874", "898", "946", "947", "948"]

EXTRA_UNDERMIND_SOURCES: Dict[str, Dict[str, Any]] = {
    "Vas21": {
        "id": "vassilev2021_acso",
        "cite_key": "Vas21",
        "title": "Mineral Carbonation of Biomass Ashes in Relation to Their CO2 Capture and Storage Potential",
        "authors": "Stanislav V. Vassilev; Christina G. Vassileva; Nadia L. Petrova",
        "journal": "ACS Omega",
        "year": 2021,
        "doi": "10.1021/acsomega.1c01730",
        "verification_tier": "full_text_verified",
    },
    "Sim12": {
        "id": "sim2012_biores",
        "cite_key": "Sim12",
        "title": "Computer-Assisted Analysis of Fourier Transform Infrared (FTIR) Spectra for Characterization of Various Treated and Untreated Agriculture Biomass",
        "authors": "Siong Fong Sim; M. N. Mohamed; N. A. L. M. Irwan; T. C. Suut; S. Samsudin",
        "journal": "BioResources",
        "year": 2012,
        "doi": "10.15376/biores.7.4.5367-5380",
        "verification_tier": "full_text_verified",
    },
    "Cic22": {
        "id": "cichosz2022_sr",
        "cite_key": "Cic22",
        "title": "Original study on mathematical models for analysis of cellulose water content from absorbance/wavenumber shifts in ATR FT-IR spectrum",
        "authors": "Stefan Cichosz; Anna Masek; Katarzyna Dems-Rudnicka",
        "journal": "Scientific Reports",
        "year": 2022,
        "doi": "10.1038/s41598-022-24097-6",
        "verification_tier": "full_text_verified",
    },
    "Kim26": {
        "id": "kim2026_sr",
        "cite_key": "Kim26",
        "title": "Non-destructive prediction of carbonization indices in biochar derived from underutilized forest biomass using ATR-IR chemometric modeling",
        "authors": "Yejin Kim; Bonwook Koo",
        "journal": "Scientific Reports",
        "year": 2026,
        "doi": "10.1038/s41598-026-37261-z",
        "verification_tier": "full_text_verified",
    },
}
KB_JSON = ROOT / "ftir_app" / "data" / "biomass_ftir_kb.json"
OUT_JSON = ROOT / "qa" / "v30_db_build" / "undermind_ft_v3_observations.json"


def _normalize_mode_from_text(txt: str) -> str:
    m = v3.detect_sampling_mode_v3(txt)
    if m != "unspecified":
        return m
    low = txt.lower()
    if "diffuse reflectance" in low or "drift" in low or "k–m" in low or "kubelka" in low:
        return "DRIFTS"
    if "photoacoustic" in low or "pas" in low:
        return "PAS"
    if "diamond atr" in low:
        return "ATR-Diamond"
    if "znse" in low and "atr" in low:
        return "ATR-ZnSe"
    if re.search(r"\batr\b", low):
        return "ATR"
    if re.search(r"\bkbr\b", low):
        return "KBr"
    if "transmission" in low and ("film" in low or "polarized" in low or "pellet" not in low):
        return "Transmission-Film"
    return "unspecified"


def _extract_wns(cell: str) -> List[Tuple[float, float, float]]:
    if not cell or "not specified" in cell.lower() or "no wavenumber" in cell.lower() or "reported as" in cell.lower():
        return []
    # Strip parenthetical notes like "(beech)" or "(treated sample only)"
    cleaned = re.sub(r"\([^)]*\)", " ", cell)
    cleaned = cleaned.replace("−", "-").replace("–", "-").replace("—", "-").replace("~", "").replace("≈", "")
    cleaned = re.sub(r"cm\s*-\s*1", "", cleaned, flags=re.I)
    out: List[Tuple[float, float, float]] = []
    used: List[Tuple[int, int]] = []
    for m in re.finditer(r"(?<![.\d])(\d{3,4}(?:\.\d{1,2})?)\s*-\s*(\d{3,4}(?:\.\d{1,2})?)(?![.\d])", cleaned):
        a, b = float(m.group(1)), float(m.group(2))
        lo, hi = min(a, b), max(a, b)
        if 380.0 <= lo <= 4050.0 and 380.0 <= hi <= 4050.0 and (hi - lo) <= 600.0:
            out.append((round((lo + hi) / 2.0, 2), round(lo, 2), round(hi, 2)))
            used.append(m.span())
    for m in re.finditer(r"(?<![.\d])(\d{3,4}(?:\.\d{1,2})?)(?![.\d])", cleaned):
        if any(s <= m.start() and m.end() <= e for s, e in used):
            continue
        v = float(m.group(1))
        if 380.0 <= v <= 4050.0:
            out.append((round(v, 2), round(v, 2), round(v, 2)))
    # Dedup preserving order
    seen = set()
    uniq = []
    for x in out:
        if x not in seen:
            seen.add(x)
            uniq.append(x)
    return uniq[:6]


def parse_paper_block(cite_key: str, text: str, src: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    obs: List[Dict[str, Any]] = []
    mis: List[Dict[str, Any]] = []
    # Infer default mode & feedstock context from paper block header (first 1500 chars)
    default_mode = _normalize_mode_from_text(text[:1800])
    default_fc, _ = base.classify_feedstock(src.get("title", "") + " " + text[:1500])
    default_tr = base.classify_treatments(src.get("title", "") + " " + text[:1500])
    default_tax = v3.extract_taxonomy_v3(src.get("title", "") + " " + text[:1500], default_fc)

    lines = text.splitlines()
    current_heading = "Main text"
    in_table = False
    headers: List[str] = []

    def push_entry(wn_str: str, assign_raw: str, locator: str, mode_str: str, ctx_str: str) -> None:
        assign = re.sub(r'^[“"\s]+|[”"\s]+$', "", assign_raw).strip()
        if not assign or len(assign) < 4 or not base.is_valid_assignment_text(assign):
            return
        wns = _extract_wns(wn_str)
        if not wns:
            return
        mode = _normalize_mode_from_text(mode_str) if mode_str else default_mode
        if mode == "unspecified":
            mode = default_mode
        fc, _ = base.classify_feedstock(ctx_str + " " + src.get("title", ""))
        if fc == "lignocellulosic_general":
            fc = default_fc
        trs = base.classify_treatments(ctx_str + " " + src.get("title", ""))
        if trs == ["raw_or_general"] and default_tr != ["raw_or_general"]:
            trs = default_tr
        tax = v3.extract_taxonomy_v3(ctx_str + " " + src.get("title", ""), fc)
        if not tax["species_latin"]:
            tax["species_latin"] = default_tax["species_latin"]
            tax["common_name_en"] = default_tax["common_name_en"]
        if tax["plant_part"] == "whole_biomass" and default_tax["plant_part"] != "whole_biomass":
            tax["plant_part"] = default_tax["plant_part"]
        if tax["temp_c"] is None:
            tax["temp_c"] = default_tax["temp_c"]

        for w_c, w_lo, w_hi in wns:
            # Skip huge overview region spans (> 350 cm-1) that don't correspond to a specific band
            if (w_hi - w_lo) > 350.0:
                continue
            m_hit = base.check_misassignment(w_c, assign, "kbr" if mode == "KBr" else mode.lower())
            if m_hit:
                mis.append({
                    "source_id": src["id"],
                    "cite_key": cite_key,
                    "doi": src.get("doi", ""),
                    "journal": src.get("journal", ""),
                    "year": src.get("year"),
                    "table_locator": locator[:80],
                    "reported_wn_cm1": w_c,
                    "sampling_mode": mode,
                    "assignment_verbatim": assign[:320],
                    "rule_code": m_hit["rule_code"],
                    "reason": m_hit["reason"],
                })
                continue
            obs.append({
                "source_id": src["id"],
                "cite_key": cite_key,
                "doi": src.get("doi", ""),
                "journal": src.get("journal", ""),
                "year": src.get("year"),
                "table_locator": locator[:80],
                "reported_wn_cm1": w_c,
                "reported_wn_min_cm1": w_lo,
                "reported_wn_max_cm1": w_hi,
                "sampling_mode": mode,
                "feedstock_class": fc,
                "species_latin": tax["species_latin"],
                "common_name_en": tax["common_name_en"],
                "plant_part": tax["plant_part"],
                "temp_c": tax["temp_c"],
                "treatments": trs,
                "assignment_verbatim": assign[:320],
                "verification_tier": "full_text_verified",
            })

    for i, raw_ln in enumerate(lines):
        ln = raw_ln.strip()
        if ln.startswith("##"):
            current_heading = ln.lstrip("# ").strip()
            in_table = False
            headers = []
            continue

        # 1. Markdown table parsing
        if ln.startswith("|") and ln.endswith("|"):
            cells = [c.strip() for c in ln.strip("|").split("|")]
            if all(re.fullmatch(r"[-:\s]+", c) for c in cells if c):
                in_table = True
                continue
            if not in_table:
                headers = [c.lower() for c in cells]
                continue
            # Data row
            wn_c = ""
            assign_c = ""
            loc_c = current_heading
            mode_c = ""
            ctx_c = ""
            for ci, h in enumerate(headers):
                if ci >= len(cells):
                    break
                val = cells[ci]
                if any(k in h for k in ("wavenumber", "cm", "peak", "band", "position")) and not wn_c:
                    wn_c = val
                elif any(k in h for k in ("verbatim", "assignment")):
                    assign_c = val
                elif any(k in h for k in ("locator", "section", "table")):
                    loc_c = val or current_heading
                elif "mode" in h or "technique" in h or "sampling" in h:
                    mode_c = val
                elif any(k in h for k in ("feedstock", "species", "biomass", "wood", "sample", "treatment", "condition", "polymorph", "category", "source")):
                    ctx_c += " " + val
            if not wn_c and len(cells) > 0:
                wn_c = cells[0]
            if not assign_c and len(cells) >= 2:
                assign_c = cells[-1] if len(cells) >= 4 else cells[1]
            if not ctx_c:
                ctx_c = " ".join(cells[1:])
            push_entry(wn_c, assign_c, loc_c, mode_c, ctx_c)
            continue
        else:
            in_table = False
            headers = []

        # 2. Structured single-line bullet parsing: "- **SW500f, 1580 cm⁻¹** — “is due to...”"
        bm = re.match(r"^[-*]\s+\*\*([^*]{3,110})\*\*\s*[—–-]\s*(.+)$", ln)
        if bm:
            left, right = bm.group(1), bm.group(2)
            qm = re.findall(r'[“"]([^”"]{5,260})[”"]', right)
            assign_txt = "; ".join(qm) if qm else right
            push_entry(left, assign_txt, current_heading, current_heading + " " + right, current_heading + " " + left + " " + right)
            continue

        # 3. Numbered multi-line block parsing: "1. **1739 cm⁻¹ ...**" followed by indented "- **Key:** val"
        nm = re.match(r"^\d+\.\s+\*\*([^*]{3,140})\*\*(.*)$", ln)
        if nm:
            hdr_left = nm.group(1).strip()
            hdr_rest = nm.group(2).strip()
            loc_b = current_heading
            mode_b = ""
            ctx_b = current_heading + " " + hdr_left + " " + hdr_rest
            assign_b = ""
            j = i + 1
            while j < len(lines):
                sub = lines[j].strip()
                if not sub:
                    j += 1
                    continue
                if re.match(r"^(\d+\.\s+\*\*|##|---)", sub):
                    break
                sm = re.match(r"^[-*]\s+\*\*([^:*]+):?\*\*:?\s*(.+)$", sub)
                if sm:
                    k = sm.group(1).lower()
                    v = sm.group(2).strip()
                    if "locator" in k or "location" in k or "section" in k or "table" in k:
                        loc_b = v
                    elif "mode" in k or "sampling" in k:
                        mode_b = v
                    elif "verbatim" in k or "assignment" in k:
                        if not assign_b or "verbatim" in k:
                            qm = re.findall(r'[“"]([^”"]{5,260})[”"]', v)
                            assign_b = "; ".join(qm) if qm else v
                    else:
                        ctx_b += " " + v
                j += 1
            if not assign_b and ("—" in hdr_left or "–" in hdr_left or " - " in hdr_left):
                parts_h = re.split(r"\s*[—–]\s*|\s+-\s+", hdr_left, maxsplit=1)
                if len(parts_h) == 2:
                    hdr_left, assign_b = parts_h[0], parts_h[1]
            if not assign_b and hdr_rest:
                assign_b = hdr_rest.lstrip("—–- :")
            if assign_b:
                push_entry(hdr_left, assign_b, loc_b, mode_b or current_heading, ctx_b)

    # Deduplicate (source_id, rounded wn, lowercase first 40 chars of assignment)
    seen = set()
    uniq_obs = []
    for o in obs:
        key = (o["source_id"], round(o["reported_wn_cm1"], 1), o["assignment_verbatim"].lower()[:45])
        if key not in seen:
            seen.add(key)
            uniq_obs.append(o)
    return uniq_obs, mis


def main() -> None:
    kb = json.loads(KB_JSON.read_text(encoding="utf-8"))
    by_ck = {s["cite_key"]: s for s in kb["sources"]}
    by_ck.update(EXTRA_UNDERMIND_SOURCES)

    all_obs: List[Dict[str, Any]] = []
    all_mis: List[Dict[str, Any]] = []
    per_paper = Counter()

    for sid in STEP_IDS:
        p = STEPS_DIR / sid / "output.txt"
        if not p.exists():
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        # Split on top-level [CiteKey]: headers
        parts = re.split(r"(?m)^\[([A-Za-z0-9_]+)\]:\s*$", txt)
        for idx in range(1, len(parts) - 1, 2):
            ck = parts[idx].strip()
            body = parts[idx + 1]
            src = by_ck.get(ck)
            if not src:
                print("WARNING: cite_key not in KB sources:", ck)
                continue
            o_list, m_list = parse_paper_block(ck, body, src)
            all_obs.extend(o_list)
            all_mis.extend(m_list)
            per_paper[ck] += len(o_list)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(
        json.dumps(
            {
                "extra_sources": list(EXTRA_UNDERMIND_SOURCES.values()),
                "observations": all_obs,
                "misassignments": all_mis,
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print("Parsed Undermind 24 Full-Text Classic PDFs:")
    print("  Total verbatim observations:", len(all_obs))
    print("  Total quarantined misassignments:", len(all_mis))
    print("  Per paper:", per_paper.most_common())
    print("  By sampling_mode:", Counter(o["sampling_mode"] for o in all_obs).most_common())


if __name__ == "__main__":
    main()
