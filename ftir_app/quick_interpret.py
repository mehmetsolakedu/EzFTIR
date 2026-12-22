"""One-Click Quick Interpret orchestrator for EZFTIR v0.5.1.

Combines:
  - Unified spectrum normalization & peak-preserving curve downsampling
  - Physics diagnostics (bounded 3-axis Phase Space [0,1]^3, guarded LOI*/TCI,
    Sellmeier + odd-u Anti-Hermitian Fresnel-KK ATR, Modality Hint, Dark Matter)
  - Metrology (JCGM 100:2008 Analytic GUM, ASTM E1421 self-calibration check,
    and single-source PROVENANCE_CONTRACT)
  - Layer-1 2,238-spectrum 1st-derivative fingerprint matching with top-5 overlay curves
  - Layer-2 103-band Active-SCIE Knowledge Base annotation + corroboration + artifact guards
  - Bilingual (TR/EN) scientifically honest executive summary + CSV/Markdown/BibTeX/JCAMP-DX exports.
"""

import csv
import io
import math
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import ENGINE_NAME, VERSION
from .analysis import analyze
from .biomass_kb import DEFAULT_KB_PROFILE, export_bibtex
from .db import BiomassFTIRDB
from .formats.jcamp import export_jcamp_dx
from .metrology import (
    analytic_gum_propagate,
    astm_e1421_self_check,
    get_provenance_contract,
)
from .physics import (
    compute_loi_star,
    compute_phase_simplex,
    detect_dark_matter_bands,
    infer_optical_modality_hint,
    inverse_fresnel_kk_atr,
    to_absorbance_asc,
)

CURATED_PRESETS: List[Dict[str, Any]] = [
    {
        "preset_id": "avicel_atr",
        "spectrum_id": "SPEC0001",
        "title_en": "Avicel Cellulose (ATR .SPA)",
        "title_tr": "Avicel Selüloz (ATR .SPA)",
        "subtitle_en": "Pure cellulose reference — demonstrates Fresnel-KK C-O recovery (1029.1 -> 1055.7 cm-1)",
        "subtitle_tr": "Saf selüloz referansı — Fresnel–KK C–O kayma düzeltmesi (1029.1 → 1055.7 cm⁻¹)",
        "tag_en": "Cellulose / ATR",
        "tag_tr": "Selüloz / ATR",
    },
    {
        "preset_id": "decayed_pine",
        "spectrum_id": "SPEC0073",
        "title_en": "Brown-Rot Decayed Pine",
        "title_tr": "Kahverengi Çürük Çam Odunu",
        "subtitle_en": "Severe R. placenta decay — demonstrates LOI inversion guard & LOI* correction",
        "subtitle_tr": "Şiddetli R. placenta çürüklüğü — LOI tersinme uyarısı ve LOI* düzeltmesi",
        "tag_en": "Decay / LOI*",
        "tag_tr": "Çürüklük / LOI*",
    },
    {
        "preset_id": "acetyl_pine",
        "spectrum_id": "SPEC0075",
        "title_en": "Acetylated Pine (9% WPG)",
        "title_tr": "Asetillenmiş Çam (%9 WPG)",
        "subtitle_en": "Esterified softwood — high carbonyl axis (Phi_C=O = 0.62) in 3-Axis Phase Space",
        "subtitle_tr": "Esterleşmiş iğne yapraklı odun — 3-Eksenli Faz Uzayında yüksek karbonil ekseni",
        "tag_en": "Acetylated / C=O",
        "tag_tr": "Asetilasyon / C=O",
    },
    {
        "preset_id": "olive_htc_250",
        "spectrum_id": "SPEC0056",
        "title_en": "Olive Pomace HTC (250 °C)",
        "title_tr": "Zeytin Pirinası HTC (250 °C)",
        "subtitle_en": "Hydrothermal carbonization hydrochar — carbonyl dehydration & lignin enrichment",
        "subtitle_tr": "Hidrotermal karbonizasyon hidrokarı — karbonil dehidrasyonu ve lignin zenginleşmesi",
        "tag_en": "Hydrochar 250 °C",
        "tag_tr": "Hidrokar 250 °C",
    },
    {
        "preset_id": "pine_biochar_450",
        "spectrum_id": "SPEC0080",
        "title_en": "Pine Bark Biochar (450 °C)",
        "title_tr": "Çam Kabuğu Biyokömür (450 °C)",
        "subtitle_en": "Pyrolysis biochar — carbohydrate collapse (Phi_L/C = N/A, Phi_cond = 0.97)",
        "subtitle_tr": "Piroliz biyokömürü — karbonhidrat çöküşü (Φ_L/C yok, Φ_cond = 0.97)",
        "tag_en": "Biochar 450 °C",
        "tag_tr": "Biyokömür 450 °C",
    },
    {
        "preset_id": "nist_cellulose_drifts",
        "spectrum_id": "SPEC2236",
        "title_en": "NIST Cellulose (DRIFTS .jdx)",
        "title_tr": "NIST Selüloz (DRIFTS .jdx)",
        "subtitle_en": "NIST WebBook Sigmacell 20 um JCAMP-DX — Kubelka-Munk DRIFTS comparison",
        "subtitle_tr": "NIST WebBook Sigmacell 20 µm JCAMP-DX — Kubelka–Munk DRIFTS karşılaştırması",
        "tag_en": "DRIFTS / .jdx",
        "tag_tr": "DRIFTS / .jdx",
    },
]


def downsample_preserve_peaks(
    points: Sequence[Sequence[float]], max_pts: int = 650
) -> List[List[float]]:
    """Downsample descending (wn, y) points while retaining bucket min & max to preserve sharp peaks."""
    n = len(points)
    if n <= max_pts:
        return [[round(float(p[0]), 2), round(float(p[1]), 5)] for p in points]
    buckets = max(10, (max_pts - 2) // 2)
    out: List[List[float]] = [[round(float(points[0][0]), 2), round(float(points[0][1]), 5)]]
    inner_n = n - 2
    for b in range(buckets):
        lo = 1 + int(b * inner_n / buckets)
        hi = 1 + int((b + 1) * inner_n / buckets)
        if lo >= hi:
            continue
        seg = points[lo:hi]
        min_i = lo
        max_i = lo
        min_v = seg[0][1]
        max_v = seg[0][1]
        for k, p in enumerate(seg, lo):
            v = p[1]
            if v < min_v:
                min_v = v
                min_i = k
            if v > max_v:
                max_v = v
                max_i = k
        if min_i == max_i:
            out.append([round(float(points[min_i][0]), 2), round(float(points[min_i][1]), 5)])
        elif min_i < max_i:
            out.append([round(float(points[min_i][0]), 2), round(float(points[min_i][1]), 5)])
            out.append([round(float(points[max_i][0]), 2), round(float(points[max_i][1]), 5)])
        else:
            out.append([round(float(points[max_i][0]), 2), round(float(points[max_i][1]), 5)])
            out.append([round(float(points[min_i][0]), 2), round(float(points[min_i][1]), 5)])
    out.append([round(float(points[-1][0]), 2), round(float(points[-1][1]), 5)])
    return out


def to_normalized_absorbance_curve(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance", max_pts: int = 380
) -> List[List[float]]:
    """Convert raw spectrum to descending [0, 1]-normalized absorbance curve for reference overlay."""
    xs, ys = to_absorbance_asc(points, y_mode)
    if not xs:
        return []
    ymin = min(ys)
    ymax = max(ys)
    span = ymax - ymin
    if span < 1e-12:
        span = 1.0
    desc = [[xs[i], (ys[i] - ymin) / span] for i in range(len(xs) - 1, -1, -1)]
    return downsample_preserve_peaks(desc, max_pts=max_pts)


def _resolve_sampling_mode(
    requested_mode: str,
    meta_mode: Optional[str],
    modality_hint: Dict[str, Any],
) -> Tuple[str, str, str]:
    """Return (db_sampling_mode, kb_sampling_mode_hint, sampling_mode_source)."""
    req = (requested_mode or "auto").strip()
    req_low = req.lower()

    def _map_known(m: str) -> Tuple[str, str]:
        ml = m.lower()
        if "gas" in ml:
            return "Gas-Phase-Transmission", "unspecified"
        if "atr" in ml and "corrected" in ml:
            return "ATR", "atr_corrected"
        if ("atr" in ml and "ge" in ml) or ml in ("ge", "germanium"):
            return "ATR-Ge", "atr_znse_ge_uncorrected"
        if "znse" in ml:
            return "ATR-ZnSe", "atr_znse_ge_uncorrected"
        if "atr" in ml:
            return "ATR-Diamond", "atr_diamond_uncorrected"
        if "kbr" in ml or "trans" in ml:
            return "KBr", "kbr_transmission"
        if "drift" in ml:
            return "DRIFTS", "drifts"
        return "unspecified", "unspecified"

    if req_low not in ("", "auto"):
        db_m, kb_m = _map_known(req)
        return db_m, kb_m, "user"

    if meta_mode and meta_mode.lower() not in ("", "unspecified"):
        db_m, kb_m = _map_known(meta_mode)
        return db_m, kb_m, "database_metadata"

    likely = modality_hint.get("likely_mode", "inconclusive")
    if likely == "ATR_likely":
        return "ATR-Diamond", "atr_diamond_uncorrected", "heuristic_hint"
    if likely == "KBr_likely":
        # Safety guard (P1-3): NEVER allow a heuristic KBr guess to silence ATR artifact/depth guards
        return "KBr", "unspecified", "heuristic_hint"
    if likely == "DRIFTS":
        return "DRIFTS", "drifts", "heuristic_hint"
    return "unspecified", "unspecified", "unspecified"


def _select_quick_analysis_params(
    points: Sequence[Sequence[float]], y_mode: str = "absorbance"
) -> Tuple[int, float, Dict[str, Any]]:
    """Choose physically scaled QR window and noise/quantization-aware peak prominence.

    Preserves narrow mid-IR bands (FWHM >= 12 cm-1) by targeting an ~8-11 cm-1 polynomial window,
    leaves coarse grids (dx > 5 cm-1) unsmoothed (window=1), and scales prominence down cleanly for
    weak-contact ATR spectra (A_max < 0.15) while rejecting quantization ripples and white noise.
    """
    xs, ys = to_absorbance_asc(points, y_mode)
    n = len(xs)
    if n < 5:
        return 1, 0.02, {
            "absorbance_span": 0.0,
            "absorbance_max": 0.0,
            "mean_step_cm1": None,
            "quantized_export": False,
            "quantization_step_abs": 0.0,
            "weak_signal": False,
            "analysis_window": 1,
            "peak_min_prominence": 0.02,
        }

    y_min = min(ys)
    y_max = max(ys)
    y_span = y_max - y_min
    steps = [xs[i + 1] - xs[i] for i in range(n - 1) if xs[i + 1] > xs[i]]
    mean_dx = (sum(steps) / len(steps)) if steps else 2.0

    d1_abs = [abs(ys[i + 1] - ys[i]) for i in range(n - 1)]
    zero_frac = sum(1 for v in d1_abs if v <= 1e-12) / max(1, len(d1_abs))
    quantized = zero_frac >= 0.15
    q_step = 0.0
    if quantized:
        nz_d1 = sorted(v for v in d1_abs if v > 1e-12)
        if nz_d1:
            q_step = nz_d1[len(nz_d1) // 10]
    d2_abs = sorted(abs(ys[i + 2] - 2.0 * ys[i + 1] + ys[i]) for i in range(n - 2))
    sigma_hf = 0.6053 * d2_abs[len(d2_abs) // 2]

    if mean_dx <= 0.35 and n >= 45:
        win = 21
    elif mean_dx <= 0.65 and n >= 35:
        win = 15
    elif mean_dx <= 1.35 and n >= 25:
        win = 11
    elif mean_dx <= 3.2 and n >= 15:
        win = 5
    elif mean_dx <= 5.0 and quantized and n >= 15:
        win = 5
    else:
        win = 1

    smooth_atten = math.sqrt(max(1.0, float(win)))
    noise_floor = max(1e-4, 10.0 * sigma_hf / smooth_atten, 3.5 * q_step)
    eff_prom = min(0.02, max(0.03 * y_span, noise_floor)) if y_span > 0.0 else 0.02

    return win, round(eff_prom, 6), {
        "absorbance_span": round(y_span, 5),
        "absorbance_max": round(y_max, 5),
        "mean_step_cm1": round(mean_dx, 4),
        "quantized_export": quantized,
        "quantization_step_abs": round(q_step, 5),
        "weak_signal": bool(y_span < 0.12),
        "analysis_window": win,
        "peak_min_prominence": round(eff_prom, 6),
    }


def auto_select_kb_profile(
    simplex: Dict[str, Any],
    top_match: Optional[Dict[str, Any]],
    loi_star: Optional[Dict[str, Any]] = None,
) -> str:
    """Select the most appropriate KB profile from Bounded 3-Axis Phase Space ([0,1]^3) regime + top DB reference."""
    regime = simplex.get("regime_code", "")
    has_carbonate = bool((loi_star or {}).get("carbonate_interference"))
    if regime == "pyrolysis_biochar":
        return "pyrolysis_biochar_ash"
    if regime == "thermochemical_hydrochar_torrefied":
        return "thermochemical_torrefied_hydrochar"
    if regime == "cellulose_rich_or_delignified" and not has_carbonate:
        return "cellulose_pretreated"

    selected = DEFAULT_KB_PROFILE
    if top_match and (top_match.get("similarity_d1") or 0.0) >= 0.72:
        tc = top_match.get("treatment_class", "")
        fc = top_match.get("feedstock_class", "")
        if tc == "pyrolysis_biochar":
            return "pyrolysis_biochar_ash"
        if tc in ("hydrochar_htc", "torrefaction"):
            return "thermochemical_torrefied_hydrochar"
        if tc == "activated_carbon":
            return "activated_biomass_carbon"
        if tc == "biological_decay":
            selected = "wood_weathered_fungal_decay"
        elif tc in ("alkali", "acid", "steam_hydrothermal", "organosolv_ionic"):
            selected = "alkali_acid_pretreated_biomass"
        else:
            fc_map = {
                "softwood": "wood_softwood_G",
                "hardwood": "wood_hardwood_GS",
                "isolated_lignocellulosic_polymer": "cellulose_pretreated",
                "bamboo": "bamboo_woody_grass",
                "rice_husk_straw": "rice_husk_straw_high_silica",
                "cereal_straw_grass": "cereal_straw_wheat_barley",
                "bast_leaf_fiber": "bast_leaf_natural_fibers",
                "agro_pomace_husk": "olive_pomace_fruit_stones",
                "nutshell_fruit_stone": "nutshells_temperate",
            }
            if fc in fc_map:
                selected = fc_map[fc]
    elif regime == "lignin_enriched_or_decayed":
        selected = "wood_weathered_fungal_decay"

    # When carbonate/calcite (1420+873 cm-1) is present, ensure calcite bands BIO25/BIO46 are
    # included without relabeling woody/general lignocellulose as herbaceous grass:
    # condensed/charred matrices -> pyrolysis_biochar_ash; others -> raw_lignocellulosic_general.
    phi_cond_v = simplex.get("phi_cond")
    if has_carbonate:
        if (
            regime in ("pyrolysis_biochar", "mineral_or_depleted_char", "thermochemical_hydrochar_torrefied")
            or (phi_cond_v is not None and phi_cond_v >= 0.45)
        ):
            return "pyrolysis_biochar_ash"
        if selected in (
            "wood_softwood_G",
            "wood_hardwood_GS",
            "cellulose_pretreated",
            "isolated_lignin",
            "wood_weathered_fungal_decay",
            "alkali_acid_pretreated_biomass",
            "olive_pomace_fruit_stones",
            "nutshells_temperate",
        ):
            return DEFAULT_KB_PROFILE
    return selected


def _csv_safe(value: Any) -> Any:
    """Neutralize spreadsheet formula injection on string cells (leaves numbers untouched)."""
    if value is None or isinstance(value, (int, float)):
        return value
    text = str(value)
    if text and text[0] in ("=", "+", "-", "@", "\t", "\r"):
        return "'" + text
    return text


def _build_peaks_csv(peaks: Sequence[Dict[str, Any]]) -> str:
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow([
        "wavenumber_cm1",
        "intensity_abs",
        "prominence",
        "band_id",
        "constituent",
        "assignment_en",
        "scie_median_cm1",
        "scie_n_obs",
    ])
    for p in peaks:
        kb = p.get("kb_primary") or {}
        st = kb.get("empirical_stats") or {}
        is_art = bool(p.get("quarantined_artifact"))
        art_flags = [str(f) for f in (p.get("artifact_flags") or []) if f]
        constituent = kb.get("constituent") or ("artifact" if is_art else "")
        assignment_en = kb.get("assignment_en") or (
            ("QUARANTINED ARTIFACT: " + ", ".join(art_flags)) if (is_art and art_flags) else ("QUARANTINED ARTIFACT" if is_art else "")
        )
        if p.get("carbonate_overlap_note_en"):
            if assignment_en:
                assignment_en = "%s [Note: %s]" % (assignment_en, p["carbonate_overlap_note_en"])
            else:
                assignment_en = "[Note: %s]" % p["carbonate_overlap_note_en"]
        w.writerow([
            round(float(p["wavenumber_cm1"]), 2),
            round(float(p["intensity"]), 5),
            round(float(p.get("prominence") or 0.0), 5),
            _csv_safe(kb.get("band_id", "")),
            _csv_safe(constituent),
            _csv_safe(assignment_en),
            st.get("median_wn", ""),
            st.get("n_obs", ""),
        ])
    return buf.getvalue()


def _fmt_md_opt(val: Any) -> str:
    return "N/A" if val is None else str(val)


def _build_markdown_reports(
    label: str,
    input_summary: Dict[str, Any],
    exec_sum: Dict[str, Any],
    simplex: Dict[str, Any],
    loi: Dict[str, Any],
    matches: Sequence[Dict[str, Any]],
    peaks: Sequence[Dict[str, Any]],
) -> Tuple[str, str]:
    # EN Markdown
    en_lines = [
        "# %s v%s Quick Interpret Report — %s" % (ENGINE_NAME, VERSION, label),
        "",
        "- **Range:** %.1f – %.1f cm⁻¹ (%d points, format: `%s`)" % (
            input_summary["wn_range"][0], input_summary["wn_range"][1],
            input_summary["n_points"], input_summary["format"],
        ),
        "- **Sampling Mode Used:** `%s` (source: `%s`)" % (
            input_summary["sampling_mode_used"], input_summary["sampling_mode_source"],
        ),
        "- **Peak Detection:** QR window = `%d`, min prominence = `%.5g A`" % (
            input_summary.get("analysis_window", 1),
            input_summary.get("peak_min_prominence", 0.02),
        ),
        "- **KB Profile:** `%s`" % input_summary["profile_used"],
        "- **3-Axis Phase Space ([0,1]^3):** Φ_L/C = `%s`, Φ_cond = `%s`, Φ_C=O = `%s` — *%s*" % (
            _fmt_md_opt(simplex["phi_lc"]), _fmt_md_opt(simplex["phi_cond"]), _fmt_md_opt(simplex["phi_co"]), simplex["regime_en"],
        ),
        "- **Crystallinity Indices:** LOI = `%s`, LOI* = `%s`, TCI = `%s`" % (
            _fmt_md_opt(loi["loi_classic"]), _fmt_md_opt(loi["loi_star"]), _fmt_md_opt(loi["tci_classic"]),
        ),
        "",
        "## Executive Summary",
        exec_sum["summary_en"],
        "",
        "## Top-5 Nearest Open-Access Reference Spectra (1800–650 cm⁻¹ 1st-Derivative Cosine)",
        "| Rank | Spectrum ID | Similarity | Mode Match | Sample | Source |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for i, m in enumerate(matches, 1):
        en_lines.append(
            "| %d | `%s` | %.4f | `%s` | %s | %s (%s) |" % (
                i, m["spectrum_id"], m["similarity_d1"], m["optical_mode_match"],
                m["sample_label"].replace("|", "/"), m["cite_key"], m["year"],
            )
        )
    en_lines.extend([
        "",
        "## Detected Peaks & Active-SCIE Band Assignments",
        "| Wavenumber (cm⁻¹) | Abs. | Band ID | Constituent | Assignment | SCIE Median (N) |",
        "| --- | --- | --- | --- | --- | --- |",
    ])
    for p in peaks[:25]:
        kb = p.get("kb_primary") or {}
        st = kb.get("empirical_stats") or {}
        is_art = bool(p.get("quarantined_artifact"))
        art_flags = [str(f) for f in (p.get("artifact_flags") or []) if f]
        const_en = kb.get("constituent") or ("artifact" if is_art else "-")
        assign_en = kb.get("assignment_en") or (
            ("[ARTIFACT] " + ", ".join(art_flags)) if (is_art and art_flags) else ("[ARTIFACT]" if is_art else "-")
        )
        if p.get("carbonate_overlap_note_en"):
            assign_en = "%s *(Note: %s)*" % (assign_en, p["carbonate_overlap_note_en"])
        med_str = ("%.1f (N=%d)" % (st["median_wn"], st["n_obs"])) if st.get("median_wn") else "-"
        en_lines.append(
            "| %.1f | %.4f | %s | %s | %s | %s |" % (
                p["wavenumber_cm1"], p["intensity"], kb.get("band_id", "-"),
                const_en, assign_en.replace("|", "/"), med_str,
            )
        )
    en_lines.extend(["", "> *Caveat:* " + exec_sum["caveat_en"]])

    # TR Markdown
    tr_lines = [
        "# %s v%s Hızlı Yorum Raporu — %s" % (ENGINE_NAME, VERSION, label),
        "",
        "- **Aralık:** %.1f – %.1f cm⁻¹ (%d nokta, format: `%s`)" % (
            input_summary["wn_range"][0], input_summary["wn_range"][1],
            input_summary["n_points"], input_summary["format"],
        ),
        "- **Kullanılan Optik Mod:** `%s` (kaynak: `%s`)" % (
            input_summary["sampling_mode_used"], input_summary["sampling_mode_source"],
        ),
        "- **Pik Tespiti:** QR pencere = `%d`, min. belirginlik = `%.5g A`" % (
            input_summary.get("analysis_window", 1),
            input_summary.get("peak_min_prominence", 0.02),
        ),
        "- **KB Profili:** `%s`" % input_summary["profile_used"],
        "- **3-Eksenli Faz Uzayı ([0,1]³):** Φ_L/C = `%s`, Φ_cond = `%s`, Φ_C=O = `%s` — *%s*" % (
            _fmt_md_opt(simplex["phi_lc"]), _fmt_md_opt(simplex["phi_cond"]), _fmt_md_opt(simplex["phi_co"]), simplex["regime_tr"],
        ),
        "- **Kristallik İndeksleri:** LOI = `%s`, LOI* = `%s`, TCI = `%s`" % (
            _fmt_md_opt(loi["loi_classic"]), _fmt_md_opt(loi["loi_star"]), _fmt_md_opt(loi["tci_classic"]),
        ),
        "",
        "## Özet Değerlendirme",
        exec_sum["summary_tr"],
        "",
        "## En Yakın 5 Açık Erişim Referans Spektrum (1800–650 cm⁻¹ 1. Türev Kosinüs)",
        "| Sıra | Spektrum ID | Benzerlik | Optik Mod | Örnek | Kaynak |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for i, m in enumerate(matches, 1):
        tr_lines.append(
            "| %d | `%s` | %.4f | `%s` | %s | %s (%s) |" % (
                i, m["spectrum_id"], m["similarity_d1"], m["optical_mode_match"],
                m["sample_label"].replace("|", "/"), m["cite_key"], m["year"],
            )
        )
    tr_lines.extend([
        "",
        "## Tespit Edilen Pikler ve Aktif-SCIE Bant Atamaları",
        "| Dalga Sayısı (cm⁻¹) | Abs. | Bant ID | Bileşen | Atama | SCIE Medyan (N) |",
        "| --- | --- | --- | --- | --- | --- |",
    ])
    for p in peaks[:25]:
        kb = p.get("kb_primary") or {}
        st = kb.get("empirical_stats") or {}
        is_art = bool(p.get("quarantined_artifact"))
        art_flags = [str(f) for f in (p.get("artifact_flags") or []) if f]
        const_tr = kb.get("constituent") or ("artefakt" if is_art else "-")
        assign_tr = (kb.get("assignment_tr") or kb.get("assignment_en")) or (
            ("[ARTEFAKT] " + ", ".join(art_flags)) if (is_art and art_flags) else ("[ARTEFAKT]" if is_art else "-")
        )
        if p.get("carbonate_overlap_note_tr") or p.get("carbonate_overlap_note_en"):
            assign_tr = "%s *(Not: %s)*" % (assign_tr, p.get("carbonate_overlap_note_tr") or p.get("carbonate_overlap_note_en"))
        med_str = ("%.1f (N=%d)" % (st["median_wn"], st["n_obs"])) if st.get("median_wn") else "-"
        tr_lines.append(
            "| %.1f | %.4f | %s | %s | %s | %s |" % (
                p["wavenumber_cm1"], p["intensity"], kb.get("band_id", "-"),
                const_tr, assign_tr.replace("|", "/"), med_str,
            )
        )
    tr_lines.extend(["", "> *Uyarı:* " + exec_sum["caveat_tr"]])
    return "\n".join(en_lines) + "\n", "\n".join(tr_lines) + "\n"


def _combine_bibtex_ascii(db: BiomassFTIRDB, kb_source_ids: Sequence[str], match_spectrum_ids: Sequence[str]) -> str:
    entries: List[str] = []
    seen_keys: set = set()

    # 1. Matched Layer-1 DB reference BibTeX entries (pure 7-bit ASCII stored in SQLite)
    for sid in match_spectrum_ids:
        sp = db.get_spectrum(sid, include_points=False)
        if not sp:
            continue
        ck = sp.get("cite_key") or ""
        bib = (sp.get("bibtex_ascii") or "").strip()
        if ck and bib and ck not in seen_keys:
            seen_keys.add(ck)
            entries.append(bib)

    # 2. Cited KB sources (cap at 12 most central sources to keep snippet compact & paper-ready)
    valid_kb_sids = list(dict.fromkeys(kb_source_ids))[:12]
    if valid_kb_sids:
        try:
            kb_bib = export_bibtex(source_ids=valid_kb_sids, export_all=False)
            raw_text = kb_bib.get("bibtex", "")
            for block in raw_text.strip().split("\n\n"):
                b = block.strip()
                if not b:
                    continue
                first_line = b.splitlines()[0]
                ck = first_line.split("{", 1)[1].rstrip(",").strip() if "{" in first_line else b[:24]
                if ck not in seen_keys:
                    seen_keys.add(ck)
                    # Guarantee pure 7-bit ASCII
                    entries.append(b.encode("ascii", "ignore").decode("ascii"))
        except ValueError:
            pass

    return ("\n\n".join(entries) + "\n") if entries else ""


def run_quick_interpret(
    db: BiomassFTIRDB,
    spectrum_dict: Dict[str, Any],
    sampling_mode: str = "auto",
    kb_profile: str = "auto",
    include_fresnel_kk: bool = True,
    top_k: int = 5,
    theta_deg: float = 45.0,
    n_inf: float = 1.50,
    delta_theta_deg: float = 0.0,
    crystal_override: Optional[str] = None,
) -> Dict[str, Any]:
    """Run full physics-aware + DB-backed + GUM-uncertainty 1-click FTIR interpretation."""
    t_start = time.perf_counter()
    pts = spectrum_dict["points"]
    y_mode_orig = spectrum_dict.get("y_mode_orig") or spectrum_dict.get("y_mode") or "absorbance"
    label = spectrum_dict.get("label") or spectrum_dict.get("filename") or "Uploaded Spectrum"

    # 1. Physics diagnostics (fast, pure stdlib)
    modality_hint = infer_optical_modality_hint(pts, y_mode_orig)
    phase_simplex = compute_phase_simplex(pts, y_mode_orig)
    loi_star = compute_loi_star(pts, y_mode_orig)
    dark_matter = detect_dark_matter_bands(pts, y_mode_orig)

    db_mode, kb_mode_hint, mode_source = _resolve_sampling_mode(
        sampling_mode, spectrum_dict.get("sampling_mode"), modality_hint
    )

    # 2. Layer-1 Fingerprint Matching against 2,238 open-access biomass spectra
    match_res = db.match_spectrum(
        pts,
        y_mode=y_mode_orig,
        query_sampling_mode=db_mode,
        top_k=max(1, min(10, int(top_k))),
        max_per_source=1,
    )
    matches = match_res.get("matches", [])
    top_match = matches[0] if matches else None

    # Attach downsampled normalized absorbance overlays and live v0.5.1 G1-G6 guarded indices for top matches
    for m in matches:
        ref_sp = db.get_spectrum(m["spectrum_id"], include_points=True)
        if ref_sp:
            m["overlay_points"] = to_normalized_absorbance_curve(
                ref_sp["points"], ref_sp["y_mode_orig"], max_pts=380
            )
            ref_pre = dict(ref_sp.get("precomputed_indices") or {})
            ref_lo = compute_loi_star(ref_sp["points"], ref_sp["y_mode_orig"])
            ref_pre["loi_classic"] = ref_lo.get("loi_classic")
            ref_pre["loi_star"] = ref_lo.get("loi_star")
            ref_pre["tci_classic"] = ref_lo.get("tci_classic")
            ref_pre["tci_state"] = ref_lo.get("tci_state")
            ref_pre["warning_code"] = ref_lo.get("warning_code")
            m["precomputed_indices"] = ref_pre
        else:
            m["overlay_points"] = []

    # 3. Auto-select or apply user-chosen KB profile
    eff_profile = (
        auto_select_kb_profile(phase_simplex, top_match, loi_star=loi_star)
        if (not kb_profile or kb_profile.strip().lower() == "auto")
        else kb_profile.strip()
    )

    # Prepare series object compatible with ftir_app.analysis.analyze() preserving true y_mode (P-05)
    analyze_y_mode = (
        y_mode_orig
        if y_mode_orig in ("absorbance", "transmittance_pct", "transmittance_frac", "kubelka_munk", "reflectance", "log_1_over_r")
        else "absorbance"
    )
    analyze_pts = pts

    eff_window, eff_prom, signal_quality = _select_quick_analysis_params(analyze_pts, analyze_y_mode)
    series_for_analyze = {
        "id": spectrum_dict.get("id", "quick"),
        "label": label,
        "source_units": {"x": "cm-1", "y": analyze_y_mode},
        "points": analyze_pts,
    }
    an_res = analyze(
        series_for_analyze,
        target_y_mode="absorbance",
        baseline_method="none",
        window=eff_window,
        peak_min_prominence=eff_prom,
        peak_min_distance_cm1=12.0,
        peak_max_count=28,
        kb_enabled=True,
        kb_profile=eff_profile,
        kb_tolerance_cm1=12.0,
        sampling_mode_hint=kb_mode_hint,
        detect_d2_shoulders=False,
        resolve_tied_plateaus=True,
    )

    # 4. Inverse Fresnel-KK ATR preview (strictly opt-in when sampling mode is unspecified/inconclusive,
    # so unlabeled KBr, DRIFTS, or gas-phase uploads are never artificially blue-shifted)
    fresnel_applicable = (
        kb_mode_hint not in ("kbr_transmission", "drifts", "atr_corrected")
        and (db_mode in ("ATR-Diamond", "ATR-ZnSe", "ATR-Ge") or crystal_override is not None)
    )
    kk_crystal = (
        crystal_override
        if crystal_override
        else ("Ge" if db_mode == "ATR-Ge" else ("ZnSe" if db_mode == "ATR-ZnSe" else "Diamond"))
    )
    if include_fresnel_kk and fresnel_applicable:
        fresnel_kk = inverse_fresnel_kk_atr(
            pts,
            y_mode_orig,
            crystal=kk_crystal,
            theta_deg=theta_deg,
            n_inf=n_inf,
            delta_theta_deg=delta_theta_deg,
        )
        fresnel_kk["applicable"] = bool(fresnel_kk.get("available"))
        if fresnel_kk.get("available"):
            fresnel_kk["overlay_points_norm"] = to_normalized_absorbance_curve(
                fresnel_kk["points"], "absorbance", max_pts=450
            )
            oc = fresnel_kk.get("optical_constants") or {}
            if oc.get("n2"):
                fresnel_kk["optical_constants_summary"] = {
                    "channels": ["n2", "k2", "alpha_cm1", "eps_re", "eps_im", "nu_eps_im", "cm_im"],
                    "n2_range": [round(min(oc["n2"]), 4), round(max(oc["n2"]), 4)],
                    "k2_max": round(max(oc["k2"]), 5),
                    "eps_im_max": round(max(oc["eps_im"]), 5),
                    "eps_im_co_peak_cm1": fresnel_kk.get("eps_im_co_peak_cm1"),
                }
    else:
        mode_lbl = db_mode if db_mode != "unspecified" else "unspecified / inconclusive"
        fresnel_kk = {
            "available": False,
            "applicable": False,
            "reason_en": (
                "Inverse Fresnel-KK ATR correction is disabled for %s spectra. Select ATR-Diamond, ATR-ZnSe, or "
                "ATR-Ge explicitly if this spectrum was acquired in uncorrected ATR mode; running ATR inversion "
                "on KBr, DRIFTS, or gas-phase spectra introduces artificial blue-shifts."
                % mode_lbl
            ),
            "reason_tr": (
                "Ters Fresnel–KK ATR düzeltmesi %s spektrumları için kapalıdır. Spektrum düzeltilmemiş ATR "
                "modunda ölçüldüyse ATR-Diamond, ATR-ZnSe veya ATR-Ge seçeneğini açıkça seçin (KBr, DRIFTS "
                "veya gaz fazında yapay mavi kayma oluşur)."
                % mode_lbl
            ),
        }

    # 4b. Metrology: Analytic Type-A/B GUM (<1 ms) and ASTM E1421 passive CO2 check
    xs_asc, ys_asc = to_absorbance_asc(pts, y_mode_orig)
    gum_uncertainty = analytic_gum_propagate(phase_simplex, loi_star)
    astm_e1421 = astm_e1421_self_check(xs_asc, ys_asc, mode="auto") if len(xs_asc) >= 20 else {
        "available": False,
        "status": "INSUFFICIENT_POINTS",
    }

    # Build absorbance plot curve from an_res["data"] (filtering None / non-finite points from T <= 0 safely)
    data_blk = an_res.get("data") or {}
    wn_arr = data_blk.get("wavenumber_cm1") or []
    y_arr = data_blk.get("corrected_y") or data_blk.get("working_y") or []
    raw_abs_pts = [
        [float(x), float(y)]
        for x, y in zip(wn_arr, y_arr)
        if x is not None and y is not None and math.isfinite(float(x)) and math.isfinite(float(y))
    ]
    plot_curve_abs = downsample_preserve_peaks(raw_abs_pts, max_pts=720)
    plot_curve_norm = to_normalized_absorbance_curve(pts, y_mode_orig, max_pts=520)

    # 5. Executive Summary (TR & EN, scientifically conservative & transparent)
    kb_block = an_res.get("biomass_kb") or {}
    corroborated = [c for c in kb_block.get("corroborations", []) if c.get("status") == "corroborated"]
    partial_multi = [
        c for c in kb_block.get("corroborations", [])
        if c.get("status") == "partial" and (c.get("matched_count") or 0) >= 2
    ]
    artifacts_hit = kb_block.get("artifact_alerts", [])
    has_carbonate = bool(loi_star.get("carbonate_interference"))

    # Join compact primary (+ secondary) KB candidates onto each peak (for UI table + CSV/Markdown export)
    fm_by_pnum = {
        fm.get("peak_number"): fm
        for fm in kb_block.get("feature_matches", [])
        if fm.get("peak_number") is not None
    }
    enriched_peaks: List[Dict[str, Any]] = []
    for p in an_res.get("peaks", []):
        pc = dict(p)
        fm = fm_by_pnum.get(p.get("peak_number"))
        if fm:
            pc["quarantined_artifact"] = bool(fm.get("quarantined_artifact"))
            pc["artifact_flags"] = fm.get("artifact_flags", [])
            cands = list(fm.get("candidates") or [])
            if cands:
                wn_cand = float(p.get("wavenumber_cm1") or 0.0)
                if has_carbonate:
                    prefer_bid = (
                        "BIO25"
                        if 1405.0 <= wn_cand <= 1450.0
                        else ("BIO46" if 865.0 <= wn_cand <= 884.0 else "")
                    )
                    if prefer_bid:
                        hit_idx = next((i for i, cx in enumerate(cands) if cx.get("band_id") == prefer_bid), None)
                        if hit_idx is not None and hit_idx > 0:
                            cands.insert(0, cands.pop(hit_idx))
                c0 = cands[0]
                st0 = c0.get("empirical_stats") or {}
                pc["kb_primary"] = {
                    "band_id": c0.get("band_id"),
                    "constituent": c0.get("constituent"),
                    "name_en": c0.get("name_en"),
                    "name_tr": c0.get("name_tr"),
                    "assignment_en": c0.get("assignment_en"),
                    "assignment_tr": c0.get("assignment_tr"),
                    "overlap_caution_en": c0.get("overlap_caution_en", ""),
                    "overlap_caution_tr": c0.get("overlap_caution_tr", ""),
                    "delta_cm1": c0.get("delta_cm1"),
                    "match_zone": c0.get("match_zone"),
                    "empirical_stats": {
                        "n_obs": st0.get("n_obs"),
                        "n_sources": st0.get("n_sources"),
                        "median_wn": st0.get("median_wn"),
                        "q25_wn": st0.get("q25_wn"),
                        "q75_wn": st0.get("q75_wn"),
                        "atr_minus_kbr_cm1": st0.get("atr_minus_kbr_cm1"),
                    },
                }
                if len(cands) > 1:
                    c1 = cands[1]
                    pc["kb_secondary"] = {
                        "band_id": c1.get("band_id"),
                        "constituent": c1.get("constituent"),
                        "name_en": c1.get("name_en"),
                        "name_tr": c1.get("name_tr"),
                    }
        wn_p = float(p.get("wavenumber_cm1") or 0.0)
        if has_carbonate and not pc.get("quarantined_artifact"):
            if 1405.0 <= wn_p <= 1450.0:
                pc["carbonate_overlap_note_en"] = "Strong CaCO3/CO3^2- v3 overlap (co-occurs with sharp ~873 cm-1 v2)."
                pc["carbonate_overlap_note_tr"] = "Güçlü CaCO₃/CO₃²⁻ ν₃ örtüşmesi (keskin ~873 cm⁻¹ ν₂ ile eşzamanlı)."
            elif 865.0 <= wn_p <= 884.0:
                pc["carbonate_overlap_note_en"] = "Diagnostic CaCO3/CO3^2- v2 bend (co-occurs with strong ~1420 cm-1 v3)."
                pc["carbonate_overlap_note_tr"] = "Tanısal CaCO₃/CO₃²⁻ ν₂ eğilmesi (güçlü ~1420 cm⁻¹ ν₃ ile eşzamanlı)."
        enriched_peaks.append(pc)

    if top_match:
        tm_en = (
            "Nearest open-access reference in 1800-650 cm-1 (1st-derivative cosine): %s (%s, %s; r = %.3f, optical match: %s)."
            % (
                top_match["sample_label"], top_match["cite_key"], top_match["year"],
                top_match["similarity_d1"], top_match["optical_mode_match"],
            )
        )
        tm_tr = (
            "1800–650 cm⁻¹ parmak izinde en yakın açık-erişim referans (1. türev kosinüs): %s (%s, %s; r = %.3f, optik uyum: %s)."
            % (
                top_match["sample_label"], top_match["cite_key"], top_match["year"],
                top_match["similarity_d1"], top_match["optical_mode_match"],
            )
        )
    else:
        tm_en = "No reference spectrum achieved sufficient 1800-650 cm-1 overlap."
        tm_tr = "1800–650 cm⁻¹ bölgesinde yeterli örtüşme sağlayan referans bulunamadı."

    if corroborated:
        corr_en = "Corroborated chemical families: %s." % ", ".join(c["name_en"] for c in corroborated[:4])
        corr_tr = "Çoklu-bant ile teyit edilen bileşik aileleri: %s." % ", ".join(c["name_tr"] for c in corroborated[:4])
    elif partial_multi:
        part_en = ", ".join(
            "%s (%d/%d at %s cm-1)" % (
                c["name_en"],
                c["matched_count"],
                c["total_bands"],
                ", ".join("%.0f" % w for w in c.get("matched_wavenumbers_cm1", [])),
            )
            for c in partial_multi[:3]
        )
        part_tr = ", ".join(
            "%s (%d/%d: %s cm⁻¹)" % (
                c["name_tr"],
                c["matched_count"],
                c["total_bands"],
                ", ".join("%.0f" % w for w in c.get("matched_wavenumbers_cm1", [])),
            )
            for c in partial_multi[:3]
        )
        corr_en = "No multi-band corroboration group reached full threshold; partial multi-band signals (inspect cautiously): %s." % part_en
        corr_tr = "Tam eşiğe ulaşan çoklu-bant teyit grubu yok; kısmi çoklu-bant sinyalleri (ihtiyatla inceleyin): %s." % part_tr
    else:
        corr_en = "No multi-band corroboration group reached full threshold; inspect individual peaks."
        corr_tr = "Tam eşiğe ulaşan çoklu-bant teyit grubu yok; tekil pikleri inceleyin."

    extra_en: List[str] = [phase_simplex["regime_en"] + ".", tm_en, corr_en]
    extra_tr: List[str] = [phase_simplex["regime_tr"] + ".", tm_tr, corr_tr]
    if loi_star.get("loi_inversion_warning"):
        extra_en.append(loi_star["warning_en"])
        extra_tr.append(loi_star["warning_tr"])
    if artifacts_hit:
        extra_en.append("Artifact guard triggered (%d): %s." % (len(artifacts_hit), ", ".join(a["name_en"] for a in artifacts_hit[:3])))
        extra_tr.append("Artefakt koruması tetiklendi (%d): %s." % (len(artifacts_hit), ", ".join(a["name_tr"] for a in artifacts_hit[:3])))

    executive_summary = {
        "regime_label_en": phase_simplex["regime_en"],
        "regime_label_tr": phase_simplex["regime_tr"],
        "summary_en": " ".join(extra_en),
        "summary_tr": " ".join(extra_tr),
        "corroborated_count": len(corroborated),
        "partial_corroboration_count": len(partial_multi),
        "artifact_count": len(artifacts_hit),
        "caveat_en": match_res["honesty_notice_en"],
        "caveat_tr": match_res["honesty_notice_tr"],
    }

    input_notes = list(spectrum_dict.get("notes", []))
    if signal_quality["weak_signal"] or signal_quality["quantized_export"]:
        q_parts: List[str] = []
        if signal_quality["weak_signal"]:
            q_parts.append("weak absorbance span (ΔA=%.4f, A_max=%.4f)" % (
                signal_quality["absorbance_span"], signal_quality["absorbance_max"]
            ))
        if signal_quality["quantized_export"]:
            q_parts.append("quantized export steps (ΔA_q≈%.5f)" % signal_quality["quantization_step_abs"])
        input_notes.append(
            "Adaptive peak detection (%d-pt QR smoothing, min prominence %.5g A) applied for %s."
            % (eff_window, eff_prom, " + ".join(q_parts))
        )

    input_summary = {
        "label": label,
        "filename": spectrum_dict.get("filename") or "",
        "spectrum_id": spectrum_dict.get("spectrum_id"),
        "format": spectrum_dict.get("format", "database_spectrum"),
        "n_points": len(pts),
        "wn_range": [round(float(min(p[0] for p in pts)), 1), round(float(max(p[0] for p in pts)), 1)],
        "y_mode_detected": y_mode_orig,
        "sampling_mode_used": db_mode,
        "kb_sampling_mode_hint": kb_mode_hint,
        "sampling_mode_source": mode_source,
        "profile_used": eff_profile,
        "analysis_window": eff_window,
        "peak_min_prominence": eff_prom,
        "signal_quality": signal_quality,
        "point_sha256": spectrum_dict.get("point_sha256", ""),
        "notes": input_notes,
    }

    peaks = enriched_peaks
    peaks_csv = _build_peaks_csv(peaks)
    md_en, md_tr = _build_markdown_reports(
        label, input_summary, executive_summary, phase_simplex, loi_star, matches, peaks
    )
    kb_sids = list(kb_block.get("matched_source_ids", []))
    bib_ascii = _combine_bibtex_ascii(db, kb_sids, [m["spectrum_id"] for m in matches])
    jcamp_dx_text = export_jcamp_dx(
        pts,
        title=label,
        y_mode=y_mode_orig,
        sampling_mode=db_mode,
        metadata={
            "ENGINE": "%s %s" % (ENGINE_NAME, VERSION),
            "PROFILE": eff_profile,
            "POINT_SHA256": spectrum_dict.get("point_sha256", ""),
        },
    )
    jcamp_dx_corrected = ""
    if fresnel_kk.get("available") and fresnel_kk.get("points"):
        jcamp_dx_corrected = export_jcamp_dx(
            fresnel_kk["points"],
            title="%s (Fresnel-KK ATR Corrected)" % label,
            y_mode="absorbance",
            sampling_mode="ATR-Corrected-KK",
            metadata={
                "ENGINE": "%s %s" % (ENGINE_NAME, VERSION),
                "CRYSTAL": kk_crystal,
                "THETA_DEG": str(theta_deg),
                "N_INF": str(n_inf),
                "POINT_SHA256": spectrum_dict.get("point_sha256", ""),
            },
        )

    # Enforce v0.5.1 G1-G6 spectral guard consistency on kb_indices (never leak unguarded LOI/TCI)
    guarded_kb_indices: List[Dict[str, Any]] = []
    for idx_item in (kb_block.get("indices") or []):
        item_copy = dict(idx_item)
        idx_id = item_copy.get("id")
        if idx_id == "LOI" and loi_star.get("loi_star") is None:
            item_copy["status"] = "suppressed_spectral_guard"
            item_copy["height_ratio"] = None
            item_copy["area_ratio"] = None
            item_copy["guard_warning_code"] = loi_star.get("warning_code", "")
            item_copy["guard_warning_en"] = loi_star.get("warning_en", "")
            item_copy["guard_warning_tr"] = loi_star.get("warning_tr", "")
        elif idx_id == "TCI":
            tci_st = loi_star.get("tci_state", "UNAVAILABLE")
            item_copy["tci_state"] = tci_st
            if tci_st == "SUPPRESSED":
                item_copy["status"] = "suppressed_spectral_guard"
                item_copy["height_ratio"] = None
                item_copy["area_ratio"] = None
                item_copy["guard_warning_code"] = loi_star.get("tci_warning_code", "")
            elif tci_st == "DEGRADED":
                item_copy["guard_warning_code"] = loi_star.get("tci_warning_code", "")
        guarded_kb_indices.append(item_copy)

    elapsed_ms = round((time.perf_counter() - t_start) * 1000.0, 2)
    return {
        "elapsed_ms": elapsed_ms,
        "input_summary": input_summary,
        "executive_summary": executive_summary,
        "modality_hint": modality_hint,
        "phase_simplex": phase_simplex,
        "loi_star": loi_star,
        "dark_matter": dark_matter,
        "gum_uncertainty": gum_uncertainty,
        "astm_e1421": astm_e1421,
        "provenance_contract": get_provenance_contract(),
        "fresnel_kk": {
            k: v for k, v in fresnel_kk.items() if k not in ("points", "optical_constants")
        } if fresnel_kk.get("available") else fresnel_kk,
        "fresnel_kk_points": downsample_preserve_peaks(fresnel_kk["points"], max_pts=520) if fresnel_kk.get("available") else [],
        "plot_curve_abs": plot_curve_abs,
        "plot_curve_norm": plot_curve_norm,
        "peaks": peaks,
        "kb_summary": kb_block.get("summary", {}),
        "kb_profile": kb_block.get("profile", {}),
        "kb_corroborations": kb_block.get("corroborations", []),
        "kb_indices": guarded_kb_indices,
        "kb_artifacts": artifacts_hit,
        "kb_warnings": an_res.get("warnings", []),
        "matches": {
            "method": match_res["method"],
            "total_compared": match_res.get("total_compared", 0),
            "query_fp_range_cm1": match_res.get("query_fp_range_cm1", []),
            "honesty_notice_en": match_res["honesty_notice_en"],
            "honesty_notice_tr": match_res["honesty_notice_tr"],
            "items": matches,
        },
        "exports": {
            "peaks_csv": peaks_csv,
            "report_markdown_en": md_en,
            "report_markdown_tr": md_tr,
            "bibtex_ascii": bib_ascii,
            "jcamp_dx": jcamp_dx_text,
            "jcamp_dx_corrected": jcamp_dx_corrected,
        },
    }
