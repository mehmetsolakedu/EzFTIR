"""Generate deterministic, analytically verifiable MIT-licensed biomass FTIR reference spectra.

All three bundled datasets are synthetic analytical biomass benchmarks with exact
mathematical ground truth (peak centers, FWHMs, Beer-Lambert %T <-> A conversion,
and curved baseline functions). They are explicitly labeled as synthetic reference
benchmarks—not experimental laboratory scans—so users can test EZFTIR and its
verified SCIE Biomass FTIR Reading Database immediately with zero licensing ambiguity.
"""
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
MANIFEST_PATH = ROOT / "ftir_app" / "source_manifest.json"


def gaussian(wn: float, center: float, amp: float, fwhm: float) -> float:
    sigma = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    return amp * math.exp(-0.5 * ((wn - center) / sigma) ** 2)


def lorentzian(wn: float, center: float, amp: float, fwhm: float) -> float:
    gamma = fwhm / 2.0
    return amp / (1.0 + ((wn - center) / gamma) ** 2)


def write_csv(path: Path, header: list, rows: list) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_all() -> None:
    # 1. Lignocellulosic synthetic Absorbance benchmark (4000 -> 400 cm-1, step 2 cm-1)
    bands_bio = [
        ("G", 3340.0, 0.42, 260.0),
        ("G", 2920.0, 0.24, 52.0),
        ("G", 2852.0, 0.13, 38.0),
        ("L", 1732.0, 0.31, 28.0),
        ("L", 1604.0, 0.22, 34.0),
        ("L", 1510.0, 0.19, 22.0),
        ("G", 1424.0, 0.21, 30.0),
        ("L", 1372.0, 0.18, 24.0),
        ("L", 1244.0, 0.26, 36.0),
        ("G", 1160.0, 0.23, 30.0),
        ("G", 1034.0, 0.72, 58.0),
        ("L", 898.0, 0.16, 20.0),
    ]
    rows_bio = []
    for k in range(1801):
        wn = 4000.0 - 2.0 * k
        u = (wn - 400.0) / 3600.0
        base = 0.035 + 0.025 * u + 0.075 * (u ** 2)
        val = base
        for kind, c, a, fwhm in bands_bio:
            val += gaussian(wn, c, a, fwhm) if kind == "G" else lorentzian(wn, c, a, fwhm)
        rows_bio.append([f"{wn:.2f}", f"{val:.6f}"])
    p_bio = DATA_DIR / "ref_lignocellulosic_atr.csv"
    sha_bio = write_csv(p_bio, ["wavenumber_cm1", "absorbance"], rows_bio)

    # 2. Hardwood (G/S-lignin + holocellulose) synthetic KBr %Transmittance benchmark (4000 -> 400 cm-1)
    bands_wood_t = [
        ("G", 3342.0, 0.46, 240.0),
        ("G", 2898.0, 0.25, 52.0),
        ("L", 1736.0, 0.34, 26.0),
        ("L", 1596.0, 0.28, 28.0),
        ("L", 1506.0, 0.22, 20.0),
        ("G", 1462.0, 0.19, 24.0),
        ("G", 1426.0, 0.21, 22.0),
        ("L", 1374.0, 0.19, 20.0),
        ("L", 1328.0, 0.17, 18.0),
        ("L", 1268.0, 0.13, 18.0),
        ("L", 1240.0, 0.25, 24.0),
        ("G", 1158.0, 0.21, 22.0),
        ("L", 1126.0, 0.20, 18.0),
        ("G", 1034.0, 0.72, 52.0),
        ("L", 897.0, 0.16, 18.0),
        ("L", 834.0, 0.12, 18.0),
    ]
    rows_wood_t = []
    for k in range(1801):
        wn = 4000.0 - 2.0 * k
        u = (wn - 400.0) / 3600.0
        base_a = 0.014 + 0.022 * (1.0 - u)
        abs_val = base_a
        for kind, c, a, fwhm in bands_wood_t:
            abs_val += gaussian(wn, c, a, fwhm) if kind == "G" else lorentzian(wn, c, a, fwhm)
        t_pct = 100.0 * (10.0 ** (-abs_val))
        rows_wood_t.append([f"{wn:.2f}", f"{t_pct:.6f}"])
    p_wood_t = DATA_DIR / "ref_wood_kbr_transmittance.csv"
    sha_wood_t = write_csv(p_wood_t, ["wavenumber_cm1", "transmittance_pct"], rows_wood_t)

    # 3. Biochar + Biogenic Silica Ash nonuniform ascending grid with curved baseline & mild ripple
    wns_nonuni = []
    cur = 400.0
    step_idx = 0
    while cur <= 4000.0:
        wns_nonuni.append(round(cur, 4))
        # Deterministic nonuniform spacing between 1.5 and 3.8 cm-1
        delta = 2.4 + 1.1 * math.sin(0.031 * step_idx) + 0.25 * math.cos(0.11 * step_idx)
        cur += delta
        step_idx += 1
    bands_nonuni = [
        ("G", 3404.0, 0.30, 190.0),
        ("L", 3052.0, 0.12, 34.0),
        ("L", 2920.0, 0.22, 42.0),
        ("L", 1696.0, 0.32, 28.0),
        ("G", 1588.0, 0.54, 42.0),
        ("L", 1424.0, 0.36, 36.0),
        ("G", 1090.0, 0.68, 48.0),
        ("L", 876.0, 0.28, 22.0),
        ("L", 796.0, 0.30, 22.0),
        ("L", 750.0, 0.21, 20.0),
        ("G", 468.0, 0.44, 34.0),
    ]
    rows_nonuni = []
    for idx, wn in enumerate(wns_nonuni):
        u = (wn - 400.0) / 3600.0
        base = 0.06 + 0.14 * math.exp(-3.2 * u) + 0.09 * (u ** 2)
        val = base
        for kind, c, a, fwhm in bands_nonuni:
            val += gaussian(wn, c, a, fwhm) if kind == "G" else lorentzian(wn, c, a, fwhm)
        # Small deterministic high-frequency ripple (~0.0025 A) to showcase QR smoothing
        ripple = 0.0022 * math.sin(1.7 * idx) + 0.0011 * math.cos(2.9 * idx)
        rows_nonuni.append([f"{wn:.4f}", f"{val + ripple:.6f}"])
    p_nonuni = DATA_DIR / "ref_nonuniform_baseline_drift.csv"
    sha_nonuni = write_csv(p_nonuni, ["wavenumber_cm1", "absorbance"], rows_nonuni)

    manifest = {
        "schema_version": 1,
        "sources": [
            {
                "id": "ref_lignocellulosic_atr",
                "label": "Synthetic Reference · Lignocellulosic Absorbance Profile",
                "label_tr": "Sentetik Referans · Lignoselülozik Absorbans Profili",
                "short_name": "Lignocellulosic benchmark",
                "short_name_tr": "Lignoselülozik referans",
                "subtitle": "Synthetic A · 4000–400 cm⁻¹",
                "subtitle_tr": "Sentetik A · 4000–400 cm⁻¹",
                "doi": None,
                "license": "MIT (EZFTIR bundled synthetic analytical biomass benchmark)",
                "relative_path": "data/ref_lignocellulosic_atr.csv",
                "sha256": sha_bio,
                "notes": [
                    "Synthetic analytical biomass benchmark generated from known Gaussian/Lorentzian lignocellulosic bands on a smooth quadratic baseline. Not an experimental laboratory measurement."
                ],
                "series": [
                    {
                        "id": "ref_lignocellulosic_atr_1",
                        "label": "Lignocellulosic Synthetic ATR-Absorbance (4000–400 cm⁻¹)",
                        "sheet": "CSV",
                        "start_row": 2,
                        "end_row": len(rows_bio) + 1,
                        "expected_rows": len(rows_bio),
                        "wavenumber_column": "A",
                        "intensity_column": "B",
                        "x_unit": "cm-1",
                        "y_mode": "absorbance",
                        "conditions": {
                            "sample_type": "Synthetic biomass benchmark (raw lignocellulosic profile)",
                            "sampling_mode": "Synthetic ATR-like absorbance",
                            "resolution_cm1": 2.0,
                            "scans": None,
                        },
                    }
                ],
            },
            {
                "id": "ref_wood_kbr_transmittance",
                "label": "Synthetic Reference · Hardwood KBr %Transmittance Profile",
                "label_tr": "Sentetik Referans · Geniş Yapraklı Odun KBr %Geçirgenlik",
                "short_name": "Hardwood KBr %T benchmark",
                "short_name_tr": "Odun KBr %T referans",
                "subtitle": "Synthetic %T · G/S-lignin",
                "subtitle_tr": "Sentetik %T · G/S-lignin",
                "doi": None,
                "license": "MIT (EZFTIR bundled synthetic analytical biomass benchmark)",
                "relative_path": "data/ref_wood_kbr_transmittance.csv",
                "sha256": sha_wood_t,
                "notes": [
                    "Synthetic hardwood (G/S-lignin + holocellulose) KBr %Transmittance benchmark derived via exact Beer-Lambert %T = 100*10^(-A). Designed to verify %T <-> Absorbance conversion, transmittance index guard, and hardwood S/G bands."
                ],
                "series": [
                    {
                        "id": "ref_wood_kbr_transmittance_1",
                        "label": "Hardwood Synthetic KBr %T Spectrum (4000–400 cm⁻¹)",
                        "sheet": "CSV",
                        "start_row": 2,
                        "end_row": len(rows_wood_t) + 1,
                        "expected_rows": len(rows_wood_t),
                        "wavenumber_column": "A",
                        "intensity_column": "B",
                        "x_unit": "cm-1",
                        "y_mode": "transmittance_pct",
                        "conditions": {
                            "sample_type": "Synthetic biomass benchmark (hardwood G/S-lignin KBr %T)",
                            "sampling_mode": "Synthetic KBr transmission",
                            "resolution_cm1": 2.0,
                            "scans": None,
                        },
                    }
                ],
            },
            {
                "id": "ref_nonuniform_baseline_drift",
                "label": "Synthetic Reference · Biochar & Silica Ash Nonuniform Drift",
                "label_tr": "Sentetik Referans · Biyokömür ve Silika Külü (Düzensiz Izgara)",
                "short_name": "Biochar + Ash drift benchmark",
                "short_name_tr": "Biyokömür + Kül (düzensiz)",
                "subtitle": "Unequal grid · 400–4000 cm⁻¹",
                "subtitle_tr": "Eşitsiz adım · 400–4000 cm⁻¹",
                "doi": None,
                "license": "MIT (EZFTIR bundled synthetic analytical biomass benchmark)",
                "relative_path": "data/ref_nonuniform_baseline_drift.csv",
                "sha256": sha_nonuni,
                "notes": [
                    "Synthetic ascending nonuniform wavenumber biochar + biogenic silica ash benchmark with strong baseline curvature and deterministic ripple. Designed to test AsLS/Rubberband, coordinate-aware QR smoothing, and biochar/silica corroboration."
                ],
                "series": [
                    {
                        "id": "ref_nonuniform_baseline_drift_1",
                        "label": "Biochar & Silica Ash Nonuniform Curved-Baseline Benchmark (400–4000 cm⁻¹)",
                        "sheet": "CSV",
                        "start_row": 2,
                        "end_row": len(rows_nonuni) + 1,
                        "expected_rows": len(rows_nonuni),
                        "wavenumber_column": "A",
                        "intensity_column": "B",
                        "x_unit": "cm-1",
                        "y_mode": "absorbance",
                        "conditions": {
                            "sample_type": "Synthetic biomass benchmark (pyrolysis biochar + silica ash)",
                            "sampling_mode": "Synthetic absorbance with drift",
                            "resolution_cm1": "nonuniform (1.3–3.8)",
                            "scans": None,
                        },
                    }
                ],
            },
        ],
    }

    MANIFEST_PATH.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"Generated 3 biomass reference datasets and updated {MANIFEST_PATH}")


if __name__ == "__main__":
    build_all()
