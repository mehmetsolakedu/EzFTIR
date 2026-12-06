"""Verify SHA-256 checksums and cell-level integrity of all bundled reference FTIR spectra."""
import hashlib
import json
import sys
from pathlib import Path

from .analysis import analyze
from .readers import extract_spectrum, read_workbook

APP_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = APP_ROOT.parent


def verify_all() -> dict:
    manifest_path = APP_ROOT / "source_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    report = {"checked_sources": 0, "checked_series": 0, "details": []}

    for source in manifest["sources"]:
        file_path = (PROJECT_ROOT / source["relative_path"]).resolve()
        if not file_path.is_file():
            raise RuntimeError("Missing bundled source file: %s" % source["relative_path"])
        content = file_path.read_bytes()
        digest = hashlib.sha256(content).hexdigest()
        if digest != source["sha256"]:
            raise RuntimeError(
                "SHA-256 mismatch for %s: expected %s, got %s"
                % (source["id"], source["sha256"], digest)
            )
        workbook = read_workbook(content, file_path.name, source["series"])
        series_checks = []
        for spec in source["series"]:
            spectrum = extract_spectrum(workbook, spec, source)
            res = analyze(spectrum)
            series_checks.append(
                {
                    "id": spectrum["id"],
                    "points": res["point_count"],
                    "point_sha256": spectrum["point_sha256"],
                    "peak_count_raw": res["metrics"]["peak_count"],
                    "wavenumber_range_cm1": [
                        res["metrics"]["wavenumber_min_cm1"],
                        res["metrics"]["wavenumber_max_cm1"],
                    ],
                }
            )
            report["checked_series"] += 1
        report["checked_sources"] += 1
        report["details"].append(
            {
                "id": source["id"],
                "relative_path": source["relative_path"],
                "sha256": digest,
                "license": source.get("license"),
                "series": series_checks,
            }
        )
    return report


if __name__ == "__main__":
    summary = verify_all()
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    sys.exit(0)
