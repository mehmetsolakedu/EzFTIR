"""CLI audit tool to verify schema, SHA-256, active-SCIE policy, and zero-orphan integrity of the Biomass FTIR KB."""
import json
import sys

from .biomass_kb import export_bibtex, load_kb, validate_kb


def verify_kb_all() -> dict:
    kb, canon_sha, file_sha = load_kb(force_reload=True)
    stats = validate_kb(kb)
    bib = export_bibtex(export_all=True)
    if bib["count"] != stats["source_count"]:
        raise RuntimeError("BibTeX export count mismatch with KB source_count.")
    if any(ord(ch) >= 128 for ch in bib["bibtex"]):
        raise RuntimeError("BibTeX export contains non-ASCII characters.")
    return {
        "status": "ok",
        "kb_sha256": canon_sha,
        "kb_file_sha256": file_sha,
        "bibtex_entry_count": bib["count"],
        "bibtex_bytes": len(bib["bibtex"].encode("utf-8")),
        "bibtex_pure_ascii": True,
        **stats,
    }


if __name__ == "__main__":
    report = verify_kb_all()
    print(json.dumps(report, indent=2, ensure_ascii=False))
    sys.exit(0)
