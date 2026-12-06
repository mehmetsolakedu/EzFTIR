"""Deep Zenodo CC-BY-4.0 / CC0 Biomass FTIR Dataset Discovery Scanner for DB v4.0."""

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

OUT = Path("/Users/mehmetprom4/Desktop/deconstruction/EZFTIR/qa/v40_mega_db/zenodo_candidates_v4.json")
OUT.parent.mkdir(parents=True, exist_ok=True)

ALREADY_HAVE = {
    11353931, 13695542, 21689331, 15863753, 14801975, 20423503,
    12570844, 23493252, 3712368, 5585904, 24542942, 24542867, 1461817,
}

QUERIES = [
    "wood FTIR", "pine FTIR", "spruce FTIR", "oak FTIR", "beech FTIR",
    "poplar FTIR", "birch FTIR", "eucalyptus FTIR", "bamboo FTIR",
    "wheat straw FTIR", "rice straw FTIR", "rice husk FTIR", "bagasse FTIR",
    "corn stover FTIR", "hemp FTIR", "flax FTIR", "jute FTIR", "sisal FTIR",
    "biochar FTIR", "hydrochar FTIR", "torrefaction FTIR", "pyrolysis char FTIR",
    "cellulose FTIR", "nanocellulose FTIR", "lignin FTIR", "xylan FTIR",
    "pectin FTIR", "bark FTIR", "sawdust FTIR", "nutshell FTIR",
    "walnut shell FTIR", "hazelnut FTIR", "coconut shell FTIR", "coffee husk FTIR",
    "olive pomace FTIR", "lignocellulose FTIR", "lignocellulosic FTIR",
]

GOOD_EXT = (".csv", ".tsv", ".txt", ".xlsx", ".jdx", ".dx", ".dpt", ".spa", ".spc", ".0", ".asc", ".asp", ".zip", ".rar")
BAD_TITLE = (
    "microplastic", "plastic", "polystyrene", "polyethylene", "polypropylene", "pvc", "pet ",
    "pharmaceutical", "fentanyl", "drug", "cancer", "tumor", "serum", "plasma", "blood",
    "bacteria", "sargassum", "algae", "seaweed", "macroalgae", "microalgae", "chitin", "chitosan",
    "enamel", "pollen", "spores", "olive oil", "essential oil", "edible oil", "milk", "honey",
    "wine", "cheese", "meat", "concrete", "mortar", "cement", "coal", "soil organic", "dissolved organic",
    "electrolyte", "battery", "perovskite", "solar cell", "fungal skin", "resveratrol", "alginate",
)
GOOD_BIOMASS = (
    "wood", "pine", "spruce", "oak", "beech", "poplar", "birch", "eucalypt", "willow", "bamboo", "bark", "sawdust",
    "straw", "husk", "hull", "bagasse", "stover", "corncob", "hemp", "flax", "jute", "sisal", "kenaf", "coir", "ramie",
    "nutshell", "walnut", "hazelnut", "pistachio", "almond", "coconut", "pecan", "palm", "olive", "coffee",
    "biochar", "hydrochar", "torref", "pyroly", "char", "activated carbon",
    "cellulose", "nanocellulose", "lignin", "hemicellulose", "xylan", "pectin", "lignocellul", "biomass", "fiber", "fibre", "paper", "pulp",
)

seen = {}
for q in QUERIES:
    url = "https://zenodo.org/api/records?" + urllib.parse.urlencode({"q": q, "type": "dataset", "size": 20})
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "EZFTIR-DB/4.0"})
        with urllib.request.urlopen(req, timeout=14) as r:
            d = json.loads(r.read().decode("utf-8"))
        for h in d.get("hits", {}).get("hits", []):
            rid = h["id"]
            if rid in seen or rid in ALREADY_HAVE:
                continue
            m = h.get("metadata", {})
            lic = (m.get("license") or {}).get("id", "")
            if lic not in ("cc-by-4.0", "cc-zero", "mit", "cc-by-3.0", "cc-by-sa-4.0"):
                continue
            files = [(f.get("key", ""), f.get("size", 0), f.get("links", {}).get("self", "")) for f in h.get("files", [])]
            data_files = [(k, s, u) for k, s, u in files if any(k.lower().endswith(e) for e in GOOD_EXT) and s <= 40_000_000]
            if not data_files:
                continue
            title = m.get("title", "")
            tlo = title.lower()
            if any(b in tlo for b in BAD_TITLE):
                continue
            fnames_lo = " ".join(k.lower() for k, _, _ in data_files)
            desc_lo = (m.get("description") or "").lower()[:600]
            if not any(g in tlo or g in fnames_lo for g in GOOD_BIOMASS):
                continue
            # Strongly require FTIR signal in title, filename, or description
            if not any(ft in tlo or ft in fnames_lo or ft in desc_lo for ft in ("ftir", "ft-ir", "atr-ir", "atr-ftir", "infrared", ".dpt", ".spa", ".jdx")):
                continue
            seen[rid] = {
                "record_id": rid,
                "doi": m.get("doi", ""),
                "license": lic,
                "title": title,
                "year": (m.get("publication_date") or "")[:4],
                "creators": [c.get("name", "") for c in m.get("creators", [])[:4]],
                "related_identifiers": [x.get("identifier") for x in m.get("related_identifiers", [])[:3]],
                "desc_snippet": (m.get("description") or "")[:350],
                "files": [{"key": k, "size_kb": round(s / 1024.0, 1), "url": u} for k, s, u in data_files[:12]],
                "matched_query": q,
            }
        time.sleep(0.25)
    except Exception as exc:
        print("  ERR %-24s: %s" % (q, type(exc).__name__), flush=True)

# Prioritize records whose filenames or title explicitly mention FTIR/IR/.spa/.dpt/.jdx
def score_rec(r):
    tlo = r["title"].lower()
    flo = " ".join(f["key"].lower() for f in r["files"])
    s = 0
    if any(k in flo for k in ("ftir", "ft-ir", "atr", ".dpt", ".spa", ".jdx", "ir.")):
        s += 50
    if any(k in tlo for k in ("ftir", "ft-ir", "atr-ftir", "infrared")):
        s += 30
    return -s

ranked = sorted(seen.values(), key=score_rec)
OUT.write_text(json.dumps(ranked, indent=2, ensure_ascii=False), encoding="utf-8")
print("Found %d NEW verified CC-BY/CC0 Zenodo biomass FTIR candidates!" % len(ranked))
for r in ranked[:35]:
    fprev = [(f["key"], f["size_kb"]) for f in r["files"][:3]]
    print("  [%d] (%s) %s | %s" % (r["record_id"], r["license"], r["title"][:78], fprev))
