"""Lawful NCBI PMC Open-Access JATS XML Harvester v2 for Active-SCIE Biomass FTIR Band Tables.

Extracts verbatim wavenumber-to-assignment rows from structured <table-wrap> elements
of open-access peer-reviewed papers published strictly in active Web of Science SCIE
journals, strictly focused on:
  1. Woody biomass (softwoods, hardwoods, bamboo, bark)
  2. Agricultural crop residues & natural fibers (straws, husks, stalks, stover, bagasse, bast/leaf fibers)
  3. Nutshells, fruit stones & agro-industrial lignocellulosic wastes (shells, pomaces, husks, peels)
  4. Their isolated lignocellulosic biopolymers, pretreatments, and thermally treated/biochar derivatives.

Zero external dependencies (Python 3.9+ stdlib).
"""
import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "qa" / "v03_flagship_scie_kb_2026-11-25"
CACHE_DIR = OUT_DIR / "pmc_xml_cache"

USER_AGENT = "EZFTIR-Research-Harvester/2.1 (mailto:mehmetsolak@siirt.edu.tr)"

# Strictly active Web of Science SCIE journals (normalized lowercase titles).
# Explicitly EXCLUDES Heliyon (On Hold), IJERPH (delisted 2023), BioMed Res. Int. (delisted 2023),
# ESCI-only journals (Data in Brief, Carbon Resources Conversion, Biotechnology Reports, Results in *,
# Global Challenges, Heritage, Journal of Composites Science, etc.), preprints, and proceedings.
ACTIVE_SCIE_JOURNALS: Set[str] = {
    # Multidisciplinary & OA SCIE flagships
    "scientific reports",
    "plos one",
    "nature communications",
    "nature protocols",
    "communications chemistry",
    "royal society open science",
    "peerj",
    # MDPI active SCIE
    "polymers",
    "materials",
    "molecules",
    "international journal of molecular sciences",
    "nanomaterials",
    "energies",
    "sustainability",
    "processes",
    "separations",
    "coatings",
    "catalysts",
    "membranes",
    "gels",
    "fibers",
    "foods",
    "agronomy",
    "forests",
    "plants",
    "antioxidants",
    "biomolecules",
    "toxics",
    "sensors",
    "bioengineering",
    "microorganisms",
    "applied sciences",
    # ACS / RSC / Wiley / Nature / Springer / Elsevier / Taylor & Francis active SCIE
    "acs omega",
    "acs sustainable chemistry & engineering",
    "acs sustainable chemistry and engineering",
    "acs applied materials & interfaces",
    "acs applied polymer materials",
    "langmuir",
    "environmental science & technology",
    "environmental science and technology",
    "analytical chemistry",
    "biomacromolecules",
    "journal of agricultural and food chemistry",
    "energy & fuels",
    "energy and fuels",
    "industrial & engineering chemistry research",
    "industrial and engineering chemistry research",
    "journal of chemical & engineering data",
    "journal of chemical and engineering data",
    "rsc advances",
    "nanoscale advances",
    "green chemistry",
    "analyst",
    "the analyst",
    "analytical methods",
    "chemsuschem",
    "chemphyschem",
    "biotechnology for biofuels",
    "biotechnology for biofuels and bioproducts",
    "bioresources and bioprocessing",
    "bmc chemistry",
    "bmc plant biology",
    "bmc biotechnology",
    "plant methods",
    "amb express",
    "3 biotech",
    "applied microbiology and biotechnology",
    "frontiers in plant science",
    "frontiers in energy research",
    "frontiers in chemistry",
    "frontiers in bioengineering and biotechnology",
    "frontiers in materials",
    "frontiers in nutrition",
    "pnas nexus",
    "journal of food science",
    "the new phytologist",
    "wood science and technology",
    "european journal of wood and wood products",
    "holz als roh- und werkstoff",
    "holzforschung",
    "journal of wood chemistry and technology",
    "journal of wood science",
    "journal of forestry research",
    "trees",
    "maderas-ciencia y tecnologia",
    "maderas. ciencia y tecnologia",
    "drvna industrija",
    "bioresources",
    "cellulose",
    "cellulose chemistry and technology",
    "carbohydrate polymers",
    "carbohydrate research",
    "international journal of biological macromolecules",
    "polymer degradation and stability",
    "journal of polymers and the environment",
    "journal of applied polymer science",
    "journal of natural fibers",
    "fibers and polymers",
    "polymer bulletin",
    "composites part a: applied science and manufacturing",
    "bioresource technology",
    "industrial crops and products",
    "biomass and bioenergy",
    "biomass & bioenergy",
    "biomass conversion and biorefinery",
    "waste and biomass valorization",
    "bioenergy research",
    "gcb bioenergy",
    "biochar",
    "fuel",
    "applied energy",
    "renewable energy",
    "renewable and sustainable energy reviews",
    "renewable & sustainable energy reviews",
    "energy",
    "energy conversion and management",
    "journal of the energy institute",
    "international journal of hydrogen energy",
    "journal of analytical and applied pyrolysis",
    "chemical engineering journal",
    "chemical engineering research and design",
    "journal of cleaner production",
    "waste management",
    "science of the total environment",
    "the science of the total environment",
    "chemosphere",
    "journal of environmental chemical engineering",
    "journal of environmental management",
    "journal of hazardous materials",
    "environmental science and pollution research",
    "environmental science and pollution research international",
    "environmental technology & innovation",
    "environment, development and sustainability",
    "carbon",
    "vibrational spectroscopy",
    "spectrochimica acta part a: molecular and biomolecular spectroscopy",
    "spectrochimica acta. part a, molecular and biomolecular spectroscopy",
    "applied spectroscopy",
    "applied spectroscopy reviews",
    "critical reviews in analytical chemistry",
    "journal of molecular structure",
    "food biophysics",
    "food chemistry",
    "food chemistry: x",
    "current research in food science",
    "food hydrocolloids",
    "food science & nutrition",
    "food science and nutrition",
    "journal of food science and technology",
    "lwt",
    "lwt - food science and technology",
    "european food research and technology",
    "journal of the science of food and agriculture",
    "ultrasonics sonochemistry",
    "iscience",
    "journal of advanced research",
    "plant biotechnology journal",
    "plant physiology",
    "the plant journal",
    "new phytologist",
    "planta",
    "journal of experimental botany",
    "phytochemistry",
    "journal of chemical ecology",
    "biogeosciences",
    "soil science society of america journal",
    "international biodeterioration & biodegradation",
    "international biodeterioration and biodegradation",
    "beilstein journal of organic chemistry",
    "beilstein journal of nanotechnology",
    "journal of materials science",
    "journal of materials research and technology",
    "applied surface science",
    "colloids and surfaces a: physicochemical and engineering aspects",
    "journal of colloid and interface science",
    "microporous and mesoporous materials",
    "journal of thermal analysis and calorimetry",
    "thermochimica acta",
    "powder technology",
    "construction and building materials",
    "studies in conservation",
}

BLOCKED_JOURNALS: Set[str] = {
    "heliyon",
    "international journal of environmental research and public health",
    "biomed research international",
    "the scientific world journal",
    "data in brief",
    "carbon resources conversion",
    "biotechnology reports",
    "global challenges",
    "results in engineering",
    "results in chemistry",
    "results in materials",
    "case studies in chemical and environmental engineering",
    "cleaner engineering and technology",
    "open chemistry",
    "modern applied science",
    "acs sustainable resource management",
    "saudi journal of biological sciences",
    "journal of analytical methods in chemistry",
    "journal of composites science",
    "heritage",
    "chemical data collections",
    "iop conference series: earth and environmental science",
    "materials today: proceedings",
    "procedia engineering",
    "cureus",
}

# High-yield table-focused NCBI PMC queries (Wave 3) targeting active-SCIE MDPI/Nature/ACS/RSC/BMC/PLOS/Frontiers
# papers that explicitly contain wavenumber band-assignment tables across all woody, straw/husk/fiber, and nutshell/agro-waste classes.
PMC_QUERIES: List[Tuple[str, str, int]] = [
    (
        "tbl_mdpi_polymers_wood_straw_lignin",
        '("Polymers (Basel)"[Journal] OR "Materials (Basel)"[Journal] OR "Molecules"[Journal] OR "Nanomaterials (Basel)"[Journal] OR "Int J Mol Sci"[Journal]) AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("assignment"[Text Word] OR "assignments"[Text Word] OR "Table 1"[Text Word] OR "Table 2"[Text Word] OR "Table 3"[Text Word]) AND ("lignin" AND ("cellulose" OR "hemicellulose"))',
        650,
    ),
    (
        "tbl_mdpi_biomass_biochar_agro",
        '("Polymers (Basel)"[Journal] OR "Materials (Basel)"[Journal] OR "Molecules"[Journal] OR "Foods"[Journal] OR "Forests"[Journal] OR "Energies"[Journal] OR "Processes"[Journal] OR "Agronomy"[Journal] OR "Plants (Basel)"[Journal] OR "Antioxidants (Basel)"[Journal] OR "Sustainability"[Journal]) AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("band"[Text Word] OR "peak"[Text Word]) AND ("biochar" OR "hydrochar" OR "torrefaction" OR "nutshell" OR "walnut shell" OR "hazelnut shell" OR "pistachio" OR "almond shell" OR "coconut shell" OR "palm kernel" OR "olive pomace" OR "coffee" OR "rice husk" OR "wheat straw" OR "bagasse" OR "bamboo" OR "wood")',
        650,
    ),
    (
        "tbl_wood_softwood_hardwood_bamboo",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("assignment"[Text Word] OR "assignments"[Text Word]) AND ("Table 1"[Text Word] OR "Table 2"[Text Word] OR "Table 3"[Text Word] OR "Table 4"[Text Word]) AND ("lignin" AND "cellulose") AND ("wood" OR "pine" OR "spruce" OR "oak" OR "beech" OR "poplar" OR "eucalyptus" OR "birch" OR "bamboo" OR "sawdust")',
        400,
    ),
    (
        "tbl_straw_husk_bagasse_fiber",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("assignment"[Text Word] OR "assignments"[Text Word]) AND ("Table 1"[Text Word] OR "Table 2"[Text Word] OR "Table 3"[Text Word] OR "Table 4"[Text Word]) AND ("wheat straw" OR "rice straw" OR "rice husk" OR "barley straw" OR "corn stover" OR "corncob" OR "sugarcane bagasse" OR "bagasse" OR "hemp" OR "flax" OR "jute" OR "kenaf" OR "sisal" OR "coir" OR "banana" OR "pineapple leaf")',
        500,
    ),
    (
        "tbl_nutshell_stone_pomace_coffee",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("assignment"[Text Word] OR "assignments"[Text Word]) AND ("Table 1"[Text Word] OR "Table 2"[Text Word] OR "Table 3"[Text Word] OR "Table 4"[Text Word]) AND ("pistachio" OR "hazelnut" OR "walnut shell" OR "almond shell" OR "peanut shell" OR "coconut shell" OR "palm kernel" OR "empty fruit bunch" OR "olive pomace" OR "olive stone" OR "coffee husk" OR "spent coffee" OR "citrus peel" OR "orange peel" OR "grape pomace" OR "apple pomace" OR "tea waste")',
        550,
    ),
    (
        "tbl_biochar_hydrochar_activated_carbon",
        '("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("assignment"[Text Word] OR "assignments"[Text Word]) AND ("Table 1"[Text Word] OR "Table 2"[Text Word] OR "Table 3"[Text Word] OR "Table 4"[Text Word]) AND ("biochar" OR "hydrochar" OR "torrefied" OR "torrefaction" OR "activated carbon") AND ("biomass" OR "wood" OR "straw" OR "shell" OR "husk" OR "bagasse" OR "lignocellulosic")',
        500,
    ),
    (
        "tbl_scirep_acs_rsc_plos_biotech",
        '("Sci Rep"[Journal] OR "ACS Omega"[Journal] OR "RSC Adv"[Journal] OR "PLoS One"[Journal] OR "Biotechnol Biofuels"[Journal] OR "Biotechnol Biofuels Bioprod"[Journal] OR "Front Plant Sci"[Journal] OR "Front Chem"[Journal] OR "Front Energy Res"[Journal] OR "Wood Sci Technol"[Journal] OR "Cellulose (Lond)"[Journal]) AND ("FTIR" OR "FT-IR" OR "ATR-FTIR") AND "wavenumber"[Text Word] AND ("Table 1"[Text Word] OR "Table 2"[Text Word] OR "Table 3"[Text Word] OR "Table 4"[Text Word]) AND ("lignin" OR "hemicellulose" OR "biochar" OR "biomass")',
        650,
    ),
]

BIOMASS_POSITIVE_RE = re.compile(
    r"\b("
    r"lignocellulos\w*|biomass|softwood|hardwood|wood\s+flour|sawdust|wood\s+chip\w*|wood\s+bark|"
    r"pine|spruce|fir|cedar|larch|oak|beech|poplar|eucalyptus|birch|willow|maple|acacia|chestnut|teak|bamboo|ash\s+wood|lime\s+wood|"
    r"wheat\s+straw|rice\s+straw|rice\s+husk|rice\s+hull|barley\s+straw|oat\s+straw|rye\s+straw|triticale\s+straw|rapeseed\s+straw|"
    r"corn\s+stover|corn\s*cob|corn\s+stalk|maize\s+stalk|maize\s+stover|sugarcane\s+bagasse|bagasse|miscanthus|switchgrass|sorghum|"
    r"cotton\s+stalk|sunflower\s+stalk|tobacco\s+stalk|wheat\s+bran|oat\s+bran|spelt\s+bran|"
    r"hemp|flax|kenaf|jute|sisal|coir|ramie|abaca|banana\s+(?:fiber|fibre|pseudostem|trunk)|pineapple\s+leaf|lignocellulosic\s+fib(?:er|re)|"
    r"pistachio\s+shell|hazelnut\s+shell|walnut\s+shell|almond\s+shell|almond\s+hull|peanut\s+shell|groundnut\s+shell|pecan\s+shell|macadamia\s+shell|coconut\s+shell|coconut\s+husk|"
    r"palm\s+kernel\s+shell|empty\s+fruit\s+bunch|oil\s+palm|date\s+palm|date\s+pit|olive\s+pomace|olive\s+stone|olive\s+mill|peach\s+stone|apricot\s+stone|"
    r"coffee\s+husk|spent\s+coffee|coffee\s+silverskin|cocoa\s+husk|citrus\s+peel|orange\s+peel|lemon\s+peel|grape\s+pomace|apple\s+pomace|tea\s+waste|sugar\s+beet\s+pulp|"
    r"biochar|hydrochar|torref\w+|milled\s+wood\s+lignin|kraft\s+lignin|organosolv\s+lignin|alkali\s+lignin|soda\s+lignin|"
    r"holocellulose|arabinoxylan|glucuronoxylan|glucomannan|xyloglucan|plant\s+cell\s+wall|nanocellulose|cellulose\s+nanocrystal"
    r")\b",
    re.IGNORECASE,
)

# Reject retractions, Raman-only papers, fossil coal, synthetic polymers/resins/tires/plastics,
# animal/marine/microbial/algal/manure/sludge/biomedical/battery/food-coating noise
RETRACTED_OR_ERRATUM_RE = re.compile(
    r"\b(retract\w*|errat\w*|corrigend\w*|withdrawn|expression\s+of\s+concern)\b",
    re.IGNORECASE,
)

OFF_TOPIC_TITLE_RE = re.compile(
    r"\b("
    r"cancer|tumor|tumour|carcinoma|leukemia|covid|sars-cov|alzheimer|parkinson|diabetes|insulin|"
    r"drug\s+delivery|anticancer|antibacterial\s+wound|wound\s+dressing|therapeutic\s+dressing|bone\s+tissue|dental|orthopedic|"
    r"serum|plasma|blood|urine|biopsy|clinical\s+trial|patients|mice|rats|zebrafish|hornet|vespa|larval|insect|pollen|"
    r"essential\s+oil|vegetable\s+oil|olive\s+oil|seed\s+oil|cooking\s+oil|edible\s+oil|biodiesel|milk|cheese|meat|honey|propolis|soaps?\b|wine|beer|lemon\s+slices|"
    r"coal\b|lignite|anthracite|kerogen|oil\s+shale|bituminous\s+coal|"
    r"eggshell\w*|egg\s+shell\w*|oyster\s+shell\w*|mussel\s+shell\w*|clam\s+shell\w*|snail\s+shell\w*|crab\s+shell\w*|shrimp\s+shell\w*|seafood\s+waste|chitin|chitosan|"
    r"microalga\w*|macroalga\w*|alga[el]?\b|seaweed|kelp|ulva|sargassum|spirulina|chlorella|chaetomorpha|enteromorpha|tetradesmus|microcystis|cyanobacter\w*|marine\s+|"
    r"bacterial\s+(?:nano)?cellulose|bacillus|antarctic\s+bacteria|oleaginous\s+yeast|rhodotorula|mycelium[- ]based|fungal\s+mycelium|"
    r"cattle\s+manure|cow\s+manure|pig\s+manure|swine\s+manure|poultry\s+manure|chicken\s+manure|animal\s+manure|sewage\s+sludge|biosolids|municipal\s+solid\s+waste|"
    r"polyurethane\w*|biopolyurethane\w*|epoxy|melamine|phenol[- ]formaldehyde|urea[- ]formaldehyde|lignin[- ]formaldehyde|"
    r"polyvinyl\s+chloride|\bpvc\b|\bpet\b|polyethylene\s+terephthalate|polystyrene|polypropylene|hdpe|ldpe|nylon|polyamide|elastomer\w*|"
    r"waste\s+t[iy]res?|t[iy]re\s+waste|plastic\s+waste|plastics?\b|wood[-–]plastic\s+composite|thermoplastic\s+composite|"
    r"polyhydroxybutyrate|\bphb\b|polylactic\s+acid|\bpla\b|polycaprolactone|\bpcl\b|alginate|gelatin|collagen|silk|wool|keratin|"
    r"hydroxypropyl\s+methylcellulose|\bhpmc\b|cellulose\s+acetate\s+electrospun|electrospun\s+membrane|pdlla|pvp\s+fibrous|"
    r"epdm\s+rubber|natural\s+rubber|high-density\s+polyethylene|phenolic\s+resin|bio-based\s+resin|microbial\s+cellulose|"
    r"water\s+kefir|rocket\s+seed\s+gum|acacia\s+seyal\s+gum|guar\s+gum\s+films|starch-based\s+polymer|starch\s+films\s+reinforced|sunscreen|laccase\s+isozyme|"
    r"carbon\s+dots?|quantum\s+dots?|solid-state\s+electrolyte|\bllzo\b|lithium-ion|sodium-ion|supercapacitor|perovskite|solar\s+cell|"
    r"zeolite\s+4a|catalytic\s+deoxygenation|self-cross-linking\s+of\s+syringaldehyde|hydrogel\w*|fire-retardant\s+wood.*melamine|"
    r"concrete|mortar|cement\s+paste|asphalt|bitumen|geopolymer|fly\s+ash\s+concrete"
    r")\b",
    re.IGNORECASE,
)

OFF_TOPIC_CAPTION_RE = re.compile(
    r"\b("
    r"plasma|blood|serum|hornet|larval|vespa|pollen|essential\s+oil|vegetable\s+oil|olive\s+oil|seed\s+oil|"
    r"studied\s+oils|milk|cheese|honey|propolis|protein\s+secondary\s+structure|amide\s+i\s+deconvolution|"
    r"bacteria|fungal\s+mycelium|microalgae|seaweed|xrd|2\s*theta|2θ|d-spacing|"
    r"raman\s+shift|ft-?raman|confocal\s+raman|raman\s+(?:band|peak|spectr|mode|assign)\w*|"
    r"coal\b|epoxy|polyurethane|chitin|chitosan|alginate|gelatin|carbon\s+dots?|zeolite|t[iy]re|"
    r"nmr|chemical\s+shift|\bppm\b|xps|binding\s+energy|\bev\b|tga|dtg|thermogravimetric|"
    r"kinetic\s+parameters|activation\s+energy|proximate\s+analysis|ultimate\s+analysis|"
    r"elemental\s+composition|bet\s+surface|isotherm|adsorption\s+kinetics|anova|primers?|pcr"
    r")\b",
    re.IGNORECASE,
)

FEEDSTOCK_CLASS_PATTERNS: List[Tuple[str, re.Pattern]] = [
    ("nutshell_fruit_stone", re.compile(r"\b(pistachio|hazelnut|walnut|almond|peanut|groundnut|coconut|palm\s+kernel|empty\s+fruit\s+bunch|olive\s+stone|olive\s+pomace|peach\s+stone|apricot\s+stone|cherry\s+stone|date\s+pit|macadamia|pecan|cashew\s+nut\s*shell|nut\s*shell)\b", re.I)),
    ("agro_pomace_husk", re.compile(r"\b(coffee\s+husk|spent\s+coffee|coffee\s+silverskin|cocoa\s+husk|citrus\s+peel|orange\s+peel|lemon\s+peel|grape\s+pomace|apple\s+pomace|tea\s+waste|brewer.?s\s+spent|sugar\s+beet\s+pulp|tomato\s+pomace|potato\s+peel|wheat\s+bran|oat\s+bran)\b", re.I)),
    ("rice_husk_straw", re.compile(r"\b(rice\s+husk|rice\s+hull|rice\s+straw)\b", re.I)),
    ("cereal_straw_grass", re.compile(r"\b(wheat\s+straw|barley\s+straw|oat\s+straw|rye\s+straw|triticale\s+straw|miscanthus|switchgrass|corn\s+stover|corn\s*cob|corn\s+stalk|maize\s+stover|maize\s+stalk|sugarcane\s+bagasse|bagasse|sorghum|cotton\s+stalk|sunflower\s+stalk|tobacco\s+stalk|rapeseed\s+straw)\b", re.I)),
    ("bast_leaf_fiber", re.compile(r"\b(hemp|flax|kenaf|jute|sisal|coir|ramie|curaua|abaca|banana\s+(?:fiber|fibre|pseudostem|trunk)|pineapple\s+leaf|kapok|nettle|lignocellulosic\s+fib(?:er|re))\b", re.I)),
    ("bamboo", re.compile(r"\b(bamboo|phyllostachys|moso)\b", re.I)),
    ("softwood", re.compile(r"\b(softwood|pine|pinus|spruce|picea|fir|abies|cedar|larch|larix|douglas\s+fir|hemlock|cypress|conifer|yew)\b", re.I)),
    ("hardwood", re.compile(r"\b(hardwood|oak|quercus|beech|fagus|poplar|populus|eucalypt\w*|birch|betula|willow|salix|maple|acer|acacia|chestnut|teak|aspen|fraxinus|tilia|alder|rubberwood|mahogany|elm|hornbeam|capirona|bolaina)\b", re.I)),
    ("isolated_lignocellulosic_polymer", re.compile(r"\b(milled\s+wood\s+lignin|kraft\s+lignin|organosolv\s+lignin|soda\s+lignin|alkali\s+lignin|microcrystalline\s+cellulose|nanocellulose|cellulose\s+nanocrystal|holocellulose|xylan|glucomannan|xyloglucan|pectin)\b", re.I)),
    ("wood_general", re.compile(r"\b(wood|sawdust|bark|xylem|lignocellulos\w*)\b", re.I)),
]

TREATMENT_PATTERNS: List[Tuple[str, re.Pattern]] = [
    ("pyrolyzed_biochar", re.compile(r"\b(biochar|pyrochar|pyrolys\w+|charcoal|carboniz\w+|gasification\s+char)\b", re.I)),
    ("activated_carbon", re.compile(r"\b(activated\s+carbon|koh\s+activat|h3po4\s+activat|zncl2\s+activat|phosphoric\s+acid\s+activat|chemical\s+activation)\b", re.I)),
    ("hydrochar_htc", re.compile(r"\b(hydrochar|hydrothermal\s+carboniz\w+)\b", re.I)),
    ("torrefied_thermal", re.compile(r"\b(torref\w+|thermal\s+modif\w+|heat-treated\s+wood|thermally\s+modified)\b", re.I)),
    ("alkali_pretreated", re.compile(r"\b(alkali\s+pretreat\w*|naoh\s+treat\w*|merceriz\w+|delignif\w+|bleach\w+)\b", re.I)),
    ("acid_steam_pretreated", re.compile(r"\b(acid\s+pretreat\w*|steam\s+explos\w*|dilute\s+acid|autohydrolysis|organosolv|ionic\s+liquid|deep\s+eutectic)\b", re.I)),
    ("biological_decay_weathering", re.compile(r"\b(brown-rot|white-rot|fungal\s+decay|enzymatic\s+hydrolysis|photodegrad\w+|weathering|uv\s+irradiat\w+)\b", re.I)),
]

FTIR_TABLE_HINT_RE = re.compile(
    r"\b(ft-?ir|atr-?ft-?ir|drifts?|infrared|wavenumber|wave\s*number|cm\s*[-−–]\s*1|band\s+assign\w*|peak\s+assign\w*|absorption\s+band\w*|characteristic\s+(?:band|peak)\w*|functional\s+group\w*|vibrational\s+mode\w*)\b",
    re.I,
)

# High-precision spectroscopic anomaly / published misassignment quarantine rules
# Tuple: (code, lo, hi, include_re, exclude_re_or_None, reason)
MISASSIGNMENT_RULES: List[Tuple[str, float, float, re.Pattern, Optional[re.Pattern], str]] = [
    (
        "MIS_CO2_MISLABELED_ORGANIC",
        2280.0,
        2420.0,
        re.compile(r"(c\s*[≡#]\s*c|alkyne|alcyne|c\s*[≡#]\s*n|nitrile|si\s*[-–]\s*h|silane|c\s*=\s*o\s+stretch|ketene|ketenimine|isocyanate|isothiocyanate)", re.I),
        None,
        "Atmospheric CO2 asymmetric stretching region (2380–2310 cm-1) misassigned to sample alkyne/nitrile/Si-H/carbonyl.",
    ),
    (
        "MIS_CO2_UNSUBTRACTED_AS_SAMPLE",
        2280.0,
        2420.0,
        re.compile(r"(o\s*=\s*c\s*=\s*o|carbon\s+dioxide|\bco2\b)", re.I),
        re.compile(r"(artifact|background|atmospher|noise|contamin)", re.I),
        "Unsubtracted atmospheric CO2 background peak reported inside sample functional-group table.",
    ),
    (
        "MIS_DIAMOND_ATR_2PHONON",
        1860.0,
        2279.0,
        re.compile(r"(alkyne|alcyne|c\s*[≡#]\s*c|metal\s+carbonyl|isothiocyanate|n\s*=\s*c\s*=\s*s|carbodiimide|allene|c\s*[≡#]\s*n|cumulene|\bco2\b)", re.I),
        re.compile(r"(artifact|diamond|background|atmospher)", re.I),
        "Diamond ATR two-phonon absorption artifact window (2300–1900 cm-1) misassigned to alkyne/metal-carbonyl/isothiocyanate/CO2 in biomass.",
    ),
    (
        "MIS_OH_BENDING_AT_3400",
        3150.0,
        3650.0,
        re.compile(r"o\s*[-–]\s*h\s+bend", re.I),
        re.compile(r"stretch", re.I),
        "3200–3600 cm-1 is O-H stretching, not O-H bending (bending occurs near 1640 / 1330 / 670 cm-1).",
    ),
    (
        "MIS_METHOXY_IN_CELLULOSE",
        1310.0,
        1350.0,
        re.compile(r"methox\w*.*cellulose|cellulose.*methox\w*", re.I),
        re.compile(r"lignin", re.I),
        "Chemically impossible assignment: cellulose contains no methoxyl groups (secondary transcription error).",
    ),
    (
        "MIS_MUN_1116_HGS_TYPO",
        1110.0,
        1122.0,
        re.compile(r"(hgs\s+lignin|ester.*conj|conj.*ester)", re.I),
        None,
        "Transcription typo of Faix (1991) 1166 cm-1 HGS conjugated ester band printed as 1116 cm-1.",
    ),
    (
        "MIS_CO_AS_CARBONYL_AT_1050",
        1010.0,
        1080.0,
        re.compile(r"^\s*(?:c\s*=\s*o\s+stretch|co\s*[-–]\s*o\s*[-–]\s*co\s+stretch|anhydride)", re.I),
        re.compile(r"c\s*[-–]\s*o", re.I),
        "Carbohydrate C–O stretching region (~1030–1060 cm-1) misprinted as C=O carbonyl or CO-O-CO anhydride stretching.",
    ),
    (
        "MIS_CELLULOSE_ESTER_1740",
        1720.0,
        1755.0,
        re.compile(r"\bcellulose\b", re.I),
        re.compile(r"(hemicellulos|lignin|pectin|oxid|acetyl|holocellulos|esterif|xylan|wax|lipid|fatty\s+acid|carbonyl|ketone|aldehyde|ester)", re.I),
        "Native unmodified cellulose has no ester C=O group at 1730–1745 cm-1 (belongs to hemicellulose xylan acetyls, pectin esters, or waxes).",
    ),
    (
        "MIS_CH3_AS_CH2_2960",
        2955.0,
        2975.0,
        re.compile(r"(?:ch2|methylene)", re.I),
        re.compile(r"(?:ch3|methyl\b|\bch\s*,|\bch\s+and)", re.I),
        "~2960 cm-1 is asymmetric methyl (-CH3) stretching, not pure methylene (-CH2-, which lies at ~2920 cm-1).",
    ),
    (
        "MIS_LIGNIN_1510_WRONG_BOND",
        1498.0,
        1522.0,
        re.compile(r"(secondary\s+aromatic\s+amine|n[-–−]h\s+bend.*lignin|c\s*=\s*o\s+(?:bond|stretch)|amides?\s*\(\s*ii\s*\))", re.I),
        re.compile(r"(c\s*=\s*c\s+stretch.*c\s*=\s*o\s+stretch\s+in\s+lignin)", re.I),
        "~1510 cm-1 in lignocellulosic biomass is lignin aromatic skeletal C=C stretching, not C=O carbonyl, extractive C=O, or amide II.",
    ),
    (
        "MIS_XYLAN_1230_AS_CARBONYL",
        1215.0,
        1255.0,
        re.compile(r"(?:unconjugated\s+c\s*=\s*o|c\s*=\s*o\s+stretch)", re.I),
        re.compile(r"(?:c\s*[-–−]\s*o|guaiacyl|syringyl|g\s+condensed|g\s+ring)", re.I),
        "~1230–1245 cm-1 is C–O stretching of acetyl/syringyl/xylan ester linkage, not pure C=O carbonyl stretching (~1735 cm-1).",
    ),
    (
        "MIS_GLYCOSIDIC_897_ALKENE",
        882.0,
        906.0,
        re.compile(r"(c\s*=\s*c\s*[-–]\s*h|c\s*=\s*c\s+bend|vinylidene|alkene\s+c[-–]h)", re.I),
        None,
        "~897 cm-1 in lignocellulose is cellulose beta-(1->4) glycosidic C1-H deformation, not alkene C=C-H / C=C bending.",
    ),
]


def http_get(url: str, retries: int = 3) -> bytes:
    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=35) as resp:
                return resp.read()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("Unreachable")


def esearch_pmc(term: str, retmax: int) -> List[str]:
    params = urllib.parse.urlencode(
        {
            "db": "pmc",
            "term": term,
            "retmax": str(retmax),
            "retmode": "json",
            "sort": "relevance",
        }
    )
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{params}"
    data = json.loads(http_get(url).decode("utf-8"))
    return [str(x) for x in data.get("esearchresult", {}).get("idlist", [])]


def clean_text(elem: Optional[ET.Element]) -> str:
    if elem is None:
        return ""
    text = "".join(elem.itertext())
    return re.sub(r"\s+", " ", text).strip()


def normalize_journal(title: str) -> str:
    t = re.sub(r"\s+", " ", (title or "").strip().lower())
    t = t.replace("&amp;", "&")
    # Strip PMC country/city parentheticals like "Sensors (Basel, Switzerland)" or "Polymers (Basel)"
    t_no_paren = re.sub(r"\s*\([^)]*(?:basel|switzerland|london|england|new york|netherlands|germany)[^)]*\)\s*$", "", t).strip()
    if t_no_paren in ACTIVE_SCIE_JOURNALS or t_no_paren in BLOCKED_JOURNALS:
        return t_no_paren
    # Strip PMC long subtitles like "Molecules : A Journal of Synthetic Chemistry..."
    if " : " in t_no_paren:
        head = t_no_paren.split(" : ", 1)[0].strip()
        if head in ACTIVE_SCIE_JOURNALS or head in BLOCKED_JOURNALS:
            return head
    # Accent folding for Maderas. Ciencia y tecnología
    t_fold = t_no_paren.replace("í", "i").replace("ó", "o").replace("á", "a").replace("é", "e")
    if t_fold in ACTIVE_SCIE_JOURNALS or t_fold in BLOCKED_JOURNALS:
        return t_fold
    return t_no_paren


def expand_table_rows(trs: List[ET.Element]) -> List[List[str]]:
    """Expand HTML/JATS table rows respecting colspan and rowspan."""
    grid: List[List[str]] = []
    pending: Dict[Tuple[int, int], str] = {}
    for r_idx, tr in enumerate(trs):
        row: List[str] = []
        c_idx = 0
        for cell in tr.findall("./*"):
            if cell.tag not in ("td", "th"):
                continue
            while (r_idx, c_idx) in pending:
                row.append(pending.pop((r_idx, c_idx)))
                c_idx += 1
            txt = clean_text(cell)
            try:
                colspan = max(1, min(8, int(cell.attrib.get("colspan", "1"))))
            except ValueError:
                colspan = 1
            try:
                rowspan = max(1, min(12, int(cell.attrib.get("rowspan", "1"))))
            except ValueError:
                rowspan = 1
            for cs in range(colspan):
                row.append(txt)
                for rs in range(1, rowspan):
                    pending[(r_idx + rs, c_idx + cs)] = txt
            c_idx += colspan
        while (r_idx, c_idx) in pending:
            row.append(pending.pop((r_idx, c_idx)))
            c_idx += 1
        grid.append(row)
    return grid


def parse_wavenumbers_from_cell(cell_text: str) -> List[Tuple[float, Optional[float], Optional[float]]]:
    """Parse mid-IR wavenumber(s) (400–4000 cm-1) from a table cell."""
    txt = cell_text.strip()
    if not txt or len(txt) > 90:
        return []
    if re.search(r"(°c|%\s*$|\bmg\b|\bwt%|\bkj/mol|\bm2/g|\bml/g|\bnm\b|\beV\b|\bppm\b|\bmin\b|\bh\b|\bpa\b|\bg/cm)", txt, re.I):
        return []
    cleaned = re.sub(r"cm\s*[-−–]\s*1", "", txt, flags=re.I)
    cleaned = re.sub(r"\[[0-9,\s–-]+\]", "", cleaned)
    # Remove intensity descriptors like (w-broad), (vs), (sh), trailing m/s/w/vw/vs/sh/br
    cleaned = re.sub(r"\((?:v?[swm]|sh|br|broad|strong|weak|medium|shoulder|w-broad|s-broad)[^)]*\)", "", cleaned, flags=re.I)
    cleaned = re.sub(r"\b(?:vs|vw|sh|br|m|s|w|broad|strong|weak|medium)\b", "", cleaned, flags=re.I)
    cleaned = cleaned.replace("−", "-").replace("–", "-").replace("—", "-").replace("~", "").replace("≈", "").replace("∼", "")
    cleaned = re.sub(r"\b([1-4]),([0-9]{3})\b", r"\1\2", cleaned)
    if len(re.findall(r"[A-Za-z]", cleaned)) > 14:
        return []

    results: List[Tuple[float, Optional[float], Optional[float]]] = []
    range_matches = list(re.finditer(r"(?<![.\d])(\d{3,4}(?:\.\d{1,2})?)\s*-\s*(\d{3,4}(?:\.\d{1,2})?)(?![.\d])", cleaned))
    used_spans: List[Tuple[int, int]] = []
    for m in range_matches:
        a, b = float(m.group(1)), float(m.group(2))
        lo, hi = min(a, b), max(a, b)
        if 380.0 <= lo <= 4050.0 and 380.0 <= hi <= 4050.0 and (hi - lo) <= 750.0:
            results.append((round((lo + hi) / 2.0, 2), round(lo, 2), round(hi, 2)))
            used_spans.append(m.span())

    for m in re.finditer(r"(?<![.\d])(\d{3,4}(?:\.\d{1,2})?)(?![.\d])", cleaned):
        if any(s <= m.start() and m.end() <= e for s, e in used_spans):
            continue
        val = float(m.group(1))
        if 380.0 <= val <= 4050.0:
            results.append((round(val, 2), round(val, 2), round(val, 2)))

    uniq: List[Tuple[float, Optional[float], Optional[float]]] = []
    seen: Set[Tuple[float, Optional[float], Optional[float]]] = set()
    for item in results:
        if item not in seen:
            seen.add(item)
            uniq.append(item)
    return uniq[:4]


def is_valid_assignment_text(text: str) -> bool:
    t = text.strip()
    if len(t) < 4 or len(t) > 420:
        return False
    if re.fullmatch(r"[\d.,\s±+\-–—/%()\[\]]+", t):
        return False
    return bool(
        re.search(
            r"(stretch\w*|bend\w*|deform\w*|wag\w*|rock\w*|sciss\w*|breath\w*|vibrat\w*|skeletal|"
            r"ring|link\w*|bond\w*|group\w*|carbonyl|hydroxyl|carboxyl|ester|ether|ketone|aldehyde|"
            r"phenol\w*|methox\w*|aromatic|aliphatic|methyl\w*|glycosidic|anomeric|cellulose|hemicellulose|"
            r"lignin|xylan|pectin|mannan|guaiacyl|syringyl|wax|lipid|silica|calcite|carbonate|oxalate|"
            r"phosphate|water|o[-–]h|c[-–]h|c\s*=\s*o|c\s*=\s*c|c[-–]o|si[-–]o|co3|po4|ch2|ch3|coo|ν|δ|γ)",
            t,
            re.I,
        )
    )


def detect_sampling_mode(full_text: str) -> str:
    lower = full_text.lower()
    has_atr = bool(re.search(r"\b(atr-?ft-?ir|attenuated\s+total\s+reflect\w*|diamond\s+atr|znse\s+atr|ge\s+atr|universal\s+atr)\b", lower))
    has_kbr = bool(re.search(r"\b(kbr\s+pellet|kbr\s+disc|kbr\s+disk|potassium\s+bromide|pressed\s+with\s+kbr|mixed\s+with\s+kbr|kbr\s+method|kbr\s+tablet)\b", lower))
    has_drifts = bool(re.search(r"\b(drifts?|diffuse\s+reflectance\s+infrared)\b", lower))
    has_pas = bool(re.search(r"\b(ftir-?pas|photoacoustic\s+infrared|photoacoustic\s+spectroscopy)\b", lower))
    modes = [m for flag, m in ((has_atr, "atr"), (has_kbr, "kbr"), (has_drifts, "drifts"), (has_pas, "pas")) if flag]
    if len(modes) == 1:
        return modes[0]
    if len(modes) > 1:
        return "mixed_" + "_".join(modes[:2])
    return "unspecified"


def classify_feedstock(title_abs: str) -> Tuple[str, List[str]]:
    tags: List[str] = []
    primary = "lignocellulosic_general"
    for cls_name, pat in FEEDSTOCK_CLASS_PATTERNS:
        if pat.search(title_abs):
            tags.append(cls_name)
            if primary == "lignocellulosic_general":
                primary = cls_name
    return primary, tags


def classify_treatments(title_abs: str) -> List[str]:
    found = [name for name, pat in TREATMENT_PATTERNS if pat.search(title_abs)]
    return found or ["raw_or_general"]


def check_misassignment(wn_center: float, assignment: str, sampling_mode: str) -> Optional[Dict[str, str]]:
    for code, lo, hi, pat, excl, reason in MISASSIGNMENT_RULES:
        if lo <= wn_center <= hi and pat.search(assignment):
            if excl is not None and excl.search(assignment):
                continue
            if code == "MIS_DIAMOND_ATR_2PHONON" and sampling_mode == "kbr":
                continue
            return {"rule_code": code, "reason": reason}
    return None


CANONICAL_JOURNAL_DISPLAY: Dict[str, str] = {
    "plos one": "PLOS ONE",
    "polymers": "Polymers",
    "materials": "Materials",
    "molecules": "Molecules",
    "nanomaterials": "Nanomaterials",
    "foods": "Foods",
    "forests": "Forests",
    "energies": "Energies",
    "processes": "Processes",
    "sustainability": "Sustainability",
    "agronomy": "Agronomy",
    "plants": "Plants",
    "antioxidants": "Antioxidants",
    "applied sciences": "Applied Sciences",
    "international journal of molecular sciences": "International Journal of Molecular Sciences",
    "environmental science and pollution research international": "Environmental Science and Pollution Research",
    "the new phytologist": "New Phytologist",
    "acs sustainable chemistry and engineering": "ACS Sustainable Chemistry & Engineering",
    "journal of agricultural and food chemistry": "Journal of Agricultural and Food Chemistry",
}


def canonical_journal_display(jtitle: str, jnorm: str) -> str:
    if jnorm in CANONICAL_JOURNAL_DISPLAY:
        return CANONICAL_JOURNAL_DISPLAY[jnorm]
    cleaned = re.sub(r"\s*\([^)]*(?:basel|switzerland|london|england|new york|netherlands|germany)[^)]*\)\s*$", "", jtitle, flags=re.I).strip()
    if " : " in cleaned:
        cleaned = cleaned.split(" : ", 1)[0].strip()
    return cleaned or jtitle


def parse_article_xml(article: ET.Element) -> Optional[Dict[str, Any]]:
    art_type = (article.attrib.get("article-type") or "").lower()
    if art_type in ("retraction", "correction", "erratum", "corrigendum", "addendum", "editorial", "letter"):
        return None
    meta = article.find(".//front/article-meta")
    jmeta = article.find(".//front/journal-meta")
    if meta is None or jmeta is None:
        return None

    jtitle_raw = clean_text(jmeta.find(".//journal-title"))
    jnorm = normalize_journal(jtitle_raw)
    if jnorm in BLOCKED_JOURNALS or jnorm not in ACTIVE_SCIE_JOURNALS:
        return None
    jtitle = canonical_journal_display(jtitle_raw, jnorm)

    doi = None
    pmc_id = None
    for aid in meta.findall(".//article-id"):
        atype = aid.attrib.get("pub-id-type", "")
        if atype == "doi" and aid.text:
            doi = aid.text.strip()
        elif atype in ("pmc", "pmcid") and aid.text:
            val = aid.text.strip()
            pmc_id = val if val.upper().startswith("PMC") else f"PMC{val}"
    if not doi or not doi.startswith("10."):
        return None

    title = clean_text(meta.find(".//title-group/article-title")).rstrip("†‡* ")
    abstract = clean_text(meta.find(".//abstract"))
    title_abs = f"{title} {abstract}"
    if RETRACTED_OR_ERRATUM_RE.search(title):
        return None
    # Reject Raman-only papers (no FTIR/infrared in title when Raman is the primary method in title)
    if re.search(r"\braman\b", title, re.I) and not re.search(r"\b(ft-?ir|infrared|atr-?ir)\b", title, re.I):
        return None
    if OFF_TOPIC_TITLE_RE.search(title):
        return None
    if not BIOMASS_POSITIVE_RE.search(title_abs):
        return None

    year = None
    for pdate in meta.findall(".//pub-date"):
        y_el = pdate.find("year")
        if y_el is not None and y_el.text and y_el.text.strip().isdigit():
            y_val = int(y_el.text.strip())
            if 1950 <= y_val <= 2026:
                year = y_val
                if pdate.attrib.get("pub-type") in ("epub", "ppub", "collection"):
                    break
    if year is None:
        return None

    vol = clean_text(meta.find("volume"))
    issue = clean_text(meta.find("issue"))
    fpage = clean_text(meta.find("fpage"))
    lpage = clean_text(meta.find("lpage"))
    eloc = clean_text(meta.find("elocation-id"))
    pages = f"{fpage}-{lpage}" if (fpage and lpage and fpage != lpage) else (fpage or eloc)

    authors: List[str] = []
    for contrib in meta.findall(".//contrib-group/contrib[@contrib-type='author']"):
        surname = clean_text(contrib.find(".//name/surname"))
        given = clean_text(contrib.find(".//name/given-names"))
        if surname:
            authors.append(f"{surname}, {given}" if given else surname)
    if not authors:
        return None

    body = article.find(".//body")
    if body is None:
        return None

    methods_text = title_abs
    for sec in body.findall(".//sec"):
        stitle = clean_text(sec.find("title")).lower()
        if any(k in stitle for k in ("method", "material", "experiment", "ftir", "ft-ir", "infrared", "spectroscop", "characteriz")):
            methods_text += " " + clean_text(sec)[:4500]
    sampling_mode = detect_sampling_mode(methods_text)
    feedstock_class, feedstock_tags = classify_feedstock(title_abs)
    treatments = classify_treatments(title_abs)

    observations: List[Dict[str, Any]] = []
    misassignments: List[Dict[str, Any]] = []

    # Extract tables from BOTH <body> and <floats-group> (MDPI JATS XML stores tables in <floats-group>!)
    for tw in article.findall(".//table-wrap"):
        label = clean_text(tw.find("label")) or tw.attrib.get("id", "Table")
        caption = clean_text(tw.find("caption"))
        table_el = tw.find(".//table")
        if table_el is None:
            continue

        # Reject Raman-only tables explicitly
        if re.search(r"\braman\b", caption, re.I) and not re.search(r"\b(ft-?ir|atr-?ft-?ir|infrared)\b", caption, re.I):
            continue
        if OFF_TOPIC_CAPTION_RE.search(caption) and not re.search(r"\b(ft-?ir|atr-?ft-?ir|infrared)\b", caption, re.I):
            continue
        if re.search(r"\b(plasma|blood|hornet|larval|vespa|pollen|studied\s+oils|essential\s+oil|olive\s+oil|vegetable\s+oil|milk|cheese|honey|propolis|amide\s+i|raman\s+shift|ft-?raman)\b", caption, re.I):
            continue

        thead_trs = table_el.findall(".//thead/tr")
        tbody_trs = table_el.findall(".//tbody/tr")
        if tbody_trs:
            header_rows = expand_table_rows(thead_trs)
            body_rows = expand_table_rows(tbody_trs)
        else:
            all_trs = table_el.findall(".//tr")
            if len(all_trs) < 4:
                continue
            expanded = expand_table_rows(all_trs)
            header_rows = [expanded[0]]
            body_rows = expanded[1:]

        if len(body_rows) < 3:
            continue

        header_flat = " ".join(" ".join(r) for r in header_rows)
        cap_hdr = f"{caption} {header_flat}"
        if not FTIR_TABLE_HINT_RE.search(cap_hdr):
            continue

        max_cols = max((len(r) for r in body_rows), default=0)
        if max_cols < 2 or max_cols > 20:
            continue

        # Merge multi-row headers per column
        col_headers: List[str] = []
        for ci in range(max_cols):
            parts = []
            for hr in header_rows:
                if ci < len(hr) and hr[ci] and (not parts or hr[ci] != parts[-1]):
                    parts.append(hr[ci])
            col_headers.append(" / ".join(parts))

        wn_hits = [0] * max_cols
        wn_vals_by_col: List[List[float]] = [[] for _ in range(max_cols)]
        assign_hits = [0] * max_cols

        for r in body_rows[:120]:
            for ci, cell in enumerate(r):
                if ci >= max_cols:
                    continue
                parsed_wns = parse_wavenumbers_from_cell(cell)
                if parsed_wns:
                    wn_hits[ci] += 1
                    wn_vals_by_col[ci].append(parsed_wns[0][0])
                if is_valid_assignment_text(cell):
                    assign_hits[ci] += 1

        # Identify valid wavenumber columns: >=3 parsed mid-IR values spanning >=250 cm-1
        # and not dominated by citation/reference header or text assignments
        wn_cols: List[int] = []
        for ci in range(max_cols):
            h_low = col_headers[ci].lower()
            if re.search(r"\b(ref|reference|citation|year|no\.?|order|id|pca|factor|intensity|ratio|area|depth|μm|um)\b", h_low):
                continue
            vals = wn_vals_by_col[ci]
            if len(vals) >= 3 and (max(vals) - min(vals)) >= 250.0 and wn_hits[ci] >= assign_hits[ci]:
                # Reject year columns (all values in 1970..2026)
                if all(1960.0 <= v <= 2026.0 for v in vals):
                    continue
                wn_cols.append(ci)

        if not wn_cols:
            continue

        # Cap multi-sample wavenumber columns to at most 4 representative columns per table to avoid
        # one 10-column sample matrix inflating observation counts artificially
        if len(wn_cols) > 4:
            # Prefer explicit "wavenumber"/"cm-1"/"band"/"peak" header column if present
            explicit_wn = [c for c in wn_cols if re.search(r"(wave\s*number|cm\s*[-−–]\s*1|band|peak|frequency|position|range)", col_headers[c], re.I)]
            wn_cols = explicit_wn[:2] if explicit_wn else wn_cols[:4]

        # Identify assignment text columns (excluding wn_cols and reference/number columns)
        text_cols: List[int] = []
        for ci in range(max_cols):
            if ci in wn_cols:
                continue
            h_low = col_headers[ci].lower()
            if re.search(r"\b(ref|reference|citation|no\.?|order|pca|factor|depth|intensity|ratio)\b", h_low):
                continue
            if assign_hits[ci] >= 3:
                text_cols.append(ci)

        if not text_cols:
            continue
        # Keep primary assignment column + optional secondary vibration/component column
        text_cols.sort(key=lambda c: (
            -int(bool(re.search(r"(assign|vibration|functional|group|bond|mode|description)", col_headers[c], re.I))),
            -assign_hits[c],
        ))
        primary_assign_col = text_cols[0]
        extra_text_col = text_cols[1] if len(text_cols) > 1 and assign_hits[text_cols[1]] >= 3 else None

        seen_row_keys: Set[Tuple[float, str]] = set()
        for r in body_rows:
            if primary_assign_col >= len(r):
                continue
            base_assign = r[primary_assign_col].strip()
            extra_txt = r[extra_text_col].strip() if (extra_text_col is not None and extra_text_col < len(r)) else ""
            if extra_txt and is_valid_assignment_text(extra_txt) and extra_txt.lower() not in base_assign.lower():
                assign_txt = f"{base_assign} [{extra_txt}]" if base_assign else extra_txt
            else:
                assign_txt = base_assign
            if not is_valid_assignment_text(assign_txt):
                continue
            # Reject protein-only amide secondary structure rows
            if re.search(r"\b(amide\s+i\s*:|α-helix|β-sheet|β-turn|random\s+coil)\b", assign_txt, re.I):
                continue

            for wcol in wn_cols:
                if wcol >= len(r):
                    continue
                wns = parse_wavenumbers_from_cell(r[wcol])
                if not wns:
                    continue
                sample_hdr = col_headers[wcol].strip() if len(wn_cols) > 1 else ""
                for wn_center, wn_lo, wn_hi in wns:
                    dedup_key = (round(wn_center, 1), assign_txt[:80].lower())
                    if dedup_key in seen_row_keys:
                        continue
                    seen_row_keys.add(dedup_key)

                    mis = check_misassignment(wn_center, assign_txt, sampling_mode)
                    row_obj: Dict[str, Any] = {
                        "doi": doi,
                        "pmc_id": pmc_id,
                        "table_locator": label,
                        "reported_wn_cm1": wn_center,
                        "reported_wn_min_cm1": wn_lo,
                        "reported_wn_max_cm1": wn_hi,
                        "assignment_verbatim": assign_txt,
                        "sampling_mode": sampling_mode,
                        "feedstock_class": feedstock_class,
                        "treatments": treatments,
                    }
                    if sample_hdr and len(sample_hdr) <= 60:
                        row_obj["sample_column"] = sample_hdr
                    if mis is not None:
                        row_obj["misassignment_code"] = mis["rule_code"]
                        row_obj["misassignment_reason"] = mis["reason"]
                        misassignments.append(row_obj)
                    else:
                        observations.append(row_obj)

    if not observations and not misassignments:
        return None
    # Require at least 3 genuine FTIR observations from a paper so single-row incidental tables don't dilute quality
    if len(observations) + len(misassignments) < 3:
        return None

    return {
        "doi": doi,
        "pmc_id": pmc_id,
        "title": title,
        "journal": jtitle,
        "journal_normalized": jnorm,
        "year": year,
        "volume": vol,
        "issue": issue,
        "pages": pages,
        "authors": authors,
        "sampling_mode": sampling_mode,
        "feedstock_class": feedstock_class,
        "feedstock_tags": feedstock_tags,
        "treatments": treatments,
        "observation_count": len(observations),
        "misassignment_count": len(misassignments),
        "observations": observations,
        "misassignments": misassignments,
    }


def fetch_pmc_batch(pmcids: List[str]) -> ET.Element:
    key = hashlib.sha256(",".join(pmcids).encode()).hexdigest()[:16]
    cache_file = CACHE_DIR / f"batch3_{key}.xml"
    if cache_file.is_file():
        raw = cache_file.read_bytes()
    else:
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={','.join(pmcids)}&retmode=xml"
        raw = http_get(url)
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        cache_file.write_bytes(raw)
        time.sleep(0.36)
    return ET.fromstring(raw)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    # First index ALL PMCIDs already cached locally from previous batch files so we don't re-fetch them
    papers: Dict[str, Dict[str, Any]] = {}
    cached_pmcids: Set[str] = set()
    old_batches = sorted(CACHE_DIR.glob("*.xml"))
    if old_batches:
        for bf in old_batches:
            try:
                root = ET.fromstring(bf.read_bytes())
            except Exception:
                continue
            for art in root.findall(".//article"):
                for aid in art.findall(".//front/article-meta//article-id"):
                    if aid.attrib.get("pub-id-type") in ("pmc", "pmcid") and aid.text:
                        cached_pmcids.add(re.sub(r"^PMC", "", aid.text.strip(), flags=re.I))
                parsed = parse_article_xml(art)
                if parsed is not None:
                    doi_key = parsed["doi"].lower()
                    if doi_key not in papers or parsed["observation_count"] > papers[doi_key]["observation_count"]:
                        papers[doi_key] = parsed
        print(
            f"[cache-reuse] Re-parsed {len(old_batches)} cached batches ({len(cached_pmcids)} PMCs) -> "
            f"{len(papers)} SCIE papers, {sum(p['observation_count'] for p in papers.values())} obs, "
            f"{sum(p['misassignment_count'] for p in papers.values())} misassignments",
            flush=True,
        )

    import sys
    cache_only = "--cache-only" in sys.argv
    all_new_pmcids: List[str] = []
    seen_ids: Set[str] = set(cached_pmcids)
    query_stats: Dict[str, int] = {}

    if not cache_only:
        for qname, qterm, retmax in PMC_QUERIES:
            try:
                ids = esearch_pmc(qterm, retmax)
                added = 0
                for pid in ids:
                    if pid not in seen_ids:
                        seen_ids.add(pid)
                        all_new_pmcids.append(pid)
                        added += 1
                query_stats[qname] = added
                print(f"[esearch] {qname}: {len(ids)} found, {added} new (total new to fetch: {len(all_new_pmcids)})", flush=True)
                time.sleep(0.36)
            except Exception as exc:
                print(f"[esearch] {qname} FAILED: {exc}", flush=True)

    batch_size = 25
    total_batches = (len(all_new_pmcids) + batch_size - 1) // batch_size

    for b_idx in range(total_batches):
        batch = all_new_pmcids[b_idx * batch_size : (b_idx + 1) * batch_size]
        try:
            root = fetch_pmc_batch(batch)
        except Exception as exc:
            print(f"[efetch] batch {b_idx+1}/{total_batches} failed: {exc}", flush=True)
            continue
        for art in root.findall(".//article"):
            parsed = parse_article_xml(art)
            if parsed is not None:
                doi_key = parsed["doi"].lower()
                if doi_key not in papers or parsed["observation_count"] > papers[doi_key]["observation_count"]:
                    papers[doi_key] = parsed
        if (b_idx + 1) % 10 == 0 or (b_idx + 1) == total_batches:
            tot_obs = sum(p["observation_count"] for p in papers.values())
            tot_mis = sum(p["misassignment_count"] for p in papers.values())
            print(
                f"[efetch] batch {b_idx+1}/{total_batches} | SCIE papers: {len(papers)} | verified obs: {tot_obs} | quarantined mis: {tot_mis}",
                flush=True,
            )

    paper_list = sorted(papers.values(), key=lambda p: (-p["observation_count"], p["year"], p["doi"]))
    summary = {
        "harvested_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "query_stats": query_stats,
        "unique_pmcids_scanned": len(seen_ids),
        "active_scie_papers_with_tables": len(paper_list),
        "total_verified_observations": sum(p["observation_count"] for p in paper_list),
        "total_quarantined_misassignments": sum(p["misassignment_count"] for p in paper_list),
        "papers": paper_list,
    }
    out_file = OUT_DIR / "pmc_harvest_raw.json"
    out_file.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(
        f"DONE: {summary['active_scie_papers_with_tables']} active-SCIE papers | "
        f"{summary['total_verified_observations']} verified observations | "
        f"{summary['total_quarantined_misassignments']} quarantined misassignments -> {out_file}",
        flush=True,
    )


if __name__ == "__main__":
    main()
