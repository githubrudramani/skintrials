"""Settings and domain vocabulary for sun-damaged skin, actinic keratosis and cSCC.

Edit this file to widen or narrow what the pipeline collects.
"""
import os
from pathlib import Path

DB_PATH = Path(os.environ.get("SKINTRIALS_DB", "skintrials.db"))
PLOTS_DIR = Path(os.environ.get("SKINTRIALS_PLOTS", "plots"))
# expression cache: set SKINTRIALS_CACHE (default ./expr_cache)

# --- ClinicalTrials.gov -----------------------------------------------------
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies"

# Condition search (Essie syntax). Phrases are quoted so they match as phrases.
# Deliberately NO tissue-state term here: tissue state is tagged afterwards,
# so trials that never say "sun damaged" are still collected.
CTGOV_CONDITION_QUERY = " OR ".join(
    f'"{t}"'
    for t in [
        "actinic keratosis",
        "solar keratosis",
        "cutaneous squamous cell carcinoma",
        "squamous cell carcinoma of skin",
        "keratinocyte carcinoma",
        "Bowen's disease",
        "field cancerization",
        "photodamage",
        "photoaging",
        "solar elastosis",
        "non-melanoma skin cancer",
    ]
)

# Statuses to collect. Empty list = every status (needed for trend history).
CTGOV_STATUSES: list[str] = []

# --- PubMed / NCBI E-utilities ---------------------------------------------
EUTILS_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
NCBI_API_KEY = os.environ.get("NCBI_API_KEY")  # optional: 10 req/s instead of 3
NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")  # NCBI asks for a contact email
NCBI_TOOL = "skintrials"

PUBMED_TOPIC_QUERY = (
    '("keratosis, actinic"[MeSH] OR "actinic keratosis"[tiab] OR "solar keratosis"[tiab] '
    'OR "cutaneous squamous cell carcinoma"[tiab] OR "cSCC"[tiab] '
    'OR "field cancerization"[tiab] OR "photodamaged skin"[tiab] OR "sun-damaged skin"[tiab] '
    'OR "sun-protected skin"[tiab]) '
    "AND (clinical trial[pt] OR randomized controlled trial[pt] OR meta-analysis[pt] "
    "OR systematic review[pt] OR comparative study[pt])"
)
PUBMED_DAYS_BACK_FIRST_RUN = 365 * 3  # how far back the first literature pull goes

# --- GEO (sample-level datasets) -------------------------------------------
GEO_QUERY = (
    '("actinic keratosis" OR "actinic keratoses" OR "solar keratosis" '
    'OR "cutaneous squamous cell carcinoma" OR "skin squamous cell carcinoma" OR "cSCC" '
    'OR "Bowen\'s disease" OR "sun-protected skin" OR "sun-exposed skin" OR "sun protected skin" '
    'OR "sun exposed skin" OR "photoaging" OR "photoaged skin" OR "photodamaged skin" '
    'OR "chronically sun-exposed") '
    'AND "Homo sapiens"[Organism] AND gse[Entry Type]'
)

# --- Website (site/index.html) ---------------------------------------------
# Gene lists and signatures shown on the site, grouped by project. Edit the CSV to change them;
# columns: group, set, kind (genes | signature | note), gene (as given), human (symbol used), note.
GENE_SETS_FILE = Path(os.environ.get("SKINTRIALS_GENE_SETS", "gene_sets.csv"))
# Fallback list when gene_sets.csv is missing:
# Genes pre-computed for the static site's box-plot viewer (any gene works in chat / CLI).
SITE_GENES = os.environ.get(
    "SKINTRIALS_SITE_GENES",
    "KRT17,TP53,CDKN2A,NOTCH1,MMP1,MMP10,PTHLH,SERPINB4,KRT16,S100A8,MKI67,TOP2A",
).split(",")

# EU CTIS search (set SKINTRIALS_CTIS=0 to switch off)
CTIS_ENABLED = os.environ.get("SKINTRIALS_CTIS", "1") != "0"
# Hand corrections of trial stage tags (id, tissue_states separated by ';', note)
TRIAL_LABELS_FILE = Path(os.environ.get("SKINTRIALS_TRIAL_LABELS", "trial_labels.csv"))
# Hand-checked sample labels for GEO series whose metadata the rules can't read
GEO_LABELS_FILE = Path(os.environ.get("SKINTRIALS_GEO_LABELS", "geo_labels.csv"))
# How the authors' column codes map to GEO samples, for tables whose headers name no sample (e.g. "1A", "1B")
GEO_COLUMNS_FILE = Path(os.environ.get("SKINTRIALS_GEO_COLUMNS", "geo_columns.csv"))

# --- LLM tagging ------------------------------------------------------------
ANTHROPIC_MODEL = os.environ.get("SKINTRIALS_MODEL", "claude-haiku-5-5")
CHAT_MODEL = os.environ.get("SKINTRIALS_CHAT_MODEL", "claude-sonnet-5-5")

# --- Keyword vocabulary (used by the offline tagger and as hints to the LLM) -
# Matching is case-insensitive and anchored at the start of a word, so a stem
# like "retino" matches "retinoid". Keywords of 4 characters or fewer must
# match a whole word ("ak" will not match "peak").
TISSUE_KEYWORDS = {
    "sun_protected": [
        "sun-protected", "sun protected", "photoprotected", "non-sun-exposed",
        "non sun exposed", "buttock skin", "unexposed skin",
    ],
    "sun_damaged_field": [
        "photodamage", "photo-damage", "photodamaged", "sun-damaged", "sun damaged",
        "actinic damage", "solar elastosis", "field cancerization", "field cancerisation",
        "field therapy", "field treatment", "photoaging", "photoageing",
    ],
    "actinic_keratosis": [
        "actinic keratos", "solar keratos", "olsen grade", "aks", "ak",
        "keratosis, actinic", "keratoses, actinic", "keratosis actinic", "keratoses actinic",
    ],
    "cscc_in_situ": [
        "bowen", "squamous cell carcinoma in situ", "scc in situ", "sccis", "intraepidermal carcinoma",
    ],
    "cscc_invasive": [
        "cutaneous squamous cell carcinoma", "cscc", "squamous cell carcinoma of the skin",
        "squamous cell carcinoma of skin", "keratinocyte carcinoma", "skin squamous",
        "squamous cell skin carcinoma", "squamous cell skin cancer", "squamous skin cancer",
        "squamous cell cancer of the skin", "cutaneous squamous cell cancer", "cutaneous scc",
    ],
    "cscc_advanced": [
        "metastatic", "locally advanced", "unresectable", "advanced cutaneous squamous",
        "advanced cscc", "lacscc", "mcscc",
    ],
}

INTERVENTION_CLASSES = {
    "topical_field_therapy": [
        "fluorouracil", "5-fu", "5fu", "imiquimod", "diclofenac", "tirbanibulin",
        "ingenol", "calcipotriene", "calcipotriol", "retinoid", "retinol", "retinoic", "tretinoin",
    ],
    "photodynamic_therapy": [
        "photodynamic", "pdt", "aminolevulin", "ala-pdt", "methyl aminolevulinate",
        "mal-pdt", "daylight", "bf-200",
    ],
    "pd1_pdl1_immunotherapy": [
        "cemiplimab", "pembrolizumab", "cosibelimab", "nivolumab", "avelumab",
        "atezolizumab", "durvalumab", "pd-1", "pd-l1", "retifanlimab", "tislelizumab",
    ],
    "egfr_inhibitor": ["cetuximab", "panitumumab", "erlotinib", "gefitinib", "egfr"],
    "chemoprevention": [
        "nicotinamide", "niacinamide", "acitretin", "polypodium", "sunscreen", "spf",
        "difluoromethylornithine", "dfmo", "capecitabine",
    ],
    "procedural": [
        "cryotherapy", "cryosurgery", "laser", "chemical peel", "curettage",
        "excision", "mohs", "surgery", "microneedl",
    ],
    "radiotherapy": ["radiotherapy", "radiation therapy", "brachytherapy", "radiation"],
    "intralesional_or_oncolytic": ["intralesional", "oncolytic", "rp1", "vusolimogene", "talimogene"],
}

DRUG_NAMES = sorted({
    kw for cls in ("topical_field_therapy", "pd1_pdl1_immunotherapy", "egfr_inhibitor", "chemoprevention")
    for kw in INTERVENTION_CLASSES[cls]
    if len(kw) > 5 and kw.isalpha()
})

IMMUNOSUPPRESSED_KEYWORDS = [
    "organ transplant", "transplant recipient", "otr", "immunosuppress",
    "immunocompromised", "kidney transplant", "renal transplant", "cll",
]
