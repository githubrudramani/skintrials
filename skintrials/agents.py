"""Normalise ClinicalTrials.gov intervention names into agents.

"Cemiplimab (REGN2810) 350 mg IV", "Libtayo" and "REGN2810" all become "cemiplimab";
combinations are split; placebo/vehicle/sham are kept apart from real agents.
Extend SYNONYMS when a new brand or code name turns up.
"""
import re

# canonical name -> patterns (matched case-insensitively at word starts)
SYNONYMS = {
    "cemiplimab": ["cemiplimab", "regn2810", "regn 2810", "libtayo"],
    "pembrolizumab": ["pembrolizumab", "keytruda", "mk-3475", "mk3475"],
    "nivolumab": ["nivolumab", "opdivo", "bms-936558"],
    "cosibelimab": ["cosibelimab", "ck-301", "unloxcyt"],
    "avelumab": ["avelumab", "bavencio"],
    "atezolizumab": ["atezolizumab", "tecentriq"],
    "durvalumab": ["durvalumab", "imfinzi"],
    "retifanlimab": ["retifanlimab", "incmga00012"],
    "tislelizumab": ["tislelizumab"],
    "ipilimumab": ["ipilimumab", "yervoy"],
    "relatlimab": ["relatlimab"],
    "cetuximab": ["cetuximab", "erbitux"],
    "panitumumab": ["panitumumab", "vectibix"],
    "gefitinib": ["gefitinib", "iressa"],
    "erlotinib": ["erlotinib", "tarceva"],
    "vusolimogene oderparepvec (RP1)": ["vusolimogene", "rp1"],
    "talimogene laherparepvec": ["talimogene", "t-vec", "imlygic"],
    "fluorouracil": ["fluorouracil", "5-fluorouracil", "5fluorouracil", "5-fu", "5fu", "efudex", "carac", "fluoroplex", "tolak"],
    "calcipotriol": ["calcipotriol", "calcipotriene", "dovonex"],
    "imiquimod": ["imiquimod", "aldara", "zyclara"],
    "diclofenac": ["diclofenac", "solaraze"],
    "tirbanibulin": ["tirbanibulin", "klisyri", "kx2-391", "kx-01"],
    "ingenol mebutate": ["ingenol", "picato", "pep005"],
    "ingenol disoxate (LEO 43204)": ["ingenol disoxate", "leo 43204", "leo43204"],
    "aminolevulinic acid (ALA)": ["aminolevulinic", "aminolaevulinic", "5-ala", "ala-pdt", "levulan", "ameluz",
                                  "bf-200", "alacare", "5-aminolevulinic", "ala"],
    "methyl aminolevulinate (MAL)": ["methyl aminolevulinate", "methyl-aminolevulinate", "methylaminolevulinate",
                                     "metvix", "metvixia", "mal-pdt", "luxerm", "mal"],
    "hexyl aminolevulinate": ["hexyl aminolevulinate", "hexaminolevulinate"],
    "tretinoin": ["tretinoin", "all-trans retinoic"],
    "acitretin": ["acitretin", "soriatane"],
    "isotretinoin": ["isotretinoin"],
    "tazarotene": ["tazarotene"],
    "adapalene": ["adapalene"],
    "nicotinamide": ["nicotinamide", "niacinamide"],
    "capecitabine": ["capecitabine", "xeloda"],
    "cisplatin": ["cisplatin"],
    "carboplatin": ["carboplatin"],
    "paclitaxel": ["paclitaxel", "taxol"],
    "docetaxel": ["docetaxel"],
    "methotrexate": ["methotrexate"],
    "interferon alfa": ["interferon alfa", "interferon alpha", "ifn-alpha", "ifn alpha"],
    "sirolimus": ["sirolimus", "rapamycin"],
    "everolimus": ["everolimus"],
    "difluoromethylornithine (DFMO)": ["eflornithine", "difluoromethylornithine", "dfmo"],
    "polypodium leucotomos": ["polypodium", "heliocare", "fernblock"],
    "sunscreen": ["sunscreen", "sun screen", "spf", "sun protection factor", "photoprotect"],
    "celecoxib": ["celecoxib", "celebrex"],
    "metformin": ["metformin"],
    "vitamin D": ["vitamin d", "cholecalciferol", "calcitriol"],
    "T4N5 liposome lotion": ["t4n5"],
    "afamelanotide": ["afamelanotide"],
    "hydroxychloroquine": ["hydroxychloroquine"],
    "sulindac": ["sulindac"],
    "lenvatinib": ["lenvatinib", "lenvima"],
    "vismodegib": ["vismodegib"],
    "dabrafenib": ["dabrafenib"],
    "trametinib": ["trametinib"],
    "hydrogen peroxide (A-101)": ["a-101", "hydrogen peroxide"],
    "photodynamic therapy (unspecified)": ["photodynamic therapy", "pdt"],
}
# non-drug interventions, grouped the same way (procedures, devices, radiation)
OTHER = {
    "cryotherapy": ["cryotherapy", "cryosurgery", "liquid nitrogen", "cryo"],
    "surgery / excision": ["surgery", "surgical", "excision", "resection", "mohs", "curettage"],
    "radiotherapy": ["radiotherapy", "radiation", "brachytherapy", "irradiation", "imrt", "electron beam"],
    "laser": ["laser", "ablative fractional", "fractional", "erbium", "er:yag", "yag", "afl", "co2", "pulsed dye"],
    "chemical peel": ["chemical peel", "trichloroacetic", "tca peel", "peel"],
    "daylight / light source": ["daylight", "blue light", "red light", "light-emitting", "led ", "illumination",
                                "blu-u", "bluu", "intense pulsed light", "ipl"],
    "skin care / emollient": ["moisturizer", "moisturiser", "cleanser", "vaseline", "petrolatum", "emollient"],
    "assessment / sampling (non-therapeutic)": ["biospecimen", "tomography", "questionnaire", "assessment", "biomarker",
                                                 "survey", "interview", "laboratory", "pharmacological study", "lesion count",
                                                 "echocardiograph", "audiometric", "fluorescence intensity",
                                                 "expression analysis", "educational", "magnetic resonance", "mri",
                                                 "ct scan", "pet scan", "photograph"],
    "microneedling": ["microneedl"],
    "imaging / diagnostic device": ["optical coherence", "confocal", "dermoscop", "imaging", "ultrasound", "biopsy"],
}
PLACEBO = re.compile(r"placebo|vehicle|\bsham\b|saline|no treatment|no intervention|standard of care|usual care|"
                     r"best practice|observation|^\s*(?:untreated\s+)?control(?:\s+(?:group|arm|site|side|area))?\s*$", re.I)
DROP = re.compile(r"""\b\d+([.,]\d+)?\s*(%|mg/kg|mg/m2|mg|mcg|µg|ug|g|ml|iu|j/cm2|j/cm²|nm)(?![a-z])|
    \b(topical|oral|cream|gel|ointment|solution|lotion|patch|spray|tablets?|capsules?|injection|injectable|
    intravenous|i\.v\.|iv|subcutaneous|daily|twice|once|weekly|q\dw|dose|doses|low|high|arm|group|regimen|pill|
    administration|
    therapy|treatment|drug|formulation|application|applied)\b""", re.I | re.X)

DRUG_TYPES = {"DRUG", "BIOLOGICAL", "COMBINATION_PRODUCT", "DIETARY_SUPPLEMENT", "GENETIC"}


def _compile(table):
    return [(name, re.compile("|".join(r"(?<![a-z0-9])" + re.escape(p) for p in pats), re.I))
            for name, pats in table.items()]


_SYN, _OTH = _compile(SYNONYMS), _compile(OTHER)
_SPLIT = re.compile(r"\s*(?:\+|/|\bplus\b|\band\b|&|;|\bfollowed by\b|\bcombined with\b|\bwith\b)\s*", re.I)


def _clean(part: str) -> str:
    s = re.sub(r"\(.*?\)", " ", part)
    s = DROP.sub(" ", s)
    s = re.sub(r"[^A-Za-z0-9\- ]+", " ", s)
    s = re.sub(r"\s+", " ", s).strip(" -").lower()
    return s


def normalise(name: str, itype: str | None = None, description: str | None = None) -> tuple[list[str], list[str]]:
    """Return (agents, other_interventions) found in one intervention entry."""
    text = f"{name or ''}"
    agents, other = [], []
    if PLACEBO.search(text):   # "Placebo for cemiplimab" is a placebo, not cemiplimab
        return ["placebo / vehicle / control"], []
    found = [n for n, rx in _SYN if rx.search(text)]
    if found:
        # "photodynamic therapy (unspecified)" only when no photosensitiser was named
        if len(found) > 1 and "photodynamic therapy (unspecified)" in found:
            found.remove("photodynamic therapy (unspecified)")
        if "ingenol disoxate (LEO 43204)" in found and "ingenol mebutate" in found:
            found.remove("ingenol mebutate")
        agents += found
    oth = [n for n, rx in _OTH if rx.search(text)]
    if found and oth:   # a named agent wins over generic words like "laser-assisted"
        oth = [o for o in oth if o in ("laser", "daylight / light source", "microneedling", "cryotherapy")]
    other += oth
    if not found and not oth:
        is_drug = (itype or "").upper() in DRUG_TYPES or not itype
        for part in _SPLIT.split(text):
            c = _clean(part)
            if len(c) >= 3 and not c.isdigit():
                (agents if is_drug else other).append(c)
    return list(dict.fromkeys(agents)), list(dict.fromkeys(other))


def trial_agents(interventions: list[dict]) -> tuple[list[str], list[str], list[str]]:
    """-> (agents, other interventions, intervention types) for one trial."""
    agents, other, types = [], [], []
    for i in interventions or []:
        a, o = normalise(i.get("name"), i.get("type"), i.get("description"))
        agents += a
        other += o
        if i.get("type"):
            types.append(i["type"].replace("_", " ").lower())
    return list(dict.fromkeys(agents)), list(dict.fromkeys(other)), sorted(set(types))
