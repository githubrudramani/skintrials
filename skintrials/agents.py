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
    "ipilimumab": ["ipilimumab", "ipilumimab", "yervoy"],
    "anti-PD-1 (unspecified)": ["anti-pd-1", "anti pd-1", "anti-pd1", "pd-1 inhibitor", "checkpoint blockade",
                                "checkpoint inhibitor", "immune checkpoint"],
    "relatlimab": ["relatlimab"],
    "cetuximab": ["cetuximab", "erbitux"],
    "panitumumab": ["panitumumab", "vectibix"],
    "gefitinib": ["gefitinib", "iressa"],
    "erlotinib": ["erlotinib", "tarceva"],
    "vusolimogene oderparepvec (RP1)": ["vusolimogene", "rp1"],
    "talimogene laherparepvec": ["talimogene", "t-vec", "imlygic"],
    "fluorouracil": ["fluorouracil", "5-fluorouracil", "5-fluoruracil", "fluoruracil", "5fluorouracil", "5-fu", "5fu", "efudex", "carac", "fluoroplex", "tolak"],
    "calcipotriol": ["calcipotriol", "calcipotriene", "dovonex"],
    "imiquimod": ["imiquimod", "aldara", "zyclara"],
    "diclofenac": ["diclofenac", "solaraze"],
    "tirbanibulin": ["tirbanibulin", "klisyri", "kx2-391", "kx-01"],
    "ingenol mebutate": ["ingenol", "inggenol", "picato", "pep005"],
    "ingenol disoxate (LEO 43204)": ["ingenol disoxate", "leo 43204", "leo43204"],
    "methyl aminolevulinate (MAL)": ["methyl aminolevulinate", "methyl-aminolevulinate", "methylaminolevulinate",
                                     "methyl aminolaevulinate", "methylaminolaevulinate", "methyl 5-aminolevulinate",
                                     "methyl-5-aminolevulinate", "methyl 5-aminolaevulinate", "metvix", "metvixia",
                                     "mal-pdt", "luxerm", "mal"],
    "hexyl aminolevulinate": ["hexyl aminolevulinate", "hexaminolevulinate", "hexylaminolevulinate",
                              "hexyl aminolaevulinate", "hexylaminolaevulinate"],
    "aminolevulinic acid (ALA)": ["aminolevulinate", "aminolevulinic", "aminolaevulinic", "5-ala", "ala-pdt", "levulan", "ameluz",
                                  "bf-200", "alacare", "5-aminolevulinic", "ala"],
    "tretinoin": ["tretinoin", "all-trans retinoic"],
    "acitretin": ["acitretin", "soriatane"],
    "isotretinoin": ["isotretinoin"],
    "tazarotene": ["tazarotene", "tazorac"],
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
    "difluoromethylornithine (DFMO)": ["eflornithine", "difluoromethylornithine", "dfmo", "vaniqa"],
    "polypodium leucotomos": ["polypodium", "heliocare", "fernblock"],
    "sunscreen": ["sunscreen", "sun screen", "spf", "sun protection factor", "photoprotect", "zinc oxide",
                  "avobenzone", "mexoryl", "uv filter"],
    "vitamin C": ["vitamin c", "ascorbic acid", "ce ferulic", "l-ascorbic"],
    "green tea extract": ["green tea", "egcg", "polyphenon", "sinecatechins", "veregen"],
    "pomegranate extract": ["pomegranate", "pomanox"],
    "nigella sativa": ["nigella sativa"],
    "poly-ICLC": ["poly-iclc", "poly iclc", "hiltonol"],
    "interleukin-2": ["interleukin-2", "il-2", "aldesleukin", "proleukin"],
    "interleukin-15": ["interleukin-15", "il-15"],
    "botulinum toxin": ["botulinum", "botulism toxin", "botox", "dysport", "xeomin"],
    "indocyanine green": ["indocyanine", "icg"],
    "lidocaine-prilocaine (EMLA)": ["lidocaine-prilocaine", "emla", "eutectic mixture"],
    "rimegepant": ["rimegepant", "nurtec"],
    "spesolimab": ["spesolimab"],
    "dupilumab": ["dupilumab", "dupixent"],
    "tacrolimus": ["tacrolimus", "protopic"],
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
    "chemical peel": ["chemical peel", "trichloroacetic", "tca", "peel"],
    "daylight / light source": ["daylight", "blue light", "red light", "light-emitting", "led ", "illumination",
                                "blu-u", "bluu", "intense pulsed light", "ipl"],
    "skin care / emollient": ["moisturizer", "moisturiser", "cleanser", "vaseline", "petrolatum", "emollient"],
    "assessment / sampling (non-therapeutic)": ["biospecimen", "microarray", "genomic hybridization", "proteomic",
                                                 "blotting", "polymerase chain", "immunohistochem", "swab", "samples",
                                                 "biobank", "genotyping", "blood draw", "telomere", "sequencing", "tomography", "questionnaire", "assessment", "biomarker",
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


def _pat(p: str) -> str:
    """Patterns match at a word start; short ones ("mal", "ala", "led", "cryo") must also end at a word
    end, so "malignant", "alanine" or "cryoglobulin" don't count."""
    p = p.strip()
    tail = r"(?![a-z0-9])" if len(p) <= 4 and p.replace("-", "").isalnum() else ""
    return r"(?<![a-z0-9])" + re.escape(p) + tail


def _compile(table):
    return [(name, re.compile("|".join(_pat(p) for p in pats), re.I)) for name, pats in table.items()]


_SYN, _OTH = _compile(SYNONYMS), _compile(OTHER)
_PS_ESTERS = {"methyl aminolevulinate (MAL)", "hexyl aminolevulinate"}
_SPLIT = re.compile(r"\s*(?:\+|/|\bplus\b|\band\b|&|;|\bfollowed by\b|\bcombined with\b|\bin combination with\b)\s*", re.I)


# EU product wording (CTIS): pharmaceutical forms that follow the product name
_PHARMFORM = re.compile(r"\b(concentrate|powder|film-coated|coated|prolonged-release|gastro-resistant|dispersion|"
                        r"emulsion|vial|pre-?filled|syringe|pen|for (solution|suspension|injection|infusion)|"
                        r"solution for (injection|infusion)|for infusion|for injection|cutaneous|"
                        r"medicated plaster)\b", re.I)
# words that are not an agent on their own ("Experimental", "Combination", "SOC")
JUNK = {"investigational", "control", "combination", "experimental", "active comparator", "systemic", "cutaneous",
        "procedure", "cell", "aqueous", "soc", "adjuvant definitive", "standard conservative", "immunotherapy",
        "chemotheraphy", "chemotherapy", "reduced intensity of io", "comparator", "active", "study", "intervention",
        "wound healing", "wound care", "test product", "investigational product", "study drug", "verum"}
# salt forms, schedules and packaging after a drug name: "imatinib mesylate", "KM-001 12 weeks", "QRX003 - BID"
_TAIL = re.compile(r"\s+(?:hydrochloride|hcl|dimaleate|maleate|sulfate|sulphate|mesylate|ditartrate|tartrate|"
                   r"sodium|citrate|acetate)\b|\b\d+\s*weeks?\b|\b(?:o d|b i d|bid|qd|qam|tid|prefilled syringe|"
                   r"suspension|for infusion|extended release|intratumoral|dermal)\b|\s-\s*for\b.*$", re.I)


def _clean(part: str) -> str:
    s = re.sub(r"\(.*?\)", " ", part)
    s = DROP.sub(" ", s)
    s = re.sub(r"(?<=\d)\.(?=\d)", "\x00", s)          # keep decimal points ("IFx-Hu2.0")
    s = re.sub(r"[^A-Za-z0-9\- \x00]+", " ", s).replace("\x00", ".")
    s = re.sub(r"\s+", " ", s)
    s = _TAIL.sub(" ", s)
    s = re.sub(r"\s+", " ", s).strip(" -").lower()
    s = re.sub(r"^(for|of|with|ml)\s+|\s+(for|of|with|ml|containing|in base|based)$", "", s).strip()
    return s


def normalise(name: str, itype: str | None = None, description: str | None = None) -> tuple[list[str], list[str]]:
    """Return (agents, other_interventions) found in one intervention entry. Each part of a
    combined name ("Calcipotriene + XYZ-123") is resolved on its own, so unknown partners are kept."""
    text = f"{name or ''}"
    is_drug = (itype or "").upper() in DRUG_TYPES or not itype
    agents, other = [], []
    # "10 mg/ml concentrate for solution for infusion": a strength, not a combination
    text = re.sub(r"\d+([.,]\d+)?\s*(mg|g|µg|ug|mcg|iu|mbq|%)\s*/\s*(ml|g|kg|m2|m²|dose|vial)\b", " ", text, flags=re.I)
    text = _PHARMFORM.sub(" ", text)
    parts = [x for x in (_SPLIT.split(text) or [text]) if x.strip()]
    # "Placebo for cemiplimab" is a placebo; "Cemiplimab plus standard of care" is cemiplimab
    real = [x for x in parts if not PLACEBO.search(x)]
    if not real:
        return (["placebo / vehicle / control"], []) if parts else ([], [])
    for part in real:
        found = [n for n, rx in _SYN if rx.search(part)]
        if "aminolevulinic acid (ALA)" in found and _PS_ESTERS & set(found):   # "methyl aminolevulinate" is MAL, not ALA
            found.remove("aminolevulinic acid (ALA)")
        oth = [n for n, rx in _OTH if rx.search(part)]
        if found:
            agents += found
            other += [o for o in oth if o in ("laser", "daylight / light source", "microneedling", "cryotherapy")]
        elif oth:
            other += oth
        else:
            c = _clean(part)
            if len(c) >= 3 and not c.isdigit() and c not in JUNK:
                (agents if is_drug else other).append(c)
    agents = list(dict.fromkeys(agents))
    if agents == ["photodynamic therapy (unspecified)"] and description:
        agents = _ps_from(description) or agents
    named_ps = {"aminolevulinic acid (ALA)", "methyl aminolevulinate (MAL)", "hexyl aminolevulinate"}
    if "photodynamic therapy (unspecified)" in agents and (named_ps & set(agents) or len(agents) > 1):
        agents.remove("photodynamic therapy (unspecified)")
    if "ingenol disoxate (LEO 43204)" in agents and "ingenol mebutate" in agents:
        agents.remove("ingenol mebutate")
    return agents, list(dict.fromkeys(other))


_PS = {"aminolevulinic acid (ALA)", "methyl aminolevulinate (MAL)", "hexyl aminolevulinate"}


def _ps_from(text: str) -> list[str]:
    """Photosensitisers named in free text (intervention description, title, summary)."""
    found = [n for n, rx in _SYN if n in _PS and rx.search(text or "")]
    if "aminolevulinic acid (ALA)" in found and _PS_ESTERS & set(found):
        found.remove("aminolevulinic acid (ALA)")
    return found


def _tidy(agents: list[str]) -> list[str]:
    """PDT is how ALA/MAL are given: when a photosensitiser is named, drop 'photodynamic therapy (unspecified)'."""
    if "photodynamic therapy (unspecified)" in agents and _PS & set(agents):
        agents = [a for a in agents if a != "photodynamic therapy (unspecified)"]
    return agents


def trial_agents(interventions: list[dict], context: str = "") -> tuple[list[str], list[str], list[str]]:
    """-> (agents, other interventions, intervention types) for one trial. `context` (title and summary)
    is used only to name the photosensitiser when an intervention just says 'photodynamic therapy'."""
    agents, other, types = [], [], []
    for i in interventions or []:
        a, o = normalise(i.get("name"), i.get("type"), i.get("description"))
        agents += a
        other += o
        if i.get("type"):
            types.append(i["type"].replace("_", " ").lower())
    agents = list(dict.fromkeys(agents))
    # interventions with no named agent ("Test product", none listed in an observational study): take the
    # agents the title names ("Real World Study on the Use of Cemiplimab", "Veregen 10% Ointment for AK")
    if not [a for a in agents if not a.startswith("placebo")]:
        title = context.split(" \n ")[0] if " \n " in context else context[:300]
        agents += [n for n, rx in _SYN if rx.search(title) and n != "photodynamic therapy (unspecified)"]
    if "photodynamic therapy (unspecified)" in agents and not _PS & set(agents):
        text = " ".join([context] + [f"{i.get('name') or ''} {i.get('description') or ''}" for i in interventions or []])
        ps = _ps_from(text)
        if ps:
            agents = [a for a in agents if a != "photodynamic therapy (unspecified)"] + [p for p in ps if p not in agents]
    return _tidy(agents), list(dict.fromkeys(other)), sorted(set(types))


def arm_combinations(study: dict) -> list[list[str]]:
    """Agents given together in the same arm (>= 2 real agents; placebo/vehicle ignored).

    Uses armsInterventionsModule.armGroups[].interventionNames ("Drug: Cemiplimab"), so a trial
    comparing A with B is not counted as the combination A + B.
    """
    arms = (study.get("protocolSection", {}).get("armsInterventionsModule", {}) or {}).get("armGroups", []) or []
    combos = []
    for arm in arms:
        agents = []
        for entry in arm.get("interventionNames", []) or []:
            itype, _, name = entry.partition(": ")
            if not name:
                itype, name = None, entry
            a, _ = normalise(name, itype.upper().replace(" ", "_") if itype else None)
            agents += [x for x in a if not x.startswith("placebo")]
        agents = sorted(set(_tidy(agents)))
        if len(agents) >= 2 and agents not in combos:
            combos.append(agents)
    return combos
