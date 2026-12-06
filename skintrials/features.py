"""Clinical subgroups and high-risk features of a trial, read from its registry text.

Only what a study is about counts: title, official title, conditions, keywords, summary and the
INCLUSION criteria. Exclusion criteria are ignored ("Exclusion: organ transplant recipients" does not
make a trial a transplant trial). These are keyword rules, so they are a first pass: correct any trial
in trial_labels.csv (columns imm_types / features) and the correction wins.
"""
import re

# immunosuppressed populations
IMM_TYPES = {
    "Organ transplant": r"(organ|kidney|renal|heart|cardiac|lung|liver|solid[- ]organ)[- ]transplant|"
                        r"transplant(ed)? (recipient|patient)s?|\bs?otrs?\b",
    "Blood cancer (CLL, lymphoma)": r"chronic lymphocytic leuk|\bcll\b|lymphoma|haematologic(al)? malig|"
                                    r"hematologic(al)? malig|leuka?emia",
    "HIV": r"\bhiv\b|human immunodeficiency virus|\baids\b",
    "Immunosuppressive drugs": r"immunosuppressive (therapy|treatment|medication|drug|agent)s?|"
                               r"(on|receiving|taking) (chronic )?immunosuppress|iatrogenic(ally)? immunosuppress",
}
IMM_ANY = r"immunosuppress|immunocompromis|immune[- ]?compromis|immunodeficien"

# high-risk / clinical-setting features (mostly cSCC)
FEATURES = {
    "Perineural invasion": r"perineural|\bpni\b|nerve invasion",
    "Head and neck site": r"head and neck|head & neck|\bh&n\b|\bface\b|facial|scalp|\bear\b|\blip\b|eyelid",
    "High-risk primary": r"high[- ]risk (c?scc|cutaneous|squamous|primary|tumou?r|disease)|"
                         r"(≥|>=|greater than|at least|>)\s*2\s*cm|\bt[234]\b|poorly differentiated|"
                         r"brigham and women|bwh stage|ajcc stage (ii|iii|iv)",
    "Unresectable / locally advanced": r"unresectable|not amenable to (curative )?surgery|inoperable|"
                                       r"locally advanced|\blacscc\b",
    "Metastatic": r"metastatic|\bmcscc\b|distant metasta|nodal metasta|lymph node metasta",
    "Recurrent": r"recurrent (c?scc|cutaneous|squamous|skin cancer|disease|tumou?r|or metastatic)|relapsed",
    "Adjuvant (after surgery)": r"\badjuvant\b|post[- ]?operative|after (surgical )?resection",
    "Neoadjuvant (before surgery)": r"neo[- ]?adjuvant|pre[- ]?operative|before surgery",
    "Prior radiotherapy": r"(prior|previous|after|following) (radiation|radiotherapy)|radiation[- ]refractory|"
                          r"previously irradiated",
    "After anti-PD-1": r"(progress(ed|ion)?|fail(ed|ure)|refractory|resistant|relapsed) (on|after|to|following) "
                       r"(prior )?(anti[- ]?pd-?(l)?1|pd-?(l)?1|immune checkpoint|checkpoint inhibitor|cemiplimab|"
                       r"pembrolizumab|nivolumab|immunotherapy)|(anti[- ]?pd-?(l)?1|pd-?(l)?1)[- ](refractory|resistant)",
}
KA = r"keratoacanthoma"

_IMM = {k: re.compile(v, re.I) for k, v in IMM_TYPES.items()}
_IMM_ANY = re.compile(IMM_ANY, re.I)
_FEAT = {k: re.compile(v, re.I) for k, v in FEATURES.items()}
_KA = re.compile(KA, re.I)


def study_text(title, official_title, conditions, keywords, summary, eligibility) -> str:
    """The parts of a record that say what the study is about (inclusion criteria only)."""
    inclusion = re.split(r"exclusion criteria", eligibility or "", flags=re.I)[0]
    return " \n ".join(str(x or "") for x in (title, official_title, " ; ".join(conditions or []),
                                               " ; ".join(keywords or []), summary, inclusion))


def classify(text: str, immunosuppressed_tag: bool = False) -> dict:
    imm = [k for k, rx in _IMM.items() if rx.search(text)]
    if not imm and (immunosuppressed_tag or _IMM_ANY.search(text)):
        imm = ["Immunosuppressed (type not stated)"]
    return {"imm": imm, "features": [k for k, rx in _FEAT.items() if rx.search(text)],
            "ka": bool(_KA.search(text))}
