"""Clinical subgroups and high-risk features of a trial, read from its registry text.

Immunosuppressed groups are read only from what the study is about (title, official title, conditions,
keywords, summary): eligibility lines such as "patients with HIV on therapy are eligible" allow a group,
they don't make it the study population. Features and setting (perineural invasion, after anti-PD-1 ...)
also use the INCLUSION criteria, where they are requirements. Exclusion criteria are never used. These are keyword rules, so they are a first pass: correct any trial
in trial_labels.csv (columns imm_types / features) and the correction wins.
"""
import re

# immunosuppressed populations
IMM_TYPES = {
    "Organ transplant": r"(organ|kidney|renal|heart|cardiac|lung|liver|solid[- ]organ)[- ]transplant|"
                        r"transplant(ed)? (recipient|patient)s?|\bs?otrs?\b",
    # CLL and other haematologic malignancies as the population (basket trials of "solid tumours or
    # lymphoma" are not about immunosuppressed skin-cancer patients, so plain "lymphoma" doesn't count)
    "Blood cancer (CLL, lymphoma)": r"chronic lymphocytic leuk|\bcll\b|haematologic(al)? (malig|cancer)|"
                                    r"hematologic(al)? (malig|cancer)|blood cancer",
    "HIV": r"\bhiv\b|human immunodeficiency virus|\baids\b",
    "Immunosuppressive drugs": r"immunosuppressive (therapy|treatment|medication|drug|agent)s?|"
                               r"(on|receiving|taking) (chronic )?immunosuppress|iatrogenic(ally)? immunosuppress",
}
IMM_ANY = r"immunosuppressed|immunocompromis|immune[- ]?compromis|immunodeficien"

# high-risk / clinical-setting features (mostly cSCC)
_TX = (r"(radiotherapy|radiation|chemo\w*|immunotherapy|systemic|therapy|treatment|cemiplimab|pembrolizumab|"
       r"nivolumab|cetuximab|cosibelimab|anti-?pd-?1)")
FEATURES = {
    "Perineural invasion": r"perineural|\bpni\b|nerve invasion",
    "Face, scalp or head and neck": r"head and neck|head & neck|\bh&n\b|(?<!to[- ])\bface\b(?![- ]to\b)|facial|scalp|"
                                    r"\bear\b|\blip\b|eyelid",
    "High-risk primary": r"high[- ]risk (c?scc|cutaneous|squamous|primary|tumou?r|disease)|"
                         r"(≥|>=|greater than|at least|>)\s*2\s*cm|\bt[234]\b|poorly differentiated|"
                         r"brigham and women|bwh stage|ajcc stage (ii|iii|iv)",
    "Unresectable / locally advanced": r"unresectable|not amenable to (curative )?surgery|inoperable|"
                                       r"locally advanced|\blacscc\b",
    "Metastatic": r"metastatic|\bmcscc\b|distant metasta|nodal metasta|lymph node metasta",
    "Recurrent": r"recurrent (c?scc|cutaneous|squamous|skin cancer|disease|tumou?r|or metastatic)|relapsed",
    # "postoperative course" or "preoperative anxiety" is not adjuvant / neoadjuvant treatment
    "Adjuvant (after surgery)": r"\badjuvant\b|post[- ]?operative " + _TX + r"|after (surgical )?resection",
    "Neoadjuvant (before surgery)": r"neo[- ]?adjuvant|pre[- ]?operative " + _TX + r"|before surgery",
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


def study_text(title, official_title, conditions, keywords, summary, eligibility) -> tuple[str, str]:
    """-> (what the study is about, its inclusion criteria)."""
    inclusion = re.split(r"exclusion criteria", eligibility or "", flags=re.I)[0]
    about = " \n ".join(str(x or "") for x in (title, official_title, " ; ".join(conditions or []),
                                                " ; ".join(keywords or []), summary))
    return about, inclusion


# a feature named only in a negated phrase ("no distant metastatic disease", "non-metastatic", "without prior
# radiotherapy") does not count; the negation must be in the same clause, shortly before the match
_NEG = re.compile(r"(\b(no|not|without|exclud\w*|absence of|free of|neither|nor)\b|\bnon-?)[^.;:\n]{0,50}$", re.I)


def _affirmed(rx, text: str) -> bool:
    for m in rx.finditer(text):
        before = re.split(r"[.;:\n]", text[max(0, m.start() - 60):m.start()])[-1]
        if not _NEG.search(before):
            return True
    return False


def classify(text, immunosuppressed_tag: bool = False) -> dict:
    about, inclusion = text if isinstance(text, tuple) else (text, "")
    imm = [k for k, rx in _IMM.items() if rx.search(about)]
    if not imm and _IMM_ANY.search(about):
        imm = ["Immunosuppressed (type not stated)"]
    both = about + " \n " + inclusion
    return {"imm": imm, "features": [k for k, rx in _FEAT.items() if _affirmed(rx, both)],
            "ka": bool(_KA.search(about))}


# --------------------------------------------------------------------------- posted results
def _num(x):
    try:
        f = float(x)
        return f"{f:.3g}" if abs(f) < 1e4 else f"{f:,.0f}"
    except (TypeError, ValueError):
        return str(x or "").strip()


def primary_results(raw: dict, max_outcomes: int = 3) -> list[dict]:
    """Primary outcome results per arm from a ClinicalTrials.gov record (resultsSection), compactly:
    [{"title", "time", "unit", "param", "groups": [{"arm", "n", "value"}], "p"}]."""
    rs = (raw or {}).get("resultsSection") or {}
    out = []
    for om in (rs.get("outcomeMeasuresModule") or {}).get("outcomeMeasures") or []:
        if om.get("type") != "PRIMARY":
            continue
        groups = {g.get("id"): (g.get("title") or "")[:70] for g in om.get("groups") or []}
        denom = {}
        for d in om.get("denoms") or []:
            for c in d.get("counts") or []:
                denom.setdefault(c.get("groupId"), c.get("value"))
        vals: dict = {}
        for cl in om.get("classes") or []:
            for cat in cl.get("categories") or []:
                label = " · ".join(x for x in ((cl.get("title") or ""), (cat.get("title") or "")) if x)[:40]
                for m in cat.get("measurements") or []:
                    v = _num(m.get("value"))
                    if m.get("spread") not in (None, ""):
                        v += f" ± {_num(m.get('spread'))}" if om.get("dispersionType", "").startswith("STANDARD") \
                            else f" ({_num(m.get('spread'))})"
                    elif m.get("lowerLimit") not in (None, "") and m.get("upperLimit") not in (None, ""):
                        v += f" ({_num(m.get('lowerLimit'))}–{_num(m.get('upperLimit'))})"
                    vals.setdefault(m.get("groupId"), []).append(f"{label}: {v}" if label else v)
        if not vals:
            continue
        p = None
        for a in om.get("analyses") or []:
            if a.get("pValue"):
                p = str(a["pValue"])[:20]
                break
        out.append({"title": (om.get("title") or "")[:180], "time": (om.get("timeFrame") or "")[:100],
                    "unit": (om.get("unitOfMeasure") or "")[:60], "param": (om.get("paramType") or "").replace("_", " ").lower(),
                    "groups": [{"arm": groups.get(g, g), "n": denom.get(g), "value": "; ".join(v[:3])}
                               for g, v in vals.items()][:8],
                    "p": p})
        if len(out) >= max_outcomes:
            break
    return out
