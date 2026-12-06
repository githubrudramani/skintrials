"""Tag records with the Tags schema: LLM when an API key is set, keywords otherwise."""
import os
import re
from functools import lru_cache

from pydantic import ValidationError

from . import config
from .schema import Tags

SYSTEM_PROMPT = """You extract structured tags from dermatology clinical-trial records and paper abstracts
about sun-damaged skin, actinic keratosis (AK) and cutaneous squamous cell carcinoma (cSCC).
Be literal: tag only what the record states. Synonyms to recognise:
- sun_protected: sun-protected, photoprotected, non-sun-exposed, buttock skin controls
- sun_damaged_field: photodamage, actinic damage, solar elastosis, field cancerization, photoaging
- actinic_keratosis: actinic/solar keratosis, Olsen grade I-III
- cscc_in_situ: Bowen's disease, SCC in situ, intraepidermal carcinoma
- cscc_invasive: cutaneous SCC, keratinocyte carcinoma (when SCC is included)
- cscc_advanced: locally advanced, unresectable, recurrent-inoperable or metastatic cSCC
Head-and-neck mucosal SCC is NOT cutaneous SCC. Always answer by calling the record_tags tool."""


# --------------------------------------------------------------------------- keywords
def _pattern(kw: str) -> str:
    esc = re.escape(kw.lower())
    if len(kw) <= 4 and kw.isalnum():
        return rf"\b{esc}\b"
    return rf"\b{esc}" if kw[0].isalnum() else esc


@lru_cache(maxsize=None)
def _compiled(words: tuple[str, ...]) -> re.Pattern:
    return re.compile("|".join(_pattern(w) for w in words))


def _hits(text: str, words) -> bool:
    return bool(_compiled(tuple(words)).search(text))


KEYWORD_VERSION = "kw4"   # bump when the keyword rules change: keyword-tagged records are re-tagged


def _sections(text: str) -> dict:
    """Split the tagging text ("Title: ...\nSummary: ...") into its labelled parts."""
    out, key = {}, "other"
    for line in text.split("\n"):
        m = re.match(r"^(Title|Official title|Conditions|Keywords|Phase|Interventions|Summary|Eligibility|Journal|Abstract):\s?(.*)", line)
        if m:
            key = m.group(1).lower()
            out[key] = m.group(2)
        else:
            out[key] = out.get(key, "") + "\n" + line
    return out


_SKIN = re.compile(r"\b(skin|cutaneous|dermal|keratinocyte|sun|actinic)\b")
_SCC = re.compile(r"squamous[ -]cell carcinoma|\bscc\b")


def _fix_stages(tissues: list, core: str, about: str) -> list:
    """Context rules on top of plain keywords:
    - 'squamous cell carcinoma' counts as cutaneous only when the title/conditions also say skin/cutaneous;
    - 'metastatic' / 'locally advanced' count as advanced cSCC only for studies that are about cSCC,
      not for basket trials of any solid tumour."""
    out = list(tissues)
    if "cscc_invasive" not in out and _SCC.search(core) and _SKIN.search(core):
        out.append("cscc_invasive")
    if "cscc_advanced" in out and "cscc_invasive" not in out:
        if not (_hits(about, config.TISSUE_KEYWORDS["cscc_invasive"]) or (_SCC.search(about) and _SKIN.search(about))):
            out.remove("cscc_advanced")
    order = list(config.TISSUE_KEYWORDS)
    return sorted(set(out), key=lambda k: order.index(k) if k in order else 99)


def keyword_tags(text: str) -> Tags:
    """Keyword tags. Stages, drugs and setting come from what the study is about (title, conditions,
    keywords, interventions, summary), never from eligibility criteria, which list exclusions such as
    'history of cSCC'. Immunosuppressed populations are read from the inclusion criteria only."""
    sec = _sections(text)
    core = " ".join(sec.get(k, "") for k in ("title", "official title", "conditions", "keywords")).lower()
    about = " ".join([core, sec.get("interventions", ""), sec.get("summary", ""), sec.get("abstract", "")]).lower()
    elig = sec.get("eligibility", "")
    inclusion = re.split(r"exclusion criteria", elig, flags=re.I)[0].lower()
    t = about
    tissues = [k for k, words in config.TISSUE_KEYWORDS.items() if _hits(core, words)]
    if not tissues:   # nothing in the title/conditions: fall back to the summary or abstract
        tissues = [k for k, words in config.TISSUE_KEYWORDS.items() if _hits(about, words)]
    tissues = _fix_stages(tissues, core, about)
    classes = [k for k, words in config.INTERVENTION_CLASSES.items()
               if _hits(" ".join([core, sec.get("interventions", "")]).lower(), words)]
    if not classes:
        classes = [k for k, words in config.INTERVENTION_CLASSES.items() if _hits(about, words)]
    drugs = sorted({d for d in config.DRUG_NAMES if _hits(" ".join([core, sec.get("interventions", "")]).lower(), [d])})

    if "cscc_advanced" in tissues and "cscc_invasive" not in tissues:
        tissues.append("cscc_invasive")
    if "neoadjuvant" in t:
        setting = "neoadjuvant"
    elif "adjuvant" in t:
        setting = "adjuvant"
    elif not classes and _hits(t, ["biomarker", "biops", "gene expression", "diagnos", "imaging",
                                   "transcriptom", "sequencing"]):
        setting = "diagnostic_or_biomarker"
    elif not classes and _hits(t, ["observational", "registry", "cohort"]):
        setting = "observational"
    elif "cscc_advanced" in tissues:
        setting = "advanced_disease_treatment"
    elif _hits(t, ["prevent", "chemoprevent", "prophyla"]):
        setting = "prevention"
    elif "sun_damaged_field" in tissues or _hits(t, ["field"]):
        setting = "field_treatment"
    elif classes:
        setting = "lesion_treatment"
    else:
        setting = "other"

    return Tags(
        tissue_states=tissues,
        intervention_classes=classes or ["none_observational"],
        drugs=drugs,
        setting=setting,
        immunosuppressed_population=_hits(" ".join([core, sec.get("summary", ""), inclusion]).lower(), config.IMMUNOSUPPRESSED_KEYWORDS),
        compares_sun_protected_vs_damaged="sun_protected" in tissues and (
            "sun_damaged_field" in tissues or "actinic_keratosis" in tissues),
        one_line_summary=(sec.get("title") or text.split("\n", 1)[0])[:200],
    )


# --------------------------------------------------------------------------- LLM
_client = None


def llm_available() -> bool:
    return bool(os.environ.get("ANTHROPIC_API_KEY"))


def _anthropic():
    global _client
    if _client is None:
        import anthropic
        _client = anthropic.Anthropic()
    return _client


TOOL = {
    "name": "record_tags",
    "description": "Record the structured tags for this record.",
    "input_schema": Tags.model_json_schema(),
}


def llm_tags(text: str, model: str | None = None, client=None) -> Tags:
    client = client or _anthropic()
    messages = [{"role": "user", "content": f"Tag this record:\n\n{text}"}]
    last_error = None
    for _ in range(2):  # one retry with the validation error fed back
        resp = client.messages.create(
            model=model or config.ANTHROPIC_MODEL,
            max_tokens=800,
            system=SYSTEM_PROMPT,
            tools=[TOOL],
            tool_choice={"type": "tool", "name": "record_tags"},
            messages=messages,
        )
        block = next(b for b in resp.content if b.type == "tool_use")
        try:
            return Tags.model_validate(block.input)
        except ValidationError as e:
            last_error = e
            messages += [
                {"role": "assistant", "content": resp.content},
                {"role": "user", "content": [{
                    "type": "tool_result", "tool_use_id": block.id, "is_error": True,
                    "content": f"Invalid tags, fix and call record_tags again: {e}"}]},
            ]
    raise last_error


def tag(text: str, use_llm: bool | None = None) -> tuple[Tags, str]:
    """Return (tags, tagger_name). Falls back to keywords if the LLM call fails."""
    if use_llm is None:
        use_llm = llm_available()
    if use_llm:
        try:
            return llm_tags(text), f"llm:{config.ANTHROPIC_MODEL}"
        except Exception as e:  # network, quota, validation: keep the pipeline moving
            print(f"  LLM tagging failed ({type(e).__name__}: {e}); using keywords")
    return keyword_tags(text), "keywords"


def apply_trial_overrides(conn, path=None) -> int:
    """trial_labels.csv: hand corrections of trial stage tags (id, tissue_states, note). Re-applied every run."""
    import csv
    import json
    from pathlib import Path
    from .schema import TissueState
    path = Path(path or config.TRIAL_LABELS_FILE)
    if not path.exists():
        return 0
    allowed = set(TissueState.__args__)
    n = 0
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            states = [x.strip() for x in (r.get("tissue_states") or "").split(";") if x.strip()]
            if not states:      # the row only corrects other columns (imm_types, features)
                continue
            bad = [x for x in states if x not in allowed]
            if bad:
                raise ValueError(f"trial_labels.csv: unknown stage {bad} for {r['id']}; allowed {sorted(allowed)}")
            n += conn.execute("UPDATE tags SET tissue_states=?, tagger=tagger || CASE WHEN tagger LIKE '%+manual' "
                              "THEN '' ELSE '+manual' END WHERE entity_type='trial' AND entity_id=?",
                              (json.dumps(states), r["id"].strip().upper() if r["id"].strip().upper().startswith("NCT")
                               else r["id"].strip())).rowcount
    conn.commit()
    return n
