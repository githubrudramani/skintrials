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


def keyword_tags(text: str) -> Tags:
    t = text.lower()
    tissues = [k for k, words in config.TISSUE_KEYWORDS.items() if _hits(t, words)]
    classes = [k for k, words in config.INTERVENTION_CLASSES.items() if _hits(t, words)]
    drugs = sorted({d for d in config.DRUG_NAMES if _hits(t, [d])})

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
        immunosuppressed_population=_hits(t, config.IMMUNOSUPPRESSED_KEYWORDS),
        compares_sun_protected_vs_damaged="sun_protected" in tissues and (
            "sun_damaged_field" in tissues or "actinic_keratosis" in tissues),
        one_line_summary=text.split("\n", 1)[0].removeprefix("Title: ")[:200],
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
