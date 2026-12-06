"""GEO datasets with sample-level labels: which tissue states, from which patients.

For each GEO series (GSE) on the topic it:
  1. pulls every sample's metadata (title, source, characteristics),
  2. labels each sample with a tissue state and a patient/donor id
     (rules first; Claude for series the rules can't resolve, if a key is set),
  3. computes pairing: per patient, which states were sampled -> matched sets.
"""
import hashlib
import json
import re
from collections import defaultdict
from typing import Literal

from pydantic import BaseModel, Field

from . import config, db
from .net import get

ACC_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

SampleState = Literal[
    "sun_protected",       # buttock, inner arm, non-sun-exposed skin
    "sun_exposed",         # chronically sun-exposed / photodamaged normal-looking skin
    "perilesional",        # normal-looking skin adjacent to a lesion (usually sun-exposed)
    "normal_unspecified",  # "normal"/"healthy"/"control" skin, exposure not stated
    "actinic_keratosis",
    "cscc_in_situ",
    "keratoacanthoma",     # KA: well-differentiated, often regressing squamous tumour; kept apart from cSCC
    "cscc_invasive",
    "cscc_metastatic",
    "model_system",        # cell lines, organoids, xenografts, cultured cells, non-human
    "other_condition",     # BCC, melanoma, psoriasis, wounds ... (not part of the SP->cSCC axis)
    "unknown",
]
TISSUE_STATES = list(SampleState.__args__)
PAIRABLE = [s for s in TISSUE_STATES if s not in ("model_system", "other_condition", "unknown")]

# --------------------------------------------------------------------------- search + fetch


def search_series(mindate: str | None = None) -> list[str]:
    """GEO uids of human series matching the topic (optionally published since mindate YYYY/MM/DD)."""
    from .pubmed import _base_params, _interval
    ids, retstart = [], 0
    while True:
        params = {**_base_params(), "db": "gds", "term": config.GEO_QUERY, "retmode": "json",
                  "retmax": 500, "retstart": retstart}
        if mindate:
            params.update(datetype="pdat", mindate=mindate, maxdate="3000")
        res = get(f"{config.EUTILS_URL}/esearch.fcgi", params, _interval()).json()["esearchresult"]
        batch = res.get("idlist", [])
        ids += batch
        retstart += len(batch)
        if not batch or retstart >= int(res.get("count", 0)):
            return ids


def summaries(uids: list[str]) -> list[dict]:
    """Series-level metadata from esummary (title, summary, type, sample list, PubMed ids)."""
    from .pubmed import _base_params, _interval
    out = []
    for i in range(0, len(uids), 100):
        params = {**_base_params(), "db": "gds", "id": ",".join(uids[i:i + 100]), "retmode": "json"}
        res = get(f"{config.EUTILS_URL}/esummary.fcgi", params, _interval()).json().get("result", {})
        for uid in res.get("uids", []):
            r = res[uid]
            if r.get("entrytype", "").upper() != "GSE":
                continue
            out.append({
                "gse": r.get("accession"),
                "title": r.get("title"),
                "summary": r.get("summary"),
                "data_type": r.get("gdstype"),
                "platforms": ["GPL" + p for p in str(r.get("gpl", "")).split(";") if p],
                "n_samples": int(r.get("n_samples") or 0),
                "organisms": r.get("taxon"),
                "pub_date": (r.get("pdat") or "").replace("/", "-"),
                "pubmed_ids": [str(p) for p in r.get("pubmedids", [])],
                "bioproject": r.get("bioproject"),
                "ftp": r.get("ftplink"),
            })
    return out


def fetch_samples(gse: str) -> list[dict]:
    """All sample records of a series, from GEO's SOFT text (attributes only, no data)."""
    from .pubmed import _interval
    text = get(ACC_URL, {"acc": gse, "targ": "gsm", "form": "text", "view": "brief"},
               _interval(), timeout=120).text
    return parse_soft_samples(text)


def parse_soft_samples(text: str) -> list[dict]:
    samples, cur = [], None
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip(), "characteristics": {}, "series": []}
            samples.append(cur)
            continue
        if cur is None or not line.startswith("!Sample_") or " = " not in line:
            continue
        key, val = line[8:].split(" = ", 1)
        val = val.strip()
        if key.startswith("characteristics"):
            k, _, v = val.partition(":")
            k, v = (k.strip().lower().replace("_", " "), v.strip()) if v else ("note", val)
            ch = cur["characteristics"]
            ch[k] = f"{ch[k]}; {v}" if k in ch else v
        elif key == "title":
            cur["title"] = val
        elif key.startswith("source_name"):
            cur["source"] = (cur.get("source", "") + " " + val).strip()
        elif key.startswith("organism"):
            cur["organism"] = val
        elif key == "description":
            cur["description"] = (cur.get("description", "") + " " + val).strip()[:500]
        elif key.startswith("molecule"):
            cur["molecule"] = val
        elif key == "library_strategy":
            cur["library_strategy"] = val
        elif key == "platform_id":
            cur["platform"] = val
        elif key == "series_id":
            cur["series"].append(val)
    return samples


# --------------------------------------------------------------------------- rule labelling

STATE_KEYS = ("tissue", "tissue type", "disease state", "disease", "sample type", "histology",
              "lesion", "lesion type", "condition", "diagnosis", "group", "cell type", "sample group",
              "pathology", "skin type", "site", "location", "anatomical site", "exposure", "sun exposure")
PATIENT_KEYS = ("patient", "patient id", "patient number", "donor", "donor id", "subject", "subject id",
                "individual", "individual id", "case", "case id", "pt", "participant", "participant id")

_RULES: list[tuple[str, re.Pattern]] = [
    # order matters: first match wins
    ("model_system", re.compile(r"cell line|(?<!un)cultured|\bculture\b|organoid|xenograft|\bmouse\b|murine|"
                                r"\ba-?431\b|hacat|\bnhek\b|immortali[sz]ed|monolayer|fibroblast|\bh[dfk]fs?\b|"
                                r"\bhffs?\b|melanocyte|\bcal-?27\b|\bhsc-?1\b|\bsiha\b|\bthp-?1\b|"
                                r"macrophage|crispr|lentivir|knockdown|transfect|"
                                r"(?-i:\bsh(?:RNA|CTRL|[A-Z][A-Z0-9_]+)|\bsi(?:RNA|NC|[A-Z][A-Z0-9_]+))", re.I)),
    # cutaneous SCC of the head and neck is cSCC, before "head and neck" below sends it to other_condition
    ("cscc_invasive", re.compile(r"cutaneous (?:scc|squamous cell carcinoma) of the head and neck|\bcscchn\b|"
                                 r"head and neck cutaneous", re.I)),
    # squamous carcinoma of other organs is not cutaneous SCC
    # (organ names only as a whole tissue value, so "kidney transplant recipient" skin is not caught)
    ("other_condition", re.compile(r"cervi[cx]|cervical|\boral\b|tongue|o?esophag|head and neck|\bhnscc\b|"
                                   r"lar[yn]n?x|pharyn|tonsil|vulv|\banal\b|paracancer|\bt cells?\b|\bblood\b|\bpbmc|"
                                   r"epidermolysis|\brdeb\b|lentigo|\btscc\b|\bescc\b|adenocarcinoma|\badc\b|"
                                   r"gliom|glioblastoma|sarcoma|lymphoma|leuka?emia|\bbowel\b|intestin|\bempd\b|paget|\ba?mm (?:peri-?)?tumou?r|"
                                   r"(?:^|\| )(?:lung|liver|kidney|colon|breast|prostate|bladder|stomach|pancreas)"
                                   r"(?: tissue)?(?= \||$)", re.I)),
    ("other_condition", re.compile(r"basal cell|(?<![A-Za-z])BCC(?![A-Za-z])|melanoma|\bnaevus|\bnevus|"
                                   r"psoria|eczema|atopic|wound|keloid|\bscar\b|lupus|"
                                   r"merkel|seborrh?eic|lentig|age spot|melasma|vitiligo", re.I)),
    ("keratoacanthoma", re.compile(r"keratoacanthoma|(?-i:(?<![A-Za-z])KA[-_ ]?\d+\b)", re.I)),
    ("perilesional", re.compile(r"peri[- ]?lesion|peri-?tumou?r|non[- ]?lesion|uninvolved|unaffected|non-?affected|"
                                r"(?:tumou?r|lesion)[- ]adjacent|adjacent (?:normal|skin|non)|"
                                r"normal[- ]adjacent|tumou?r margin", re.I)),
    ("cscc_metastatic", re.compile(r"(?<!non-)(?<!non )(?<!non)metasta|lymph node|(?<!non-)(?<!non)\bnodal", re.I)),
    ("cscc_in_situ", re.compile(r"in[ -]situ|bowen|\bsccis\b|\bscc-?is\b|intra-?epidermal carcinoma", re.I)),
    ("actinic_keratosis", re.compile(r"actinic|solar keratos|(?<![A-Za-z0-9])AKs?(?![A-Za-z]|\d{3,})")),
    ("cscc_invasive", re.compile(r"squamous cell carcinoma|(?<![A-Za-z])c?u?SCCs?(?![A-Za-z])|"
                                 r"\bcarcinoma\b|\btumou?r\b|keratinocyte cancer", re.I)),
    ("sun_protected", re.compile(r"sun[- ]?protected|photo-?protected|non[- ]?sun[- ]?exposed|"
                                 r"(?<![A-Za-z])un-?exposed|buttock|\bbutt\b|gluteal|inner (?:upper )?arm|upper inner arm|"
                                 r"(?<![A-Za-z])SP(?![A-Za-z])", re.I)),
    # words in any case; the SE / SD abbreviations only in capitals
    ("sun_exposed", re.compile(r"(?i:sun[- ]?exposed|photo-?exposed|sun[- ]?damaged|photo-?damage|"
                               r"photo-?aged|photo-?age?ing|chronic(?:ally)? (?:uv|sun)|solar elastosis)|"
                               r"(?<![A-Za-z])S[ED](?![A-Za-z])")),
    ("normal_unspecified", re.compile(r"normal|healthy|control", re.I)),
]

_PATIENT_WORD = re.compile(
    r"(?:patient|pat|pt|donor|subject|individual|indiv|case|volunteer|participant)[\s_\-#.:]*([A-Za-z]?\d+[A-Za-z]?)", re.I)
_PATIENT_P = re.compile(r"(?<![A-Za-z0-9])P(\d{1,3})(?![0-9])")  # "P3_AK" (capital P only)


def norm_pid(pid: str) -> str:
    pid = re.sub(r"^(?:patient|donor|subject|pt|case|individual)[\s_#.:-]*", "", str(pid).strip(), flags=re.I)
    pid = pid.upper()
    return pid.lstrip("0") or pid


_NOT_A_LINE = {"", "n/a", "na", "none", "tissue", "skin", "skin cell", "skin cells", "primary tissue", "-", "not applicable"}


# Signs of an experiment on cells anywhere in a sample's text (title, source, any field). They win over a
# tissue word in another field: "cell type: Metastatic cSCC cells" with "UT-SCC-7 siRNA" in the title is a
# cell line, not a metastasis (found in the December 2026 audit).
_MODEL_ANYWHERE = re.compile(
    r"(?<![A-Za-z])UT-?SCC|\bSCL-?1\b|\bHSC-?1\b|\bA-?431\b|\bHaCaT\b|\bNHEKs?\d*\b|"
    r"normal human (?:epidermal )?keratinocytes?|\bPDX\b|xenograft|spheroid|organoid|organotypic|\bOTC\b|"
    r"skin equivalent|reconstructed (?:human )?(?:skin|epidermis)|scaffold|(?<!un)cultured|\bin vitro\b|"
    r"cancer cell line|cell lines?(?!s?\s*:)|empty vector|lentivir|transduc|transfect|overexpress|knock-?down|"
    r"crispr|(?-i:\bsh(?:RNA|CTRL|NC)\b|\bsiRNA\b|\bsiNC\b|\bsiCtrl\b)", re.I)


def rule_state(sample: dict) -> str:
    ch = sample.get("characteristics", {})
    line = (ch.get("cell line") or "").strip().lower()
    if line and line not in _NOT_A_LINE and "tissue" not in line:
        return "model_system"   # a named cell line, whatever the other fields say
    everything = " | ".join([sample.get("title", "") or "", sample.get("source", "") or "",
                             " | ".join(f"{k}: {v}" for k, v in ch.items() if k != "cell line")])
    if _MODEL_ANYWHERE.search(everything):
        return "model_system"
    focused = " | ".join(v for k, v in ch.items() if k in STATE_KEYS)
    for text in (focused, sample.get("source", ""), sample.get("title", ""),
                 " ".join(ch.values()) + " " + sample.get("description", "")):
        if not text.strip():
            continue
        for state, rx in _RULES:
            if rx.search(text):
                return state
    return "unknown"


def rule_patient(sample: dict) -> str | None:
    ch = sample.get("characteristics", {})
    for k in PATIENT_KEYS:
        if ch.get(k):
            return norm_pid(ch[k])
    for text in (sample.get("title", ""), sample.get("source", "")):
        m = _PATIENT_WORD.search(text or "") or _PATIENT_P.search(text or "")
        if m:
            return norm_pid(m.group(1))
    return None


def label_with_rules(samples: list[dict]) -> None:
    for s in samples:
        if (s.get("organism") or "Homo sapiens") != "Homo sapiens":
            s["tissue_state"] = "model_system"
        else:
            s["tissue_state"] = rule_state(s)
        s["patient_id"] = rule_patient(s)
        s["labeller"] = "rules"


def needs_llm(samples: list[dict]) -> bool:
    human = [s for s in samples if s["tissue_state"] not in ("model_system", "other_condition")]
    if not human:
        return False
    unknown = sum(s["tissue_state"] in ("unknown", "normal_unspecified") for s in human) / len(human)
    states = {s["tissue_state"] for s in human} - {"unknown"}
    no_patients = all(s["patient_id"] is None for s in human)
    return unknown > 0.2 or (len(states) >= 2 and no_patients)


# --------------------------------------------------------------------------- LLM labelling

class SampleLabel(BaseModel):
    gsm: str
    tissue_state: SampleState
    patient_id: str | None = Field(
        description="Identifier of the person the sample came from, normalised so the same person "
                    "gets the same id across their samples (e.g. '3'). null if not stated.")


class SeriesLabels(BaseModel):
    samples: list[SampleLabel]
    design_note: str = Field(description="One sentence on the sampling design, e.g. "
                                         "'Matched SE skin, AK and cSCC from 10 patients'.")


LLM_SYSTEM = """You label GEO samples from skin studies. For every sample give its tissue state and the
patient/donor it came from. Tissue states:
- sun_protected: buttock, inner upper arm, other non-sun-exposed skin ("SP")
- sun_exposed: chronically sun-exposed / photodamaged skin without a lesion ("SE", "SD")
- perilesional: normal-looking skin next to a lesion or tumour (non-lesional, adjacent, margin)
- normal_unspecified: "normal"/"healthy"/"control" skin when exposure is not stated anywhere in the series
- actinic_keratosis, cscc_in_situ (Bowen's), keratoacanthoma, cscc_invasive, cscc_metastatic
- model_system: cell lines, cultured cells, organoids, xenografts, non-human
- other_condition: basal cell carcinoma, melanoma, psoriasis, wounds and other unrelated conditions
- unknown: cannot tell
Use the series summary to resolve abbreviations (e.g. if the summary says normal skin was from
sun-exposed sites, label it sun_exposed). Only give the same patient_id to samples that clearly
come from the same person. Answer by calling record_labels."""


def label_with_llm(series: dict, samples: list[dict], client=None, model: str | None = None) -> str:
    """Overwrite rule labels with Claude's. Returns the design note."""
    from .tagger import _anthropic
    client = client or _anthropic()
    tool = {"name": "record_labels", "description": "Record labels for every sample.",
            "input_schema": SeriesLabels.model_json_schema()}
    notes = []
    by_gsm = {s["gsm"]: s for s in samples}
    for i in range(0, len(samples), 150):
        chunk = samples[i:i + 150]
        listing = "\n".join(
            json.dumps({"gsm": s["gsm"], "title": s.get("title"), "source": s.get("source"),
                        "characteristics": s.get("characteristics"), "organism": s.get("organism")})
            for s in chunk)
        prompt = (f"Series {series['gse']}: {series.get('title')}\nSummary: {(series.get('summary') or '')[:2500]}\n\n"
                  f"Samples ({len(chunk)}):\n{listing}")
        resp = client.messages.create(
            model=model or config.ANTHROPIC_MODEL, max_tokens=8000, system=LLM_SYSTEM,
            tools=[tool], tool_choice={"type": "tool", "name": "record_labels"},
            messages=[{"role": "user", "content": prompt}])
        block = next(b for b in resp.content if b.type == "tool_use")
        labels = SeriesLabels.model_validate(block.input)
        for lab in labels.samples:
            if lab.gsm in by_gsm:
                by_gsm[lab.gsm].update(tissue_state=lab.tissue_state, patient_id=lab.patient_id,
                                       labeller=f"llm:{model or config.ANTHROPIC_MODEL}")
        notes.append(labels.design_note)
    return " ".join(dict.fromkeys(notes))


# --------------------------------------------------------------------------- manual overrides
LABEL_VERSION = 8   # bump when the rules change: stored series are relabelled locally on the next run


def load_overrides(path=None) -> dict:
    """geo_labels.csv -> {gse: [(field, regex, state, patient_regex)]}. Hand-checked labels win over rules."""
    import csv
    from pathlib import Path
    path = Path(path or config.GEO_LABELS_FILE)
    out: dict = {}
    if not path.exists():
        return out
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r["tissue_state"] not in TISSUE_STATES:
                raise ValueError(f"geo_labels.csv: unknown tissue_state {r['tissue_state']!r} for {r['gse']}")
            out.setdefault(r["gse"].strip().upper(), []).append(
                (r["field"].strip(), re.compile(r["pattern"], re.I), r["tissue_state"],
                 re.compile(r["patient"]) if r.get("patient") else None))
    return out


def _field_text(sample: dict, field: str) -> str:
    ch = sample.get("characteristics") or {}
    if isinstance(ch, str):
        ch = db.loads(ch, {})
    chars = "; ".join(f"{k}: {v}" for k, v in ch.items())
    return {"title": sample.get("title") or "", "source": sample.get("source") or "",
            "characteristics": chars}.get(field, " | ".join([sample.get("title") or "", sample.get("source") or "", chars]))


def apply_overrides(gse: str, samples: list[dict], overrides: dict | None = None) -> int:
    rules = (overrides if overrides is not None else load_overrides()).get(gse, [])
    n = 0
    for s in samples:
        for field, rx, state, prx in rules:
            if rx.search(_field_text(s, field)):
                s["tissue_state"] = state
                if prx:
                    m = prx.search(s.get("title") or "")
                    if m:
                        s["patient_id"] = norm_pid(m.group(1))
                s["labeller"] = "manual"
                n += 1
                break
    return n


def _override_sig(gse: str) -> str:
    import hashlib
    rules = load_overrides().get(gse, [])
    return hashlib.sha256(repr([(f, r.pattern, st, p.pattern if p else "") for f, r, st, p in rules]).encode()).hexdigest()[:8]


def relabel_stored(conn) -> int:
    """Re-run the rules + overrides over every stored series, from the database (no downloads)."""
    overrides = load_overrides()
    n = 0
    for (gse,) in conn.execute("SELECT gse FROM geo_series").fetchall():
        rows = conn.execute("""SELECT s.gsm, s.title, s.source, s.characteristics, s.organism, ss.labeller,
                                      ss.tissue_state, ss.patient_id
                               FROM geo_series_samples ss JOIN geo_samples s ON s.gsm=ss.gsm WHERE ss.gse=?""",
                            (gse,)).fetchall()
        samples = [{"gsm": r["gsm"], "title": r["title"] or "", "source": r["source"] or "",
                    "characteristics": db.loads(r["characteristics"], {}), "organism": r["organism"],
                    "llm": (r["labeller"] or "").startswith("llm:"), "tissue_state": r["tissue_state"],
                    "patient_id": r["patient_id"], "labeller": r["labeller"]} for r in rows]
        keep_llm = [dict(s) for s in samples if s["llm"]]
        label_with_rules(samples)
        for s, old in zip([s for s in samples if s["llm"]], keep_llm):   # Claude's labels beat the rules
            s.update(tissue_state=old["tissue_state"], patient_id=old["patient_id"], labeller=old["labeller"])
        apply_overrides(gse, samples, overrides)
        for s in samples:
            conn.execute("UPDATE geo_series_samples SET tissue_state=?, patient_id=?, labeller=? WHERE gse=? AND gsm=?",
                         (s["tissue_state"], s.get("patient_id"), s.get("labeller"), gse, s["gsm"]))
        p = compute_pairing(samples)
        manual = any(s.get("labeller") == "manual" for s in samples)
        conn.execute("""UPDATE geo_series SET states_present=?, n_patients_identified=?, n_paired_patients=?,
                        max_states_per_patient=?, combos=?, patients=?,
                        labeller=CASE WHEN ? THEN 'manual' ELSE labeller END WHERE gse=?""",
                     (json.dumps(p["states_present"]), p["n_patients_identified"], p["n_paired_patients"],
                      p["max_states_per_patient"], json.dumps(p["combos"]), json.dumps(p["patients"]), manual, gse))
        n += 1
    conn.commit()
    return n


# --------------------------------------------------------------------------- pairing

def compute_pairing(samples: list[dict]) -> dict:
    """Per-patient states and how well the series supports matched comparisons."""
    patients: dict[str, set] = defaultdict(set)
    states_present = set()
    for s in samples:
        st = s.get("tissue_state")
        if st in PAIRABLE:
            states_present.add(st)
            if s.get("patient_id"):
                patients[str(s["patient_id"])].add(st)
    combos = defaultdict(int)
    for sts in patients.values():
        if len(sts) >= 2:
            combos[" + ".join(sorted(sts, key=PAIRABLE.index))] += 1
    paired = {p: sorted(v, key=PAIRABLE.index) for p, v in patients.items() if len(v) >= 2}
    return {
        "states_present": sorted(states_present, key=PAIRABLE.index),
        "n_patients_identified": len(patients),
        "n_paired_patients": len(paired),
        "max_states_per_patient": max((len(v) for v in patients.values()), default=0),
        "combos": dict(sorted(combos.items(), key=lambda kv: -kv[1])),
        "patients": {p: sorted(v, key=PAIRABLE.index) for p, v in sorted(patients.items())},
    }


# --------------------------------------------------------------------------- orchestration

def _hash(samples: list[dict], gse: str = "") -> str:
    basis = json.dumps([LABEL_VERSION, _override_sig(gse)] + [[s["gsm"], s.get("title"), s.get("source"), s.get("characteristics")]
                        for s in sorted(samples, key=lambda s: s["gsm"])], sort_keys=True)
    return hashlib.sha256(basis.encode()).hexdigest()[:16]


def process_series(conn, series: dict, use_llm: bool, client=None) -> dict:
    samples = fetch_samples(series["gse"])
    h = _hash(samples, series["gse"])
    old = conn.execute("SELECT content_hash, labeller FROM geo_series WHERE gse=?", (series["gse"],)).fetchone()
    if old and old["content_hash"] == h and not (use_llm and old["labeller"] == "rules"):
        conn.execute("UPDATE geo_series SET fetched_at=? WHERE gse=?", (db.now(), series["gse"]))
        return {"gse": series["gse"], "changed": False}

    label_with_rules(samples)
    labeller, note = "rules", ""
    if use_llm and needs_llm(samples):
        try:
            note = label_with_llm(series, samples, client=client)
            labeller = f"llm:{config.ANTHROPIC_MODEL}"
        except Exception as e:
            print(f"  {series['gse']}: LLM labelling failed ({type(e).__name__}); keeping rule labels")
    if apply_overrides(series["gse"], samples):
        labeller = "manual"
    pairing = compute_pairing(samples)

    conn.execute("DELETE FROM geo_series_samples WHERE gse=?", (series["gse"],))
    for s in samples:
        db.upsert(conn, "geo_samples", {
            "gsm": s["gsm"], "title": s.get("title"), "source": s.get("source"),
            "characteristics": s.get("characteristics", {}), "organism": s.get("organism"),
            "molecule": s.get("molecule"), "library_strategy": s.get("library_strategy"),
            "platform": s.get("platform"), "fetched_at": db.now(),
        }, ["gsm"])
        conn.execute("INSERT OR REPLACE INTO geo_series_samples VALUES(?,?,?,?,?)",
                     (series["gse"], s["gsm"], s.get("patient_id"), s["tissue_state"], s.get("labeller")))
    db.upsert(conn, "geo_series", {
        **{k: series.get(k) for k in ("gse", "title", "summary", "data_type", "platforms", "n_samples",
                                      "organisms", "pub_date", "pubmed_ids", "bioproject", "ftp")},
        "n_samples": len(samples),
        "states_present": pairing["states_present"],
        "n_patients_identified": pairing["n_patients_identified"],
        "n_paired_patients": pairing["n_paired_patients"],
        "max_states_per_patient": pairing["max_states_per_patient"],
        "combos": pairing["combos"], "patients": pairing["patients"],
        "design_note": note, "labeller": labeller, "content_hash": h,
        "first_seen": db.now(), "fetched_at": db.now(),
    }, ["gse"], keep_existing=("first_seen",))
    return {"gse": series["gse"], "changed": True, "pmids": series.get("pubmed_ids", [])}


def mark_superseries(conn) -> None:
    """Flag series whose samples fully contain another series' samples (GEO SuperSeries)."""
    sets = defaultdict(set)
    for r in conn.execute("SELECT gse, gsm FROM geo_series_samples"):
        sets[r["gse"]].add(r["gsm"])
    for gse, gsms in sets.items():
        subs = sorted(o for o, og in sets.items() if o != gse and og and og < gsms)
        conn.execute("UPDATE geo_series SET subseries=? WHERE gse=?", (json.dumps(subs), gse))


def update_geo(conn, full: bool = False, use_llm: bool | None = None, client=None,
               max_series: int | None = None) -> list[str]:
    """Fetch new GEO series (or all with full=True), label samples, compute pairing.

    Returns PubMed ids cited by changed series (so the caller can store those papers)."""
    from datetime import date, timedelta
    from .tagger import llm_available
    if use_llm is None:
        use_llm = llm_available()
    started = db.now()
    last = None if full else db.get_state(conn, "geo_last_sync")
    mindate = (date.fromisoformat(last) - timedelta(days=7)).strftime("%Y/%m/%d") if last else None
    print(f"GEO: {'all series' if not mindate else f'series published since {mindate}'}")
    uids = search_series(mindate)
    series = summaries(uids)[:max_series] if max_series else summaries(uids)
    print(f"  {len(series)} series; labelling samples with {'rules + Claude' if use_llm else 'rules'}")
    pmids, changed = [], 0
    for n, s in enumerate(series, 1):
        try:
            res = process_series(conn, s, use_llm, client)
        except Exception as e:  # one bad record shouldn't stop the run
            print(f"  {s['gse']}: skipped ({type(e).__name__}: {e})")
            continue
        changed += res["changed"]
        pmids += res.get("pmids", [])
        if n % 10 == 0:
            conn.commit()
            print(f"  {n}/{len(series)}")
    sig = f"{LABEL_VERSION}:" + __import__("hashlib").sha256(repr(sorted(
        (g, [(f, r.pattern, st) for f, r, st, _ in v]) for g, v in load_overrides().items())).encode()).hexdigest()[:10]
    if db.get_state(conn, "geo_label_sig") != sig:
        print(f"  labelling rules or geo_labels.csv changed: relabelled {relabel_stored(conn)} stored series")
        db.set_state(conn, "geo_label_sig", sig)
    mark_superseries(conn)
    if not max_series:
        db.set_state(conn, "geo_last_sync", date.today().isoformat())
    conn.commit()
    conn.execute("INSERT INTO runs(kind,started,finished,details) VALUES('geo',?,?,?)",
                 (started, db.now(), json.dumps({"series": len(series), "changed": changed})))
    conn.commit()
    print(f"  {changed} series new or changed")
    return sorted(set(pmids))
