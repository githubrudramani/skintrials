"""Trials from registries other than ClinicalTrials.gov.

EU CTIS (Clinical Trials Information System, euclinicaltrials.eu): its public search API is queried
every run. Records that are already on ClinicalTrials.gov (same NCT id or the same title) are skipped.

WHO ICTRP (trialsearch.who.int): the ICTRP web service is offered only to partner organisations, so
this module imports the files you export yourself from the ICTRP search portal ("Export" -> XML or
CSV). Put them in imports/ictrp/; they are read every run and only records not already held
(by NCT id, EU CT number or title) are added.

Rows go into the same `trials` table with source = 'ctis' or 'ictrp', so tagging, agents, the site
and the chat tools treat them like any other trial.
"""
import csv
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

from . import config, db
from .net import post

CTIS_SEARCH = "https://euclinicaltrials.eu/ctis-public-api/search"
CTIS_VIEW = "https://euclinicaltrials.eu/ctis-public/view/{}?lang=en"
CTIS_TERMS = ["actinic keratosis", "solar keratosis", "cutaneous squamous cell carcinoma",
              "squamous cell carcinoma of the skin", "skin squamous cell carcinoma", "Bowen's disease",
              "field cancerisation", "keratinocyte carcinoma", "non-melanoma skin cancer", "photodamage"]
CTIS_HEADERS = {"Accept": "application/json", "Content-Type": "application/json",
                "User-Agent": "Mozilla/5.0 (compatible; skintrials research pipeline)"}
ICTRP_DIR = Path("imports/ictrp")
NCT = re.compile(r"\bNCT\d{8}\b")
EUCT = re.compile(r"\b\d{4}-5\d{5}-\d{2}-\d{2}\b")       # CTIS numbers: 2023-501234-12-00
EUDRACT = re.compile(r"\b(?:19|20)\d{2}-\d{6}-\d{2}\b")


# --------------------------------------------------------------------------- shared helpers
def _norm_title(t: str | None) -> str:
    return re.sub(r"[^a-z0-9]+", "", (t or "").lower())[:120]


def _iso(d) -> str | None:
    """'2024-03-05', '05/03/2024', '5 March 2024', '2024-03-05T10:00:00' -> '2024-03-05'."""
    if not d:
        return None
    s = str(d).strip()
    m = re.match(r"(\d{4})-(\d{2})-(\d{2})", s)
    if m:
        return m.group(0)
    m = re.match(r"(\d{1,2})[/.](\d{1,2})[/.](\d{4})", s)
    if m:
        return f"{m.group(3)}-{int(m.group(2)):02d}-{int(m.group(1)):02d}"
    months = "jan feb mar apr may jun jul aug sep oct nov dec".split()
    m = re.match(r"(\d{1,2})\s+([A-Za-z]{3})[a-z]*\s+(\d{4})", s)
    if m and m.group(2).lower() in months:
        return f"{m.group(3)}-{months.index(m.group(2).lower()) + 1:02d}-{int(m.group(1)):02d}"
    m = re.match(r"(\d{4})", s)
    return f"{m.group(1)}-01-01" if m else None


_ROMAN = {"i": 1, "ii": 2, "iii": 3, "iv": 4, "1": 1, "2": 2, "3": 3, "4": 4}


def _phases(text) -> list[str]:
    """'Phase II (Therapeutic exploratory)', 'Phase 1/Phase 2', 'Human pharmacology (Phase I)' -> PHASE1..4."""
    s = " ".join(text) if isinstance(text, list) else str(text or "")
    found = sorted({_ROMAN[m.lower()] for m in re.findall(r"phase\s*([ivx]+|\d)\b", s, re.I) if m.lower() in _ROMAN})
    for a, b in re.findall(r"phase\s*([ivx]+|\d)\s*/\s*([ivx]+|\d)\b", s, re.I):   # "Phase 1/2"
        found = sorted(set(found) | {_ROMAN.get(a.lower(), 0), _ROMAN.get(b.lower(), 0)} - {0})
    if not found and re.search(r"therapeutic exploratory", s, re.I):
        found = [2]
    if not found and re.search(r"therapeutic confirmatory", s, re.I):
        found = [3]
    if not found and re.search(r"therapeutic use", s, re.I):
        found = [4]
    if not found and re.search(r"human pharmacology", s, re.I):
        found = [1]
    return [f"PHASE{p}" for p in found]


def _status(text) -> str:
    """Map registry wording onto ClinicalTrials.gov's status codes (the original is kept in raw)."""
    s = str(text or "").lower()
    rules = [("not yet recruiting|authori[sz]ed, not started|authorised|not recruiting yet|pending", "NOT_YET_RECRUITING"),
             ("recruitment ended|ongoing, recruitment ended|active, not recruiting|not recruiting", "ACTIVE_NOT_RECRUITING"),
             ("recruiting|ongoing", "RECRUITING"),
             ("halted|suspended|temporarily", "SUSPENDED"),
             ("withdrawn|cancel|not authori|revoked", "WITHDRAWN"),
             ("terminated|prematurely", "TERMINATED"),
             ("ended|completed|complete", "COMPLETED")]
    for rx, code in rules:
        if re.search(rx, s):
            return code
    return "UNKNOWN"


def _countries(v) -> list[str]:
    if not v:
        return []
    items = v if isinstance(v, list) else re.split(r"[;,|]", str(v))
    out = set()
    for x in items:
        if isinstance(x, dict):
            x = x.get("name") or x.get("country") or x.get("countryName") or ""
        name = str(x).split(":")[0].strip()
        if name and not name.isdigit():
            out.add(name)
    return sorted(out)


def _interventions(v, itype="DRUG", commas=False) -> list[dict]:
    if not v:
        return []
    items = v if isinstance(v, list) else re.split(r"[;\n]|<br>" + ("|," if commas else ""), str(v))
    out = []
    for x in items:
        if isinstance(x, dict):
            x = x.get("name") or x.get("productName") or x.get("activeSubstance") or json.dumps(x)
        x = str(x).strip()
        if not x:
            continue
        m = re.match(r"(Drug|Biological|Device|Procedure|Radiation|Behavioral|Other|Dietary Supplement|"
                     r"Combination Product|Genetic)\s*:\s*(.+)", x, re.I)
        t, name = (m.group(1).upper().replace(" ", "_"), m.group(2)) if m else (itype, x)
        out.append({"type": t, "name": name[:300], "description": None})
    return out


def _hash(row: dict) -> str:
    basis = json.dumps([row.get(k) for k in ("title", "official_title", "conditions", "interventions",
                                             "brief_summary", "phases")], sort_keys=True, default=str)
    return hashlib.sha256(basis.encode()).hexdigest()[:16]


def _known(conn) -> tuple[set, set]:
    ids = {r[0] for r in conn.execute("SELECT nct_id FROM trials")}
    titles = set()
    for r in conn.execute("SELECT title, official_title FROM trials WHERE coalesce(source,'ctgov')='ctgov'"):
        titles |= {_norm_title(r[0]), _norm_title(r[1])} - {""}
    return ids, titles


def _store(conn, row: dict, known_ids: set, known_titles: set) -> str:
    """-> 'new', 'changed', 'same' or 'duplicate'."""
    blob = row["raw"]
    if any(n in known_ids for n in NCT.findall(blob)) and row["nct_id"] not in known_ids:
        return "duplicate"
    if row["nct_id"] not in known_ids and ({_norm_title(row["title"]), _norm_title(row["official_title"])} - {""}) & known_titles:
        return "duplicate"
    old = conn.execute("SELECT content_hash FROM trials WHERE nct_id=?", (row["nct_id"],)).fetchone()
    row["content_hash"] = _hash(row)
    row["first_seen"] = row["fetched_at"] = db.now()
    for k in ("phases", "conditions", "keywords", "interventions", "primary_outcomes", "countries"):
        row.setdefault(k, [])
    db.upsert(conn, "trials", row, ["nct_id"], keep_existing=("first_seen",))
    known_ids.add(row["nct_id"])
    return "new" if old is None else ("changed" if old["content_hash"] != row["content_hash"] else "same")


# --------------------------------------------------------------------------- EU CTIS
def _ctis_pages(term: str, size: int = 100, max_pages: int = 20):
    page = 1
    while page <= max_pages:
        body = {"pagination": {"page": page, "size": size}, "sort": {"property": "decisionDate", "direction": "DESC"},
                "searchCriteria": {"containAll": term}}
        data = post(CTIS_SEARCH, body, headers=CTIS_HEADERS, min_interval=0.5).json()
        recs = data.get("data") or []
        yield recs
        pg = data.get("pagination") or {}
        if not recs or not pg.get("nextPage") or page >= (pg.get("totalPages") or page):
            break
        page += 1


def _pick(rec: dict, *keys):
    for k in keys:
        if rec.get(k) not in (None, "", []):
            return rec[k]
    return None


def parse_ctis(rec: dict) -> dict | None:
    num = _pick(rec, "ctNumber", "ctNumberStr", "euCtNumber")
    if not num:
        return None
    cond = _pick(rec, "conditions", "medicalCondition", "therapeuticAreas")
    product = _pick(rec, "product", "products", "productName", "activeSubstance")
    title = _pick(rec, "ctTitle", "title", "shortTitle") or ""
    return {
        "nct_id": str(num), "source": "ctis",
        "title": str(title)[:500], "official_title": str(_pick(rec, "fullTitle", "ctTitle") or title)[:1000],
        "status": _status(_pick(rec, "ctStatus", "status", "trialStatus", "overallStatus")),
        "study_type": "INTERVENTIONAL",
        "phases": _phases(_pick(rec, "trialPhase", "phase")),
        "start_date": _iso(_pick(rec, "startDateEU", "startDate", "trialStartDate")),
        "primary_completion": _iso(_pick(rec, "endDateEU", "endDate")),
        "last_update": _iso(_pick(rec, "lastUpdated", "lastPublicationUpdate", "decisionDate")),
        "sponsor": (lambda s: s.get("name") if isinstance(s, dict) else s)(_pick(rec, "sponsor", "sponsorName")),
        "sponsor_class": {"commercial": "INDUSTRY", "non-commercial": "OTHER", "non commercial": "OTHER"}.get(
            str(_pick(rec, "sponsorType") or "").lower(), str(_pick(rec, "sponsorType") or "") or None),
        "enrollment": (lambda v: int(v) if str(v or "").isdigit() else None)(_pick(rec, "totalNumberEnrolled", "plannedNumberOfSubjects")),
        "conditions": [c.strip() for c in (cond if isinstance(cond, list) else re.split(r"[;,]", str(cond or ""))) if str(c).strip()],
        "keywords": [],
        "interventions": _interventions(product, commas=True),
        "primary_outcomes": [], "countries": _countries(_pick(rec, "trialCountries", "countries", "memberStatesConcerned")),
        "brief_summary": _pick(rec, "shortTitle", "trialObjective") or None, "eligibility": None,
        "has_results": int(bool(_pick(rec, "resultsFirstReceived", "hasResults", "trialResults"))),
        "raw": json.dumps(rec, default=str),
        "_first_posted": _iso(_pick(rec, "decisionDate", "submissionDate")),
    }


def update_ctis(conn, terms=None, max_pages: int = 20) -> dict:
    """Search CTIS for each term; store records not already on ClinicalTrials.gov."""
    known_ids, known_titles = _known(conn)
    seen, counts, first_keys = set(), {"new": 0, "changed": 0, "same": 0, "duplicate": 0}, None
    for term in terms or CTIS_TERMS:
        try:
            for recs in _ctis_pages(term, max_pages=max_pages):
                for rec in recs:
                    if first_keys is None:
                        first_keys = sorted(rec)[:40]
                    row = parse_ctis(rec)
                    if not row or row["nct_id"] in seen:
                        continue
                    seen.add(row["nct_id"])
                    row.pop("_first_posted", None)
                    counts[_store(conn, row, known_ids, known_titles)] += 1
        except Exception as e:   # one failing term (or a changed API) must not stop the daily run
            print(f"  CTIS '{term}': {type(e).__name__}: {str(e)[:200]}")
    conn.commit()
    if first_keys:
        print(f"  CTIS record fields: {', '.join(first_keys)}")
    print(f"  EU CTIS: {len(seen)} matching trials; {counts['new']} new, {counts['changed']} changed, "
          f"{counts['duplicate']} already on ClinicalTrials.gov")
    db.set_state(conn, "ctis_last_sync", date.today().isoformat())
    return counts | {"seen": len(seen)}


# --------------------------------------------------------------------------- WHO ICTRP (manual export)
def _k(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.lower())


def _ictrp_records(path: Path):
    text = path.read_bytes().decode("utf-8-sig", errors="replace")
    if path.suffix.lower() == ".xml" or text.lstrip().startswith("<"):
        root = ET.fromstring(text)
        for t in root.iter():
            if _k(t.tag) == "trial":
                yield {_k(c.tag): (c.text or "").strip() for c in t}
    else:
        for r in csv.DictReader(io.StringIO(text)):
            yield {_k(k or ""): (v or "").strip() for k, v in r.items()}


def parse_ictrp(r: dict) -> dict | None:
    tid = r.get("trialid")
    if not tid:
        return None
    sec = r.get("secondaryids", "") + " " + r.get("otherrecords", "")
    title = r.get("publictitle") or r.get("scientifictitle") or ""
    return {
        "nct_id": tid, "source": "ictrp",
        "title": title[:500], "official_title": (r.get("scientifictitle") or title)[:1000],
        "status": _status(r.get("recruitmentstatus")),
        "study_type": "OBSERVATIONAL" if "observ" in r.get("studytype", "").lower() else "INTERVENTIONAL",
        "phases": _phases(r.get("phase")),
        "start_date": _iso(r.get("dateenrollement") or r.get("dateenrolment") or r.get("dateenrollment")),
        "primary_completion": None,
        "last_update": _iso(r.get("lastrefreshedon")),
        "sponsor": r.get("primarysponsor") or None, "sponsor_class": None,
        "enrollment": (lambda v: int(v) if v.isdigit() else None)(re.sub(r"\D.*", "", r.get("targetsize", ""))),
        "conditions": [c.strip() for c in re.split(r"[;\n]|<br>", r.get("condition", "")) if c.strip()],
        "keywords": [],
        "interventions": _interventions(r.get("intervention")),
        "primary_outcomes": [], "countries": _countries(r.get("countries")),
        "brief_summary": None,
        "eligibility": ("Inclusion Criteria: " + r.get("inclusioncriteria", "") +
                        " Exclusion Criteria: " + r.get("exclusioncriteria", ""))[:5000] or None,
        "has_results": int(r.get("resultsyesno", "").lower().startswith("y")),
        "raw": json.dumps(r | {"_secondary": sec}),
    }


def import_ictrp(conn, folder: str | Path | None = None) -> dict:
    folder = Path(folder or ICTRP_DIR)
    files = sorted(list(folder.glob("*.xml")) + list(folder.glob("*.csv"))) if folder.exists() else []
    counts = {"new": 0, "changed": 0, "same": 0, "duplicate": 0, "files": len(files)}
    if not files:
        return counts
    known_ids, known_titles = _known(conn)
    for f in files:
        for rec in _ictrp_records(f):
            row = parse_ictrp(rec)
            if not row:
                continue
            if NCT.fullmatch(row["nct_id"]) or (EUCT.search(row["nct_id"]) and row["nct_id"] in known_ids and
                                               conn.execute("SELECT source FROM trials WHERE nct_id=?",
                                                            (row["nct_id"],)).fetchone()[0] != "ictrp"):
                counts["duplicate"] += 1      # already fetched straight from ClinicalTrials.gov / CTIS
                continue
            ids_in = set(NCT.findall(row["raw"])) | set(EUCT.findall(row["raw"]))
            if ids_in & known_ids and row["nct_id"] not in known_ids:
                counts["duplicate"] += 1
                continue
            counts[_store(conn, row, known_ids, known_titles)] += 1
    conn.commit()
    print(f"  WHO ICTRP import: {counts['new']} new, {counts['changed']} changed, {counts['duplicate']} duplicates "
          f"from {len(files)} file(s)")
    return counts


def trial_url(tid: str, source: str | None, raw: dict | None = None) -> str:
    if source == "ctis":
        return CTIS_VIEW.format(tid)
    if source == "ictrp":
        web = (raw or {}).get("webaddress")
        return web or f"https://trialsearch.who.int/Trial2.aspx?TrialID={tid}"
    return f"https://clinicaltrials.gov/study/{tid}"
