"""Approved (marketed) therapies for actinic keratosis and cutaneous SCC, from the regulators themselves.

FDA  - openFDA drug labels whose INDICATIONS section names AK or cSCC (api.fda.gov/drug/label), then
       Drugs@FDA (api.fda.gov/drug/drugsfda) for each NDA/BLA: first approval date and whether each
       product is still marketed ("Prescription") or "Discontinued". Generic (ANDA) labels are counted.
EMA  - the EMA "medicines output" report of centrally authorised medicines, filtered on the
       authorised condition/indication. Products authorised only nationally in EU countries (several
       topical AK products) are not in that report.

Nothing here is typed in by hand: what the site shows is what the regulators publish. Rows are stored
in approved_products and refreshed each run; a failed download keeps the previous rows.
"""
import io
import json
import re

from . import agents, db
from .net import get

FDA_LABEL = "https://api.fda.gov/drug/label.json"
FDA_DRUGSFDA = "https://api.fda.gov/drug/drugsfda.json"
EMA_REPORT = "https://www.ema.europa.eu/en/documents/report/medicines-output-medicines-report_en.xlsx"
TERMS = {
    "AK": ["actinic keratosis", "actinic keratoses", "solar keratosis", "solar keratoses",
           "actinic or solar keratoses"],
    "cSCC": ["cutaneous squamous cell carcinoma", "squamous cell carcinoma of the skin", "cscc",
             "skin squamous cell carcinoma"],
}
_IND = {k: re.compile("|".join(re.escape(t) for t in v), re.I) for k, v in TERMS.items()}

SCHEMA = """
CREATE TABLE IF NOT EXISTS approved_products (
    source        TEXT NOT NULL,     -- FDA | EMA
    product_id    TEXT NOT NULL,     -- application number (FDA) or EMA product number
    agent         TEXT,              -- normalised agent name (same names as the trial landscape)
    brand         TEXT,
    generic       TEXT,
    indications   TEXT,              -- JSON list: AK, cSCC
    snippet       TEXT,              -- the indication sentence
    route         TEXT,
    drug_class    TEXT,
    app_type      TEXT,              -- NDA | BLA | ANDA | EMA
    first_approval TEXT,             -- YYYY-MM-DD
    status        TEXT,              -- Prescription / Discontinued / Authorised / Withdrawn ...
    holder        TEXT,
    url           TEXT,
    fetched_at    TEXT,
    PRIMARY KEY (source, product_id)
);
"""


def _agent(name: str) -> str:
    name = re.sub(r"-[a-z]{4}\b", "", (name or "").lower())    # FDA biologic suffixes: cemiplimab-rwlc
    found, _ = agents.normalise(name, "DRUG")
    return found[0] if found else (name or "").strip().lower()


# a sentence that names AK/cSCC only to exclude it ("patients with actinic keratosis were excluded",
# "safety ... has not been established") is not an indication
_NOT_INDICATION = re.compile(r"exclud|not (been )?established|\bneither\b|\bno evidence\b|not indicated|not recommended|limitation|"
                             r"has not been studied|were not studied|not been evaluated", re.I)


def _sentences(text: str, rx) -> list[str]:
    """Every sentence / bullet that gives AK or cSCC as an indication (not ones that only exclude it)."""
    out = []
    for sentence in re.split(r"(?<=[.;])\s+|\s(?=\d+\.\d+\s)|•", text or ""):
        if rx.search(sentence) and not _NOT_INDICATION.search(sentence):
            out.append(re.sub(r"\s+", " ", sentence).strip())
    return out


def _snippet(text: str, rx) -> str:
    return " … ".join(_sentences(text, rx))[:700]


# the clinical setting of a cSCC indication, read from the label sentences that name cSCC
SETTINGS = {
    "adjuvant (after surgery and radiation)": r"\badjuvant\b",
    "locally advanced": r"locally advanced",
    "metastatic": r"metasta",
    "recurrent": r"\brecurrent\b",
    "not candidates for curative surgery / radiation": r"not candidates? for curative",
}


def settings_of(snippet: str) -> list[str]:
    return [k for k, rx in SETTINGS.items() if re.search(rx, snippet or "", re.I)]


# --------------------------------------------------------------------------- FDA
def _fda_labels(term: str, limit: int = 100, max_pages: int = 5) -> list[dict]:
    out, skip = [], 0
    for _ in range(max_pages):
        try:
            r = get(FDA_LABEL, {"search": f'indications_and_usage:"{term}"', "limit": limit, "skip": skip},
                    min_interval=0.3)
        except Exception as e:
            resp = getattr(e, "response", None)
            if resp is not None and resp.status_code == 404:      # openFDA answers 404 when nothing matches
                break
            raise
        res = r.json().get("results", [])
        out += res
        if len(res) < limit:
            break
        skip += limit
    return out


def _fda_application(appno: str) -> dict:
    try:
        r = get(FDA_DRUGSFDA, {"search": f'application_number:"{appno}"', "limit": 1}, min_interval=0.3)
    except Exception:
        return {}
    res = (r.json().get("results") or [{}])[0]
    dates = [s.get("submission_status_date") for s in res.get("submissions", [])
             if s.get("submission_type") == "ORIG" and s.get("submission_status") == "AP"]
    status = sorted({p.get("marketing_status") for p in res.get("products", []) if p.get("marketing_status")})
    d = min(dates) if dates else None
    return {"first_approval": f"{d[:4]}-{d[4:6]}-{d[6:8]}" if d else None,
            "status": " / ".join(status) or None, "holder": res.get("sponsor_name")}


def update_fda(conn) -> int:
    rows = {}
    for ind, terms in TERMS.items():
        for term in terms:
            for lab in _fda_labels(term):
                text = " ".join(lab.get("indications_and_usage") or [])
                snip = _snippet(text, _IND[ind])
                if not snip:
                    continue
                o = lab.get("openfda") or {}
                appno = (o.get("application_number") or [None])[0]
                if not appno:
                    continue
                generic = ", ".join(o.get("generic_name") or []) or (o.get("substance_name") or [""])[0]
                row = rows.setdefault(appno, {
                    "source": "FDA", "product_id": appno, "agent": _agent(generic), "generic": generic.lower(),
                    "brand": ", ".join(sorted(set(o.get("brand_name") or []))), "indications": set(),
                    "snippet": "", "route": ", ".join(o.get("route") or []).lower(),
                    "drug_class": "; ".join(re.sub(r"\s*\[EPC\]", "", c) for c in o.get("pharm_class_epc") or []),
                    "app_type": re.match(r"[A-Z]+", appno).group(0) if re.match(r"[A-Z]+", appno) else "",
                    "url": f"https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo={re.sub(r'[^0-9]', '', appno)}"})
                row["indications"].add(ind)
                row["snippet"] = row["snippet"] or snip
    if not rows:
        return 0
    for appno, row in rows.items():
        if row["app_type"] in ("NDA", "BLA"):
            row.update(_fda_application(appno))
    conn.execute("DELETE FROM approved_products WHERE source='FDA'")
    for row in rows.values():
        row["indications"] = json.dumps(sorted(row["indications"]))
        row["fetched_at"] = db.now()
        db.upsert(conn, "approved_products", row, ["source", "product_id"])
    conn.commit()
    return len(rows)


# --------------------------------------------------------------------------- EMA
def _ema_rows(data: bytes) -> list[dict]:
    """Rows of the EMA medicines report as dicts (the header is a few lines down the sheet)."""
    import pandas as pd
    raw = pd.read_excel(io.BytesIO(data), header=None, dtype=str)
    hdr = next(i for i in range(min(len(raw), 40))
               if any(str(v).strip().lower() in ("name of medicine", "medicine name") for v in raw.iloc[i]))
    cols = [str(c).strip() for c in raw.iloc[hdr]]
    out = []
    for i in range(hdr + 1, len(raw)):
        out.append({c: (None if str(v) == "nan" else str(v)) for c, v in zip(cols, raw.iloc[i])})
    return out


def _pick(r: dict, *keys):
    """Value of the first of `keys` (in that order) that a column name starts with."""
    for x in keys:
        for k in r:
            if k and k.lower().startswith(x.lower()) and r[k]:
                return r[k]
    return None


def _iso(d) -> str | None:
    from .registries import _iso as iso
    return iso(d)


def update_ema(conn) -> int:
    data = get(EMA_REPORT, {}, timeout=180).content
    n = 0
    found = []
    rows = _ema_rows(data)
    if rows:
        print("  EMA report columns:", ", ".join(k for k in rows[0] if k)[:600])
    for r in rows:
        if (_pick(r, "Category") or "Human").lower() != "human":
            continue
        cond = " ".join(x for x in (_pick(r, "Therapeutic indication", "Condition / indication"),
                                    _pick(r, "Therapeutic area")) if x)
        inds = sorted(k for k, rx in _IND.items() if _snippet(cond, rx))
        if not inds:
            continue
        name = _pick(r, "Name of medicine", "Medicine name") or ""
        inn = _pick(r, "International non-proprietary name", "INN", "Active substance") or ""
        date = _pick(r, "Marketing authorisation date", "Date of issue of marketing authorisation",
                     "European Commission decision date")
        found.append({"source": "EMA", "product_id": _pick(r, "EMA product number", "Product number") or name,
                      "agent": _agent(inn), "generic": inn.lower(), "brand": name, "indications": json.dumps(inds),
                      "snippet": _snippet(cond, _IND[inds[0]]), "route": "", "drug_class": _pick(r, "ATC code") or "",
                      "app_type": "EMA", "first_approval": _iso(date),
                      "status": _pick(r, "Medicine status", "Authorisation status"),
                      "holder": _pick(r, "Marketing authorisation holder", "Marketing authorisation developer"),
                      "url": _pick(r, "Medicine URL", "URL") or "", "fetched_at": db.now()})
    if found:
        conn.execute("DELETE FROM approved_products WHERE source='EMA'")
        for row in found:
            db.upsert(conn, "approved_products", row, ["source", "product_id"])
            n += 1
        conn.commit()
    return n


def update(conn) -> None:
    conn.executescript(SCHEMA)
    for name, fn in (("FDA", update_fda), ("EMA", update_ema)):
        try:
            print(f"  approved therapies, {name}: {fn(conn)} products")
        except Exception as e:      # keep yesterday's rows if a regulator site is down or changed
            print(f"  approved therapies, {name}: skipped ({type(e).__name__}: {str(e)[:200]})")


def by_agent(conn, trials: list[dict] | None = None) -> list[dict]:
    """One entry per agent: indications, FDA and EMA products, and the trials on the site that test it."""
    if not conn.execute("SELECT 1 FROM sqlite_master WHERE name='approved_products'").fetchone():
        return []
    agents_: dict = {}
    for r in conn.execute("SELECT * FROM approved_products ORDER BY first_approval"):
        a = agents_.setdefault(r["agent"], {"agent": r["agent"], "indications": set(), "fda": [], "ema": [],
                                            "class": "", "route": set(), "generics": 0})
        a["indications"] |= set(json.loads(r["indications"] or "[]"))
        if r["route"]:
            a["route"] |= {x.strip() for x in r["route"].split(",") if x.strip()}
        cls = r["drug_class"] or ""
        if re.fullmatch(r"[A-Z]\d\d[A-Z]{0,2}\d{0,2}", cls):    # EMA gives an ATC code, FDA a class name
            a["atc"] = cls
        elif cls and not a["class"]:
            a["class"] = cls
        if r["source"] == "FDA" and r["app_type"] == "ANDA":
            a["generics"] += 1
            continue
        if "cSCC" in json.loads(r["indications"] or "[]"):
            a.setdefault("settings", set()).update(settings_of(r["snippet"]))
        item = {"name": r["brand"] or r["generic"], "id": r["product_id"], "date": r["first_approval"],
                "status": r["status"], "holder": r["holder"], "url": r["url"], "text": r["snippet"],
                "ind": json.loads(r["indications"] or "[]")}
        a["fda" if r["source"] == "FDA" else "ema"].append(item)
    out = []
    for a in agents_.values():
        if not a["class"] and a.get("atc"):
            a["class"] = f"ATC {a['atc']}"
        t = [x for x in (trials or []) if a["agent"] in (x.get("ag") or [])]
        marketed = [x for x in a["fda"] if x["status"] and "Prescription" in x["status"]] + \
                   [x for x in a["ema"] if (x["status"] or "").lower().startswith("authori")]
        out.append({**a, "indications": sorted(a["indications"]), "route": ", ".join(sorted(a["route"])),
                    "settings": [k for k in SETTINGS if k in a.get("settings", set())],
                    "marketed": bool(marketed or a["generics"]),
                    "first": min((x["date"] for x in a["fda"] + a["ema"] if x["date"]), default=None),
                    "trials": len(t), "withResults": sum(1 for x in t if x.get("res")),
                    "active": sum(1 for x in t if x.get("s") in
                                                    ("RECRUITING", "NOT_YET_RECRUITING", "ACTIVE_NOT_RECRUITING",
                                                     "ENROLLING_BY_INVITATION"))})
    return sorted(out, key=lambda a: (a["indications"], a["first"] or "9999"))
