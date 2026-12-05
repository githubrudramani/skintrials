"""ClinicalTrials.gov API v2 fetcher with paging and incremental updates."""
import hashlib
import json
from typing import Iterator

from . import config
from .net import get


def iter_studies(since: str | None = None, page_size: int = 200, max_pages: int | None = None,
                 extra_term: str | None = None) -> Iterator[dict]:
    """Yield raw study records, following nextPageToken until the end.

    since: 'YYYY-MM-DD' -> only studies whose record was updated on/after that date.
    """
    params = {
        "query.cond": config.CTGOV_CONDITION_QUERY,
        "pageSize": page_size,
        "format": "json",
        "countTotal": "true",
    }
    if extra_term:
        params["query.term"] = extra_term
    if config.CTGOV_STATUSES:
        params["filter.overallStatus"] = ",".join(config.CTGOV_STATUSES)
    if since:
        params["filter.advanced"] = f"AREA[LastUpdatePostDate]RANGE[{since},MAX]"

    pages = 0
    while True:
        data = get(config.CTGOV_URL, params, min_interval=0.3).json()
        if pages == 0 and "totalCount" in data:
            print(f"  ClinicalTrials.gov: {data['totalCount']} matching studies")
        yield from data.get("studies", [])
        pages += 1
        token = data.get("nextPageToken")
        if not token or (max_pages and pages >= max_pages):
            break
        params["pageToken"] = token
        params.pop("countTotal", None)


def _date(struct: dict | None) -> str | None:
    return (struct or {}).get("date")


def parse_study(study: dict) -> dict:
    """Flatten the nested v2 record into one row for the trials table."""
    p = study.get("protocolSection", {})
    ident = p.get("identificationModule", {})
    status = p.get("statusModule", {})
    sponsor = p.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {})
    design = p.get("designModule", {})
    arms = p.get("armsInterventionsModule", {})
    outcomes = p.get("outcomesModule", {})
    elig = p.get("eligibilityModule", {})
    locs = p.get("contactsLocationsModule", {}).get("locations", []) or []
    conds = p.get("conditionsModule", {})
    desc = p.get("descriptionModule", {})

    row = {
        "nct_id": ident.get("nctId"),
        "title": ident.get("briefTitle"),
        "official_title": ident.get("officialTitle"),
        "status": status.get("overallStatus"),
        "study_type": design.get("studyType"),
        "phases": design.get("phases", []) or [],
        "start_date": _date(status.get("startDateStruct")),
        "primary_completion": _date(status.get("primaryCompletionDateStruct")),
        "last_update": _date(status.get("lastUpdatePostDateStruct")),
        "sponsor": sponsor.get("name"),
        "sponsor_class": sponsor.get("class"),
        "enrollment": (design.get("enrollmentInfo") or {}).get("count"),
        "conditions": conds.get("conditions", []) or [],
        "keywords": conds.get("keywords", []) or [],
        "interventions": [
            {"type": i.get("type"), "name": i.get("name"), "description": i.get("description")}
            for i in arms.get("interventions", []) or []
        ],
        "primary_outcomes": [
            {"measure": o.get("measure"), "timeFrame": o.get("timeFrame")}
            for o in outcomes.get("primaryOutcomes", []) or []
        ],
        "countries": sorted({l.get("country") for l in locs if l.get("country")}),
        "brief_summary": desc.get("briefSummary"),
        "eligibility": elig.get("eligibilityCriteria"),
        "has_results": int(bool(study.get("hasResults"))),
        "raw": json.dumps(study),
    }
    row["content_hash"] = content_hash(row)
    return row


def content_hash(row: dict) -> str:
    """Hash of the fields the tagger reads; a change triggers re-tagging."""
    basis = json.dumps(
        [row.get(k) for k in ("title", "official_title", "conditions", "keywords",
                              "interventions", "brief_summary", "eligibility", "phases")],
        sort_keys=True, default=str,
    )
    return hashlib.sha256(basis.encode()).hexdigest()[:16]


def tagging_text(row: dict) -> str:
    """The text handed to the tagger for one trial."""
    def L(v):
        return json.loads(v) if isinstance(v, str) and v.startswith("[") else (v or [])
    ints = "; ".join(
        f"{i.get('type')}: {i.get('name')} — {(i.get('description') or '')[:300]}"
        for i in L(row.get("interventions"))
    )
    return "\n".join([
        f"Title: {row.get('title')}",
        f"Official title: {row.get('official_title')}",
        f"Conditions: {', '.join(L(row.get('conditions')))}",
        f"Keywords: {', '.join(L(row.get('keywords')))}",
        f"Phase: {', '.join(L(row.get('phases')))}",
        f"Interventions: {ints}",
        f"Summary: {(row.get('brief_summary') or '')[:2500]}",
        f"Eligibility: {(row.get('eligibility') or '')[:2500]}",
    ])
