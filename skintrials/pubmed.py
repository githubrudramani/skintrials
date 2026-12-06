"""PubMed via NCBI E-utilities: topic searches, trial-linked papers, abstract parsing."""
import hashlib
import re
import xml.etree.ElementTree as ET
from typing import Iterable

from . import config
from .net import get

NCT_RE = re.compile(r"\bNCT\d{8}\b")


def _base_params() -> dict:
    p = {"tool": config.NCBI_TOOL}
    if config.NCBI_EMAIL:
        p["email"] = config.NCBI_EMAIL
    if config.NCBI_API_KEY:
        p["api_key"] = config.NCBI_API_KEY
    return p


def _interval() -> float:
    return 0.11 if config.NCBI_API_KEY else 0.35


def search(term: str, mindate: str | None = None, maxdate: str | None = None,
           retmax_total: int = 10000) -> list[str]:
    """Return PMIDs matching term. Dates are 'YYYY/MM/DD' on the entry date (EDAT)."""
    pmids: list[str] = []
    retstart = 0
    while True:
        params = {**_base_params(), "db": "pubmed", "term": term, "retmode": "json",
                  "retmax": 500, "retstart": retstart, "sort": "pub_date"}
        if mindate:
            params.update(datetype="edat", mindate=mindate, maxdate=maxdate or "3000")
        res = get(f"{config.EUTILS_URL}/esearch.fcgi", params, _interval()).json()["esearchresult"]
        batch = res.get("idlist", [])
        pmids.extend(batch)
        retstart += len(batch)
        if not batch or retstart >= int(res.get("count", 0)) or retstart >= retmax_total:
            return pmids


def search_for_trials(nct_ids: Iterable[str], batch: int = 40) -> list[str]:
    """PMIDs of papers that cite any of these NCT ids (databank field or title/abstract)."""
    ids = list(nct_ids)
    found: list[str] = []
    for i in range(0, len(ids), batch):
        chunk = ids[i:i + batch]
        term = " OR ".join(f"{n}[si] OR {n}[tiab]" for n in chunk)
        found.extend(search(term))
    return sorted(set(found))


def fetch(pmids: Iterable[str], batch: int = 200) -> list[dict]:
    """Fetch and parse full PubMed records (title, abstract, MeSH, NCT links)."""
    ids = list(pmids)
    out: list[dict] = []
    for i in range(0, len(ids), batch):
        params = {**_base_params(), "db": "pubmed", "id": ",".join(ids[i:i + batch]),
                  "retmode": "xml"}
        xml = get(f"{config.EUTILS_URL}/efetch.fcgi", params, _interval()).text
        out.extend(parse_xml(xml))
    return out


def _text(el) -> str:
    return "".join(el.itertext()).strip() if el is not None else ""


def parse_xml(xml: str) -> list[dict]:
    root = ET.fromstring(xml)
    papers = []
    for art in root.iter("PubmedArticle"):
        mc = art.find("MedlineCitation")
        a = mc.find("Article") if mc is not None else None
        if a is None:        # malformed record: skip it rather than stop the run
            continue
        pmid = _text(mc.find("PMID"))
        title = _text(a.find("ArticleTitle"))
        parts = []
        for ab in a.findall("Abstract/AbstractText"):
            label = ab.get("Label")
            parts.append(f"{label}: {_text(ab)}" if label else _text(ab))
        abstract = "\n".join(parts)

        pd = a.find("Journal/JournalIssue/PubDate")
        year = _text(pd.find("Year")) if pd is not None else ""
        if not year and pd is not None:
            m = re.search(r"\d{4}", _text(pd.find("MedlineDate")))
            year = m.group(0) if m else ""
        month = _text(pd.find("Month")) if pd is not None else ""

        doi = ""
        for aid in art.findall("PubmedData/ArticleIdList/ArticleId"):
            if aid.get("IdType") == "doi":
                doi = _text(aid)

        nct = set(NCT_RE.findall(title + " " + abstract))
        for acc in mc.findall(".//DataBank/AccessionNumberList/AccessionNumber"):
            if NCT_RE.fullmatch(_text(acc)):
                nct.add(_text(acc))

        paper = {
            "pmid": pmid,
            "title": title,
            "abstract": abstract,
            "journal": _text(a.find("Journal/Title")),
            "pub_date": f"{year} {month}".strip(),
            "year": int(year) if year.isdigit() else None,
            "doi": doi,
            "pub_types": [_text(x) for x in a.findall("PublicationTypeList/PublicationType")],
            "mesh": [_text(x) for x in mc.findall("MeshHeadingList/MeshHeading/DescriptorName")],
            "nct_ids": sorted(nct),
        }
        paper["content_hash"] = hashlib.sha256((title + abstract).encode()).hexdigest()[:16]
        papers.append(paper)
    return papers


def tagging_text(row: dict) -> str:
    return f"Title: {row.get('title')}\nJournal: {row.get('journal')} ({row.get('pub_date')})\n" \
           f"Abstract: {(row.get('abstract') or '')[:5000]}"
