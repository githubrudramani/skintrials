"""Official name and a one-line description for each gene, from NCBI Gene (cached in the database).

The description is the first sentence of NCBI's RefSeq summary, trimmed
("This gene encodes a receptor tyrosine kinase..." -> "Receptor tyrosine kinase...").
"""
import re

from . import db
from .net import get

ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

SCHEMA = """CREATE TABLE IF NOT EXISTS gene_info (
    symbol TEXT PRIMARY KEY, gene_id TEXT, name TEXT, summary TEXT, short TEXT, fetched_at TEXT)"""

_LEADS = [
    r"^this gene encodes (?:a |an |the )?",
    r"^the protein encoded by this gene (?:is |functions as |belongs to )?(?:a |an |the )?",
    r"^the encoded protein (?:is |functions as )?(?:a |an |the )?",
    r"^this gene (?:is |belongs to |represents )?(?:a |an |the )?",
    r"^this locus (?:encodes |represents )?(?:a |an |the )?",
]


def short_bio(summary: str | None, maxlen: int = 170) -> str:
    """First sentence of a RefSeq summary, without the 'This gene encodes' lead-in, at most maxlen chars."""
    if not summary:
        return ""
    s = re.sub(r"\[provided by [^\]]*\]", "", summary).strip()
    s = re.sub(r"\s+", " ", s)
    first = re.split(r"(?<=[a-z0-9\)\]])\.\s+(?=[A-Z(])", s)[0].rstrip(". ")
    for pat in _LEADS:
        new = re.sub(pat, "", first, flags=re.I)
        if new != first:
            first = new
            break
    first = first[:1].upper() + first[1:]
    if len(first) > maxlen:
        first = first[:maxlen].rsplit(" ", 1)[0].rstrip(",;:") + "…"
    return first


def _params():
    from .pubmed import _base_params
    return _base_params()


def _interval():
    from .pubmed import _interval as iv
    return iv()


def _gene_id(symbol: str) -> str | None:
    for term in (f"{symbol}[pref] AND 9606[taxid]", f"{symbol}[sym] AND 9606[taxid]"):
        res = get(ESEARCH, {**_params(), "db": "gene", "term": term, "retmode": "json", "retmax": 3},
                  _interval()).json()["esearchresult"]
        if res.get("idlist"):
            return res["idlist"][0]
    return None


def fetch(conn, symbols: list[str], refresh: bool = False) -> dict:
    """{symbol: {"id", "name", "desc"}} for the given symbols; NCBI is asked only for uncached ones."""
    conn.execute(SCHEMA)
    symbols = list(dict.fromkeys(s.upper() for s in symbols if s))
    have = {r["symbol"] for r in conn.execute("SELECT symbol FROM gene_info")} if not refresh else set()
    todo = [s for s in symbols if s not in have]
    ids = {}
    for s in todo:
        try:
            gid = _gene_id(s)
        except Exception as e:  # network trouble: keep what we have, try again next run
            print(f"  gene info: {s} lookup failed ({type(e).__name__})")
            continue
        if gid:
            ids[gid] = s
        else:
            db.upsert(conn, "gene_info", {"symbol": s, "gene_id": None, "name": "", "summary": "", "short": "",
                                          "fetched_at": db.now()}, ["symbol"])
    gids = list(ids)
    for i in range(0, len(gids), 200):
        try:
            res = get(ESUMMARY, {**_params(), "db": "gene", "id": ",".join(gids[i:i + 200]), "retmode": "json"},
                      _interval()).json().get("result", {})
        except Exception as e:
            print(f"  gene info: summary batch failed ({type(e).__name__})")
            continue
        for gid in res.get("uids", []):
            r = res[gid]
            sym = ids.get(gid, r.get("name", "").upper())
            db.upsert(conn, "gene_info", {"symbol": sym, "gene_id": gid, "name": r.get("description", ""),
                                          "summary": r.get("summary", ""), "short": short_bio(r.get("summary")),
                                          "fetched_at": db.now()}, ["symbol"])
    conn.commit()
    out = {}
    if not symbols:
        return out
    for r in conn.execute(f"SELECT * FROM gene_info WHERE symbol IN ({','.join('?' * len(symbols))})", symbols):
        out[r["symbol"]] = {"id": r["gene_id"], "name": r["name"] or "", "desc": r["short"] or ""}
    return out
