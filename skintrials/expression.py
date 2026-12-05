"""Gene-level expression matrices for the labelled GEO datasets.

Sources (both free, no login):
  * Microarrays: the GEO series matrix (processed values) + the platform's probe->gene table.
  * Bulk RNA-seq: NCBI's own re-processed counts for GEO (TPM, GRCh38), available for most
    human RNA-seq series with raw data in SRA. Series without them are skipped with a reason.
Single-cell series and copy-number / methylation platforms are skipped.

Each dataset panel (one series x one platform) is cached as a compressed .npz:
genes x samples, log2 scale. Later gene look-ups read only the cache.
"""
import gzip
import io
import json
import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import requests

from . import db
from .net import get

CACHE_DIR = Path(os.environ.get("SKINTRIALS_CACHE", "expr_cache"))
GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo"
NCBI_RNASEQ = "https://www.ncbi.nlm.nih.gov/geo/download/"
HUMAN_ANNOT = "Human.GRCh38.p13.annot.tsv.gz"

SINGLE_CELL = re.compile(r"single[- ]cell|scRNA|snRNA|10x genomics|chromium|drop-?seq", re.I)
DNA_MOLECULE = re.compile(r"genomic dna|\bdna\b", re.I)


class Skip(Exception):
    """Dataset can't provide gene-level expression; message says why."""


@dataclass
class Panel:
    key: str            # e.g. "GSE12345" or "GSE12345-GPL570"
    gse: str
    platform: str
    kind: str           # "array" | "rnaseq"
    scale: str          # y-axis label
    genes: np.ndarray   # upper-case symbols
    samples: np.ndarray # GSM ids
    values: np.ndarray  # float32 genes x samples

    def row(self, gene: str) -> np.ndarray | None:
        """Look a gene up by symbol, then through NCBI aliases (both directions)."""
        if not hasattr(self, "_index"):
            self._index = {g: i for i, g in enumerate(self.genes.tolist())}
        for cand in candidates(gene):
            i = self._index.get(cand)
            if i is not None:
                return self.values[i]
        return None


_ALIASES: dict | None = None
_REVERSE: dict = {}
_OFFICIAL: set = set()
_ALIAS_DIR = None


def _alias_maps():
    """alias -> official, official -> [aliases], and the set of official symbols (NCBI human annotation)."""
    global _ALIASES, _REVERSE, _OFFICIAL, _ALIAS_DIR
    if _ALIASES is None or _ALIAS_DIR != CACHE_DIR:
        _ALIAS_DIR = CACHE_DIR
        path = CACHE_DIR / "Human.GRCh38.annot.json.gz"
        d = json.loads(gzip.decompress(path.read_bytes())) if path.exists() else {"aliases": {}, "symbols": {}}
        _OFFICIAL = set(d["symbols"].values())
        # an alias that is some other gene's official symbol is ambiguous: never follow it
        _ALIASES = {a: o for a, o in d["aliases"].items() if a not in _OFFICIAL}
        _REVERSE = {}
        for a, o in _ALIASES.items():
            _REVERSE.setdefault(o, []).append(a)
    return _ALIASES, _REVERSE, _OFFICIAL


def candidates(gene: str) -> list[str]:
    """The symbol itself, its official symbol if it is an alias, then that gene's other names."""
    g = gene.strip().upper()
    aliases, reverse, official = _alias_maps()
    sym = g if (g in official or g not in aliases) else aliases[g]
    return list(dict.fromkeys([g, sym, *reverse.get(sym, [])]))


def _stub(acc: str) -> str:
    """GSE108008 -> GSE108nnn, GPL570 -> GPLnnn (GEO's folder scheme)."""
    prefix, num = acc[:3], acc[3:]
    return f"{prefix}{num[:-3]}nnn"


def _download(url: str, params: dict | None = None) -> bytes:
    try:
        resp = get(url, params or {}, min_interval=0.35, timeout=300)
    except requests.HTTPError as e:
        if e.response is not None and e.response.status_code == 404:
            raise FileNotFoundError(url) from e
        raise
    data = resp.content
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


# --------------------------------------------------------------------------- platforms
SYMBOL_COLUMNS = ["gene symbol", "gene_symbol", "symbol", "genesymbol", "ilmn_gene", "gene", "gene name"]


def _parse_table(text: str) -> tuple[list[str], list[list[str]]]:
    """Return header + rows from a GEO SOFT/annot platform table."""
    lines = text.splitlines()
    try:
        start = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_begin")) + 1
    except StopIteration:  # plain TSV
        start = next(i for i, l in enumerate(lines) if l and l[0] not in "!#^")
    header = lines[start].split("\t")
    rows = []
    for l in lines[start + 1:]:
        if l.startswith("!platform_table_end"):
            break
        rows.append(l.split("\t"))
    return header, rows


def probe_to_genes(header: list[str], rows: list[list[str]]) -> dict[str, list[str]]:
    low = [h.strip().lower() for h in header]
    mapping: dict[str, list[str]] = {}
    col = next((low.index(c) for c in SYMBOL_COLUMNS if c in low), None)
    if col is not None:
        for r in rows:
            if len(r) > col and r[col].strip() and r[col].strip() not in ("---", "--"):
                syms = [s.strip().upper() for s in re.split(r"\s*///\s*|;", r[col]) if s.strip()]
                mapping[r[0].strip()] = syms
    elif "gene_assignment" in low:  # Affymetrix Gene/Exon ST: "NM_x // SYMBOL // desc /// ..."
        col = low.index("gene_assignment")
        for r in rows:
            if len(r) > col and "//" in r[col]:
                syms = [part.split("//")[1].strip().upper() for part in r[col].split("///") if part.count("//") >= 1]
                syms = [s for s in dict.fromkeys(syms) if s and s != "---"]
                if syms:
                    mapping[r[0].strip()] = syms
    if not mapping:
        raise Skip("platform table has no gene-symbol column")
    return mapping


def platform_map(gpl: str) -> dict[str, list[str]]:
    path = CACHE_DIR / "platforms" / f"{gpl}.json.gz"
    if path.exists():
        return json.loads(gzip.decompress(path.read_bytes()))
    try:
        text = _download(f"{GEO_FTP}/platforms/{_stub(gpl)}/{gpl}/annot/{gpl}.annot.gz").decode("utf-8", "replace")
    except FileNotFoundError:
        text = _download("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",
                         {"acc": gpl, "targ": "self", "form": "text", "view": "data"}).decode("utf-8", "replace")
    mapping = probe_to_genes(*_parse_table(text))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(json.dumps(mapping).encode()))
    return mapping


# --------------------------------------------------------------------------- arrays
def _series_matrix_files(gse: str) -> list[str]:
    html = _download(f"{GEO_FTP}/series/{_stub(gse)}/{gse}/matrix/").decode("utf-8", "replace")
    return sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', html)))


def parse_series_matrix(text: str) -> tuple[str | None, list[str], list[str], np.ndarray]:
    """-> (platform, sample ids, probe ids, values probes x samples)."""
    gpl, header, probes, vals, in_table = None, None, [], [], False
    for line in text.splitlines():
        if line.startswith("!Series_platform_id"):
            gpl = line.split("\t")[1].strip('"')
        elif line.startswith("!series_matrix_table_begin"):
            in_table = True
        elif line.startswith("!series_matrix_table_end"):
            break
        elif in_table:
            parts = [p.strip('"') for p in line.split("\t")]
            if header is None:
                header = parts[1:]
                continue
            probes.append(parts[0])
            vals.append([float(x) if x not in ("", "null", "NA", "NaN") else np.nan for x in parts[1:]])
    if not header or not vals:
        raise Skip("series matrix has no expression table (processed data only in supplementary files)")
    return gpl, header, probes, np.array(vals, dtype=np.float64)


def to_log2(values: np.ndarray) -> np.ndarray:
    """GEO2R's rule: log2-transform only if the values don't already look logged."""
    v = values[np.isfinite(values)]
    if not v.size:
        return values
    q = np.quantile(v, [0, 0.25, 0.5, 0.75, 0.99, 1.0])
    if q[4] > 100 or (q[5] - q[0] > 50 and q[1] > 0):
        values = values.copy()
        values[values <= 0] = np.nan
        return np.log2(values)
    return values


def collapse_to_genes(probes, values, mapping) -> tuple[np.ndarray, np.ndarray]:
    """Per gene keep the probe with the highest mean expression (common, simple choice)."""
    best: dict[str, tuple[float, int]] = {}
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", RuntimeWarning)
        means = np.nanmean(np.where(np.isfinite(values), values, np.nan), axis=1)
    for i, p in enumerate(probes):
        for g in mapping.get(p, []):
            m = means[i]
            if np.isfinite(m) and (g not in best or m > best[g][0]):
                best[g] = (m, i)
    genes = np.array(sorted(best))
    return genes, values[[best[g][1] for g in genes]]


def load_array_panels(gse: str) -> list[Panel]:
    panels = []
    files = _series_matrix_files(gse)
    if not files:
        raise Skip("no series matrix file")
    for f in files:
        text = _download(f"{GEO_FTP}/series/{_stub(gse)}/{gse}/matrix/{f}").decode("utf-8", "replace")
        gpl, samples, probes, values = parse_series_matrix(text)
        mapping = platform_map(gpl)
        genes, gvals = collapse_to_genes(probes, to_log2(values), mapping)
        if len(genes) < 1000:
            raise Skip(f"{gpl}: only {len(genes)} genes mapped (not a gene-expression platform?)")
        key = gse if len(files) == 1 else f"{gse}-{gpl}"
        panels.append(Panel(key, gse, gpl, "array", "log2 expression", genes, np.array(samples),
                            gvals.astype(np.float32)))
    return panels


# --------------------------------------------------------------------------- RNA-seq
def human_annotation() -> tuple[dict[str, str], dict[str, str]]:
    """NCBI GeneID -> symbol, and alias -> symbol."""
    path = CACHE_DIR / "Human.GRCh38.annot.json.gz"
    if path.exists():
        d = json.loads(gzip.decompress(path.read_bytes()))
        return d["symbols"], d["aliases"]
    text = _download(NCBI_RNASEQ, {"format": "file", "type": "rnaseq_counts",
                                   "file": HUMAN_ANNOT}).decode("utf-8", "replace")
    lines = text.splitlines()
    head = [h.lower() for h in lines[0].split("\t")]
    gi, si = head.index("geneid"), head.index("symbol")
    ai = head.index("synonyms") if "synonyms" in head else None
    symbols, aliases = {}, {}
    for l in lines[1:]:
        p = l.split("\t")
        if len(p) <= si:
            continue
        symbols[p[gi]] = p[si].upper()
        if ai is not None and len(p) > ai:
            for a in re.split(r"[|,;]\s*", p[ai]):
                if a and a.upper() != p[si].upper():
                    aliases.setdefault(a.upper(), p[si].upper())
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(json.dumps({"symbols": symbols, "aliases": aliases}).encode()))
    return symbols, aliases


def load_rnaseq_panel(gse: str) -> Panel:
    try:
        text = _download(NCBI_RNASEQ, {"type": "rnaseq_counts", "acc": gse, "format": "file",
                                       "file": f"{gse}_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz"})
    except FileNotFoundError:
        raise Skip("RNA-seq without NCBI-computed counts (authors' files only)") from None
    lines = text.decode("utf-8", "replace").splitlines()
    samples = lines[0].split("\t")[1:]
    symbols, _ = human_annotation()
    genes, rows = [], []
    for l in lines[1:]:
        p = l.split("\t")
        sym = symbols.get(p[0])
        if sym:
            genes.append(sym)
            rows.append([float(x) if x else np.nan for x in p[1:]])
    global _ALIASES
    _ALIASES = None  # annotation just cached: reload alias maps on next lookup
    vals = np.log2(np.array(rows, dtype=np.float64) + 1)
    order = np.argsort(genes, kind="stable")
    return Panel(gse, gse, "NCBI TPM", "rnaseq", "log2(TPM + 1)", np.array(genes)[order],
                 np.array(samples), vals[order].astype(np.float32))


# --------------------------------------------------------------------------- cache + selection
def _save(p: Panel):
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE_DIR / f"{p.key}.npz", genes=p.genes, samples=p.samples, values=p.values,
                        meta=json.dumps({"key": p.key, "gse": p.gse, "platform": p.platform,
                                         "kind": p.kind, "scale": p.scale}))


def _load_cached(gse: str) -> list[Panel] | None:
    files = sorted(CACHE_DIR.glob(f"{gse}.npz")) + sorted(CACHE_DIR.glob(f"{gse}-GPL*.npz"))
    skip = CACHE_DIR / f"{gse}.skip"
    if skip.exists():
        raise Skip(skip.read_text())
    if not files:
        return None
    out = []
    for f in files:
        z = np.load(f, allow_pickle=False)
        m = json.loads(str(z["meta"]))
        out.append(Panel(m["key"], m["gse"], m["platform"], m["kind"], m["scale"], z["genes"],
                         z["samples"], z["values"]))
    return out


_MEMO: dict[str, list[Panel]] = {}


def panels_for(gse: str, data_type: str, fetch: bool = True) -> list[Panel]:
    key = f"{CACHE_DIR}|{gse}"
    if key in _MEMO:
        return _MEMO[key]
    cached = _load_cached(gse)
    if cached is not None:
        _MEMO[key] = cached
        return cached
    if not fetch:
        raise Skip("not downloaded yet (run `python -m skintrials expr-prefetch`)")
    try:
        dt = (data_type or "").lower()
        if "by array" in dt:
            panels = load_array_panels(gse)
        elif "sequencing" in dt:
            panels = [load_rnaseq_panel(gse)]
        else:
            raise Skip(f"not an expression dataset ({data_type})")
    except FileNotFoundError as e:
        e = Skip(f"file not found on GEO: {e}")
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        (CACHE_DIR / f"{gse}.skip").write_text(str(e))
        raise e from None
    except Skip as e:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        (CACHE_DIR / f"{gse}.skip").write_text(str(e))  # remember, don't retry every query
        raise
    for p in panels:
        _save(p)
    _MEMO[key] = panels
    return panels


def eligible_series(conn, gses: list[str] | None = None) -> tuple[list, list]:
    """Series worth plotting: >= 2 labelled states, expression data, not single-cell, not a SuperSeries."""
    rows = conn.execute("SELECT * FROM geo_series ORDER BY n_paired_patients DESC, n_samples DESC").fetchall()
    keep, skipped = [], []
    for r in rows:
        if gses and r["gse"] not in gses:
            continue
        why = None
        if len(db.loads(r["states_present"])) < 2:
            why = "fewer than 2 labelled tissue states"
        elif db.loads(r["subseries"]):
            why = f"SuperSeries (uses {', '.join(db.loads(r['subseries']))} instead)"
        elif "expression profiling" not in (r["data_type"] or "").lower():
            why = f"not expression data ({r['data_type']})"
        elif SINGLE_CELL.search(f"{r['title']} {r['summary']}"):
            why = "single-cell dataset (needs pseudo-bulking; not supported)"
        (skipped.append({"gse": r["gse"], "reason": why}) if why else keep.append(r))
    return keep, skipped


def sample_labels(conn, gse: str) -> dict[str, tuple[str, str | None]]:
    """gsm -> (tissue_state, patient_id) for RNA samples in this series."""
    out = {}
    for r in conn.execute("""SELECT ss.gsm, ss.tissue_state, ss.patient_id, s.molecule
                             FROM geo_series_samples ss JOIN geo_samples s ON s.gsm=ss.gsm
                             WHERE ss.gse=?""", (gse,)):
        if r["molecule"] and DNA_MOLECULE.search(r["molecule"]):
            continue
        out[r["gsm"]] = (r["tissue_state"], r["patient_id"])
    return out


def prefetch(conn, gses: list[str] | None = None, retry_skipped: bool = False) -> dict:
    if retry_skipped:
        for f in CACHE_DIR.glob("*.skip"):
            f.unlink()
    keep, skipped = eligible_series(conn, gses)
    ok = []
    for r in keep:
        try:
            ok += [p.key for p in panels_for(r["gse"], r["data_type"], fetch=True)]
            print(f"  {r['gse']}: cached")
        except Skip as e:
            skipped.append({"gse": r["gse"], "reason": str(e)})
            print(f"  {r['gse']}: skipped ({e})")
        except Exception as e:
            skipped.append({"gse": r["gse"], "reason": f"download failed: {type(e).__name__}"})
            print(f"  {r['gse']}: failed ({type(e).__name__}: {e})")
    return {"cached": ok, "skipped": skipped}
