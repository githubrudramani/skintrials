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


EXPR_VERSION = 13   # bump when loaders improve: datasets skipped by an older version are retried


class Skip(Exception):
    """Dataset can't provide gene-level expression; message says why."""


@dataclass
class Panel:
    key: str            # e.g. "GSE12345" or "GSE12345-GPL570"
    gse: str
    platform: str
    kind: str           # "array" | "rnaseq" | "singlecell" | "celltype" (one cell type of a single-cell set)
    scale: str          # y-axis label
    genes: np.ndarray   # upper-case symbols
    samples: np.ndarray # GSM ids
    values: np.ndarray  # float32 genes x samples
    labels: dict | None = None   # sample id -> [state, patient] when the table itself carries the labels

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


# --------------------------------------------------------------------------- RefSeq accessions
FEATURE_TABLE = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/"
                 "GCF_000001405.40_GRCh38.p14_feature_table.txt.gz")
FEATURE_DIR = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/latest_assembly_versions/"
REFSEQ_RE = re.compile(r"\b([NX][MR]_\d+)")


def refseq_map() -> dict[str, str]:
    """RefSeq transcript accession (no version) -> gene symbol, from NCBI's human annotation."""
    path = CACHE_DIR / "refseq_symbols.json.gz"
    if path.exists():
        return json.loads(gzip.decompress(path.read_bytes()))
    try:
        text = _download(FEATURE_TABLE).decode("utf-8", "replace")
    except FileNotFoundError:   # newer assembly patch: find the feature table in the "latest" folder
        listing = _download(FEATURE_DIR).decode("utf-8", "replace")
        folder = re.findall(r'href="(GCF_000001405[^"/]+)/?"', listing)[-1]
        text = _download(f"{FEATURE_DIR}{folder}/{folder}_feature_table.txt.gz").decode("utf-8", "replace")
    lines = text.splitlines()
    head = lines[0].lstrip("# ").split("\t")
    pa, sy = head.index("product_accession"), head.index("symbol")
    out = {}
    for l in lines[1:]:
        p = l.split("\t")
        if len(p) > sy and p[pa] and p[sy]:
            out.setdefault(p[pa].split(".")[0], p[sy].upper())
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(json.dumps(out).encode()))
    return out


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
        # Affymetrix HuGene/Clariom tables without a symbol column still carry RefSeq accessions
        # (GB_ACC, SPOT_ID.1 ...): map those through NCBI's annotation.
        try:
            rs = refseq_map()
        except Exception as e:
            raise Skip(f"platform has only accession numbers and the RefSeq map failed ({type(e).__name__})") from None
        for r in rows:
            for acc in REFSEQ_RE.findall("\t".join(r[1:])):
                sym = rs.get(acc)
                if sym:
                    mapping[r[0].strip()] = [sym]
                    break
    if not mapping:
        raise Skip("platform table has no gene-symbol column or RefSeq accessions")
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
        if d.get("ensembl"):            # files cached before Ensembl ids were kept are rebuilt
            return d["symbols"], d["aliases"]
    text = _download(NCBI_RNASEQ, {"format": "file", "type": "rnaseq_counts",
                                   "file": HUMAN_ANNOT}).decode("utf-8", "replace")
    lines = text.splitlines()
    head = [h.lower() for h in lines[0].split("\t")]
    gi, si = head.index("geneid"), head.index("symbol")
    ai = head.index("synonyms") if "synonyms" in head else None
    ei = head.index("ensemblgeneid") if "ensemblgeneid" in head else None
    symbols, aliases, ensembl = {}, {}, {}
    for l in lines[1:]:
        p = l.split("\t")
        if len(p) <= si:
            continue
        symbols[p[gi]] = p[si].upper()
        if ei is not None and len(p) > ei and p[ei].startswith("ENSG"):
            ensembl[p[ei]] = p[si].upper()
        if ai is not None and len(p) > ai:
            for a in re.split(r"[|,;]\s*", p[ai]):
                if a and a.upper() != p[si].upper():
                    aliases.setdefault(a.upper(), p[si].upper())
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(json.dumps({"symbols": symbols, "aliases": aliases, "ensembl": ensembl}).encode()))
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


# --------------------------------------------------------------------------- authors' supplementary tables
SUPPL_NAME = re.compile(r"count|tpm|fpkm|rpkm|cpm|express|matrix|normali[sz]ed|abundance|quant|rsem|readcount", re.I)
SUPPL_SKIP = re.compile(r"_RAW\.tar|filelist|\.(bam|bw|bigwig|bed|h5|h5ad|rds|mtx|loom|fastq|zip|tar)(\.gz)?$|barcodes|features",
                        re.I)
SUPPL_MAX_MB = 150
SUPPL_MIN_GENES = 5000   # a real gene x sample table maps thousands of genes


def _norm_key(x) -> str:
    """Lower-case alphanumerics, keeping the meaning of +/- markers ("PanCK+" != "PanCK-")."""
    t = str(x).lower().replace("+", "pos")
    t = re.sub(r"-(?=$|[\s_.|])", "neg", t)
    t = re.sub(r"\b(positive)\b", "pos", re.sub(r"\b(negative)\b", "neg", t))
    return re.sub(r"[^a-z0-9]", "", t)


def _suppl_files(gse: str) -> list[str]:
    html = _download(f"{GEO_FTP}/series/{_stub(gse)}/{gse}/suppl/").decode("utf-8", "replace")
    out = []
    for name, size in re.findall(r'href="([^"?/]+)"[^\n]*?\s([\d.]+[KMG]?)\s*$', html, re.M) or \
            [(n, "") for n in re.findall(r'href="([^"?/]+)"', html)]:
        if not re.search(r"\.(txt|tsv|csv|xlsx?)(\.gz)?$", name, re.I) or SUPPL_SKIP.search(name):
            continue
        mb = float(size[:-1]) * {"K": 1e-3, "M": 1, "G": 1e3}[size[-1]] if size and size[-1] in "KMG" else 0
        if mb <= SUPPL_MAX_MB:
            out.append(name)
    return sorted(out, key=lambda n: (not SUPPL_NAME.search(n), n))


def _read_table(data: bytes, name: str):
    import pandas as pd
    if re.search(r"\.xlsx?$", name, re.I):
        return pd.read_excel(io.BytesIO(data))
    text = data.decode("utf-8", "replace")
    first = text.split("\n", 1)[0]
    sep = "\t" if "\t" in first else ("," if "," in first else r"\s+")
    return pd.read_csv(io.StringIO(text), sep=sep, engine="python" if sep == r"\s+" else "c", comment=None)


def _gene_symbols(ids: list[str]) -> list[str | None]:
    """Map a column of gene ids (symbols, Ensembl ENSG, Entrez numbers or combos) to symbols."""
    symbols, aliases = human_annotation()
    path = CACHE_DIR / "Human.GRCh38.annot.json.gz"
    ens = json.loads(gzip.decompress(path.read_bytes())).get("ensembl", {}) if path.exists() else {}
    known = set(symbols.values())
    out = []
    for raw in ids:
        x = str(raw).strip()
        parts = [p for p in re.split(r"[|_:;,\s]+", x) if p]
        sym = None
        for p in parts:
            p0 = p.split(".")[0]
            if p0.upper().startswith("ENSG"):
                sym = sym or ens.get(p0.upper())
            elif p0.isdigit():
                sym = sym or symbols.get(p0)
            elif p.upper() in known:
                sym = p.upper()
                break
            elif p.upper() in aliases:
                sym = sym or aliases[p.upper()]
        out.append(sym)
    return out


def column_rules(gse: str) -> list[dict]:
    """Rows of geo_columns.csv for one series: file (regex on file names to use, optional),
    column (regex on the header) and title (regex on the sample title; \\1 etc. refer to the column match)."""
    import csv
    from . import config
    path = Path(config.GEO_COLUMNS_FILE)
    if not path.exists():
        return []
    with open(path, newline="") as f:
        return [r for r in csv.DictReader(f) if r["gse"].strip().upper() == gse.upper()]


def _match_columns(headers: list[str], samples: list[dict], gse: str | None = None) -> dict[str, str]:
    """Column header -> GSM, by geo_columns.csv rules first, then GSM id, sample title, source or a
    characteristics value."""
    out, used = {}, set()
    for rule in column_rules(gse) if gse else []:
        for h in headers:
            m = re.fullmatch(rule["column"], str(h).strip())
            if not m or h in out:
                continue
            title_rx = re.compile(m.expand(rule["title"]), re.I)
            hit = [s["gsm"] for s in samples if s["gsm"] not in used and title_rx.search(s.get("title") or "")]
            if len(hit) == 1:
                out[h] = hit[0]
                used.add(hit[0])
    if out:
        return out
    keys = []
    for s in samples:
        cands = {_norm_key(s["gsm"]), _norm_key(s.get("title", "")), _norm_key(s.get("source", "")),
                 _norm_key(s.get("_row", ""))}
        cands |= {_norm_key(v) for v in (s.get("characteristics") or {}).values()}
        keys.append((s["gsm"], {c for c in cands if len(c) >= 2}))
    for h in headers:
        hk = _norm_key(h)
        if len(hk) < 2:
            continue
        exact = [g for g, c in keys if hk in c and g not in used]
        part = [g for g, c in keys if g not in used and any(len(k) >= 4 and (k in hk or hk in k) for k in c)]
        hit = exact if len(exact) == 1 else (part if len(part) == 1 else [])
        if hit:
            out[h] = hit[0]
            used.add(hit[0])
    return out


def _tokens(x) -> set:
    t = str(x).lower().replace("+", " pos ")
    t = re.sub(r"-(?=$|[\s_.|,])", " neg ", t)
    return {str(int(w)) if w.isdigit() else w for w in re.findall(r"[a-z]+|\d+", t)}   # "001" == "1"


def _match_rows(rows_txt: list[str], samples: list[dict]) -> dict[int, str]:
    """Row index -> GSM: exact key match first, then 'every token of the sample title is in the row'."""
    out, used = {}, set()
    for i, txt in enumerate(rows_txt):
        rt, rk = _tokens(txt), {_norm_key(v) for v in txt.split()}
        exact = [s["gsm"] for s in samples if s["gsm"] not in used and
                 ({_norm_key(s["gsm"]), _norm_key(s.get("title", ""))} & rk)]
        sub = [s["gsm"] for s in samples if s["gsm"] not in used and _tokens(s.get("title", "")) and
               _tokens(s.get("title", "")) <= rt]
        hit = exact if len(exact) == 1 else (sub if len(sub) == 1 else [])
        if hit:
            out[i] = hit[0]
            used.add(hit[0])
    return out


def _table_labels(gse: str, df, meta_cols) -> dict[int, str]:
    """Label table rows with the geo_labels.csv patterns for this series, read against 'column: value' text."""
    from . import geo
    rules = geo.load_overrides().get(gse.upper(), [])
    if not rules:
        return {}
    out = {}
    for i in range(len(df)):
        text = "; ".join(f"{c}: {df.iloc[i][c]}" for c in meta_cols)
        for _, rx, state, _ in rules:
            if rx.search(text):
                if state in geo.PAIRABLE:
                    out[i] = state
                break
    return out if len(set(out.values())) >= 2 else {}


_EPI = re.compile(r"pan-?ck\s*(\+|pos)|epitheli|epiderm", re.I)
_DERM = re.compile(r"pan-?ck\s*([-\u2212\u2013]|neg)|strom|\bdermis\b|\bdermal\b", re.I)


def _compartment(text: str) -> str | None:
    """GeoMx-style segment: PanCK+ (epithelium/epidermis) or PanCK- (stroma/dermis)."""
    e, d = bool(_EPI.search(text)), bool(_DERM.search(text))
    return "epidermis" if e and not d else "dermis" if d and not e else None


def split_compartments(panel: Panel, comp: dict) -> list[Panel]:
    """One panel per compartment when a spatial table mixes PanCK+ and PanCK- segments: averaging epidermis
    with dermis would mostly measure how much epithelium each region has."""
    kinds = {c for c in comp.values() if c}
    if kinds != {"epidermis", "dermis"}:
        return [panel]
    out = []
    for c, label in (("epidermis", "PanCK+ epithelium"), ("dermis", "PanCK- stroma")):
        idx = [i for i, sid in enumerate(panel.samples) if comp.get(str(sid)) == c]
        if len(idx) < 2:
            continue
        labels = {k: v for k, v in (panel.labels or {}).items() if comp.get(k) == c} or None
        out.append(Panel(f"{panel.gse}-{c}", panel.gse, f"{panel.platform}, {label}", panel.kind, panel.scale,
                         panel.genes, panel.samples[idx], panel.values[:, idx], labels))
    return out or [panel]


def load_supplementary_panel(gse: str, samples: list[dict]) -> Panel:
    """First panel of load_supplementary_panels (kept for callers that expect one table)."""
    return load_supplementary_panels(gse, samples)[0]


def load_supplementary_panels(gse: str, samples: list[dict]) -> list[Panel]:
    """Gene x sample table from the authors' supplementary files (counts -> log2 CPM; TPM/FPKM -> log2(x+1)).
    Spatial tables with PanCK+ and PanCK- segments come back as two panels (epidermis, dermis)."""
    import pandas as pd
    want0 = [s for s in samples if s.get("state") not in ("model_system", "other_condition", "unknown")] or samples
    files = _suppl_files(gse)
    pick = [r["file"] for r in column_rules(gse) if r.get("file")]
    if pick:      # e.g. one time point of a time series, so each patient appears once per stage
        files = [f for f in files if any(re.search(p, f) for p in pick)] or files
    if not files:
        raise Skip("no usable supplementary table (only raw archives or single-cell files)")
    reasons = []
    for name in files[:4]:
        sample_comp, want = {}, list(want0)          # each file starts from the full sample list
        try:
            data = _download(f"{GEO_FTP}/series/{_stub(gse)}/{gse}/suppl/{name}")
        except FileNotFoundError:
            reasons.append(f"{name}: not found")
            continue
        # any other download error (timeout, 5xx) propagates: it must not be cached as "unusable"
        try:
            df = _read_table(data, name)
        except Exception as e:
            reasons.append(f"{name}: unreadable ({type(e).__name__})")
            continue
        num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
        txt = [c for c in df.columns if c not in num]
        # sideways tables (one row per sample, one column per gene, e.g. GeoMx exports): turn them round
        if len(df.columns) > 1000 and len(df) < 3000:
            hdr_syms = _gene_symbols([str(c) for c in df.columns])
            gene_cols = [c for c, g in zip(df.columns, hdr_syms) if g and c in num]
            meta_cols = [c for c in df.columns if c not in gene_cols]
            if len(gene_cols) > 1000 and meta_cols:
                rows_txt = [" ".join(str(df.iloc[i][c]) for c in meta_cols) for i in range(len(df))]
                row_comp = {i: _compartment(t_) for i, t_ in enumerate(rows_txt)}
                rmap = _match_rows(rows_txt, want)
                if len(rmap) >= max(2, len(want) // 2):
                    idx = sorted(rmap)
                    t = df.iloc[idx][gene_cols].T
                    t.columns = [f"row{i}" for i in idx]
                    t.insert(0, "_gene", [str(x) for x in t.index])
                    df = t.reset_index(drop=True)
                    num = [c for c in df.columns if c != "_gene"]
                    txt = ["_gene"]
                    want = [dict(s_, _row=f"row{i}") for i, s_ in ((i, next(x for x in want if x["gsm"] == rmap[i]))
                                                                    for i in idx)]
                    sample_comp = {rmap[i]: row_comp[i] for i in idx}
                elif _table_labels(gse, df, meta_cols):
                    # rows can't be tied to GSM ids, but each row says its own region: label rows directly
                    lab = _table_labels(gse, df, meta_cols)
                    idx = sorted(lab)
                    t = df.iloc[idx][gene_cols].T
                    syms = _gene_symbols([str(x) for x in t.index])
                    vals = t.to_numpy(dtype=float)
                    ok = np.array([g is not None for g in syms])
                    vals, syms = vals[ok], [g for g in syms if g]
                    finite = vals[np.isfinite(vals)]
                    scale = "authors' values (already log scale)"
                    if finite.size and finite.max() > 50:
                        vals, scale = np.log2(np.clip(vals, 0, None) + 1), "log2(value + 1), authors' table"
                    best = {}
                    means = np.nanmean(vals, axis=1)
                    for i, g in enumerate(syms):
                        if g not in best or means[i] > means[best[g]]:
                            best[g] = i
                    genes = np.array(sorted(best))
                    ids = [f"{gse}_row{i}" for i in idx]
                    panel = Panel(gse, gse, "authors' table (rows labelled from the table)", "rnaseq", scale, genes,
                                  np.array(ids), vals[[best[g] for g in genes]].astype(np.float32),
                                  {f"{gse}_row{i}": [lab[i], None] for i in idx})
                    return split_compartments(panel, {f"{gse}_row{i}": row_comp[i] for i in idx})
                else:
                    cols = ", ".join(str(c) for c in meta_cols[:15])
                    first = " | ".join(f"{c}={df.iloc[0][c]}" for c in meta_cols[:15])[:400]
                    reasons.append(f"{name}: sample x gene table, rows not matched ({len(rmap)} of {len(want)}; "
                                   f"metadata columns: {cols}; first row: {first})")
                    continue
        if not txt and df.index.dtype == object:
            df = df.reset_index(); txt = [df.columns[0]]
        if not txt or len(num) < 2:
            reasons.append(f"{name}: not a gene x sample table"); continue
        named = [c for c in txt if _norm_key(c) in ("genename", "symbol", "genesymbol", "externalgenename", "gene", "hgncsymbol")]
        idcol = named[0] if named else txt[0]
        colmap = _match_columns([str(c) for c in num], want, gse)
        # with geo_columns.csv rules the file may hold only part of the series (e.g. one time point):
        # then every column must be matched instead of half of all samples
        coded = [c for c in num if any(re.fullmatch(r["column"], str(c).strip()) for r in column_rules(gse))]
        need = len(coded) if pick and coded else max(2, len(want) // 2)
        if len(colmap) < max(2, need):
            ex_h = ", ".join(str(c) for c in num[:3])
            ex_t = ", ".join(s.get("title", "") for s in want[:3])
            reasons.append(f"{name}: columns could not be matched to samples ({len(colmap)} of {len(want)}; "
                           f"columns like {ex_h} vs titles like {ex_t})"); continue
        cols = [c for c in num if str(c) in colmap]
        syms = _gene_symbols(df[idcol].tolist())
        if sum(x is not None for x in syms) < SUPPL_MIN_GENES:     # try the other text columns and the index
            plain_rows = str(df.index.dtype).startswith("int") or type(df.index).__name__ == "RangeIndex"
            for alt in [c for c in txt if c != idcol] + ([] if plain_rows else [None]):   # never row numbers
                vals_alt = df.index.tolist() if alt is None else df[alt].tolist()
                cand = _gene_symbols([re.sub(r"^(gene|transcript)[-:]", "", str(v), flags=re.I) for v in vals_alt])
                if sum(x is not None for x in cand) > sum(x is not None for x in syms):
                    syms, idcol = cand, alt
        vals = df[cols].to_numpy(dtype=float)
        ok = np.array([s is not None for s in syms])
        if ok.sum() < SUPPL_MIN_GENES:
            ex_ids = ", ".join(str(v) for v in (df[idcol] if idcol is not None else df.index).tolist()[:3])
            reasons.append(f"{name}: only {ok.sum()} rows mapped to genes (id column {idcol!r}, values like {ex_ids}; "
                           f"text columns {list(txt)[:5]})"); continue
        vals, syms = vals[ok], [s for s in syms if s]
        finite = vals[np.isfinite(vals)]
        sums = np.nansum(vals, axis=0)
        if finite.size and np.allclose(finite, np.round(finite)) and np.median(sums) > 1e5:
            vals, scale = np.log2(vals / sums * 1e6 + 1), "log2 CPM (authors' counts)"
        elif finite.size and finite.max() > 50:
            vals, scale = np.log2(np.clip(vals, 0, None) + 1), "log2(value + 1), authors' table"
        else:
            scale = "authors' values (already log scale)"
        best = {}
        means = np.nanmean(vals, axis=1)
        for i, g in enumerate(syms):
            if g not in best or means[i] > means[best[g]]:
                best[g] = i
        genes = np.array(sorted(best))
        panel = Panel(gse, gse, "authors' table", "rnaseq", scale, genes,
                      np.array([colmap[str(c)] for c in cols]), vals[[best[g] for g in genes]].astype(np.float32))
        return split_compartments(panel, sample_comp) if sample_comp else [panel]
    raise Skip("supplementary tables unusable: " + "; ".join(reasons[:3]))


# --------------------------------------------------------------------------- cache + selection
def _save(p: Panel):
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE_DIR / f"{p.key}.npz", genes=p.genes, samples=p.samples, values=p.values,
                        meta=json.dumps({"key": p.key, "gse": p.gse, "platform": p.platform, "v": EXPR_VERSION,
                                         "kind": p.kind, "scale": p.scale, "labels": p.labels}))


def _load_cached(gse: str) -> list[Panel] | None:
    files = sorted(CACHE_DIR.glob(f"{gse}.npz")) + sorted(CACHE_DIR.glob(f"{gse}-*.npz"))
    skip = CACHE_DIR / f"{gse}.skip"
    if skip.exists():
        ver, _, reason = skip.read_text().partition("\t")
        if ver == f"v{EXPR_VERSION}":
            raise Skip(reason)
        skip.unlink()   # skipped by an older loader: try again
    if not files:
        return None
    out = []
    for f in files:
        z = np.load(f, allow_pickle=False)
        m = json.loads(str(z["meta"]))
        if (m["platform"].startswith("authors' table") and m.get("v", 0) < 12) or \
                (m["kind"] == "singlecell" and m.get("v", 0) < 13):   # single-cell: re-read to split cell types
            for g in files:     # authors' tables cached before compartments were split: read them again
                g.unlink(missing_ok=True)
            return None
        out.append(Panel(m["key"], m["gse"], m["platform"], m["kind"], m["scale"], z["genes"],
                         z["samples"], z["values"], m.get("labels")))
    return out


_MEMO: dict[str, list[Panel]] = {}


def panels_for(gse: str, data_type: str, fetch: bool = True, samples: list[dict] | None = None,
               single_cell: bool = False) -> list[Panel]:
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
        if single_cell:
            from .singlecell import load_pseudobulk_panels
            if samples is None:
                raise Skip("single-cell dataset: sample list needed for pseudo-bulking")
            panels = load_pseudobulk_panels(gse, samples)
        elif "by array" in dt:
            panels = load_array_panels(gse)
        elif "sequencing" in dt:
            try:
                panels = [load_rnaseq_panel(gse)]
            except Skip as first:
                if samples is None:
                    raise
                try:
                    panels = load_supplementary_panels(gse, samples)
                except (Skip, FileNotFoundError) as second:
                    raise Skip(f"{first}; {second}") from None
        else:
            raise Skip(f"not an expression dataset ({data_type})")
    except FileNotFoundError as e:
        e = Skip(f"file not found on GEO: {e}")
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        (CACHE_DIR / f"{gse}.skip").write_text(f"v{EXPR_VERSION}\t{e}")
        raise e from None
    except Skip as e:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        (CACHE_DIR / f"{gse}.skip").write_text(f"v{EXPR_VERSION}\t{e}")  # remember, don't retry every query
        raise
    for p in panels:
        _save(p)
    _MEMO[key] = panels
    return panels


def _mostly_single_cell(conn, gse: str) -> bool:
    rows = conn.execute("""SELECT s.title FROM geo_series_samples ss JOIN geo_samples s ON s.gsm=ss.gsm
                           WHERE ss.gse=? AND ss.tissue_state NOT IN ('model_system','other_condition','unknown')""",
                        (gse,)).fetchall()
    return bool(rows) and sum(bool(SINGLE_CELL.search(r["title"] or "")) for r in rows) > len(rows) / 2


def eligible_series(conn, gses: list[str] | None = None) -> tuple[list, list]:
    """Series worth plotting: >= 2 labelled states, expression data, not a SuperSeries.
    Single-cell series are kept with r["single_cell"] = True; they are pseudo-bulked (singlecell.py)."""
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
        r = dict(r)
        r["single_cell"] = not why and bool(SINGLE_CELL.search(f"{r['title']} {r['summary']}")
                                            or _mostly_single_cell(conn, r["gse"]))
        (skipped.append({"gse": r["gse"], "reason": why}) if why else keep.append(r))
    return keep, skipped


def sample_meta(conn, gse: str) -> list[dict]:
    """Sample titles and fields, used to match the columns of authors' tables to GSM ids."""
    return [{"gsm": r["gsm"], "title": r["title"] or "", "source": r["source"] or "",
             "characteristics": db.loads(r["characteristics"], {}), "state": r["tissue_state"]}
            for r in conn.execute("""SELECT s.gsm, s.title, s.source, s.characteristics, ss.tissue_state
                                     FROM geo_series_samples ss JOIN geo_samples s ON s.gsm=ss.gsm WHERE ss.gse=?""",
                                  (gse,))]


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
            ok += [p.key for p in panels_for(r["gse"], r["data_type"], fetch=True, samples=sample_meta(conn, r["gse"]),
                                             single_cell=r["single_cell"])]
            print(f"  {r['gse']}: cached")
        except Skip as e:
            skipped.append({"gse": r["gse"], "reason": str(e)})
            print(f"  {r['gse']}: skipped ({e})")
        except Exception as e:
            skipped.append({"gse": r["gse"], "reason": f"download failed: {type(e).__name__}"})
            print(f"  {r['gse']}: failed ({type(e).__name__}: {e})")
    return {"cached": ok, "skipped": skipped}
