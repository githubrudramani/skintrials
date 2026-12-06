"""Pseudo-bulk expression for single-cell / single-nucleus RNA-seq series.

For every labelled sample, the counts of all its cells are summed gene by gene, giving one
"bulk-like" profile per sample, which is then put on a log2 CPM scale. Formats read:

* 10x HDF5 (filtered_feature_bc_matrix.h5; Cell Ranger v2 and v3 layouts)
* Matrix Market trios (matrix.mtx + features.tsv / genes.tsv), streamed so large files fit in memory
* dense gene x cell (or cell x gene) count tables (.csv / .tsv / .txt, optionally gzipped)

Files are looked for in each sample's own GEO folder first, then in the series' _RAW.tar (streamed;
only the members for labelled samples are kept). Downloads go to a temporary folder and are deleted;
only the summed profiles are cached (by expression.py) so this runs once per series.

Caveat shown on the site: a pseudo-bulk profile mixes all cell types, so differences between stages
can come from a change in cell composition as well as from a change inside cells.
"""
import gzip
import json
import re
import shutil
import tarfile
import tempfile
from pathlib import Path

import numpy as np

from . import expression as ex
from .net import session

MAX_FILE_GB = 2.0       # skip any single file bigger than this
MAX_SERIES_GB = 6.0     # and stop downloading a series after this much (keeps the daily run short)
H5 = re.compile(r"\.h5$", re.I)
MTX = re.compile(r"matrix\.mtx(\.gz)?$", re.I)
FEAT = re.compile(r"(features|genes)\.tsv(\.gz)?$", re.I)
DENSE = re.compile(r"(count|umi|matrix|expression|expr|dge|raw).*\.(csv|tsv|txt)(\.gz)?$", re.I)
SKIP = re.compile(r"molecule_info|barcodes|metadata|annotation|cluster|velocyto|loom|spliced|\.bam|atac|peak|fragments", re.I)


def _listing(url: str) -> list[tuple[str, float]]:
    """(file name, size in GB) from a GEO FTP directory page."""
    try:
        html = ex._download(url).decode("utf-8", "replace")
    except FileNotFoundError:
        return []
    out = []
    for line in html.splitlines():
        m = re.search(r'href="([^"?/]+)"', line)
        if not m:
            continue
        s = re.search(r"\s([\d.]+)([KMG])\s*$", line)
        gb = float(s.group(1)) * {"K": 1e-6, "M": 1e-3, "G": 1}[s.group(2)] if s else 0.0
        out.append((m.group(1), gb))
    return out


def _fetch(url: str, dest: Path) -> Path:
    with session().get(url, stream=True, timeout=600) as r:
        if r.status_code == 404:
            raise FileNotFoundError(url)
        r.raise_for_status()
        with open(dest, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    return dest


def _open(path: Path):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path, "rt")


# --------------------------------------------------------------------------- readers
# Each reader is a Source: gene names plus a way to stream the non-zero counts as (gene, cell, value)
# chunks. Streaming twice (once to type the cells, once to sum per cell type) keeps memory small.
class Source:
    def __init__(self, names, n_cells, chunks, fmt):
        self.names, self.n_cells, self._chunks, self.fmt = names, n_cells, chunks, fmt

    def chunks(self):
        return self._chunks()


def _features(path: Path) -> list[str]:
    """Gene names from a 10x features/genes.tsv (id, name[, type]); only 'Gene Expression' rows count."""
    names, keep = [], []
    with _open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            names.append(parts[1] if len(parts) > 1 else parts[0])
            keep.append(len(parts) < 3 or parts[2] in ("Gene Expression", ""))
    return [n if k else "" for n, k in zip(names, keep)]


def read_mtx(mtx: Path, features: Path) -> Source:
    import pandas as pd
    names = _features(features)
    with _open(mtx) as f:
        header = 0
        line = f.readline()
        while line.startswith("%"):
            header += 1
            line = f.readline()
        nrow, ncol, _ = (int(x) for x in line.split()[:3])
    by_row = nrow == len(names) or ncol != len(names)     # 10x: genes are rows; some authors transpose
    if (nrow if by_row else ncol) != len(names):
        raise ex.Skip(f"{mtx.name}: matrix size does not match {len(names)} gene names")

    def chunks():
        for c in pd.read_csv(mtx, sep=r"\s+", header=None, skiprows=header + 1, chunksize=5_000_000,
                             usecols=[0, 1, 2], dtype={0: np.int64, 1: np.int64, 2: np.float64}):
            r, k = c[0].to_numpy() - 1, c[1].to_numpy() - 1
            yield (r, k, c[2].to_numpy()) if by_row else (k, r, c[2].to_numpy())
    return Source(names, ncol if by_row else nrow, chunks, "Matrix Market")


def read_h5(path: Path) -> Source:
    import h5py
    with h5py.File(path, "r") as h:
        if "matrix" in h:                                   # Cell Ranger v3+
            g = "matrix"
            names = [x.decode() for x in h[g]["features"]["name"][:]]
            if "feature_type" in h[g]["features"]:
                types = [x.decode() for x in h[g]["features"]["feature_type"][:]]
                names = [n if t == "Gene Expression" else "" for n, t in zip(names, types)]
        else:                                               # Cell Ranger v2: one group per genome
            g = next((k for k in h.keys() if "GRCh" in k or "hg" in k.lower()), next(iter(h.keys())))
            names = [x.decode() for x in h[g]["gene_names"][:]]
        n_cells = int(h[g]["shape"][1])

    def chunks():
        with h5py.File(path, "r") as h:
            indptr = h[g]["indptr"][:]
            step = 20_000                                   # cells per slice
            for c0 in range(0, n_cells, step):
                c1 = min(n_cells, c0 + step)
                a, b = int(indptr[c0]), int(indptr[c1])
                cells = np.repeat(np.arange(c0, c1), np.diff(indptr[c0:c1 + 1]))
                yield h[g]["indices"][a:b].astype(np.int64), cells, h[g]["data"][a:b].astype(np.float64)
    return Source(names, n_cells, chunks, "10x HDF5")


def read_dense(path: Path) -> Source:
    import pandas as pd
    with _open(path) as f:
        first = f.readline()
    sep = "\t" if "\t" in first else ","
    head = [h.strip().strip('"') for h in first.rstrip("\n").split(sep)]
    cells_are_rows = sum(x is not None for x in ex._gene_symbols(head[1:200])) > 100
    if cells_are_rows:                                      # cells x genes
        names = head[1:]
        n_cells = sum(1 for _ in _open(path)) - 1
    else:                                                   # genes x cells
        names = [str(x) for x in pd.read_csv(path, sep=sep, usecols=[0]).iloc[:, 0]]
        n_cells = pd.read_csv(path, sep=sep, index_col=0, nrows=1).select_dtypes("number").shape[1]

    def chunks():
        off = 0
        for c in pd.read_csv(path, sep=sep, index_col=0, chunksize=2000):
            m = c.select_dtypes("number").to_numpy(dtype=np.float64)
            r, k = np.nonzero(m)
            if cells_are_rows:
                yield k, r + off, m[r, k]
            else:
                yield r + off, k, m[r, k]
            off += len(c)
    return Source(names, n_cells, chunks, "count table")


# --------------------------------------------------------------------------- cell types
# Broad skin cell types and their canonical markers. Each cell gets the type whose markers it expresses
# most (mean log1p counts per 10k), if that score is >= MIN_SCORE and beats the runner-up by >= MIN_MARGIN;
# otherwise it stays "unassigned". This is marker scoring, not clustering: good for the major lineages,
# not for subtypes (e.g. CAF subsets, T-cell states).
CELL_TYPES = {
    "keratinocytes": ["KRT5", "KRT14", "KRT1", "KRT10", "KRT6A", "KRT16", "KRT17", "SFN"],
    "fibroblasts": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "pericytes / smooth muscle": ["RGS5", "ACTA2", "TAGLN", "MYH11"],
    "T / NK cells": ["CD3D", "CD3E", "CD2", "NKG7", "GNLY", "CCL5"],
    "B / plasma cells": ["MS4A1", "CD79A", "MZB1", "JCHAIN"],
    "myeloid": ["LYZ", "CD68", "AIF1", "C1QA", "C1QB", "CD14"],
    "mast cells": ["TPSAB1", "TPSB2", "CPA3"],
    "melanocytes": ["PMEL", "MLANA", "TYRP1", "DCT"],
}
TYPES = list(CELL_TYPES) + ["unassigned"]
PANEL_TYPES = ["keratinocytes", "fibroblasts", "T / NK cells", "myeloid", "endothelial"]
MIN_SCORE, MIN_MARGIN, MIN_UMI, MIN_CELLS = 0.5, 0.2, 200, 20


def summarise(src: Source) -> dict:
    """-> {"names", "total" (genes), "by_type" (genes x TYPES), "cells" {type: n}} for one sample."""
    syms = ex._gene_symbols(src.names)
    flat = [(t, g) for t, gs in CELL_TYPES.items() for g in gs]       # each marker belongs to one type
    pos = {g: m for m, (t, g) in enumerate(flat)}
    row_marker = np.array([pos.get(s_, -1) if s_ else -1 for s_ in syms])
    present = set(row_marker[row_marker >= 0].tolist())
    n, M = src.n_cells, len(flat)
    lib = np.zeros(n)
    mk = np.zeros(M * n)
    for r, c, v in src.chunks():                            # pass 1: library sizes and marker counts
        lib += np.bincount(c, weights=v, minlength=n)[:n]
        m = row_marker[r]
        hit = m >= 0
        if hit.any():
            mk += np.bincount(m[hit] * n + c[hit], weights=v[hit], minlength=M * n)[:M * n]
    mk = mk.reshape(M, n)
    norm = np.log1p(mk / np.where(lib > 0, lib, 1) * 1e4)
    scores = np.full((len(CELL_TYPES), n), -1.0)
    for ti, (t, gs) in enumerate(CELL_TYPES.items()):
        ms = [m for m, (tt, g) in enumerate(flat) if tt == t and m in present]
        if len(ms) >= 2:                                    # need at least 2 of its markers measured
            scores[ti] = norm[ms].mean(axis=0)
    order = np.sort(scores, axis=0)
    best, top, second = scores.argmax(axis=0), order[-1], order[-2]
    unassigned = len(TYPES) - 1
    ctype = np.where((top >= MIN_SCORE) & (top - second >= MIN_MARGIN) & (lib >= MIN_UMI), best, unassigned)
    G, T = len(src.names), len(TYPES)
    acc = np.zeros(G * T)
    for r, c, v in src.chunks():                            # pass 2: counts per gene and cell type
        acc += np.bincount(r * T + ctype[c], weights=v, minlength=G * T)[:G * T]
    by_type = acc.reshape(G, T)
    return {"names": src.names, "total": by_type.sum(axis=1), "by_type": by_type,
            "cells": {t: int((ctype == i).sum()) for i, t in enumerate(TYPES)}, "fmt": src.fmt}


def _profile(files: list[Path]) -> dict | None:
    """Pick the best file set among one sample's files and summarise it."""
    files = [f for f in files if not SKIP.search(f.name)]
    rank = lambda f: (0 if "filtered" in f.name.lower() else 1, f.name)   # noqa: E731
    h5 = sorted((f for f in files if H5.search(f.name)), key=rank)
    if h5:
        return summarise(read_h5(h5[0]))
    mtx = sorted((f for f in files if MTX.search(f.name)), key=rank)
    if mtx:
        m = mtx[0]
        stem = MTX.sub("", m.name)
        feats = [f for f in files if FEAT.search(f.name) and FEAT.sub("", f.name) == stem] or \
                [f for f in files if FEAT.search(f.name)]
        if feats:
            return summarise(read_mtx(m, sorted(feats, key=rank)[0]))
    dense = sorted((f for f in files if DENSE.search(f.name)), key=rank)
    if dense:
        return summarise(read_dense(dense[0]))
    return None


# --------------------------------------------------------------------------- file discovery
def _wanted_name(name: str) -> bool:
    return bool((H5.search(name) or MTX.search(name) or FEAT.search(name) or DENSE.search(name)) and not SKIP.search(name))


def _per_sample_files(gsm: str, tmp: Path, budget: list) -> list[Path]:
    url = f"{ex.GEO_FTP}/samples/{gsm[:-3]}nnn/{gsm}/suppl/"
    out = []
    for name, gb in _listing(url):
        if not _wanted_name(name) or gb > MAX_FILE_GB:
            continue
        if budget[0] + gb > MAX_SERIES_GB:
            raise ex.Skip(f"single-cell files exceed {MAX_SERIES_GB:.0f} GB")
        budget[0] += gb
        out.append(_fetch(url + name, tmp / name))
    return out


def _from_raw_tar(gse: str, gsms: set, tmp: Path) -> dict[str, list[Path]]:
    """Stream the series' _RAW.tar and keep only single-cell matrices of the labelled samples."""
    url = f"{ex.GEO_FTP}/series/{ex._stub(gse)}/{gse}/suppl/"
    tars = [(n, gb) for n, gb in _listing(url) if n.endswith("_RAW.tar")]
    if not tars:
        return {}
    name, gb = tars[0]
    if gb > MAX_SERIES_GB:
        raise ex.Skip(f"{name} is {gb:.1f} GB (limit {MAX_SERIES_GB:.0f} GB)")
    out: dict[str, list[Path]] = {}
    with session().get(url + name, stream=True, timeout=1200) as r:
        r.raise_for_status()
        r.raw.decode_content = True
        with tarfile.open(fileobj=r.raw, mode="r|*") as tf:
            for m in tf:
                gsm = m.name.split("/")[-1].split("_")[0]
                if not m.isfile() or gsm not in gsms or not _wanted_name(m.name) or m.size > MAX_FILE_GB * 1e9:
                    continue
                dest = tmp / Path(m.name).name
                with tf.extractfile(m) as src, open(dest, "wb") as f:
                    shutil.copyfileobj(src, f, 1 << 20)
                out.setdefault(gsm, []).append(dest)
    return out


def _log_cpm(counts: np.ndarray) -> np.ndarray:
    lib = counts.sum(axis=0)
    return np.log2(counts / np.where(lib > 0, lib, 1) * 1e6 + 1).astype(np.float32)


def load_pseudobulk_panels(gse: str, samples: list[dict]) -> list[ex.Panel]:
    """Whole-sample pseudo-bulk panel, plus one panel per major cell type (samples with >= MIN_CELLS cells
    of that type). The cell counts per sample are saved to <gse>.cells.json for the site."""
    want = [s["gsm"] for s in samples if s.get("state") not in ("model_system", "other_condition", "unknown")]
    if len(want) < 2:
        raise ex.Skip("fewer than 2 labelled samples")
    tmp = Path(tempfile.mkdtemp(prefix=f"sc_{gse}_"))
    profiles, budget, problems = {}, [0.0], []
    try:
        per = {}
        for gsm in want:
            d = tmp / gsm
            d.mkdir()
            files = _per_sample_files(gsm, d, budget)
            if files:
                per[gsm] = files
        if len(per) < len(want):
            for gsm, files in _from_raw_tar(gse, set(want) - set(per), tmp).items():
                per.setdefault(gsm, files)
        for gsm, files in per.items():
            try:
                res = _profile(files)
            except ex.Skip as e:
                problems.append(str(e))
                continue
            if res:
                profiles[gsm] = res
            for p in files:
                p.unlink(missing_ok=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if len(profiles) < 2:
        why = "; ".join(problems[:2]) or "no 10x HDF5, Matrix Market or count-table files found per sample"
        raise ex.Skip(f"single-cell pseudo-bulk not possible ({why})")

    # one gene index across samples (official symbols, duplicates summed)
    gsms = sorted(profiles)
    rows: dict[str, int] = {}
    maps = {}
    for g in gsms:
        syms = ex._gene_symbols(profiles[g]["names"])
        maps[g] = syms
        for s_ in syms:
            if s_ and s_ not in rows:
                rows[s_] = len(rows)
    if len(rows) < ex.SUPPL_MIN_GENES:
        raise ex.Skip(f"single-cell pseudo-bulk: only {len(rows)} genes recognised")
    T = len(TYPES)
    counts = np.zeros((len(rows), len(gsms), T))
    for j, g in enumerate(gsms):
        idx = np.array([rows[s_] if s_ else -1 for s_ in maps[g]])
        ok = idx >= 0
        np.add.at(counts[:, j, :], idx[ok], profiles[g]["by_type"][ok])
    genes = np.array(list(rows))
    order = np.argsort(genes)
    fmt = ", ".join(sorted({profiles[g]["fmt"] for g in gsms}))
    cells = {g: profiles[g]["cells"] for g in gsms}
    ex.CACHE_DIR.mkdir(parents=True, exist_ok=True)
    (ex.CACHE_DIR / f"{gse}.cells.json").write_text(json.dumps(cells))
    out = [ex.Panel(gse, gse, f"single-cell, pseudo-bulk of all cells ({fmt})", "singlecell",
                    "log2 CPM, pseudo-bulk of all cells", genes[order], np.array(gsms),
                    _log_cpm(counts.sum(axis=2))[order])]
    for t in PANEL_TYPES:
        ti = TYPES.index(t)
        keep = [j for j, g in enumerate(gsms) if cells[g].get(t, 0) >= MIN_CELLS]
        if len(keep) < 2:
            continue
        slug = {"T / NK cells": "tnk"}.get(t, re.sub(r"[^a-z]+", "", t.lower()))
        n_cells = sum(cells[gsms[j]][t] for j in keep)
        out.append(ex.Panel(f"{gse}-{slug}", gse, f"single-cell, {t} only ({n_cells:,} cells, marker-typed)",
                            "celltype", f"log2 CPM, pseudo-bulk of {t}", genes[order],
                            np.array([gsms[j] for j in keep]), _log_cpm(counts[:, keep, ti])[order]))
    return out


def load_pseudobulk_panel(gse: str, samples: list[dict]) -> ex.Panel:
    """Whole-sample pseudo-bulk only (kept for callers that expect one panel)."""
    return load_pseudobulk_panels(gse, samples)[0]
