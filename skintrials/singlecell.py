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


# --------------------------------------------------------------------------- readers -> {symbol-ish id: count}
def _features(path: Path) -> list[str]:
    """Gene names from a 10x features/genes.tsv (id, name[, type]); only 'Gene Expression' rows count."""
    names, keep = [], []
    with _open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            names.append(parts[1] if len(parts) > 1 else parts[0])
            keep.append(len(parts) < 3 or parts[2] in ("Gene Expression", ""))
    return [n if k else "" for n, k in zip(names, keep)]


def read_mtx(mtx: Path, features: Path) -> dict[str, float]:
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
    n = nrow if by_row else ncol
    sums = np.zeros(n)
    for chunk in pd.read_csv(mtx, sep=r"\s+", header=None, skiprows=header + 1, chunksize=5_000_000,
                             usecols=[0, 1, 2], dtype={0: np.int64, 1: np.int64, 2: np.float64}):
        idx = (chunk[0] if by_row else chunk[1]).to_numpy() - 1
        sums += np.bincount(idx, weights=chunk[2].to_numpy(), minlength=n)
    if len(names) != n:
        raise ex.Skip(f"{mtx.name}: {n} matrix rows but {len(names)} gene names")
    return _merge(names, sums)


def read_h5(path: Path) -> dict[str, float]:
    import h5py
    with h5py.File(path, "r") as h:
        if "matrix" in h:                                   # Cell Ranger v3+
            g = h["matrix"]
            names = [x.decode() for x in g["features"]["name"][:]]
            if "feature_type" in g["features"]:
                types = [x.decode() for x in g["features"]["feature_type"][:]]
                names = [n if t == "Gene Expression" else "" for n, t in zip(names, types)]
        else:                                               # Cell Ranger v2: one group per genome
            key = next((k for k in h.keys() if "GRCh" in k or "hg" in k.lower()), next(iter(h.keys())))
            g = h[key]
            names = [x.decode() for x in g["gene_names"][:]]
        n = int(g["shape"][0])
        sums = np.zeros(n)
        data, indices = g["data"], g["indices"]
        step = 50_000_000
        for i in range(0, data.shape[0], step):             # in slices, so huge files fit in memory
            sums += np.bincount(indices[i:i + step], weights=data[i:i + step].astype(np.float64), minlength=n)
    return _merge(names, sums)


def read_dense(path: Path) -> dict[str, float]:
    import pandas as pd
    with _open(path) as f:
        first = f.readline()
    sep = "\t" if "\t" in first else ","
    head = [h.strip().strip('"') for h in first.rstrip("\n").split(sep)]
    head_syms = ex._gene_symbols(head[1:200])
    if sum(s is not None for s in head_syms) > 100:          # cells are rows, genes are columns
        total = None
        for chunk in pd.read_csv(path, sep=sep, index_col=0, chunksize=2000):
            s = chunk.select_dtypes("number").sum(axis=0)
            total = s if total is None else total.add(s, fill_value=0)
        return _merge([str(x) for x in total.index], total.to_numpy())
    out: dict[str, float] = {}
    for chunk in pd.read_csv(path, sep=sep, index_col=0, chunksize=2000):   # genes are rows
        s = chunk.select_dtypes("number").sum(axis=1)
        for k, v in zip(s.index.astype(str), s.to_numpy()):
            out[k] = out.get(k, 0.0) + float(v)
    return out


def _merge(names, sums) -> dict[str, float]:
    out: dict[str, float] = {}
    for n, v in zip(names, sums):
        if n:
            out[n] = out.get(n, 0.0) + float(v)
    return out


def _profile(files: list[Path]) -> tuple[dict[str, float], str] | None:
    """Pick the best file set among one sample's files and read it."""
    files = [f for f in files if not SKIP.search(f.name)]
    rank = lambda f: (0 if "filtered" in f.name.lower() else 1, f.name)   # noqa: E731
    h5 = sorted((f for f in files if H5.search(f.name)), key=rank)
    if h5:
        return read_h5(h5[0]), "10x HDF5"
    mtx = sorted((f for f in files if MTX.search(f.name)), key=rank)
    if mtx:
        m = mtx[0]
        stem = MTX.sub("", m.name)
        feats = [f for f in files if FEAT.search(f.name) and FEAT.sub("", f.name) == stem] or \
                [f for f in files if FEAT.search(f.name)]
        if feats:
            return read_mtx(m, sorted(feats, key=rank)[0]), "Matrix Market"
    dense = sorted((f for f in files if DENSE.search(f.name)), key=rank)
    if dense:
        return read_dense(dense[0]), "count table"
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


def load_pseudobulk_panel(gse: str, samples: list[dict]) -> ex.Panel:
    want = [s["gsm"] for s in samples if s.get("state") not in ("model_system", "other_condition", "unknown")]
    if len(want) < 2:
        raise ex.Skip("fewer than 2 labelled samples")
    tmp = Path(tempfile.mkdtemp(prefix=f"sc_{gse}_"))
    profiles, fmt, budget, problems = {}, set(), [0.0], []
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
                profiles[gsm], f = res
                fmt.add(f)
            for p in files:
                p.unlink(missing_ok=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if len(profiles) < 2:
        why = "; ".join(problems[:2]) or "no 10x HDF5, Matrix Market or count-table files found per sample"
        raise ex.Skip(f"single-cell pseudo-bulk not possible ({why})")

    # map ids/names to official symbols, sum duplicates, then log2 CPM per sample
    gsms = sorted(profiles)
    keys = sorted({k for p in profiles.values() for k in p})
    syms = ex._gene_symbols(keys)
    rows: dict[str, int] = {}
    for s in syms:
        if s and s not in rows:
            rows[s] = len(rows)
    if len(rows) < ex.SUPPL_MIN_GENES:
        raise ex.Skip(f"single-cell pseudo-bulk: only {len(rows)} genes recognised")
    counts = np.zeros((len(rows), len(gsms)))
    for j, g in enumerate(gsms):
        prof = profiles[g]
        for k, s in zip(keys, syms):
            if s and k in prof:
                counts[rows[s], j] += prof[k]
    lib = counts.sum(axis=0)
    vals = np.log2(counts / np.where(lib > 0, lib, 1) * 1e6 + 1).astype(np.float32)
    genes = np.array(list(rows))
    order = np.argsort(genes)
    return ex.Panel(gse, gse, f"single-cell, pseudo-bulk ({', '.join(sorted(fmt))})", "singlecell",
                    "log2 CPM, pseudo-bulk of all cells", genes[order], np.array(gsms), vals[order])
