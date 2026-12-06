"""Print a quick sanity report for one cached expression panel: python scripts/check_panel.py GSE326530 GENE ..."""
import sys

import numpy as np

from skintrials import db, expression as ex  # noqa: E402

gse, genes = sys.argv[1], sys.argv[2:]
if genes and genes[0] == "--raw":      # show the head of the authors' supplementary tables
    for name in ex._suppl_files(gse)[:2]:
        df = ex._read_table(ex._download(f"{ex.GEO_FTP}/series/{ex._stub(gse)}/{gse}/suppl/{name}"), name)
        print(name, df.shape, "index:", df.index[:5].tolist())
        print("columns:", list(df.columns[:8]))
        print(df.iloc[:5, :6].to_string())
        print(df.dtypes.iloc[:6].to_string())
    genes = genes[1:]
from skintrials import config
conn = db.connect(config.DB_PATH)
samples = ex.sample_meta(conn, gse)
state = {s["gsm"]: s["state"] for s in samples}
for p in ex.panels_for(gse, "Expression profiling by high throughput sequencing", fetch=False, samples=samples):
    print(p.key, p.platform, p.scale, len(p.genes), "genes", len(p.samples), "samples")
    print("first genes:", list(p.genes[:8]))
    st = np.array([state.get(str(s)) for s in p.samples])
    for g in genes:
        r = p.row(g)
        if r is None:
            print(f"{g}: not in table")
            continue
        out = {k: round(float(np.mean(r[st == k])), 2) for k in sorted(set(st) - {None})}
        print(f"{g}: mean by stage {out}; zeros {int((r == 0).sum())}/{len(r)}")
