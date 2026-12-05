"""Export compact JSON for the static website (site/index.html).

    python -m skintrials export-site            -> site/data/site.json + site/data/genes/*.json
"""
import csv
import json
from datetime import date
from pathlib import Path

from . import config, db, genes

# One shared stage axis for trials (tags) and GEO samples (labels)
STAGES = ["SP", "SD", "AK", "SCCis", "cSCC", "ADV"]
TRIAL_STAGE = {"sun_protected": "SP", "sun_damaged_field": "SD", "actinic_keratosis": "AK",
               "cscc_in_situ": "SCCis", "cscc_invasive": "cSCC", "cscc_advanced": "ADV"}
GEO_STAGE = {"sun_protected": "SP", "sun_exposed": "SD", "perilesional": "SD", "actinic_keratosis": "AK",
             "cscc_in_situ": "SCCis", "cscc_invasive": "cSCC", "cscc_metastatic": "ADV"}


def _trials(conn):
    out = []
    for r in conn.execute("""SELECT t.nct_id, t.title, t.status, t.phases, t.start_date, t.sponsor,
            t.enrollment, t.has_results, g.tissue_states, g.intervention_classes, g.drugs, g.setting,
            g.immunosuppressed_population, g.one_line_summary,
            (SELECT count(*) FROM trial_papers tp WHERE tp.nct_id=t.nct_id) AS np
            FROM trials t LEFT JOIN tags g ON g.entity_type='trial' AND g.entity_id=t.nct_id
            ORDER BY t.last_update DESC"""):
        out.append({
            "id": r["nct_id"], "t": r["title"], "s": r["status"],
            "ph": "/".join(p.replace("PHASE", "") for p in db.loads(r["phases"])) or "–",
            "y": (r["start_date"] or "")[:4], "sp": r["sponsor"], "n": r["enrollment"],
            "res": bool(r["has_results"]), "np": r["np"],
            "st": sorted({TRIAL_STAGE[s] for s in db.loads(r["tissue_states"]) if s in TRIAL_STAGE},
                         key=STAGES.index),
            "ic": db.loads(r["intervention_classes"]), "d": db.loads(r["drugs"]), "set": r["setting"],
            "imm": bool(r["immunosuppressed_population"]), "sum": r["one_line_summary"],
        })
    return out


def _datasets(conn):
    out = []
    for r in conn.execute("SELECT * FROM geo_series ORDER BY n_paired_patients DESC, max_states_per_patient DESC"):
        patients = db.loads(r["patients"], {})
        out.append({
            "id": r["gse"], "t": r["title"], "type": r["data_type"], "n": r["n_samples"], "y": (r["pub_date"] or "")[:4],
            "states": db.loads(r["states_present"]), "paired": r["n_paired_patients"],
            "maxs": r["max_states_per_patient"], "combos": db.loads(r["combos"], {}),
            "pp": {p: s for p, s in patients.items() if len(s) >= 2},   # paired patients only, for matching
            "sub": db.loads(r["subseries"]), "note": r["design_note"] or "", "pm": db.loads(r["pubmed_ids"]),
        })
    return out


def _stage_counts(trials, datasets, conn):
    c = {s: {"trials": 0, "datasets": 0, "samples": 0} for s in STAGES}
    for t in trials:
        for s in t["st"]:
            c[s]["trials"] += 1
    for d in datasets:
        if d["sub"]:
            continue
        for s in {GEO_STAGE[x] for x in d["states"] if x in GEO_STAGE}:
            c[s]["datasets"] += 1
    for r in conn.execute("""SELECT ss.tissue_state, count(DISTINCT ss.gsm) n FROM geo_series_samples ss
                             GROUP BY ss.tissue_state"""):
        if r["tissue_state"] in GEO_STAGE:
            c[GEO_STAGE[r["tissue_state"]]]["samples"] += r["n"]
    return c


def export_site(conn, out_dir: str | Path = "site/data", gene_list: list[str] | None = None,
                fetch: bool = True, sample: bool = False) -> dict:
    out_dir = Path(out_dir)
    gene_dir = out_dir / ("sample-genes" if sample else "genes")
    gene_dir.mkdir(parents=True, exist_ok=True)
    trials, datasets = _trials(conn), _datasets(conn)
    one = lambda q: conn.execute(q).fetchone()[0]  # noqa: E731
    made = []
    for g in gene_list if gene_list is not None else config.SITE_GENES:
        res = genes.gene_expression(conn, g, fetch=fetch, out_dir=gene_dir)
        if not res.get("found"):
            continue
        panels = []
        for d in res["datasets"]:
            panels.append({"key": d["dataset"], "platform": d["platform"], "scale": d["scale"],
                           "kw": d["kruskal_p"], "pp": d["n_paired_patients"], "paired": d["paired"]})
        # raw points from the CSV the gene run wrote
        recs = {}
        with open(res["csv"]) as f:
            for row in csv.DictReader(f):
                recs.setdefault(row["dataset"], []).append(
                    [row["stage"], float(row["value"]), row["patient_id"] or None, row["gsm"]])
        for p in panels:
            p["recs"] = recs.get(p["key"], [])
        (gene_dir / f"{res['gene']}.json").write_text(json.dumps(
            {"gene": res["gene"], "panels": panels, "skipped": res["skipped"], "sample": sample}))
        made.append(res["gene"])
        for ext in ("png", "csv"):  # keep the folder small; JSON is enough for the page
            Path(res[ext if ext == "csv" else "plot"]).unlink(missing_ok=True)
    payload = {
        "generated": date.today().isoformat(), "sample": sample,
        "counts": {"trials": len(trials), "papers": one("SELECT count(*) FROM papers"),
                   "datasets": len(datasets),
                   "paired_datasets": sum(1 for d in datasets if d["paired"] and not d["sub"]),
                   "samples": one("SELECT count(*) FROM geo_samples")},
        "last_sync": {k: db.get_state(conn, k) for k in ("ctgov_last_sync", "pubmed_last_sync", "geo_last_sync")},
        "stage_counts": _stage_counts(trials, datasets, conn),
        "trials": trials, "datasets": datasets, "genes": made,
    }
    name = "sample.json" if sample else "site.json"
    (out_dir / name).write_text(json.dumps(payload, separators=(",", ":")))
    return {"file": str(out_dir / name), "trials": len(trials), "datasets": len(datasets), "genes": made}
