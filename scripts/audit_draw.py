"""Draw a reproducible, stratified random sample of trials and GEO samples for a manual accuracy audit.

    PYTHONPATH=. python scripts/audit_draw.py [--trials 100] [--samples 200] [--seed 20261206]

Writes audit/trials_audit.csv and audit/samples_audit.csv. Each row carries the label the pipeline gave
(what is shown on the website, after trial_labels.csv / manual fixes), the context a reviewer needs to
judge it, empty reviewer columns, and the stratum and sampling weight that audit_score.py uses to turn the
reviewed rows into accuracy estimates for the whole database.

Strata
  trials : one stratum per stage, by the most advanced stage a trial is tagged with (SP, SD, AK, SCCis, cSCC,
           ADV), plus "no stage but on topic" and "off topic" (hidden on the site); every trial is in one stratum
  samples: one stratum per tissue state the pipeline assigned; manual labels are left out (already curated);
           within a stratum, series take turns (round robin) so one big series cannot dominate
"""
import argparse
import csv
import json
import random
from collections import defaultdict
from pathlib import Path

from skintrials import config, db, geo, site

TRIAL_COLS = ["row", "id", "link", "title", "conditions", "summary",
              "our_on_topic", "our_stages", "our_agents", "our_immunosuppressed", "our_features",
              "ok_on_topic", "ok_stages", "true_stages", "ok_agents", "true_agents",
              "ok_immunosuppressed", "true_immunosuppressed", "ok_features", "true_features", "reviewer", "notes",
              "stratum", "weight"]
SAMPLE_COLS = ["row", "gsm", "link", "gse", "series_title", "sample_title", "source", "characteristics",
               "our_state", "our_patient",
               "ok_state", "true_state", "ok_patient", "reviewer", "notes",
               "stratum", "weight"]


def _clip(s, n):
    s = " ".join((s or "").split())
    return s if len(s) <= n else s[: n - 1] + "…"


def draw_trials(conn, n, rng):
    trials = site._trials(conn)
    by_id = {t["id"]: t for t in trials}
    extra = {r["nct_id"]: r for r in conn.execute("SELECT nct_id, conditions, brief_summary FROM trials")}
    strata = {s: [] for s in site.STAGES}
    strata["on topic, no stage"], strata["off topic"] = [], []
    for t in trials:
        key = t["st"][-1] if t["st"] else ("on topic, no stage" if t["rel"] else "off topic")
        strata[key].append(t["id"])
    strata = {k: v for k, v in strata.items() if v}
    # equal allocation; strata smaller than their share are taken whole and the rest goes to the others
    quota, left = {}, n
    for name in sorted(strata, key=lambda k: len(strata[k])):
        quota[name] = min(len(strata[name]), left // (len(strata) - len(quota)))
        left -= quota[name]
    rows = []
    for name, ids in strata.items():
        take = rng.sample(ids, quota[name])
        w = len(ids) / len(take) if take else 0
        for i in take:
            t, e = by_id[i], extra.get(i, {})
            rows.append({
                "id": i, "link": t.get("url") or f"https://clinicaltrials.gov/study/{i}",
                "title": t["t"], "conditions": "; ".join(db.loads(e["conditions"]) if e else []),
                "summary": _clip(e["brief_summary"] if e else "", 600),
                "our_on_topic": "yes" if t["rel"] else "no", "our_stages": "; ".join(t["st"]) or "none",
                "our_agents": "; ".join(t.get("ag", [])) or "none",
                "our_immunosuppressed": "; ".join(t.get("imt", [])) or "none",
                "our_features": "; ".join(t.get("hr", [])) or "none",
                "stratum": name, "weight": round(w, 4)})
    return rows, {k: len(v) for k, v in strata.items()}


def draw_samples(conn, n, rng):
    on_topic = {r["gse"] for r in conn.execute("SELECT gse, title, summary, states_present FROM geo_series")
                if site._dataset_on_topic(db.loads(r["states_present"]), r["title"], r["summary"])}
    rows = conn.execute("""SELECT ss.gse, ss.gsm, ss.patient_id, ss.tissue_state, ss.labeller, s.title, s.source,
                                  s.characteristics, g.title AS series_title
                           FROM geo_series_samples ss JOIN geo_samples s ON s.gsm = ss.gsm
                           JOIN geo_series g ON g.gse = ss.gse
                           WHERE coalesce(ss.labeller, '') != 'manual'""").fetchall()
    seen, strata = set(), defaultdict(list)
    for r in sorted(rows, key=lambda r: (r["gsm"], r["gse"])):
        if r["gse"] in on_topic and r["gsm"] not in seen:      # one row per sample (SuperSeries repeat them)
            seen.add(r["gsm"])
            strata[r["tissue_state"] or "unknown"].append(r)
    order = [s for s in geo.TISSUE_STATES if s in strata] + sorted(set(strata) - set(geo.TISSUE_STATES))
    quota, left = {}, n
    for name in sorted(order, key=lambda k: len(strata[k])):
        quota[name] = min(len(strata[name]), left // (len(order) - len(quota)))
        left -= quota[name]
    out = []
    for name in order:
        pool = strata[name][:]
        rng.shuffle(pool)
        # round robin over series: one sample from each series in turn, so a big series cannot dominate
        # a stratum but a stratum that only a few series contribute to still fills its quota
        by_series = defaultdict(list)
        for r in pool:
            by_series[r["gse"]].append(r)
        queues = list(by_series.values())
        rng.shuffle(queues)
        take = []
        while len(take) < quota[name] and any(queues):
            for q in queues:
                if q and len(take) < quota[name]:
                    take.append(q.pop())
        w = len(pool) / len(take) if take else 0
        for r in take:
            ch = db.loads(r["characteristics"], {}) or {}
            out.append({
                "gsm": r["gsm"], "link": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={r['gsm']}",
                "gse": r["gse"], "series_title": _clip(r["series_title"], 160), "sample_title": r["title"],
                "source": r["source"],
                "characteristics": _clip("; ".join(f"{k}: {v}" for k, v in ch.items()) if isinstance(ch, dict)
                                         else json.dumps(ch), 400),
                "our_state": name, "our_patient": r["patient_id"] or "",
                "stratum": name, "weight": round(w, 4)})
    return out, {k: len(v) for k, v in strata.items()}


def write(path, cols, rows, rng):
    rng.shuffle(rows)                       # reviewers should not see the strata in blocks
    for i, r in enumerate(rows, 1):
        r["row"] = i
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trials", type=int, default=100)
    ap.add_argument("--samples", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261206)
    ap.add_argument("--out", default="audit")
    a = ap.parse_args()
    conn = db.connect_readonly(config.DB_PATH)
    rng = random.Random(a.seed)
    trials, tsz = draw_trials(conn, a.trials, rng)
    samples, ssz = draw_samples(conn, a.samples, rng)
    out = Path(a.out)
    write(out / "trials_audit.csv", TRIAL_COLS, trials, rng)
    write(out / "samples_audit.csv", SAMPLE_COLS, samples, rng)
    (out / "strata.json").write_text(json.dumps({"seed": a.seed, "trials": tsz, "samples": ssz,
                                                 "drawn": {"trials": len(trials), "samples": len(samples)}},
                                                indent=1) + "\n")
    print(f"{len(trials)} trials from {sum(tsz.values())} (strata {tsz})")
    print(f"{len(samples)} samples from {sum(ssz.values())} (strata {ssz})")


if __name__ == "__main__":
    main()
