"""List the GEO series whose sample labels the rules cannot settle, for hand-checking into geo_labels.csv.

    PYTHONPATH=. python scripts/label_review.py

Flags, per on-topic series with human tissue samples (series already in geo_labels.csv are skipped):
  unknown     some samples are 'unknown' while others in the series got a stage
  conflict    a sample's title alone points to a different stage than the label it got
                (e.g. title "non-metastatic 12", characteristics "tissue: metastatic tumor")
  one-label   every tissue sample got the same stage although the series' title/summary names others
Writes audit/label_review_series.csv (one row per flagged series) and audit/label_review_samples.csv
(every sample of those series, with the text a reviewer needs).
"""
import csv
import json
from collections import Counter
from pathlib import Path

from skintrials import config, db, geo, site

AXIS = set(site.GEO_STAGE) | {"normal_unspecified", "keratoacanthoma"}


def main():
    conn = db.connect_readonly(config.DB_PATH)
    done = set(geo.load_overrides())
    series = {r["gse"]: r for r in conn.execute("SELECT gse, title, summary, states_present FROM geo_series")}
    flagged, sample_rows = [], []
    for gse, s in series.items():
        if gse in done or not site._dataset_on_topic(db.loads(s["states_present"]), s["title"], s["summary"]):
            continue
        rows = conn.execute("""SELECT ss.gsm, ss.tissue_state, ss.patient_id, ss.labeller, g.title, g.source,
                                      g.characteristics FROM geo_series_samples ss JOIN geo_samples g ON g.gsm = ss.gsm
                               WHERE ss.gse = ?""", (gse,)).fetchall()
        tissue = [r for r in rows if r["tissue_state"] not in ("model_system", "other_condition")]
        if not tissue or not any(r["tissue_state"] in AXIS for r in tissue):
            continue
        states = Counter(r["tissue_state"] for r in tissue)
        flags = []
        if states.get("unknown"):
            flags.append(f"unknown {states['unknown']}/{len(tissue)}")
        conflicts = 0
        for r in tissue:
            by_title = geo.rule_state({"title": r["title"] or "", "source": "", "characteristics": {}})
            if by_title in AXIS and r["tissue_state"] in AXIS and by_title != r["tissue_state"] \
                    and not {by_title, r["tissue_state"]} <= {"sun_exposed", "perilesional"}:
                conflicts += 1
        if conflicts:
            flags.append(f"conflict {conflicts}")
        named = {geo.rule_state({"title": part, "source": "", "characteristics": {}})
                 for part in [s["title"] or ""] + (s["summary"] or "").split(". ")}
        named &= AXIS
        if len([k for k in states if k in AXIS]) == 1 and len(named - set(states)) >= 1 and len(tissue) >= 4:
            flags.append("one-label (series names " + ", ".join(sorted(named - set(states))) + ")")
        if not flags:
            continue
        flagged.append({"gse": gse, "flags": "; ".join(flags), "n": len(rows),
                        "states": ", ".join(f"{k} {v}" for k, v in states.most_common()),
                        "title": s["title"], "summary": " ".join((s["summary"] or "").split())[:1500]})
        for r in rows:
            ch = db.loads(r["characteristics"], {}) or {}
            sample_rows.append({"gse": gse, "gsm": r["gsm"], "state": r["tissue_state"], "patient": r["patient_id"] or "",
                                "labeller": r["labeller"] or "", "title": r["title"], "source": r["source"],
                                "characteristics": "; ".join(f"{k}: {v}" for k, v in ch.items())
                                if isinstance(ch, dict) else json.dumps(ch)})
    out = Path("audit")
    out.mkdir(exist_ok=True)
    for name, rows in (("label_review_series.csv", flagged), ("label_review_samples.csv", sample_rows)):
        with open(out / name, "w", newline="") as f:
            if rows:
                w = csv.DictWriter(f, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
    print(f"{len(flagged)} series flagged, {len(sample_rows)} samples")


if __name__ == "__main__":
    main()
