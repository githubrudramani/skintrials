"""Score a reviewed accuracy audit and write audit/report.md.

    PYTHONPATH=. python scripts/audit_score.py [audit/trials_audit.csv] [audit/samples_audit.csv]
    PYTHONPATH=. python scripts/audit_score.py reviewed.xlsx        # sheets "Trials" and "Samples"

Reviewer columns: ok_* = Y (pipeline right), N (wrong; put the right value in the matching true_* column),
blank or "?" = not reviewed / cannot tell (left out). Estimates for the whole database weight each stratum by
its size (stratified estimator; 95% CI from the stratified variance, Wilson interval within a stratum).
"""
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

YES = {"y", "yes", "1", "true", "t", "✓", "ok", "correct"}
NO = {"n", "no", "0", "false", "f", "✗", "x", "wrong"}


def verdict(v):
    v = str(v or "").strip().lower()
    return True if v in YES else False if v in NO else None


def labels(v, seps=";"):
    """A ';'-separated list (some labels contain commas); stage lists may also use commas."""
    v = str(v or "").strip()
    if v.lower() in ("", "none", "-", "–"):
        return set()
    for sep in seps[1:]:
        v = v.replace(sep, seps[0])
    return {x.strip() for x in v.split(seps[0]) if x.strip()}


# headers of the review spreadsheet (audit_xlsx.py) → CSV column names
ALIASES = {"trial": "id", "sample": "gsm", "series": "gse", "seriestitle": "series_title", "sampletitle": "sample_title",
           "ourstages": "our_stages", "stagesok": "ok_stages", "correctstages": "true_stages",
           "ouragents": "our_agents", "agentsok": "ok_agents", "correctagents": "true_agents",
           "ourimmunosuppressed": "our_immunosuppressed", "immunosuppressedok": "ok_immunosuppressed",
           "correctimmunosuppressed": "true_immunosuppressed", "ourfeatures": "our_features",
           "featuresok": "ok_features", "correctfeatures": "true_features", "ourontopic": "our_on_topic",
           "ontopicok": "ok_on_topic", "ourstate": "our_state", "stateok": "ok_state", "correctstate": "true_state",
           "ourpatient": "our_patient", "patientok": "ok_patient"}


def canon(h):
    h = str(h or "").strip()
    return ALIASES.get(re.sub(r"[^a-z]", "", h.lower()), h.lower())


def wilson(k, n, z=1.96):
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def stratified(rows, field):
    """(estimate, lo, hi, n reviewed, per-stratum dict) for the share of rows with field == Y, weighted by stratum size."""
    by = defaultdict(list)
    size = {}
    for r in rows:
        v = verdict(r.get(field))
        size[r["stratum"]] = size.get(r["stratum"], 0) + float(r.get("weight") or 1)   # N_h = sum of weights drawn
        if v is not None:
            by[r["stratum"]].append(v)
    N = sum(size[h] for h in by)
    if not N:
        return None
    est = var = 0.0
    per = {}
    for h, vs in by.items():
        n_h, k_h = len(vs), sum(vs)
        p = k_h / n_h
        W = size[h] / N
        est += W * p
        fpc = max(0.0, 1 - n_h / size[h]) if size[h] else 0
        pt = (k_h + 1) / (n_h + 2)       # smoothed, so a stratum of all-Y (or all-N) still carries uncertainty
        var += W * W * fpc * pt * (1 - pt) / n_h
        per[h] = (k_h, n_h, *wilson(k_h, n_h))
    se = math.sqrt(var)
    return est, max(0.0, est - 1.96 * se), min(1.0, est + 1.96 * se), sum(len(v) for v in by.values()), per


def per_label(rows, ours_col, ok_col, true_col):
    """Weighted precision and recall for each label of a multi-label field (truth = ours when ok, else true_*)."""
    tp, fp, fn = defaultdict(float), defaultdict(float), defaultdict(float)
    for r in rows:
        v = verdict(r.get(ok_col))
        if v is None:
            continue
        w = float(r.get("weight") or 1)
        ours = labels(r.get(ours_col), ";,")
        truth = ours if v else labels(r.get(true_col), ";,")
        for lab in ours | truth:
            if lab in ours and lab in truth:
                tp[lab] += w
            elif lab in ours:
                fp[lab] += w
            else:
                fn[lab] += w
    out = {}
    for lab in sorted(set(tp) | set(fp) | set(fn)):
        p = tp[lab] / (tp[lab] + fp[lab]) if tp[lab] + fp[lab] else math.nan
        r = tp[lab] / (tp[lab] + fn[lab]) if tp[lab] + fn[lab] else math.nan
        out[lab] = (p, r)
    return out


def read(path):
    path = Path(path)
    if path.suffix.lower() in (".xlsx", ".xlsm"):
        import openpyxl
        wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
        got = {}
        for ws in wb.worksheets:
            it = ws.iter_rows(values_only=True)
            head = [canon(h) for h in next(it)]
            got[ws.title.lower()] = [dict(zip(head, ["" if v is None else v for v in row])) for row in it if any(row)]
        return got
    with open(path, newline="") as f:
        return {path.stem.split("_")[0]: [{canon(k): v for k, v in r.items()} for r in csv.DictReader(f)]}


def pct(x):
    return "–" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{100 * x:.0f}%"


def report(trials, samples):
    L = ["# Accuracy audit", ""]
    if trials:
        L += ["## Trials", "", "| Field | Estimated accuracy (95% CI) | Reviewed |", "|---|---|---|"]
        for f, name in [("ok_on_topic", "On topic"), ("ok_stages", "Stages"), ("ok_agents", "Agents"),
                        ("ok_immunosuppressed", "Immunosuppressed type"), ("ok_features", "High-risk features")]:
            s = stratified(trials, f)
            if s:
                L.append(f"| {name} | {pct(s[0])} ({pct(s[1])}–{pct(s[2])}) | {s[3]} |")
        pl = per_label(trials, "our_stages", "ok_stages", "true_stages")
        if pl:
            L += ["", "Stage tags, weighted to the whole database:", "", "| Stage | Precision | Recall |", "|---|---|---|"]
            L += [f"| {k} | {pct(p)} | {pct(r)} |" for k, (p, r) in pl.items()]
        s = stratified(trials, "ok_stages")
        if s:
            L += ["", "Stages, by stratum:", "", "| Stratum | Correct | 95% CI |", "|---|---|---|"]
            L += [f"| {h} | {k}/{n} | {pct(lo)}–{pct(hi)} |" for h, (k, n, lo, hi) in sorted(s[4].items())]
    if samples:
        s = stratified(samples, "ok_state")
        L += ["", "## GEO samples", ""]
        if s:
            L += [f"Tissue state correct: **{pct(s[0])}** (95% CI {pct(s[1])}–{pct(s[2])}), {s[3]} samples reviewed.", "",
                  "| Our label | Correct | 95% CI |", "|---|---|---|"]
            L += [f"| {h} | {k}/{n} | {pct(lo)}–{pct(hi)} |" for h, (k, n, lo, hi) in sorted(s[4].items())]
        conf = defaultdict(int)
        for r in samples:
            v = verdict(r.get("ok_state"))
            if v is False and str(r.get("true_state") or "").strip():
                conf[(r["our_state"], str(r["true_state"]).strip())] += 1
        if conf:
            L += ["", "Mislabels (ours → reviewer):", ""]
            L += [f"- {a} → {b}: {n}" for (a, b), n in sorted(conf.items(), key=lambda x: -x[1])]
        pat = [r for r in samples if str(r.get("our_patient") or "").strip()]
        s = stratified(pat, "ok_patient") if pat else None
        if s:
            L += ["", f"Patient pairing correct: **{pct(s[0])}** (95% CI {pct(s[1])}–{pct(s[2])}), {s[3]} samples reviewed."]
    return "\n".join(L) + "\n"


def main():
    args = sys.argv[1:] or ["audit/trials_audit.csv", "audit/samples_audit.csv"]
    got = {}
    for a in args:
        got.update(read(a))
    text = report(got.get("trials", []), got.get("samples", []))
    Path("audit").mkdir(exist_ok=True)
    Path("audit/report.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
