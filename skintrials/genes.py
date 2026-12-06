"""Expression of one gene across labelled GEO samples: stats + box plot by stage."""
import csv
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

from . import expression as ex

ORDER = ["sun_protected", "sun_exposed", "perilesional", "normal_unspecified",
         "actinic_keratosis", "cscc_in_situ", "keratoacanthoma", "cscc_invasive", "cscc_metastatic"]
SHORT = {"sun_protected": "SP", "sun_exposed": "SD", "perilesional": "Peri",
         "normal_unspecified": "Normal*", "actinic_keratosis": "AK", "cscc_in_situ": "SCCis", "keratoacanthoma": "KA",
         "cscc_invasive": "cSCC", "cscc_metastatic": "Met"}
# colour = disease tier (one-hue ordinal ramp, validated); the x-axis names the exact stage
TIER = {s: 0 for s in ORDER[:4]} | {"actinic_keratosis": 1, "cscc_in_situ": 2, "keratoacanthoma": 2, "cscc_invasive": 2,
                                     "cscc_metastatic": 3}
TIER_COLORS = ["#6fbdbd", "#2f9a9f", "#18727f", "#0d4a57"]  # validated one-hue ordinal ramp (light)
TIER_NAMES = ["Non-lesional skin", "Actinic keratosis", "Primary cSCC", "Metastatic cSCC"]
INK, INK2, GRID, AXIS = "#0c2454", "#5b6b82", "#e4ebef", "#c3ced6"

PAIRS = [("sun_protected", "sun_exposed"), ("sun_exposed", "actinic_keratosis"),
         ("sun_protected", "actinic_keratosis"), ("actinic_keratosis", "cscc_invasive"),
         ("sun_exposed", "cscc_invasive"), ("sun_protected", "cscc_invasive"),
         ("perilesional", "cscc_invasive"), ("cscc_in_situ", "cscc_invasive"),
         ("cscc_invasive", "cscc_metastatic")]


NONLESIONAL = {"sun_protected", "sun_exposed", "perilesional", "normal_unspecified"}
# (label, higher stage, reference) for the cross-dataset meta-analysis
# SD = chronically sun-exposed skin, including non-lesional sun-exposed skin next to a lesion (perilesional)
SD_STATES = {"sun_exposed", "perilesional"}
COMPARISONS = [("SD vs SP", SD_STATES, {"sun_protected"}),
               ("AK vs SP", {"actinic_keratosis"}, {"sun_protected"}),
               ("AK vs SD", {"actinic_keratosis"}, SD_STATES),
               ("AK vs non-lesional", {"actinic_keratosis"}, NONLESIONAL),
               ("cSCC vs AK", {"cscc_invasive"}, {"actinic_keratosis"}),
               ("cSCC vs SD", {"cscc_invasive"}, SD_STATES),
               ("cSCC vs non-lesional", {"cscc_invasive"}, NONLESIONAL),
               ("cSCC vs KA", {"cscc_invasive"}, {"keratoacanthoma"}),
               ("Met vs cSCC", {"cscc_metastatic"}, {"cscc_invasive"})]


def hedges_g(a, b):
    """Standardised mean difference of b over a (Hedges' small-sample correction) and its variance."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return None
    sp = np.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / (n1 + n2 - 2))
    if not sp > 1e-12:
        return None
    j = 1 - 3 / (4 * (n1 + n2) - 9)
    g = j * (b.mean() - a.mean()) / sp
    return float(g), float((n1 + n2) / (n1 * n2) + g * g / (2 * (n1 + n2))), n1, n2


def random_effects(effects):
    """Random-effects pooling of [(g, var), ...]. tau² by DerSimonian-Laird; the 95% CI and p use the
    Hartung-Knapp-Sidik-Jonkman adjustment (t distribution, k-1 df, never narrower than DL), which keeps
    its error rate with few datasets. With one dataset the result is that dataset's own estimate."""
    from scipy import stats
    g = np.array([e[0] for e in effects], float)
    v = np.array([e[1] for e in effects], float)
    k = len(g)
    if k == 1:
        se = float(np.sqrt(v[0]))
        return {"g": float(g[0]), "lo": float(g[0] - 1.96 * se), "hi": float(g[0] + 1.96 * se),
                "p": float(2 * stats.norm.sf(abs(g[0] / se))), "i2": 0.0, "tau2": 0.0, "weights": [1.0],
                "method": "single dataset"}
    w = 1 / v
    fixed = (w * g).sum() / w.sum()
    q = float((w * (g - fixed) ** 2).sum())
    df = k - 1
    c = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    ws = 1 / (v + tau2)
    mu = float((ws * g).sum() / ws.sum())
    se_dl = float(np.sqrt(1 / ws.sum()))
    q_hk = float((ws * (g - mu) ** 2).sum() / df)
    se = se_dl * np.sqrt(max(1.0, q_hk))
    t = stats.t.ppf(0.975, df)
    p = float(2 * stats.t.sf(abs(mu / se), df))
    i2 = max(0.0, (q - df) / q * 100) if q > 0 else 0.0
    out = {"g": mu, "lo": mu - t * se, "hi": mu + t * se, "p": p, "i2": i2, "tau2": tau2,
           "weights": list(ws / ws.sum()), "method": "random effects (DL tau², HKSJ CI)"}
    if k >= 3:   # 95% prediction interval: where the effect in a new, comparable dataset would likely fall
        half = stats.t.ppf(0.975, k - 2) * np.sqrt(tau2 + se_dl ** 2)
        out["pi"] = (mu - half, mu + half)
    return out


def leave_one_out(effects, keys) -> dict | None:
    """Pool again without each dataset in turn: the range of the pooled g, how often leaving one dataset
    out changes whether the 95% CI excludes 0, and the dataset whose removal moves g most."""
    if len(effects) < 3:
        return None
    full = random_effects(effects)
    sig = full["lo"] > 0 or full["hi"] < 0
    gs, flips, most, shift = [], 0, None, -1.0
    for i in range(len(effects)):
        r = random_effects(effects[:i] + effects[i + 1:])
        gs.append(r["g"])
        flips += (r["lo"] > 0 or r["hi"] < 0) != sig
        if abs(r["g"] - full["g"]) > shift:
            shift, most = abs(r["g"] - full["g"]), keys[i]
    return {"min": round(float(min(gs)), 3), "max": round(float(max(gs)), 3), "flips": int(flips), "most": most}


def effect_size(records, hi_states, ref_states):
    """Hedges' g for one dataset, with patients as the unit:
    - several samples of one patient in one group are averaged (no pseudo-replication);
    - when >= 3 patients have both groups and they make up at least half of each group, the paired
      (matched-groups) form is used on those patients: g from the mean difference over the average SD,
      variance (1/n + g²/2n)·2(1-r), r = correlation of the pairs (Borenstein et al. 2009, ch. 4);
    - otherwise the two-group form on patient means.
    -> dict(g, v, n, n_ref, design) or None."""
    def units(states):
        per = defaultdict(list)
        for x in records:
            if x["state"] in states:
                per[x["patient"] or "gsm:" + x["gsm"]].append(x["value"])
        return {u: float(np.mean(vs)) for u, vs in per.items()}
    a, b = units(ref_states), units(hi_states)
    both = sorted(set(a) & set(b) - {u for u in a if u.startswith("gsm:")})
    if len(both) >= 3 and len(both) >= len(a) / 2 and len(both) >= len(b) / 2:
        xa, xb = np.array([a[u] for u in both]), np.array([b[u] for u in both])
        n = len(both)
        s_av = np.sqrt((xa.var(ddof=1) + xb.var(ddof=1)) / 2)
        if s_av > 1e-12 and xa.std() > 1e-12 and xb.std() > 1e-12:
            r = float(np.clip(np.corrcoef(xa, xb)[0, 1], -0.99, 0.99))
            d = (xb.mean() - xa.mean()) / s_av
            j = 1 - 3 / (4 * (n - 1) - 1)
            g = j * d
            v = j * j * (1 / n + d * d / (2 * n)) * 2 * (1 - r)
            return {"g": float(g), "v": float(v), "n": n, "n_ref": n, "design": f"paired, {n} patients"}
    # patients sampled in both groups would not be independent: use them in one group only (the smaller)
    for u in set(a) & set(b):
        (a if len(a) <= len(b) else b).pop(u)
    r = hedges_g(list(a.values()), list(b.values()))
    if not r:
        return None
    g, v, n1, n2 = r
    return {"g": g, "v": v, "n": n2, "n_ref": n1, "design": "two groups"}


def meta_analysis(panels) -> list[dict]:
    """Per comparison: Hedges' g in every dataset that has both groups (>= 2 patients each; see
    effect_size), pooled with random_effects."""
    out = []
    for label, hi_states, ref_states in COMPARISONS:
        studies = []
        for p in panels:
            r = effect_size(p["records"], hi_states, ref_states)
            if r:
                se = np.sqrt(r["v"])
                ref_present = sorted({x["state"] for x in p["records"] if x["state"] in ref_states})
                studies.append({"key": p["key"], "g": round(r["g"], 3), "lo": round(r["g"] - 1.96 * se, 3),
                                "hi": round(r["g"] + 1.96 * se, 3), "n_ref": r["n_ref"], "n": r["n"],
                                "design": r["design"], "ref": [SHORT.get(x, x) for x in ref_present], "_v": r["v"]})
        if not studies:
            continue
        pooled = random_effects([(s["g"], s["_v"]) for s in studies])
        extra = {}
        if "pi" in pooled:
            extra["pi"] = [round(pooled["pi"][0], 3), round(pooled["pi"][1], 3)]
        loo = leave_one_out([(s["g"], s["_v"]) for s in studies], [s["key"] for s in studies])
        if loo:
            extra["loo"] = loo
        for s, w in zip(studies, pooled["weights"]):
            s["w"] = round(float(w), 3)
            del s["_v"]
        out.append({"comparison": label, "k": len(studies), "g": round(pooled["g"], 3), **extra,
                    "lo": round(pooled["lo"], 3), "hi": round(pooled["hi"], 3),
                    "p": float(f"{pooled['p']:.3g}"), "i2": round(pooled["i2"], 1), "method": pooled["method"],
                    "studies": studies})
    return out


def bh_adjust(pvalues: list) -> list:
    """Benjamini-Hochberg q-values (None stays None)."""
    idx = [i for i, p in enumerate(pvalues) if p is not None]
    m = len(idx)
    q = [None] * len(pvalues)
    if not m:
        return q
    order = sorted(idx, key=lambda i: pvalues[i])
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvalues[i] * m / rank)
        q[i] = float(f"{min(prev, 1.0):.3g}")
    return q


# --------------------------------------------------------------------------- data
def _iter_panels(conn, gses, fetch, skipped):
    """Yield (series row, panel, sample labels) for every plottable dataset panel."""
    keep, sk = ex.eligible_series(conn, gses)
    skipped.extend(sk)
    for r in keep:
        try:
            loaded = ex.panels_for(r["gse"], r["data_type"], fetch=fetch, samples=ex.sample_meta(conn, r["gse"]),
                                   single_cell=r.get("single_cell", False))
        except ex.Skip as e:
            skipped.append({"gse": r["gse"], "reason": str(e)})
            continue
        except Exception as e:
            skipped.append({"gse": r["gse"], "reason": f"download failed: {type(e).__name__}: {e}"})
            continue
        labels = ex.sample_labels(conn, r["gse"])
        for p in loaded:
            yield r, p, ({**labels, **{k: tuple(v) for k, v in p.labels.items()}} if p.labels else labels)


def _labelled(p, labels, states):
    """Column indices of samples with a usable stage label -> (index, gsm, stage, patient)."""
    out = []
    for j, gsm in enumerate(p.samples):
        st, pid = labels.get(str(gsm), (None, None))
        if st in ORDER and (not states or st in states):
            out.append((j, str(gsm), st, pid))
    return out


def _panel(r, p, recs, skipped, scale=None, **extra):
    if len({x["state"] for x in recs}) < 2:
        skipped.append({"gse": p.key, "reason": "fewer than 2 stages after filtering"})
        return None
    return {"key": p.key, "gse": r["gse"], "platform": p.platform, "kind": p.kind,
            "scale": scale or p.scale, "title": r["title"], "records": recs, **extra}


def collect(conn, gene: str, gses=None, states=None, fetch=True):
    panels, skipped = [], []
    for r, p, labels in _iter_panels(conn, gses, fetch, skipped):
        row = p.row(gene)
        if row is None:
            skipped.append({"gse": p.key, "reason": f"{gene} not measured on {p.platform}"})
            continue
        recs = [{"gsm": gsm, "state": st, "patient": pid, "value": float(row[j])}
                for j, gsm, st, pid in _labelled(p, labels, states) if math.isfinite(float(row[j]))]
        panel = _panel(r, p, recs, skipped)
        if panel:
            panels.append(panel)
    return panels, skipped


def collect_set(conn, genes: list[str], gses=None, states=None, fetch=True, min_genes: int | None = None):
    """Signature score per sample = mean of the genes' z-scores (z within each dataset panel,
    over its labelled samples). A panel needs at least min_genes of the genes (default: 3, or all if fewer)."""
    genes = list(dict.fromkeys(g.strip().upper() for g in genes if g.strip()))
    # a dataset must measure at least half of a signature's genes (and at least 3, or all of a smaller set)
    need = min_genes or max(min(3, len(genes)), math.ceil(len(genes) / 2))
    panels, skipped = [], []
    for r, p, labels in _iter_panels(conn, gses, fetch, skipped):
        cols = _labelled(p, labels, states)
        if not cols:
            continue
        idx = [c[0] for c in cols]
        used, zs = [], []
        for g in genes:
            row = p.row(g)
            if row is None:
                continue
            v = np.asarray(row, dtype=float)[idx]
            sd = np.nanstd(v, ddof=1) if np.isfinite(v).sum() > 1 else 0
            if not sd or not np.isfinite(sd):
                continue  # constant or missing in this dataset: carries no information
            used.append(g)
            zs.append((v - np.nanmean(v)) / sd)
        if len(used) < need:
            skipped.append({"gse": p.key, "reason": f"only {len(used)} of {len(genes)} genes measured"})
            continue
        with np.errstate(all="ignore"):
            score = np.nanmean(np.vstack(zs), axis=0)
        recs = [{"gsm": gsm, "state": st, "patient": pid, "value": float(score[k])}
                for k, (j, gsm, st, pid) in enumerate(cols) if math.isfinite(float(score[k]))]
        panel = _panel(r, p, recs, skipped, scale=f"score (mean z of {len(used)} genes)",
                       genes_used=used, genes_missing=[g for g in genes if g not in used])
        if panel:
            panels.append(panel)
    return panels, skipped


def _z(recs):
    v = np.array([x["value"] for x in recs])
    sd = v.std(ddof=1) if len(v) > 1 else 0
    for x in recs:
        x["z"] = float((x["value"] - v.mean()) / sd) if sd > 0 else 0.0


def panel_stats(recs) -> dict:
    from scipy import stats
    groups = defaultdict(list)
    for x in recs:
        groups[x["state"]].append(x["value"])
    summary = {}
    for st in ORDER:
        if st in groups:
            v = np.array(groups[st])
            summary[st] = {"n": len(v), "median": round(float(np.median(v)), 3),
                           "q1": round(float(np.quantile(v, .25)), 3), "q3": round(float(np.quantile(v, .75)), 3)}
    big = [g for g in groups.values() if len(g) >= 2]
    kw = None
    if len(big) >= 2 and len({round(x, 9) for g in big for x in g}) > 1:
        kw = float(stats.kruskal(*big).pvalue)
    # paired comparisons: same patient, mean per state
    per = defaultdict(lambda: defaultdict(list))
    for x in recs:
        if x["patient"]:
            per[x["patient"]][x["state"]].append(x["value"])
    paired = []
    for a, b in PAIRS:
        diffs = [np.mean(s[b]) - np.mean(s[a]) for s in per.values() if a in s and b in s]
        if len(diffs) >= 2:
            p = None
            if len(diffs) >= 5 and any(abs(d) > 1e-12 for d in diffs):
                p = float(stats.wilcoxon(diffs).pvalue)
            paired.append({"comparison": f"{SHORT[b]} vs {SHORT[a]}", "n_patients": len(diffs),
                           "median_difference": round(float(np.median(diffs)), 3),
                           "wilcoxon_p": None if p is None else float(f"{p:.3g}")})
    return {"by_stage": summary, "kruskal_p": None if kw is None else float(f"{kw:.3g}"),
            "n_paired_patients": sum(1 for s in per.values() if len(s) >= 2), "paired": paired}


# --------------------------------------------------------------------------- plot
def _fmt_p(p):
    return "p –" if p is None else ("p<0.001" if p < 0.001 else f"p={p:.2g}")


def _draw_panel(ax, recs, value_key, title, subtitle, ylabel, rng):
    states = [s for s in ORDER if any(x["state"] == s for x in recs)]
    xpos = {s: i for i, s in enumerate(states)}
    data = [[x[value_key] for x in recs if x["state"] == s] for s in states]
    # violin (distribution shape) behind a slim box
    vio = [d if len(d) >= 3 else None for d in data]
    pos = [i for i, d in enumerate(vio) if d is not None]
    if pos:
        vp = ax.violinplot([vio[i] for i in pos], positions=pos, widths=0.82, showextrema=False, bw_method=0.45)
        for body, i in zip(vp["bodies"], pos):
            body.set_facecolor(TIER_COLORS[TIER[states[i]]])
            body.set_edgecolor("none")
            body.set_alpha(0.28)
            body.set_zorder(0)
    bp = ax.boxplot(data, positions=range(len(states)), widths=0.32, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, linewidth=1.6), whiskerprops=dict(color=INK2, linewidth=1),
                    capprops=dict(color=INK2, linewidth=1), boxprops=dict(linewidth=1))
    for patch, s in zip(bp["boxes"], states):
        patch.set_facecolor(TIER_COLORS[TIER[s]])
        patch.set_edgecolor(TIER_COLORS[TIER[s]])
        patch.set_alpha(0.9)
        patch.set_zorder(1)
    # same-patient lines (mean per stage), drawn under the points
    per = defaultdict(lambda: defaultdict(list))
    for x in recs:
        if x["patient"]:
            per[x["patient"]][x["state"]].append(x[value_key])
    for sts in per.values():
        if len(sts) >= 2:
            ordered = [s for s in states if s in sts]
            ax.plot([xpos[s] for s in ordered], [np.mean(sts[s]) for s in ordered],
                    color=INK2, alpha=0.35, linewidth=0.8, zorder=2)
    for s in states:
        ys = [x[value_key] for x in recs if x["state"] == s]
        xs = xpos[s] + rng.uniform(-0.2, 0.2, len(ys))
        ax.scatter(xs, ys, s=13, color="white", edgecolors=INK, linewidths=0.7, alpha=0.9, zorder=3)
    ax.set_xticks(range(len(states)))
    ax.set_xticklabels([f"{SHORT[s]}\nn={len(d)}" for s, d in zip(states, data)], fontsize=8, color=INK2)
    ax.set_ylabel(ylabel, fontsize=8, color=INK2)
    ax.tick_params(axis="y", labelsize=8, colors=INK2, length=0)
    ax.tick_params(axis="x", length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.yaxis.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left", pad=16, fontweight="bold")
    ax.text(0, 1.02, subtitle, transform=ax.transAxes, fontsize=7.5, color=INK2, va="bottom")
    return {TIER[s] for s in states}


def plot(title, panels, pooled, path, max_panels=11):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    shown = panels[:max_panels]
    items = ([("pooled", pooled)] if pooled else []) + [("panel", p) for p in shown]
    ncols = min(3, len(items))
    nrows = math.ceil(len(items) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.9 * ncols, 3.5 * nrows + 1.2), squeeze=False)
    rng = np.random.default_rng(0)
    tiers = set()
    for ax, (kind, item) in zip(axes.flat, items):
        if kind == "pooled":
            tiers |= _draw_panel(ax, item["records"], "z", "All datasets (pooled)",
                                 f"{item['n_datasets']} datasets · z-score within dataset · "
                                 f"KW {_fmt_p(item['stats']['kruskal_p'])}", "z-score", rng)
        else:
            st = item["stats"]
            sub = (f"{item['platform']} · KW {_fmt_p(st['kruskal_p'])}"
                   + (f" · {st['n_paired_patients']} paired pts" if st["n_paired_patients"] else ""))
            tiers |= _draw_panel(ax, item["records"], "value", item["key"], sub, item["scale"], rng)
    for ax in list(axes.flat)[len(items):]:
        ax.axis("off")

    fig.suptitle(title, x=0.01, y=0.995, ha="left", fontsize=14,
                 color=INK, fontweight="bold")
    handles = [Patch(facecolor=TIER_COLORS[t], edgecolor=TIER_COLORS[t], label=TIER_NAMES[t]) for t in sorted(tiers)]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 0.975 - 0.02 / nrows),
               ncol=len(handles), frameon=False, fontsize=8.5, labelcolor=INK2, handlelength=1.2)
    more = f" Showing {len(shown)} of {len(panels)} datasets." if len(panels) > len(shown) else ""
    fig.text(0.01, 0.005,
             "SP sun-protected · SD sun-exposed/damaged · Peri perilesional · Normal* exposure not stated · "
             "SCCis in situ. Grey lines join samples from the same patient.\n"
             "Each dataset is on its own scale; compare stages within a panel. Stage labels are machine-derived "
             f"from GEO metadata — check before publishing.{more}",
             fontsize=7, color=INK2, va="bottom")
    fig.tight_layout(rect=(0, 0.05, 1, 0.965 - 0.035 / nrows))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, facecolor="white")
    plt.close(fig)


# --------------------------------------------------------------------------- entry points
def _slug(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-")[:60] or "set"


def _report(label, title, stem, panels, skipped, out_dir, max_panels, extra_cols=False):
    for p in panels:
        _z(p["records"])
        p["stats"] = panel_stats(p["records"])
    # cell-type panels of single-cell sets re-use the same samples as their whole-sample panel:
    # shown on their own, never pooled or counted again in the meta-analysis
    panels.sort(key=lambda p: (p.get("kind") == "celltype", -p["stats"]["n_paired_patients"], -len(p["records"])))
    main = [p for p in panels if p.get("kind") != "celltype"]
    pooled = None
    if len(main) >= 2:
        recs = [dict(x, value=x["z"], patient=f"{p['key']}:{x['patient']}" if x["patient"] else None)
                for p in main for x in p["records"]]
        for x in recs:
            x["z"] = x["value"]
        pooled = {"records": recs, "n_datasets": len(main), "stats": panel_stats(recs)}
    out_dir = Path(out_dir)
    png, csv_path = out_dir / f"{stem}_by_stage.png", out_dir / f"{stem}_by_stage.csv"
    plot(title, panels, pooled, png, max_panels)
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["dataset", "platform", "gsm", "patient_id", "stage", "value", "scale", "z_within_dataset"])
        for p in panels:
            for x in p["records"]:
                w.writerow([p["key"], p["platform"], x["gsm"], x["patient"], x["state"],
                            round(x["value"], 4), p["scale"], round(x["z"], 4)])
    return {
        "found": True, "datasets_used": len(main), "meta": meta_analysis(main),
        "pooled": pooled and {"by_stage_z": pooled["stats"]["by_stage"], "kruskal_p": pooled["stats"]["kruskal_p"],
                              "paired_z": pooled["stats"]["paired"]},
        "datasets": [{"dataset": p["key"], "title": p["title"], "platform": p["platform"], "scale": p["scale"],
                      "cell_type_panel": p.get("kind") == "celltype",
                      **({"genes_used": p["genes_used"], "genes_missing": p["genes_missing"]} if extra_cols else {}),
                      **p["stats"],
                      "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={p['gse']}"} for p in panels],
        "skipped": skipped, "plot": str(png.resolve()), "csv": str(csv_path.resolve()),
        "notes": "Values are on each dataset's own scale; pooled panel uses within-dataset z-scores. "
                 "Paired = same patient, Wilcoxon signed-rank (needs >= 5 patients for a p-value). "
                 "meta = Hedges' g per dataset with patients as the unit (paired when the same patients are "
                 "in both groups), pooled by random effects with Hartung-Knapp-Sidik-Jonkman CIs "
                 "(positive g = higher in the first-named stage).",
    }


def gene_expression(conn, gene: str, gses=None, states=None, fetch=True,
                    out_dir: str | Path = "plots", max_panels: int = 11) -> dict:
    gene = gene.strip().upper()
    if not re.fullmatch(r"[A-Z0-9][A-Z0-9.\-]{0,29}", gene):
        return {"error": "give an official gene symbol, e.g. TP53"}
    panels, skipped = collect(conn, gene, gses, states, fetch)
    if not panels:
        return {"gene": gene, "found": False, "datasets_used": 0, "skipped": skipped,
                "hint": "No labelled dataset measured this gene. Check the official symbol (HGNC), "
                        "or run `python -m skintrials expr-prefetch` if datasets aren't downloaded yet."}
    return {"gene": gene, **_report(gene, f"{gene} expression by stage", gene, panels, skipped, out_dir, max_panels)}


def set_expression(conn, name: str, genes: list[str], gses=None, states=None, fetch=True,
                   out_dir: str | Path = "plots", max_panels: int = 11, min_genes: int | None = None) -> dict:
    """Score of a gene signature by stage (mean within-dataset z of its genes)."""
    genes = [g for g in genes if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9.\-]{0,29}", g.strip())]
    if not genes:
        return {"error": "no valid gene symbols"}
    panels, skipped = collect_set(conn, genes, gses, states, fetch, min_genes)
    base = {"set": name, "genes": [g.upper() for g in genes], "file_stem": f"set-{_slug(name)}"}
    if not panels:
        return {**base, "found": False, "datasets_used": 0, "skipped": skipped,
                "hint": "No dataset measured enough of these genes."}
    return {**base, **_report(name, f"{name}: signature score by stage", base["file_stem"], panels, skipped,
                              out_dir, max_panels, extra_cols=True)}


def load_gene_sets(path: str | Path = "gene_sets.csv") -> dict:
    """Read gene_sets.csv -> {"groups": [{name, note, sets: [{name, kind, genes(human)}]}]}."""
    path = Path(path)
    if not path.exists():
        return {"groups": []}
    groups: dict = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            g = groups.setdefault(r["group"], {"name": r["group"], "note": "", "sets": {}})
            if r["kind"] == "note":
                g["note"] = r["note"]
                continue
            st = g["sets"].setdefault(r["set"], {"name": r["set"], "kind": r["kind"], "genes": [], "mouse": []})
            if r["human"].strip():
                st["genes"].append(r["human"].strip().upper())
            st["mouse"].append(r["gene"])
    return {"groups": [dict(g, sets=list(g["sets"].values())) for g in groups.values()]}


def find_set(name: str, path: str | Path = "gene_sets.csv") -> dict | None:
    for g in load_gene_sets(path)["groups"]:
        for s in g["sets"]:
            if s["name"].lower() == name.strip().lower():
                return dict(s, group=g["name"], note=g["note"])
    return None
