"""Export compact JSON for the static website (site/index.html).

    python -m skintrials export-site            -> site/data/site.json + site/data/genes/*.json
"""
import csv
import json
import re
from datetime import date
from pathlib import Path

from . import agents, approved, config, db, features, geneinfo, genes, registries

# One shared stage axis for trials (tags) and GEO samples (labels)
STAGES = ["SP", "SD", "AK", "SCCis", "cSCC", "ADV"]
TRIAL_STAGE = {"sun_protected": "SP", "sun_damaged_field": "SD", "actinic_keratosis": "AK",
               "cscc_in_situ": "SCCis", "cscc_invasive": "cSCC", "cscc_advanced": "ADV"}
GEO_STAGE = {"sun_protected": "SP", "sun_exposed": "SD", "perilesional": "SD", "actinic_keratosis": "AK",
             "cscc_in_situ": "SCCis", "cscc_invasive": "cSCC", "cscc_metastatic": "ADV"}


# Trials with no SP/SD/AK/cSCC stage are still on topic when they are about keratinocyte / non-melanoma skin
# cancer in general; anything else (basket trials of any tumour, other skin diseases) is shown only on request.
_ON_TOPIC = re.compile(r"non[- ]?melanoma skin|\bnmsc\b|keratinocyte (carcinoma|cancer)|(cutaneous|skin) squamous|"
                       r"squamous cell (carcinoma|cancer) of (the )?skin|\bcscc\b|actinic|solar kerat|"
                       r"bowen|photo ?(damage|ag(e)?ing)|sun[- ]damage|field cancer|squamous cell skin|kerato(sis|ses),? actinic", re.I)


def _trial_fixes() -> dict:
    """trial_labels.csv rows by trial id (optional columns imm_types and features, ';'-separated, 'none' to clear)."""
    import csv
    path = Path(config.TRIAL_LABELS_FILE)
    if not path.exists():
        return {}
    with open(path, newline="") as f:
        return {r["id"].strip().upper(): r for r in csv.DictReader(f) if r.get("id")}


def _trials(conn):
    fixes = _trial_fixes()
    out = []
    for r in conn.execute("""SELECT t.nct_id, t.title, t.status, t.phases, t.start_date, t.sponsor,
            t.sponsor_class, t.countries, t.interventions, t.study_type, t.raw, t.conditions, t.last_update, coalesce(t.source,'ctgov') AS source,
            t.official_title, t.keywords, t.brief_summary, t.eligibility,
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
            "sc": r["sponsor_class"], "c": db.loads(r["countries"]), "ty": r["study_type"],
        })
        raw = db.loads(r["raw"], {}) if r["raw"] else {}
        ps = raw.get("protocolSection", {}) if isinstance(raw, dict) else {}
        ctx = (" ".join([r["title"] or "", ps.get("identificationModule", {}).get("officialTitle", "") or ""])
               + " \n " + (ps.get("descriptionModule", {}).get("briefSummary", "") or ""))   # titles, then summary
        ag, oi, it = agents.trial_agents(db.loads(r["interventions"]), ctx)
        st = out[-1]["st"]
        out[-1]["fp"] = ((ps.get("statusModule", {}).get("studyFirstPostDateStruct", {}) or {}).get("date") or "")[:10]
        out[-1]["lu"] = (r["last_update"] or "")[:10]
        fx = features.classify(features.study_text(r["title"], r["official_title"], db.loads(r["conditions"]),
                                                   db.loads(r["keywords"]), r["brief_summary"], r["eligibility"]),
                               bool(r["immunosuppressed_population"]))
        fix = fixes.get(r["nct_id"], {})
        imt = [x.strip() for x in fix["imm_types"].split(";") if x.strip()] if fix.get("imm_types") else fx["imm"]
        hr = [x.strip() for x in fix["features"].split(";") if x.strip()] if fix.get("features") else fx["features"]
        if imt == ["none"]:
            imt = []
        if hr == ["none"]:
            hr = []
        out[-1].update(imt=imt, hr=hr, ka=fx["ka"], imm=bool(imt))
        if r["has_results"] and r["source"] == "ctgov":
            res = features.primary_results(raw if isinstance(raw, dict) else {})
            if res:
                out[-1]["rs"] = res
        if r["source"] != "ctgov":
            out[-1]["src"] = r["source"]
            out[-1]["url"] = registries.trial_url(r["nct_id"], r["source"], raw if isinstance(raw, dict) else {})
            rd = raw if isinstance(raw, dict) else {}
            out[-1]["fp"] = registries._iso(rd.get("decisionDate") or rd.get("dateregistration")) or ""
        out[-1]["rel"] = bool(st) or bool(_ON_TOPIC.search(" ".join([r["title"] or "", " ".join(db.loads(r["conditions"]))])))
        out[-1].update(ag=[a for a in ag if not a.startswith("placebo")], pl=any(a.startswith("placebo") for a in ag),
                       oi=oi, it=it, cb=agents.arm_combinations(raw) if isinstance(raw, dict) else [])
    return out


# A GEO series is on topic when its samples carry an SP/SD/AK/cSCC stage, or it is about skin. The GEO
# full-text search also returns studies of other organs (e.g. "cSCC" also abbreviates cervical SCC).
_SKIN_DS = re.compile(r"\bskin\b|cut[a-z]{0,3}neous|keratinocyte|epiderm|\bderm(al|is)\b|actinic|solar kerat|photo ?ag|"
                      r"photodamag|sun[- ]?(exposed|protected|damaged)|bowen|xeroderma|\bcscc\b|\bA431\b", re.I)
_OTHER_ORGAN = re.compile(r"cervi[cx]|\blung\b|melanoma|\boral\b|esophag|oesophag|head and neck|\bhnscc\b|"
                          r"colorectal|breast|gastric|hepat|pancrea|prostat|bladder|renal|glioma", re.I)


def _dataset_on_topic(states, title, summary) -> bool:
    if set(states) & set(GEO_STAGE):
        return True
    title, summary = title or "", summary or ""
    if _OTHER_ORGAN.search(title) and not _SKIN_DS.search(title):
        return False
    if _OTHER_ORGAN.search(summary) and not _SKIN_DS.search(title) and len(_SKIN_DS.findall(summary)) < 2:
        return False
    return bool(_SKIN_DS.search(title) or _SKIN_DS.search(summary))


def _cell_mix(conn, gse: str) -> dict | None:
    """Share of each cell type by stage for a pseudo-bulked single-cell series (from <gse>.cells.json)."""
    from . import expression
    path = expression.CACHE_DIR / f"{gse}.cells.json"
    if not path.exists():
        return None
    cells = json.loads(path.read_text())
    states = {r["gsm"]: r["tissue_state"] for r in conn.execute(
        "SELECT gsm, tissue_state FROM geo_series_samples WHERE gse=?", (gse,))}
    from .genes import ORDER, SHORT
    tot: dict = {}
    for gsm, c in cells.items():
        st = states.get(gsm)
        if st not in ORDER:
            continue
        acc = tot.setdefault(SHORT[st], {})
        for t, n in c.items():
            acc[t] = acc.get(t, 0) + n
    out = {}
    for st in [SHORT[s] for s in ORDER if SHORT[s] in tot]:
        n = sum(tot[st].values()) or 1
        out[st] = {t: round(v / n, 3) for t, v in tot[st].items()} | {"_n": n}
    return out or None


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
            "pd": (r["pub_date"] or "").replace("/", "-")[:10],
            "rel": _dataset_on_topic(db.loads(r["states_present"]), r["title"], r["summary"]),
        })
        mix = _cell_mix(conn, r["gse"])
        if mix:
            out[-1]["cells"] = mix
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


def _write_result(res, path: Path, sample: bool):
    """Compact JSON for one gene or gene-set result (stats + raw points from its CSV)."""
    recs = {}
    with open(res["csv"]) as f:
        for row in csv.DictReader(f):
            recs.setdefault(row["dataset"], []).append(
                [row["stage"], float(row["value"]), row["patient_id"] or None, row["gsm"]])
    panels = [{"key": d["dataset"], "platform": d["platform"], "scale": d["scale"], "kw": d["kruskal_p"],
               "pp": d["n_paired_patients"], "paired": d["paired"], "recs": recs.get(d["dataset"], []),
               **({"ct": True} if d.get("cell_type_panel") else {}),
               **({"used": d["genes_used"], "missing": d["genes_missing"]} if "genes_used" in d else {})}
              for d in res["datasets"]]
    path.write_text(json.dumps({"gene": res.get("gene") or res.get("set"), "panels": panels,
                                "meta": res.get("meta", []), "skipped": res["skipped"], "sample": sample},
                               separators=(",", ":")))
    Path(res["plot"]).unlink(missing_ok=True)   # the page draws its own plots
    Path(res["csv"]).unlink(missing_ok=True)


def _add_fdr(results: dict) -> dict:
    """Benjamini-Hochberg across all genes (or all signatures) within each comparison. Adds q to each
    result's meta entries and returns a compact table {id: {comparison: [g, lo, hi, q, k, I²]}}."""
    for comp in [c[0] for c in genes.COMPARISONS]:
        entries = [m for res in results.values() for m in res.get("meta", []) if m["comparison"] == comp]
        for m, q in zip(entries, genes.bh_adjust([m["p"] for m in entries])):
            m["q"] = q
    return {k: {m["comparison"]: [m["g"], m["lo"], m["hi"], m.get("q"), m["k"], m["i2"]] for m in res.get("meta", [])}
            for k, res in results.items()}


def export_site(conn, out_dir: str | Path = "site/data", gene_list: list[str] | None = None,
                fetch: bool = True, sample: bool = False, gene_sets: str | Path | None = None) -> dict:
    out_dir = Path(out_dir)
    gene_dir = out_dir / ("sample-genes" if sample else "genes")
    gene_dir.mkdir(parents=True, exist_ok=True)
    for old in gene_dir.glob("*.json"):   # drop genes/sets no longer listed
        old.unlink()
    trials, datasets = _trials(conn), _datasets(conn)
    one = lambda q: conn.execute(q).fetchone()[0]  # noqa: E731

    groups = genes.load_gene_sets(gene_sets or config.GENE_SETS_FILE)["groups"]
    if gene_list is not None or not groups:
        groups = [{"name": "Genes", "note": "", "sets": [
            {"name": "Genes", "kind": "genes", "genes": [g.strip().upper() for g in (gene_list or config.SITE_GENES)]}]}]

    measured, gene_res = {}, {}
    for g in dict.fromkeys(x for grp in groups for st in grp["sets"] for x in st["genes"]):
        res = genes.gene_expression(conn, g, fetch=fetch, out_dir=gene_dir)
        measured[g] = bool(res.get("found"))
        if measured[g]:
            gene_res[g] = res
    gene_meta = _add_fdr(gene_res)

    out_groups, set_res = [], {}
    for grp in groups:
        items = []
        for st in grp["sets"]:
            if st["kind"] != "signature":
                continue
            res = genes.set_expression(conn, st["name"], st["genes"], fetch=fetch, out_dir=gene_dir)
            if res.get("found"):
                set_res[res["file_stem"]] = res
            items.append({"t": "set", "id": res.get("file_stem"), "label": st["name"], "n": len(st["genes"]),
                          "ok": bool(res.get("found")), "genes": list(dict.fromkeys(st["genes"])),
                          "absent": [g for g in st["genes"] if not measured.get(g)]})
        for g in dict.fromkeys(x for st in grp["sets"] for x in st["genes"]):
            items.append({"t": "gene", "id": g, "label": g, "ok": measured.get(g, False)})
        out_groups.append({"name": grp["name"], "note": grp.get("note", ""), "items": items})

    set_meta = _add_fdr(set_res)
    for g, res in gene_res.items():
        _write_result(res, gene_dir / f"{g}.json", sample)
    for stem, res in set_res.items():
        _write_result(res, gene_dir / f"{stem}.json", sample)

    all_genes = list(measured)
    try:
        info = geneinfo.fetch(conn, all_genes) if fetch else {}
    except Exception as e:   # descriptions are a nicety: never fail the export over them
        print(f"  gene descriptions skipped ({type(e).__name__}: {e})")
        info = {}
    payload = {
        "generated": date.today().isoformat(), "sample": sample, "gene_info": info,
        "counts": {"trials": len(trials), "by_registry": {k: sum(1 for t in trials if t.get("src", "ctgov") == k)
                                                          for k in ("ctgov", "ctis", "ictrp")}, "papers": one("SELECT count(*) FROM papers"),
                   "datasets": len(datasets),
                   "paired_datasets": sum(1 for d in datasets if d["paired"] and not d["sub"]),
                   "samples": one("SELECT count(*) FROM geo_samples")},
        "last_sync": {k: db.get_state(conn, k) for k in ("ctgov_last_sync", "pubmed_last_sync", "geo_last_sync")},
        "stage_counts": _stage_counts(trials, datasets, conn),
        "trials": trials, "datasets": datasets,
        "approved": approved.by_agent(conn, [t for t in trials if t.get("rel") is not False]),
        "genes": [g for g, ok in measured.items() if ok], "groups": out_groups,
        "meta": {"comparisons": [c[0] for c in genes.COMPARISONS], "genes": gene_meta, "sets": set_meta},
    }
    name = "sample.json" if sample else "site.json"
    (out_dir / name).write_text(json.dumps(payload, separators=(",", ":")))
    n_sets = sum(1 for g in out_groups for i in g["items"] if i["t"] == "set" and i["ok"])
    return {"file": str(out_dir / name), "trials": len(trials), "datasets": len(datasets),
            "genes": payload["genes"], "sets": n_sets,
            "not_measured": [g for g, ok in measured.items() if not ok]}
