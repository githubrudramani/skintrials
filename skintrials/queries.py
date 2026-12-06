"""Query functions shared by the MCP server and the terminal chat.

Each function takes plain arguments and returns JSON-serialisable data,
so the same code backs both chat front-ends.
"""
import re
import sqlite3
from contextlib import closing

from . import config, ctgov, db, geo, pubmed, registries, features

TISSUE_STATES = list(config.TISSUE_KEYWORDS)
INTERVENTION_CLASSES = list(config.INTERVENTION_CLASSES) + ["other", "none_observational"]
GROUPABLE = {
    "tissue_state": ("json", "g.tissue_states"),
    "intervention_class": ("json", "g.intervention_classes"),
    "drug": ("json", "g.drugs"),
    "phase": ("json", "t.phases"),
    "country": ("json", "t.countries"),
    "status": ("col", "t.status"),
    "setting": ("col", "g.setting"),
    "sponsor_class": ("col", "t.sponsor_class"),
    "start_year": ("col", "substr(t.start_date,1,4)"),
    "study_type": ("col", "t.study_type"),
}


def _conn():
    if not config.DB_PATH.exists():
        raise FileNotFoundError(
            f"No database at {config.DB_PATH}. Run `python -m skintrials update` first.")
    return closing(db.connect_readonly(config.DB_PATH))


def _json_has(col: str) -> str:
    return f"EXISTS (SELECT 1 FROM json_each({col}) WHERE lower(value)=lower(?))"


def _trial_filters(text=None, tissue_state=None, intervention_class=None, drug=None, status=None,
                   phase=None, setting=None, immunosuppressed=None, has_results=None,
                   started_after=None, updated_since=None):
    where, args = [], []
    if text:
        for word in text.split():
            where.append("(t.title LIKE ? OR t.official_title LIKE ? OR t.brief_summary LIKE ? "
                         "OR t.conditions LIKE ? OR t.interventions LIKE ? OR t.nct_id = ?)")
            args += [f"%{word}%"] * 5 + [word.upper()]
    if tissue_state:
        where.append(_json_has("g.tissue_states")); args.append(tissue_state)
    if intervention_class:
        where.append(_json_has("g.intervention_classes")); args.append(intervention_class)
    if drug:
        where.append("(g.drugs LIKE ? OR t.interventions LIKE ?)"); args += [f"%{drug}%"] * 2
    if status:
        sts = [s.strip().upper() for s in status.split(",")]
        where.append(f"t.status IN ({','.join('?' * len(sts))})"); args += sts
    if phase:
        where.append("t.phases LIKE ?"); args.append(f"%{phase.upper().replace(' ', '')}%")
    if setting:
        where.append("g.setting = ?"); args.append(setting)
    if immunosuppressed is not None:
        where.append("g.immunosuppressed_population = ?"); args.append(int(immunosuppressed))
    if has_results is not None:
        where.append("t.has_results = ?"); args.append(int(has_results))
    if started_after:
        where.append("t.start_date >= ?"); args.append(started_after)
    if updated_since:
        where.append("t.last_update >= ?"); args.append(updated_since)
    return (" WHERE " + " AND ".join(where)) if where else "", args


TRIAL_FROM = "FROM trials t LEFT JOIN tags g ON g.entity_type='trial' AND g.entity_id=t.nct_id"


def _trial_brief(r) -> dict:
    return {
        "nct_id": r["nct_id"], "title": r["title"], "status": r["status"],
        "phases": db.loads(r["phases"]), "start": r["start_date"], "sponsor": r["sponsor"],
        "enrollment": r["enrollment"],
        "interventions": [i.get("name") for i in db.loads(r["interventions"])],
        "tissue_states": db.loads(r["tissue_states"]), "setting": r["setting"],
        "summary": r["one_line_summary"], "has_results": bool(r["has_results"]),
        "registry": r["source"] if "source" in r.keys() and r["source"] else "ctgov",
        "url": registries.trial_url(r["nct_id"], r["source"] if "source" in r.keys() else None,
                                    db.loads(r["raw"], {}) if "raw" in r.keys() and r["raw"] else {}),
    }


# --------------------------------------------------------------------------- tools
def search_trials(text: str | None = None, tissue_state: str | None = None,
                  intervention_class: str | None = None, drug: str | None = None,
                  status: str | None = None, phase: str | None = None, setting: str | None = None,
                  immunosuppressed: bool | None = None, has_results: bool | None = None,
                  started_after: str | None = None, updated_since: str | None = None,
                  population: str | None = None, feature: str | None = None,
                  limit: int = 20) -> dict:
    """Search stored trials. All filters optional and combined with AND.
    population: 'Organ transplant', 'Blood cancer (CLL, lymphoma)', 'HIV', 'Immunosuppressive drugs' or 'any'.
    feature: 'Perineural invasion', 'Face, scalp or head and neck', 'High-risk primary', 'Unresectable / locally advanced',
    'Metastatic', 'Recurrent', 'Adjuvant (after surgery)', 'Neoadjuvant (before surgery)', 'Prior radiotherapy',
    'After anti-PD-1' or 'Keratoacanthoma' (case-insensitive substring)."""
    where, args = _trial_filters(text, tissue_state, intervention_class, drug, status, phase,
                                 setting, immunosuppressed, has_results, started_after, updated_since)
    with _conn() as c:
        if not (population or feature):
            total = c.execute(f"SELECT count(*) {TRIAL_FROM}{where}", args).fetchone()[0]
            rows = c.execute(f"SELECT t.*, g.* {TRIAL_FROM}{where} ORDER BY t.last_update DESC LIMIT ?",
                             args + [min(int(limit), 100)]).fetchall()
            return {"total_matches": total, "returned": len(rows), "trials": [_trial_brief(r) for r in rows]}
        rows = c.execute(f"SELECT t.*, g.* {TRIAL_FROM}{where} ORDER BY t.last_update DESC", args).fetchall()
    hits = []
    for r in rows:
        fx = features.classify(features.study_text(r["title"], r["official_title"], db.loads(r["conditions"]),
                                                   db.loads(r["keywords"]), r["brief_summary"], r["eligibility"]),
                               bool(r["immunosuppressed_population"]))
        if population and not (fx["imm"] if population.lower() == "any"
                               else any(population.lower() in x.lower() for x in fx["imm"])):
            continue
        if feature and not ((fx["ka"] and "kerato" in feature.lower())
                            or any(feature.lower() in x.lower() for x in fx["features"])):
            continue
        hits.append(_trial_brief(r) | {"immunosuppressed_groups": fx["imm"], "features": fx["features"],
                                       "keratoacanthoma": fx["ka"]})
    return {"total_matches": len(hits), "returned": min(len(hits), int(limit)), "trials": hits[:min(int(limit), 100)]}


def get_trial(nct_id: str) -> dict:
    """Full detail for one trial, its tags and linked PubMed papers."""
    nct_id = nct_id.strip().upper()
    with _conn() as c:
        r = c.execute(f"SELECT t.*, g.* {TRIAL_FROM} WHERE t.nct_id=?", (nct_id,)).fetchone()
        if not r:
            return {"error": f"{nct_id} is not in the local database. Try live_trial_search."}
        papers = c.execute("""SELECT p.pmid, p.title, p.journal, p.pub_date FROM trial_papers tp
                              JOIN papers p ON p.pmid=tp.pmid WHERE tp.nct_id=? ORDER BY p.year DESC""",
                           (nct_id,)).fetchall()
    out = _trial_brief(r)
    out.update({
        "official_title": r["official_title"], "study_type": r["study_type"],
        "primary_completion": r["primary_completion"], "last_update": r["last_update"],
        "sponsor_class": r["sponsor_class"], "conditions": db.loads(r["conditions"]),
        "interventions": db.loads(r["interventions"]),
        "primary_outcomes": db.loads(r["primary_outcomes"]), "countries": db.loads(r["countries"]),
        "brief_summary": r["brief_summary"], "eligibility": (r["eligibility"] or "")[:3000],
        "tags": {k: db.loads(r[k]) if k in ("tissue_states", "intervention_classes", "drugs") else r[k]
                 for k in ("tissue_states", "intervention_classes", "drugs", "setting",
                           "immunosuppressed_population", "compares_sun_protected_vs_damaged", "tagger")},
        "linked_papers": [dict(p) | {"url": f"https://pubmed.ncbi.nlm.nih.gov/{p['pmid']}/"} for p in papers],
    })
    return out


def search_papers(text: str | None = None, tissue_state: str | None = None, drug: str | None = None,
                  year_from: int | None = None, publication_type: str | None = None,
                  limit: int = 20) -> dict:
    """Search stored PubMed papers."""
    where, args = [], []
    if text:
        for word in text.split():
            where.append("(p.title LIKE ? OR p.abstract LIKE ? OR p.pmid = ?)")
            args += [f"%{word}%"] * 2 + [word]
    if tissue_state:
        where.append(_json_has("g.tissue_states")); args.append(tissue_state)
    if drug:
        where.append("(g.drugs LIKE ? OR p.abstract LIKE ?)"); args += [f"%{drug}%"] * 2
    if year_from:
        where.append("p.year >= ?"); args.append(int(year_from))
    if publication_type:
        where.append("p.pub_types LIKE ?"); args.append(f"%{publication_type}%")
    w = (" WHERE " + " AND ".join(where)) if where else ""
    frm = "FROM papers p LEFT JOIN tags g ON g.entity_type='paper' AND g.entity_id=p.pmid"
    with _conn() as c:
        total = c.execute(f"SELECT count(*) {frm}{w}", args).fetchone()[0]
        rows = c.execute(f"SELECT p.*, g.tissue_states, g.drugs, g.one_line_summary {frm}{w} "
                         f"ORDER BY p.year DESC, p.pmid DESC LIMIT ?", args + [min(int(limit), 100)]).fetchall()
    return {"total_matches": total, "papers": [{
        "pmid": r["pmid"], "title": r["title"], "journal": r["journal"], "date": r["pub_date"],
        "pub_types": db.loads(r["pub_types"]), "tissue_states": db.loads(r["tissue_states"]),
        "drugs": db.loads(r["drugs"]), "linked_trials": db.loads(r["nct_ids"]),
        "url": f"https://pubmed.ncbi.nlm.nih.gov/{r['pmid']}/",
    } for r in rows]}


def get_paper(pmid: str) -> dict:
    """Full abstract and metadata for one stored paper."""
    with _conn() as c:
        r = c.execute("SELECT * FROM papers WHERE pmid=?", (str(pmid).strip(),)).fetchone()
    if not r:
        return {"error": f"PMID {pmid} not stored. Try live_pubmed_search."}
    d = dict(r)
    for k in ("pub_types", "mesh", "nct_ids"):
        d[k] = db.loads(d[k])
    d.pop("content_hash", None)
    d["url"] = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    return d


def trend_counts(group_by: str, text: str | None = None, tissue_state: str | None = None,
                 intervention_class: str | None = None, drug: str | None = None,
                 status: str | None = None, started_after: str | None = None, top: int = 25) -> dict:
    """Count trials grouped by one field, after applying optional filters."""
    if group_by not in GROUPABLE:
        return {"error": f"group_by must be one of {sorted(GROUPABLE)}"}
    kind, expr = GROUPABLE[group_by]
    where, args = _trial_filters(text, tissue_state, intervention_class, drug, status,
                                 started_after=started_after)
    if kind == "json":
        sql = (f"SELECT j.value AS k, count(DISTINCT t.nct_id) AS n {TRIAL_FROM}, json_each({expr}) j"
               f"{where} GROUP BY k ORDER BY n DESC LIMIT ?")
    else:
        sql = f"SELECT {expr} AS k, count(*) AS n {TRIAL_FROM}{where} GROUP BY k ORDER BY n DESC LIMIT ?"
    with _conn() as c:
        rows = c.execute(sql, args + [int(top)]).fetchall()
    return {"group_by": group_by, "counts": [{"value": r["k"], "trials": r["n"]} for r in rows]}


def recent_changes(days: int = 30, limit: int = 30) -> dict:
    """Trials first seen or updated in the last N days, newest first."""
    with _conn() as c:
        rows = c.execute(f"""SELECT t.*, g.* {TRIAL_FROM}
            WHERE t.last_update >= date('now', ?) OR t.first_seen >= datetime('now', ?)
            ORDER BY t.last_update DESC LIMIT ?""", (f"-{int(days)} days",) * 2 + (int(limit),)).fetchall()
        runs = c.execute("SELECT kind, finished, details FROM runs ORDER BY id DESC LIMIT 4").fetchall()
    return {"days": days, "trials": [_trial_brief(r) | {"last_update": r["last_update"]} for r in rows],
            "last_pipeline_runs": [dict(r) for r in runs]}


_FORBIDDEN = re.compile(r"\b(insert|update|delete|drop|alter|create|attach|pragma|replace|vacuum)\b", re.I)


def run_sql(query: str, max_rows: int = 200) -> dict:
    """Read-only SQL for questions the other tools can't answer.

    Tables: trials, papers, trial_papers, tags(entity_type, entity_id, ...), runs,
    geo_series, geo_samples, geo_series_samples(gse, gsm, patient_id, tissue_state).
    JSON list columns can be expanded with json_each().
    """
    q = query.strip().rstrip(";")
    if not q.lower().startswith(("select", "with")) or _FORBIDDEN.search(q) or ";" in q:
        return {"error": "Only a single SELECT (or WITH ... SELECT) statement is allowed."}
    with _conn() as c:  # connection is opened read-only as a second safeguard
        cur = c.execute(q)
        rows = cur.fetchmany(int(max_rows))
        cols = [d[0] for d in cur.description]
    return {"columns": cols, "rows": [[(v[:500] if isinstance(v, str) else v) for v in r] for r in rows],
            "truncated": len(rows) == int(max_rows)}


def live_trial_search(query: str, limit: int = 10) -> dict:
    """Search ClinicalTrials.gov directly (not limited to the stored set)."""
    params = {"query.term": query, "pageSize": min(int(limit), 50), "format": "json", "countTotal": "true"}
    from .net import get
    data = get(config.CTGOV_URL, params).json()
    out = []
    for s in data.get("studies", []):
        row = ctgov.parse_study(s)
        out.append({k: row[k] for k in ("nct_id", "title", "status", "phases", "start_date", "sponsor")}
                   | {"interventions": [i["name"] for i in row["interventions"]],
                      "url": f"https://clinicaltrials.gov/study/{row['nct_id']}"})
    return {"total_on_ctgov": data.get("totalCount"), "trials": out}


def live_pubmed_search(term: str, limit: int = 10) -> dict:
    """Search PubMed directly and return titles + abstracts (not limited to stored papers)."""
    pmids = pubmed.search(term, retmax_total=min(int(limit), 50))[:limit]
    papers = pubmed.fetch(pmids) if pmids else []
    return {"papers": [{"pmid": p["pmid"], "title": p["title"], "journal": p["journal"],
                        "date": p["pub_date"], "abstract": p["abstract"][:1500],
                        "nct_ids": p["nct_ids"], "url": f"https://pubmed.ncbi.nlm.nih.gov/{p['pmid']}/"}
                       for p in papers]}


def database_overview() -> dict:
    """Counts, tag coverage and when the data was last refreshed."""
    with _conn() as c:
        one = lambda q: c.execute(q).fetchone()[0]
        return {
            "trials": one("SELECT count(*) FROM trials"),
            "trials_by_registry": {r[0]: r[1] for r in c.execute(
                "SELECT coalesce(source,'ctgov'), count(*) FROM trials GROUP BY 1")},
            "papers": one("SELECT count(*) FROM papers"),
            "trial_paper_links": one("SELECT count(*) FROM trial_papers"),
            "tagged_by_llm": one("SELECT count(*) FROM tags WHERE tagger LIKE 'llm:%'"),
            "tagged_by_keywords": one("SELECT count(*) FROM tags WHERE tagger LIKE 'keywords%'"),
            "last_trial_sync": (c.execute("SELECT value FROM state WHERE key='ctgov_last_sync'").fetchone() or [None])[0],
            "last_paper_sync": (c.execute("SELECT value FROM state WHERE key='pubmed_last_sync'").fetchone() or [None])[0],
            "geo_datasets": one("SELECT count(*) FROM geo_series"),
            "geo_datasets_with_paired_patients": one("SELECT count(*) FROM geo_series WHERE n_paired_patients > 0"),
            "geo_samples": one("SELECT count(*) FROM geo_samples"),
            "last_geo_sync": (c.execute("SELECT value FROM state WHERE key='geo_last_sync'").fetchone() or [None])[0],
            "tissue_states": TISSUE_STATES,
            "geo_sample_states": geo.TISSUE_STATES,
            "intervention_classes": INTERVENTION_CLASSES,
            "settings": ["prevention", "field_treatment", "lesion_treatment", "neoadjuvant", "adjuvant",
                         "advanced_disease_treatment", "diagnostic_or_biomarker", "observational", "other"],
        }


# --------------------------------------------------------------------------- GEO datasets
def _states_arg(states: str | None) -> list[str]:
    TISSUE_STATES = geo.TISSUE_STATES
    out = [x.strip() for x in (states or "").split(",") if x.strip()]
    bad = [x for x in out if x not in TISSUE_STATES]
    if bad:
        raise ValueError(f"unknown state(s) {bad}; allowed: {TISSUE_STATES}")
    return out


def _series_brief(r) -> dict:
    return {
        "gse": r["gse"], "title": r["title"], "data_type": r["data_type"], "n_samples": r["n_samples"],
        "published": r["pub_date"], "states_present": db.loads(r["states_present"]),
        "n_paired_patients": r["n_paired_patients"], "max_states_per_patient": r["max_states_per_patient"],
        "combos": db.loads(r["combos"], {}), "design_note": r["design_note"] or None,
        "superseries_of": db.loads(r["subseries"]) or None, "labeller": r["labeller"],
        "pubmed_ids": db.loads(r["pubmed_ids"]),
        "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={r['gse']}",
    }


def search_datasets(text: str | None = None, require_states: str | None = None,
                    paired_only: bool = False, data_type: str | None = None,
                    min_paired_patients: int = 0, limit: int = 20) -> dict:
    """Search GEO datasets (sample-level data). require_states: comma-separated tissue states the
    dataset must contain (anywhere, not necessarily from the same patient). paired_only: at least
    one patient contributed two or more different states. data_type: e.g. 'sequencing', 'array',
    'methylation', 'single cell'."""
    where, args = [], []
    for st in _states_arg(require_states):
        where.append(_json_has("states_present")); args.append(st)
    if text:
        for w in text.split():
            where.append("(title LIKE ? OR summary LIKE ? OR gse = ?)"); args += [f"%{w}%"] * 2 + [w.upper()]
    if paired_only or min_paired_patients:
        where.append("n_paired_patients >= ?"); args.append(max(1, int(min_paired_patients)))
    if data_type:
        where.append("(data_type LIKE ? OR summary LIKE ?)"); args += [f"%{data_type}%"] * 2
    w = (" WHERE " + " AND ".join(where)) if where else ""
    with _conn() as c:
        total = c.execute(f"SELECT count(*) FROM geo_series{w}", args).fetchone()[0]
        rows = c.execute(f"SELECT * FROM geo_series{w} ORDER BY max_states_per_patient DESC, "
                         f"n_paired_patients DESC, pub_date DESC LIMIT ?", args + [min(int(limit), 100)]).fetchall()
    return {"total_matches": total, "datasets": [_series_brief(r) for r in rows]}


def find_matched_sets(states: str, min_patients: int = 1, limit: int = 30) -> dict:
    """Datasets where the SAME patient contributed every listed tissue state, e.g.
    states='sun_protected,sun_exposed,actinic_keratosis,cscc_invasive'. Returns the matching
    patient ids per dataset. Fewer states = more datasets."""
    wanted = set(_states_arg(states))
    if not wanted:
        return {"error": "give at least one state"}
    out = []
    with _conn() as c:
        rows = c.execute("SELECT * FROM geo_series WHERE n_patients_identified > 0").fetchall()
    for r in rows:
        patients = db.loads(r["patients"], {})
        hits = sorted(p for p, sts in patients.items() if wanted <= set(sts))
        if len(hits) >= int(min_patients):
            out.append(_series_brief(r) | {"matching_patients": len(hits), "patient_ids": hits[:50]})
    out.sort(key=lambda d: (-d["matching_patients"], d["gse"]))
    note = None
    if not out:
        note = ("No dataset has all these states from the same patient. Try fewer states, include "
                "perilesional or normal_unspecified as stand-ins, or use search_datasets(require_states=...) "
                "to find datasets with the states from different patients.")
    return {"states": sorted(wanted), "datasets_found": len(out), "datasets": out[:int(limit)], "note": note}


def get_dataset(gse: str) -> dict:
    """One GEO dataset: summary, patient x tissue-state matrix with sample accessions, linked papers/trials."""
    gse = gse.strip().upper()
    with _conn() as c:
        r = c.execute("SELECT * FROM geo_series WHERE gse=?", (gse,)).fetchone()
        if not r:
            return {"error": f"{gse} is not stored."}
        samples = c.execute("""SELECT ss.gsm, ss.patient_id, ss.tissue_state, s.title, s.source,
            s.characteristics, s.library_strategy FROM geo_series_samples ss
            JOIN geo_samples s ON s.gsm=ss.gsm WHERE ss.gse=? ORDER BY ss.patient_id, ss.tissue_state""",
                            (gse,)).fetchall()
        pmids = db.loads(r["pubmed_ids"])
        papers = c.execute(f"SELECT pmid, title, journal, pub_date FROM papers WHERE pmid IN "
                           f"({','.join('?' * len(pmids))})", pmids).fetchall() if pmids else []
        trials = c.execute(f"SELECT DISTINCT nct_id FROM trial_papers WHERE pmid IN "
                           f"({','.join('?' * len(pmids))})", pmids).fetchall() if pmids else []
    matrix: dict = {}
    unassigned = []
    for s in samples:
        if s["patient_id"]:
            matrix.setdefault(s["patient_id"], {}).setdefault(s["tissue_state"], []).append(s["gsm"])
        else:
            unassigned.append({"gsm": s["gsm"], "state": s["tissue_state"], "title": s["title"]})
    out = _series_brief(r) | {
        "summary": r["summary"],
        "patient_state_matrix": matrix,
        "samples_without_patient_id": unassigned[:200],
        "example_samples": [{"gsm": s["gsm"], "title": s["title"], "source": s["source"],
                             "characteristics": db.loads(s["characteristics"], {}), "state": s["tissue_state"],
                             "patient": s["patient_id"]} for s in samples[:8]],
        "papers": [dict(p) | {"url": f"https://pubmed.ncbi.nlm.nih.gov/{p['pmid']}/"} for p in papers],
        "linked_trials": [t["nct_id"] for t in trials],
        "download": r["ftp"],
        "caution": "Labels are machine-made from GEO metadata; check example_samples against the GEO page.",
    }
    return out


def gene_expression(gene: str, datasets: str | None = None, stages: str | None = None,
                    download_missing: bool = True) -> dict:
    """Expression of one gene (official symbol, e.g. KRT17) across every labelled GEO dataset,
    grouped by stage (SP, SD, perilesional, AK, cSCC in situ/invasive/metastatic). Saves a box-plot PNG
    (one panel per dataset + a pooled z-score panel, same-patient samples joined) and a CSV of all values.
    Returns per-stage medians, Kruskal-Wallis p per dataset, paired same-patient comparisons, and
    skipped datasets with reasons. datasets: optional comma-separated GSE ids. stages: optional
    comma-separated subset of stages. First use downloads data and can take minutes."""
    from . import genes
    gses = [g.strip().upper() for g in datasets.split(",")] if datasets else None
    st = _states_arg(stages) or None
    with _conn() as c:
        return genes.gene_expression(c, gene, gses=gses, states=st, fetch=download_missing,
                                     out_dir=config.PLOTS_DIR)


def gene_set_score(set_name: str | None = None, genes: str | None = None, datasets: str | None = None,
                   stages: str | None = None) -> dict:
    """Score of a gene signature by stage: per sample, the mean within-dataset z-score of its genes.
    set_name: a set from gene_sets.csv (e.g. 'REACTOME RET signaling', 'TLR4: NF-kB branch'); or
    genes: comma-separated symbols for an ad-hoc set. Saves a box plot + CSV like gene_expression.
    A dataset needs at least 3 of the genes (or all, for sets smaller than 3)."""
    from . import genes as G
    if set_name:
        st = G.find_set(set_name, config.GENE_SETS_FILE)
        if not st:
            names = [s["name"] for g in G.load_gene_sets(config.GENE_SETS_FILE)["groups"] for s in g["sets"]]
            return {"error": f"no set named {set_name!r}", "available_sets": names}
        name, glist, note = st["name"], st["genes"], st.get("note", "")
    elif genes:
        name, glist, note = "Custom set", [g for g in genes.split(",") if g.strip()], ""
    else:
        return {"error": "give set_name or genes"}
    gses = [g.strip().upper() for g in datasets.split(",")] if datasets else None
    with _conn() as c:
        res = G.set_expression(c, name, glist, gses=gses, states=_states_arg(stages) or None,
                               out_dir=config.PLOTS_DIR)
    if note:
        res["project_note"] = note
    return res


def list_gene_sets() -> dict:
    """Gene lists and signatures available in gene_sets.csv, grouped by project."""
    from . import genes as G
    return {"groups": [{"group": g["name"], "note": g["note"],
                        "sets": [{"name": s["name"], "kind": s["kind"], "genes": s["genes"]} for s in g["sets"]]}
                       for g in G.load_gene_sets(config.GENE_SETS_FILE)["groups"]]}


def approved_therapies(indication: str | None = None) -> dict:
    """Medicines with an FDA label or EMA authorisation for actinic keratosis (indication='AK') or cutaneous
    SCC ('cSCC'), from openFDA / Drugs@FDA and the EMA medicines report, with first approval date, whether
    still marketed, and how many stored trials test each agent. Does not cover national-only EU approvals."""
    from . import approved
    from . import agents
    with _conn() as c:
        trials = [{"ag": agents.trial_agents(db.loads(r["interventions"]))[0], "s": r["status"]}
                  for r in c.execute("SELECT interventions, status FROM trials")]
        rows = approved.by_agent(c, trials)
    if indication:
        rows = [a for a in rows if indication.lower() in [x.lower() for x in a["indications"]]]
    return {"agents": rows, "sources": ["openFDA drug labels + Drugs@FDA", "EMA medicines report"]}


ALL_TOOLS = [database_overview, approved_therapies, search_trials, get_trial, trend_counts, recent_changes,
             search_papers, get_paper, search_datasets, find_matched_sets, get_dataset,
             gene_expression, gene_set_score, list_gene_sets, live_trial_search, live_pubmed_search, run_sql]
