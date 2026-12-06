"""Orchestration: fetch -> store -> link papers -> tag. Safe to run repeatedly."""
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta

from . import config, ctgov, db, geo, pubmed, tagger


def _log_run(conn, kind, started, details):
    conn.execute("INSERT INTO runs(kind,started,finished,details) VALUES(?,?,?,?)",
                 (kind, started, db.now(), json.dumps(details)))
    conn.commit()


# --------------------------------------------------------------------------- trials
def update_trials(conn, full: bool = False, max_pages: int | None = None) -> list[str]:
    """Fetch new/changed trials. Returns NCT ids that are new or whose content changed."""
    since = None if full else db.get_state(conn, "ctgov_last_sync")
    if since:
        # overlap by 2 days so nothing posted around the boundary is missed
        since = (date.fromisoformat(since) - timedelta(days=2)).isoformat()
    print(f"Trials: {'full fetch' if not since else f'records updated since {since}'}")

    started, today = db.now(), date.today().isoformat()
    seen = changed = 0
    changed_ids = []
    for study in ctgov.iter_studies(since=since, max_pages=max_pages):
        row = ctgov.parse_study(study)
        if not row["nct_id"]:
            continue
        seen += 1
        old = conn.execute("SELECT content_hash FROM trials WHERE nct_id=?", (row["nct_id"],)).fetchone()
        if old is None or old["content_hash"] != row["content_hash"]:
            changed += 1
            changed_ids.append(row["nct_id"])
        row["first_seen"] = row["fetched_at"] = db.now()
        db.upsert(conn, "trials", row, ["nct_id"], keep_existing=("first_seen",))
    if max_pages is None:  # only advance the bookmark after a complete pass
        db.set_state(conn, "ctgov_last_sync", today)
    conn.commit()
    print(f"  {seen} records received, {changed} new or changed")
    _log_run(conn, "trials", started, {"since": since, "seen": seen, "changed": changed})
    return changed_ids


# --------------------------------------------------------------------------- papers
def _store_papers(conn, papers: list[dict]) -> list[str]:
    changed = []
    known_trials = {r[0] for r in conn.execute("SELECT nct_id FROM trials")}
    for p in papers:
        old = conn.execute("SELECT content_hash FROM papers WHERE pmid=?", (p["pmid"],)).fetchone()
        if old is None or old["content_hash"] != p["content_hash"]:
            changed.append(p["pmid"])
        p["fetched_at"] = db.now()
        db.upsert(conn, "papers", p, ["pmid"])
        for nct in p["nct_ids"]:
            if nct in known_trials:
                conn.execute("INSERT OR IGNORE INTO trial_papers VALUES(?,?)", (nct, p["pmid"]))
    conn.commit()
    return changed


def update_papers(conn, trial_ids: list[str] | None = None, relink_all: bool = False) -> list[str]:
    """Pull (a) new topic literature and (b) papers citing the given trials."""
    started = db.now()
    last = db.get_state(conn, "pubmed_last_sync")
    mindate = (date.fromisoformat(last) - timedelta(days=2)) if last else \
        date.today() - timedelta(days=config.PUBMED_DAYS_BACK_FIRST_RUN)
    print(f"Papers: topic search since {mindate}")
    pmids = set(pubmed.search(config.PUBMED_TOPIC_QUERY, mindate=mindate.strftime("%Y/%m/%d")))

    if relink_all:
        trial_ids = [r[0] for r in conn.execute("SELECT nct_id FROM trials")]
    if trial_ids:
        print(f"  looking for papers citing {len(trial_ids)} trials")
        pmids |= set(pubmed.search_for_trials(trial_ids))

    new = [p for p in pmids if not conn.execute("SELECT 1 FROM papers WHERE pmid=?", (p,)).fetchone()]
    print(f"  {len(pmids)} matching papers, {len(new)} not yet stored")
    changed = _store_papers(conn, pubmed.fetch(new)) if new else []
    # papers stored earlier may cite trials that only arrived now
    conn.execute("""
        INSERT OR IGNORE INTO trial_papers
        SELECT j.value, p.pmid FROM papers p, json_each(p.nct_ids) j
        WHERE j.value IN (SELECT nct_id FROM trials)
    """)
    db.set_state(conn, "pubmed_last_sync", date.today().isoformat())
    conn.commit()
    _log_run(conn, "papers", started, {"found": len(pmids), "fetched": len(new)})
    return changed


# --------------------------------------------------------------------------- tagging
def tag_pending(conn, use_llm: bool | None = None, workers: int = 4, limit: int | None = None) -> int:
    """Tag every trial/paper that has no tags yet or whose content changed since tagging."""
    jobs = []
    for etype, table, key, text_fn in (
        ("trial", "trials", "nct_id", ctgov.tagging_text),
        ("paper", "papers", "pmid", pubmed.tagging_text),
    ):
        rows = conn.execute(f"""
            SELECT t.* FROM {table} t
            LEFT JOIN tags g ON g.entity_type=? AND g.entity_id=t.{key}
            WHERE g.entity_id IS NULL OR substr(g.source_hash, 1, 16) != t.content_hash
               OR (g.tagger LIKE 'keywords%' AND g.source_hash != t.content_hash || '|' || ?)
               OR (? AND g.tagger LIKE 'keywords%')
        """, (etype, tagger.KEYWORD_VERSION, int(bool(use_llm if use_llm is not None else tagger.llm_available())))).fetchall()
        jobs += [(etype, r[key], r["content_hash"], text_fn(dict(r))) for r in rows]
    if limit:
        jobs = jobs[:limit]
    if not jobs:
        print("Tagging: nothing to do")
        tagger.apply_trial_overrides(conn)
        return 0
    mode = "LLM" if (use_llm if use_llm is not None else tagger.llm_available()) else "keywords"
    print(f"Tagging {len(jobs)} records with {mode}")

    def work(job):
        etype, eid, h, text = job
        tags, name = tagger.tag(text, use_llm)
        return etype, eid, h, tags, name

    with ThreadPoolExecutor(max_workers=workers if mode == "LLM" else 1) as pool:
        for n, (etype, eid, h, tags, name) in enumerate(pool.map(work, jobs), 1):
            db.upsert(conn, "tags", {
                "entity_type": etype, "entity_id": eid,
                **tags.model_dump(),
                "immunosuppressed_population": int(tags.immunosuppressed_population),
                "compares_sun_protected_vs_damaged": int(tags.compares_sun_protected_vs_damaged),
                "tagger": name, "source_hash": f"{h}|{tagger.KEYWORD_VERSION}" if name == "keywords" else h,
                "tagged_at": db.now(),
            }, ["entity_type", "entity_id"])
            if n % 25 == 0:
                conn.commit()
                print(f"  {n}/{len(jobs)}")
    conn.commit()
    fixed = tagger.apply_trial_overrides(conn)
    if fixed:
        print(f"  applied {fixed} hand corrections from trial_labels.csv")
    return len(jobs)


# --------------------------------------------------------------------------- run all
def update_geo(conn, full=False, use_llm=None, max_series=None):
    """GEO datasets + the papers they cite."""
    pmids = geo.update_geo(conn, full=full, use_llm=use_llm, max_series=max_series)
    new = [p for p in pmids if not conn.execute("SELECT 1 FROM papers WHERE pmid=?", (p,)).fetchone()]
    if new:
        print(f"  storing {len(new)} papers cited by GEO series")
        _store_papers(conn, pubmed.fetch(new))


def update_other_registries(conn) -> None:
    """EU CTIS (live search) and WHO ICTRP (files exported by hand into imports/ictrp/)."""
    from . import registries
    if config.CTIS_ENABLED:
        print("EU CTIS:")
        try:
            registries.update_ctis(conn)
        except Exception as e:
            print(f"  skipped ({type(e).__name__}: {str(e)[:200]})")
    registries.import_ictrp(conn)


def update(conn, full=False, max_pages=None, skip_papers=False, relink_all=False,
           use_llm=None, tag_limit=None, skip_geo=False, max_series=None, skip_registries=False):
    changed = update_trials(conn, full=full, max_pages=max_pages)
    if not skip_registries:
        update_other_registries(conn)
        from . import approved
        print("Approved therapies:")
        approved.update(conn)
    if not skip_papers:
        update_papers(conn, trial_ids=changed, relink_all=relink_all)
    if not skip_geo:
        update_geo(conn, full=full, use_llm=use_llm, max_series=max_series)
    tag_pending(conn, use_llm=use_llm, limit=tag_limit)


# --------------------------------------------------------------------------- GEO export
def export_geo(conn, series_path: str, samples_path: str) -> tuple[int, int]:
    """Two CSVs: one row per dataset (with pairing summary) and one row per sample."""
    def write(path, rows):
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            if rows:
                w.writerow(rows[0].keys())
            for r in rows:
                w.writerow([("; ".join(map(str, v)) if isinstance(v, list) else
                             json.dumps(v) if isinstance(v, dict) else v)
                            for v in (db.loads(x) if isinstance(x, str) and x[:1] in "[{" else x for x in r)])
        return len(rows)
    series = conn.execute("""SELECT gse, title, data_type, n_samples, pub_date, states_present,
        n_patients_identified, n_paired_patients, max_states_per_patient, combos, subseries,
        design_note, labeller, pubmed_ids, 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' || gse AS url
        FROM geo_series ORDER BY n_paired_patients DESC, max_states_per_patient DESC""").fetchall()
    samples = conn.execute("""SELECT ss.gse, s.gsm, ss.patient_id, ss.tissue_state, s.title, s.source,
        s.characteristics, s.library_strategy, s.platform, ss.labeller
        FROM geo_series_samples ss JOIN geo_samples s ON s.gsm=ss.gsm
        ORDER BY ss.gse, ss.patient_id, ss.tissue_state""").fetchall()
    return write(series_path, series), write(samples_path, samples)


# --------------------------------------------------------------------------- export
EXPORT_SQL = """
SELECT t.nct_id, t.title, t.status, t.phases, t.study_type, t.start_date, t.primary_completion,
       t.last_update, t.sponsor, t.sponsor_class, t.enrollment, t.conditions, t.interventions,
       t.countries, t.has_results,
       g.tissue_states, g.intervention_classes, g.drugs, g.setting,
       g.immunosuppressed_population, g.compares_sun_protected_vs_damaged, g.one_line_summary, g.tagger,
       (SELECT group_concat(pmid) FROM trial_papers tp WHERE tp.nct_id=t.nct_id) AS linked_pmids
FROM trials t LEFT JOIN tags g ON g.entity_type='trial' AND g.entity_id=t.nct_id
ORDER BY t.last_update DESC
"""


def export_csv(conn, path: str) -> int:
    rows = conn.execute(EXPORT_SQL).fetchall()
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if rows:
            w.writerow(rows[0].keys())
        for r in rows:
            out = []
            for v in r:
                parsed = db.loads(v) if isinstance(v, str) and v[:1] in "[{" else v
                if isinstance(parsed, list):
                    parsed = "; ".join(i.get("name", "") if isinstance(i, dict) else str(i) for i in parsed)
                out.append(parsed)
            w.writerow(out)
    return len(rows)
