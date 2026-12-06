"""SQLite storage. One file, no server; swap for Postgres later if needed."""
import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS trials (
    nct_id            TEXT PRIMARY KEY,
    title             TEXT,
    official_title    TEXT,
    status            TEXT,
    study_type        TEXT,
    phases            TEXT,      -- JSON list
    start_date        TEXT,
    primary_completion TEXT,
    last_update       TEXT,
    sponsor           TEXT,
    sponsor_class     TEXT,
    enrollment        INTEGER,
    conditions        TEXT,      -- JSON list
    keywords          TEXT,      -- JSON list
    interventions     TEXT,      -- JSON list of {type,name,description}
    primary_outcomes  TEXT,      -- JSON list of {measure,timeFrame}
    countries         TEXT,      -- JSON list
    brief_summary     TEXT,
    eligibility       TEXT,
    has_results       INTEGER,
    raw               TEXT,      -- full API record
    content_hash      TEXT,
    first_seen        TEXT,
    fetched_at        TEXT,
    source            TEXT DEFAULT 'ctgov'   -- ctgov | ctis | ictrp
);

CREATE TABLE IF NOT EXISTS papers (
    pmid        TEXT PRIMARY KEY,
    title       TEXT,
    abstract    TEXT,
    journal     TEXT,
    pub_date    TEXT,
    year        INTEGER,
    doi         TEXT,
    pub_types   TEXT,   -- JSON list
    mesh        TEXT,   -- JSON list
    nct_ids     TEXT,   -- JSON list of NCT ids mentioned in the record
    content_hash TEXT,
    fetched_at  TEXT
);

CREATE TABLE IF NOT EXISTS trial_papers (
    nct_id TEXT,
    pmid   TEXT,
    PRIMARY KEY (nct_id, pmid)
);

-- One row per tagged record (trial or paper).
CREATE TABLE IF NOT EXISTS tags (
    entity_type          TEXT,   -- 'trial' | 'paper'
    entity_id            TEXT,
    tissue_states        TEXT,   -- JSON list
    intervention_classes TEXT,   -- JSON list
    drugs                TEXT,   -- JSON list (normalised generic names)
    setting              TEXT,
    immunosuppressed_population INTEGER,
    compares_sun_protected_vs_damaged INTEGER,
    one_line_summary     TEXT,
    tagger               TEXT,   -- 'llm:<model>' | 'keywords'
    source_hash          TEXT,   -- content_hash the tags were made from
    tagged_at            TEXT,
    PRIMARY KEY (entity_type, entity_id)
);

-- GEO series (datasets) with pairing summary
CREATE TABLE IF NOT EXISTS geo_series (
    gse          TEXT PRIMARY KEY,
    title        TEXT,
    summary      TEXT,
    data_type    TEXT,     -- e.g. "Expression profiling by high throughput sequencing"
    platforms    TEXT,     -- JSON list
    n_samples    INTEGER,
    organisms    TEXT,
    pub_date     TEXT,
    pubmed_ids   TEXT,     -- JSON list
    bioproject   TEXT,
    ftp          TEXT,
    states_present TEXT,   -- JSON list of tissue states found
    n_patients_identified INTEGER,
    n_paired_patients     INTEGER,   -- patients with >= 2 different states
    max_states_per_patient INTEGER,
    combos       TEXT,     -- JSON {"sun_protected + actinic_keratosis": n_patients, ...}
    patients     TEXT,     -- JSON {patient_id: [states]}
    subseries    TEXT,     -- JSON list: series fully contained in this one (SuperSeries)
    design_note  TEXT,
    labeller     TEXT,     -- 'rules' | 'llm:<model>'
    content_hash TEXT,
    first_seen   TEXT,
    fetched_at   TEXT
);

CREATE TABLE IF NOT EXISTS geo_samples (
    gsm          TEXT PRIMARY KEY,
    title        TEXT,
    source       TEXT,
    characteristics TEXT,  -- JSON {key: value}
    organism     TEXT,
    molecule     TEXT,
    library_strategy TEXT,
    platform     TEXT,
    fetched_at   TEXT
);

-- labels live here (per series), because one sample can belong to a series and its SuperSeries
CREATE TABLE IF NOT EXISTS geo_series_samples (
    gse          TEXT,
    gsm          TEXT,
    patient_id   TEXT,
    tissue_state TEXT,
    labeller     TEXT,
    PRIMARY KEY (gse, gsm)
);

CREATE TABLE IF NOT EXISTS gene_info (
    symbol TEXT PRIMARY KEY, gene_id TEXT, name TEXT, summary TEXT, short TEXT, fetched_at TEXT
);

CREATE TABLE IF NOT EXISTS runs (
    id        INTEGER PRIMARY KEY AUTOINCREMENT,
    kind      TEXT,
    started   TEXT,
    finished  TEXT,
    details   TEXT
);

CREATE TABLE IF NOT EXISTS state (
    key   TEXT PRIMARY KEY,
    value TEXT
);

CREATE INDEX IF NOT EXISTS idx_trials_status ON trials(status);
CREATE INDEX IF NOT EXISTS idx_trials_update ON trials(last_update);
CREATE INDEX IF NOT EXISTS idx_papers_year ON papers(year);
"""


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def connect(path: str | Path) -> sqlite3.Connection:
    conn = sqlite3.connect(str(path))
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA journal_mode=WAL")
    conn.executescript(SCHEMA)
    cols = {r[1] for r in conn.execute("PRAGMA table_info(trials)")}
    if "source" not in cols:   # databases made before other registries were added
        conn.execute("ALTER TABLE trials ADD COLUMN source TEXT DEFAULT 'ctgov'")
        conn.commit()
    return conn


def connect_readonly(path: str | Path) -> sqlite3.Connection:
    """Read-only connection for the chat layer, so chat queries can never write."""
    conn = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)   # as_uri escapes # and ?
    conn.row_factory = sqlite3.Row
    return conn


def get_state(conn, key, default=None):
    row = conn.execute("SELECT value FROM state WHERE key=?", (key,)).fetchone()
    return row["value"] if row else default


def set_state(conn, key, value):
    conn.execute(
        "INSERT INTO state(key,value) VALUES(?,?) ON CONFLICT(key) DO UPDATE SET value=excluded.value",
        (key, str(value)),
    )


def upsert(conn, table: str, row: dict, pk: list[str], keep_existing: tuple = ()):
    """Insert or update. Columns in keep_existing keep their old value on update."""
    cols = list(row)
    vals = [json.dumps(v) if isinstance(v, (list, dict)) else v for v in row.values()]
    updates = ",".join(
        f"{c}=excluded.{c}" for c in cols if c not in pk and c not in keep_existing
    )
    conn.execute(
        f"INSERT INTO {table} ({','.join(cols)}) VALUES ({','.join('?' * len(cols))}) "
        f"ON CONFLICT({','.join(pk)}) DO UPDATE SET {updates}",
        vals,
    )


def loads(value, default=None):
    if value is None:
        return default if default is not None else []
    try:
        return json.loads(value)
    except (TypeError, json.JSONDecodeError):
        return value
