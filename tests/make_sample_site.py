"""Regenerate site/data/sample.json (+ sample-genes/) from the offline test fixtures.

These numbers are simulated; the page labels them as sample data.
Run from the repo root:  python tests/make_sample_site.py
"""
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tests"), str(ROOT)]

from fakes import FakeClaude, FakeSession, tool_use  # noqa: E402
from skintrials import config, db, expression, geo, net, pipeline, site  # noqa: E402

LABELS = {"design_note": "Sun-exposed skin and AK from 2 donors.", "samples": [
    {"gsm": "GSM7001", "tissue_state": "sun_exposed", "patient_id": "a"},
    {"gsm": "GSM7002", "tissue_state": "actinic_keratosis", "patient_id": "a"},
    {"gsm": "GSM7003", "tissue_state": "sun_exposed", "patient_id": "b"},
    {"gsm": "GSM7004", "tissue_state": "actinic_keratosis", "patient_id": "b"}]}


def build(out_dir=ROOT / "site" / "data"):
    tmp = Path(tempfile.mkdtemp())
    net._session = FakeSession()
    config.DB_PATH, expression.CACHE_DIR = tmp / "d.db", tmp / "cache"
    conn = db.connect(config.DB_PATH)
    pipeline.update(conn, use_llm=False)
    real_needs = geo.needs_llm
    geo.needs_llm = lambda s: True
    geo.process_series(conn, {"gse": "GSE90004", "title": "Lesional vs non-lesional skin",
                              "summary": "N = non-lesional sun-exposed skin, L = actinic keratosis.",
                              "pubmed_ids": []}, True, client=FakeClaude([[tool_use("record_labels", LABELS)]]))
    geo.needs_llm = real_needs
    conn.execute("UPDATE geo_series SET data_type='Expression profiling by array' WHERE gse='GSE90004'")
    conn.commit()
    return site.export_site(conn, out_dir, sample=True, gene_sets=ROOT / "tests" / "fixture_gene_sets.csv")


if __name__ == "__main__":
    print(build())
