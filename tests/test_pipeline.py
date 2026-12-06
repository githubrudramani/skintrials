"""Run with:  python -m pytest -q   (fully offline)"""
import asyncio
import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from fakes import FakeClaude, FakeSession, text, tool_use  # noqa: E402
from skintrials import chat, config, db, net, pipeline, queries, tagger  # noqa: E402


@pytest.fixture
def env(tmp_path, monkeypatch):
    fake = FakeSession()
    monkeypatch.setattr(net, "_session", fake)
    monkeypatch.setattr(net, "_last_call", {})
    monkeypatch.setattr(config, "DB_PATH", tmp_path / "t.db")
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)
    conn = db.connect(config.DB_PATH)
    return fake, conn


def test_full_then_incremental(env):
    fake, conn = env
    pipeline.update(conn)

    assert conn.execute("SELECT count(*) FROM trials WHERE source='ctgov'").fetchone()[0] == 5
    assert conn.execute("SELECT count(*) FROM trials WHERE source='ctis'").fetchone()[0] == 1
    ct_calls = [p for u, p in fake.calls if "clinicaltrials.gov" in u]
    assert len(ct_calls) == 2 and ct_calls[1]["pageToken"] == "3"           # paged
    assert "query.term" not in ct_calls[0]                                    # no restrictive AND term
    assert '"actinic keratosis"' in ct_calls[0]["query.cond"]                 # phrases quoted
    assert conn.execute("SELECT count(*) FROM papers").fetchone()[0] == 2
    links = conn.execute("SELECT nct_id, pmid FROM trial_papers ORDER BY pmid").fetchall()
    assert [tuple(r) for r in links] == [("NCT90000002", "99000001"), ("NCT90000001", "99000002")]
    assert conn.execute("SELECT count(*) FROM tags").fetchone()[0] == 8   # 5 CT.gov + 1 CTIS trials, 2 papers

    first_seen = conn.execute("SELECT first_seen FROM trials WHERE nct_id='NCT90000001'").fetchone()[0]

    # second run: one trial changes -> only it is re-tagged, first_seen kept
    s = fake.studies[0]["protocolSection"]
    s["statusModule"]["overallStatus"] = "COMPLETED"
    s["statusModule"]["lastUpdatePostDateStruct"]["date"] = "2099-01-01"
    s["descriptionModule"]["briefSummary"] += " Now also in organ transplant recipients."
    db.set_state(conn, "ctgov_last_sync", "2099-01-01")
    fake.calls.clear()
    changed = pipeline.update_trials(conn)
    assert changed == ["NCT90000001"]
    assert "filter.advanced" in fake.calls[0][1]
    assert pipeline.tag_pending(conn) == 1
    row = conn.execute("SELECT * FROM trials WHERE nct_id='NCT90000001'").fetchone()
    assert row["status"] == "COMPLETED" and row["first_seen"] == first_seen
    tags = conn.execute("SELECT * FROM tags WHERE entity_id='NCT90000001'").fetchone()
    assert tags["immunosuppressed_population"] == 1


def test_keyword_tags():
    t = tagger.keyword_tags(
        "Title: Gene expression in sun-protected versus sun-damaged skin\nBiopsies of buttock skin and AK lesions")
    assert set(t.tissue_states) >= {"sun_protected", "sun_damaged_field", "actinic_keratosis"}
    assert t.compares_sun_protected_vs_damaged
    t2 = tagger.keyword_tags("Title: Neoadjuvant cemiplimab for cSCC\nInterventions: cemiplimab")
    assert t2.setting == "neoadjuvant" and "pd1_pdl1_immunotherapy" in t2.intervention_classes
    assert t2.drugs == ["cemiplimab"]
    # short keywords must be whole words: 'peak' is not 'ak', 'cells' is not 'cll'
    t3 = tagger.keyword_tags("Title: peak response of tumour cells")
    assert "actinic_keratosis" not in t3.tissue_states and not t3.immunosuppressed_population


def test_llm_tagger_retries_on_invalid_output():
    good = {"tissue_states": ["actinic_keratosis"], "intervention_classes": ["topical_field_therapy"],
            "drugs": ["tirbanibulin"], "setting": "field_treatment", "immunosuppressed_population": False,
            "compares_sun_protected_vs_damaged": False, "one_line_summary": "Tirbanibulin for AK."}
    bad = dict(good, tissue_states=["elbow"])
    fake = FakeClaude([[tool_use("record_tags", bad)], [tool_use("record_tags", good, "tu_2")]])
    t = tagger.llm_tags("Title: Tirbanibulin for AK", client=fake)
    assert t.drugs == ["tirbanibulin"]
    assert fake.requests[1]["messages"][-1]["content"][0]["is_error"] is True


def test_queries(env):
    fake, conn = env
    pipeline.update(conn)
    r = queries.search_trials(tissue_state="actinic_keratosis")
    assert r["total_matches"] >= 3
    assert queries.search_trials(drug="cemiplimab")["trials"][0]["nct_id"] == "NCT90000002"
    assert "NCT90000003" in [t["nct_id"] for t in queries.search_trials(immunosuppressed=True)["trials"]]
    assert queries.search_trials(status="COMPLETED")["total_matches"] == 1
    t = queries.get_trial("nct90000002")
    assert t["linked_papers"][0]["pmid"] == "99000001"
    counts = {c["value"]: c["trials"] for c in queries.trend_counts("status")["counts"]}
    assert counts["RECRUITING"] == 4   # includes the EU CTIS trial
    assert queries.trend_counts("intervention_class")["counts"]
    assert queries.search_papers(text="cemiplimab")["total_matches"] == 1
    assert queries.get_paper("99000002")["year"] == 2025
    assert queries.run_sql("DELETE FROM trials")["error"]
    assert queries.run_sql("SELECT 1; DROP TABLE trials")["error"]
    assert queries.run_sql("SELECT count(*) AS n FROM trials")["rows"] == [[6]]
    assert queries.database_overview()["trials"] == 6
    assert queries.database_overview()["trials_by_registry"] == {"ctgov": 5, "ctis": 1}
    assert queries.live_trial_search("tirbanibulin")["trials"]
    assert queries.live_pubmed_search("cemiplimab", limit=2)["papers"][0]["nct_ids"] == ["NCT90000002"]


def test_export(env, tmp_path):
    fake, conn = env
    pipeline.update(conn)
    out = tmp_path / "x.csv"
    assert pipeline.export_csv(conn, str(out)) == 6    # 5 from ClinicalTrials.gov + 1 from EU CTIS
    rows = list(csv.DictReader(open(out)))
    r = next(r for r in rows if r["nct_id"] == "NCT90000002")
    assert r["interventions"] == "Cemiplimab" and r["linked_pmids"] == "99000001"


def test_chat_loop(env):
    fake, conn = env
    pipeline.update(conn)
    claude = FakeClaude([
        [tool_use("search_trials", {"drug": "cemiplimab"})],
        [text("One neoadjuvant cemiplimab trial: NCT90000002.")],
    ])
    history = [{"role": "user", "content": "Any cemiplimab trials?"}]
    assert "NCT90000002" in chat.answer(claude, history)
    tool_result = json.loads(history[2]["content"][0]["content"])
    assert tool_result["trials"][0]["nct_id"] == "NCT90000002"
    names = {s["name"] for s in chat.tool_specs()}
    assert {"search_trials", "trend_counts", "run_sql"} <= names
    spec = next(s for s in chat.tool_specs() if s["name"] == "trend_counts")
    assert spec["input_schema"]["required"] == ["group_by"]


def test_mcp_server_in_process(env):
    fake, conn = env
    pipeline.update(conn)
    from skintrials import mcp_server
    try:
        from mcp import Client
    except ImportError:
        pytest.skip("in-process client needs mcp>=2")

    async def go():
        async with Client(mcp_server.build()) as c:
            tools = {t.name for t in (await c.list_tools()).tools}
            res = await c.call_tool("search_trials", {"drug": "nicotinamide"})
            return tools, res
    tools, res = asyncio.run(go())
    assert "get_trial" in tools and len(tools) == len(queries.ALL_TOOLS)
    assert "NCT90000003" in json.dumps(res.model_dump(), default=str)


# ---------------------------------------------------------------- GEO
from skintrials import geo  # noqa: E402


def test_geo_rules_and_pairing(env):
    fake, conn = env
    pipeline.update_geo(conn, use_llm=False)
    s1 = conn.execute("SELECT * FROM geo_series WHERE gse='GSE90001'").fetchone()
    assert json.loads(s1["states_present"]) == ["sun_protected", "sun_exposed", "actinic_keratosis", "cscc_invasive"]
    assert s1["n_paired_patients"] == 3 and s1["max_states_per_patient"] == 4

    s2 = conn.execute("SELECT * FROM geo_series WHERE gse='GSE90002'").fetchone()
    assert json.loads(s2["patients"]) == {"1": ["sun_protected", "actinic_keratosis"],
                                          "2": ["sun_protected", "actinic_keratosis"]}   # '01' == '1'
    cell = conn.execute("SELECT tissue_state FROM geo_series_samples WHERE gsm='GSM8005'").fetchone()[0]
    assert cell == "model_system"
    s3 = conn.execute("SELECT subseries FROM geo_series WHERE gse='GSE90003'").fetchone()
    assert json.loads(s3[0]) == ["GSE90002"]                                             # SuperSeries flagged

    full = queries.find_matched_sets("sun_protected,sun_exposed,actinic_keratosis,cscc_invasive")
    assert [d["gse"] for d in full["datasets"]] == ["GSE90001"] and full["datasets"][0]["patient_ids"] == ["1", "2", "3"]
    sp_ak = queries.find_matched_sets("sun_protected,actinic_keratosis", min_patients=2)
    assert {d["gse"] for d in sp_ak["datasets"]} == {"GSE90001", "GSE90002", "GSE90003"}
    assert queries.find_matched_sets("cscc_metastatic")["note"]
    with pytest.raises(ValueError):
        queries.find_matched_sets("sunburn")
    assert queries.search_datasets(paired_only=True)["total_matches"] == 3
    assert queries.search_datasets(data_type="sequencing")["datasets"][0]["gse"] == "GSE90001"
    d = queries.get_dataset("gse90001")
    assert d["patient_state_matrix"]["2"]["actinic_keratosis"] == ["GSM922"]
    assert d["papers"][0]["pmid"] == "99000001"
    assert d["linked_trials"] == []          # no trials stored in this test
    # unchanged series are skipped on the next run
    res = geo.process_series(conn, {"gse": "GSE90001"}, use_llm=False)
    assert res["changed"] is False


def test_geo_needs_llm_and_llm_labels(env):
    fake, conn = env
    samples = geo.parse_soft_samples(fake.get(geo.ACC_URL, {"acc": "GSE90004"}).text)
    geo.label_with_rules(samples)
    assert geo.needs_llm(samples)
    labels = {"design_note": "Non-lesional SE skin and AK from 2 donors.", "samples": [
        {"gsm": "GSM7001", "tissue_state": "sun_exposed", "patient_id": "a"},
        {"gsm": "GSM7002", "tissue_state": "actinic_keratosis", "patient_id": "a"},
        {"gsm": "GSM7003", "tissue_state": "sun_exposed", "patient_id": "b"},
        {"gsm": "GSM7004", "tissue_state": "actinic_keratosis", "patient_id": "b"}]}
    claude = FakeClaude([[tool_use("record_labels", labels)]])
    series = {"gse": "GSE90004", "title": "Lesional vs non-lesional", "summary": "N = non-lesional"}
    monkey_fetch = lambda gse: samples  # noqa: E731
    orig = geo.fetch_samples
    geo.fetch_samples = monkey_fetch
    try:
        geo.process_series(conn, series, use_llm=True, client=claude)
    finally:
        geo.fetch_samples = orig
    r = conn.execute("SELECT * FROM geo_series WHERE gse='GSE90004'").fetchone()
    assert r["n_paired_patients"] == 2 and r["design_note"].startswith("Non-lesional")
    assert r["labeller"].startswith("llm:")
    assert "N = non-lesional" in claude.requests[0]["messages"][0]["content"]


def test_geo_rule_edge_cases():
    st = lambda **kw: geo.rule_state({"characteristics": {}, "title": "", "source": "", **kw})  # noqa: E731
    assert st(characteristics={"tissue": "non-sun-exposed skin"}) == "sun_protected"
    assert st(characteristics={"disease state": "SCC in situ"}) == "cscc_in_situ"
    assert st(title="tumor-adjacent normal skin") == "perilesional"
    assert st(title="AK adjacent to SCC") == "actinic_keratosis"
    assert st(characteristics={"tissue": "basal cell carcinoma"}) == "other_condition"
    assert st(title="SCC12 primary tumour") == "cscc_invasive"
    assert st(title="peak 3") == "unknown"
    pid = lambda t, ch=None: geo.rule_patient({"title": t, "characteristics": ch or {}})  # noqa: E731
    assert pid("Patient_07 AK") == "7" and pid("P3_SCC") == "3" and pid("day 7 SCC") is None
    assert pid("x", {"donor id": "Donor 12"}) == "12"


def test_geo_export(env, tmp_path):
    fake, conn = env
    pipeline.update_geo(conn, use_llm=False)
    ns, nm = pipeline.export_geo(conn, str(tmp_path / "s.csv"), str(tmp_path / "m.csv"))
    assert ns == 4 and nm == 12 + 5 + 6 + 4
    first = next(csv.DictReader(open(tmp_path / "s.csv")))
    assert first["gse"] == "GSE90001"


# ---------------------------------------------------------------- gene expression
from skintrials import expression, genes  # noqa: E402

GSE90004_LABELS = {"design_note": "SE skin and AK from 2 donors.", "samples": [
    {"gsm": "GSM7001", "tissue_state": "sun_exposed", "patient_id": "a"},
    {"gsm": "GSM7002", "tissue_state": "actinic_keratosis", "patient_id": "a"},
    {"gsm": "GSM7003", "tissue_state": "sun_exposed", "patient_id": "b"},
    {"gsm": "GSM7004", "tissue_state": "actinic_keratosis", "patient_id": "b"}]}


@pytest.fixture
def geo_env(env, tmp_path, monkeypatch):
    fake, conn = env
    monkeypatch.setattr(expression, "CACHE_DIR", tmp_path / "cache")
    monkeypatch.setattr(config, "PLOTS_DIR", tmp_path / "plots")
    pipeline.update_geo(conn, use_llm=False)
    # label the ambiguous series the way Claude would
    s = {"gse": "GSE90004", "title": "Lesional vs non-lesional", "summary": "N/L", "data_type": "Expression profiling by array"}
    monkeypatch.setattr(geo, "needs_llm", lambda samples: True)
    geo.process_series(conn, s | {"pubmed_ids": []}, use_llm=True,
                       client=FakeClaude([[tool_use("record_labels", GSE90004_LABELS)]]))
    conn.execute("UPDATE geo_series SET data_type='Expression profiling by array' WHERE gse='GSE90004'")
    conn.commit()
    return fake, conn, tmp_path


def test_parsers():
    hdr, rows = expression._parse_table("!platform_table_begin\nID\tgene_assignment\n"
                                        "1\tNM_1 // KRT17 // k17 // 17q // 3872 /// NR_2 // KRT17P1 // x // 1 // 9\n"
                                        "2\t---\n!platform_table_end")
    assert expression.probe_to_genes(hdr, rows) == {"1": ["KRT17", "KRT17P1"]}
    with pytest.raises(expression.Skip):
        expression.probe_to_genes(["ID", "SEQUENCE"], [["1", "ACGT"]])
    import numpy as np
    assert np.allclose(expression.to_log2(np.array([[1024.0, 2048.0], [4.0, 8.0]])), [[10, 11], [2, 3]])
    logged = np.array([[7.0, 8.0], [3.0, 12.0]])
    assert (expression.to_log2(logged) == logged).all()
    assert expression._stub("GSE108008") == "GSE108nnn" and expression._stub("GSE503") == "GSEnnn"


def test_gene_expression_end_to_end(geo_env):
    fake, conn, tmp = geo_env
    res = genes.gene_expression(conn, "krt17", out_dir=tmp / "plots")
    assert res["found"] and res["datasets_used"] == 3
    by = {d["dataset"]: d for d in res["datasets"]}
    rna = by["GSE90001"]
    assert list(rna["by_stage"]) == ["sun_protected", "sun_exposed", "actinic_keratosis", "cscc_invasive"]
    meds = [v["median"] for v in rna["by_stage"].values()]
    assert meds == sorted(meds) and rna["kruskal_p"] < 0.05 and rna["n_paired_patients"] == 3
    arr = by["GSE90002"]
    assert arr["by_stage"]["sun_protected"]["n"] == 2 and arr["by_stage"]["actinic_keratosis"]["median"] == 8.2
    assert "model_system" not in arr["by_stage"]                       # HaCaT excluded
    u133 = by["GSE90004"]
    assert abs(u133["by_stage"]["sun_exposed"]["median"] - 7.73) < 0.02  # log2 applied, bright probe kept
    assert {"gse": "GSE90003", "reason": "SuperSeries (uses GSE90002 instead)"} in res["skipped"]
    assert res["pooled"]["by_stage_z"]["cscc_invasive"]["median"] > res["pooled"]["by_stage_z"]["sun_protected"]["median"]
    assert Path(res["plot"]).stat().st_size > 20000 and Path(res["csv"]).exists()
    # second call is served from cache: no new downloads
    fake.calls.clear()
    genes.gene_expression(conn, "KRT17", out_dir=tmp / "plots")
    assert not [u for u, _ in fake.calls if "matrix" in u or "download" in u]


def test_gene_alias_and_missing(geo_env):
    fake, conn, tmp = geo_env
    res = genes.gene_expression(conn, "P53", out_dir=tmp / "plots")      # alias -> TP53, RNA-seq only
    assert res["datasets_used"] == 1
    assert any("not measured" in s["reason"] for s in res["skipped"])
    none = genes.gene_expression(conn, "NOTAGENE1", out_dir=tmp / "plots")
    assert none["found"] is False and none["hint"]
    assert genes.gene_expression(conn, "rm -rf /")["error"]


def test_paired_wilcoxon():
    recs = []
    for p in range(6):
        recs += [{"state": "sun_protected", "patient": str(p), "value": 1.0 + p * .1},
                 {"state": "actinic_keratosis", "patient": str(p), "value": 2.0 + p * .1 + (p % 2) * .05}]
    st = genes.panel_stats(recs)
    pr = st["paired"][0]
    assert pr["comparison"] == "AK vs SP" and pr["n_patients"] == 6 and pr["wilcoxon_p"] < 0.05


def test_gene_tool_via_chat_and_mcp(geo_env):
    fake, conn, tmp = geo_env
    out = json.loads(chat.call_tool("gene_expression", {"gene": "KRT17", "stages": "sun_protected,actinic_keratosis"}))
    assert out["found"] and all(set(d["by_stage"]) <= {"sun_protected", "actinic_keratosis"} for d in out["datasets"])
    from skintrials import mcp_server
    try:
        from mcp import Client
    except ImportError:
        pytest.skip("needs mcp>=2")

    async def go():
        async with Client(mcp_server.build()) as c:
            return await c.call_tool("gene_expression", {"gene": "KRT17"})
    res = asyncio.run(go())
    kinds = [c.type for c in res.content]
    assert "image" in kinds and "text" in kinds


# ---------------------------------------------------------------- website export
def test_export_site(geo_env):
    fake, conn, tmp = geo_env
    from skintrials import site
    pipeline.update_trials(conn)
    pipeline.tag_pending(conn, use_llm=False)
    res = site.export_site(conn, tmp / "site", ["KRT17", "NOTAGENE1"])
    d = json.load(open(res["file"]))
    assert d["sample"] is False and d["genes"] == ["KRT17"]
    assert d["counts"]["trials"] == 5 and d["counts"]["paired_datasets"] == 3   # SuperSeries not counted
    assert d["stage_counts"]["SP"]["datasets"] == 2 and d["stage_counts"]["AK"]["trials"] >= 3
    t = next(x for x in d["trials"] if x["id"] == "NCT90000002")
    assert t["st"] == ["cSCC"] and t["ph"] == "2"
    g = json.load(open(tmp / "site" / "genes" / "KRT17.json"))
    assert {p["key"] for p in g["panels"]} == {"GSE90001", "GSE90002", "GSE90004"}
    assert all(len(r) == 4 for p in g["panels"] for r in p["recs"])
    assert not list((tmp / "site" / "genes").glob("*.png"))
    m = {x["comparison"]: x for x in g["meta"]}
    assert "AK vs SP" in m and m["AK vs SP"]["k"] >= 1 and m["AK vs SP"]["g"] > 0   # KRT17 up in AK
    assert all("q" in x for x in g["meta"]) and abs(sum(s["w"] for s in m["AK vs SP"]["studies"]) - 1) < 0.01
    assert d["meta"]["genes"]["KRT17"]["AK vs SP"][3] is not None


def test_meta_statistics():
    from skintrials import genes as G
    r = G.random_effects([(1, .2), (.5, .1), (2, .3)])
    assert abs(r["g"] - 1.0745) < 1e-3 and abs(r["i2"] - 64.8) < 0.1           # DL estimate = statsmodels
    assert abs(r["lo"] - (-0.7734)) < 1e-3 and abs(r["p"] - 0.1295) < 1e-3     # HKSJ: t(2) x DL se x sqrt(q_hk)
    assert "pi" in r and r["pi"][0] < r["lo"] and r["pi"][1] > r["hi"]       # prediction interval is wider
    loo = G.leave_one_out([(1, .2), (.5, .1), (2, .3)], ["A", "B", "C"])
    assert loo["most"] == "C" and loo["min"] < 1.0745 < loo["max"]
    json.dumps(loo)                                                         # plain types, writable to the site
    assert G.leave_one_out([(1, .2), (.5, .1)], ["A", "B"]) is None
    one = G.random_effects([(0.8, 0.04)])
    assert one["method"] == "single dataset" and abs(one["lo"] - (0.8 - 1.96 * 0.2)) < 1e-9
    recs = [{"state": "sun_protected", "patient": f"P{i}", "gsm": f"a{i}", "value": v} for i, v in enumerate([1, 2, 3, 4, 5])]
    recs += [{"state": "sun_exposed", "patient": f"P{i}", "gsm": f"b{i}", "value": v + .5 + .1 * i} for i, v in enumerate([1, 2, 3, 4, 5])]
    e = G.effect_size(recs, {"sun_exposed"}, {"sun_protected"})
    assert e["design"] == "paired, 5 patients" and e["v"] < 0.01     # pairs are far more precise than two groups
    recs += [{"state": "sun_exposed", "patient": "P0", "gsm": "c0", "value": 100.0}]
    assert G.effect_size(recs, {"sun_exposed"}, {"sun_protected"})["n"] == 5   # 2nd sample of P0 averaged, not added
    assert G.bh_adjust([0.01, None, 0.04, 0.03, 0.5]) == [0.04, None, 0.0533, 0.0533, 0.5]
    assert G.hedges_g([1, 1], [2, 2]) is None   # no spread -> no effect size


# ---------------------------------------------------------------- gene sets
FIXTURE_SETS = Path(__file__).resolve().parent / "fixture_gene_sets.csv"


def test_load_gene_sets_and_find():
    gs = genes.load_gene_sets(FIXTURE_SETS)["groups"]
    assert gs[0]["name"] == "Demo project" and gs[0]["note"].startswith("Demo note")
    sig = genes.find_set("demo signature", FIXTURE_SETS)
    assert sig["genes"] == ["KRT17", "GENE1", "GENE2", "GENE3"]          # mouse-only gene dropped
    assert genes.load_gene_sets("does_not_exist.csv") == {"groups": []}


def test_alias_resolution_is_safe(geo_env):
    fake, conn, tmp = geo_env
    genes.gene_expression(conn, "KRT17", out_dir=tmp / "p")              # loads RNA-seq -> caches annotation
    expression._ALIASES = None
    assert expression.candidates("P53")[:2] == ["P53", "TP53"]
    assert "GENE0" not in expression.candidates("TP53")                   # ambiguous alias ignored
    import numpy as np
    arr = expression.Panel("X", "X", "GPLx", "array", "log2", np.array(["TP53"]), np.array(["s"]), np.zeros((1, 1)))
    assert arr.row("p53") is not None and arr.row("LFS1") is not None


def test_set_expression(geo_env):
    fake, conn, tmp = geo_env
    res = genes.set_expression(conn, "Demo signature", ["KRT17", "GENE1", "GENE2", "GENE3"], out_dir=tmp / "p")
    assert res["found"] and res["file_stem"] == "set-Demo-signature"
    by = {d["dataset"]: d for d in res["datasets"]}
    assert set(by) == {"GSE90001", "GSE90002", "GSE90004"}
    assert by["GSE90002"]["genes_used"] == ["KRT17", "GENE1", "GENE2", "GENE3"]
    assert all(abs(v["median"]) < 3 for d in res["datasets"] for v in d["by_stage"].values())   # z-scale
    none = genes.set_expression(conn, "x", ["NOTAGENE1", "NOTAGENE2"], out_dir=tmp / "p")
    assert none["found"] is False and any("only 0 of 2" in s["reason"] for s in none["skipped"])


def test_gene_set_tool_and_site_groups(geo_env, monkeypatch):
    fake, conn, tmp = geo_env
    monkeypatch.setattr(config, "GENE_SETS_FILE", FIXTURE_SETS)
    out = json.loads(chat.call_tool("gene_set_score", {"set_name": "Demo signature"}))
    assert out["found"] and out["project_note"].startswith("Demo note")
    assert "available_sets" in json.loads(chat.call_tool("gene_set_score", {"set_name": "nope"}))
    assert json.loads(chat.call_tool("gene_set_score", {"genes": "KRT17,GENE1,GENE2"}))["found"]
    assert json.loads(chat.call_tool("list_gene_sets", {}))["groups"][0]["group"] == "Demo project"

    from skintrials import site
    res = site.export_site(conn, tmp / "site", gene_sets=FIXTURE_SETS)
    d = json.load(open(res["file"]))
    items = {i["label"]: i for i in d["groups"][0]["items"]}
    assert items["Demo signature"]["t"] == "set" and items["Demo signature"]["ok"]
    assert items["Unmeasured signature"]["ok"] is False
    assert items["TP53"]["ok"] and items["NOTAGENE1"]["ok"] is False
    assert res["not_measured"] == ["NOTAGENE1", "NOTAGENE2"]
    sig = json.load(open(tmp / "site" / "genes" / "set-Demo-signature.json"))
    assert sig["panels"][0]["used"] and "missing" in sig["panels"][0]
    assert not list((tmp / "site" / "genes").glob("*.csv"))


# ---------------------------------------------------------------- agents
def test_agent_normalisation():
    from skintrials import agents
    n = lambda s, t="DRUG": agents.normalise(s, t)  # noqa: E731
    assert n("Cemiplimab (REGN2810) 350 mg IV")[0] == ["cemiplimab"]
    assert n("Libtayo")[0] == ["cemiplimab"] and n("MK-3475")[0] == ["pembrolizumab"]
    assert n("Placebo for tirbanibulin")[0] == ["placebo / vehicle / control"]
    assert n("Calcipotriene 0.005% + 5-FU 5% cream")[0] == ["calcipotriol", "fluorouracil"]
    assert n("LEO 43204 0.037% gel")[0] == ["ingenol disoxate (LEO 43204)"]
    assert n("ALA-PDT with BF-200 ALA")[0] == ["aminolevulinic acid (ALA)"]   # unspecified PDT dropped
    assert n("2940-nm Er:YAG AFL pretreatment", "PROCEDURE") == ([], ["laser"])
    assert n("Computed Tomography", "PROCEDURE") == ([], ["assessment / sampling (non-therapeutic)"])
    assert n("Lenvatinib pill")[0] == ["lenvatinib"]
    assert n("XYZ-123 topical gel 2%")[0] == ["xyz-123"]                        # unknown code kept, cleaned
    assert n("Mohs surgery", "PROCEDURE") == ([], ["surgery / excision"])
    ag, oi, it = agents.trial_agents([{"name": "Imiquimod 5% cream", "type": "DRUG"},
                                      {"name": "Vehicle cream", "type": "DRUG"},
                                      {"name": "Cryotherapy", "type": "PROCEDURE"}])
    assert ag == ["imiquimod", "placebo / vehicle / control"] and oi == ["cryotherapy"] and it == ["drug", "procedure"]


def test_site_trials_have_agents(geo_env):
    fake, conn, tmp = geo_env
    from skintrials import site
    pipeline.update_trials(conn)
    pipeline.tag_pending(conn, use_llm=False)
    d = json.load(open(site.export_site(conn, tmp / "s", ["KRT17"])["file"]))
    t = {x["id"]: x for x in d["trials"]}
    assert t["NCT90000002"]["ag"] == ["cemiplimab"] and t["NCT90000002"]["c"] == ["Australia", "United States"]
    assert t["NCT90000005"]["ag"] == ["calcipotriol", "fluorouracil"]
    assert t["NCT90000004"]["ag"] == [] and "pl" in t["NCT90000004"]


# ---------------------------------------------------------------- combinations and gene info
def test_arm_combinations():
    from skintrials import agents
    study = {"protocolSection": {"armsInterventionsModule": {"armGroups": [
        {"interventionNames": ["Drug: Cemiplimab", "Drug: Ipilimumab"]},
        {"interventionNames": ["Drug: Cemiplimab"]},                       # monotherapy arm
        {"interventionNames": ["Drug: Pembrolizumab", "Drug: Placebo"]},    # placebo is not a partner
        {"interventionNames": ["Drug: Libtayo", "Biological: Yervoy"]},     # same pair via brands: no duplicate
    ]}}}
    assert agents.arm_combinations(study) == [["cemiplimab", "ipilimumab"]]
    assert agents.arm_combinations({}) == []


def test_short_bio():
    from skintrials import geneinfo
    assert geneinfo.short_bio("This gene encodes a member of the keratin family. More.") == "Member of the keratin family"
    assert geneinfo.short_bio("The protein encoded by this gene is a receptor tyrosine kinase. X") == "Receptor tyrosine kinase"
    assert geneinfo.short_bio(None) == ""
    long = "This gene encodes " + "word " * 80
    assert len(geneinfo.short_bio(long)) <= 171 and geneinfo.short_bio(long).endswith("…")


def test_site_combos_and_gene_info(geo_env):
    fake, conn, tmp = geo_env
    from skintrials import site
    pipeline.update_trials(conn)
    pipeline.tag_pending(conn, use_llm=False)
    d = json.load(open(site.export_site(conn, tmp / "s", ["KRT17", "TP53"])["file"]))
    t = {x["id"]: x for x in d["trials"]}
    assert t["NCT90000005"]["cb"] == [["calcipotriol", "fluorouracil"]]     # duplicate arm and placebo arm collapse
    assert t["NCT90000002"]["cb"] == []                                     # drug + surgery is not a drug combination
    assert d["gene_info"]["KRT17"]["name"] == "keratin 17"
    assert d["gene_info"]["KRT17"]["desc"].startswith("Type I intermediate filament chain keratin 17")
    assert d["gene_info"]["TP53"]["desc"] == ("Tumor suppressor protein containing transcriptional activation, "
                                              "DNA binding, and oligomerization domains")


def test_pdt_is_not_a_partner_of_its_photosensitiser():
    from skintrials import agents
    study = {"protocolSection": {"armsInterventionsModule": {"armGroups": [
        {"interventionNames": ["Drug: Ameluz", "Procedure: Photodynamic therapy"]},
        {"interventionNames": ["Drug: Calcitriol", "Procedure: Photodynamic therapy"]}]}}}
    assert agents.arm_combinations(study) == [["photodynamic therapy (unspecified)", "vitamin D"]]
    ag, _, _ = agents.trial_agents([{"name": "BF-200 ALA", "type": "DRUG"}, {"name": "PDT", "type": "PROCEDURE"}])
    assert ag == ["aminolevulinic acid (ALA)"]


# ---------------------------------------------------------------- recovering more GEO datasets
def test_rules_guard_non_skin_and_cell_lines():
    st = lambda **kw: geo.rule_state({"characteristics": {}, "title": "", "source": "", **kw})  # noqa: E731
    assert st(title="CSCC_F1_T", characteristics={"tissue": "cervix", "phenotype": "cancer"}) == "other_condition"
    assert st(title="cSCC_1", characteristics={"tissue": "Lung"}) == "other_condition"
    assert st(title="cSCC 4", characteristics={"tissue": "skin", "note": "kidney transplant recipient"}) == "cscc_invasive"
    assert st(title="UT-SCC12A", characteristics={"tissue": "Cutaneous SCC", "cell line": "UT-SCC12A"}) == "model_system"
    assert st(title="cSCC tumor 1", characteristics={"cell line": "skin cell", "tissue type": "cSCC tumor"}) == "cscc_invasive"
    assert st(title="Si2AK-1") != "actinic_keratosis" and st(title="AK144841 high") != "actinic_keratosis"
    assert st(characteristics={"tissue type": "EMPD tumor"}) == "other_condition"
    assert st(title="Butt, Young") == "sun_protected" and st(source="photoaging(Arm) skin") == "sun_exposed"
    assert st(characteristics={"lesion type": "Non Lesion"}) == "perilesional"


def test_manual_labels_and_local_relabel(geo_env, tmp_path, monkeypatch):
    fake, conn, tmp = geo_env
    labels = tmp_path / "labels.csv"
    labels.write_text("gse,field,pattern,tissue_state,patient,note\n"
                      "GSE90002,characteristics,sun-protected,sun_exposed,,test override\n"
                      "GSE90002,title,biopsy 4,unknown,,\n")
    monkeypatch.setattr(config, "GEO_LABELS_FILE", labels)
    n = geo.relabel_stored(conn)
    assert n == 4
    rows = dict(conn.execute("SELECT gsm, tissue_state FROM geo_series_samples WHERE gse='GSE90002'").fetchall())
    assert rows["GSM8001"] == "sun_exposed" and rows["GSM8004"] == "unknown" and rows["GSM8002"] == "actinic_keratosis"
    r = conn.execute("SELECT * FROM geo_series WHERE gse='GSE90002'").fetchone()
    assert r["labeller"] == "manual" and json.loads(r["patients"])["1"] == ["sun_exposed", "actinic_keratosis"]
    labels.write_text("gse,field,pattern,tissue_state,patient,note\nGSE90002,title,x,not_a_state,,\n")
    with pytest.raises(ValueError):
        geo.load_overrides()


def test_refseq_only_platform(monkeypatch, tmp_path):
    monkeypatch.setattr(expression, "CACHE_DIR", tmp_path)
    ft = "# feature\tclass\tproduct_accession\tsymbol\nmRNA\twith_protein\tNM_000422.3\tKRT17\nmRNA\twith_protein\tNM_000546.6\tTP53\n"
    monkeypatch.setattr(expression, "_download", lambda url, params=None: ft.encode())
    hdr = ["ID", "RANGE_GB", "GB_ACC", "SPOT_ID"]
    rows = [["16000001", "NC_000017.11", "NM_000422", "chr17"], ["16000002", "NC_000017.11", "NR_999999", "chr17"],
            ["16000003", "", "", "NM_000546 // RefSeq // tumor protein p53 (TP53)"]]
    assert expression.probe_to_genes(hdr, rows) == {"16000001": ["KRT17"], "16000003": ["TP53"]}


def test_supplementary_counts_table(monkeypatch, tmp_path):
    monkeypatch.setattr(expression, "CACHE_DIR", tmp_path)
    monkeypatch.setattr(expression, "SUPPL_MIN_GENES", 3)
    import gzip as gz
    annot = "GeneID\tSymbol\tSynonyms\tEnsemblGeneID\n3872\tKRT17\t\tENSG00000128422\n7157\tTP53\tP53\tENSG00000141510\n" + \
            "".join(f"{100 + i}\tG{i}\t\tENSG{i:011d}\n" for i in range(5))
    table = "gene_id\tP1_SP\tP1_AK\tP2_SP\tP2_AK\tjunk\n" + \
            "ENSG00000128422.5\t100\t900\t120\t1000\t1\n" + "ENSG00000141510\t500\t480\t510\t490\t1\n" + \
            "".join(f"ENSG{i:011d}\t{100000 * (i + 1)}\t{100000 * (i + 1)}\t{100000 * (i + 1)}\t{100000 * (i + 1)}\t1\n" for i in range(5))
    listing = '<a href="GSE1_RAW.tar">x</a>  2024-01-01 10:00  2.0G\n<a href="GSE1_raw_counts.tsv.gz">x</a>  2024-01-01 10:00  1.2M\n'

    def dl(url, params=None):
        if params and params.get("file", "").startswith("Human."):
            return annot.encode()
        if url.endswith("/suppl/"):
            return listing.encode()
        if url.endswith("raw_counts.tsv.gz"):
            return table.encode()
        raise FileNotFoundError(url)
    monkeypatch.setattr(expression, "_download", dl)
    samples = [{"gsm": f"GSM{i}", "title": t, "source": "skin", "characteristics": {}, "state": st}
               for i, (t, st) in enumerate([("P1_SP", "sun_protected"), ("P1_AK", "actinic_keratosis"),
                                            ("P2_SP", "sun_protected"), ("P2_AK", "actinic_keratosis")])]
    p = expression.load_supplementary_panel("GSE1", samples)
    assert list(p.samples) == ["GSM0", "GSM1", "GSM2", "GSM3"] and p.scale.startswith("log2 CPM")
    krt = p.row("KRT17")
    assert krt[1] > krt[0] and krt[3] > krt[2]          # AK above SP in both patients
    assert p.row("P53") is not None                       # alias works on authors' tables too
    # skip text says why when columns don't match
    bad = [dict(s, title=f"other{i}", gsm=f"GSMX{i}") for i, s in enumerate(samples)]
    with pytest.raises(expression.Skip, match="could not be matched"):
        expression.load_supplementary_panel("GSE1", bad)


def test_supplementary_sideways_table(monkeypatch, tmp_path):
    """GeoMx-style export: one row per AOI with metadata columns, one column per gene."""
    monkeypatch.setattr(expression, "CACHE_DIR", tmp_path)
    monkeypatch.setattr(expression, "SUPPL_MIN_GENES", 3)
    genes = ["KRT17", "TP53"] + [f"G{i}" for i in range(1100)]
    annot = "GeneID\tSymbol\tSynonyms\tEnsemblGeneID\n3872\tKRT17\t\t\n7157\tTP53\t\t\n" + \
            "".join(f"{100 + i}\tG{i}\t\t\n" for i in range(1100))
    aois = ["88-1-PanCK-", "88-1-PanCK+", "88-3-PanCK-", "88-3-PanCK+"]
    lines = ["sample_id,RawReads," + ",".join(genes)]
    for k, a in enumerate(aois):
        lines.append(f"{a},12345," + ",".join(str(5 + k + (2 if g == 'KRT17' and k % 2 else 0)) for g in genes))
    table = "\n".join(lines) + "\n"
    listing = '<a href="GSE2_log2_Q3.csv.gz">x</a>  2024-01-01 10:00  3.0M\n'

    def dl(url, params=None):
        if params and params.get("file", "").startswith("Human."):
            return annot.encode()
        return listing.encode() if url.endswith("/suppl/") else table.encode()
    monkeypatch.setattr(expression, "_download", dl)
    samples = [{"gsm": f"GSM{i}", "title": a, "source": "Skin", "characteristics": {},
                "state": "actinic_keratosis" if i < 2 else "sun_protected"} for i, a in enumerate(aois)]
    ps = expression.load_supplementary_panels("GSE2", samples)
    assert [x.key for x in ps] == ["GSE2-epidermis", "GSE2-dermis"]      # PanCK+ and PanCK- kept apart
    assert sorted(ps[0].samples) == ["GSM1", "GSM3"] and sorted(ps[1].samples) == ["GSM0", "GSM2"]
    p = ps[0]
    # same table with the title split over several metadata columns (ScanLabel, ROILabel, SegmentLabel)
    meta = [("88", 1, "PanCK-"), ("88", 1, "PanCK+"), ("88", 3, "PanCK-"), ("88", 3, "PanCK+")]
    lines2 = ["ScanLabel,ROILabel,SegmentLabel,RawReads," + ",".join(genes)]
    for k, (a, b, c) in enumerate(meta):
        lines2.append(f"{a},{b},{c},999," + ",".join(str(5 + k + (2 if g == 'KRT17' and k % 2 else 0)) for g in genes))
    table2 = "\n".join(lines2) + "\n"
    monkeypatch.setattr(expression, "_download", lambda url, params=None: annot.encode() if params else
                        (listing.encode() if url.endswith("/suppl/") else table2.encode()))
    p2 = expression.load_supplementary_panels("GSE2", samples)
    assert len(p2) == 2 and dict(zip(p2[0].samples, p2[0].row("KRT17")))["GSM3"] == 5 + 3 + 2
    assert "RAWREADS" not in set(p.genes) and p.row("KRT17") is not None
    k = dict(zip(p.samples, p.row("KRT17")))
    assert k["GSM3"] - k["GSM1"] == 2      # epidermis panel: 5+3+2 vs 5+1+2
    assert "PanCK+" in p.platform


def test_supplementary_rows_labelled_from_table(monkeypatch, tmp_path):
    """No key links table rows to GSM ids, but each row carries its region: label rows with geo_labels.csv."""
    monkeypatch.setattr(expression, "CACHE_DIR", tmp_path)
    monkeypatch.setattr(expression, "SUPPL_MIN_GENES", 3)
    labels = tmp_path / "labels.csv"
    labels.write_text("gse,field,pattern,tissue_state,patient,note\nGSE3,characteristics,region: AK,actinic_keratosis,,\n"
                      "GSE3,characteristics,region: Sun Protected,sun_protected,,\n")
    monkeypatch.setattr(config, "GEO_LABELS_FILE", labels)
    genes = ["KRT17"] + [f"G{i}" for i in range(1100)]
    annot = "GeneID\tSymbol\tSynonyms\tEnsemblGeneID\n3872\tKRT17\t\t\n" + "".join(f"{100 + i}\tG{i}\t\t\n" for i in range(1100))
    lines = ["Sample Name,region,AOI," + ",".join(genes)]
    for k, reg in enumerate(["AK Edge", "AK Center", "Sun Protected", "Sun Protected"]):
        lines.append(f"slide 086 | 00{k} | PanCK-,{reg},PanCK-," + ",".join(str(8 if (g == 'KRT17' and k < 2) else 5) for g in genes))
    table = "\n".join(lines) + "\n"
    monkeypatch.setattr(expression, "_download", lambda url, params=None: annot.encode() if params else
                        ('<a href="GSE3_Q3.csv.gz">x</a> 1.0M\n'.encode() if url.endswith("/suppl/") else table.encode()))
    samples = [{"gsm": f"GSM{i}", "title": f"88-{i}-PanCK-", "source": "Skin", "characteristics": {}, "state": "sun_protected"}
               for i in range(4)]
    p = expression.load_supplementary_panel("GSE3", samples)
    assert p.labels == {"GSE3_row0": ["actinic_keratosis", None], "GSE3_row1": ["actinic_keratosis", None],
                        "GSE3_row2": ["sun_protected", None], "GSE3_row3": ["sun_protected", None]}
    k = p.row("KRT17")
    assert k[0] == 8 and k[2] == 5


# ---------------------------------------------------------------- improvements round
def test_keyword_tags_ignore_exclusion_criteria():
    t = tagger.keyword_tags("Title: Tirbanibulin for actinic keratosis\nConditions: Actinic Keratosis\n"
                            "Interventions: DRUG: Tirbanibulin\nSummary: Field treatment.\n"
                            "Eligibility: Inclusion Criteria: adults with AK. Exclusion Criteria: history of cutaneous "
                            "squamous cell carcinoma; organ transplant recipients; prior imiquimod")
    assert t.tissue_states == ["actinic_keratosis"] and t.drugs == ["tirbanibulin"]
    assert t.immunosuppressed_population is False
    t2 = tagger.keyword_tags("Title: Nicotinamide for skin cancer prevention\nConditions: Keratinocyte Carcinoma\n"
                             "Eligibility: Inclusion Criteria: kidney transplant recipients. Exclusion Criteria: none")
    assert t2.immunosuppressed_population is True


def test_trial_label_overrides(env, tmp_path, monkeypatch):
    fake, conn = env
    pipeline.update_trials(conn)
    pipeline.tag_pending(conn, use_llm=False)
    f = tmp_path / "trial_labels.csv"
    f.write_text("id,tissue_states,note\nNCT90000005,actinic_keratosis;sun_damaged_field,cSCC only mentioned as follow-up\n")
    monkeypatch.setattr(config, "TRIAL_LABELS_FILE", f)
    assert tagger.apply_trial_overrides(conn) == 1
    r = conn.execute("SELECT tissue_states, tagger FROM tags WHERE entity_id='NCT90000005'").fetchone()
    assert json.loads(r[0]) == ["actinic_keratosis", "sun_damaged_field"] and r[1].endswith("+manual")
    assert pipeline.tag_pending(conn, use_llm=False) == 0          # overrides don't trigger re-tagging
    f.write_text("id,tissue_states,note\nNCT90000005,elbow,\n")
    with pytest.raises(ValueError):
        tagger.apply_trial_overrides(conn)


def test_agent_cleanup():
    from skintrials import agents as a
    assert a.normalise("Methyl aminolaevulinate", "DRUG")[0] == ["methyl aminolevulinate (MAL)"]
    assert a.normalise("Photodynamic therapy", "PROCEDURE", "MAL cream for 3 h, then red light")[0] == ["methyl aminolevulinate (MAL)"]
    assert a.normalise("Imatinib mesylate", "DRUG")[0] == ["imatinib"]
    assert a.normalise("LAS41007 b.i.d", "DRUG")[0] == ["las41007"]
    assert a.normalise("Experimental", "DRUG")[0] == []
    assert a.normalise("Microarray analysis", "OTHER")[1] == ["assessment / sampling (non-therapeutic)"]
    ag, _, _ = a.trial_agents([{"name": "PDT", "type": "PROCEDURE"}], "Daylight PDT with Ameluz for actinic keratosis")
    assert ag == ["aminolevulinic acid (ALA)"]


def test_split_compartments_labelled_rows():
    import numpy as np
    P = expression.Panel("GSE9", "GSE9", "authors' table (rows labelled from the table)", "rnaseq", "log2",
                         np.array(["A", "B"]), np.array([f"GSE9_row{i}" for i in range(4)]),
                         np.arange(8, dtype=np.float32).reshape(2, 4),
                         {f"GSE9_row{i}": ["actinic_keratosis" if i < 2 else "sun_protected", None] for i in range(4)})
    comp = {f"GSE9_row{i}": expression._compartment(t) for i, t in
            enumerate(["slide 1 | PanCK+", "slide 1 | PanCK-", "slide 2 | PanCK+", "slide 2 | PanCK−"])}
    out = expression.split_compartments(P, comp)
    assert [p.key for p in out] == ["GSE9-epidermis", "GSE9-dermis"]
    assert set(out[0].labels) == {"GSE9_row0", "GSE9_row2"} and out[0].values.shape == (2, 2)
    assert expression.split_compartments(P, {k: "dermis" for k in comp}) == [P]


def test_ctis_and_ictrp(env, tmp_path):
    from skintrials import registries
    fake, conn = env
    pipeline.update_trials(conn)
    c = registries.update_ctis(conn, terms=["actinic keratosis", "cutaneous squamous cell carcinoma"])
    assert c["new"] == 1 and c["duplicate"] == 1            # the cemiplimab study is already on CT.gov
    r = conn.execute("SELECT * FROM trials WHERE nct_id='2024-512345-11-00'").fetchone()
    assert r["source"] == "ctis" and r["status"] == "RECRUITING" and json.loads(r["phases"]) == ["PHASE3"]
    assert json.loads(r["countries"]) == ["Denmark", "Sweden"] and r["start_date"] == "2024-03-15"
    assert {i["name"] for i in json.loads(r["interventions"])} == {"Metvix", "Aldara"}
    assert registries.update_ctis(conn, terms=["actinic keratosis"])["same"] == 1   # re-run: nothing changes
    # ICTRP export (XML) with one new trial, one that is a ClinicalTrials.gov record, one cross-registered
    d = tmp_path / "ictrp"
    d.mkdir()
    (d / "export.xml").write_text("""<Trials_downloaded_from_ICTRP>
<Trial><TrialID>ACTRN12624000001</TrialID><Public_title>Nicotinamide for actinic keratosis in Queensland</Public_title>
<Recruitment_Status>Recruiting</Recruitment_Status><Phase>Phase 3</Phase><Countries>Australia</Countries>
<Condition>Actinic keratosis;Keratinocyte cancer</Condition><Intervention>Drug: Nicotinamide 500 mg</Intervention>
<Date_registration>05/01/2024</Date_registration><web_address>https://anzctr.org.au/x</web_address></Trial>
<Trial><TrialID>NCT90000001</TrialID><Public_title>dup</Public_title></Trial>
<Trial><TrialID>ISRCTN1</TrialID><Public_title>Other title</Public_title><Secondary_IDs>NCT90000003</Secondary_IDs></Trial>
</Trials_downloaded_from_ICTRP>""")
    i = registries.import_ictrp(conn, d)
    assert i["new"] == 1 and i["duplicate"] == 2
    pipeline.tag_pending(conn, use_llm=False)
    from skintrials import site
    t = {x["id"]: x for x in site._trials(conn)}
    assert t["ACTRN12624000001"]["src"] == "ictrp" and t["ACTRN12624000001"]["url"] == "https://anzctr.org.au/x"
    assert "AK" in t["2024-512345-11-00"]["st"] and t["2024-512345-11-00"]["url"].startswith("https://euclinicaltrials.eu")
    assert "methyl aminolevulinate (MAL)" in t["2024-512345-11-00"]["ag"] and "imiquimod" in t["2024-512345-11-00"]["ag"]
    assert "src" not in t["NCT90000001"]


def test_singlecell_pseudobulk(monkeypatch, tmp_path):
    import gzip as gz
    import h5py
    import numpy as np
    from skintrials import singlecell
    monkeypatch.setattr(expression, "CACHE_DIR", tmp_path / "cache")
    monkeypatch.setattr(expression, "SUPPL_MIN_GENES", 2)
    annot = "GeneID\tSymbol\tSynonyms\tEnsemblGeneID\n3872\tKRT17\t\tENSG00000128422\n7157\tTP53\t\tENSG00000141510\n"
    monkeypatch.setattr(expression, "_download", lambda url, params=None: annot.encode())
    src = tmp_path / "src"
    src.mkdir()
    # sample 1: Matrix Market trio (3 genes x 2 cells; third feature is an antibody tag and is ignored)
    (src / "GSM1_features.tsv.gz").write_bytes(gz.compress(
        b"ENSG00000128422\tKRT17\tGene Expression\nENSG00000141510\tTP53\tGene Expression\nAB1\tCD3_TotalSeqB\tAntibody Capture\n"))
    (src / "GSM1_matrix.mtx.gz").write_bytes(gz.compress(
        b"%%MatrixMarket matrix coordinate integer general\n%\n3 2 4\n1 1 30\n1 2 10\n2 2 60\n3 1 999\n"))
    (src / "GSM1_barcodes.tsv.gz").write_bytes(gz.compress(b"AAAC-1\nAAAG-1\n"))
    # sample 2: 10x HDF5 (Cell Ranger v3 layout): KRT17 = 5, TP53 = 95
    with h5py.File(src / "GSM2_filtered_feature_bc_matrix.h5", "w") as h:
        m = h.create_group("matrix")
        m["data"], m["indices"], m["indptr"], m["shape"] = np.array([5, 50, 45]), np.array([0, 1, 1]), np.array([0, 2, 3]), np.array([2, 2])
        f = m.create_group("features")
        f["name"], f["feature_type"] = np.array([b"KRT17", b"TP53"]), np.array([b"Gene Expression", b"Gene Expression"])
    # sample 3: dense gene x cell table
    (src / "GSM3_counts.csv").write_text("gene,c1,c2\nKRT17,20,20\nTP53,30,30\n")
    files = {g: sorted(src.glob(f"{g}_*")) for g in ("GSM1", "GSM2", "GSM3")}
    monkeypatch.setattr(singlecell, "_per_sample_files", lambda gsm, d, budget: files[gsm])
    monkeypatch.setattr(singlecell, "_from_raw_tar", lambda *a: {})
    samples = [{"gsm": "GSM1", "state": "sun_exposed"}, {"gsm": "GSM2", "state": "sun_protected"},
               {"gsm": "GSM3", "state": "sun_protected"}]
    p = singlecell.load_pseudobulk_panel("GSE5", samples)
    assert list(p.genes) == ["KRT17", "TP53"] and list(p.samples) == ["GSM1", "GSM2", "GSM3"]
    cpm = 2 ** p.values - 1
    assert np.allclose(cpm[:, 0], [4e5, 6e5], rtol=1e-4)      # 40 of 100 counts (antibody tag ignored)
    assert np.allclose(cpm[:, 1], [5e4, 9.5e5], rtol=1e-4) and np.allclose(cpm[:, 2], [4e5, 6e5], rtol=1e-4)
    assert "pseudo-bulk" in p.platform and p.kind == "singlecell"


def test_dataset_on_topic():
    from skintrials import site
    assert not site._dataset_on_topic([], "The cellular origin of invasive mucinous adenocarcinoma of lung",
                                      "Lung adenocarcinoma ... cSCC-like squamous transition")
    assert not site._dataset_on_topic([], "MUC1 promotes cervical squamous cell carcinoma", "CSCC = cervical SCC")
    assert site._dataset_on_topic([], "SRCAP mutation promotes cutatneous squamous cell carcinoma invasion", "")
    assert site._dataset_on_topic([], "Convergent roles of ATF3 and CSL in CAF activation",
                                  "Dermal fibroblasts from skin squamous cell carcinoma")
    assert site._dataset_on_topic(["actinic_keratosis", "sun_protected"], "Anything", "")


def test_lentigo_is_not_ak():
    assert geo.rule_state({"title": "Actinic lentigo, volunteer 3", "source": "", "characteristics": {}}) == "other_condition"


def test_column_code_rules(tmp_path, monkeypatch):
    f = tmp_path / "geo_columns.csv"
    f.write_text('gse,file,column,title,note\nGSE7,T12,(\\d+)A,"^Volunteer \\1, photoprotected skin, noon",\n'
                 'GSE7,T12,(\\d+)B,"^Volunteer \\1, photoexposed skin, noon",\n')
    monkeypatch.setattr(config, "GEO_COLUMNS_FILE", f)
    samples = [{"gsm": f"G{v}{s[0]}", "title": f"Volunteer {v}, photo{s} skin, noon (T12)"}
               for v in (1, 10) for s in ("protected", "exposed")]
    assert expression._match_columns(["1A", "1B", "10A", "10B"], samples, "GSE7") == \
        {"1A": "G1p", "1B": "G1e", "10A": "G10p", "10B": "G10e"}
    assert geo.rule_patient({"title": "Volunteer 12, photoexposed skin, noon (T12)"}) == "12"


def test_agent_short_patterns_and_standard_of_care():
    from skintrials import agents as a
    assert a.normalise("Cemiplimab plus standard of care", "DRUG")[0] == ["cemiplimab"]
    assert a.normalise("Placebo for cemiplimab", "DRUG")[0] == ["placebo / vehicle / control"]
    ag, _, _ = a.trial_agents([{"name": "PDT", "type": "PROCEDURE"}], "PDT of premalignant and malignant lesions")
    assert ag == ["photodynamic therapy (unspecified)"]            # "malignant" is not MAL
    assert a.normalise("MAL cream", "DRUG")[0] == ["methyl aminolevulinate (MAL)"]


def test_trial_features_and_ka():
    from skintrials import features as F
    t = F.study_text("Cemiplimab for unresectable cSCC in kidney transplant recipients", "", ["cSCC"], [],
                     "Patients who progressed on prior anti-PD-1 therapy; perineural invasion allowed.",
                     "Inclusion Criteria: renal transplant. Exclusion Criteria: HIV; chronic lymphocytic leukemia")
    fx = F.classify(t)
    assert fx["imm"] == ["Organ transplant"]                        # HIV / CLL only in exclusions
    assert {"Perineural invasion", "Unresectable / locally advanced", "After anti-PD-1"} <= set(fx["features"])
    assert F.classify(F.study_text("Tirbanibulin for AK", "", [], [], "",
                                   "Exclusion Criteria: organ transplant recipients"))["imm"] == []
    assert F.classify("Intralesional methotrexate for keratoacanthoma")["ka"]
    assert geo.rule_state({"title": "Keratoacanthoma, patient 3", "source": "", "characteristics": {}}) == "keratoacanthoma"


def test_singlecell_cell_types(monkeypatch, tmp_path):
    import gzip as gz
    import numpy as np
    from skintrials import singlecell as sc
    monkeypatch.setattr(expression, "CACHE_DIR", tmp_path / "cache")
    monkeypatch.setattr(expression, "SUPPL_MIN_GENES", 2)
    monkeypatch.setattr(sc, "MIN_CELLS", 2)
    monkeypatch.setattr(sc, "MIN_UMI", 10)
    genes = ["KRT5", "KRT14", "CD3D", "CD3E", "TP53"]
    annot = "GeneID\tSymbol\tSynonyms\tEnsemblGeneID\n" + "".join(f"{i}\t{g}\t\t\n" for i, g in enumerate(genes, 1))
    monkeypatch.setattr(expression, "_download", lambda url, params=None: annot.encode())

    def sample(d, gsm, tp53):
        # 3 keratinocytes (KRT5/KRT14 high) and 3 T cells (CD3D/CD3E high); TP53 differs by sample in T cells only
        rows = []
        for c in range(1, 4):
            rows += [(1, c, 50), (2, c, 50), (5, c, 10)]
        for c in range(4, 7):
            rows += [(3, c, 40), (4, c, 40), (5, c, tp53)]
        mtx = "%%MatrixMarket matrix coordinate integer general\n" + f"5 6 {len(rows)}\n" + \
              "".join(f"{r} {c} {v}\n" for r, c, v in rows)
        (d / f"{gsm}_matrix.mtx.gz").write_bytes(gz.compress(mtx.encode()))
        (d / f"{gsm}_features.tsv.gz").write_bytes(gz.compress("".join(f"E{g}\t{g}\tGene Expression\n" for g in genes).encode()))
        return sorted(d.glob(f"{gsm}_*"))
    src = tmp_path / "src"
    src.mkdir()
    files = {"GSM1": sample(src, "GSM1", 5), "GSM2": sample(src, "GSM2", 60)}
    monkeypatch.setattr(sc, "_per_sample_files", lambda gsm, d, budget: files[gsm])
    monkeypatch.setattr(sc, "_from_raw_tar", lambda *a: {})
    ps = sc.load_pseudobulk_panels("GSE8", [{"gsm": "GSM1", "state": "sun_protected"}, {"gsm": "GSM2", "state": "actinic_keratosis"}])
    keys = [p.key for p in ps]
    assert keys == ["GSE8", "GSE8-keratinocytes", "GSE8-tnk"] and ps[1].kind == "celltype"
    cells = json.loads((tmp_path / "cache" / "GSE8.cells.json").read_text())
    assert cells["GSM1"]["keratinocytes"] == 3 and cells["GSM1"]["T / NK cells"] == 3
    t = ps[2]
    tp = dict(zip(t.samples, 2 ** t.row("TP53") - 1))
    assert tp["GSM2"] > tp["GSM1"] * 5                       # the T-cell panel sees the T-cell change
    k = ps[1]
    kp = dict(zip(k.samples, 2 ** k.row("TP53") - 1))
    assert abs(kp["GSM2"] - kp["GSM1"]) < 1                  # keratinocytes unchanged


def test_approved_therapies(env):
    from skintrials import approved, site
    fake, conn = env
    pipeline.update_trials(conn)
    approved.update(conn)
    rows = {r["product_id"]: dict(r) for r in conn.execute("SELECT * FROM approved_products")}
    assert rows["NDA213189"]["agent"] == "tirbanibulin" and rows["NDA213189"]["first_approval"] == "2020-12-14"
    assert rows["BLA761097"]["agent"] == "cemiplimab" and json.loads(rows["BLA761097"]["indications"]) == ["cSCC"]
    assert "cutaneous squamous cell carcinoma" in rows["BLA761097"]["snippet"].lower()
    assert rows["ANDA078548"]["app_type"] == "ANDA"
    assert rows["EMEA/H/C/002204"]["agent"] == "aminolevulinic acid (ALA)" and "EMEA/H/C/000001" not in rows
    by = {a["agent"]: a for a in approved.by_agent(conn, site._trials(conn))}
    assert by["imiquimod"]["generics"] == 1 and by["imiquimod"]["marketed"]
    assert by["cemiplimab"]["fda"][0]["date"] == "2018-09-28" and by["cemiplimab"]["ema"][0]["name"] == "Libtayo"
    assert by["cemiplimab"]["trials"] >= 1                         # the fixture has a cemiplimab trial


def test_primary_results():
    from skintrials import features as F
    raw = {"resultsSection": {"outcomeMeasuresModule": {"outcomeMeasures": [
        {"type": "PRIMARY", "title": "Complete clearance of AK lesions at week 8", "timeFrame": "Week 8",
         "paramType": "COUNT_OF_PARTICIPANTS", "unitOfMeasure": "Participants",
         "groups": [{"id": "OG000", "title": "Tirbanibulin"}, {"id": "OG001", "title": "Vehicle"}],
         "denoms": [{"units": "Participants", "counts": [{"groupId": "OG000", "value": "175"}, {"groupId": "OG001", "value": "176"}]}],
         "classes": [{"categories": [{"measurements": [{"groupId": "OG000", "value": "77"}, {"groupId": "OG001", "value": "22"}]}]}],
         "analyses": [{"groupIds": ["OG000", "OG001"], "pValue": "<0.001"}]},
        {"type": "SECONDARY", "title": "ignored"}]}}}
    r = F.primary_results(raw)
    assert len(r) == 1 and r[0]["p"] == "<0.001" and r[0]["param"] == "count of participants"
    assert r[0]["groups"] == [{"arm": "Tirbanibulin", "n": "175", "value": "77"}, {"arm": "Vehicle", "n": "176", "value": "22"}]
    assert F.primary_results({}) == []


def test_audit_draw(geo_env, monkeypatch):
    """The audit sample is reproducible, one row per sample, weights add up to the stratum sizes."""
    import csv
    import importlib.util
    import random
    fake, conn, tmp = geo_env
    pipeline.update_trials(conn)
    pipeline.tag_pending(conn, use_llm=False)
    spec = importlib.util.spec_from_file_location("audit_draw", Path(__file__).parent.parent / "scripts" / "audit_draw.py")
    draw = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(draw)
    t1, tsz = draw.draw_trials(conn, 6, random.Random(1))
    t2, _ = draw.draw_trials(conn, 6, random.Random(1))
    assert [r["id"] for r in t1] == [r["id"] for r in t2] and len(t1) <= 6
    for h, n in tsz.items():
        got = [r["weight"] for r in t1 if r["stratum"] == h]
        assert not got or abs(sum(got) - n) < 1e-6
    s, ssz = draw.draw_samples(conn, 10, random.Random(1))
    assert len({r["gsm"] for r in s}) == len(s) and s
    draw.write(tmp / "a" / "samples_audit.csv", draw.SAMPLE_COLS, s, random.Random(1))
    rows = list(csv.DictReader(open(tmp / "a" / "samples_audit.csv")))
    assert rows[0]["row"] == "1" and rows[0]["link"].startswith("https://www.ncbi.nlm.nih.gov/geo/")


def test_sun_exposure_rules():
    """'Sun-exposed' must not hit the 'unexposed' rule, and the words count in any case (found by the audit)."""
    st = lambda t: geo.rule_state({"characteristics": {"tissue": t}, "source": "", "title": ""})  # noqa: E731
    assert st("Sun-exposed normal skin") == "sun_exposed"
    assert st("Sun exposed") == st("Sun Damaged skin") == st("Photoaged forearm") == "sun_exposed"
    assert st("Non-sun-exposed normal skin") == st("UV-unexposed buttock") == st("sun-unexposed") == "sun_protected"
    assert st("second sample") == "unknown"


def test_audit_fixes_trials():
    """Errors found in the December 2026 audit sample."""
    from skintrials import agents, features
    t = tagger.keyword_tags("Title: FLEXITHERALIGHT versus conventional PDT\nConditions: Keratosis, Actinic")
    assert "actinic_keratosis" in t.tissue_states
    t = tagger.keyword_tags("Title: Sirolimus in Kidney Transplant Patients With Squamous Cell Skin Carcinoma\n"
                            "Conditions: Squamous Cell Skin Carcinoma")
    assert "cscc_invasive" in t.tissue_states
    f = lambda about, inc="": features.classify((about, inc))["features"]  # noqa: E731
    assert "Face, scalp or head and neck" not in f("Referrals for a face to face dermatologist review")
    assert "Face, scalp or head and neck" in f("AK on the face or scalp")
    assert "Neoadjuvant (before surgery)" not in f("Lavender aromatherapy for preoperative anxiety")
    assert "Neoadjuvant (before surgery)" in f("Preoperative cemiplimab in resectable cSCC")
    assert "Adjuvant (after surgery)" not in f("Dressing and postoperative course after Mohs surgery")
    assert "Metastatic" not in f("Resectable cSCC", "No evidence of distant metastatic disease. Non-metastatic.")
    assert "Metastatic" in f("Locally advanced or metastatic cSCC")
    assert agents.normalise("IFx-Hu2.0", "BIOLOGICAL")[0] == ["ifx-hu2.0"]
    assert agents.normalise("Pumpkin seed extract containing ointment", "DRUG")[0] == ["pumpkin seed extract"]
    assert agents.normalise("Wound healing", "DRUG")[0] == []
    assert agents.trial_agents([], "Real World Study on the Use of Cemiplimab in Adult Patients in UK \n x")[0] == ["cemiplimab"]
    assert agents.trial_agents([{"name": "Test product", "type": "DRUG"}],
                               "Phase 3 - Evaluation of Veregen 10% Ointment for AK \n summary")[0] == ["green tea extract"]
    assert agents.trial_agents([{"name": "Pembrolizumab", "type": "DRUG"}], "Cemiplimab or pembrolizumab \n")[0] == ["pembrolizumab"]


def test_audit_fixes_samples():
    """Sample-label errors found in the December 2026 audit sample."""
    st = lambda title, source="", **ch: geo.rule_state({"title": title, "source": source,  # noqa: E731
                                                       "characteristics": {k.replace("_", " "): v for k, v in ch.items()}})
    # metastatic cSCC cell lines with siRNA are cell experiments, not metastases
    assert st("UT-SCC-7 negative control siRNA", "Cutaneous squamous cell carcinoma 7",
              cell_type="Metastatic cSCC cells") == "model_system"
    assert st("MOCK-1", "SCC13 spheroids") == "model_system"
    assert st("SCC24-GefR2", "sorted cSCC-PDX cells") == "model_system"
    assert st("NHEK65", "Normal human epidermal keratinocyte 65") == "model_system"
    assert st("control b", "skin epidermis", genotype="empty vector") == "model_system"
    # but a tissue sample that says "cell line: N/A" is still tissue
    assert st("P2_normal_scRNA", "Skin", tissue="Normal Skin", cell_line="N/A") == "normal_unspecified"
    assert st("cSCCHN incidental PNI", "Cutaneous SCC of the head and neck with incidental perineural invasion",
              disease_state="cSCCHN") == "cscc_invasive"
    assert st("HNSCC 3", "Head and neck squamous cell carcinoma", tissue="oral cavity") == "other_condition"
    assert st("AKUnaffected_Epidermis_skin", "Unaffected epidermis from AK patient") == "perilesional"
    assert st("KA-1", "FFPE pathology block", tissue="Skin") == "keratoacanthoma"
    assert st("L75P1", "Lung ADC") == "other_condition"
    assert st("STT5682", "Fetal normal bowel 13wks", tissue="bowel") == "other_condition"


def test_non_metastatic_is_not_metastatic():
    st = lambda t: geo.rule_state({"title": t, "source": "", "characteristics": {}})  # noqa: E731
    assert st("non-metastatic primary cSCC") == "cscc_invasive"
    assert st("cSCC lymph node metastasis") == "cscc_metastatic"


def test_label_review_runs(geo_env, monkeypatch):
    import importlib.util
    fake, conn, tmp = geo_env
    monkeypatch.chdir(tmp)
    spec = importlib.util.spec_from_file_location("label_review", Path(__file__).parent.parent / "scripts" / "label_review.py")
    lr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lr)
    lr.main()
    assert (tmp / "audit" / "label_review_series.csv").exists()
