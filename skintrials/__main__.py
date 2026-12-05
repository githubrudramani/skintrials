"""Command line:  python -m skintrials <command>

  update     fetch new/changed trials + papers, then tag them   (run this on a schedule)
  tag        tag anything untagged / changed (or upgrade keyword tags to LLM tags)
  geo        fetch/label GEO datasets only (sample-level SP / SD / AK / cSCC data)
  export     write a CSV of all trials with their tags
  export-geo write geo_datasets.csv + geo_samples.csv
  expr-prefetch  download expression data for every plottable GEO dataset (makes gene look-ups fast)
  gene SYMBOL    box plot + stats of one gene by stage, e.g. `gene KRT17`
  geneset NAME   signature score by stage for a set in gene_sets.csv (or --genes A,B,C)
  export-site    write site/data/*.json for the interactive web page (site/index.html)
  stats      quick summary of what is stored
  chat       terminal chat with the data (needs ANTHROPIC_API_KEY)
  mcp        start the MCP server for Claude Desktop / Claude Code
"""
import argparse
import json

from . import config, db, pipeline


def main():
    ap = argparse.ArgumentParser(prog="skintrials", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=str(config.DB_PATH), help="SQLite file (default: %(default)s)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    u = sub.add_parser("update", help="incremental fetch + tag")
    u.add_argument("--full", action="store_true", help="ignore the last-sync date and refetch everything")
    u.add_argument("--max-pages", type=int, help="stop after N pages (for a quick test)")
    u.add_argument("--skip-papers", action="store_true")
    u.add_argument("--relink-all", action="store_true", help="search PubMed for papers citing every stored trial")
    u.add_argument("--no-llm", action="store_true", help="keyword tagging only")
    u.add_argument("--tag-limit", type=int)
    u.add_argument("--skip-geo", action="store_true")
    u.add_argument("--max-series", type=int, help="only the first N GEO series (for a quick test)")

    g = sub.add_parser("geo", help="GEO datasets only")
    g.add_argument("--full", action="store_true", help="re-check every series, not just new ones")
    g.add_argument("--no-llm", action="store_true", help="rule-based sample labels only")
    g.add_argument("--max-series", type=int)

    eg = sub.add_parser("export-geo", help="CSV export of GEO datasets and samples")
    eg.add_argument("--series", default="geo_datasets.csv")
    eg.add_argument("--samples", default="geo_samples.csv")

    t = sub.add_parser("tag", help="tag pending records")
    t.add_argument("--no-llm", action="store_true")
    t.add_argument("--limit", type=int)

    e = sub.add_parser("export", help="CSV export")
    e.add_argument("path", nargs="?", default="trials.csv")

    xp = sub.add_parser("expr-prefetch", help="download expression matrices")
    xp.add_argument("--gse", nargs="*", help="only these series")
    xp.add_argument("--retry-skipped", action="store_true")

    gn = sub.add_parser("gene", help="plot one gene by stage")
    gn.add_argument("symbol")
    gn.add_argument("--gse", nargs="*", help="only these series")
    gn.add_argument("--stages", help="comma-separated subset, e.g. sun_protected,actinic_keratosis")
    gn.add_argument("--no-download", action="store_true", help="use cached data only")
    gn.add_argument("--out", default=str(config.PLOTS_DIR))

    gs = sub.add_parser("geneset", help="signature score by stage")
    gs.add_argument("name", nargs="?", help="set name from gene_sets.csv; omit to list sets")
    gs.add_argument("--genes", help="comma-separated symbols for an ad-hoc set")
    gs.add_argument("--stages")
    gs.add_argument("--out", default=str(config.PLOTS_DIR))

    es = sub.add_parser("export-site", help="JSON for the web page")
    es.add_argument("--out", default="site/data")
    es.add_argument("--genes", help="comma-separated symbols (default: config.SITE_GENES)")
    es.add_argument("--no-download", action="store_true")

    sub.add_parser("stats")
    sub.add_parser("chat")
    sub.add_parser("mcp")

    a = ap.parse_args()
    config.DB_PATH = __import__("pathlib").Path(a.db)

    if a.cmd == "mcp":
        from .mcp_server import main as run
        return run()
    if a.cmd == "chat":
        from .chat import main as run
        return run()

    conn = db.connect(config.DB_PATH)
    if a.cmd == "update":
        pipeline.update(conn, full=a.full, max_pages=a.max_pages, skip_papers=a.skip_papers,
                        relink_all=a.relink_all, use_llm=False if a.no_llm else None,
                        tag_limit=a.tag_limit, skip_geo=a.skip_geo, max_series=a.max_series)
    elif a.cmd == "geo":
        pipeline.update_geo(conn, full=a.full, use_llm=False if a.no_llm else None, max_series=a.max_series)
        pipeline.tag_pending(conn, use_llm=False if a.no_llm else None)
    elif a.cmd == "export-geo":
        ns, nm = pipeline.export_geo(conn, a.series, a.samples)
        print(f"Wrote {ns} datasets to {a.series} and {nm} sample rows to {a.samples}")
    elif a.cmd == "tag":
        pipeline.tag_pending(conn, use_llm=False if a.no_llm else None, limit=a.limit)
    elif a.cmd == "export":
        n = pipeline.export_csv(conn, a.path)
        print(f"Wrote {n} trials to {a.path}")
    elif a.cmd == "expr-prefetch":
        from . import expression
        res = expression.prefetch(conn, a.gse, a.retry_skipped)
        print(f"Cached {len(res['cached'])} dataset panels; skipped {len(res['skipped'])}")
    elif a.cmd == "gene":
        from . import genes, queries
        res = genes.gene_expression(conn, a.symbol, gses=a.gse,
                                    states=queries._states_arg(a.stages) or None,
                                    fetch=not a.no_download, out_dir=a.out)
        if not res.get("found"):
            print(json.dumps(res, indent=2))
        else:
            print(f"{res['gene']}: {res['datasets_used']} datasets -> {res['plot']}\n  values: {res['csv']}")
            for d in res["datasets"]:
                print(f"  {d['dataset']:<18} KW p={d['kruskal_p']}  " +
                      "  ".join(f"{k}:{v['median']} (n={v['n']})" for k, v in d["by_stage"].items()))
                for pr in d["paired"]:
                    print(f"      paired {pr['comparison']}: n={pr['n_patients']} "
                          f"median diff {pr['median_difference']} p={pr['wilcoxon_p']}")
            if res["skipped"]:
                print(f"  skipped {len(res['skipped'])} datasets (see JSON via chat/MCP for reasons)")
    elif a.cmd == "geneset":
        from . import genes, queries
        if not a.name and not a.genes:
            for g in genes.load_gene_sets(config.GENE_SETS_FILE)["groups"]:
                print(g["name"])
                for st in g["sets"]:
                    print(f"  [{st['kind']}] {st['name']} ({len(st['genes'])} genes)")
            return
        if a.name:
            st = genes.find_set(a.name, config.GENE_SETS_FILE)
            if not st:
                print(f"No set named {a.name!r}. Run `python -m skintrials geneset` to list them.")
                return
            name, glist = st["name"], st["genes"]
        else:
            name, glist = "Custom set", a.genes.split(",")
        res = genes.set_expression(conn, name, glist, states=queries._states_arg(a.stages) or None, out_dir=a.out)
        if not res.get("found"):
            print(json.dumps(res, indent=2))
        else:
            print(f"{name}: {res['datasets_used']} datasets -> {res['plot']}")
            for d in res["datasets"]:
                print(f"  {d['dataset']:<18} {len(d['genes_used'])}/{len(res['genes'])} genes  KW p={d['kruskal_p']}  " +
                      "  ".join(f"{k}:{v['median']}" for k, v in d["by_stage"].items()))
    elif a.cmd == "export-site":
        from . import site
        res = site.export_site(conn, a.out, a.genes.split(",") if a.genes else None, fetch=not a.no_download)
        print(f"Wrote {res['file']}: {res['trials']} trials, {res['datasets']} datasets, "
              f"{len(res['genes'])} genes, {res['sets']} signature scores")
        if res["not_measured"]:
            print(f"  not measured in any dataset: {', '.join(res['not_measured'])}")
    elif a.cmd == "stats":
        from . import queries
        print(json.dumps(queries.database_overview() | {
            "by_tissue_state": queries.trend_counts("tissue_state")["counts"],
            "by_status": queries.trend_counts("status")["counts"],
            "geo_most_paired": [
                {k: d[k] for k in ("gse", "states_present", "n_paired_patients", "combos")}
                for d in queries.search_datasets(paired_only=True, limit=10)["datasets"]],
        }, indent=2))
    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")  # fold WAL into the .db file (matters for git/backups)
    conn.close()


if __name__ == "__main__":
    main()
