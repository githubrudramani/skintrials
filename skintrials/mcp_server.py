"""MCP server: lets Claude (Desktop, Claude Code or any MCP client) chat with the data.

Run:  python -m skintrials mcp
Works with the `mcp` Python SDK 1.x (FastMCP) and 2.x (MCPServer).
"""
from . import queries

import json

try:  # mcp >= 2
    from mcp.server.mcpserver import Image, MCPServer as _Server
except ImportError:  # mcp 1.x
    from mcp.server.fastmcp import FastMCP as _Server, Image

INSTRUCTIONS = """Data on clinical trials and papers about sun-protected vs sun-damaged skin,
actinic keratosis (AK) and cutaneous squamous cell carcinoma (cSCC).
Start with database_overview to see what is stored and the allowed tag values.
Prefer the stored-data tools (search_trials, trend_counts, get_trial, search_papers);
use live_trial_search / live_pubmed_search for anything newer than the last sync or outside scope.
For sample-level data (GEO), use find_matched_sets when the user wants the same patients sampled
in several tissue states (SP = sun_protected, SD/SE = sun_exposed, AK, cSCC), search_datasets for
looser criteria, and get_dataset for the patient x state matrix.
For "how is gene X expressed across stages", call gene_expression: it returns statistics and a box
plot image. For a signature or pathway (e.g. 'REACTOME RET signaling', 'TLR4: NF-kB branch'), call
list_gene_sets then gene_set_score. Pass on any project_note. Say that each dataset has its own
scale and stage labels are machine-derived.
Cite NCT ids and PMIDs with their URLs. Tags were machine-extracted: check get_trial before
making strong claims about a specific study. This is research data, not medical advice."""


def build():
    server = _Server(name="skintrials", instructions=INSTRUCTIONS)
    plotting = (queries.gene_expression, queries.gene_set_score)
    for fn in queries.ALL_TOOLS:
        if fn not in plotting:
            server.add_tool(fn)

    def _with_image(result: dict) -> list:
        out = [json.dumps(result, default=str)]
        if result.get("found"):
            out.append(Image(path=result["plot"]))
        return out

    def gene_expression(gene: str, datasets: str | None = None, stages: str | None = None,
                        download_missing: bool = True) -> list:
        return _with_image(queries.gene_expression(gene, datasets, stages, download_missing))

    def gene_set_score(set_name: str | None = None, genes: str | None = None, datasets: str | None = None,
                       stages: str | None = None) -> list:
        return _with_image(queries.gene_set_score(set_name, genes, datasets, stages))

    gene_expression.__doc__ = queries.gene_expression.__doc__
    gene_set_score.__doc__ = queries.gene_set_score.__doc__
    server.add_tool(gene_expression)
    server.add_tool(gene_set_score)
    return server


def main():
    build().run()  # stdio transport


if __name__ == "__main__":
    main()
