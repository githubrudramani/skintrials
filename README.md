<p align="center"><img src="site/assets/logo.png" alt="skintrials logo" width="320"></p>

# skintrials

**Clinical trials, papers and paired GEO datasets across sun-protected skin, sun-damaged skin, actinic keratosis and cutaneous squamous cell carcinoma, with gene-by-stage box plots and a Claude chat interface.**

**Author:** Dr. Rudramani Pokhrel · Biostatistics and Bioinformatics Shared Resource (BBSR), University of Arizona Cancer Center (UACC), The University of Arizona, Tucson, AZ, USA

🌐 **Website:** <https://githubrudramani.github.io/skintrials/> (live after the first workflow run, see [GitHub automation](#github-automation))

```
ClinicalTrials.gov v2 ─┐                         ┌─ website (GitHub Pages)
PubMed E-utilities ────┼─► SQLite ─► labelling ──┼─ MCP server → Claude Desktop / Claude Code
GEO series + samples ──┘   (skintrials.db)       ├─ terminal chat (Claude API)
                                                 └─ CSV exports, gene box plots
```

## What it does

| | |
|---|---|
| **Collects** | Every ClinicalTrials.gov study on AK, cSCC, Bowen's disease, field cancerization and photodamage. Every page of results is fetched, and after the first run only records that changed. EU CTIS trials not on ClinicalTrials.gov are added each run, and WHO ICTRP exports you drop into `imports/ictrp/` are imported. PubMed trials, RCTs, reviews and meta-analyses on the topic, plus any paper that cites a stored NCT id. Human GEO series on these tissues, with every sample's metadata. |
| **Labels** | Trials and papers get schema-validated tags: stage, intervention class, drugs, setting, immunosuppressed population, and whether the study compares sun-protected with sun-damaged skin. Each GEO sample gets a stage and a patient id; rules handle most samples and Claude labels the series the rules can't. |
| **Pairs** | For each dataset, records which stages each patient contributed, then counts paired patients and the combinations found, e.g. "SP + SD + AK + cSCC: 3 patients". |
| **Maps the agents** | Normalises every intervention name into an agent ("Libtayo", "REGN2810" and "cemiplimab 350 mg IV" all count as cemiplimab), splits combinations, and keeps placebo, vehicle and procedures apart. The website charts agent frequency by phase, drug combinations (agents given in the same arm), agents by stage, trials per year, phase, status, sponsor, country and enrolment. |
| **Plots** | Any gene by stage across every labelled dataset: box plots, same-patient lines, Kruskal–Wallis and paired Wilcoxon tests, CSV of all values. A forest plot pools each comparison (e.g. AK vs SP) across datasets with a random-effects model, with Benjamini–Hochberg q-values across all genes. Spatial (GeoMx) data is split into epidermis and dermis; single-cell data is pseudo-bulked. |
| **Scores** | Signature scores by stage for the gene sets in `gene_sets.csv`: RET, STAT1, PD-L1 (CD274), HDAC1/2 and TP63, keratinocyte state, immune checkpoint and TLR4, and immune and stromal cell types. Every gene gets its official name and a one-line description from NCBI Gene. |
| **Answers** | Claude chat over the database (retrieval-augmented generation) with 16 tools, citing NCT ids, PMIDs and GSE ids. |
| **Publishes** | A daily GitHub Actions run refreshes everything and redeploys the interactive website. |

## Contents

1. [Quick start](#quick-start)
2. [Commands](#commands)
3. [Data sources](#data-sources)
4. [Labelling](#labelling)
5. [Paired datasets](#paired-datasets)
6. [Gene expression by stage](#gene-expression-by-stage)
7. [Chat with Claude](#chat-with-claude)
8. [Website](#website)
9. [GitHub automation](#github-automation)
10. [Configuration](#configuration)
11. [Database schema](#database-schema)
12. [Project layout](#project-layout)
13. [Testing](#testing)
14. [Limitations](#limitations)

---

## Quick start

Needs Python 3.10 or newer. Run all commands from this folder (the one containing `README.md`).

### With conda (recommended)

```bash
conda create -n skintrials -c conda-forge python=3.12 numpy scipy matplotlib pandas requests pydantic pytest -y
conda activate skintrials
pip install anthropic mcp

conda env config vars set NCBI_EMAIL=you@example.org        # NCBI asks for a contact address
conda env config vars set ANTHROPIC_API_KEY=sk-ant-...      # optional: Claude tagging + chat
conda deactivate && conda activate skintrials               # reload the variables
```

### With venv

```bash
python3 -m venv .venv && source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
export NCBI_EMAIL=you@example.org                           # PowerShell: $env:NCBI_EMAIL="..."
export ANTHROPIC_API_KEY=sk-ant-...                         # optional
```

### First run

```bash
python -m pytest -q                                          # offline; expect all tests to pass
python -m skintrials update --max-pages 1 --no-llm --skip-geo  # small live test (~2 min)
python -m skintrials geo --max-series 20 --no-llm             # small GEO test
python -m skintrials stats

python -m skintrials update                                  # full run: 30–60 min the first time
python -m skintrials expr-prefetch                           # expression data for gene plots
python -m skintrials gene KRT17                              # → plots/KRT17_by_stage.png + .csv
python -m skintrials chat                                    # needs ANTHROPIC_API_KEY
```

## Commands

All commands accept `--db PATH` (default `skintrials.db`).

| Command | What it does | Useful flags |
|---|---|---|
| `update` | Fetch new/changed trials, papers and GEO series, then tag them | `--full` refetch everything · `--no-llm` keyword tags only · `--skip-geo` · `--skip-papers` · `--max-pages N` / `--max-series N` quick tests · `--relink-all` search PubMed for every stored trial |
| `geo` | GEO only: fetch series, label samples, score pairing | `--full` · `--no-llm` · `--max-series N` |
| `tag` | Tag untagged/changed records; with an API key, upgrades keyword tags to Claude tags | `--no-llm` · `--limit N` |
| `expr-prefetch` | Download expression matrices for every plottable dataset | `--gse GSE1 GSE2` · `--retry-skipped` |
| `gene SYMBOL` | Box plot, CSV and statistics for one gene by stage | `--stages sun_protected,actinic_keratosis` · `--gse …` · `--no-download` · `--out DIR` |
| `geneset [NAME]` | Signature score by stage for a set in `gene_sets.csv`; no name lists the sets | `--genes A,B,C` ad-hoc set · `--stages …` · `--out DIR` |
| `export [FILE]` | `trials.csv`: every trial with its tags and linked PMIDs | |
| `export-geo` | `geo_datasets.csv` (one row per dataset) and `geo_samples.csv` (one row per sample) | `--series FILE` · `--samples FILE` |
| `export-site` | JSON for the website (`site/data/`) | `--genes KRT17,TP53` · `--no-download` |
| `stats` | Counts, stage and status breakdowns, most-paired datasets | |
| `chat` | Terminal chat with Claude over the database | |
| `mcp` | MCP server (stdio) for Claude Desktop / Claude Code | |

## Data sources

| Source | Access | What is used |
|---|---|---|
| [ClinicalTrials.gov API v2](https://clinicaltrials.gov/data-api/api) | Free, no key | Condition search with quoted phrases, every page (`nextPageToken`), incremental via `AREA[LastUpdatePostDate]` with a 2-day overlap |
| [PubMed E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/) | Free; key optional (10 req/s vs 3) | Topic query (MeSH + title/abstract, filtered to trial/RCT/review/meta-analysis types) and NCT-id search in the databank (`[si]`) and title/abstract fields |
| [GEO](https://www.ncbi.nlm.nih.gov/geo/) | Free | Series search (`db=gds`, human, `gse`), sample metadata (SOFT text), series matrices, platform annotation tables |
| [NCBI GEO RNA-seq counts](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html) | Free | Uniformly re-processed TPM (GRCh38) for human RNA-seq series |
| [EU CTIS](https://euclinicaltrials.eu/) | Free, no key | Public search API, one query per term in `registries.CTIS_TERMS`; trials already on ClinicalTrials.gov (same NCT id or title) are skipped. Turn off with `SKINTRIALS_CTIS=0` |
| [WHO ICTRP](https://trialsearch.who.int/) | Manual export | The ICTRP web service is for partner organisations only, so export results from the search portal (XML or CSV) into `imports/ictrp/`; each run imports records not already held (by NCT id, EU CT number or title) |

| [openFDA](https://open.fda.gov/apis/drug/) | Free, no key | Drug labels whose INDICATIONS section names actinic keratosis or cutaneous SCC, and Drugs@FDA for each NDA/BLA: first approval date and marketing status (Prescription / Discontinued). Generic (ANDA) labels are counted |
| [EMA medicines report](https://www.ema.europa.eu/en/medicines/download-medicine-data) | Free | Centrally authorised EU medicines whose indication names AK or cSCC (national-only EU approvals are not in it) |

Trials from all registries share one table (`trials.source` = `ctgov`, `ctis` or `ictrp`). CTIS and ICTRP statuses and phases are mapped onto ClinicalTrials.gov's categories; the original record is kept in `raw`.

Search terms live in `skintrials/config.py` (`CTGOV_CONDITION_QUERY`, `PUBMED_TOPIC_QUERY`, `GEO_QUERY`).

## Labelling

### Trials and papers

Every record is tagged with this schema (`skintrials/schema.py`):

| Field | Values |
|---|---|
| `tissue_states` | `sun_protected`, `sun_damaged_field`, `actinic_keratosis`, `cscc_in_situ`, `cscc_invasive`, `cscc_advanced` |
| `intervention_classes` | `topical_field_therapy`, `photodynamic_therapy`, `pd1_pdl1_immunotherapy`, `egfr_inhibitor`, `chemoprevention`, `procedural`, `radiotherapy`, `intralesional_or_oncolytic`, `other`, `none_observational` |
| `drugs` | generic names, lower-case |
| `setting` | `prevention`, `field_treatment`, `lesion_treatment`, `neoadjuvant`, `adjuvant`, `advanced_disease_treatment`, `diagnostic_or_biomarker`, `observational`, `other` |
| `immunosuppressed_population` | true for transplant recipients / immunosuppressed cohorts |
| `compares_sun_protected_vs_damaged` | true when SP and SD skin (or lesions) are compared directly |
| `one_line_summary` | one sentence |

How tagging works:

- **With `ANTHROPIC_API_KEY` set:** Claude (default `claude-haiku-5-5`) fills the schema through forced tool use. Output is validated with Pydantic, and invalid output is retried once with the error fed back.
- **Without a key:** a keyword tagger fills the same fields, matching at word starts and requiring whole words for short terms. Stages come from the title, conditions, keywords and interventions (the summary only if those name none), never from eligibility criteria, so "Exclusion: history of cSCC" doesn't make an AK trial a cSCC trial. "Squamous cell carcinoma" counts as cutaneous only next to skin/cutaneous, and "metastatic" or "locally advanced" count as advanced cSCC only in studies about cSCC.
- **Re-tagging:** a record is re-tagged when its content hash or the keyword rules (`tagger.KEYWORD_VERSION`) change.
- **Hand corrections (`trial_labels.csv`):** one row per trial (`id,tissue_states,note`, stages separated by `;`). They are applied after every tagging run and marked `+manual`.
- **On-topic scope:** the website shows by default trials with an SP/SD/AK/cSCC stage or about keratinocyte / non-melanoma skin cancer. "Everything matched" adds the rest the registry search returned (basket trials of any tumour, other skin diseases).
- **Populations and high-risk features (`skintrials/features.py`):** from the title, conditions, keywords and summary, each trial gets the immunosuppressed groups it is about (eligibility lines that merely allow a group, e.g. "HIV on therapy is eligible", don't count) (organ transplant; blood cancer such as CLL or lymphoma; HIV; immunosuppressive drugs; or type not stated) and the cSCC features or setting it targets (perineural invasion, face, scalp or head and neck, high-risk primary, unresectable/locally advanced, metastatic, recurrent, adjuvant, neoadjuvant, prior radiotherapy, after anti-PD-1), plus a keratoacanthoma flag; features may also come from the inclusion criteria, never from exclusions. They are keyword rules: correct a trial with the `imm_types` / `features` columns of `trial_labels.csv` (`;`-separated, `none` to clear). The site has a filter and a chart for each; the chat tool `search_trials` takes `population=` and `feature=`.

### GEO samples

| Label | Stage axis | Recognised from |
|---|---|---|
| `sun_protected` | SP | sun-protected, photoprotected, buttock, gluteal, inner upper arm, non-sun-exposed, "SP" |
| `sun_exposed` | SD | sun-exposed, photodamaged, photoaged, solar elastosis, chronically UV-exposed, "SE"/"SD" |
| `perilesional` | SD* | adjacent normal, non-lesional, uninvolved, peritumoral, tumour margin |
| `normal_unspecified` | – | "normal", "healthy", "control" when exposure isn't stated |
| `actinic_keratosis` | AK | actinic/solar keratosis, "AK" |
| `cscc_in_situ` | SCCis | Bowen's disease, SCC in situ, SCCIS, intraepidermal carcinoma |
| `cscc_invasive` | cSCC | (cutaneous) squamous cell carcinoma, cSCC, tumour, keratinocyte cancer |
| `cscc_metastatic` | ADV | metastasis, lymph node |
| `model_system` | excluded | cell lines (HaCaT, A431…), cultured cells, organoids, xenografts, non-human |
| `other_condition` | excluded | BCC, melanoma, naevus, psoriasis, eczema, wounds, keratoacanthoma, Merkel |
| `unknown` | excluded | |

\* Perilesional and unspecified normal skin are stored separately; the website maps perilesional onto SD. Decide for your own analysis whether to count them as SD.

How sample labelling works:

- **Where labels are read from:** characteristics fields like `tissue:` or `disease state:` first, then the source name, then the title.
- **Rule order:** the first matching rule wins, so "non-sun-exposed" becomes SP, "tumour-adjacent normal" becomes perilesional, and "AK adjacent to SCC" becomes AK.
- **Patient ids:** taken from fields like `patient id:`, `donor:` or `subject:`, or from titles like `Patient_07` or `P3_AK`. They are normalised, so `01` and `1` count as the same person.
- **When Claude takes over:** if more than 20% of samples are unknown or vaguely "normal", or there are several stages but no patient ids, Claude labels the whole series. It reads the series summary (which explains codes like N and L) and writes a one-line design note.

### Hand-checked labels (`geo_labels.csv`)

Some series use codes the rules can't read ("NS1", "TS5", "001_C_NL"). `geo_labels.csv` holds hand-checked labels for them; they win over the rules (and over Claude), and every run re-applies them.

| Column | Meaning |
|---|---|
| `gse` | Series |
| `field` | Where to look: `title`, `source`, `characteristics` (as `key: value; …`) or `any` |
| `pattern` | Regular expression (case-insensitive) |
| `tissue_state` | One of the sample labels above (`unknown` leaves a sample out) |
| `patient` | Optional regex with one group that pulls the patient id out of the sample title |
| `note` | Why |

When the rules or this file change, stored series are relabelled locally on the next run (no downloads).

**Excluded on purpose:** comparisons of cell lines (e.g. cSCC lines vs cultured keratinocytes), cultured fibroblasts or keratinocytes, mouse samples, and squamous carcinomas of other organs (cervix, lung, head and neck). The rules mark these `model_system` or `other_condition`.

## Paired datasets

For each series, `geo_series` stores:

- `states_present`
- `n_patients_identified`
- `n_paired_patients` (patients with ≥ 2 different stages)
- `max_states_per_patient`
- `combos` (e.g. `{"sun_protected + actinic_keratosis": 6}`)
- `patients` (a patient → stages map)

A GEO SuperSeries whose samples contain another series is flagged in `subseries`, so the same patients aren't counted twice.

Ask in chat, *"Which datasets have SP, SD, AK and cSCC from the same patients?"*, or in Python:

```python
from skintrials import queries
queries.find_matched_sets("sun_protected,sun_exposed,actinic_keratosis,cscc_invasive")
```

## Gene expression by stage

```bash
python -m skintrials expr-prefetch
python -m skintrials gene KRT17
python -m skintrials gene TP53 --stages sun_protected,sun_exposed,actinic_keratosis,cscc_invasive
```

### Which datasets are used

A dataset is used when it has at least 2 labelled stages, contains expression data and is not a SuperSeries. Every skipped dataset is reported with its reason.

### Where the values come from

- **Microarrays:** the GEO series matrix (the submitters' processed values).
  - Probes are mapped to genes with the platform's annotation (`Gene symbol`, `Symbol`, `ILMN_Gene`, or Affymetrix ST `gene_assignment`).
  - Values are log2-transformed only when they don't already look logged; this is GEO2R's quantile rule.
  - When several probes measure a gene, the probe with the highest mean is kept.
  - Multi-platform series become one panel per platform.
- **Bulk RNA-seq:** NCBI's TPM table, shown as log2(TPM+1). NCBI aliases are resolved, so P53 finds TP53.
- **RNA-seq without NCBI counts:** the authors' supplementary gene × sample table is used if one can be read. Its columns are matched to samples by GSM id, title or field values, and gene ids (symbols, Ensembl or Entrez) are mapped to symbols. Raw counts become log2 CPM, TPM/FPKM become log2(x+1).
- **How borderline lesions are labelled:** Bowen's disease / SCC in situ is its own stage (SCCis), never pooled with invasive cSCC. Keratoacanthoma has its own label (KA), plotted between SCCis and cSCC with a cSCC vs KA comparison. Basal cell carcinoma, melanoma, solar lentigo and other skin conditions are labelled `other_condition` and left out of the stage plots; change a series in `geo_labels.csv` if you want them treated differently. Skin described only as "normal" or "healthy" (no body site) is `normal_unspecified`: it counts for patient pairing and in the "vs non-lesional" comparisons, but not as SP or SD. The stage order SP → SD → AK → SCCis → cSCC → metastatic is a display order: cSCC can also arise without a recorded AK, and each comparison is made separately.
- **Coded column headers (`geo_columns.csv`):** when a table's columns don't name samples (e.g. `1A`, `1B`), a row per code maps the header (regex) to a sample title (regex, with `\1` from the header) and can restrict which file is read. Used for GSE326530 (20 volunteers, buttock vs forearm; the noon file only).
- **Spatial (GeoMx) tables** with PanCK+ and PanCK− segments become two panels, `GSE…-epidermis` (PanCK+ epithelium) and `GSE…-dermis` (PanCK− stroma), so a region's value isn't just a measure of how much epithelium it contains.
- **Single-cell / single-nucleus series** (`skintrials/singlecell.py`): all cells of each labelled sample are summed gene by gene (pseudo-bulk) and shown as log2 CPM. Read from each sample's 10x HDF5, Matrix Market trio or count table, or from the series' `_RAW.tar` (streamed). Files over 2 GB, or series over 6 GB in total, are skipped. A pseudo-bulk difference between stages can reflect a change in cell composition as well as a change inside cells. Each cell is also typed by marker genes (keratinocytes, fibroblasts, endothelial, pericytes, T/NK, B/plasma, myeloid, mast, melanocytes; a cell gets the type whose markers it expresses most, if clearly ahead, else 'unassigned'), and for keratinocytes, fibroblasts, T/NK, myeloid and endothelial cells a second pseudo-bulk is made per sample from that type alone (samples with at least 20 such cells). These cell-type panels separate a change inside one cell type from a change in cell mix; they are shown with the gene but never pooled or counted again in the meta-analysis. The cell mix by stage is shown under the plots. Marker typing finds major lineages, not subtypes.
- **Microarrays listing only RefSeq accessions** (e.g. Affymetrix HuGene 2.0 GPL16686, Clariom S GPL23159): probes are mapped to genes through NCBI's GRCh38 RefSeq annotation.
- **Excluded samples:** DNA samples, model systems and other conditions.

### Output

- **Plot** (`plots/<GENE>_by_stage.png`): one panel per dataset on its own scale, plus a pooled panel z-scored within each dataset. Same-patient samples are joined by grey lines, and colour bands mark non-lesional → AK → primary cSCC → metastatic.
- **CSV** (`plots/<GENE>_by_stage.csv`): every value with its dataset, GSM id, patient, stage and z-score.
- **Statistics:**
  - per stage: n, median and IQR
  - per dataset: Kruskal–Wallis p
  - same-patient comparisons (SD vs SP, AK vs SD, AK vs SP, cSCC vs AK, cSCC vs SD, cSCC vs SP, cSCC vs perilesional, cSCC vs SCCis, metastatic vs cSCC): median paired difference, plus a Wilcoxon signed-rank p when at least 5 patients are paired
  - **consistency across datasets:** for SD vs SP, AK vs SP, AK vs SD, AK vs non-lesional, cSCC vs AK, cSCC vs SD, cSCC vs non-lesional and Met vs cSCC (SD includes perilesional sun-exposed skin, marked on the plot), Hedges' g in every dataset with at least 2 patients in each group. Patients are the unit: several samples of one patient in one group are averaged, and when at least 3 patients (and at least half of each group) were sampled in both groups the paired form is used (mean difference over the average SD, variance (1/n + g²/2n)·2(1−r), Borenstein et al. 2009). Datasets are pooled by random effects: DerSimonian–Laird τ² with Hartung–Knapp–Sidik–Jonkman 95% CI and p (t distribution, k−1 df, never narrower than DL), which keeps its error rate when only 2–5 datasets have both groups. With one dataset its own estimate is shown, labelled as such.
  - **robustness:** with 3 or more datasets, a 95% prediction interval (where a new comparable dataset's effect would probably fall; t with k−2 df, Higgins et al. 2009) and a leave-one-out check (pooled g without each dataset in turn, how often that changes whether the CI excludes 0, and the most influential dataset).
  - **multiple testing:** Benjamini–Hochberg q-values across all genes (and separately across all signatures) within each comparison.

Matrices are cached in `expr_cache/` as compressed `.npz` files, so repeat lookups don't download anything.

Gene lookup also follows NCBI aliases (P53 → TP53, IL8 → CXCL8) in both directions, for arrays as well as RNA-seq. An alias that is another gene's official symbol is never followed.

### Gene sets and signature scores

`gene_sets.csv` defines the genes and signatures on the website and in the `geneset` command:

| Column | Meaning |
|---|---|
| `group` | Gene group on the website, e.g. `RET` |
| `set` | Set name, e.g. `REACTOME RET signaling` |
| `kind` | `signature` (gets a score), `genes` (a browsing list) or `note` (text shown with the group) |
| `gene` | Symbol as supplied (some lists use mouse symbols) |
| `human` | Human symbol used against GEO; empty = no human ortholog, skipped |
| `note` | For `note` rows |

**How the score is computed:** within each dataset panel, every gene in the set is z-scored across the labelled samples, and a sample's score is the mean of those z-scores. A panel needs at least 3 of the set's genes (or all of them, for sets smaller than 3). The genes used and missing are reported for each panel.

**What's in it now:**

- RET, STAT1, PD-L1 (CD274), HDAC1/2 and TP63: targets with their partner genes, and the nine signatures from the analysis config.
- Keratinocyte state: basal, differentiated and proliferating.
- AK and cSCC (published signatures), gene lists exactly as published: tumour-specific keratinocytes (Ji et al. 2020,
  *Cell*: MMP10, PTHLH, LAMC2, SLITRK6); the cSCC invasion signature (Mitsui et al. 2014, top up-regulated genes in
  invasive nests); genes higher in cSCC than AK and higher in AK than cSCC (Lambert et al. 2014, *Br J Cancer*); and
  genes up in AK and cSCC vs normal skin (Nindl et al. 2006, *Mol Cancer*). Most were derived from datasets that are
  also in the atlas, so the other datasets are the independent check. These are research signatures, not clinical tests.
- Cell-type programs (Wei, Pokhrel et al. 2026, bioRxiv preprint): the 6 of 14 fuzzy c-means trajectory programs whose
  direction was reproduced within the matching cell type of independent single-cell datasets (dendritic cells 1 and 3,
  macrophages 2, T cells 1, fibroblasts 2, keratinocytes 1). They describe expression within one cell type,
  so the single-cell "only" panels are the relevant check; the pooled bulk score mixes all cells.
- Immune and stromal cells: T cells, CD8 and CD4 T cells, regulatory T cells, cytotoxic cells, exhausted CD8 T cells
  (Danaher markers plus PDCD1, HAVCR2, TIGIT, TOX), NK and CD56dim NK cells, B cells, plasma cells, macrophages,
  monocytes / myeloid cells, dendritic, plasmacytoid dendritic and Langerhans cells, neutrophils, mast cells, fibroblasts,
  mural cells / myofibroblast-like CAFs, blood and lymphatic endothelial cells, melanocytes and keratinocytes. EPCAM is
  not used for keratinocytes (normal skin, AK and most cSCC are EpCAM-negative), and PDPN not for lymphatics (invasive
  cSCC cells express it). The immune sets are the validated
  markers of Danaher et al. 2017 (*J Immunother Cancer* 5:18); the others (and CD4 T cells, for which Danaher et al.
  found no specific markers) are marked provisional. A cell-type score estimates how much of that cell type a bulk
  sample contains; in spatial PanCK+ (epithelium-only) panels most immune and stromal markers are low by design.
- Immune checkpoint and TLR4: a 16-gene shortlist, plus the PD-L1 and TLR4 pathway lists split into their commented sub-groups.

**Symbol conversion:** mouse symbols were converted to human, mostly by upper-casing. The exceptions:

- Trp63 → TP63
- Zfp750 → ZNF750
- Oasl2 → OASL
- Dsg1a and Dsg1b → DSG1
- Tde2l → SERINC5
- Ift25 → HSPB11
- Alox12e and D930024E11 have no human ortholog, so they're skipped

In the human lists, four old names were updated: MD2 → LY96, TIM3 → HAVCR2, IKBKA → CHUK, IL8 → CXCL8. Check these conversions; the `human` column is the one to edit.

## Chat with Claude

### Claude Desktop

Open Settings → Developer → Edit Config and add the snippet below. Use absolute paths. With conda, get the Python path from `python -c "import sys; print(sys.executable)"`.

```json
{
  "mcpServers": {
    "skintrials": {
      "command": "/path/to/envs/skintrials/bin/python",
      "args": ["-m", "skintrials", "--db", "/path/to/skintrials/skintrials.db", "mcp"],
      "cwd": "/path/to/skintrials",
      "env": { "NCBI_EMAIL": "you@example.org" }
    }
  }
}
```

Restart Claude Desktop. Gene plots appear as images in the conversation.

### Claude Code

```bash
claude mcp add skintrials -- /path/to/python -m skintrials --db /path/to/skintrials.db mcp
```

### Terminal

```bash
python -m skintrials chat
```

### Tools

| Tool | Use |
|---|---|
| `database_overview` | Counts, last sync, allowed tag values |
| `search_trials` | Filter by text, stage, intervention class, drug, status, phase, setting, immunosuppressed, results, dates |
| `get_trial` | Full record, tags and linked papers |
| `trend_counts` | Counts grouped by stage, class, drug, phase, status, setting, country, sponsor class, start year |
| `recent_changes` | Trials new/updated in the last N days |
| `search_papers`, `get_paper` | Stored PubMed literature |
| `search_datasets` | GEO datasets by stages present, paired-only, data type |
| `find_matched_sets` | Datasets where the **same patient** gave every listed stage |
| `get_dataset` | Patient × stage matrix with GSM ids, linked papers and trials |
| `gene_expression` | One gene by stage: statistics + box-plot image + CSV |
| `gene_set_score`, `list_gene_sets` | Signature score by stage for a set in `gene_sets.csv` or an ad-hoc gene list, with image |
| `live_trial_search`, `live_pubmed_search` | Query the live APIs |
| `run_sql` | Read-only SQL (single SELECT; read-only connection) |

Example questions:

- "How many recruiting AK trials use topical field therapy vs PDT?"
- "Which cSCC trials enrol transplant recipients, and are any published?"
- "Neoadjuvant PD-1 trials in cSCC started since 2024: summarise their primary outcomes."
- "Which GEO datasets have SP, SD, AK and cSCC from the same patients? If none, what's closest?"
- "Plot KRT17 by stage. Is the AK vs sun-protected difference consistent in paired patients?"

## Website

`site/index.html` is a single static page. It has:

- **Progression ribbon:** counts for each stage, drawn as a skin section; click a stage to filter the whole page.
- **Trial landscape:** the most-tested agents split by phase, the most common drug combinations and a partner heatmap, an agent × stage heatmap, trials started per year (active vs ended), and phase, status, intervention class, non-drug interventions, sponsor, country and enrolment-size charts. There's also a searchable, sortable table of every agent. All of it follows the stage and status filters, and clicking an agent lists its trials.
- **Approved therapies:** every medicine whose FDA label or EMA authorisation names AK or cSCC, with first approval, whether still marketed, drug class, the label sentence, and how many trials in the atlas test it; agents in the agent table carry an "approved" tag. This is a record of labels, not treatment advice. Chat: `approved_therapies(indication="AK" | "cSCC")`. For cSCC drugs the approved setting (adjuvant after surgery and radiation; locally advanced; metastatic; recurrent; not candidates for curative surgery or radiation) is read from the label sentences, so a new indication shows up when the label changes.
- **Posted results:** for trials with results on ClinicalTrials.gov, the primary outcome(s) per arm (value, spread or CI, n, and the first reported p-value) open under the trial in the explorer. These are as posted by the sponsor; arms of different trials are not directly comparable.
- **What's new:** trials first posted or updated, and GEO datasets made public, in the last 7, 30 or 90 days before the latest update.
- **Trial explorer:** search, stage, intervention class, status, registry and immunosuppressed filters.
- **Dataset explorer:** pick the stages the same patient must have, and it shows datasets with matching patients.
- **Genes and signatures:** pick a gene group from one dropdown. You get one pooled score plot per signature, the genes used in each score (measured and not measured), and a table of every gene with its NCBI name and a one-line description. Open a signature or gene to see each dataset as a violin and box plot, with a stage-median line and same-patient lines (hover a point to follow that patient) for every gene and signature score in `gene_sets.csv`. Each gene or signature also has a forest plot per comparison, and the gene table shows pooled g and q for the comparison you pick (sortable by q).
- **Shareable links:** the address updates with what you are looking at (`#/?gene=CD274&cmp=AK%20vs%20SP`, `#/?set=<signature>`, `#/?group=2`, `#/?trials=cemiplimab&stage=cSCC`); "Copy link" on a gene or signature copies the public link.
- **Figures:** every violin and forest plot has SVG and PNG buttons (PNG at 2× resolution, title included).
- **Stages illustrated:** six schematic skin sections drawn for the site (`scripts/draw_stages.py` → `site/assets/stages/`).
- **Phones:** landscape charts fold to their titles (tap to open); the stage ribbon shows T/D/S counts with a legend.
- **Downloads:** CSV buttons for the trial list (as filtered), the agent table, the dataset list, the gene table, each gene's effect sizes and sample values, and the "What's new" lists.
- **Documentation:** the reference sections from this README.

The page loads `site/data/site.json` (written by `export-site`). If that file is missing, it falls back to `site/data/sample.json`, which is built from the offline test fixtures and clearly labelled as sample data.

Preview it locally:

```bash
python -m skintrials export-site
python -m http.server 8000 -d site      # open http://localhost:8000
```

## GitHub automation

`.github/workflows/update-and-deploy.yml` runs daily at 07:17 UTC, on demand, and whenever `site/` changes.

**One-time setup:**

1. **Make the repository public** (Settings → General → Danger zone → Change visibility). GitHub Pages is free for public repositories; private repositories need a paid plan.
2. **Settings → Pages → Build and deployment → Source: GitHub Actions.**
3. **Settings → Secrets and variables → Actions → New repository secret:**
   - `NCBI_EMAIL` (recommended)
   - `ANTHROPIC_API_KEY` (optional; without it tagging uses keywords)
   - `NCBI_API_KEY` (optional; faster PubMed)
4. **Actions → Update data and deploy site → Run workflow.** The first run takes the longest.

**What each run does:**

1. Restores the database and expression cache.
2. Runs `update`, `expr-prefetch` and the three exports.
3. Commits `exports/*.csv` and `site/data/`.
4. Saves the cache and uploads `skintrials.db` as a downloadable workflow artifact (kept 30 days).
5. Deploys the page to `https://githubrudramani.github.io/skintrials/`.

The database stays out of git because it grows past GitHub's file-size limits. If the cache is ever evicted, the next run rebuilds it.

## Configuration

| Environment variable | Default | Purpose |
|---|---|---|
| `SKINTRIALS_DB` | `skintrials.db` | Database path (or `--db`) |
| `SKINTRIALS_CACHE` | `expr_cache` | Expression matrix cache |
| `SKINTRIALS_PLOTS` | `plots` | Where gene plots go |
| `SKINTRIALS_MODEL` | `claude-haiku-5-5` | Tagging and sample-labelling model |
| `SKINTRIALS_CHAT_MODEL` | `claude-sonnet-5-5` | Terminal chat model |
| `SKINTRIALS_GENE_SETS` | `gene_sets.csv` | Genes and signatures for the website and `geneset` |
| `SKINTRIALS_SITE_GENES` | KRT17, TP53, … | Fallback website genes if `gene_sets.csv` is missing |
| `SKINTRIALS_TRIAL_LABELS` | `trial_labels.csv` | Hand corrections of trial stage tags |
| `SKINTRIALS_CTIS` | `1` | `0` turns the EU CTIS search off |
| `ANTHROPIC_API_KEY` | – | Claude tagging, labelling, chat |
| `NCBI_EMAIL`, `NCBI_API_KEY` | – | NCBI etiquette / higher rate limit |

Search terms and keyword lists are in `skintrials/config.py`; tag categories in `skintrials/schema.py`; GEO labelling rules in `skintrials/geo.py`.

## Database schema

| Table | One row per | Key columns |
|---|---|---|
| `trials` | ClinicalTrials.gov study | `nct_id`, title, status, phases, dates, sponsor, enrollment, conditions, interventions, outcomes, countries, summary, eligibility, `raw` JSON |
| `papers` | PubMed record | `pmid`, title, abstract, journal, year, DOI, publication types, MeSH, `nct_ids` |
| `trial_papers` | trial–paper link | `nct_id`, `pmid` |
| `tags` | tagged trial or paper | `entity_type`, `entity_id`, schema fields, `tagger` |
| `geo_series` | GEO series | `gse`, data type, platforms, pairing summary, `patients`, `subseries`, `design_note` |
| `geo_samples` | GEO sample | `gsm`, title, source, characteristics, organism, molecule, platform |
| `geo_series_samples` | sample within a series | `gse`, `gsm`, `patient_id`, `tissue_state`, `labeller` |
| `runs`, `state` | pipeline run / sync bookmark | |

## Project layout

```
skintrials/
├── skintrials/
│   ├── __main__.py      command line
│   ├── config.py        search terms, keywords, settings
│   ├── schema.py        trial/paper tag schema (Pydantic)
│   ├── ctgov.py         ClinicalTrials.gov fetcher
│   ├── pubmed.py        PubMed search + parsing
│   ├── geo.py           GEO series, sample labelling, pairing
│   ├── expression.py    series matrices, platform maps, NCBI TPM, cache
│   ├── genes.py         gene-by-stage statistics and plots
│   ├── tagger.py        Claude + keyword tagging
│   ├── pipeline.py      orchestration and CSV exports
│   ├── queries.py       tools shared by chat and MCP
│   ├── chat.py          terminal chat
│   ├── mcp_server.py    MCP server
│   ├── agents.py        intervention names → agents; arm-level combinations
│   ├── geneinfo.py      gene names and one-line descriptions from NCBI Gene
│   ├── site.py          website JSON export
├── gene_sets.csv        genes and signatures shown on the website
├── geo_labels.csv       hand-checked GEO sample labels
│   ├── db.py, net.py    storage and HTTP helpers
├── site/                website (index.html + data/)
├── exports/             CSVs written by the workflow
├── tests/               offline tests and fixtures
└── .github/workflows/   daily update + Pages deploy
```

## Testing

```bash
python -m pytest -q
```

The 31 tests run fully offline against fake ClinicalTrials.gov, PubMed, GEO, NCBI and Claude responses (`tests/fakes.py`). They cover:

- paging and incremental updates
- paper linking
- keyword and Claude tagging (including the retry on invalid output)
- GEO labelling rules and edge cases
- pairing and SuperSeries detection
- series-matrix and platform parsing, log detection and probe collapsing
- RNA-seq TPM and gene aliases
- statistics, plots and the chat loop
- the MCP server (including the returned image)
- gene sets: loading, signature scores, safe alias resolution
- agent normalisation and arm-level combinations
- gene descriptions
- hand-checked labels, local relabelling, RefSeq-only platforms and authors' count tables
- the website export

`python tests/make_sample_site.py` regenerates the website's sample data.

## Agents

`skintrials/agents.py` turns each ClinicalTrials.gov intervention into one or more agents:

- **Synonyms:** brand names and code names map to one generic name (e.g. Keytruda / MK-3475 → pembrolizumab; Ameluz / BF-200 / ALA → aminolevulinic acid). The list covers the main topical, PDT, checkpoint, EGFR, chemo and chemoprevention agents for this field. Add more to `SYNONYMS`.
- **Cleaning:** doses, units, formulation words, salt forms and schedules are removed (e.g. "Lenvatinib pill" → lenvatinib, "imatinib mesylate" → imatinib, "LAS41007 b.i.d." → las41007). Words that aren't agents ("Experimental", "Combination") are dropped.
- **Photodynamic therapy** named without its photosensitiser is resolved from the intervention description, then the title and summary (MAL, ALA or hexyl aminolevulinate); only if none is named does it stay "photodynamic therapy (unspecified)".
- **Combinations** are split on `+`, `/`, "and", "plus", "with", "followed by".
- **Placebo, vehicle, sham and control** arms are kept apart; the website leaves them out of the agent charts but marks trials as placebo-controlled.
- **Non-drug interventions** (procedures, devices, radiation, behavioural, diagnostic and "other" types) are grouped: cryotherapy, surgery / excision, radiotherapy, laser, light source, microneedling, chemical peel, skin care, assessment / sampling.
- **Unknown names** (often new compound codes) are kept as written after cleaning.
- **Combinations** are read from each trial's treatment arms (`armGroups[].interventionNames`). Agents given together in one arm count as a combination; a trial comparing drug A with drug B does not. Placebo in an arm is ignored.

## Gene descriptions

`skintrials/geneinfo.py` looks up every gene in `gene_sets.csv` in NCBI Gene and caches the result in the database's `gene_info` table, so later runs only ask about new genes. It keeps the official full name and the first sentence of the RefSeq summary, with the "This gene encodes…" lead-in removed and a 170-character limit.

## Accuracy audit

Stage tags, agents, populations and sample labels come from rules, so their accuracy has to be measured by hand.

1. **Draw** a reproducible stratified sample from the live database: run the *Draw accuracy audit sample*
   workflow (Actions tab), or locally `PYTHONPATH=. python scripts/audit_draw.py --trials 100 --samples 200`.
   It writes `audit/trials_audit.csv`, `audit/samples_audit.csv` and `audit/strata.json`.
   - Trials are stratified by their most advanced stage tag, plus "on topic, no stage" and "off topic".
   - GEO samples are stratified by the tissue state the rules gave them; manually labelled samples are left out,
     and within a stratum the series take turns, so one large series cannot dominate it.
   - Rows are shuffled so reviewers do not see the strata in blocks.
2. **Review** in a spreadsheet: `python scripts/audit_xlsx.py` builds `audit/audit_review.xlsx` (instructions, a
   progress table, and shaded reviewer columns). Review each row: in every `ok_*` column put **Y** (right) or **N** (wrong, and type the right value in the
   matching `true_*` column); leave it blank if you cannot tell. Two independent reviewers are better than one;
   record initials in `reviewer`.
3. **Score**: `PYTHONPATH=. python scripts/audit_score.py audit/trials_audit.csv audit/samples_audit.csv`
   (or a reviewed `.xlsx` with sheets *Trials* and *Samples*). It writes `audit/report.md` with accuracy per field,
   precision and recall per stage, accuracy per sample label with Wilson 95% CIs, the commonest mislabels, and
   patient-pairing accuracy. Whole-database estimates weight each stratum by its size (stratified estimator).

**Known-biology check.** `python scripts/known_biology.py` tests whether the pooled results recover
well-established changes (proliferation genes and laminin-332 up in cSCC, late-differentiation keratin KRT2
down, MKI67 up in AK, …) and writes `audit/known_biology.md`.

## How to cite

Pokhrel R. *skintrials: an open, daily-updated atlas of clinical trials and gene expression from sun-protected skin to cutaneous squamous cell carcinoma.* Biostatistics and Bioinformatics Shared Resource, University of Arizona Cancer Center, The University of Arizona, Tucson. https://github.com/githubrudramani/skintrials

GitHub's **"Cite this repository"** button (from `CITATION.cff`) gives the same in APA and BibTeX. Because the data change daily, cite a dated release, which gets a DOI through Zenodo (see below), and give the access date for the website.

**Getting a DOI (one-time setup, needs the repository owner):**
1. Sign in at <https://zenodo.org> with your GitHub account.
2. Open <https://zenodo.org/account/settings/github/>, find `githubrudramani/skintrials` and switch it **on**.
3. Create a release on GitHub (Releases → Draft a new release → tag e.g. `v1.0.0` → Publish). Zenodo archives that release and mints a DOI within minutes; `.zenodo.json` supplies the title, author, affiliation and keywords.
4. Add the DOI badge Zenodo shows to the top of this README, and the DOI to `CITATION.cff` (`doi:`).

Each later release gets its own version DOI, plus one "concept" DOI that always points to the newest.

Source data come from ClinicalTrials.gov, EU CTIS, PubMed, NCBI GEO, openFDA / Drugs@FDA and the EMA; cite the original datasets (GEO accessions) and trials (NCT / EU CT numbers) you use.

## Limitations

- **Machine labels.** Stages and patient ids come from metadata typed in by the people who uploaded the data. Check the GEO page before analysing a dataset.
- **Keyword fallback.** Still cruder than an LLM; correct clear mistakes in `trial_labels.csv`.
- **Exploratory statistics.** Kruskal–Wallis and Wilcoxon p-values per dataset are not corrected; the pooled effect sizes have Benjamini–Hochberg q-values within each comparison (not across the 8 comparisons). With 1–3 datasets a pooled effect is fragile however it is computed: read k and I². Signature scores average within-dataset z-scores of the genes each platform measured, so a score can rest on different genes in different datasets (the card says how many were measured).
- **Skipped data.** RNA-seq series without NCBI counts or a readable authors' table, and single-cell series in formats other than 10x HDF5 / Matrix Market / count tables (e.g. h5ad, RDS, loom), are skipped.
- **Controlled access.** Raw human sequencing data is often controlled-access (dbGaP / EGA).
- **Other registries.** EU CTIS is searched by keyword and its API is unofficial, so field names may change (the run log prints the fields it received). ICTRP needs manual exports; trials in other national registries are only included through them.
- **Not medical advice.** This is a research tool.
