# JunctionAtlas 0.1.0

JunctionAtlas resolves a human gene, interval or exact splice junction, compares RNA-seq cohorts, ranks recurring junctions and links the results to studies and supporting records. The core works without Django. The optional web application renders the same results in a standalone browser or inside xcWebServer.

## Local quick start

On the lab server, the editable installation and release catalog are ready. The hosted browser is at `/database/junctionatlas/` for the database section's `xlab` audience. The following commands use the standalone interfaces.

```zsh
source /data/p/anaconda3/etc/profile.d/conda.sh
conda activate django
export PATH=/data/p/bin:$PATH
export JUNCTIONATLAS_CONFIG=/data1/pub/seq/recount3/config/junctionatlas.toml
junctionatlas doctor
junctionatlas gene SCG10 --size 5
junctionatlas region chr17:7661779-7687546 --strand - --mode contained
junctionatlas junction 'chr8:79613938-79615701:+' --min-reads 4
junctionatlas studies 'chr8:79613938-79615701:+' --size 5
junctionatlas export 'chr8:79613938-79615701:+' --mode exact --kind runs --study ERP016243 --format tsv > evidence.tsv
junctionatlas serve --port 8000
```

Open http://127.0.0.1:8000/ on the same machine. The standalone server has no site authentication and binds only to loopback. The hosted app runs inside Django without a separate server or a second copy of the source.

### Python

```python
import os
from junctionatlas import JunctionAtlas, Query

atlas = JunctionAtlas.from_config(os.environ["JUNCTIONATLAS_CONFIG"])
gene = atlas.gene("SCG10", cohort="bulk", compare="gtex")
print(gene["location"], gene["counts"])
key = "chr8:79613938-79615701:+"
evidence = atlas.junction(key, min_reads=4)
print(evidence["junction"]["tracks"][0], evidence["studies"][:5])

query = Query(key, mode="exact", min_reads=4, size=25)
print(atlas.runs(query, track=0, group="ERP016243")["rows"])
with open("support.tsv", "w", encoding="utf-8", newline="") as handle:
    handle.writelines(atlas.export(query, kind="runs", group="ERP016243"))
```

`atlas.suggest(prefix)` resolves aliases and stable identifiers. `atlas.region(text, mode="overlap")` includes junctions crossing either boundary. `atlas.search(Query(...))` returns the reference models, ranked selection, full filtered count, one page of rows and study suggestions. `atlas.detail(query)` and `atlas.runs(query)` require exact mode. Exhaust or close export iterators to release the database connection.

## Scientific interpretation

- Coordinates are GRCh38, 1-based and inclusive on the intron. The BED equivalent is [start − 1, end). The donor lies on the high-coordinate side on minus strand. Exact matching requires both ends. Specify strand to disambiguate. Gene search uses same-strand containment in the gene span. Transcript IDs select a model within that locus. A junction overlapping the locus does not by itself identify its gene.
- The reference match uses the complete stranded intron from at least one GENCODE v50 transcript. Other categories distinguish a new pairing of two known sites, one known site, neither and unknown strand. Snaptron's original historical flag is separate. An unannotated pair is a candidate for investigation, not evidence of function or a complete long-read isoform.
- Controls select a primary cohort and optional second cohort. Valid names are `bulk`, `smartseq`, `gtex` and `ccle`. CCLE labels the 1,009 mapped runs already in human SRA. Do not add these cohorts together. GTEx groups use SMTSD and donor counts use SUBJID. Some indexed GTEx records have no public run accession. Rail IDs and Snaptron IDs are scoped to a dataset.
- Filter with `study`, `cell_line` or `tissue` and the corresponding comparison fields ending in `2`. Use a vertical bar between exact labels for alternatives. Filters on different columns intersect. Cell lines currently use verified CCLE names. SRA study titles are descriptive. Separate study accessions do not guarantee independence.
- Each qualifying run or indexed record must independently reach `min_reads` (default 4). The denominator includes all selected records with positive dataset-wide junction counts. Excluded records are reported. Missing sparse observations contribute zero after validating source availability. A zero denominator yields an undefined fraction. Read totals and medians cover only qualifying records. Indexed observations, distinct sample accessions and donors are different units.
- Ranking `breadth-v1` uses the primary cohort. Prevalence orders by qualifying count then median, equivalent to ordering by fraction within a fixed cohort. Outside-reference requires at least two runs. Recurrence requires at least two study accessions each with at least two supporting sample IDs. It orders by such studies, sample IDs and median. Ties use genomic coordinates. Balanced rotates through these lists and removes duplicates. The browser draws up to 30 junctions with a pinned selection. All-source mode includes comparison-only and below-threshold rows. Exact queries retain the requested pair even below threshold.
- Junction study cards rank by sample accessions, detection fraction and median. Locus suggestions use the initial selection of displayed junctions, count each run once, and rank by pairs with multiple sample accessions then supporting sample accessions. These are descriptive comparisons. They do not measure PSI, control for local expression or test differential splicing.

## Installation and data release

Python 3.11+ and DuckDB 1.4.4+ are required. The web extra uses Django 5.2. In an environment with those dependencies and setuptools/wheel already present, run from this project directory.

```zsh
python -m pip install --no-index --no-deps --no-build-isolation -e '.[web]'
python -m pip wheel --no-deps --no-build-isolation --no-index -w dist .
```

Use [junctionatlas.example.toml](junctionatlas.example.toml) to configure paths. Relative paths resolve against the TOML directory. The source contract is the local v3 chromosome-partitioned Snaptron layout under `raw/snaptron_junctions`. The builder reads manifests, all four read partitions, sample TSVs, GENCODE GTF and HGNC aliases. It requires GTEx, human SRA and CCLE. TCGA and ENCODE metadata are validated when present and reserved for future cohort support. Mouse uses a different assembly and is excluded. The optional GRCh38 FASTA index bounds coordinate queries.

For a new snapshot, choose a fresh release ID and catalog path. Run `junctionatlas --config NEW.toml build` offline in a detached tmux session. The builder validates rail ID mappings across all observation partitions and atomically publishes the DuckDB catalog after success. The build can read tens of GiB. Queries read the Parquet files directly with mixed-width count unification. The raw files are never rewritten. Retain the old config and catalog. After `doctor` and known-query checks pass, point the deployment to the new file and refresh the process configuration. To roll back, restore the previous path. Use immutable snapshots because the online checks compare manifests and partition sizes, not a new hash of every Parquet payload.

By default there are two concurrent requests per engine, four DuckDB threads and a 3072 MB database memory limit. The browser and CLI reject regions over 2 Mb, more than 50,000 candidate rows, ID spans over two million, or more than 12 million potential observations per cohort. Narrow the region or use exact matching when a query is rejected. Candidate bounds are applied before ranking. No unmarked partial ranking is returned.

## Django integration

Register `junctionatlas.web` in INSTALLED_APPS. Include `junctionatlas.web.urls` under the chosen prefix and set `JUNCTIONATLAS_CONFIG` to the server-controlled TOML path. Templates and static assets live in the wheel. The optional `JUNCTIONATLAS_BASE_TEMPLATE` provides page_title, extra_head and content blocks. `JUNCTIONATLAS_CONNECTION_FACTORY` can be a dotted path to a bounded DuckDB connection factory. The package imports no host modules.

The xcWebServer connector uses the database namespace, shared navigation registry and an explicit `app:junctionatlas` access rule. Install the package before enabling those imports. Remove the routes, settings and navigation before uninstalling. Use the host's normal static collection mechanism for proxied deployments. Package JS and CSS are namespaced under `junctionatlas/`. The local SVG renderer draws the derived splice arcs and reference exons without a network or a genome-browser dependency. Panning and zooming operate on the current query. Run a new interval query to retrieve additional sites.

All routes below are GET requests relative to the application mount.

| Path | Inputs |
|---|---|
| `api/v1/suggest/` | q prefix |
| `api/v1/options/` | cohort, field and optional prefix |
| `api/v1/search/` | q, mode, cohort, compare, filters, min_reads, min_runs, rank, pin, page, size |
| `api/v1/detail/` | q, mode=exact, cohort filters, page and compare_page |
| `api/v1/runs/` | exact query with track index and optional group label |
| `api/v1/export/` | query, kind=junctions or runs, format=tsv or csv, optional track and group |

URL-encode plus strand as %2B. Coordinates require an explicit mode of exact, contained or overlap. The page size limit is 200. An empty compare disables the second track. Export streams all matching rows, including dataset, scope, release and query parameters. Access remains subject to the mounted site's authentication rules.

## Verification

```zsh
python -m pytest -q tests
JA_SNAPSHOT_TEST_CONFIG="$JUNCTIONATLAS_CONFIG" python -m pytest -q tests
python benchmarks/measure.py "$JUNCTIONATLAS_CONFIG"
```

Fixture tests build miniature catalogs. Snapshot tests target the local 20261215 data. At four reads per run, the STMN2 example has 475 of 221,989 eligible SRA bulk runs, 451 sample IDs, 149 study IDs and 74 studies with at least two supporting sample IDs. ERP016243 contributes 34 of 650 runs. Benchmark timings from the initial run are in [the measurement log](benchmarks/local-20261216.log). It includes 20 warm repetitions per query. The first call is not a controlled cold-cache measurement.

Sources and design references include [Snaptron](https://github.com/ChristopherWilks/snaptron), [SnapMine](https://github.com/ssec-jhu/snaptron-query), [GENCODE](https://www.gencodegenes.org/) and [HGNC](https://www.genenames.org/). This package does not bundle the underlying datasets.
