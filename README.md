# JunctionAtlas 0.1.0

JunctionAtlas resolves a human or mouse gene, interval or exact splice junction, compares RNA-seq cohorts, ranks recurring junctions and links the results to studies and supporting records. The core works without Django. The optional web application renders the same results in a standalone browser or inside xcWebServer.

## Global splicing evidence

The optional human evidence release adds disease pages (junctions that change in the same direction in independent studies of patients and controls), topics (the same for treatments, infections and lost genes), usage across healthy organs, a Start here list for each gene, known and novel highlights, paired comparisons, tissue profiles, event paths and genome-wide discovery. See the [Atlas 3 ranking and evidence guide](docs/atlas3.md), [Atlas 2 discovery guide](docs/discovery.md) and [original evidence guide](docs/analysis.md) for interpretation, limitations, Python and web queries, and reproducible builds.

## Local quick start

On the lab server, the editable installation and release catalog are ready. The hosted browser is at `/database/junctionatlas/` for the database section's `xlab` audience. The following commands use the standalone interfaces.

```zsh
source /data/p/anaconda3/etc/profile.d/conda.sh
conda activate django
export PATH=/data/p/bin:$PATH
export JUNCTIONATLAS_CONFIG=/data1/pub/seq/recount3/config/junctionatlas.toml
junctionatlas doctor
junctionatlas gene SCG10 --size 5
junctionatlas gene Stmn2 --assembly mm39 --rank uncatalogued --site-class donor
junctionatlas junction 'chr3:8545746-8554791:+' --assembly mm10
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
mouse = JunctionAtlas.from_config(os.environ["JUNCTIONATLAS_CONFIG"], species="mouse")
print(mouse.mapping(82957947))
print(mouse.transcripts("Stmn2")["assembly"])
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

- Coordinates are 1-based and inclusive on the intron in the selected assembly. The BED equivalent is [start − 1, end). The donor lies on the high-coordinate side on minus strand. Exact matching requires both ends. Specify strand to disambiguate. Gene search uses same-strand containment in the gene span. Transcript IDs select a model within that locus. A junction overlapping the locus does not by itself identify its gene.
- A reference match requires the complete stranded intron in a transcript from the selected GENCODE release. Snaptron's historical flag is separate. A novel candidate needs independent assessment for alignment errors, function and isoform membership.
- The Novel candidates tab uses `rank=uncatalogued` and includes singletons at the default support threshold. It excludes unknown strands and supports `site_class=pairing|donor|acceptor|both|any` and `novel_order=support|recurrence|position`. The class names indicate which sites are absent from the reference. Pairing indicates two known sites in a new combination.
- Controls select a primary cohort and optional second cohort. Valid names are `bulk`, `smartseq`, `gtex` and `ccle`. CCLE labels the 1,009 mapped runs already in human SRA. Do not add these cohorts together. GTEx groups use SMTSD and donor counts use SUBJID. Some indexed GTEx records have no public run accession. Rail IDs and Snaptron IDs are scoped to a dataset.
- Filter with `study`, `cell_line`, `cancer_type` or `tissue` and the corresponding comparison fields ending in `2`. Use a vertical bar between exact labels for alternatives. Filters on different columns intersect. Cell lines currently use verified CCLE names. SRA study titles are descriptive. Separate study accessions do not guarantee independence.
- Each qualifying run or indexed record must independently reach `min_reads` (default 4). The denominator includes all selected records with positive dataset-wide junction counts. Excluded records are reported. Missing sparse observations contribute zero after validating source availability. A zero denominator yields an undefined fraction. Read totals and medians cover only qualifying records. Indexed observations, distinct sample accessions and donors are different units.
- The default `breadth-v1` ranking uses the primary cohort. Prevalence orders by qualifying count then median, equivalent to ordering by fraction within a fixed cohort. Outside-reference requires at least two runs. Recurrence requires at least two study accessions each with at least two supporting sample IDs. It orders by such studies, sample IDs and median. Ties use genomic coordinates. Balanced rotates through these lists and removes duplicates. The browser draws up to 30 junctions with a pinned selection. All-source mode includes comparison-only and below-threshold rows. Exact queries retain the requested pair even below threshold.
- Junction study cards rank by sample accessions, detection fraction and median. Locus suggestions use the initial selection of displayed junctions, count each run once, and rank by pairs with multiple sample accessions then supporting sample accessions. These are descriptive comparisons. They do not measure PSI, control for local expression or test differential splicing.
- Splice-site usage describes how much of the local read depth in each eligible run (junction count above zero) supports the exact junction. The donor total is the sum of reads of all same-strand junctions that share its donor site, the acceptor total the same for its acceptor, and the gene total the reads of all same-strand junctions inside the gene span. The junction itself is always included. Totals sum all four read partitions and ignore `min_reads`, and a run without a read of the junction contributes zero reads. On the minus strand the donor is the high-coordinate end. The gene is that of the first matching reference transcript, otherwise the smallest same-strand gene containing the intron. Genes with over 50,000 junctions or 40 million observations report no gene share. The ratio of a run is defined only when its denominator has at least 10 reads (`min_coverage`). Cohort and group values are medians of those per-run ratios plus a pooled ratio (summed reads over summed totals) and the number of covered runs. They are descriptive splice-site usage. They are not PSI or differential splicing, and they do not model local expression, isoform structure or technical covariates. An unknown strand has no usage.
- Novel candidates accept `motif` (`canonical` is GT-AG in genomic orientation, GT...AG on plus and CT...AC on minus, case-insensitive), `snaptron` (Snaptron's historical annotation flag), `compare_detected` (at least one qualifying run in the comparison cohort), `min_studies` (study accessions with a qualifying run in the primary cohort) and `min_length` and `max_length` (intron bases). `counts.uncatalogued` stays unfiltered, `counts.novel_filtered` is the number after these filters and before `site_class`, and the class counts follow the filters.

## Installation and data release

Python 3.11+ and DuckDB 1.4.4+ are required. The web extra uses Django 5.2+ and Matplotlib 3.8+ for transcript figures. In an environment with those dependencies and setuptools/wheel already present, run from this project directory.

```zsh
python -m pip install --no-index --no-deps --no-build-isolation -e '.[web]'
python -m pip wheel --no-deps --no-build-isolation --no-index -w dist .
```

Use [junctionatlas.example.toml](junctionatlas.example.toml) to configure paths. Relative paths resolve against the TOML directory. The source contract is the local v3 chromosome-partitioned Snaptron layout under `raw/snaptron_junctions`. The human builder reads manifests, all four read partitions, sample TSVs, GENCODE GTF and HGNC aliases. It requires GTEx, human SRA and CCLE. TCGA and ENCODE metadata are validated when present and available through the compilation API. The optional assembly-specific FASTA index bounds coordinate queries.

For a new snapshot, choose a fresh release ID and catalog path. Run `junctionatlas --config NEW.toml build` offline in a detached tmux session. The builder validates rail ID mappings across all observation partitions and atomically publishes the DuckDB catalog after success. The build can read tens of GiB. Queries read the Parquet files directly with mixed-width count unification. The raw files are never rewritten. Retain the old config and catalog. After `doctor` and known-query checks pass, point the deployment to the new file and refresh the process configuration. To roll back, restore the previous path. Use immutable snapshots because the online checks compare manifests and partition sizes, not a new hash of every Parquet payload.

By default there are two concurrent requests per engine, four DuckDB threads and a 3072 MB database memory limit. The browser and CLI reject regions over 2 Mb, more than 50,000 candidate rows, ID spans over two million, or more than 12 million potential observations per cohort. Narrow the region or use exact matching when a query is rejected. For a human gene over these limits, such as TTN or DMD, the browser opens the precomputed highlights, which accept regions up to 3 Mb. Candidate bounds are applied before ranking. No unmarked partial ranking is returned.

### Mouse catalogs and coordinate projection

| Assembly | Annotation | Junction source |
|---|---|---|
| Human GRCh38 / hg38 | GENCODE v50 | Native human compilations |
| Mouse GRCm39 / mm39 | GENCODE M39 | Reciprocal projection of srav1m |
| Mouse GRCm38 / mm10 | GENCODE M25 | Native srav1m |

Configure the two optional paths in the main TOML using [mouse.example.toml](mouse.example.toml) for `mm10_config` and [mouse39.example.toml](mouse39.example.toml) for `mouse_config`. The combined configuration defaults to GRCh38. `species=mouse` selects GRCm39. Select native coordinates with `assembly=mm10`. Mouse cohorts are bulk and Smart-seq, with study filters.

For a fresh release, set new output locations in the TOML files. Build the mm10 catalog first. The projection builder uses the optional `liftover` Python extra and a UCSC liftOver executable. Supply the srav1m compilation directory containing its manifest. The destination must be new and must match the `lifted` path in the GRCm39 configuration.

```zsh
junctionatlas --config mouse.toml build
python -m junctionatlas.liftover "$RAW/srav1m" \
  "$CHAINS/mm10ToMm39.over.chain.gz" "$CHAINS/mm39ToMm10.over.chain.gz" \
  "$NEW_RELEASE/mm39_junctions" --ucsc-lift-over "$(command -v liftOver)"
junctionatlas --config mouse39.toml build
for config in mouse.toml mouse39.toml; do
  junctionatlas --config "$config" index-cds
  junctionatlas --config "$config" index-studies
  junctionatlas --config "$config" index-samples
  junctionatlas --config "$config" doctor
done
```

The companion Parquet files store projected coordinates and original positions keyed by `snaptron_id`. Queries join the original sparse observations by compilation, source partition and ID. The two assemblies share read support. The source alignment, motifs and historical flags remain mm10. A mapped pair requires unique reciprocal mapping of the adjacent exon and intron bases at both boundaries, on the same chromosome with consistent orientation. Inversions flip the strand. Target collisions and failures are recorded in `rejected.parquet` with codes in `_manifest.json`. A missing projected pair can reflect failed mapping.

Release 20261215 maps 146,954,323 of 148,394,701 junctions (99.03%) with 1,440,378 exclusions. ID 82957947 pairs mm10 `chr3:8545746-8554791:+` with mm39 `chr3:8610806-8619851:+`. Both yield 87,453 qualifying bulk runs at four reads.

## Comparing runs inside a project

Open `/browse/?assembly=GRCh38&collection=bulk%3Astudy&q=STMN2`. Choose **Inspect runs**, search the metadata, and assign records to A and B. Each group holds up to 150 records. Page actions skip records already assigned. The active project, selections and optional group names are stored in the URL. Other project drafts last while the page stays open. Names are display labels and should contain no sensitive information. Compare only after reviewing the sample metadata and original design.

The API accepts `rail_ids` and `rail_ids2` as comma-separated unsigned IDs from `project-samples/`. Each list must contain unique, eligible records in its track's dataset and match its project filters. Two explicit groups in the same dataset must be disjoint. These IDs work for GTEx records without public run accessions. Distinct records can still share samples or donors.

An optional human SRA grouping catalog, `catalog.groups.duckdb`, enables searchable `group_labels` and study-local `study_donor` on project samples, supporting runs and run exports. Inspect runs shows candidate grouping fields. Studies marked `partial_groups` have descriptive labels that may cover a subset of runs, include technical batches or share sample IDs between groups. The optional `study_design.recovery_fields` lists additional run annotations for studies with incomplete grouping. Technical codes describe recorded identifiers or assays. Suggested comparisons open the selected gene with both run lists and group names. Sample counts refer to distinct SRA sample accessions. Check donor independence, shared libraries and experimental design before interpreting differences.

The grouping catalog is supplied separately with the release. Its `index_info` must match the main catalog's release, assembly and `sha256:srav3h` sample checksum, with schema version 1. The browser reads `run_metadata` by dataset and rail ID, and `study_metadata` and `comparison_presets` by study accession and sequencing strategy. A single-study request to `project-samples/` returns `study_design` when available. The index is optional, read-only, and independent of the original sample display index.

`rank=either` selects pairs that meet `min_runs` in either group and orders by absolute detection fraction difference, then combined qualifying runs and coordinates. Non-exact two-track searches report `primary_only`, `shared` and `comparison_only` at that threshold. The signed `delta` sort uses primary minus comparison. The UI reports percentage points and leaves the difference undefined for empty denominators. Novel candidates remain primary-based. These comparisons describe detection and do not infer experimental design or test significance.

With the matching sample index, CCLE groups use the exact site and disease label returned by `browse/?cohort=ccle&field=cancer_type` under `api/v1/`. Unknown values are explicit. GTEx uses detailed tissues. Cohort `group_field` identifies the grouping, `group_count` counts distinct eligible labels on a cohort and qualifying labels on each junction track. Study counts and recurrence still use actual study accessions. Without an index, CCLE falls back to study grouping and an explicit cancer type request returns an error.

## Transcript figures and study discovery

After each catalog build, run `junctionatlas --config NEW.toml index-cds` to index coding segments from the matching GTF. Gene searches start on Overview. Use Transcripts to compare GENCODE isoforms on a common genomic axis or shorten long gaps between the union of exons. Thick blocks mark CDS. Only matching selects models containing the active stranded junction. Drag to zoom on Overview, Transcripts or Novel candidates. Figure exports preserve the selected region, CDS visibility and intron line width. PDF and SVG preserve vector graphics. PNG resolution is adjustable from 72 to 600 dpi with a 32-megapixel limit. The Help page at `help/` includes coordinate examples and a walkthrough.

After building a new catalog, run `junctionatlas --config NEW.toml index-studies` to add the optional local discovery index. It reads the matching Snaptron TSVs and writes `catalog.discovery.json` alongside `catalog.duckdb`. The index contains study abstracts and example sample attributes, GTEx organ labels and CCLE cell-line aliases. Study titles and accessions remain searchable without it. Search results show eligible records by sequencing strategy and allow switching to the other strategy.

Run `junctionatlas --config NEW.toml index-samples` to add the optional sample index `catalog.samples.duckdb`. It reads `samples.tsv` of the compilations present in the catalog (srav3h, srav1m, ccle and gtexv2), checks their SHA-256 against the catalog, and publishes atomically. The index holds a run title, curated attributes, sex and age, plus CCLE cell-line facts (disease, site, stage, sex, age, ethnicity and provider) keyed by the catalog's cell-line label. Archive bookkeeping and placeholder values such as NA or missing are dropped, and attributes are capped at 600 characters. GTEx records show the tissue, Hardy scale, RIN and center. The server attaches the index read-only only when it matches the catalog. Without it, `runs` returns null for these fields and `sample_index` is false.

## Isoform check

`/isoform/` (and `JunctionAtlas.isoform(text, query, fmt="auto", tolerance=0, limit=25)`) compares transcript models with the reference and the compilations. Input is GTF/GFF2, GFF3, BED12 or BED6 (0-based), an exon list (`name chr17:7668421-7669690,7670609-7670715 (-)`) or junction lines (`chr17:7675237-7676193:-`, grouped into one model; `>name` starts another), as text or an upload of at most 2 MB, optionally gzipped. Gaps under 25 bp are merged as alignment gaps; a missing strand is inferred from annotated sites and observed junctions; `tolerance` (0–20 bp) snaps unobserved introns to the best-supported observed junction. Each model gets a SQANTI-style class (FSM, ISM, NIC, NNC, fusion, genic, antisense, intergenic, mono-exon, junction-set), the closest reference transcript and a list of differences, and per cohort: per-intron qualifying runs and studies, runs carrying every novel junction (`novel_runs`), runs carrying the full chain (`all_runs`), a histogram of introns detected per eligible run, and studies, GTEx tissues or CCLE cancer types ranked by those runs. The endpoint is `POST api/v1/isoform/` with `text` or `file`, `format`, `tolerance` and the usual cohort parameters. Co-detection in one run is consistent with, but does not phase, the junctions of a model.

## Django integration

Register `junctionatlas.web` in INSTALLED_APPS. Include `junctionatlas.web.urls` under the chosen prefix and set `JUNCTIONATLAS_CONFIG` to the server-controlled TOML path. Templates and static assets live in the wheel. The optional `JUNCTIONATLAS_BASE_TEMPLATE` provides page_title, extra_head and content blocks. `JUNCTIONATLAS_CONNECTION_FACTORY` can be a dotted path to a bounded DuckDB connection factory. The package imports no host modules.

The xcWebServer connector uses the database namespace, shared navigation registry and an explicit `app:junctionatlas` access rule. Install the package before enabling those imports. Remove the routes, settings and navigation before uninstalling. Use the host's normal static collection mechanism for proxied deployments. Package JS and CSS are namespaced under `junctionatlas/`. The local SVG renderer draws the derived splice arcs and reference exons without a network or a genome-browser dependency. Panning and zooming operate on the current query. Run a new interval query to retrieve additional sites.

An optional `JUNCTIONATLAS_STUDY_PROVIDER` dotted callable receives the Django request and local SRA study accessions. It returns a mapping from each study to a list of project dictionaries containing accession, title, description, url and optional geo. xcWebServer checks the current user's BioProject access before looking up summaries or using cached links. Standalone deployment uses only the local catalog and discovery index.

All routes below are GET requests relative to the application mount.

| Path | Inputs |
|---|---|
| `api/v1/suggest/` | q prefix. Falls back to names with a typing slip or different punctuation |
| `api/v1/resolve/` | q coordinates in any common form. Returns the standard form and mode exact or contained |
| `api/v1/options/` | cohort, field and optional prefix |
| `api/v1/browse/` | cohort, field (study, tissue, cancer_type or cell_line), text, page and size |
| `api/v1/project-samples/` | cohort, field, value, optional rail_ids, text (all terms, double quotes for whole phrases), page, size up to 100 and sort (run, title, sample_id or junction_count, default -junction_count) |
| `api/v1/transcripts/` | q gene, alias or Ensembl ID |
| `api/v1/flanks/` | key (an exact stranded junction) and length from 20 to 500. Returns the exon sequence on both sides in transcript direction, FASTA and Primer3 input. Also `atlas.flanks(key, length)` |
| `api/v1/figure/` | q, format (pdf, svg, png), optional ordered zero-based rows, scale, direction, reference, colors, dimensions and dpi |
| `api/v1/search/` | q, mode, cohort, compare, filters, min_reads, min_runs, rank, pin, page, size, sort, and for `rank=uncatalogued` motif, snaptron, compare_detected, min_studies, min_length, max_length |
| `api/v1/detail/` | q, mode=exact, cohort filters, page and compare_page |
| `api/v1/runs/` | exact query with track index, optional group label and sort |
| `api/v1/export/` | query, kind=junctions or runs, format=tsv or csv, optional track, group and sort |
| `api/v1/<dataset>/snaptron[/<snaptron_id>]` | regions or ID, exact, contains, strand, rfilter, sfilter, sids, fields, limit, offset, format |
| `api/v1/<dataset>/samples[/<rail_id>]` | sfilter, sids, fields, limit, offset, format |
| `api/v1/srav1m/liftover/<snaptron_id>/` | JSON with mm10 and mm39 coordinates or rejection reason |

Search `sort` is empty or an optional leading `-` for descending and one of position, length, reference, site_class, runs, runs2, delta, group_count, reads, median, samples, studies, donors or repeated. It orders the full ranked list before paging, breaks ties by coordinate, puts missing values last and leaves counts and the drawn selection unchanged. Run tables and run exports take `sort` as reads, donor_psi, acceptor_psi, gene_share, study, tissue, cancer_type, run or title with the same `-` prefix. The default is reads descending. Names outside these lists return HTTP 400. On the command line write `--sort=-runs`. Each row on a search page carries `top_study` with `label`, `title`, `runs` and `eligible` for the primary cohort's best supported group (tissue for GTEx, cancer type for indexed CCLE, null when the row has no qualifying run): most qualifying runs, then highest fraction of its eligible runs, then label. `detail` returns `usage` with one entry per cohort (`gene`, `min_coverage`, and `median`, `pooled` and `covered` for `donor`, `acceptor` and `gene_share`; null for an unknown strand), study cards and GTEx tissues add the median `donor_psi`, `acceptor_psi` and `gene_share`, and run rows add those ratios and the `donor_total`, `acceptor_total` and `gene_total` read sums. Run rows also add `title`, `attributes`, `sex`, `age` and `cell_line_info` from the sample index. Run exports add the ratios, totals, `title` and `attributes`.

URL-encode plus strand as %2B. JunctionAtlas coordinate searches require an explicit mode of exact, contained or overlap. Call `resolve/` (or `atlas.resolve(text)`) to choose one. The page size limit is 200. An empty compare disables the second track. Export streams all matching rows, including dataset, scope, release and query parameters. Access remains subject to the mounted site's authentication rules.

See `help/#api` for live examples and the supported subset of [Snaptron queries](https://github.com/ChristopherWilks/snaptron/blob/7cda3398a8adf445aafaf1a3940183ec1279a731/docs/source/wsi.rst). The compilation endpoints default to TSV, overlap and native coordinates, including mm10 for srav1m. Request `assembly=mm39` for projected mouse junctions. Limit is 1–10,000 rows, default 1,000. Sample filters require positive support but preserve source-wide summary statistics. For counts restricted to a cohort, use the JunctionAtlas endpoints.

## Verification

```zsh
python -m pytest -q tests
JA_SNAPSHOT_TEST_CONFIG="$JUNCTIONATLAS_CONFIG" python -m pytest -q tests
python benchmarks/measure.py "$JUNCTIONATLAS_CONFIG"
python benchmarks/published.py "$JUNCTIONATLAS_CONFIG"
```

Fixture tests build miniature catalogs. The last command reports where published junctions appear in an evidence release. Snapshot tests target the local 20261215 data. At four reads per run, the STMN2 example has 475 of 221,989 eligible SRA bulk runs, 451 sample IDs, 149 study IDs and 74 studies with at least two supporting sample IDs. ERP016243 contributes 34 of 650 runs. Benchmark timings from the initial run are in [the measurement log](benchmarks/local-20261216.log). It includes 20 warm repetitions per query. The first call is not a controlled cold-cache measurement.

Sources and design references include [Snaptron](https://github.com/ChristopherWilks/snaptron), [SnapMine](https://github.com/ssec-jhu/snaptron-query), [GENCODE](https://www.gencodegenes.org/) and [HGNC](https://www.genenames.org/). This package does not bundle the underlying datasets.
