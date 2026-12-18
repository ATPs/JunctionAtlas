# Atlas 2 discovery guide

Atlas 2 ranks every observed stranded intron, including singletons. The underlying count sources, coordinate convention, nucleotide orientation and event definitions are shared with [Atlas 1](analysis.md). Use **Highlights** to inspect the current locus, **Genome-wide discovery** to search ranked lists and **Comparison browser** to search a study, arm or method. The registry supports pagination and server-side filters. A selected junction links to the underlying evidence, optional annotations and numerical distributions.

## Reading the evidence

An intron absent from GENCODE is a candidate unannotated splice. A genomic variant, a causal allele or a complete transcript requires other evidence. Alignment ambiguity, paralogs and repetitive sequence can produce recurrent calls. Usage can approach 100% at a site with little competition. Inspect the other site, counts, tissue and coverage before following up.

| Tier | Interpretation |
|---|---|
| Trace | Fewer than three records with at least four reads and no featured contrast. A single supporting read is enough for indexing. |
| Supported | Three or more such records, without a featured contrast. |
| Exploratory | A retained difference of at least five percentage points without an adjusted hit. One covered unit per arm can supply a descriptive result. |
| Adjusted | At least five percentage points and a model-based, within-comparison adjusted P at most 0.05. |

A Trace badge also flags sparse records in the other tiers. A site is a donor, acceptor or three-edge cassette inclusion estimate. A difference is always A minus B. The separate evidence score measures discovery priority. It has no probability interpretation.

### Score out of 100

- **Support, 20 points.** Use the smaller of one and 0.18 log10(1 + records) + 0.07 log10(1 + reads), multiplied by 20.
- **Structure, 15 points.** Canonical or minor canonical motifs contribute 30% of the allocation. Two annotated termini add 30%, one adds 15%. An exact FLAIR splice adds 40%. A long-read model can share a source with the RNA evidence.
- **Replication, 20 points.** Sample and identified donor breadth contribute up to ten points. Repeated support in study accessions adds up to six. The two curated liver cancer cohorts can supply four more for repeated direction. Study accessions alone do not establish independent material.
- **Usage, 20 points.** Start with square root of peak median usage or pooled site usage, at a site with an adequately supported alternative. Reduce weight with fewer than ten covered records or twenty competing reads. Apply the same depth and unit discounts within the selected peak group, or halve the pooled estimate's points if no peak qualifies. The High usage badge requires at least 15% median, five covered units, ten competing reads in the featured group, and four usage points.
- **Effect, 25 points.** Up to 17 points for absolute change multiplied by sqrt(n/(n+5)), where n is the smaller covered arm size. Four more points each for an adjusted hit and a reciprocal dominance switch. At one site, both significant edges must move in opposite directions across the 40% and 60% boundaries in the same contrast. The featured contrast prioritizes switches, adjusted effects and then weighted magnitude. Peak group and featured comparison can differ.

The `[discovery_points]` TOML keys are support, usage, effect, structure and replication. They must be nonnegative integers summing to 100. See `priority.py` and `rank_discovery.py` for the exact calculation. Tissue enrichment requires at least five covered GTEx contexts, a leading median of at least 15% and a gap of at least ten percentage points. Hotspots have two supporting alternatives and at least three high-usage records.

## Analysis population

The expanded registry preserves existing IDs. The screen uses biological fields, partial and recovered labels, explicit controls and a subset of ordered or anchored comparisons in larger designs. It deduplicates run memberships. Study-local donors and verified cell lines are the eligible biological units. Multiple libraries or cells from one donor and condition are pooled before computing ratios. Other sample and run comparisons are descriptive. Cell composition, treatment allocation, provider and batch can confound a difference.

Site depth includes all stranded edges at the same end, even weak competitors. The screen retains every stranded edge's site totals. Ratios require at least ten reads. Cassette inclusion uses twice-scaled counts and depth of at least twenty. Detailed site contrasts require an alternative with four reads in at least two records. Known targets qualify directly. For novel targets, the screen uses high local usage in two records, at least four covered reads at 1% pooled usage, at least eight covered reads at 0.1% with two supporting records, or a high-usage record and two records of at least two reads with four covered reads overall. High local usage here means at least four reads and 10% of site depth.

Only contrasts touched by either arm's observation are evaluated. A covered arm with no focal reads contributes zero. Missing coverage remains missing. Selected groups have sparse profiles, with additional coverage conditions for non-reference groups. A missing comparison row can therefore mean no signal, inadequate depth, a filtered descriptive effect or ineligibility. A stored effect with null inference fields is descriptive. Formal tests retain nonsignificant results.

## Statistical interpretation

For at least three covered pairs, use the mean of within-donor usage differences and a paired t reference. For at least three independent units per arm, use the difference of group means with Welch standard error and degrees of freedom rounded down. A standard deviation floor of 0.05 on differences or arm measurements prevents zero-variance fits from generating infinite test statistics. The intervals are pointwise 95% model intervals truncated to the effect range. A t reference can be poorly calibrated with few units or strongly asymmetric or zero-inflated ratios. The browser flags adjusted estimates with fewer than 30 covered units in either arm. The cutoff is a warning, not a guarantee of calibration.

For each comparison separately, pool tested donor, acceptor and cassette hypotheses across the genome. Round nominal P values upwards in 0.01 log10 increments, with a minimum of 1e-300, before Benjamini–Hochberg adjustment. Bins use their final tied rank. The five-point effect filter is applied after correction. This is a model-based screen conditional on eligibility. Selecting a best contrast across many studies is not covered by the within-comparison correction. Check repeated direction, informative depth and independent validation before claiming a regulated splice.

The chondrogenesis analysis estimates one linear slope per donor with at least three covered visits spanning seven days. The HCC analysis pools paired effects across two independent collections with DerSimonian–Laird variance and a modified Hartung–Knapp interval. Sparse and zero-variance outcomes remain flagged. With two studies heterogeneity is poorly estimated. Matched HCC estimates use the verified paired subset, distinct from the descriptive registry arm means.

## Access, rebuilding and rollback

Use `atlas.highlights("discover", kind="novel", tier="Trace")` or `atlas.highlights("registry", q="ERP017126", page=1)`. Region tables include all observed stranded junctions. HTTP results and TSVs are capped at 250 rows per request. Discovery combines leading results per tier and class under several metrics, so its inherited orders other than importance are not exhaustive in Atlas 2 releases. Atlas 3 releases store the exact top 250 for every order ([Atlas 3 guide](atlas3.md)). Comparisons retain up to ten leading candidates per class per partition, then 150 per class globally. Exact profiles keep up to 80 groups per site. Detail retains up to 120 effects per junction. The complete numerical data are in the read-only analysis catalog. Join by part and jid. Use `differential_adjusted` for adjusted effects, `functional` for peptides, conservation and frame compatibility, and `longitudinal` and `hcc_meta` for study-specific estimates.

In a fresh analysis directory, use the [common build procedure](analysis.md) for the source registry, events, context and ingest. The expanded registry takes the original registry directory as its input. The native discovery reducer additionally requires GSL headers and libraries. Local bigWig scoring requires pyBigWig. See each command's help for optional source formats.

```sh
python -m junctionatlas.analysis.expand "$ORIGINAL_REGISTRY" "$ROOT/registry"
for part in chr{1..22} chrX chrY other
do
  python -m junctionatlas.analysis.ingest "$CONFIG" "$ROOT" "$SCRATCH" "$part"
  python -m junctionatlas.analysis.reduce "$ROOT" "$SCRATCH" "$part" --discovery
  python -m junctionatlas.analysis.aggregate "$CONFIG" "$ROOT" "$SCRATCH" "$part"
  python -m junctionatlas.analysis.priority "$CONFIG" "$ROOT" "$SCRATCH" "$part"
done
python -m junctionatlas.analysis.aggregate "$CONFIG" "$ROOT" "$SCRATCH" adjust
for part in chr{1..22} chrX chrY other
do
  python -m junctionatlas.analysis.rank_discovery "$CONFIG" "$ROOT" "$SCRATCH" "$part"
done
```

Build optional functional and longitudinal evidence before validation. Keep the scratch arrays until the longitudinal pass finishes. Use the release command to validate all partitions and build comparison buckets and global lists. Publish only a completed snapshot. Repoint to a prior validated snapshot to roll back. For score-only updates, retain the immutable upstream numerical and summary inputs in new staging and rerun priority, ranking and release. Changes to group composition require numerical recomputation and a fresh adjustment.
