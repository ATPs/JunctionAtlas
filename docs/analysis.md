# Atlas 1 junction evidence and differential splicing

See [Atlas 2 discovery](discovery.md) for the expanded release, updated statistical methods and score definitions.

A compatible human analysis release adds a global evidence layer to the locus browser. Use **Highlights** for ranked junctions, **Junction evidence** for the selected intron, and **Genome-wide discovery** or **Comparison browser** to start without a gene. Cohort selectors affect the live counts. The evidence layer keeps the definitions from its release.

## What a row means

A junction is the assembly, chromosome, one-based inclusive intron bounds and strand. Its donor is the high boundary on the minus strand. Reference status requires an exact stranded match to a GENCODE intron. A locus label is the smallest containing gene on the same strand. Overlaps can make that label ambiguous. An unstranded observation contributes to the source inventory only.

Each compilation supplies counts for individual records. A run, tissue aliquot, sample accession, cell, donor and study represent different evidence. CCLE labels the original human SRA records. GTEx, TCGA and ENCODE each retain their own identities. Multiple ENCODE experiments can use the same cell line. Recurrence counts study accessions and cannot establish independent subjects.

The site denominator includes **every** observed same-strand edge sharing the site, across all count partitions. Pool numerator and denominator within the analysis unit before taking the ratio. A ratio requires at least ten local reads. A covered unit with zero reads of the target contributes zero. A unit below depth contributes to overall detection only. Missing or incompatible releases are unavailable. Rebuilding stops for invalid source identities, incomplete slices, duplicate observations or unreconciled count totals.

- Global support includes record counts at 1, 2, 4, 10 and 20 reads. Distinct sample, donor and study counts use four reads per record. A replicated study has at least two supporting sample identities. Donors are scoped to study and dataset. Missing donor IDs are excluded.
- Profiles report detected / eligible and conditional / covered at four pooled reads. Usage quartiles and the mean weight covered units equally. Pooled usage is reads / depth across covered units. The two percentages answer different questions. Higher local or gene expression alone can increase detection.
- Donor and acceptor usage quantify a single edge within its local alternatives. The splice graph can contain overlapping alternatives, alternative transcript ends and multiple exon paths. Reciprocal changes establish a junction switch. Isoform identity requires evidence for the whole transcript.
- For conservatively defined cassettes, inclusion is estimated as (left + right) / (left + right + 2 × skip). Counts in this channel are stored in doubled units, with a detection threshold of eight inclusion reads and depth of twenty. Positive effects indicate more inclusion in A. The key is the skipping intron. This three-edge proxy assumes comparable junction exposure. Unannotated paths, imbalanced arms and read-length differences can bias it. Check both flanks. Intron retention needs additional unspliced coverage.
- Annotated paths show transcript compatibility. A FLAIR match supports that exact junction in a collapsed long-read model. Models can share donors with other GTEx assays. OpenProt matches are at the ORF level. They provide no direct localization of a discriminating peptide.

## Study design and screening

The registry keeps screened, partial and recovered labels with their provenance. Availability of a label is independent of eligibility for inference. Selected comparisons include reviewed disease, treatment, cell-type, genotype, time and dose contrasts, donor-matched tissues and cancer-type comparisons. A time-point contrast does not fit a trajectory. The registry avoids unrestricted combinatorial pairing. The two arms, strategy, source, design, unit, pairing and limitations are in the comparisons table. Consult the primary study before attributing causality.

The numerical pass profiles comparison arms and designated reference groups. Donor-aware groups combine records within donor and condition, including Smart-seq pseudobulks. Matched tests require both measurements in the same donor. CCLE uses cell lines. Other descriptive comparisons can use sample accessions or records. Cases without adequate unit identity or coverage cannot produce a formal test. Without donor identification a nominal sample contrast may include technical replication.

Candidates for detailed site profiles need at least two edges each detected at four or more reads in three records. The target must also meet this support threshold. Keep annotated targets, novel targets with at least 1% pooled covered usage, and rare alternatives with at least 10% usage and four reads in three covered records. These record criteria screen computational cost. They do not demonstrate biological replication. Keep simple cassette estimates separately. Very rare and uncompetitive sites remain accessible in the underlying data.

## Inference

The effect is the difference of mean covered-unit ratios, **A minus B**. Paired analyses restrict both arm means to the covered intersection. Formal inference requires at least three paired donors or three independent units per arm. Each unit contributes one bounded measurement. This controls the influence of high-depth libraries and permits arbitrary within-unit overdispersion. There is no parametric count fit or latent-factor correction.

For independent units, let S = 1/nA + 1/nB. For paired differences in [−1,1], S = 4/nPairs. Hoeffding's inequality gives a conservative two-sided P bound min(1, 2 exp(−2 Δ²/S)). The pointwise 95% confidence radius is sqrt(S log(40)/2), clipped at the effect boundaries. These intervals are wider than many model-based intervals. They are pointwise, including when a selected estimate appears in a plot. The assumptions are independent units or independent pairs and a null of zero mean change in the covered population. Systematic coverage selection, correlated donors, technical batch and cell composition can violate the biological interpretation. Small studies have very low power, even for striking differences.

Bonferroni correction reserves half the family error for annotated edges and cassettes and half for unannotated edges. For T formal contrasts, K reference introns and C eligible cassette definitions, the annotated multiplier is 2 T (2 K + C). The unannotated multiplier is 8 T B² for B assembly bases, a deliberately conservative bound on ordered endpoints, strands and local-site choices. The multipliers cover all contrasts and both site definitions, including screened hypotheses. Adjusted values are capped at one. The differential badge also requires an absolute effect of at least ten percentage points. The adjusted P is a family-wise bound. It should not be interpreted as an estimated false discovery rate.

Descriptive effects require two covered units per arm and absolute effect of at least ten percentage points. Their intervals and P values are null. A stored nonsignificant test retains its P. Missing descriptive rows may also reflect small effects. Use group membership, covered counts, method and the partition completion manifest to distinguish missing information, ineligible tests and filtered rows. A missing web row alone carries no zero or significance interpretation.

## Reading the ranks

| Badge | Criteria |
|---|---|
| Differential | Adjusted P ≤0.05 and absolute effect ≥10 percentage points. |
| Switch | Two competitors at the same site move in opposite directions in the same significant contrast, each crossing between ≤40% and ≥60%. |
| Recurrent | Novel target with two or more studies each supporting at least two sample IDs. |
| High usage | Novel local alternative with peak eligible group median ≥20%. |
| Tissue enriched | Leading GTEx tissue median ≥20%, at least 15 points above the second among five or more adequately covered tissues. |
| Hotspot | At least two supported competitors and at least five high-usage records on an informative local site. |
| Repeated direction | Concordant descriptive changes of at least ten points in the two curated independent liver cancer cohorts, each with at least three covered units per arm. |
| Unannotated | Exact stranded intron is absent from the selected reference. |

For peak and tissue summaries, a site needs at least five covered records, 100 total covered reads and 20 alternative reads. Groups need ten covered units and 200 covered reads. Peak candidates need three conditional detections. The tissue screen includes covered zero groups. Recurrence, peak and hotspot badges are exploratory. Across-indication TCGA consistency is a separate summary. The registry records heterogeneity and membership limits. No pooled causal or random-effects claim is made from the two exploratory liver cohorts.

Ranking adds log10(1 + supporting records at four reads) to badge weights and, for differential rows, the absolute effect fraction times its weight. Under an optional TOML section the default weights are

```toml
[highlight_weights]
differential = 50
switch = 30
enrichment = 12
repeated = 12
hotspot = 3
recurrence = 8
high_usage = 12
magnitude = 15
```

The index favors reciprocal switches, then significant contrasts, then formal and better-covered effects. The strongest context can differ between badges. The score is an ordering aid with no probability interpretation.

## Data access

```python
from junctionatlas import JunctionAtlas
atlas = JunctionAtlas.from_config("config.toml")
locus = atlas.highlights("region", chrom="chr15", lo=72199024, hi=72231819, strand="-")
detail = atlas.highlights("detail", key="chr15:72202621-72206727:-", limit=250)
studies = atlas.highlights("registry", q="GTEx")
novel = atlas.highlights("discover", kind="novel", badge="Differential")
```

Use the same GET fields under `api/v1/highlights/`. Other views are `comparison` with cid, and `profiles` or `effects` with a junction key. Set format=tsv to export the selected view. Offline outputs contain more rows. The HTTP limit is 250. Regions span at most two megabases. Profiles retain up to 80 groups per site with GTEx priority. Effects retain up to 60 large effects per site. Comparison lists sample up to 30 leading changes per class per partition and retain up to 150 per class overall. Discovery retains up to 300 rows per class and badge combination. Sorting and filtering act within the materialized sets.

The optional analysis DuckDB contains registry tables and read-only Parquet views. Join numerical rows to junctions using **part and jid**. These identifiers are release-local. A site value of 0 denotes donor, 1 acceptor and 2 cassette. Source codes in junction_sources are 0 for human SRA, 1 GTEx, 2 TCGA, 3 ENCODE and 4 GENCODE. Preserve dataset with rail_id and source with Snaptron ID. The events use assembly, gene, strand and path coordinates to construct versioned identities.

```sql
SELECT j.chrom,j.lo,j.hi,j.strand,e.site,c.study,c.label_a,c.label_b,
       e.usage_a-e.usage_b AS delta,e.n_a,e.n_b,e.p
FROM differential e JOIN junctions j USING(part,jid)
JOIN comparisons c USING(cid)
WHERE j.part='chr15' AND j.lo=72202621 AND j.hi=72206727
  AND j.strand='-' AND c.study='GTEx'
ORDER BY abs(delta) DESC LIMIT 10
```

## Building and updating

The offline builder needs the analysis extra, a C++17 compiler with OpenMP, a private scratch directory, the human source catalog with all four compilations, its matched sample, group and CDS sidecars, and the matching assembly FAI. Use a new physical directory under `analyses/` next to the main catalog. Keep paths stable because offline views reference full Parquet paths. Use one worker per chromosome partition with an explicit CPU and memory budget. Run these commands with the supplied catalog configuration and separate staging and scratch paths.

```sh
python -m junctionatlas.analysis.registry "$CONFIG" "$ROOT/registry"
python -m junctionatlas.analysis.events --config "$CONFIG" --output "$ROOT/events"
python -m junctionatlas.analysis.context --root "$ROOT"
for part in chr{1..22} chrX chrY other
do
  python -m junctionatlas.analysis.ingest "$CONFIG" "$ROOT" "$SCRATCH" "$part"
  python -m junctionatlas.analysis.reduce "$ROOT" "$SCRATCH" "$part"
  python -m junctionatlas.analysis.index "$CONFIG" "$ROOT" "$SCRATCH" "$part"
done
python -m junctionatlas.analysis.release "$CONFIG" "$ROOT" "$SCRATCH"
python -m junctionatlas.analysis.release "$CONFIG" "$ROOT" "$SCRATCH" --publish
```

Pass the same optional long-read GTF to events and context, and the translated BED12 evidence to events. See each module's help for optional evidence. Validation precedes the pointer switch. Retry incomplete stages using the same arguments. For ranking changes copy immutable base, numeric, registry, events and web/context into new staging and run index and release. For new grouping, preserve the raw edge cache only if record identities and order are identical, recompute numerical partitions and regenerate downstream stages. Changes to the reference, assembly or raw files require a new build. Never edit an active release. Roll back by publishing a validated prior directory for the same main snapshot. Without an earlier release, removing only the current symlink restores the original browser.
