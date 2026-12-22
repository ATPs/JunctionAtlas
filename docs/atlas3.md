# Atlas 3 junction evidence

Search for a gene and read **Start here** first. It lists a few junctions with the reason each stands out. For full rankings, open **Highlights** or **Novel candidates**. Three rankings use global evidence. **Live cohort** preserves the selected samples and their filters. Open an intron to see linked findings, the evidence behind each and the limits of the comparison. In **Genome-wide discovery**, the same rankings apply to known and novel junctions. The [Atlas 2 guide](discovery.md) describes the inherited importance score, original screening tests and event definitions.

## What the scores mean

All three scores are priorities for exploration. None is a probability of replication, a p-value or a measure of clinical importance. The highest scoring contrast is selected after searching many groups. Check the unselected studies, sample composition and counts before following up.

- **Importance** uses the original five score components. This preserves the existing ordering and all trace evidence.
- **Rare and specific** favors concentrated detection in a group, reproducible support and rarity across the catalog. The leading study, assay when reviewed, group, detected units and detection rate accompany the score. Expand **Normalized junction abundance** for the comparison and the study discount. A negative search for a protocol label leaves the assay unresolved. Study identifiers can overlap biologically.
- **Replicated differences** ranks matched questions first (above 50). Related settings with a repeated direction remain exploratory (up to 50). A zero means that no reviewed family reached the directional criteria. Many junctions have no reviewed comparison. Inspect the forest plot to distinguish absent coverage from conflicting estimates. The original repeated-direction badge is a separate [Atlas 2](discovery.md) screen.

## Start here

No single score surfaces every kind of interesting junction. Start here gives up to eight known and eight novel junctions in a region of up to 3 Mb. The picks take turns through the reasons below, in this order, so a junction that leads on one kind of evidence is not hidden by the others. Sample filters do not change the list.

| Reason | Condition | Order |
| --- | --- | --- |
| disease | listed on a disease page (see below), in a gene without near-identical copies or rearranged segments | average change × share of covered studies that agree × covered studies, up to six |
| topic | listed in a topic (see below) with a chance rate of at most 5%, in a gene without near-identical copies | chance rate, then size of the change |
| tested | adjusted P of at most 0.05, a difference of at least 10 percentage points and five units in the smaller group | difference, reduced below 20 units |
| observed | no formal test, a difference of at least 20 points and three units in the smaller group | difference, reduced below eight units |
| specific | three or more detected units in the leading group, and a detection contrast of at least 0.25 with a comparison group (D in the rare model below) | rare score |
| repeated | same direction in at least two studies of one question | replicated score |
| long_read | novel, with an exact match in collapsed GTEx long-read models | importance |
| protein | novel, with a resolved protein prediction | importance |
| recurrent | novel, with at least two samples in each of three or more studies | importance |

The difference is the strongest contrast stored for the junction, chosen from many comparisons. It is a lead and needs checking in the evidence view. Conditions and wording are in `junctionatlas/analysis/start.py`.

## Diseases

A disease page compares patients with controls in independent studies and lists the junctions that change in the same direction. Release atlas3.6 has 43 diseases, and 36 of them list at least one junction. The other seven say that nothing repeats: autism, Duchenne muscular dystrophy, endometriosis, fatty liver disease, multiple sclerosis, Parkinson disease and ulcerative colitis.

**Studies.** `analysis/data/diseases.tsv` names every study, the two groups, any restriction and the reason for each study left out. We read group labels, titles and sample details to choose them. Studies are pooled only within one tissue group. Blood is never averaged with brain, and cells grown in the lab are never averaged with patient tissue. After the first results, we removed a few studies because marker genes contradicted their labels. Their reasons are in the same file.

**Counts.** Every study is recounted from the junction reads, so little change can be told from too few reads. A sample counts with at least 10 reads at the splice site, and a study counts with at least three units per group. The unit is a person when the donor is recorded for everyone and each group has three people. Otherwise it is a sample. TCGA uses people with both tumor and normal tissue when there are at least three.

**Average and list.** The average is a random-effects mean with a Hartung-Knapp error. A junction is listed when all of these hold:

- the average change is at least 5 percentage points
- at least 75% of the covered studies change in that direction
- at least half of the studies in the group, and never fewer than two, have enough reads
- chance explains at most 10% of the junctions with evidence at least as strong

A study is shown as agreeing when it moves at least 5 points in the average direction, so this count can be lower than 75%.

**Expected by chance.** Evidence is the average change divided by its error. We flip the direction of whole studies and count how many junctions still pass with evidence at least as strong. The list itself is ordered by size of change, agreement and number of studies, so this rate does not rise steadily down the page. Flips that change nothing for a junction are left out. Known and novel junctions are judged apart, and so are junctions covered in two studies. As a check, scrambled directions gave 42 listings where the real ones gave 65,964, in groups of up to six studies. The rate does not cover a difference that studies share, such as RNA quality or a changed mix of cells. We chose the coverage rule after comparing three rules on real and scrambled directions, so it was not fixed in advance.

**Reading a page.** Two studies give a lead and no more. Cancers list thousands of genes because tumors and normal tissue contain different cells. **Rare in healthy tissue** keeps junctions found in at most 1% of GTEx samples. Junction pages show the same junction in every disease with enough reads. Python: `atlas.highlights("diseases")` and `atlas.highlights("disease", topic="psoriasis", group="Skin", kind="novel", rare="yes")`.

**Rebuild.** `python -m junctionatlas.analysis.diseases CONFIG STAGED_RELEASE SCRATCH` writes four disease tables and `diseases.json`.

## Healthy organs

A junction page shows the average share of reads at one splice site that use the junction, for each GTEx tissue with at least 10 covered samples. Tissues are grouped by organ, and cultured cells are left out. The splice site is the one whose usage differs more between tissues. SRA organ labels are not used, because a word list places only 66% of bulk runs and has not been checked.

## Topics

A topic gathers independent studies of one treatment, infection or lost gene and lists the junctions that change the same way in them.

**Membership.** Submitted group labels decide which comparisons belong. The rules were fixed before reading any splicing result. Each topic uses bulk comparisons with at least three units in both groups and a control-like comparison group. Combination treatments are left out. Each study contributes one comparison, chosen by group size. For lost genes, the comparison whose two labels differ least comes first. Studies whose accessions lie within 25 of each other often share samples and count once. Studies whose titles name another assay, such as CLIP, GRO-seq, ribosome profiling or circular RNA, are left out. The build stops if two studies of a topic share a sample. Treatment and infection patterns are in `analysis/data/topics.tsv`. Lost genes are read from labels such as `siTDP-43`, `EZH2 KO` or an ENCODE target. A few comparisons need a reader and are listed with a written reason in `analysis/data/topic_additions.tsv`. The interface marks them.

**Agreement.** A study counts when both groups have at least three covered units and donor or acceptor usage changes by at least 10 percentage points. A junction is listed when at least two studies change and at most one study disagrees for every five that agree.

**Chance rate.** A junction in which studies disagree cannot be a shared effect. Disagreements therefore show how often unrelated changes agree by luck. For each study, let u be its share of changes that are rises. The chance q that a set of studies agrees follows from their values of u, so a study with mostly rises does not look like agreement. Each disagreeing junction stands for q/(1−q) lucky agreements. The rate divides these by the agreeing junctions with the same number of changed studies and at least the same mean change. Lists stop at 20%. Many topics list nothing.

The rate assumes that studies are independent. It does not cover a bias that studies share, such as RNA quality that differs between patients and controls, or a change in cell composition. It describes a list and not a single junction. Topics with two studies rest on less evidence than their rate suggests.

**Reading a topic.** Each study keeps its own column, including opposite changes. From atlas3.6, listed junctions are recounted from the reads. A small number means little change, a gap means that a group had fewer than three covered samples, and agreement is given out of the studies with enough reads. Earlier releases kept only differences of at least 5 points, so a gap can also mean little change there. The recount does not alter which junctions are listed or their chance rate. Genes with near-identical copies are placed last because their reads can align to the wrong copy. Python: `atlas.highlights("topics")` and `atlas.highlights("topic", topic="loss_TARDBP", q="STMN2")`.

**Rebuild.** `python -m junctionatlas.analysis.topics STAGED_RELEASE CATALOG` writes the three topic tables and `topics.json`. Add `--reads RAW` to recount the listed junctions. `python -m junctionatlas.analysis.seal STAGED_RELEASE PARENT` then checks the new tables and writes the manifest.

## Headline differences

Each junction carries one headline comparison. Highlights, Start here and genome-wide discovery show it. Releases with `headline_model: three-per-group-v1` choose it as follows.

- An adjusted comparison stays as it was.
- Otherwise both groups need at least three covered units. The strongest stored difference that meets this becomes the headline.
- When no stored comparison qualifies, the junction shows no difference. It loses the points for the difference, moves to the Supported or Trace tier and gets the badge **Few samples**. The thin comparisons stay in the effects table of the junction page.

The rule replaced headlines for most junctions. In the release before it, 83% of 6.15 million headline differences had fewer than three covered units in a group. Three units are a minimum for a lead and not strong evidence. The importance score still grows with group size.

`peak_units` gives the covered units behind the highest usage. Sorting by highest usage puts larger groups first among equal values.

**Check against published junctions.** `python benchmarks/published.py RELEASE.toml [OLDER.toml]` looks up 27 junctions from papers and one common intron from each of 10 housekeeping genes. The headline rule and the topics left the count in Start here at 24 of 27. CLCN1 exon 7a entered and an EZH2 poison exon left, because topics now take some of the turns. Release atlas3.6 has 23 of 27. One MBNL1 exon 5 junction left the list, while the other two junctions of that exon are in it. None of the 10 housekeeping introns is on a disease page. Untested differences now give a reason for five of the 10 housekeeping introns, up from three. The two additions compare three or four samples per group. Treat an untested difference between small groups as a prompt to look, even when it is large.

## Rare ranking model

The `concentration-v2` model is a discovery heuristic. It keeps single-study leads, avoids rewarding unbounded read counts and makes no claim of statistical calibration.

1. Use the retained abundance groups below. For each group with d detected units among n eligible units, concentration is (d/n) × d/(d+3). Among registered comparisons containing that same group, require higher mean JPM, at least two detections in this group and two eligible units on both sides. For each positive detection fraction difference, multiply it by min(1, smaller arm size / 8). Let D be the maximum, defaulting to zero. This comparison can differ from the strongest marginal abundance change.
2. Multiply concentration by (0.6 + 0.4 D). Multiply by 0.35 if every member has documented specialized sampling, such as protein-bound RNA, short RNA or targeted capture. This discount addresses comparability with ordinary transcriptome libraries. Mixed or unreviewed groups retain full weight. The assay review covers a targeted subset of studies. Select the largest resulting value G, breaking ties by more detections and then smaller group ID.
3. Structural weight S = 0.65 + 0.25 × structure_score/15 + 0.10 when a gene contains the interval on the same strand, with only the final 0.10 term omitted otherwise. Corroboration weight C = 0.75 + 0.25 × clamp((replicated_studies − 1)/2, 0, 1). This uses accessions with multiple supporting sample IDs. It is distinct from cross-study agreement on a contrast.
4. Base score = 100 G S C / √(1 + n4/200 + max(studies − 1, 0)/12). Here n4 and studies use four-read record support. Rank these scores within the leading dataset and study, separately for annotated and novel junctions. Ties use partition name then local junction ID. For position k, divide the base score by 1 + 0.12 log₂(1 + (k − 1)/4). This gently reduces the influence of studies producing many high scores. There is no fixed quota. Adding studies or changing the set of candidates requires recalibrating across the genome.

## Junction findings

Junction detail shows up to three findings for both known and novel junctions. An adjusted comparison leads when it meets the Atlas 2 screen of at least five percentage points and a BH-adjusted P of at most 0.05. The lead has the smallest adjusted P among the stored effects, breaking ties by larger absolute difference, comparison ID and site. The text names the study, arms, measured quantity, effect and covered units. Fewer than 30 covered units in either arm triggers a caution about the small cohort. Donor- and acceptor-site usage are conditional fractions. Cassette effects measure inclusion using the separate cassette event definition.

Atlas 3 detail checks the full serving index of up to 120 effects per junction before applying the requested display limit. That index uses offline switch, adjustment and effect-magnitude priorities. The detail view lists all qualifying adjusted comparisons in that order, then the remaining effects by absolute difference. The separate effects download keeps its magnitude order. The complete estimates are available in `differential_adjusted`. Each BH adjustment applies within its comparison. Choosing a lead across comparisons is an exploratory prioritization. [Atlas 2 statistical methods](discovery.md#statistical-interpretation)

Matched comparison questions come next, followed by exact observations in collapsed GTEx long-read models for novel junctions and direction agreement in related study designs. Collapsed models count transcript structures and can share donors with other GTEx assays. A localized detection finding reports both arms of the leading rare-group comparison when its detection fractions differ by at least ten percentage points. This display cutoff is descriptive. Descriptive abundance, conditional usage, protein predictions and detection breadth provide context. Fewer than three records with four or more reads triggers a sparse-support finding.

## Mitochondrial split reads

Human chrM alignments can arise from mitochondrial DNA deletions, RNA processing or alignment artifacts. Search a short interval or a stranded key to examine read support and detection. In the mitochondrial view choose **View global support** then **View all chrM support** for the 250 best supported stranded intervals. The live cohort retains its original query bounds. In the ranked table, chrM has null known status, the Split read tier and no splicing scores or badges. The website excludes these alignments from novel discovery and competing-site plots. The offline build excludes them from site estimates, formal tests, multiple-testing adjustment and study-direction scores. Whole-library junction-read denominators still include all mapped split reads for comparability.

## Normalized abundance

For each eligible unit, JPM is one million times the junction reads divided by total junction reads across all available chromosomes, contigs and strands in that unit. Sum technical libraries before division when their group has a shared analysis unit. The denominator includes the focal reads. Run identity combines dataset and rail ID. CCLE membership uses original SRA counts. Abundance comparisons retain the registered units, including samples or records for exploratory groups and runs for groups without a registered unit. These units may be dependent.

Exclude units with fewer than 100,000 junction reads from this layer to limit inflation from shallow sequencing. Means and medians include eligible zeros. Detection uses four pooled reads. Run breadth uses the same thresholds separately per record. Strong breadth also requires 10 JPM. Strong groups require two detected units and mean JPM of at least 10. Group counts can overlap. These cutoffs are display choices. A shift in gene expression, cell mixture or library composition can alter JPM without a splice-site change.

For each junction keep one group with at least four total reads per collection (GTEx, CCLE, TCGA, ENCODE, other SRA). Select by mean JPM times 1 + min(d, 5). Display the strongest contrast per category across disease, treatment, tissue, cell labels, genotype or perturbation, time and other fields. Require at least two eligible units in both arms and two detections in the higher arm. Contrast weight is the absolute difference of arm means divided by one plus the lower mean, multiplied by min(5, higher-arm detections) and min(5, smaller arm size). These are marginal summaries even for registered paired comparisons. Compare within studies and strategies. This selection deliberately emphasizes differences and cannot demonstrate differential expression.

## Group labels and comparison history

Normalize doubled apostrophes within the same dataset, study, strategy, field, source mode and scope. Merge exact duplicate labels by union of run IDs, then reconstruct experimental units. Rebuild affected comparisons, deduplicate equivalent arm memberships and retire contrasts between identical arms. A strict group remains separate from recovered membership. Historical comparison aliases resolve to the replacement ID. The audit tables retain both IDs and any change in orientation. Independent cohort exclusions remain in force when labels change.

## Cross-study estimates

Freeze direction, source evidence and design class before looking at outcomes. Review study material, experimental conditions and shared cohorts separately from label similarity. Match one contrast per study per family. Related samples and uncertain designs remain visible. Collapse repeated donors within study when resolved, with paired donor intersection for the two hepatocellular carcinoma cohorts. For unresolved designs the estimates summarize specimens, without assuming independence.

The coordinates are 1-based inclusive intron endpoints. The left endpoint is the donor on the plus strand and the acceptor on the minus strand. For each role and family retain sites with two distinct junctions each supported by four reads in at least one unit. Evaluate each such junction in every family member. Total depth includes all observed same-strand alternatives at that endpoint, even one-read edges. Within each unit with depth at least ten, use focal reads divided by depth. A covered zero contributes zero. Require at least two covered units per arm for a difference of means, with coverage on both sides for paired donors. Lower coverage gives a missing estimate. These are conditional site fractions. Event PSI requires the separate event definition.

For ranking, exclude uncertain studies. Count changes of at least five percentage points with two units having at least four focal reads and two having at least four competing reads across arms. Require at least two qualifying studies in one direction and more than all material changes in the other direction, including weak opposite changes. Each qualifying study in the leading direction contributes min(1, smaller covered arm size / 8) × min(1, absolute difference / 0.30). Divide their sum by all non-uncertain studies in the family, including missing estimates. Multiply by one minus the opposite fraction and scale by 50. Add 50 for a matched question and use the best site and family. Plot all effects, including uncertain, opposite, low-support and null outcomes. The paired HCC intervals use matching offline paired standard errors and a two-sided 95% Student t critical value, clipped to the parameter range. They are unadjusted and unstable in small or skewed samples. The independent HCC meta-analysis retains its original stricter coverage rules. Other family differences are descriptive.

## Conditional protein changes

Use the same functional candidate set as the coding phase and GTEx long-read layers. Compare a reference coding transcript with either a path replacing intervening sequence with the observed junction or a compatible long-read exon chain. Translate from the projected reference start to the first stop. The latter model can contain multiple changes. The display distinguishes shifted frame, retained phase, alternative or premature termination, missing stops and unresolved predictions. A partial alignment is a window. Previews cover up to four alternatives. Different reference transcripts can give different consequences, and protein abundance or stability cannot be inferred from translation of a reference sequence. Check direct peptide evidence separately.

A comparison requires the focal junction to lie inside the reference coding sequence, after the start codon and before the stop codon. Junctions in untranslated regions or overlapping the start codon are reported as unresolved. References with an internal stop, including selenoproteins, are excluded. A premature stop is defined relative to the projected reference stop. A long-read path with inserted coding sequence can therefore end early and still encode a protein longer than the reference. Compare the reference and predicted lengths before inferring truncation or nonsense-mediated decay.

## Query and build

Use the existing highlights endpoint with these parameters, or the equivalent Python call.

```python
atlas.highlights(view="region", chrom="chr15", lo=72199024, hi=72231819,
                 kind="novel", order="rare")
atlas.highlights(view="discover", order="replicated", limit=100)
atlas.highlights(view="start", chrom="chr19", lo=17601327, hi=17688382, strand="-")
atlas.highlights(view="shortlist", keys="chr19:17641557-17642413:-|chr8:79611215-79616821:+")
atlas.highlights(view="discover", kind="novel", group="retina", min_group=10)
atlas.highlights(view="discover", genes="STMN2 UNC13A KCNQ2")
atlas.highlights(view="detail", key="chr4:73413583-73418265:+")
atlas.highlights(view="detail", key="chr1:44214899-44218587:+")
```

The keys view accepts up to 100 pipe-delimited stranded keys spanning at most 2 Mb on one chromosome. The shortlist view accepts up to 100 from any chromosomes and returns every Start here reason that holds for each. Updated TSV exports include the physical snapshot and rare model identifier. Global discovery stores the exact top 250 for every available order, known status and evidence tier, using the same sort and tie-breaking as the API. Release validation checks every combination against the full index. Three more filters cover the genome: `genes` takes up to 200 symbols, `group` takes words that must all occur in the names of the compared groups, the group with the highest usage or the most specific group, and `min_group` sets the smallest group of the headline comparison. These filters and the badge filter read `web/search.parquet`, which holds every known junction and every novel junction above the Trace tier or with an evidence badge. The response then has `complete: true`. In releases without that file a badge filter searches only the stored lists and can miss lower-ranked junctions. ERCC and SIRV spike-in control sequences are excluded from genome-wide discovery but remain available in region queries. For exhaustive queries use DuckDB directly.

| Table or view | Key and contents |
| --- | --- |
| ranked | part, jid and stranded coordinates, all original fields, finding, rare_score, repeat_score |
| assays | gid, reviewed sampling protocol and evidence |
| group_history and comparison_history | changed identifiers, label corrections and source provenance |
| libraries | rid, total junction reads and observations |
| abundance_breadth | part, jid, counts of strong records, studies and groups, peak record |
| abundance and abundance_changes | part, jid and gid or cid, selected numerical summaries |
| families | cid, family, oriented labels, review status, context and evidence |
| family_effects | part, jid, site and cid, covered counts, reads, depths, zeros, means and differences |
| protein | chrom, lo, hi, strand, prediction count and transcript previews |
| search | ranked junctions that the genome-wide filters cover |
| discovery | bounded cross-genome ranking index |

Join partition-local jids on both part and jid. Stable external identifiers combine assembly with chromosome, endpoints and strand. For a new build use a separate staging directory and matching [Atlas 2 inputs](discovery.md). Reuse unchanged numeric, registry, events, adjustment, comparison, replication, functional and advanced files. Run normalize on the expanded registry before the numerical build. For unchanged count inputs, reduce --discovery --refresh-from can reuse unaffected profile and comparison rows from a validated baseline. Rerun aggregate, priority, rank_discovery and release on the matching intermediate. Build libraries, abundance, families, concordance, protein and assays, then ranking3 and release3 for publication. The assays module accepts a reviewed run-level TSV. The families command requires reviewed decisions and an archive identity crosswalk. Use each module's --help for parameters. `python -m junctionatlas.analysis.refine STAGED_RELEASE PARENT_RELEASE` applies the headline rule to a staged copy of a validated release, writes the search file, repeats the checks and seals the copy. Changes to family membership require recomputing whole affected families from counts. Ranking changes can reuse the numerical layers. Keep the previous release available and use release --publish only on a validated physical directory. The same operation on the prior directory rolls back the pointer.
