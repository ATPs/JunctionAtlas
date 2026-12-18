# Atlas 3 junction evidence

Search for a gene, then open **Novel candidates**. Three rankings use global evidence. **Live cohort** preserves the selected samples and their filters. Open an intron to see linked findings, the evidence behind each and the limits of the comparison. In **Genome-wide discovery**, the same rankings apply to known and novel junctions. The [Atlas 2 guide](discovery.md) describes the inherited importance score, original screening tests and event definitions.

## What the scores mean

All three scores are priorities for exploration. None is a probability of replication, a p-value or a measure of clinical importance. The highest scoring contrast is selected after searching many groups. Check the unselected studies, sample composition and counts before following up.

- **Importance** uses the original five score components. This preserves the existing ordering and all trace evidence.
- **Rare and specific** rewards concentrated detection in a group with fewer supporting studies. For each retained group with detection fraction f and d units detected, define C = f × min(1, d/5). Let W be the largest retained abundance contrast weight, or zero when none qualifies. The score is 100 × max(C) × (0.5 + 0.5 W/(W+25)) divided by the square root of the number of supporting studies at four reads, floored at one study. The concentration and contrast can come from different groups. Sparse sampling can look specific. A zero score leaves the junction available in other rankings.
- **Replicated differences** ranks matched questions first (above 50). Related settings with a repeated direction remain exploratory (up to 50). A zero means that no reviewed family reached the directional criteria. Many junctions have no reviewed comparison. Inspect the forest plot to distinguish absent coverage from conflicting estimates. The original repeated-direction badge is a separate [Atlas 2](discovery.md) screen.

## Normalized abundance

For each eligible unit, JPM is one million times the junction reads divided by total junction reads across all available chromosomes, contigs and strands in that unit. Sum technical libraries before division when their group has a shared analysis unit. The denominator includes the focal reads. Run identity combines dataset and rail ID. CCLE membership uses original SRA counts. Abundance comparisons retain the registered units, including samples or records for exploratory groups and runs for groups without a registered unit. These units may be dependent.

Exclude units with fewer than 100,000 junction reads from this layer to limit inflation from shallow sequencing. Means and medians include eligible zeros. Detection uses four pooled reads. Run breadth uses the same thresholds separately per record. Strong breadth also requires 10 JPM. Strong groups require two detected units and mean JPM of at least 10. Group counts can overlap. These cutoffs are display choices. A shift in gene expression, cell mixture or library composition can alter JPM without a splice-site change.

For each junction keep one group with at least four total reads per collection (GTEx, CCLE, TCGA, ENCODE, other SRA). Select by mean JPM times 1 + min(d, 5). Display the strongest contrast per category across disease, treatment, tissue, cell labels, genotype or perturbation, time and other fields. Require at least two eligible units in both arms and two detections in the higher arm. Contrast weight is the absolute difference of arm means divided by one plus the lower mean, multiplied by min(5, higher-arm detections) and min(5, smaller arm size). These are marginal summaries even for registered paired comparisons. Compare within studies and strategies. This selection deliberately emphasizes differences and cannot demonstrate differential expression.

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
atlas.highlights(view="detail", key="chr4:73413583-73418265:+")
atlas.highlights(view="detail", key="chr1:44214899-44218587:+")
```

The keys view accepts up to 100 pipe-delimited stranded keys spanning at most 2 Mb on one chromosome. Global discovery stores the exact top 250 for every available order, known status and evidence tier, using the same sort and tie-breaking as the API. Release validation checks every combination against the full index. Badge filters search this index, so they are not exhaustive. ERCC and SIRV spike-in control sequences are excluded from genome-wide discovery but remain available in region queries. For exhaustive queries use DuckDB directly.

| Table or view | Key and contents |
| --- | --- |
| ranked | part, jid and stranded coordinates, all original fields, finding, rare_score, repeat_score |
| libraries | rid, total junction reads and observations |
| abundance_breadth | part, jid, counts of strong records, studies and groups, peak record |
| abundance and abundance_changes | part, jid and gid or cid, selected numerical summaries |
| families | cid, family, oriented labels, review status, context and evidence |
| family_effects | part, jid, site and cid, covered counts, reads, depths, zeros, means and differences |
| protein | chrom, lo, hi, strand, prediction count and transcript previews |
| discovery | bounded cross-genome ranking index |

Join partition-local jids on both part and jid. Stable external identifiers combine assembly with chromosome, endpoints and strand. For a new build use a separate staging directory and matching [Atlas 2 inputs](discovery.md). Reuse unchanged numeric, registry, events, adjustment, comparison, replication, functional and advanced files. Run the analysis modules ingest, libraries, abundance, families, concordance and protein, then ranking3 and release3. The families command requires reviewed decisions and an archive identity crosswalk. Use each module's --help for parameters. Changes to family membership require recomputing whole affected families from counts. Ranking changes can reuse the numerical layers. Keep the previous release available and use release --publish only on a validated physical directory. The same operation on the prior directory rolls back the pointer.
