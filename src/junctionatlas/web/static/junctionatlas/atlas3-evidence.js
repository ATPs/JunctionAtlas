import {el, fmt, pct, safeUrl} from './dom.js';
import {fmtDelta, fmtSiteShort, fmtUsage} from './highlights-api.js';

const FINDINGS = {
  related: ['Related studies · exploratory', 'ja-family-evidence', 'View study estimates'],
  replicated: ['Matched studies · descriptive', 'ja-family-evidence', 'View study estimates'],
  protein: ['Predicted protein consequence', 'ja-protein-evidence', 'View sequence alignment'],
  abundance: ['Normalized abundance', 'ja-abundance-evidence', 'View group counts'],
  usage: ['Conditional splice-site usage', 'ja-global-usage', 'View usage and competing reads'],
  support: ['Detection', 'ja-global-support', 'View supporting records'],
};

export function renderAtlas3Findings(container, data) {
  if (!container) return;
  const findings = data?.analysis === 'atlas3'
    ? (data.findings || []).filter(f => FINDINGS[f.kind] && f.text).slice(0, 3)
    : [];
  container.hidden = !findings.length;
  container.replaceChildren(...findings.map(finding => {
    const [label, id, link] = FINDINGS[finding.kind];
    return el('article', {className: 'ja-atlas3-finding', dataset: {finding: finding.kind}},
      el('h3', null, label),
      el('p', null, finding.text),
      el('a', {
        className: 'ja-link',
        href: '#' + id,
        onClick: event => {
          const target = document.getElementById(id);
          if (!target) return;
          event.preventDefault();
          if (target instanceof HTMLDetailsElement) target.open = true;
          target.focus({preventScroll: true});
          target.scrollIntoView({block: 'start'});
        },
      }, link + ' ↓'),
    );
  }));
}

function metricTable(headers, rows, label) {
  return el('div', {className: 'ja-scroll ja-atlas3-table', tabIndex: 0, 'aria-label': label},
    el('table', {className: 'ja-table', 'aria-label': label},
      el('thead', null, el('tr', null, ...headers.map(header =>
        el('th', {scope: 'col'}, header)))),
      el('tbody', null, ...rows.map(([header, ...values]) =>
        el('tr', null, el('th', {scope: 'row'}, header), ...values.map(value => el('td', null, value))))),
    ),
  );
}

function jpm(value) {
  if (value == null) return '—';
  return new Intl.NumberFormat('en-US', {maximumSignificantDigits: 4}).format(value);
}

function rareEvidence(row, groups, openComparison) {
  const lead = row?.rare_gid == null ? null : groups.find(g => g.gid === row.rare_gid);
  if (!lead) return null;
  return el('div', {className: 'ja-rare-evidence'},
    el('strong', null, 'Rare and specific · ' + jpm(row.rare_score) + ' / 100'),
    el('p', null, lead.study + ' · ' + lead.label + ' · ' +
      fmt(lead.detected) + ' of ' + fmt(lead.eligible) + ' eligible units detected.',
      lead.other_label ? ' The comparison group ' + lead.other_label + ' had ' +
        fmt(lead.other_detected) + ' of ' + fmt(lead.other_eligible) + ' detected.' : '',
      lead.other_label && openComparison ? el('button', {type: 'button', className: 'ja-link',
        onClick: () => openComparison(String(lead.contrast_cid))}, ' View comparison') : null),
    row.rare_assay ? el('p', null, 'Specialized assay · ' + row.rare_assay +
      '. The score uses 35% of the usual group weight. ' + (lead.assay_evidence || '')) : null,
    el('p', {className: 'ja-muted'}, 'Base score ' + jpm(row.rare_base) + ' · position ' +
      fmt(row.rare_study_rank) + ' among ' + (row.known ? 'known' : 'novel') +
      ' signals led by this study. Later positions receive a gradual discount to keep discovery diverse. This score is exploratory.'),
  );
}

function abundanceEvidence(groups = [], changes = [], breadth, openComparison, summary) {
  if (!groups.length && !changes.length && !breadth) return null;
  return el('details', {className: 'ja-hl-details ja-atlas3-details', id: 'ja-abundance-evidence', tabIndex: -1},
    el('summary', null, 'Normalized junction abundance'),
    el('p', {className: 'ja-muted'}, 'JPM is supporting reads per million total junction reads from the same analysis unit. Eligible units have at least 100,000 total junction reads, including units with zero focal reads.'),
    rareEvidence(summary, groups, openComparison),
    breadth ? abundanceBreadth(breadth) : null,
    groups.length ? el('p', {className: 'ja-muted'}, 'Each collection shows its highest-ranked group with a detection of at least four pooled focal reads.') : null,
    groups.length ? metricTable(
      ['Group', 'Study and field', 'Unit', 'Detected at ≥4 reads', 'Mean JPM', 'Median JPM', 'Supporting reads'],
      groups.map(r => [
        r.label,
        [r.study, r.field].filter(Boolean).join(' · '),
        r.unit,
        `${fmt(r.detected)} / ${fmt(r.eligible)} (${pct(r.detected, r.eligible)})`,
        jpm(r.mean_jpm),
        jpm(r.median_jpm),
        fmt(r.reads),
      ]),
      'Normalized abundance by group',
    ) : null,
    changes.length ? el('h4', null, 'Within-study abundance contrasts') : null,
    changes.length ? el('p', {className: 'ja-muted'}, 'Each field category shows its highest-ranked contrast with at least two eligible units per arm and at least two detections in the higher arm. Estimates use descriptive marginal means, including for paired study designs.') : null,
    changes.length ? metricTable(
      ['Comparison', 'Study and field', 'Unit', 'Arm A mean JPM', 'Arm B mean JPM', 'Units A / B'],
      changes.map(r => [
        comparisonLink(r, openComparison),
        [r.study, r.field].filter(Boolean).join(' · '),
        r.unit,
        jpm(r.jpm_a),
        jpm(r.jpm_b),
        `${fmt(r.n_a)} / ${fmt(r.n_b)}`,
      ]),
      'Normalized abundance contrasts',
    ) : null,
  );
}

function abundanceBreadth(row) {
  const run = row.run || '';
  const runLink = /^[SED]RR\d+$/.test(run)
    ? el('a', {className: 'ja-link', href: `https://www.ncbi.nlm.nih.gov/sra/${run}`, target: '_blank', rel: 'noopener noreferrer'}, run + ' ↗')
    : run;
  const metrics = [
    ['Supporting records', fmt(row.eligible_runs)],
    ['Records at ≥10 JPM', fmt(row.strong_runs)],
    ['Studies at ≥10 JPM', fmt(row.strong_studies)],
    ['Groups at ≥10 JPM', fmt(row.strong_groups)],
    ['Peak record JPM', jpm(row.peak_jpm)],
  ];
  return el('section', {className: 'ja-atlas3-breadth'},
    el('h4', null, 'Abundance and breadth'),
    el('dl', {className: 'ja-atlas3-metrics'}, ...metrics.map(([label, value]) =>
      el('div', null, el('dt', null, label), el('dd', null, value)))),
    run ? el('p', null, 'Peak record ', runLink, [row.study, row.dataset].filter(Boolean).map(value => ' · ' + value)) : null,
    el('p', {className: 'ja-muted'}, 'Supporting records have at least four focal reads and 100,000 total junction reads. A pooled unit can qualify even when no individual record does. Group counts include overlapping registry groups with at least two detected units and mean abundance of at least 10 JPM.'),
  );
}

function comparisonLink(row, openComparison) {
  const cid = row.cid == null ? '' : String(row.cid);
  const label = [row.arm_a, row.arm_b].filter(Boolean).join(' vs ') || cid || '—';
  return cid && openComparison
    ? el('button', {type: 'button', className: 'ja-link', onClick: () => openComparison(cid)}, label)
    : label;
}

function direction(delta) {
  if (delta == null) return 'missing';
  if (delta >= 0.05) return 'positive';
  if (delta <= -0.05) return 'negative';
  return 'neutral';
}

const DIRECTION = {
  positive: 'A higher',
  negative: 'B higher',
  neutral: 'Small or null',
  missing: 'Insufficient coverage',
  uncertain: 'Uncertain design',
  weak: 'Limited read support',
};

const REVIEW_LABELS = {
  exact: 'Matched comparison question',
  related: 'Related design',
  uncertain: 'Uncertain design · excluded from ranking',
  excluded: 'Excluded from ranking',
};

function studyDesign(row) {
  const source = safeUrl(row.provenance);
  return el('div', {className: 'ja-atlas3-study-design'},
    REVIEW_LABELS[row.review] ? el('strong', null, REVIEW_LABELS[row.review]) : null,
    row.context ? el('small', null, row.context) : null,
    typeof row.details === 'string' ? el('small', null, row.details) : null,
    source ? el('a', {className: 'ja-link', href: source, target: '_blank', rel: 'noopener noreferrer'}, 'Source ↗') : null,
  );
}

function familyForest(effects) {
  const values = effects.flatMap(r => [r.delta, r.ci_low, r.ci_high]).filter(Number.isFinite);
  const max = Math.max(0.05, Math.ceil(Math.max(...values.map(Math.abs)) * 20) / 20);
  const position = value => (50 + 50 * value / max) + '%';
  return el('div', {className: 'ja-family-forest', 'aria-hidden': 'true'},
    el('div', {className: 'ja-family-axis'},
      el('span', null, 'Study'),
      el('div', {className: 'ja-family-axis-labels'},
        el('span', null, fmtDelta(-max)), el('span', null, '0'), el('span', null, fmtDelta(max))),
      el('span', null, 'Usage change'),
    ),
    ...effects.map(row => {
      const state = direction(row.delta);
      const interval = Number.isFinite(row.ci_low) && Number.isFinite(row.ci_high);
      return el('div', {className: 'ja-family-estimate', dataset: {direction: state}},
        el('span', {className: 'ja-mono'}, row.study || row.cid, row.review === 'uncertain'
          ? el('small', {className: 'ja-family-review'}, 'Uncertain') : null),
        el('div', {className: 'ja-family-track'},
          interval ? el('span', {className: 'ja-family-interval',
            style: {left: position(row.ci_low), right: position(-row.ci_high)}}) : null,
          state !== 'missing' ? el('span', {className: 'ja-family-point', style: {left: position(row.delta)}}) : null,
        ),
        el('span', null, state === 'missing' ? DIRECTION.missing : fmtDelta(row.delta)),
      );
    }),
  );
}

function cohortCounts(row) {
  const details = row.details || {};
  const depthA = row.depth_a ?? details.depth_a;
  const depthB = row.depth_b ?? details.depth_b;
  const readsA = row.reads_a ?? details.reads_a;
  const readsB = row.reads_b ?? details.reads_b;
  const counts = el('div', {className: 'ja-atlas3-counts'}, `${fmt(row.n_a)} / ${fmt(row.n_b)} ${row.unit || 'units'}`);
  for (const [label, a, b] of [
    ['Eligible', details.eligible_a, details.eligible_b],
    ['Units with zero focal reads', row.zero_a ?? details.zero_a, row.zero_b ?? details.zero_b],
    ['Focal reads', readsA, readsB],
    ['Competing reads', depthA != null && readsA != null ? depthA - readsA : null,
      depthB != null && readsB != null ? depthB - readsB : null],
    ['Total site depth', depthA, depthB],
  ]) {
    if (a != null || b != null) counts.append(el('small', {className: 'ja-muted'}, `${label} ${fmt(a)} / ${fmt(b)}`));
  }
  return counts;
}

function replicationEvidence(families = [], openComparison) {
  if (!families.length) return null;
  return el('details', {className: 'ja-hl-details ja-atlas3-details', id: 'ja-family-evidence', tabIndex: -1},
    el('summary', null, 'Cross-study replication'),
    el('p', {className: 'ja-muted'}, 'Usage is averaged across units covered at the splice site. Effects are arm A minus arm B. Directional counts require a change of at least 5 percentage points and ≥2 units each with ≥4 focal reads and ≥2 units each with ≥4 competing reads across the arms. Uncertain designs are shown separately. Two units per arm can suffice, so treat these estimates as descriptive. Intervals, where available, are unadjusted 95% paired t intervals for HCC donors.'),
    ...families.map(family => el('section', {className: 'ja-family-card'},
      el('h4', null, [family.label || family.family, family.site && fmtSiteShort(family.site)].filter(Boolean).join(' · ')),
      family.review ? el('p', {className: 'ja-muted'}, REVIEW_LABELS[family.review] || family.review) : null,
      el('ul', {className: 'ja-family-tally', 'aria-label': 'Eligible study outcomes'},
        ...Object.entries(DIRECTION).filter(([status]) => family[status] != null).map(([status, label]) =>
          el('li', {dataset: {direction: status}}, el('strong', null, fmt(family[status])), ' ', label)),
      ),
      familyForest(family.effects || []),
      metricTable(
        ['Study', 'Registered contrast', 'Design and source', 'Units and reads A / B', 'Usage A / B', 'Δ usage', 'Interval', 'Outcome'],
        (family.effects || []).map(row => [
          row.study || row.cid,
          comparisonLink(row, openComparison),
          studyDesign(row),
          cohortCounts(row),
          `${fmtUsage(row.usage_a)} / ${fmtUsage(row.usage_b)}`,
          fmtDelta(row.delta),
          row.ci_low != null && row.ci_high != null ? `${fmtDelta(row.ci_low)} to ${fmtDelta(row.ci_high)}` : '—',
          DIRECTION[row.outcome || direction(row.delta)],
        ]),
        `Study estimates for ${family.label || family.family}`,
      ),
    )),
  );
}

function proteinAlignment(prediction) {
  const {
    alignment_reference: reference, alignment_match: matches, alignment_predicted: predicted,
    ref_aa_start: refStart, alt_aa_start: altStart,
  } = prediction;
  if (reference == null || predicted == null) return null;
  return el('div', {className: 'ja-scroll ja-aa-alignment', tabIndex: 0, 'aria-label': 'Amino acid alignment'},
    el('code', null,
      el('span', {className: 'ja-aa-label'}, 'Reference ' + fmt(refStart)), el('span', null, reference),
      el('span', {className: 'ja-aa-label', 'aria-hidden': 'true'}), el('span', {className: 'ja-aa-match', 'aria-hidden': 'true'}, matches || ''),
      el('span', {className: 'ja-aa-label'}, 'Predicted ' + fmt(altStart)), el('span', null, predicted),
    ),
  );
}

const PATH_LABELS = {
  flair: 'Predicted from a collapsed GTEx FLAIR transcript model',
  single_junction: 'Conditional prediction using the junction in a reference transcript',
};

const STOP_LABELS = {
  reference_stop: 'Stop at the reference stop codon',
  premature_stop: 'Predicted premature stop',
  alternative_stop: 'Predicted alternative stop',
  no_stop_observed: 'Stop unresolved in the available transcript sequence',
};

function proteinEvidence(protein = [], functional = {}) {
  const summary = protein[0];
  const predictions = summary?.predictions || [];
  const peptides = functional.peptides || [];
  return el('details', {className: 'ja-hl-details ja-atlas3-details', id: 'ja-protein-evidence', tabIndex: -1},
    el('summary', null, 'Protein consequence and transcript paths'),
    predictions.length
      ? el('p', {className: 'ja-muted'}, summary.protein_label,
        summary.prediction_count > predictions.length ? ` · Showing ${fmt(predictions.length)} of ${fmt(summary.prediction_count)} path comparisons` : null)
      : el('p', {className: 'ja-muted'}, 'Protein consequence unresolved. ',
        summary?.unresolved_reason || 'A comparable coding transcript path is unavailable for this junction.'),
    ...predictions.map(p => {
      const referenceUrl = p.transcript_id && safeUrl(`https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=${encodeURIComponent(p.transcript_id)}`);
      const ids = [p.transcript_name && p.transcript_name !== p.transcript_id ? p.transcript_id : null, p.protein_id].filter(Boolean);
      return el('section', {className: 'ja-protein-model'},
        el('h4', null,
          referenceUrl ? el('a', {className: 'ja-link', href: referenceUrl, target: '_blank', rel: 'noopener noreferrer'},
            p.transcript_name || p.transcript_id) : (p.transcript_name || 'Reference transcript'),
          ids.length ? el('small', {className: 'ja-mono ja-muted'}, ids.join(' · ')) : null,
        ),
        el('p', {className: 'ja-muted'}, PATH_LABELS[p.path_source] || 'Predicted transcript path'),
        proteinAlignment(p),
        p.alignment_partial ? el('p', {className: 'ja-muted'}, 'The alignment displays the amino acids near the splice.') : null,
        el('dl', {className: 'ja-atlas3-metrics'},
          p.frame_status ? el('div', null, el('dt', null, 'Frame at focal splice'), el('dd', null, p.frame_status)) : null,
          p.terminal_frame_status ? el('div', null, el('dt', null, 'Frame at reference stop site'),
            el('dd', null, p.terminal_frame_status)) : null,
          STOP_LABELS[p.stop_status] ? el('div', null, el('dt', null, 'Stop outcome'),
            el('dd', null, STOP_LABELS[p.stop_status])) : null,
          p.ref_protein_length != null && p.predicted_protein_length != null
            ? el('div', null, el('dt', null, 'Reference / predicted length'), el('dd', null, `${fmt(p.ref_protein_length)} / ${fmt(p.predicted_protein_length)} aa`)) : null,
          p.coding_delta_nt != null ? el('div', null, el('dt', null, 'Coding sequence change'),
            el('dd', null, `${p.coding_delta_nt > 0 ? '+' : ''}${fmt(p.coding_delta_nt)} nt`)) : null,
          p.stop_aa_position != null ? el('div', null, el('dt', null, 'Predicted stop position'),
            el('dd', null, `${fmt(p.stop_aa_position)} aa`)) : null,
          p.downstream_junction_distance_nt > 0 ? el('div', null, el('dt', null, 'Stop to final downstream junction'),
            el('dd', null, `${fmt(p.downstream_junction_distance_nt)} nt`)) : null,
        ),
        p.model_ids?.length ? el('p', {className: 'ja-muted'}, 'Transcript models ', el('code', null, p.model_ids.join(', '))) : null,
      );
    }),
    functional.long_read_model_count > 0 ? el('p', {className: 'ja-muted'},
      `${fmt(functional.long_read_model_count)} collapsed long-read models contain the exact stranded junction.`) : null,
    peptides.length ? el('div', {className: 'ja-protein-peptides'},
      el('strong', null, 'Exact junction-spanning peptides'),
      el('ul', null, ...peptides.map(p => el('li', null, el('code', null, p.sequence), ` · ${p.accession} · ${fmt(p.samples)} samples`))),
    ) : null,
  );
}

export function atlas3Evidence(data, openComparison) {
  if (data.analysis !== 'atlas3') return null;
  return [
    replicationEvidence(data.families, openComparison),
    abundanceEvidence(data.abundance, data.abundance_changes, data.abundance_breadth, openComparison, data.rows?.[0]),
    proteinEvidence(data.protein, data.functional?.[0]),
  ];
}
