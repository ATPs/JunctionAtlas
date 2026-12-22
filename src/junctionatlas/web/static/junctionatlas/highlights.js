// Precomputed human evidence views: overview strip, locus highlights, evidence profile,
// genome-wide discovery, and comparison registry + comparison results browser.
import {
  debounce,
  el,
  fmt,
  fmtSpan,
  pos,
  renderFailure,
  renderPager,
  sortableHead,
  sortLocal,
} from './dom.js';
import {
  BADGES,
  BADGE_META,
  ATLAS2_BADGES,
  HEADLINE_BADGES,
  MIN_GROUP,
  ATLAS2_ORDERS,
  ATLAS3_ORDERS,
  ATLAS3_RANKINGS,
  ORDERS,
  TIERS,
  TIER_LABELS,
  badgeLabel,
  badgeList,
  fetchClasses,
  fetchHighlights,
  fmtArmSizes,
  fmtDelta,
  fmtDeltaShort,
  fmtPval,
  fmtScore,
  fmtSiteClass,
  fmtSiteShort,
  fmtUsage,
  highlightsTsvUrl,
  hlKey,
  isHighlighted,
  hlMotifBadge,
  parseBadges,
} from './highlights-api.js';
import {starButton} from './shortlist.js';
import {abundanceEvidence, proteinEvidence, replicationEvidence} from './atlas3-evidence.js';
import {
  comparisonForestPlot,
  competingSpliceGraph,
  groupBoxPlot,
  supportLadder,
  usageHeatmap,
  volcanoPlot,
} from './highlights-charts.js';

const TABLE_PAGE_SIZE = 50;
const LOCUS_PREVIEW_LIMIT = 250;
const IMPORTANCE_PARTS = [
  ['Support', 'support_score', 20], ['Usage', 'usage_score', 20], ['Effect', 'effect_score', 25],
  ['Structure', 'structure_score', 15], ['Replication', 'replication_score', 20],
];

const ATLAS2_STATISTICS = 'Adjusted P values use Benjamini–Hochberg within each comparison. These are model-based screens. Small or highly skewed groups can give unreliable P values. Exploratory differences start at 5 percentage points.';

function hasTiers(data) {
  return ['atlas2', 'atlas3'].includes(data?.analysis);
}

function rankingOrders(data, comparisons = false) {
  if (data?.analysis === 'atlas3' && !comparisons) return ATLAS3_ORDERS;
  return hasTiers(data) ? ATLAS2_ORDERS : ORDERS;
}

const ATLAS3_ORDER_NOTES = {
  rare: 'Ranks concentrated detection among fewer supporting studies using detections at ≥4 reads, repeated units and contrast strength.',
  replicated: 'Ranks usage changes of at least 5 percentage points in the same direction across two or more studies with covered arms and repeated focal and competing reads. Scores above 50 indicate matched questions. Related contexts score up to 50 and remain exploratory. Small cohorts, disagreement and missing coverage reduce the score.',
};

function rankingNote(data, order) {
  if (data?.analysis === 'atlas3' && order === 'rare' && data.rows?.some(r => 'rare_study' in r)) {
    return el('p', {className: 'ja-muted'}, 'Rare score balances concentration of detection at ≥4 reads, within-comparison signal, rarity, structural support and independent corroboration. Specialized assays and studies producing many extreme signals receive less weight. Inspect the leading study, protocol and detected units to assess the context.');
  }
  const note = data?.analysis === 'atlas3' && ATLAS3_ORDER_NOTES[order];
  return note ? el('p', {className: 'ja-muted'}, note) : null;
}

function tierSelect(data, tier, change) {
  if (!hasTiers(data)) return null;
  return el('label', null, 'Evidence tier', el('select', {'aria-label': 'Evidence tier', onChange: e => change(e.target.value)},
    el('option', {value: ''}, 'All tiers'),
    ...TIERS.map(label => el('option', {value: label, selected: label === tier}, TIER_LABELS[label])),
  ));
}

// Text filters match the labels on screen as well as the stored names.
function badgeText(row) {
  const names = parseBadges(row.badges);
  return [...names, ...names.map(badgeLabel)].join(' ');
}

// Most readers need only the order and the text filter. The rest stays one click away.
function moreFilters(memory, active, ...children) {
  return el('details', {
    className: 'ja-more-filters', open: memory.open || active > 0,
    onToggle: event => { memory.open = event.target.open; },
  },
    el('summary', null, active ? `More filters (${active} active)` : 'More filters'),
    ...children,
  );
}

function rowLimit(value, change) {
  return el('label', null, 'Max rows', el('select', {onChange: e => change(Number(e.target.value))},
    ...[50, 100, 250].map(n => el('option', {value: String(n), selected: n === value}, String(n)))));
}

function exportLinks(api, params, kind) {
  return (kind === 'split' ? ['known', 'novel'] : [kind]).map(value => el('a', {
    className: 'ja-pill-link', href: highlightsTsvUrl(api, {...params, kind: value}),
    title: 'Includes every returned row before the local filters',
  }, kind === 'split' ? `Export ${value} TSV` : 'Export returned rows TSV'));
}

function screenTier(row) {
  if (row.tier !== 'Adjusted') return TIER_LABELS[row.tier] || row.tier;
  const n = Math.min(row.n_a, row.n_b);
  return n < 30 ? 'Tested · small group (n=' + n + ')' : TIER_LABELS.Adjusted;
}

function importanceBreakdown(row) {
  if (!row?.tier || row.rank_score == null) return null;
  return el('div', {className: 'ja-hl-score-card'},
    el('div', {className: 'ja-hl-score-summary'},
      el('strong', null, `${fmtScore(row.rank_score)} / 100`),
      el('span', null, 'Importance score'),
      el('span', {className: 'ja-badge ja-badge-subtle'}, screenTier(row)),
    ),
    el('div', null,
      el('div', {className: 'ja-hl-score-track', role: 'img', 'aria-label': `Importance ${fmtScore(row.rank_score)} out of 100`},
        ...IMPORTANCE_PARTS.map(([label, field], index) => el('span', {
          className: `ja-hl-score-part part-${index + 1}`,
          style: {width: `${row[field] ?? 0}%`}, title: `${label} ${fmtScore(row[field])} points`,
        })),
      ),
      el('dl', {className: 'ja-hl-score-parts'}, ...IMPORTANCE_PARTS.map(([label, field, max], index) =>
        el('div', {className: `ja-hl-score-part-label part-${index + 1}`}, el('dt', null, label), el('dd', null, `${fmtScore(row[field])} / ${max}`)),
      )),
      el('small', {className: 'ja-muted'}, 'Discovery priority out of 100. A high rank can reflect read support alone. Check group sizes, competing reads and effect uncertainty.'),
    ),
  );
}

function updateLocalResults(container, next, countText, splitText) {
  const current = container.querySelector('.ja-hl-local-results');
  if (!current) return false;
  current.replaceWith(next);
  container.querySelector('[data-result-count]').textContent = countText;
  const split = container.querySelector('[data-split-count]');
  if (split) split.textContent = splitText;
  return true;
}

function withPreservedFocus(root, fn) {
  const active = document.activeElement;
  const focusKey = active && root.contains(active) ? active.dataset?.focusKey : null;
  const selStart = focusKey && typeof active.selectionStart === 'number' ? active.selectionStart : null;
  const selEnd = focusKey && typeof active.selectionEnd === 'number' ? active.selectionEnd : null;
  fn();
  if (focusKey) {
    const next = root.querySelector(`[data-focus-key="${focusKey}"]`);
    if (next) {
      next.focus({preventScroll: true});
      if (selStart != null && typeof next.setSelectionRange === 'function') {
        try {
          next.setSelectionRange(selStart, selEnd ?? selStart);
        } catch {
          // Ignore inputs that do not support selection ranges.
        }
      }
    }
  }
}

function provenancePill(meta, extraText = '') {
  const parts = ['All human samples'];
  if (meta?.reference) parts.push(meta.reference);
  if (extraText) parts.push(extraText);
  return el(
    'span',
    {
      className: 'ja-hl-scope-pill',
      title: `Precomputed across all indexed human compilations, independent of the active cohort and sample filters.${meta?.analysis ? ` Evidence model ${meta.analysis}.` : ''}`,
    },
    parts.join(' · '),
  );
}

function deltaBadge(delta) {
  if (delta == null || !Number.isFinite(Number(delta))) return el('span', {className: 'ja-muted'}, '—');
  const n = Number(delta);
  const cls = Math.abs(n) < 0.01 ? 'ja-hl-delta-flat' : n > 0 ? 'ja-hl-delta-pos' : 'ja-hl-delta-neg';
  return el('span', {className: `ja-hl-delta ja-mono ${cls}`}, fmtDelta(n));
}

function contrastCell(row, onOpenComparison) {
  if (!row.arm_a && !row.arm_b && !row.cid) return el('td', {className: 'ja-muted ja-left'}, '—');
  const label = row.arm_a && row.arm_b ? `${row.arm_a} vs ${row.arm_b}` : row.cid;
  const sub = [row.study || (row.arm_a ? row.cid : null), fmtSiteShort(row.site), fmtArmSizes(row)].filter(Boolean).join(' · ');
  return el(
    'td',
    {className: 'ja-left ja-hl-contrast-cell'},
    row.cid && onOpenComparison
      ? el('button', {
          type: 'button',
          className: 'ja-link ja-hl-contrast-btn',
          title: `Open comparison ${row.cid}`,
          onClick: e => {
            e.stopPropagation();
            onOpenComparison(row.cid);
          },
        }, label)
      : el('span', null, label),
    sub ? el('small', {className: 'ja-muted'}, sub) : null,
  );
}

function badgeCounts(rows) {
  const map = new Map();
  for (const r of rows || []) {
    for (const b of parseBadges(r.badges)) {
      map.set(b, (map.get(b) || 0) + 1);
    }
  }
  return map;
}

function renderBadgeFilterBar(activeBadge, countsMap, onSelect, badges = BADGES) {
  const chips = [
    el('button', {
      type: 'button',
      className: 'ja-hl-filter-chip',
      'aria-pressed': String(!activeBadge),
      onClick: () => onSelect(''),
    }, 'All badges'),
    ...badges.map(name => {
      const n = countsMap ? countsMap.get(name) || 0 : null;
      const meta = BADGE_META[name] || {tone: 'neutral', desc: name};
      return el(
        'button',
        {
          type: 'button',
          className: 'ja-hl-filter-chip',
          'aria-pressed': String(activeBadge === name),
          title: meta.desc,
          onClick: () => onSelect(activeBadge === name ? '' : name),
        },
        badgeLabel(name),
        n != null && n > 0 ? el('span', {className: 'ja-hl-chip-count'}, fmt(n)) : null,
      );
    }),
  ];
  return el('div', {className: 'ja-hl-chip-row', role: 'group', 'aria-label': 'Filter by evidence badge'}, ...chips);
}

// Reusable sortable, paginated summary table tailored to Known, Novel, or Comparison rows.
function createSummaryTable({
  rows,
  mode = 'known',
  showSymbol = false,
  selectedKey = null,
  onInspectJunction = null,
  onOpenGene = null,
  onOpenComparison = null,
  comparison = null,
  order = '',
  tableState = {},
}) {
  let {sort = '', page = 1} = tableState;
  const container = el('div', {className: 'ja-hl-table-wrap'});
  const showImportance = rows.some(r => r.tier);
  const scoreField = {rare: 'rare_score', replicated: 'repeat_score'}[order];
  const showFinding = mode === 'novel' && rows.some(r => r.finding);
  const showRareContext = order === 'rare' && rows.some(r => 'rare_study' in r);

  const getters = {
    position: r => `${r.chrom}:${String(r.lo).padStart(12, '0')}:${String(r.hi).padStart(12, '0')}`,
    symbol: r => (r.symbol || '').toLowerCase(),
    rank: r => r.rank_score,
    delta: r => (r.delta == null ? null : Math.abs(r.delta)),
    signed_delta: r => r.delta,
    adjusted: r => r.adjusted,
    usage_a: r => r.usage_a,
    usage_b: r => r.usage_b,
    peak: r => r.peak_usage,
    n4: r => r.n4,
    reads: r => r.reads,
    samples: r => r.samples,
    studies: r => r.studies,
    replicated: r => r.replicated_studies,
    competitors: r => r.competitors,
    mode_score: r => r[scoreField],
  };

  function columnsForMode() {
    const lead = [
      ...(showSymbol ? [{label: 'Locus', sort: 'symbol', first: 'asc', align: 'left'}] : []),
      {label: 'Intron', sort: 'position', first: 'asc', align: 'left'},
      ...(showImportance ? [{label: 'Importance', sort: 'rank', title: 'Composite score out of 100 and evidence tier'}] : []),
      ...(scoreField ? [{label: ATLAS3_RANKINGS[order], sort: 'mode_score'}] : []),
      ...(showRareContext ? [{label: 'Leading study / assay', align: 'left', title: 'Group with concentrated qualifying detection'}] : []),
    ];
    if (mode === 'comparison') {
      return [
        ...lead,
        {label: 'Class', align: 'left'},
        {label: 'Badges', align: 'left'},
        {label: 'Site', align: 'left'},
        {label: comparison?.arm_a || 'Arm A', sort: 'usage_a'},
        {label: comparison?.arm_b || 'Arm B', sort: 'usage_b'},
        {label: 'Δ usage', sort: 'delta', title: 'Arm A minus Arm B (percentage points)'},
        {label: 'Adjusted P', sort: 'adjusted', first: 'asc'},
        {label: 'Global ≥4r', sort: 'n4'},
      ];
    }
    if (mode === 'novel') {
      return [
        ...lead,
        ...(showFinding ? [{label: 'Finding', align: 'left'}] : []),
        {label: 'Splice sites', align: 'left'},
        {label: 'Motif', align: 'left'},
        {label: 'Badges', align: 'left'},
        {label: 'Recurrence', sort: 'replicated', title: 'Replicated studies (≥2 samples) / total studies · samples'},
        {label: 'Records ≥4r', sort: 'n4'},
        {label: 'Peak usage', sort: 'peak', align: 'left'},
        {label: 'Top Δ usage', sort: 'delta'},
        {label: 'Comp.', sort: 'competitors', title: 'Competing junctions sharing a splice site'},
      ];
    }
    // Known junctions
    return [
      ...lead,
      {label: 'Badges', align: 'left'},
      {label: 'Strongest contrast', align: 'left'},
      {label: 'Δ usage', sort: 'delta'},
      {label: 'Adjusted P', sort: 'adjusted', first: 'asc'},
      {label: 'Peak context', sort: 'peak', align: 'left'},
      {label: 'Global ≥4r', sort: 'n4'},
      {label: 'Comp.', sort: 'competitors', title: 'Competing junctions sharing a splice site'},
    ];
  }

  function render() {
    if (!rows.length) {
      container.replaceChildren(el('div', {className: 'ja-empty-card'}, 'No matching junctions in this category.'));
      return;
    }
    const ordered = sort ? sortLocal(rows, sort, getters) : rows;
    const total = ordered.length;
    page = tableState.page = Math.min(page, Math.ceil(total / TABLE_PAGE_SIZE));
    const visible = ordered.slice((page - 1) * TABLE_PAGE_SIZE, page * TABLE_PAGE_SIZE);
    const cols = columnsForMode();

    const tbody = el('tbody');
    for (const r of visible) {
      const key = hlKey(r);
      const locusCell = showSymbol
        ? el('td', {className: 'ja-left'},
            r.symbol && onOpenGene
              ? el('button', {
                  type: 'button',
                  className: 'ja-link ja-hl-gene-btn',
                  title: `Open ${r.symbol} locus`,
                  onClick: e => {
                    e.stopPropagation();
                    onOpenGene(r.symbol, key);
                  },
                }, r.symbol)
              : el('span', {className: r.symbol ? 'ja-hl-gene-txt' : 'ja-muted'}, r.symbol || 'Intergenic'),
            el('small', {className: 'ja-muted ja-mono ja-hl-block-sub'}, r.chrom),
          )
        : null;

      const intronCell = el('td', {className: 'ja-left'},
        el('button', {
          type: 'button',
          className: 'ja-link ja-mono',
          title: `Inspect evidence for ${key}`,
          onClick: e => {
            e.stopPropagation();
            if (onInspectJunction) onInspectJunction(r);
          },
        }, pos(r)),
        el('small', {className: 'ja-muted ja-hl-block-sub'}, fmtSpan(r.lo, r.hi)),
        starButton(key),
      );

      let restCells;
      if (mode === 'comparison') {
        const ci = r.ci_low != null && r.ci_high != null
          ? `${fmtDeltaShort(r.ci_low)} to ${fmtDeltaShort(r.ci_high)}`
          : null;
        restCells = [
          el('td', {className: 'ja-left'},
            el('span', {className: `ja-badge ${r.known ? 'ja-badge-ref' : 'ja-badge-novel'}`}, r.known ? 'Known' : 'Novel'),
            !r.known && r.site_class ? el('small', {className: 'ja-muted ja-hl-block-sub'}, fmtSiteClass(r)) : null,
          ),
          el('td', {className: 'ja-left'}, badgeList(r.badges, {max: 3, compact: true})),
          el('td', {className: 'ja-left'}, el('span', {className: 'ja-badge ja-badge-subtle'}, fmtSiteShort(r.site))),
          el('td', null,
            el('strong', null, fmtUsage(r.usage_a)),
            r.n_a != null ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `n=${fmt(r.n_a)}`) : null,
          ),
          el('td', null,
            el('strong', null, fmtUsage(r.usage_b)),
            r.n_b != null ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `n=${fmt(r.n_b)}`) : null,
          ),
          el('td', null,
            deltaBadge(r.delta),
            ci ? el('small', {className: 'ja-muted ja-hl-block-sub ja-mono'}, ci) : null,
          ),
          el('td', {className: 'ja-mono'},
            el('strong', null, fmtPval(r.adjusted)),
            r.p != null ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `p=${fmtPval(r.p)}`) : null,
          ),
          el('td', null,
            el('strong', null, fmt(r.n4)),
            r.studies != null ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `${fmt(r.studies)} studies`) : null,
          ),
        ];
      } else if (mode === 'novel') {
        restCells = [
          ...(showFinding ? [el('td', {className: 'ja-left ja-atlas3-row-finding'},
            r.finding && onInspectJunction
              ? el('button', {type: 'button', className: 'ja-link', onClick: e => { e.stopPropagation(); onInspectJunction(r); }}, r.finding)
              : r.finding || '—',
          )] : []),
          el('td', {className: 'ja-left'}, el('span', {className: 'ja-badge ja-badge-novel'}, fmtSiteClass(r))),
          el('td', {className: 'ja-left'}, hlMotifBadge(r.motif, r.strand)),
          el('td', {className: 'ja-left'}, badgeList(r.badges, {max: 3, compact: true})),
          el('td', null,
            el('strong', null, `${fmt(r.replicated_studies)} / ${fmt(r.studies)}`),
            el('small', {className: 'ja-muted ja-hl-block-sub'}, `${fmt(r.samples)} samples · ${fmt(r.donors)} donors`),
          ),
          el('td', null,
            el('strong', null, fmt(r.n4)),
            el('small', {className: 'ja-muted ja-hl-block-sub'}, `${fmt(r.reads)} reads`),
          ),
          el('td', {className: 'ja-left ja-hl-peak-cell'},
            r.peak_label
              ? [el('strong', null, fmtUsage(r.peak_usage)), el('small', {className: 'ja-muted ja-hl-block-sub'}, r.peak_label)]
              : el('span', {className: 'ja-muted'}, '—'),
          ),
          el('td', null,
            deltaBadge(r.delta),
            r.delta != null && r.arm_a && r.arm_b
              ? el('small', {className: 'ja-muted ja-hl-block-sub'}, [`${r.arm_a} − ${r.arm_b}`, fmtSiteShort(r.site), fmtArmSizes(r)].filter(Boolean).join(' · ')) : null,
            r.adjusted != null ? el('small', {className: 'ja-muted ja-hl-block-sub ja-mono'}, `adj. P ${fmtPval(r.adjusted)}`) : null,
          ),
          el('td', {className: 'ja-muted'}, fmt(r.competitors)),
        ];
      } else {
        restCells = [
          el('td', {className: 'ja-left'}, badgeList(r.badges, {max: 3, compact: true})),
          contrastCell(r, onOpenComparison),
          el('td', null, deltaBadge(r.delta)),
          el('td', {className: 'ja-mono'}, fmtPval(r.adjusted)),
          el('td', {className: 'ja-left ja-hl-peak-cell'},
            r.peak_label
              ? [el('strong', null, fmtUsage(r.peak_usage)), el('small', {className: 'ja-muted ja-hl-block-sub'}, r.peak_label)]
              : el('span', {className: 'ja-muted'}, '—'),
          ),
          el('td', null,
            el('strong', null, fmt(r.n4)),
            el('small', {className: 'ja-muted ja-hl-block-sub'}, `${fmt(r.studies)} studies`),
          ),
          el('td', {className: 'ja-muted'}, fmt(r.competitors)),
        ];
      }

      tbody.append(
        el(
          'tr',
          {
            className: key === selectedKey ? 'ja-active' : '',
            dataset: {k: key},
            onClick: () => { if (onInspectJunction) onInspectJunction(r); },
          },
          locusCell,
          intronCell,
          showImportance ? el('td', null,
            el('strong', {className: 'ja-mono'}, fmtScore(r.rank_score)),
            r.tier ? el('small', {className: 'ja-muted ja-hl-block-sub'}, screenTier(r)) : null,
          ) : null,
          scoreField ? el('td', {className: 'ja-mono'}, fmtScore(r[scoreField])) : null,
          showRareContext ? el('td', {className: 'ja-left'},
            el('strong', null, r.rare_study || '—'),
            r.rare_group ? el('small', {className: 'ja-muted ja-hl-block-sub'}, r.rare_group) : null,
            r.rare_study ? el('small', {className: 'ja-muted ja-hl-block-sub'}, r.rare_assay || 'Assay unspecified') : null,
            r.rare_units != null ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `${fmt(r.rare_units)} detected units · ${fmtUsage(r.rare_detection)}`) : null,
          ) : null,
          ...restCells,
        ),
      );
    }

    const pager = el('div');
    renderPager(pager, total, page, TABLE_PAGE_SIZE, n => {
      page = tableState.page = n;
      render();
    });

    container.replaceChildren(
      el('div', {className: 'ja-scroll'},
        el('table', {className: 'ja-table ja-hl-table'},
          sortableHead(cols, sort, next => {
            sort = tableState.sort = next;
            page = tableState.page = 1;
            render();
          }),
          tbody,
        ),
      ),
      pager,
    );
  }

  render();
  return container;
}

// ---------------------------------------------------------------------------
// 1. Immediate Locus Highlights Strip (Overview Tab)
// ---------------------------------------------------------------------------
function mitochondrialSummary(data, inspect, exportUrl = '', flat = false) {
  const rows = data?.rows || [];
  return el('section', {className: flat ? undefined : 'ja-card-surface'},
    el('div', {className: 'ja-bar'},
      el('h2', null, 'Precomputed mitochondrial split reads'),
      provenancePill(data),
      exportUrl ? el('a', {className: 'ja-pill-link', href: exportUrl}, 'Export returned rows TSV') : null,
    ),
    inspect ? el('p', {className: 'ja-muted'}, `${fmt(rows.length)} intervals returned (up to 250; ordered by support).`) : null,
    el('p', {className: 'ja-muted'}, 'Global support counts for split-read alignments on chrM. Evidence is descriptive and may reflect mtDNA deletions, RNA processing or mapping artifacts.'),
    rows.length ? el('div', {className: 'ja-scroll'},
      el('table', {className: 'ja-table'},
        el('thead', null, el('tr', null, ...['Interval', 'Records ≥1 read', 'Records ≥4 reads', 'Total reads', 'Supporting studies'].map(label => el('th', null, label)))),
        el('tbody', null, ...rows.map(row => el('tr', null,
          el('td', null, inspect ? el('button', {type: 'button', className: 'ja-link ja-mono', onClick: () => inspect(row)}, pos(row)) : pos(row)),
          el('td', null, fmt(row.n1)), el('td', null, fmt(row.n4)), el('td', null, fmt(row.reads)), el('td', null, fmt(row.studies)),
        ))),
      ),
    ) : el('div', {className: 'ja-empty-card'}, 'No precomputed split-read records in this selection.'),
  );
}

export function renderLocusHighlightsStrip(container, data, actions = {}) {
  const {onInspectJunction, onOpenHighlightsTab, onOpenComparison} = actions;
  if (!container) return;
  if (actions.mitochondrial) {
    container.hidden = !data?.available;
    container.replaceChildren(el('div', {className: 'ja-bar'},
      el('div', null,
        el('h2', null, 'Mitochondrial split reads'),
        el('p', {className: 'ja-muted'}, 'Browse precomputed detection and read counts from the human catalog.'),
      ),
      el('button', {type: 'button', className: 'ja-btn-soft', onClick: () => onOpenHighlightsTab?.({reset: true})}, 'View global support →'),
    ));
    return;
  }
  const highlighted = data?.available ? (data.rows || []).filter(isHighlighted) : [];
  if (!highlighted.length) {
    container.hidden = true;
    container.replaceChildren();
    return;
  }

  const known = highlighted.filter(r => r.known);
  const novel = highlighted.filter(r => !r.known);
  const knownBadges = badgeCounts(known);
  const novelBadges = badgeCounts(novel);

  function categorySummary(kind, counts, orderList) {
    const items = orderList.filter(name => (counts.get(name) || 0) > 0);
    if (!items.length) return null;
    return el(
      'div',
      {className: 'ja-hl-cat-pills'},
      ...items.map(name =>
        el(
          'button',
          {
            type: 'button',
            className: 'ja-hl-cat-pill',
            title: BADGE_META[name]?.desc,
            onClick: () => onOpenHighlightsTab?.({reset: true, kind, badge: name}),
          },
          badgeLabel(name),
          el('strong', null, fmt(counts.get(name))),
        ),
      ),
    );
  }

  function highlightMiniCard(r) {
    const key = hlKey(r);
    const hasDiff = r.delta != null;
    const summaryLine = hasDiff && r.arm_a && r.arm_b
      ? [`${r.arm_a} − ${r.arm_b}`, fmtSiteShort(r.site), fmtArmSizes(r), r.adjusted != null ? `adj. P ${fmtPval(r.adjusted)}` : ''].filter(Boolean).join(' · ')
      : r.peak_label
        ? `Peak ${fmtUsage(r.peak_usage)} in ${r.peak_label} · ${fmt(r.studies)} studies`
        : `${fmt(r.n4)} records (≥4 reads) · ${fmt(r.studies)} studies · ${fmt(r.samples)} samples`;

    return el(
      'div',
      {className: `ja-hl-mini-card ${r.known ? 'ja-hl-mini-known' : 'ja-hl-mini-novel'}`},
      el(
        'div',
        {className: 'ja-hl-mini-top'},
        el('button', {
          type: 'button',
          className: 'ja-link ja-mono',
          onClick: () => onInspectJunction?.(r),
        }, pos(r)),
        hasDiff ? deltaBadge(r.delta) : r.peak_usage != null ? el('span', {className: 'ja-hl-usage-pill ja-mono'}, fmtUsage(r.peak_usage)) : null,
      ),
      el('div', {className: 'ja-hl-mini-desc'}, summaryLine),
      el(
        'div',
        {className: 'ja-hl-mini-foot'},
        badgeList(r.badges, {max: 3, compact: true}),
        el(
          'div',
          {className: 'ja-hl-mini-actions'},
          r.cid && onOpenComparison
            ? el('button', {
                type: 'button',
                className: 'ja-link ja-hl-mini-link',
                onClick: () => onOpenComparison(r.cid),
              }, 'Comparison')
            : null,
          el('button', {
            type: 'button',
            className: 'ja-link ja-hl-mini-link',
            onClick: () => onInspectJunction?.(r),
          }, 'Evidence →'),
        ),
      ),
    );
  }

  const knownBox = el(
    'div',
    {className: 'ja-hl-split-col ja-hl-split-known'},
    el(
      'div',
      {className: 'ja-hl-split-head'},
      el('div', null,
        el('h3', null, 'Known junction highlights ', el('span', {className: 'ja-badge ja-badge-ref'}, fmt(known.length))),
        categorySummary('known', knownBadges, ['Differential', 'Switch', 'Tissue enriched', 'Repeated direction', 'Hotspot', 'High usage']),
      ),
      known.length
        ? el('button', {
            type: 'button',
            className: 'ja-btn-ghost ja-btn-xs',
            onClick: () => onOpenHighlightsTab?.({reset: true, kind: 'known'}),
          }, 'View known →')
        : null,
    ),
    known.length
      ? el('div', {className: 'ja-hl-mini-list'}, ...known.slice(0, 3).map(highlightMiniCard))
      : el('p', {className: 'ja-muted ja-hl-none'}, 'No highlighted known junctions in the preview.'),
  );

  const novelBox = el(
    'div',
    {className: 'ja-hl-split-col ja-hl-split-novel'},
    el(
      'div',
      {className: 'ja-hl-split-head'},
      el('div', null,
        el('h3', null, 'Novel junction highlights ', el('span', {className: 'ja-badge ja-badge-novel'}, fmt(novel.length))),
        categorySummary('novel', novelBadges, ['Recurrent', 'High usage', 'Differential', 'Switch', 'Tissue enriched']),
      ),
      novel.length
        ? el('button', {
            type: 'button',
            className: 'ja-btn-ghost ja-btn-xs',
            onClick: () => onOpenHighlightsTab?.({reset: true, kind: 'novel'}),
          }, 'View novel →')
        : null,
    ),
    novel.length
      ? el('div', {className: 'ja-hl-mini-list'}, ...novel.slice(0, 3).map(highlightMiniCard))
      : el('p', {className: 'ja-muted ja-hl-none'}, 'No highlighted novel junctions in the preview.'),
  );

  container.hidden = false;
  container.replaceChildren(
    el(
      'div',
      {className: 'ja-bar ja-hl-strip-bar'},
      el(
        'div',
        {className: 'ja-hl-strip-title'},
        el('h2', null, 'Locus splicing highlights'),
        provenancePill(data, 'Not affected by sample filters'),
        data.rows.length === LOCUS_PREVIEW_LIMIT
          ? el('span', {className: 'ja-muted'}, `From the first ${fmt(LOCUS_PREVIEW_LIMIT)} ranked junctions`)
          : null,
      ),
      el('button', {
        type: 'button',
        className: 'ja-btn-soft',
        onClick: () => onOpenHighlightsTab?.({reset: true}),
      }, 'Browse locus results →'),
    ),
    el('div', {className: 'ja-hl-split-grid'}, knownBox, novelBox),
  );
}

// ---------------------------------------------------------------------------
// 2. Locus Highlights Tab Controller
// ---------------------------------------------------------------------------
export function createLocusHighlightsPanel(container, {api, onInspectJunction, onOpenComparison, onOrderChange, onlyNovel = false}) {
  let locus = null;
  let wholeMitochondrion = false;
  let kindMode = onlyNovel ? 'novel' : 'split';
  let badge = '';
  let tier = '';
  let order = 'rank';
  let limit = 100;
  let filterText = '';
  const advanced = {open: false};
  let showVolcano = false;
  let lastData = null;
  let dataQuery = null;
  let lastKey = null;
  let controller = null;
  let tables = {known: {}, novel: {}};
  const renderLocal = debounce(() => renderContent(true), 120);

  function queryParams() {
    if (!locus) return null;
    if (locus.chrom === 'chrM' && wholeMitochondrion) {
      return {view: 'region', chrom: 'chrM', lo: 1, hi: 16569, order: 'support', limit: 250};
    }
    return {
      view: 'region',
      chrom: locus.chrom,
      lo: locus.lo,
      hi: locus.hi,
      strand: locus.strand === '+' || locus.strand === '-' ? locus.strand : '',
      kind: kindMode === 'split' ? '' : kindMode,
      badge,
      tier,
      order: locus.chrom === 'chrM' ? 'support' : order,
      limit: locus.chrom === 'chrM' ? 250 : limit,
    };
  }

  function renderContent(resultsOnly = false) {
    if (!lastData) return;
    if (!lastData.available) {
      container.replaceChildren(
        el('section', {className: 'ja-card-surface'},
          el('div', {className: 'ja-empty-card'}, 'Precomputed human evidence release is not available for this catalog.')),
      );
      return;
    }

    if (locus?.chrom === 'chrM') {
      const scope = wholeMitochondrion ? 'All chrM · both strands' : 'Selected interval';
      container.replaceChildren(el('div', {className: 'ja-bar'},
        el('strong', null, scope),
        el('button', {type: 'button', className: 'ja-btn-soft', onClick: () => {
          wholeMitochondrion = !wholeMitochondrion;
          load();
        }}, wholeMitochondrion ? 'Return to selected interval' : 'View all chrM support')),
        mitochondrialSummary(lastData, onInspectJunction, highlightsTsvUrl(api, queryParams())));
      return;
    }

    const term = filterText.trim().toLowerCase();
    const allRows = lastData.rows || [];
    const filtered = term
      ? allRows.filter(r =>
          `${hlKey(r)} ${r.symbol || ''} ${badgeText(r)} ${r.arm_a || ''} ${r.arm_b || ''} ${r.cid || ''} ${r.peak_label || ''} ${r.site_class || ''} ${r.finding || ''}`
            .toLowerCase().includes(term))
      : allRows;

    const knownRows = filtered.filter(r => r.known);
    const novelRows = filtered.filter(r => !r.known);
    const countsMap = badgeCounts(allRows);
    const countText = `${fmt(filtered.length)} shown of ${fmt(allRows.length)} returned (limit ${limit}${kindMode === 'split' ? ' per class' : ''})`;
    const splitText = `Split (${fmt(knownRows.length)} known · ${fmt(novelRows.length)} novel)`;

    const kindSeg = el(
      'div',
      {className: 'ja-seg', role: 'group', 'aria-label': 'Junction annotation split'},
      ...[
        ['split', splitText],
        ['known', 'Known only'],
        ['novel', 'Novel only'],
      ].map(([val, lbl]) =>
        el('button', {
          type: 'button',
          className: 'ja-seg-btn',
          dataset: val === 'split' ? {splitCount: '1'} : undefined,
          'aria-pressed': String(kindMode === val),
          onClick: () => {
            if (kindMode === val) return;
            kindMode = val;
            load();
          },
        }, lbl),
      ),
    );

    const controls = el(
      'div',
      {className: 'ja-hl-controls'},
      onlyNovel ? null : kindSeg,
      onlyNovel ? null : el('label', null, 'Order by', el('select', {
        'aria-label': 'Order by',
        value: order,
        onChange: e => {
          order = e.target.value;
          onOrderChange?.(order);
          tables = {known: {}, novel: {}};
          load();
        },
      }, ...Object.entries(rankingOrders(lastData)).map(([k, lbl]) => el('option', {value: k, selected: k === order}, lbl)))),
      el('label', {className: 'ja-hl-search-lbl'}, 'Filter loaded', el('input', {
        type: 'search',
        className: 'ja-inline-search',
        dataset: {focusKey: 'locus-filter'},
        value: filterText,
        placeholder: 'Coordinates, badge, tissue, arm…',
        onInput: e => {
          filterText = e.target.value;
          if (!e.isComposing) renderLocal();
        },
      })),
      el('label', {className: 'ja-check ja-hl-check'},
        el('input', {type: 'checkbox', checked: showVolcano, onChange: e => { showVolcano = e.target.checked; renderContent(true); }}),
        'Volcano plot',
      ),
      ...exportLinks(api, queryParams(), kindMode),
    );

    const hasDiff = filtered.some(r => r.delta != null);
    const volcanoBlock = showVolcano && hasDiff
      ? volcanoPlot(filtered, {
          title: 'Locus differential splicing volcano',
          subtitle: `From up to ${fmt(limit)} ranked locus results · click a point to inspect evidence`,
          onSelect: onInspectJunction,
          selectedKey: lastKey,
          filename: `junctionatlas-locus-volcano-${locus?.symbol || locus?.chrom || 'region'}.svg`,
          height: 290,
          materialPp: hasTiers(lastData) ? 5 : 10,
        })
      : null;

    const sections = [];
    if (kindMode === 'split') {
      sections.push(
        el('div', {className: 'ja-hl-section'},
          el('div', {className: 'ja-hl-section-head'},
            el('h3', null, 'Known annotated junctions ', el('span', {className: 'ja-badge ja-badge-ref'}, fmt(knownRows.length))),
            el('p', {className: 'ja-muted'}, 'Prioritized for differential splicing, splicing switches, tissue enrichment, and cross-study consistency.'),
          ),
          createSummaryTable({
            rows: knownRows,
            mode: 'known',
            order,
            tableState: tables.known,
            selectedKey: lastKey,
            onInspectJunction,
            onOpenComparison,
          }),
        ),
        el('div', {className: 'ja-hl-section'},
          el('div', {className: 'ja-hl-section-head'},
            el('h3', null, 'Novel unannotated junctions ', el('span', {className: 'ja-badge ja-badge-novel'}, fmt(novelRows.length))),
            el('p', {className: 'ja-muted'}, 'Prioritized for independent multi-study recurrence, splice-site plausibility, high local usage, and differential enrichment.'),
          ),
          createSummaryTable({
            rows: novelRows,
            mode: 'novel',
            order,
            tableState: tables.novel,
            selectedKey: lastKey,
            onInspectJunction,
            onOpenComparison,
          }),
        ),
      );
    } else {
      const targetRows = kindMode === 'known' ? knownRows : novelRows;
      sections.push(
        el('div', {className: 'ja-hl-section'},
          createSummaryTable({
            rows: targetRows,
            mode: kindMode,
            order,
            tableState: tables[kindMode],
            selectedKey: lastKey,
            onInspectJunction,
            onOpenComparison,
          }),
        ),
      );
    }

    const results = el('div', {className: 'ja-hl-local-results'}, volcanoBlock, ...sections);
    if (resultsOnly && updateLocalResults(container, results, countText, splitText)) return;
    container.replaceChildren(
      el('section', {className: 'ja-card-surface ja-hl-panel-card'},
        el('div', {className: 'ja-bar'},
          el('div', null,
            el('h2', null, `${onlyNovel ? 'Ranked novel candidates' : 'Precomputed splicing highlights'} · ${locus?.symbol || `${locus?.chrom}:${fmt(locus?.lo)}–${fmt(locus?.hi)}`}`),
            el('div', {className: 'ja-hl-meta-line'},
              provenancePill(lastData, 'Not affected by sample filters'),
              el('span', {className: 'ja-muted', dataset: {resultCount: '1'}}, countText),
            ),
          ),
        ),
        controls,
        rankingNote(lastData, order),
        moreFilters(advanced, Boolean(badge) + Boolean(tier),
          el('div', {className: 'ja-hl-controls'},
            tierSelect(lastData, tier, next => { tier = next; load(); }),
            rowLimit(limit, next => { limit = next; load(); }),
          ),
          renderBadgeFilterBar(badge, countsMap, next => { badge = next; load(); },
            lastData.headline_model ? [...BADGES, ...HEADLINE_BADGES] : hasTiers(lastData) ? [...BADGES, ...ATLAS2_BADGES] : BADGES)),
        results,
      ),
    );
  }

  async function load() {
    const params = queryParams();
    if (!params) return;
    const key = JSON.stringify(params);
    if (dataQuery === key && lastData) {
      controller?.abort();
      controller = null;
      renderContent();
      return;
    }
    if (controller?.key === key) return;
    controller?.abort();
    const request = new AbortController();
    request.key = key;
    controller = request;
    container.replaceChildren(
      el('section', {className: 'ja-card-surface'},
        el('p', {className: 'ja-loading-inline'}, 'Loading precomputed global highlights for this locus…')),
    );
    try {
      const data = await fetchClasses(api, params, kindMode === 'split' && locus.chrom !== 'chrM', request.signal);
      if (controller !== request || request.signal.aborted || JSON.stringify(queryParams()) !== key) return;
      lastData = data;
      dataQuery = key;
      renderContent();
    } catch (err) {
      if (err.name === 'AbortError' || controller !== request) return;
      renderFailure(container, err);
    } finally {
      if (controller === request) controller = null;
    }
  }

  return {
    open(nextLocus, preset = {}, initialData = null, selectedKey = null) {
      const locusChanged = !locus || locus.chrom !== nextLocus?.chrom || locus.lo !== nextLocus?.lo || locus.hi !== nextLocus?.hi || locus.strand !== nextLocus?.strand;
      locus = nextLocus;
      lastKey = selectedKey;
      if (locusChanged || preset.reset) {
        wholeMitochondrion = false;
        kindMode = onlyNovel ? 'novel' : 'split';
        badge = '';
        tier = '';
        order = 'rank';
        limit = 100;
        filterText = '';
        tables = {known: {}, novel: {}};
      }
      if (preset.kind) kindMode = preset.kind;
      if (preset.badge !== undefined) badge = preset.badge;
      if (preset.tier !== undefined) tier = preset.tier;
      if (preset.order && preset.order !== order) {
        order = preset.order;
        tables = {known: {}, novel: {}};
      }
      if (locus.chrom === 'chrM') {
        if (initialData && !wholeMitochondrion) {
          controller?.abort();
          controller = null;
          lastData = initialData;
          dataQuery = JSON.stringify(queryParams());
          renderContent();
        } else load();
      } else {
        load();
      }
    },
    setSelected(key) {
      lastKey = key;
      container.querySelectorAll('[data-k]').forEach(row => row.classList.toggle('ja-active', row.dataset.k === key));
    },
    clear() {
      controller?.abort();
      controller = null;
      locus = null;
      lastData = null;
      dataQuery = null;
      container.replaceChildren();
    },
  };
}

// ---------------------------------------------------------------------------
// 3. Detailed Junction Evidence Global Profile (inside Evidence Tab)
// ---------------------------------------------------------------------------
function structuralEvidence(data, inspect) {
  const context = data.context?.[0];
  const summary = data.rows?.[0];
  const events = context?.events || [];
  if (!summary && !events.length) return null;
  const descriptions = events.map(event => {
    const type = event.event_type.replaceAll('_', ' ');
    const signals = (event.coding_signals || []).map(x => x.replaceAll('_', ' ')).join(', ');
    const junctions = event.junctions.map(edge => {
      const row = {...edge, chrom: context.chrom, strand: context.strand};
      const here = context.lo === edge.lo && context.hi === edge.hi;
      return el('button', {
        type: 'button', className: 'ja-btn-soft', disabled: here,
        title: here ? 'Selected junction' : 'Inspect junction',
        onClick: () => inspect?.(row),
      }, (here ? 'Selected · ' : '') + edge.lo + '–' + edge.hi);
    });
    return el('details', {className: 'ja-hl-event'},
      el('summary', null, [event.gene_name, type, event.role, event.path_count + ' paths'].join(' · ')),
      el('p', null, event.member_transcript_count + ' reference transcripts contain this junction in this event. ' +
        (event.cassette_psi_eligible ? 'Eligible for a three-junction cassette estimate. ' : '') +
        (signals ? 'Coding comparison — ' + signals + '. ' : '') +
        (event.openprot_orf_count ? event.openprot_orf_count + ' OpenProt ORF matches with MS evidence. Peptide placement across this splice is unverified.' : '')),
      el('div', {className: 'ja-action-group'}, ...junctions),
      el('small', null, 'Showing ' + junctions.length + ' of ' + event.event_junction_count + ' event junctions · ' + event.event_id));
  });
  return el('section', {className: 'ja-hl-context'},
    summary ? el('div', {className: 'ja-hl-ev-meta'},
      el('span', {className: `ja-badge ${summary.known ? 'ja-badge-ref' : 'ja-badge-novel'}`}, fmtSiteClass(summary)),
      hlMotifBadge(summary.motif, summary.strand),
      badgeList(summary.badges, {max: 8}),
    ) : null,
    events.length ? el('h4', null, 'Annotated event paths · showing ' + events.length + ' of ' + context.event_count) : null,
    ...descriptions);
}

function repeatedEffects(repeated = []) {
  if (!repeated.length) return null;
  return el('details', {className: 'ja-hl-details ja-atlas3-details'},
    el('summary', null, 'Repeated effects across cohorts'),
    ...repeated.map(r => el('details', {className: 'ja-hl-event'},
      el('summary', null, (r.scope === 'sra_cohorts' ? 'Repeated direction' : 'Across TCGA indications') +
        ' · ' + r.contrast + ' · ' + fmtSiteShort(r.site) + ' · mean ' + fmtDelta(r.mean_delta)),
      el('p', null, 'Equal-weight descriptive mean across available estimates. Small descriptive effects may be omitted.'),
      ...r.effects.map(e => el('div', null, e.study + ' · ' + fmtDelta(e.delta) + ' · ' + e.unit +
        ' counts ' + e.n_a + ' / ' + e.n_b)))),
  );
}

function functionalEvidence(evidence = {}, context, open) {
  const {
    frame_status: frame, frame_genes: genes = [], peptide_count: peptideCount,
    long_read_model_ids: models = [], conservation_track: track,
    donor_conservation: donor, acceptor_conservation: acceptor, peptides = [],
  } = evidence;
  const longReads = evidence.long_read_model_count || context?.long_read_model_count;
  if (!(longReads > 0 || frame || donor != null || acceptor != null || peptides?.length)) return null;
  const conservation = (label, value, bases) => value == null ? null : el('div', null,
    el('dt', null, label), el('dd', null, `${Number(value).toFixed(3)} · ${fmt(bases)} covered bases`));
  return el('details', {className: 'ja-hl-details ja-atlas3-details', id: 'ja-functional-evidence', tabIndex: -1, open},
    el('summary', null, 'Long-read, coding frame and conservation evidence' + (peptideCount ? ` · ${fmt(peptideCount)} peptides` : '')),
    el('dl', {className: 'ja-hl-functional'},
      longReads > 0 ? el('div', null, el('dt', null, 'Exact long-read support'), el('dd', null,
        `${fmt(longReads)} collapsed transcript models contain the exact stranded intron.`,
        el('small', {className: 'ja-muted'}, 'Model counts do not establish independent donors.'),
        models?.length ? el('small', {className: 'ja-muted'}, models.join(', ')) : null)) : null,
      frame ? el('div', null, el('dt', null, 'Conditional coding frame compatibility'), el('dd', null,
        frame, el('small', {className: 'ja-muted'}, 'Based on annotated CDS phases at both splice sites within each gene.'),
        ...genes.map(g => el('small', null, `${g.gene_name || g.gene_id} · donor ${g.donor_phases.join('/')} · acceptor ${g.acceptor_phases.join('/')}`)))) : null,
      track && (donor != null || acceptor != null) ? el('div', null,
        el('dt', null, 'Conservation track'), el('dd', null, track)) : null,
      conservation('Mean donor conservation', donor, evidence.donor_conservation_bases),
      conservation('Mean acceptor conservation', acceptor, evidence.acceptor_conservation_bases),
      peptides?.length ? el('div', null, el('dt', null, 'Exact junction-spanning peptides · ' + fmt(peptideCount ?? peptides.length)), el('dd', null,
        ...peptides.map(p => el('small', null, el('code', null, p.sequence), ` · ${p.accession} · ${fmt(p.samples)} samples`)))) : null,
    ),
  );
}

function advancedEvidence({longitudinal = [], hcc_meta: hcc = []}) {
  if (!longitudinal.length && !hcc.length) return null;
  const interval = row => row.ci_low == null || row.ci_high == null
    ? null : `${fmtDelta(row.ci_low)} to ${fmtDelta(row.ci_high)}`;
  const hccStatus = {
    one_study_with_covered_pairs: 'One cohort has enough covered pairs for a cohort effect.',
    sampling_variance_zero: 'A cohort has zero estimated sampling variance.',
    numerically_unstable_heterogeneity: 'The pooled estimate was numerically unstable.',
  };
  return el('details', {className: 'ja-hl-details ja-atlas3-details'},
    el('summary', null, 'Donor time course and HCC cohorts'),
    longitudinal.length ? el('section', {className: 'ja-hl-advanced'},
      el('h4', null, 'Chondrogenesis time course'),
      el('p', {className: 'ja-muted'}, 'Each donor contributes one fitted usage slope. The mean and nominal 95% interval use three donors. Covered days may differ across donors.'),
      ...longitudinal.map(row => el('div', {className: 'ja-hl-event'},
        el('strong', null, `${fmtSiteShort(row.site)} · ${fmtDelta(row.slope_per_day)}/day`),
        el('small', null, `${row.study} · ${fmt(row.n_donors)} donors · ${interval(row) || 'Interval unavailable'}${interval(row) ? '/day (95%)' : ''}`),
        el('ul', null, ...(row.donors || []).map((donor, index) => el('li', null,
          `Donor ${index + 1} · ${fmtDelta(donor.slope)}/day · ${fmt(donor.n_timepoints)} covered visits`,
          el('small', {className: 'ja-muted'}, (donor.visits || []).map(visit =>
            `Day ${fmt(visit.day)} (${fmtUsage(visit.usage)}, ${fmt(visit.reads)}/${fmt(visit.depth)} reads)`).join(' · ')),
        ))),
      )),
    ) : null,
    hcc.length ? el('section', {className: 'ja-hl-advanced'},
      el('h4', null, 'Hepatocellular carcinoma cohorts'),
      el('p', {className: 'ja-muted'}, 'Effects are tumor minus normal among patients covered in both arms. The random-effects estimate summarizes two cohorts. Its nominal 95% interval can extend beyond the physical range of usage differences.'),
      ...hcc.map(row => el('div', {className: 'ja-hl-event'},
        el('strong', null, `${fmtSiteShort(row.site)} · ${row.pooled_delta != null ? `${fmtDelta(row.pooled_delta)} pooled effect` : 'Pooled effect unavailable'}`),
        interval(row) ? el('small', null, `${interval(row)} (95%)`) : null,
        row.status ? el('small', {className: 'ja-muted'}, hccStatus[row.status] || 'Pooling was unavailable for these cohort estimates.') : null,
        row.sparse_coverage ? el('small', {className: 'ja-muted'}, 'Sparse paired coverage. Check the covered-patient counts and depth below.') : null,
        el('ul', null, ...(row.studies || []).map(study => el('li', null,
          `${study.study} · ${fmtDelta(study.delta)} · ${fmt(study.n_pairs)} covered pairs`,
          el('small', {className: 'ja-muted'}, `${fmt(study.n_pairs_depth20)} pairs had ≥20 site reads in both arms. Median site depth was ${fmt(study.median_tumor_depth)} in tumor and ${fmt(study.median_normal_depth)} in normal.`),
        ))),
      )),
    ) : null,
  );
}

function comparisonEffectsTable(effects, onOpenComparison) {
  let sort = '';
  let page = 1;
  const box = el('div', {className: 'ja-hl-subtable'});
  const pager = el('div');
  const getters = {
    contrast: e => `${e.arm_a || ''} vs ${e.arm_b || ''}`.toLowerCase(),
    study: e => String(e.study || e.cid || '').toLowerCase(),
    delta: e => (e.delta == null ? null : Math.abs(e.delta)),
    adjusted: e => e.method === 'descriptive' ? null : e.adjusted,
    usage_a: e => e.usage_a,
    usage_b: e => e.usage_b,
  };
  const cols = [
    {label: 'Contrast', sort: 'contrast', first: 'asc', align: 'left'},
    {label: 'Study / method', sort: 'study', first: 'asc', align: 'left'},
    {label: 'Site', align: 'left'},
    {label: 'Arm A', sort: 'usage_a'},
    {label: 'Arm B', sort: 'usage_b'},
    {label: 'Δ usage (95% CI)', sort: 'delta', title: 'Sort by the magnitude of the change in usage'},
    {label: 'Adjusted P', sort: 'adjusted', first: 'asc'},
  ];
  function draw() {
    const sorted = sortLocal(effects, sort, getters);
    const visible = sorted.slice((page - 1) * TABLE_PAGE_SIZE, page * TABLE_PAGE_SIZE);
    const tbody = el('tbody', null, ...visible.map(e => {
      const contrast = `${e.arm_a || 'A'} vs ${e.arm_b || 'B'}`;
      return el('tr', null,
        el('td', {className: 'ja-left'}, e.cid && onOpenComparison
          ? el('button', {type: 'button', className: 'ja-link', onClick: () => onOpenComparison(e.cid)}, contrast)
          : contrast),
        el('td', {className: 'ja-left'},
          el('span', {className: 'ja-mono'}, e.study || e.cid || '—'),
          e.method ? el('small', {className: 'ja-muted ja-hl-block-sub'}, e.method) : null,
        ),
        el('td', {className: 'ja-left'}, el('span', {className: 'ja-badge ja-badge-subtle'}, fmtSiteShort(e.site))),
        el('td', null, el('strong', null, fmtUsage(e.usage_a)), el('small', {className: 'ja-muted ja-hl-block-sub'}, `n=${fmt(e.n_a)}`)),
        el('td', null, el('strong', null, fmtUsage(e.usage_b)), el('small', {className: 'ja-muted ja-hl-block-sub'}, `n=${fmt(e.n_b)}`)),
        el('td', null,
          deltaBadge(e.delta),
          Math.min(e.n_a, e.n_b) < MIN_GROUP ? el('small', {className: 'ja-muted ja-hl-block-sub'}, 'Too few samples to compare') : null,
          e.method !== 'descriptive' && e.ci_low != null && e.ci_high != null
            ? el('small', {className: 'ja-muted ja-hl-block-sub ja-mono'}, `${fmtDeltaShort(e.ci_low)} to ${fmtDeltaShort(e.ci_high)}`)
            : null,
        ),
        el('td', {className: 'ja-mono'}, fmtPval(getters.adjusted(e))),
      );
    }));
    renderPager(pager, sorted.length, page, TABLE_PAGE_SIZE, next => { page = next; draw(); });
    box.replaceChildren(
      el('div', {className: 'ja-scroll', tabIndex: 0, 'aria-label': 'Comparison effects table'},
        el('table', {className: 'ja-table ja-hl-table', 'aria-label': 'Comparison effects'},
          sortableHead(cols, sort, next => { sort = next; page = 1; draw(); }),
          tbody,
        ),
      ),
      pager,
    );
  }
  draw();
  return el('details', {className: 'ja-hl-details ja-atlas3-details'},
    el('summary', null, `Tabular comparison effects (${fmt(effects.length)} rows)`),
    box,
  );
}

function competitorsTable(summary, competitors, onInspectJunction) {
  if (!competitors.length) return null;
  const focalLo = summary?.lo;
  const focalStrand = summary?.strand;
  const tbody = el('tbody', null, ...competitors.slice(0, 40).map(c => {
    const shared = focalLo != null
      ? (c.lo === focalLo
        ? (focalStrand === '-' ? 'Shared acceptor' : 'Shared donor')
        : (focalStrand === '-' ? 'Shared donor' : 'Shared acceptor'))
      : 'Shared site';
    return el('tr', {
      dataset: {k: hlKey(c)},
      onClick: () => onInspectJunction?.(c),
    },
    el('td', {className: 'ja-left'}, el('button', {type: 'button', className: 'ja-link ja-mono'}, pos(c))),
    el('td', {className: 'ja-left'}, el('span', {className: `ja-badge ${c.known ? 'ja-badge-ref' : 'ja-badge-novel'}`}, c.known ? 'Known' : fmtSiteClass(c))),
    el('td', {className: 'ja-left ja-muted'}, shared),
    el('td', {className: 'ja-left'}, badgeList(c.badges, {max: 3, compact: true})),
    el('td', null, el('strong', null, fmt(c.n4)), el('small', {className: 'ja-muted ja-hl-block-sub'}, `${fmt(c.studies)} studies`)),
    el('td', null, deltaBadge(c.delta)),
    el('td', {className: 'ja-left'}, c.peak_label ? `${fmtUsage(c.peak_usage)} · ${c.peak_label}` : '—'),
    );
  }));
  return el('details', {className: 'ja-hl-details ja-atlas3-details ja-hl-comp-table'},
    el('summary', null, `Competing junctions table (${fmt(tbody.rows.length)}${competitors.length > tbody.rows.length ? ' of ' + fmt(competitors.length) : ''})`),
    el('div', {className: 'ja-scroll', tabIndex: 0, 'aria-label': 'Competing junctions table'},
      el('table', {className: 'ja-table ja-hl-table'},
        el('thead', null, el('tr', null,
          el('th', {className: 'ja-left'}, 'Competitor intron'),
          el('th', {className: 'ja-left'}, 'Class'),
          el('th', {className: 'ja-left'}, 'Relationship'),
          el('th', {className: 'ja-left'}, 'Badges'),
          el('th', null, 'Records ≥4r'),
          el('th', null, 'Top Δ usage'),
          el('th', {className: 'ja-left'}, 'Peak context'),
        )),
        tbody,
      ),
    ),
  );
}

function globalSupport(summary, data, competitors, profilesTsv, effectsTsv) {
  const importance = importanceBreakdown(summary);
  return el('section', {className: 'ja-hl-evidence-stack', id: 'ja-global-support', tabIndex: -1},
    el('div', {className: 'ja-hl-evidence-head'},
      el('h3', null, 'Global support'),
      provenancePill(data, 'Not affected by sample filters'),
      profilesTsv || effectsTsv ? el('div', {className: 'ja-action-group'},
        profilesTsv ? el('a', {className: 'ja-pill-link', href: profilesTsv}, 'Profiles TSV') : null,
        effectsTsv ? el('a', {className: 'ja-pill-link', href: effectsTsv}, 'Effects TSV') : null,
      ) : null,
    ),
    summary ? el('div', {className: 'ja-hl-ev-overview'},
      el('div', {className: 'ja-stats ja-hl-ev-stats'},
        el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(summary.n4)), el('span', null, 'Records ≥4 reads')),
        el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(summary.reads)), el('span', null, 'Global reads')),
        el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(summary.samples)), el('span', null, 'Distinct samples')),
        el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(summary.donors)), el('span', null, 'Donors')),
        el('div', {className: 'ja-stat-tile'}, el('b', null, `${fmt(summary.replicated_studies)} / ${fmt(summary.studies)}`), el('span', null, 'Studies with ≥2 samples / all supporting studies')),
        el('div', {className: 'ja-stat-tile'}, el('b', null, summary.peak_usage != null ? fmtUsage(summary.peak_usage) : '—'), el('span', null, summary.peak_label ? `Peak · ${summary.peak_label}` : 'Peak context')),
        el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(summary.competitors ?? competitors.length)), el('span', null, 'Supported competitors')),
      ),
      supportLadder(summary),
    ) : el('p', {className: 'ja-muted'}, 'This exact junction is absent from the precomputed support index. See Runs for live cohort support.'),
    importance ? el('details', {className: 'ja-hl-details ja-atlas3-details', open: true},
      el('summary', null, 'Importance score details'),
      importance,
    ) : summary?.rank_score != null ? el('p', {className: 'ja-muted'}, `Global rank score ${fmtScore(summary.rank_score)}`) : null,
    profilesTsv || effectsTsv ? el('p', {className: 'ja-muted ja-hl-foot-note'}, 'Each TSV contains up to 250 ranked rows.') : null,
  );
}

export function renderEvidenceHighlights(slots, detailData, {api, key, onInspectJunction, onOpenComparison}) {
  for (const slot of Object.values(slots)) {
    slot?.classList.add('ja-hl-evidence-stack');
    slot?.replaceChildren();
  }
  if (!detailData?.available) return;

  const {overview, studies, patterns, structure, protein} = slots;
  if (key.startsWith('chrM:')) {
    overview?.append(mitochondrialSummary(detailData, null, '', true));
    return;
  }

  const {profiles = [], effects = [], competitors = []} = detailData;
  const summary = detailData.rows?.[0];
  const atlas3 = detailData.analysis === 'atlas3';
  const profilesTsv = profiles.length ? highlightsTsvUrl(api, {view: 'profiles', key, limit: 250}) : null;
  const effectsTsv = effects.length ? highlightsTsvUrl(api, {view: 'effects', key, limit: 250}) : null;
  overview?.append(globalSupport(summary, detailData, competitors, profilesTsv, effectsTsv));

  const comparisons = effects.length ? el('section', {className: 'ja-hl-evidence-stack', id: 'ja-study-effects', tabIndex: -1},
    el('h3', null, 'Comparison effects'),
    hasTiers(detailData) ? el('p', {className: 'ja-muted'}, ATLAS2_STATISTICS) : null,
    comparisonForestPlot(effects, {key, onOpenComparison, tsvUrl: effectsTsv}),
    comparisonEffectsTable(effects, onOpenComparison),
  ) : null;
  studies?.append(...[
    comparisons,
    atlas3 ? replicationEvidence(detailData.families, onOpenComparison) : null,
    repeatedEffects(detailData.replication),
    advancedEvidence(detailData),
  ].filter(Boolean));

  const usage = profiles.length ? el('section', {className: 'ja-hl-evidence-stack', id: 'ja-global-usage', tabIndex: -1},
    el('h3', null, 'Tissue and study-group usage'),
    usageHeatmap(profiles, {key, tsvUrl: profilesTsv}),
    profiles.some(row => row.median != null && row.covered > 0)
      ? el('details', {className: 'ja-hl-details ja-atlas3-details'},
        el('summary', null, 'Group usage quartiles'),
        groupBoxPlot(profiles, {key}),
      ) : null,
  ) : null;
  patterns?.append(...[
    atlas3 ? abundanceEvidence(detailData.abundance, detailData.abundance_changes, detailData.abundance_breadth, onOpenComparison, summary) : null,
    usage,
  ].filter(Boolean));

  structure?.append(...[
    structuralEvidence(detailData, onInspectJunction),
    summary && competitors.length ? el('section', {className: 'ja-hl-evidence-stack'},
      el('h3', null, 'Competing splice sites'),
      competingSpliceGraph(summary, competitors, {onInspect: onInspectJunction}),
    ) : null,
    competitorsTable(summary, competitors, onInspectJunction),
  ].filter(Boolean));

  const predictions = atlas3 ? proteinEvidence(detailData.protein) : null;
  protein?.append(...[
    predictions,
    functionalEvidence(detailData.functional?.[0], detailData.context?.[0], !detailData.protein?.[0]?.predictions?.length),
  ].filter(Boolean));
}

// ---------------------------------------------------------------------------
// 4. Global Atlas Hub (Genome-wide Discovery + Comparison Registry & Results)
//    Available with OR without an initial locus loaded!
// ---------------------------------------------------------------------------
export function createGlobalExplorer(container, {api, onInspectJunction, onOpenGene, onClose, onStateChange}) {
  let mode = 'discover'; // 'discover' | 'comparisons'
  let meta = {available: false, analysis: null, reference: null};
  let locusLabel = '';

  // Discover state
  let discKind = 'split';
  let discBadge = '';
  let discTier = '';
  let discOrder = 'rank';
  let discLimit = 100;
  let discFilter = '';
  // These three search every junction with evidence, not only the rows on screen.
  let discWhole = {genes: '', group: '', min_group: ''};
  let discVolcano = false;
  let discData = null;
  let discError = null;
  let discCtrl = null;
  const discTables = {known: {}, novel: {}};
  const discAdvanced = {open: false};
  const discParams = () => ({
    view: 'discover', kind: discKind === 'split' ? '' : discKind, badge: discBadge, tier: discTier, order: discOrder, limit: discLimit, ...discWhole,
  });

  function changeDiscover() {
    discTables.known = {};
    discTables.novel = {};
    onStateChange?.({
      tab: 'discover', order: discOrder, kind: discKind === 'split' ? '' : discKind,
      badge: discBadge, tier: discTier, limit: discLimit === 100 ? '' : discLimit, ...discWhole,
    });
    loadDiscover();
  }

  // The URL holds the filters, so Back, reload and shared links show the same list.
  function restoreDiscover({order, kind, badge, tier, limit, genes = '', group = '', min_group = ''}) {
    const next = [
      Object.hasOwn(rankingOrders(meta), order) ? order : 'rank',
      ['known', 'novel'].includes(kind) ? kind : 'split',
      [...BADGES, ...HEADLINE_BADGES].includes(badge) ? badge : '',
      TIERS.includes(tier) ? tier : '',
      [50, 250].includes(Number(limit)) ? Number(limit) : 100,
    ];
    const whole = {genes, group, min_group};
    if (next.every((value, i) => value === [discOrder, discKind, discBadge, discTier, discLimit][i])
      && Object.keys(whole).every(name => whole[name] === discWhole[name])) return;
    discWhole = whole;
    [discOrder, discKind, discBadge, discTier, discLimit] = next;
    discTables.known = {};
    discTables.novel = {};
    discData = null;
    discError = null;
    discCtrl?.abort();
    discCtrl = null;
  }
  const renderDiscoverLocal = debounce(() => {
    if (mode === 'discover') renderDiscover(true);
  }, 120);

  // Comparison registry + results state
  let regQuery = '';
  let regSource = 'all';
  let regDesign = 'all';
  let regMethod = '';
  let regStrategy = '';
  let regPage = 1;
  let regWithResults = false;
  let regSort = '-results';
  let regData = null;
  let regCtrl = null;
  let regError = null;
  let regComposing = false;

  let activeCid = '';
  let cmpKind = 'split';
  let cmpBadge = '';
  let cmpTier = '';
  let cmpOrder = 'effect';
  let cmpLimit = 100;
  let cmpFilter = '';
  let cmpGeneFilter = '';
  let cmpVolcano = true;
  const cmpAdvanced = {open: false};
  let cmpData = null;
  let cmpCtrl = null;
  let cmpError = null;
  let cmpTables = {known: {}, novel: {}};
  const renderComparisonLocal = debounce(() => {
    if (mode === 'comparisons' && cmpData?.definition) renderComparisonResultsCard(true);
  }, 120);
  let registryCollapsed = false;

  const headerBar = el('div', {className: 'ja-hl-hub-head'});
  const bodyEl = el('div', {className: 'ja-hl-hub-body'});
  const registrySlot = el('div', {className: 'ja-hl-hub-slot'});
  const comparisonSlot = el('div', {className: 'ja-hl-hub-slot'});

  function renderHeader() {
    headerBar.replaceChildren(
      el('div', {className: 'ja-hl-hub-tabs', role: 'group', 'aria-label': 'Global precomputed evidence views'},
        el('button', {
          type: 'button',
          className: 'ja-hl-hub-tab',
          'aria-pressed': String(mode === 'discover'),
          onClick: () => {
            if (mode === 'discover') return;
            mode = 'discover';
            onStateChange?.({tab: 'discover'});
            render();
            if (!discData && !discCtrl) loadDiscover();
          },
        }, 'Genome-wide discovery'),
        el('button', {
          type: 'button',
          className: 'ja-hl-hub-tab',
          'aria-pressed': String(mode === 'comparisons'),
          onClick: () => {
            if (mode === 'comparisons') return;
            mode = 'comparisons';
            onStateChange?.({tab: 'comparisons', cid: activeCid || ''});
            render();
            if (!regData && !regCtrl) loadRegistry();
            if (activeCid && !cmpData && !cmpCtrl) loadComparison(activeCid);
          },
        }, 'Comparison browser'),
      ),
      el('div', {className: 'ja-hl-hub-right'},
        provenancePill(meta, 'Not affected by sample filters'),
        locusLabel && onClose
          ? el('button', {type: 'button', className: 'ja-btn-soft', onClick: () => onClose()}, `← Return to ${locusLabel}`)
          : null,
      ),
    );
  }

  // ---- Discover view ----
  function renderDiscover(resultsOnly = false) {
    if (discError) {
      const failure = el('div');
      renderFailure(failure, discError);
      bodyEl.replaceChildren(
        el('section', {className: 'ja-card-surface'},
          el('div', {className: 'ja-bar'},
            el('div', null,
              el('h2', null, 'Genome-wide splicing discovery'),
              el('p', {className: 'ja-muted'}, 'Explore top-ranked nuclear splicing events across the human genome without needing a starting gene.'),
              el('a', {className: 'ja-pill-link', href: '?assembly=GRCh38&q=chrM%3A1-1000&mode=contained&tab=overview'}, 'Mitochondrial split reads ↗'),
            ),
          ),
          meta.headline_model || Object.values(discWhole).some(Boolean) ? wholeFilters() : null,
          failure,
        ),
      );
      return;
    }
    if (!discData) {
      bodyEl.replaceChildren(
        el('section', {className: 'ja-card-surface'},
          el('p', {className: 'ja-loading-inline'}, 'Loading genome-wide precomputed splicing highlights…')),
      );
      return;
    }
    if (!discData.available) {
      bodyEl.replaceChildren(
        el('section', {className: 'ja-card-surface'},
          el('div', {className: 'ja-empty-card'}, 'No precomputed human evidence release is currently available.')),
      );
      return;
    }

    const term = discFilter.trim().toLowerCase();
    const allRows = discData.rows || [];
    const filtered = term
      ? allRows.filter(r =>
          `${hlKey(r)} ${r.symbol || ''} ${badgeText(r)} ${r.arm_a || ''} ${r.arm_b || ''} ${r.peak_label || ''} ${r.cid || ''} ${r.finding || ''}`
            .toLowerCase().includes(term))
      : allRows;
    const knownRows = filtered.filter(r => r.known);
    const novelRows = filtered.filter(r => !r.known);
    const splitText = `Split (${fmt(knownRows.length)} known · ${fmt(novelRows.length)} novel)`;
    const limitText = `${fmt(discLimit)}${discKind === 'split' ? ' per class' : ''}`;
    const countText = `${fmt(filtered.length)} shown of ${fmt(allRows.length)} returned (limit ${limitText})`;
    const countsMap = badgeCounts(allRows);

    const kindSeg = el(
      'div',
      {className: 'ja-seg', role: 'group', 'aria-label': 'Known or novel discovery split'},
      ...[
        ['split', splitText],
        ['known', 'Known only'],
        ['novel', 'Novel only'],
      ].map(([val, lbl]) =>
        el('button', {
          type: 'button',
          className: 'ja-seg-btn',
          dataset: val === 'split' ? {splitCount: '1'} : undefined,
          'aria-pressed': String(discKind === val),
          onClick: () => {
            if (discKind === val) return;
            discKind = val;
            changeDiscover();
          },
        }, lbl),
      ),
    );

    const controls = el(
      'div',
      {className: 'ja-hl-controls'},
      kindSeg,
      el('label', null, 'Order by', el('select', {
        'aria-label': 'Order by',
        onChange: e => {
          discOrder = e.target.value;
          changeDiscover();
        },
      }, ...Object.entries(rankingOrders(discData)).map(([k, lbl]) => el('option', {value: k, selected: k === discOrder}, lbl)))),
      el('label', {className: 'ja-hl-search-lbl'}, 'Filter loaded rows', el('input', {
        type: 'search',
        className: 'ja-inline-search',
        dataset: {focusKey: 'discover-filter'},
        value: discFilter,
        placeholder: 'Gene, chromosome, tissue, badge…',
        onInput: e => {
          discFilter = e.target.value;
          if (!e.isComposing) renderDiscoverLocal();
        },
      })),
      el('label', {className: 'ja-check ja-hl-check'},
        el('input', {type: 'checkbox', checked: discVolcano, onChange: e => { discVolcano = e.target.checked; renderDiscover(true); }}),
        'Volcano plot',
      ),
      ...exportLinks(api, discParams(), discKind),
    );

    const hasDiff = filtered.some(r => r.delta != null);
    const vPlot = discVolcano && hasDiff
      ? volcanoPlot(filtered, {
          title: 'Genome-wide differential splicing highlights',
          subtitle: `From up to ${limitText} ranked genome-wide results · click a point to inspect evidence`,
          onSelect: onInspectJunction,
          filename: 'junctionatlas-discover-volcano.svg',
          height: 300,
          materialPp: hasTiers(discData) ? 5 : 10,
        })
      : null;

    const sections = [];
    if (discKind === 'split') {
      sections.push(
        el('div', {className: 'ja-hl-section'},
          el('div', {className: 'ja-hl-section-head'},
            el('h3', null, 'Top known splicing highlights ', el('span', {className: 'ja-badge ja-badge-ref'}, fmt(knownRows.length))),
            el('p', {className: 'ja-muted'}, 'Differential splicing, isoform switches, and tissue-specific annotated junctions across human RNA-seq.'),
          ),
          createSummaryTable({
            rows: knownRows,
            mode: 'known',
            order: discOrder,
            tableState: discTables.known,
            showSymbol: true,
            onInspectJunction,
            onOpenGene,
            onOpenComparison: cid => openComparison(cid),
          }),
        ),
        el('div', {className: 'ja-hl-section'},
          el('div', {className: 'ja-hl-section-head'},
            el('h3', null, 'Top novel junction candidates ', el('span', {className: 'ja-badge ja-badge-novel'}, fmt(novelRows.length))),
            el('p', {className: 'ja-muted'}, 'Unannotated junctions supported across independent studies, high local usage, or differential contrasts.'),
          ),
          createSummaryTable({
            rows: novelRows,
            mode: 'novel',
            order: discOrder,
            tableState: discTables.novel,
            showSymbol: true,
            onInspectJunction,
            onOpenGene,
            onOpenComparison: cid => openComparison(cid),
          }),
        ),
      );
    } else {
      sections.push(
        el('div', {className: 'ja-hl-section'},
          createSummaryTable({
            rows: discKind === 'known' ? knownRows : novelRows,
            mode: discKind,
            order: discOrder,
            tableState: discTables[discKind],
            showSymbol: true,
            onInspectJunction,
            onOpenGene,
            onOpenComparison: cid => openComparison(cid),
          }),
        ),
      );
    }

    const typed = discFilter.trim();
    const noMatch = typed && allRows.length && !filtered.length
      ? el('div', {className: 'ja-alert ja-alert-info'},
          `None of the ${fmt(allRows.length)} loaded rows match “${typed}”. This box searches the loaded rows only.`,
          onOpenGene ? el('button', {type: 'button', className: 'ja-link', onClick: () => onOpenGene(typed)}, `Search ${typed} as a gene →`) : null,
        )
      : null;
    const results = el('div', {className: 'ja-hl-local-results'}, noMatch, vPlot, ...(noMatch ? [] : sections));
    if (resultsOnly && updateLocalResults(bodyEl, results, countText, splitText)) return;
    bodyEl.replaceChildren(
      el('section', {className: 'ja-card-surface'},
        el('div', {className: 'ja-bar'},
          el('div', null,
            el('h2', null, 'Genome-wide splicing discovery'),
            el('p', {className: 'ja-muted'}, 'Explore top-ranked nuclear splicing events across the human genome without needing a starting gene.'),
            el('a', {className: 'ja-pill-link', href: '?assembly=GRCh38&q=chrM%3A1-1000&mode=contained&tab=overview'}, 'Mitochondrial split reads ↗'),
          ),
        ),
        discData.headline_model ? wholeFilters() : null,
        controls,
        rankingNote(discData, discOrder),
        el('p', {className: 'ja-muted', dataset: {resultCount: '1'}}, countText),
        moreFilters(discAdvanced, Boolean(discBadge) + Boolean(discTier),
          el('div', {className: 'ja-hl-controls'},
            tierSelect(discData, discTier, next => { discTier = next; changeDiscover(); }),
            rowLimit(discLimit, next => { discLimit = next; changeDiscover(); }),
          ),
          renderBadgeFilterBar(discBadge, countsMap, next => { discBadge = next; changeDiscover(); },
            discData.headline_model ? [...BADGES, ...HEADLINE_BADGES] : hasTiers(discData) ? [...BADGES, ...ATLAS2_BADGES] : BADGES)),
        discBadge && !discData.complete ? el('p', {className: 'ja-muted'}, 'Badge filters search the genome-wide shortlist and can miss lower-ranked junctions. Open a gene to filter all of its junctions.') : null,
        results,
      ),
    );
  }

  function wholeFilters() {
    const field = (name, label, props) => el('label', null, label, el('input', {name, value: discWhole[name], ...props}));
    const active = Object.values(discWhole).some(Boolean);
    return el('form', {
      className: 'ja-hl-controls ja-whole-filters', 'aria-label': 'Search the whole genome',
      onSubmit: event => {
        event.preventDefault();
        const values = new FormData(event.target);
        discWhole = Object.fromEntries(Object.keys(discWhole).map(name => [name, String(values.get(name) || '').trim()]));
        changeDiscover();
      },
    },
      field('genes', 'Genes', {type: 'search', maxLength: 4000, placeholder: 'Paste up to 200 symbols'}),
      field('group', 'Tissue or disease', {type: 'search', maxLength: 96, placeholder: 'glioma, retina…'}),
      field('min_group', 'Samples per group ≥', {type: 'number', min: 1, max: 10000, step: 1}),
      el('button', {type: 'submit', className: 'ja-btn-soft'}, 'Search genome'),
      active ? el('button', {type: 'button', className: 'ja-link', onClick: () => {
        discWhole = {genes: '', group: '', min_group: ''};
        changeDiscover();
      }}, 'Clear') : null);
  }

  async function loadDiscover() {
    discCtrl?.abort();
    const request = new AbortController();
    discCtrl = request;
    discData = null;
    discError = null;
    if (mode === 'discover') renderDiscover();
    try {
      const data = await fetchClasses(api, discParams(), discKind === 'split', request.signal);
      if (discCtrl !== request || request.signal.aborted) return;
      meta = {available: data.available, analysis: data.analysis, reference: data.reference, headline_model: data.headline_model || null};
      discData = data;
      renderHeader();
      if (mode === 'discover') renderDiscover();
    } catch (err) {
      if (err.name === 'AbortError' || discCtrl !== request) return;
      discError = err;
      if (mode === 'discover') renderDiscover();
    } finally {
      if (discCtrl === request) discCtrl = null;
    }
  }

  // ---- Comparisons view (Registry + Selected Comparison) ----
  function renderRegistryCard() {
    const allRows = regData?.rows || [];
    const paged = hasTiers(meta);
    const sources = paged ? regData?.facets?.source || [] : [...new Set(allRows.map(r => r.source).filter(Boolean))].sort();
    const designs = [...new Set(allRows.map(r => r.design).filter(Boolean))].sort();
    if (!paged && !sources.includes(regSource)) regSource = 'all';
    if (!paged && !designs.includes(regDesign)) regDesign = 'all';

    let rows = paged ? allRows : allRows.filter(r => {
      if (regSource !== 'all' && r.source !== regSource) return false;
      if (regDesign !== 'all' && r.design !== regDesign) return false;
      return true;
    });
    const getters = {
      cid: r => (r.cid || '').toLowerCase(),
      study: r => (r.study || '').toLowerCase(),
      contrast: r => `${r.arm_a || ''} vs ${r.arm_b || ''}`.toLowerCase(),
      method: r => (r.method || '').toLowerCase(),
      design: r => (r.design || '').toLowerCase(),
      source: r => (r.source || '').toLowerCase(),
      results: r => r.results,
    };
    if (!paged) rows = sortLocal(rows, regSort, getters);

    const searchRegistry = debounce(() => {
      regPage = 1;
      onStateChange?.({tab: 'comparisons', cid: activeCid, search: regQuery.trim(), replace: true});
      loadRegistry();
    }, 220);
    const searchInput = el('input', {
      type: 'search',
      className: 'ja-hl-reg-search',
      dataset: {focusKey: 'registry-search'},
      value: regQuery,
      maxLength: 128,
      placeholder: 'Search study, tissue, arm, method, design, or comparison ID…',
      'aria-label': 'Search precomputed comparisons',
      onCompositionStart: () => { regComposing = true; },
      onCompositionEnd: e => {
        regComposing = false;
        regQuery = e.target.value;
        searchRegistry();
      },
      onInput: e => {
        regQuery = e.target.value;
        if (!e.isComposing) searchRegistry();
      },
    });

    const cols = [
      {label: 'Contrast (Arm A vs Arm B)', sort: 'contrast', first: 'asc', align: 'left'},
      {label: 'Study & field', sort: 'study', first: 'asc', align: 'left'},
      {label: 'Method', sort: 'method', first: 'asc', align: 'left'},
      {label: 'Unit / design', sort: 'design', first: 'asc', align: 'left'},
      {label: 'Source', sort: 'source', first: 'asc', align: 'left'},
      {label: 'Results', sort: 'results'},
      ...(paged ? [{label: 'Tested', sort: 'tested'}, {label: 'Large effects', sort: 'large_effects'}] : []),
    ];

    const tbody = el('tbody', null, ...rows.map(r =>
      el('tr', {
        className: r.cid === activeCid ? 'ja-active' : '',
        dataset: {k: r.cid},
        onClick: () => openComparison(r.cid),
      },
      el('td', {className: 'ja-left'},
        el('button', {type: 'button', className: 'ja-link'}, `${r.arm_a || 'Arm A'} vs ${r.arm_b || 'Arm B'}`),
        el('small', {className: 'ja-muted ja-mono ja-hl-block-sub'}, r.cid),
      ),
      el('td', {className: 'ja-left'},
        el('strong', {className: 'ja-mono'}, r.study || '—'),
        r.field ? el('small', {className: 'ja-muted ja-hl-block-sub'}, r.field) : null,
      ),
      el('td', {className: 'ja-left'}, r.method || '—', r.eligibility_note ? el('small', {className: 'ja-muted ja-hl-block-sub'}, r.eligibility_note) : null),
      el('td', {className: 'ja-left'}, [r.unit, r.design].filter(Boolean).join(' · ') || '—',
        r.n_a_units != null ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `${fmt(r.n_a_units)} / ${fmt(r.n_b_units)} eligible units`) : null),
      el('td', {className: 'ja-left'}, r.source ? el('span', {className: 'ja-badge ja-badge-subtle'}, r.source) : '—'),
      el('td', null, el('strong', null, fmt(r.results))),
      paged ? el('td', null, fmt(r.tested)) : null,
      paged ? el('td', null, fmt(r.large_effects)) : null,
      ),
    ));

    const registryError = regError ? el('div') : null;
    if (registryError) renderFailure(registryError, regError);
    const tableBody = registryError || (!regData
      ? el('p', {className: 'ja-loading-inline'}, 'Searching comparison registry…')
      : !rows.length
        ? el('div', {className: 'ja-empty-card'}, 'No comparisons match your search.')
        : el('div', {className: 'ja-scroll ja-hl-reg-scroll'},
            el('table', {className: 'ja-table ja-hl-table'},
              sortableHead(cols, regSort, next => {
                regSort = next || '-results';
                if (paged) { regPage = 1; loadRegistry(); }
                else renderComparisons({comparison: false});
              }),
              tbody,
            ),
          ));

    const pager = el('div');
    if (paged && regData) renderPager(pager, regData.total, regData.page, regData.page_size, next => { regPage = next; loadRegistry(); });
    const facet = (label, values, chosen, change) => !values?.length ? null : el('label', null, label, el('select', {
      'aria-label': label,
      onChange: e => { change(e.target.value); regPage = 1; loadRegistry(); },
    }, el('option', {value: ''}, 'All'), ...values.map(v => el('option', {value: v, selected: v === chosen}, v))));

    return el('section', {className: 'ja-card-surface ja-hl-registry-card'},
      el('div', {className: 'ja-bar'},
        el('div', null,
          el('h2', null, 'Comparison registry', regData ? el('span', {className: 'ja-badge ja-badge-subtle ja-hl-title-cnt'}, fmt(paged ? regData.total : rows.length)) : null),
          el('p', {className: 'ja-muted'}, 'Search tissue, cancer-type, treatment, and disease contrasts. Select a comparison to inspect its indexed junction effects.'),
        ),
        el('div', {className: 'ja-action-group'},
          el('a', {
            className: 'ja-pill-link',
            href: highlightsTsvUrl(api, registryParams()),
          }, paged ? 'Export this page TSV' : 'Export returned registry rows TSV'),
          activeCid
            ? el('button', {
                type: 'button',
                className: 'ja-btn-ghost ja-btn-xs',
                onClick: () => { registryCollapsed = !registryCollapsed; renderComparisons({comparison: false}); },
              }, registryCollapsed ? 'Show registry' : 'Hide registry')
            : null,
        ),
      ),
      registryCollapsed && activeCid
        ? null
        : [
            el('div', {className: 'ja-hl-controls'},
              el('label', {className: 'ja-grow'}, 'Search comparisons', searchInput),
              paged ? facet('Source', sources, regSource, next => { regSource = next || 'all'; }) : sources.length > 1
                ? el('label', null, 'Source', el('select', {
                    onChange: e => { regSource = e.target.value; renderComparisons({comparison: false}); },
                  }, el('option', {value: 'all'}, 'All sources'), ...sources.map(s => el('option', {value: s, selected: s === regSource}, s))))
                : null,
              !paged && designs.length > 1
                ? el('label', null, 'Design', el('select', {
                    onChange: e => { regDesign = e.target.value; renderComparisons({comparison: false}); },
                  }, el('option', {value: 'all'}, 'All designs'), ...designs.map(d => el('option', {value: d, selected: d === regDesign}, d))))
                : null,
              paged ? facet('Method', regData?.facets?.method, regMethod, next => { regMethod = next; }) : null,
              paged ? facet('Strategy', regData?.facets?.strategy, regStrategy, next => { regStrategy = next; }) : null,
              paged ? el('label', {className: 'ja-check'}, el('input', {type: 'checkbox', checked: regWithResults,
                onChange: e => { regWithResults = e.target.checked; regPage = 1; loadRegistry(); }}), 'Has indexed effects') : null,
            ),
            !paged && allRows.length === LOCUS_PREVIEW_LIMIT
              ? el('p', {className: 'ja-muted'}, `Source and design filters apply to the first ${fmt(LOCUS_PREVIEW_LIMIT)} search matches. Refine the search to narrow the results.`)
              : null,
            regData?.linked_names?.length ? el('p', {className: 'ja-muted'}, `Also searched other names of the same gene: ${regData.linked_names.join(', ')}.`) : null,
            tableBody,
            pager,
          ],
    );
  }

  function renderComparisonResultsCard(resultsOnly = false) {
    if (!activeCid) return null;
    const closeButton = el('button', {
      type: 'button',
      className: 'ja-btn-ghost ja-btn-xs',
      onClick: () => closeComparison(),
    }, 'Close comparison');
    if (cmpError) {
      const failure = el('div');
      renderFailure(failure, cmpError);
      return el('section', {className: 'ja-card-surface ja-hl-cmp-card'}, failure, closeButton);
    }
    if (!cmpData) {
      return el('section', {className: 'ja-card-surface'},
        el('p', {className: 'ja-loading-inline'}, `Loading junction effects for comparison ${activeCid}…`), closeButton);
    }
    const def = cmpData.definition;
    if (!def) {
      return el('section', {className: 'ja-card-surface ja-hl-cmp-card'},
        el('div', {className: 'ja-empty-card'}, `Comparison ${activeCid} was not found.`), closeButton);
    }
    const allRows = cmpData.rows || [];
    const term = cmpFilter.trim().toLowerCase();
    const filtered = allRows.filter(r => {
      if (cmpGeneFilter && (r.symbol || '') !== cmpGeneFilter) return false;
      if (term && !`${hlKey(r)} ${r.symbol || ''} ${badgeText(r)} ${r.site_class || ''}`.toLowerCase().includes(term)) return false;
      return true;
    });
    const knownRows = filtered.filter(r => r.known);
    const novelRows = filtered.filter(r => !r.known);
    const splitText = `Split (${fmt(knownRows.length)} known · ${fmt(novelRows.length)} novel)`;
    const countText = `${fmt(filtered.length)} shown of ${fmt(allRows.length)} returned (limit ${fmt(cmpLimit)}${cmpKind === 'split' ? ' per class' : ''})`;
    const countsMap = badgeCounts(allRows);

    // Top genes in this comparison
    const geneCounts = new Map();
    for (const r of allRows) {
      if (!r.symbol) continue;
      geneCounts.set(r.symbol, (geneCounts.get(r.symbol) || 0) + 1);
    }
    const topGenes = [...geneCounts.entries()].sort((a, b) => b[1] - a[1]).slice(0, 12);

    const exports = exportLinks(api, {
      view: 'comparison', cid: activeCid, badge: cmpBadge, tier: cmpTier, order: cmpOrder, limit: cmpLimit,
    }, cmpKind);

    const defHeader = el('div', {className: 'ja-hl-def-banner'},
          el('div', {className: 'ja-hl-def-main'},
            el('h2', null, `${def.arm_a || 'Arm A'} vs ${def.arm_b || 'Arm B'}`),
            el('div', {className: 'ja-meta-row'},
              el('code', {className: 'ja-meta-chip'}, def.cid),
              def.study ? el('span', {className: 'ja-meta-chip'}, def.study) : null,
              def.field ? el('span', {className: 'ja-meta-chip'}, `Field: ${def.field}`) : null,
              def.method ? el('span', {className: 'ja-meta-chip'}, def.method) : null,
              def.unit ? el('span', {className: 'ja-meta-chip'}, `Unit: ${def.unit}`) : null,
              def.design ? el('span', {className: 'ja-meta-chip'}, def.design) : null,
              def.source ? el('span', {className: 'ja-meta-chip'}, def.source) : null,
              def.results != null ? el('span', {className: 'ja-meta-chip'}, `${fmt(def.results)} indexed effects`) : null,
              def.tested != null ? el('span', {className: 'ja-meta-chip'}, `${fmt(def.tested)} tests`) : null,
              def.n_a_units != null ? el('span', {className: 'ja-meta-chip'}, `${fmt(def.n_a_units)} / ${fmt(def.n_b_units)} eligible units`) : null,
              def.n_matched > 0 ? el('span', {className: 'ja-meta-chip'}, `${fmt(def.n_matched)} matched units`) : null,
            ),
            def.eligibility_note ? el('p', {className: 'ja-muted'}, def.eligibility_note) : null,
            hasTiers(cmpData) ? el('p', {className: 'ja-muted'}, ATLAS2_STATISTICS) : null,
          ),
          el('div', {className: 'ja-action-group'},
            ...exports,
            closeButton,
          ),
        );

    const kindSeg = el(
      'div',
      {className: 'ja-seg', role: 'group', 'aria-label': 'Known or novel comparison split'},
      ...[
        ['split', splitText],
        ['known', 'Known only'],
        ['novel', 'Novel only'],
      ].map(([val, lbl]) =>
        el('button', {
          type: 'button',
          className: 'ja-seg-btn',
          dataset: val === 'split' ? {splitCount: '1'} : undefined,
          'aria-pressed': String(cmpKind === val),
          onClick: () => {
            if (cmpKind === val) return;
            cmpKind = val;
            if (val === 'known' && cmpBadge === 'Unannotated') cmpBadge = '';
            loadComparison(activeCid);
          },
        }, lbl),
      ),
    );

    const controls = el(
      'div',
      {className: 'ja-hl-controls'},
      kindSeg,
      el('label', null, 'Order by', el('select', {
        'aria-label': 'Order by',
        onChange: e => { cmpOrder = e.target.value; loadComparison(activeCid); },
      }, ...Object.entries(rankingOrders(cmpData, true)).map(([k, lbl]) => el('option', {value: k, selected: k === cmpOrder}, lbl)))),
      el('label', {className: 'ja-hl-search-lbl'}, 'Filter rows', el('input', {
        type: 'search',
        className: 'ja-inline-search',
        dataset: {focusKey: 'cmp-filter'},
        value: cmpFilter,
        placeholder: 'Gene, coordinates, badge…',
        onInput: e => {
          cmpFilter = e.target.value;
          if (!e.isComposing) renderComparisonLocal();
        },
      })),
      el('label', {className: 'ja-check ja-hl-check'},
        el('input', {type: 'checkbox', checked: cmpVolcano, onChange: e => {
          cmpVolcano = e.target.checked;
          renderComparisonResultsCard(true);
        }}),
        'Volcano plot',
      ),
    );

    const geneBar = topGenes.length
      ? el('div', {className: 'ja-hl-gene-strip'},
          el('span', {className: 'ja-muted'}, 'Most frequent genes in returned rows'),
          cmpGeneFilter
            ? el('button', {
                type: 'button',
                className: 'ja-hl-filter-chip',
            onClick: () => { cmpGeneFilter = ''; renderComparisons({registry: false}); },
              }, 'All genes')
            : null,
          ...topGenes.map(([sym, cnt]) =>
            el('button', {
              type: 'button',
              className: 'ja-hl-filter-chip',
              'aria-pressed': String(cmpGeneFilter === sym),
              onClick: () => {
                cmpGeneFilter = cmpGeneFilter === sym ? '' : sym;
                renderComparisons({registry: false});
              },
            }, sym, el('span', {className: 'ja-hl-chip-count'}, fmt(cnt))),
          ),
        )
      : null;

    const vPlot = cmpVolcano && filtered.some(r => r.delta != null)
      ? volcanoPlot(filtered, {
          title: `Volcano plot · ${def ? `${def.arm_a} vs ${def.arm_b}` : activeCid}`,
          subtitle: `From up to ${fmt(cmpLimit)} returned rows · Δ is ${def.arm_a || 'Arm A'} minus ${def.arm_b || 'Arm B'}`,
          onSelect: onInspectJunction,
          filename: `junctionatlas-comparison-${activeCid.replace(/[^A-Za-z0-9_.-]+/g, '_')}.svg`,
          height: 315,
          materialPp: hasTiers(cmpData) ? 5 : 10,
        })
      : null;

    const sections = [];
    if (cmpKind === 'split') {
      sections.push(
        el('div', {className: 'ja-hl-section'},
          el('div', {className: 'ja-hl-section-head'},
            el('h3', null, 'Known junction effects ', el('span', {className: 'ja-badge ja-badge-ref'}, fmt(knownRows.length))),
          ),
          createSummaryTable({rows: knownRows, mode: 'comparison', comparison: def, tableState: cmpTables.known, showSymbol: true, onInspectJunction, onOpenGene}),
        ),
        el('div', {className: 'ja-hl-section'},
          el('div', {className: 'ja-hl-section-head'},
            el('h3', null, 'Novel junction effects ', el('span', {className: 'ja-badge ja-badge-novel'}, fmt(novelRows.length))),
          ),
          createSummaryTable({rows: novelRows, mode: 'comparison', comparison: def, tableState: cmpTables.novel, showSymbol: true, onInspectJunction, onOpenGene}),
        ),
      );
    } else {
      sections.push(
        el('div', {className: 'ja-hl-section'},
          createSummaryTable({
            rows: cmpKind === 'known' ? knownRows : novelRows,
            mode: 'comparison',
            comparison: def,
            tableState: cmpTables[cmpKind],
            showSymbol: true,
            onInspectJunction,
            onOpenGene,
          }),
        ),
      );
    }

    const results = el('div', {className: 'ja-hl-local-results'}, vPlot, ...sections);
    if (resultsOnly && updateLocalResults(comparisonSlot, results, countText, splitText)) return;
    return el('section', {className: 'ja-card-surface ja-hl-cmp-card'},
      defHeader,
      controls,
      el('p', {className: 'ja-muted', dataset: {resultCount: '1'}}, countText),
      moreFilters(cmpAdvanced, Boolean(cmpBadge) + Boolean(cmpTier),
        el('div', {className: 'ja-hl-controls'},
          tierSelect(cmpData, cmpTier, next => { cmpTier = next; loadComparison(activeCid); }),
          rowLimit(cmpLimit, next => { cmpLimit = next; loadComparison(activeCid); }),
        ),
        renderBadgeFilterBar(cmpBadge, countsMap, next => { cmpBadge = next; loadComparison(activeCid); },
          ['Differential', 'Switch', ...(cmpKind === 'known' ? [] : ['Unannotated']), ...(hasTiers(cmpData) ? ATLAS2_BADGES : [])])),
      geneBar,
      results,
    );
  }

  function renderComparisons({registry = true, comparison = true} = {}) {
    if (!bodyEl.contains(registrySlot)) bodyEl.replaceChildren(registrySlot, comparisonSlot);
    withPreservedFocus(bodyEl, () => {
      if (registry) {
        const scroll = registrySlot.querySelector('.ja-hl-reg-scroll')?.scrollTop ?? 0;
        registrySlot.replaceChildren(renderRegistryCard());
        const scrollBox = registrySlot.querySelector('.ja-hl-reg-scroll');
        if (scrollBox) scrollBox.scrollTop = scroll;
      }
      if (comparison) {
        const card = renderComparisonResultsCard();
        comparisonSlot.replaceChildren(...(card ? [card] : []));
        comparisonSlot.hidden = !card;
      }
    });
  }

  function registryParams() {
    const paged = hasTiers(meta);
    return {
      view: 'registry', q: regQuery.trim(), limit: paged ? TABLE_PAGE_SIZE : LOCUS_PREVIEW_LIMIT,
      ...(paged ? {
        page: regPage, source: regSource === 'all' ? '' : regSource, method: regMethod,
        strategy: regStrategy, with_results: regWithResults ? 'yes' : '', registry_sort: regSort,
      } : {}),
    };
  }

  async function loadRegistry() {
    regCtrl?.abort();
    const request = new AbortController();
    regCtrl = request;
    regError = null;
    const params = registryParams();
    const query = JSON.stringify(params);
    try {
      const data = await fetchHighlights(api, params, request.signal);
      if (regCtrl !== request || request.signal.aborted || query !== JSON.stringify(registryParams())) return;
      const upgraded = hasTiers(data) && !hasTiers(meta);
      meta = {available: data.available, analysis: data.analysis, reference: data.reference};
      if (upgraded) { loadRegistry(); return; }
      regData = data;
      renderHeader();
      if (mode === 'comparisons' && !regComposing) renderComparisons({comparison: false});
    } catch (err) {
      if (err.name === 'AbortError' || regCtrl !== request || query !== JSON.stringify(registryParams())) return;
      regError = err;
      if (mode === 'comparisons' && !regComposing) renderComparisons({comparison: false});
    } finally {
      if (regCtrl === request) regCtrl = null;
    }
  }

  async function loadComparison(cid) {
    if (!cid) return;
    cmpCtrl?.abort();
    const request = new AbortController();
    cmpCtrl = request;
    cmpData = null;
    cmpError = null;
    if (mode === 'comparisons') renderComparisons({registry: false});
    try {
      const data = await fetchClasses(api, {
        view: 'comparison',
        cid,
        kind: cmpKind === 'split' ? '' : cmpKind,
        badge: cmpBadge,
        tier: cmpTier,
        order: cmpOrder,
        limit: cmpLimit,
      }, cmpKind === 'split', request.signal);
      if (cmpCtrl !== request || request.signal.aborted || cid !== activeCid) return;
      meta = {available: data.available, analysis: data.analysis, reference: data.reference, headline_model: data.headline_model ?? meta.headline_model ?? null};
      cmpData = data;
      renderHeader();
      if (mode === 'comparisons') renderComparisons({registry: false});
    } catch (err) {
      if (err.name === 'AbortError' || cmpCtrl !== request || cid !== activeCid) return;
      cmpError = err;
      if (mode === 'comparisons') renderComparisons({registry: false});
    } finally {
      if (cmpCtrl === request) cmpCtrl = null;
    }
  }

  function closeComparison(remember = true) {
    cmpCtrl?.abort();
    cmpCtrl = null;
    activeCid = '';
    cmpData = null;
    cmpError = null;
    registryCollapsed = false;
    if (remember !== false) onStateChange?.({tab: 'comparisons', cid: ''});
    renderComparisons();
  }

  function openComparison(cid, {remember = true, force = false} = {}) {
    mode = 'comparisons';
    const changed = activeCid !== cid;
    if (changed) {
      activeCid = cid;
      cmpData = null;
      cmpError = null;
      cmpGeneFilter = '';
      cmpFilter = '';
      cmpBadge = '';
      cmpTier = '';
      cmpTables = {known: {}, novel: {}};
    }
    registryCollapsed = true;
    if (remember) onStateChange?.({tab: 'comparisons', cid});
    render();
    if ((!regData && !regCtrl) || force) loadRegistry();
    if (changed || force || (!cmpData && !cmpCtrl)) loadComparison(cid);
  }

  function render() {
    renderHeader();
    if (mode === 'discover') renderDiscover();
    else renderComparisons();
    if (!container.contains(headerBar)) {
      container.replaceChildren(headerBar, bodyEl);
    }
  }

  return {
    open(nextMode = 'discover', options = {}) {
      if (options.meta) meta = options.meta;
      if (options.locusLabel !== undefined) locusLabel = options.locusLabel;
      mode = nextMode === 'comparisons' ? 'comparisons' : 'discover';
      if (mode === 'discover' && options.discover) restoreDiscover(options.discover);
      container.hidden = false;
      if (mode === 'comparisons' && options.search !== undefined && options.search !== regQuery) {
        regQuery = options.search;
        regPage = 1;
        regData = null;
        regCtrl?.abort();
        regCtrl = null;
      }
      if (mode === 'comparisons' && options.cid) {
        openComparison(options.cid, {remember: false, force: options.force});
        return;
      }
      if (mode === 'comparisons') closeComparison(false);
      render();
      if (mode === 'discover') {
        if ((!discData && !discCtrl) || options.force) loadDiscover();
      } else {
        if ((!regData && !regCtrl) || options.force) loadRegistry();
      }
    },
    openComparison(cid, options = {}) {
      if (options.meta) meta = options.meta;
      if (options.locusLabel !== undefined) locusLabel = options.locusLabel;
      container.hidden = false;
      openComparison(cid, options);
    },
    setLocusLabel(label) {
      locusLabel = label || '';
      if (!container.hidden) renderHeader();
    },
    close() {
      container.hidden = true;
      regComposing = false;
    },
    isOpen() {
      return !container.hidden;
    },
  };
}
