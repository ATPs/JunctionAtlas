// The browser never computes discovery ranks. Every request carries the active cohort.
import {
  cohortFilters,
  labelCohorts,
  copyText,
  debounce,
  deltaLabel,
  detectionCell,
  downloadGroup,
  downloadSvg,
  el,
  fmt,
  fmtFrac,
  fmtSpan,
  motifBadge,
  isMitochondrial,
  pct,
  pctWidth,
  plotPalette,
  populateSelect,
  pos,
  refBadge,
  renderFailure,
  renderPager,
  scrollableTable,
  sortableHead,
  topStudyCell,
} from './dom.js';
import {sampleFinder} from './finder.js';
import {comparisonView} from './compare.js';
import {candidatePreview, novelBrowser} from './novel.js';
import {junctionFigure, junctionBounds, EVIDENCE_COLORS, runsTable, tissueTable, usageStrip} from './evidence.js';
import {drawTracks, trackBounds, TRACK_COLORS} from './tracks.js';
import {fitWindow, regionSelection, viewportControls} from './zoom.js';
import {transcriptStudio} from './transcripts.js';
import {flankTool} from './flanks.js';
import {junctionPage} from './junction.js';
import {renderHome} from './home.js';
import {shortlistPage, starButton, syncShortlist} from './shortlist.js';
import {loadTopics, matchTopics, topicsPage} from './topics.js';
import {diseasesPage, loadDiseases, matchDiseases} from './diseases.js';
import {renderStart} from './start.js';
import {renderJunctionFindings} from './junction-findings.js';
import {
  ATLAS3_ORDERS,
  ATLAS2_ORDERS,
  ORDERS,
  MAX_HIGHLIGHT_SPAN,
  badgeList,
  fetchHighlights,
  fmtArmSizes,
  fmtDelta,
  fmtPval,
  hlKey,
  isHighlighted,
  parseBadges,
  probeHighlights,
} from './highlights-api.js';
import {
  createGlobalExplorer,
  createLocusHighlightsPanel,
  renderEvidenceHighlights,
  renderLocusHighlightsStrip,
} from './highlights.js';

const $ = id => document.getElementById('ja-' + id);
const form = $('form');
const field = name => form.elements.namedItem(name);
const rootEl = document.getElementById('ja');
const api = rootEl.dataset.root + 'api/v1/';
const isoformUrl = rootEl.dataset.isoform || `${rootEl.dataset.root}isoform/`;
const projectFields = ['cancer_type', 'cell_line', 'tissue', 'study'];
const names = {
  bulk: 'SRA bulk',
  smartseq: 'SRA Smart-seq',
  ccle: 'CCLE within SRA',
  gtex: 'GTEx',
};
const builds = {
  GRCh38: {
    label: 'Human · GRCh38 / GENCODE v50',
    gene: 'STMN2',
    compare: 'gtex',
    placeholder: 'STMN2, ENSG00000104435 or chr8:79613938-79615701 (+)',
  },
  GRCm39: {
    label: 'Mouse · GRCm39 / GENCODE M39',
    gene: 'Stmn2',
    compare: 'smartseq',
    placeholder: 'Stmn2, Trp53 or mm39 coordinates (chr3:8610806-8619851 (+))',
  },
  GRCm38: {
    label: 'Mouse · GRCm38 / GENCODE M25',
    gene: 'Stmn2',
    compare: 'smartseq',
    placeholder: 'Stmn2, Trp53 or mm10 coordinates (chr3:8545746-8554791 (+))',
  },
};

const queries = new Map();
let state = null;
let active = null;
let view = null;
let detailPage = [1, 1];
let studyDetail = null;
let currentTab = 'overview';

async function request(path, params, slot = path) {
  queries.get(slot)?.abort();
  const controller = new AbortController();
  queries.set(slot, controller);
  params = {assembly: field('assembly').value, ...params};
  const res = await fetch(`${api}${path}/?${new URLSearchParams(params)}`, {signal: controller.signal});
  if (res.redirected || !res.headers.get('content-type')?.includes('application/json')) {
    throw new Error('This session may have expired. Reload the page and sign in again.');
  }
  const json = await res.json();
  controller.signal.throwIfAborted();
  if (!res.ok) throw Object.assign(new Error(json.error || 'Query failed.'), {choices: json.choices, code: json.code});
  labelCohorts(json, params, names);
  return json;
}

function browseUrl(cohort, kind, project, extras = {}) {
  const params = new URLSearchParams({
    assembly: field('assembly').value,
    collection: kind === 'cell_line' ? 'ccle:cell_line' : `${cohort}:${kind}`,
    q: field('q').value.trim(),
    ...extras,
  });
  if (project) {
    params.set('project', project);
    if (project.length <= 160) params.set('text', project);
  }
  return `${rootEl.dataset.browse}?${params}`;
}

function renderGroups(data) {
  const q = data.query;
  const kind = projectFields.find(key => q[key]) || data.cohorts[0].group_field;
  const project = q[kind] && !q[kind].includes('|') ? q[kind] : '';
  const manual = q.rail_ids || q.rail_ids2;
  const editable = q.rail_ids && q[kind] && (!q.rail_ids2 || (q.compare === q.cohort && q[kind + '2']));
  const groupedProjects = !manual && (q.compare || q[kind]?.includes('|')) && data.cohorts.every(group =>
    Object.keys(group.filters).length === 1 && (!group.filters.cell_line || group.cohort === 'ccle'));
  const extra = {};
  if (editable) {
    for (const key of ['rail_ids', 'rail_ids2', 'name_a', 'name_b', kind, kind + '2']) {
      if (q[key]) extra[key] = q[key];
    }
    if (q.origin === 'b') {
      extra.rail_ids2 = extra.rail_ids;
      extra[kind + '2'] = extra[kind];
      delete extra[kind];
      if (extra.name_a) extra.name_b = extra.name_a;
      delete extra.name_a;
      delete extra.rail_ids;
    }
  } else if (groupedProjects) {
    data.cohorts.forEach((group, i) => {
      const [key, values] = Object.entries(group.filters)[0];
      extra[i ? 'projects_b' : 'projects_a'] = group.cohort + ':' + key + '|' + values.join('|');
    });
  }
  const browse = $('browse-runs');
  const sameProject = !q.rail_ids2 || q[kind + '2'] === project;
  browse.href = browseUrl(q.cohort, kind, sameProject && !groupedProjects ? project : '', extra);
  browse.textContent = editable ? 'Edit run groups' : groupedProjects ? 'Edit project groups' : 'Choose projects & runs';
  const headBrowse = rootEl.querySelector('.ja-head a[data-browse-link]');
  if (headBrowse) headBrowse.href = browse.href;
  const either = q.rank === 'either' && ['overview', 'junctions', 'compare'].includes(currentTab);
  $('min-runs-label').textContent = either ? 'Either group ≥' : q.cohort === 'gtex' ? 'Records ≥' : 'Runs ≥';
  const summary = $('group-summary');
  summary.hidden = !manual && !either;
  summary.replaceChildren();
  if (summary.hidden) return;
  for (const [i, group] of data.cohorts.entries()) {
    const scope = projectFields.map(key => q[key + (i ? '2' : '')]).filter(Boolean).join(' · ');
    const unit = group.cohort === 'gtex' ? 'record' : 'run';
    summary.append(el('span', {className: 'ja-group-label', dataset: {group: i || q.origin === 'b' ? 'b' : 'a'}},
      el('strong', null, group.displayName),
      ` · ${fmt(group.eligible)} ${unit}${group.eligible === 1 ? '' : 's'}`,
      scope ? ` · ${scope.replaceAll('|', ', ')}` : '',
    ));
  }
  if (either && data.cohorts.length === 2 && q.mode !== 'exact') {
    summary.append(el('span', {className: 'ja-muted'},
      'Ranked by absolute detection difference (A − B). Rates are descriptive and can vary with sequencing depth.'));
  }
}

function setTabBadge(tabName, count) {
  const badge = document.querySelector(`#ja [data-tab="${tabName}"] .ja-tab-badge`);
  if (!badge) return;
  if (count == null || count === 0) {
    badge.hidden = true;
    badge.textContent = '';
  } else {
    badge.hidden = false;
    badge.textContent = fmt(count);
  }
}

function setAssembly(assembly) {
  const select = field('assembly');
  const aliases = {mm10: 'GRCm38', mm39: 'GRCm39', hg38: 'GRCh38', grch38: 'GRCh38', grcm38: 'GRCm38', grcm39: 'GRCm39'};
  select.value = aliases[assembly?.toLowerCase()] || assembly || select.options[0].value;
  if (!select.value) throw new Error('Assembly unavailable. Choose an installed assembly.');
  const mouse = select.value !== 'GRCh38';
  const spec = builds[select.value];
  const options = mouse ? {bulk: names.bulk, smartseq: names.smartseq} : names;
  populateSelect(field('cohort'), options, 'bulk');
  populateSelect(field('compare'), {'': 'None', ...options}, '');
  $('reference').textContent = spec.label;
  $('projection').hidden = select.value !== 'GRCm39';
  field('q').placeholder = spec.placeholder;
  closeSuggestions();
}

// Accessible custom autocomplete combobox.
const qInput = field('q');
const suggestMenu = $('suggest-menu');
let suggestItems = [];
let suggestIndex = -1;

function closeSuggestions() {
  queries.get('suggest')?.abort();
  suggestItems = [];
  suggestIndex = -1;
  if (suggestMenu) {
    suggestMenu.hidden = true;
    suggestMenu.replaceChildren();
  }
  qInput.setAttribute('aria-expanded', 'false');
  qInput.removeAttribute('aria-activedescendant');
}

function chooseSuggestion(item) {
  const isTranscript = /^ENS(?:MUS)?T\d+(?:\.\d+)?$/i.test(item.label);
  qInput.value = isTranscript ? item.label : item.gene_id;
  if (field('mode').value !== 'auto') field('mode').value = 'auto';
  closeSuggestions();
  form.requestSubmit();
}

function highlightSuggestion(next) {
  if (!suggestItems.length) return;
  suggestIndex = (next + suggestItems.length) % suggestItems.length;
  const rows = suggestMenu.querySelectorAll('[role="option"]');
  rows.forEach((row, idx) => {
    const activeOpt = idx === suggestIndex;
    row.setAttribute('aria-selected', String(activeOpt));
    row.classList.toggle('ja-opt-active', activeOpt);
    if (activeOpt) {
      qInput.setAttribute('aria-activedescendant', row.id);
      row.scrollIntoView({block: 'nearest'});
    }
  });
}

function renderSuggestions(items) {
  suggestItems = items;
  suggestIndex = -1;
  if (!items.length || !suggestMenu) {
    closeSuggestions();
    return;
  }
  suggestMenu.replaceChildren(
    ...items.map((r, idx) => {
      const isAlias = r.label.toUpperCase() !== r.symbol.toUpperCase() && r.label !== r.gene_id;
      return el(
        'button',
        {
          type: 'button',
          id: `ja-opt-${idx}`,
          role: 'option',
          'aria-selected': 'false',
          className: 'ja-suggest-item',
          onMouseDown: e => e.preventDefault(),
          onClick: () => chooseSuggestion(r),
        },
        el(
          'span',
          {className: 'ja-suggest-main'},
          el('strong', {className: r.label.startsWith('ENS') ? 'ja-mono' : ''}, r.label),
          isAlias ? el('span', {className: 'ja-muted'}, ` → ${r.symbol}`) : null,
        ),
        el(
          'span',
          {className: 'ja-suggest-meta'},
          el('span', {className: 'ja-badge ja-badge-subtle'}, r.chrom),
          el('code', null, r.gene_id),
        ),
      );
    }),
  );
  suggestMenu.hidden = false;
  qInput.setAttribute('aria-expanded', 'true');
}

const fetchSuggestions = debounce(async () => {
  const q = qInput.value.trim();
  if (!q || isCoordinates(q)) {
    closeSuggestions();
    return;
  }
  try {
    const result = await request('suggest', {q}, 'suggest');
    if (qInput.value.trim() === q && document.activeElement === qInput) {
      renderSuggestions(result);
    }
  } catch (e) {
    if (e.name !== 'AbortError') closeSuggestions();
  }
}, 160);

qInput.addEventListener('input', () => {
  const val = qInput.value.trim();
  if (val && !/[:\s_]\d/.test(val) && field('mode').value !== 'auto') {
    field('mode').value = 'auto';
  }
  fetchSuggestions();
});

qInput.addEventListener('keydown', e => {
  if (suggestMenu?.hidden) return;
  if (e.key === 'ArrowDown') {
    e.preventDefault();
    highlightSuggestion(suggestIndex + 1);
  } else if (e.key === 'ArrowUp') {
    e.preventDefault();
    highlightSuggestion(suggestIndex < 0 ? suggestItems.length - 1 : suggestIndex - 1);
  } else if (e.key === 'Enter' && suggestIndex >= 0 && suggestItems[suggestIndex]) {
    e.preventDefault();
    chooseSuggestion(suggestItems[suggestIndex]);
  } else if (e.key === 'Escape') {
    e.preventDefault();
    closeSuggestions();
  }
});

qInput.addEventListener('blur', () => {
  setTimeout(closeSuggestions, 150);
});

field('assembly').onchange = () => {
  const assembly = field('assembly').value;
  const prior = state?.version?.assembly;
  const sameSpecies = prior && (prior === 'GRCh38') === (assembly === 'GRCh38');
  const term = field('q').value.trim();
  if (!$('home').hidden) {
    url({assembly});
    restore();
    return;
  }
  const reusable = sameSpecies && term && !term.includes(':') && !term.toUpperCase().startsWith('ENSMUST');
  url({assembly, q: reusable ? term.split('.')[0] : builds[assembly].gene});
  restore();
};

const finder = sampleFinder({
  $,
  names,
  field,
  request,
  browseUrl,
  submit,
  onFilterCount: count => setTabBadge('studies', count),
});
const studio = transcriptStudio({$, api, request});
const novel = novelBrowser({
  $,
  api,
  request,
  inspect: inspectJunction,
});

let atlasMeta = {available: false, analysis: null, reference: null};
let locusHighlights = null;
let highlightMap = new Map();
let pendingHlPreset = {};
let pendingAutoHlTab = false;
let navigationId = 0;
let highlightsProbe;
const detailHlCache = new Map();
const DISCOVER_FIELDS = ['order', 'kind', 'badge', 'tier', 'limit', 'genes', 'group', 'min_group'];
const VIEW_PARAMS = ['novel_mode', 'highlights_order', 'comparison_search', ...DISCOVER_FIELDS.map(name => `discover_${name}`)];

function viewParam(name) {
  return new URLSearchParams(location.search).get(name);
}

function regionOrder() {
  const order = viewParam('highlights_order');
  const orders = atlasMeta.analysis === 'atlas3' ? ATLAS3_ORDERS : atlasMeta.analysis === 'atlas2' ? ATLAS2_ORDERS : ORDERS;
  return Object.hasOwn(orders, order) ? order : 'rank';
}

function isHumanAssembly() {
  return field('assembly')?.value === 'GRCh38';
}

function currentLocusLabel() {
  const l = state?.location;
  if (!l) return '';
  return l.symbol || `${l.chrom}:${fmt(l.lo)}–${fmt(l.hi)}`;
}

function hasNovelRankings() {
  const loc = state?.location;
  return !isMitochondrial(state) && isHumanAssembly() && atlasMeta.available && atlasMeta.analysis === 'atlas3'
    && Boolean(loc && loc.hi - loc.lo + 1 <= MAX_HIGHLIGHT_SPAN);
}

function syncAtlasUi() {
  const activeHuman = isHumanAssembly() && atlasMeta.available;
  const nav = $('atlas-nav');
  const scopePill = $('atlas-scope');
  const hlTab = document.querySelector('#ja [data-tab="highlights"]');
  const hlToggle = $('hl-toggle-wrap');
  const hlLegend = $('lg-hl');
  // The start page and the open discovery panel have their own links to these views.
  if (nav) nav.hidden = !activeHuman || globalHub.isOpen() || !$('home').hidden;
  if (activeHuman && $('open-diseases')?.hidden) {
    loadDiseases(api).then(rows => { $('open-diseases').hidden = !rows.length; }).catch(() => {});
  }
  if (scopePill && activeHuman) {
    scopePill.textContent = atlasMeta.reference || 'GRCh38';
  }
  if (hlTab) hlTab.hidden = !activeHuman;
  if (hlToggle) hlToggle.hidden = !activeHuman || !highlightMap.size;
  if (hlLegend) hlLegend.hidden = !activeHuman || !highlightMap.size || $('show-hl')?.checked === false;
  if (state && !isMitochondrial(state) && currentTab === 'novel' && $('novel-rankings').hidden === hasNovelRankings()) {
    renderNovelTab();
  }
  if (!activeHuman) {
    globalHub.close();
    clearStart();
    if ($('locus-highlights')) {
      $('locus-highlights').hidden = true;
      $('locus-highlights').replaceChildren();
    }
    setTabBadge('highlights', 0);
  }
  syncHubButtons();
}

function syncHubButtons(activeHubMode = null) {
  const open = globalHub.isOpen();
  if ($('atlas-nav')) $('atlas-nav').hidden = open || !$('home').hidden || !isHumanAssembly() || !atlasMeta.available;
  const discBtn = $('open-discover');
  const cmpBtn = $('open-comparisons');
  if (discBtn) discBtn.setAttribute('aria-pressed', String(open && activeHubMode === 'discover'));
  if (cmpBtn) cmpBtn.setAttribute('aria-pressed', String(open && activeHubMode === 'comparisons'));
}

async function ensureHighlightsProbe(id = navigationId) {
  if (!isHumanAssembly()) {
    syncAtlasUi();
    return {available: false};
  }
  highlightsProbe ||= probeHighlights(api).finally(() => { highlightsProbe = null; });
  const info = await highlightsProbe;
  if (id !== navigationId || !isHumanAssembly()) return info;
  atlasMeta = info;
  syncAtlasUi();
  return info;
}

let junctionReturn;
function openGlobalMode(targetMode, options = {}) {
  if (!isHumanAssembly() || !atlasMeta.available) return;
  if (currentTab === 'evidence' && !globalHub.isOpen()) {
    junctionReturn = {href: location.href, state: history.state};
  }
  $('message').replaceChildren();
  $('results').hidden = true;
  $('home').hidden = true;
  closeShortlist();
  globalHub.open(targetMode, {
    meta: atlasMeta,
    locusLabel: currentTab === 'evidence' ? active?.key : currentLocusLabel(),
    cid: options.cid || '',
    search: options.search ?? viewParam('comparison_search') ?? '',
    discover: Object.fromEntries(DISCOVER_FIELDS.map(name => [name, viewParam(`discover_${name}`) || ''])),
    force: options.force,
  });
  syncHubButtons(targetMode);
  if (options.remember !== false) {
    const base = state?.query ? {...state.query} : {assembly: 'GRCh38'};
    delete base.cid;
    const next = {...base, tab: targetMode};
    if (targetMode === 'comparisons' && options.cid) next.cid = options.cid;
    if (options.search !== undefined) next.comparison_search = options.search;
    url(next, Boolean(options.replace));
  }
}

function closeGlobalHub(remember = true) {
  if (!globalHub.isOpen()) return;
  globalHub.close();
  syncHubButtons(null);
  if (state) {
    $('results').hidden = false;
    if (remember && currentTab === 'evidence' && junctionReturn) {
      history.pushState(junctionReturn.state, '', junctionReturn.href);
    } else if (remember) url({...state.query, tab: currentTab, pin: active?.key || ''});
    if (currentTab === 'overview') draw();
  }
}

// Use the same exact URL whether a junction came from a table, a plot or discovery.
// The source view belongs to this browser history entry, never to the shared link.
function inspectJunction(row) {
  if (!row) return;
  const query = state?.query || {assembly: field('assembly').value, cohort: field('cohort').value, min_reads: field('min_reads').value};
  const origin = shortlistView ? ({topics: 'Topics', diseases: 'Diseases'}[viewParam('tab')] || 'Shortlist')
    : globalHub.isOpen()
    ? (viewParam('tab') === 'discover' ? 'Genome-wide discovery' : 'Comparison browser')
    : currentTab === 'evidence' ? active?.key
    : [currentLocusLabel(), document.querySelector('.ja-tabs [aria-current]')?.firstChild?.textContent.trim()].filter(Boolean).join(' · ');
  const next = {
    assembly: query.assembly, q: hlKey(row), mode: 'exact', tab: 'evidence',
    cohort: query.cohort, compare: query.compare || '', min_reads: query.min_reads,
    ...cohortFilters(query),
  };
  history.pushState({junctionOrigin: {label: origin, source: location.search}}, '', '?' + new URLSearchParams(next));
  restore();
  rootEl.scrollIntoView({block: 'start'});
}

function openGeneFromHighlight(symbol, pinKey = '') {
  if (!symbol) return;
  globalHub.close();
  syncHubButtons(null);
  const base = state?.query ? {...state.query} : {assembly: 'GRCh38', cohort: field('cohort').value || 'bulk', min_reads: field('min_reads').value || '4'};
  delete base.cid;
  const next = {
    ...base,
    assembly: 'GRCh38',
    q: symbol,
    mode: 'auto',
    strand: '',
    page: 1,
    sort: '',
    pin: pinKey || '',
    transcript: '',
    tab: 'overview',
  };
  url(next);
  restore();
}

const locusHlPanel = createLocusHighlightsPanel($('highlights-panel'), {
  api,
  onInspectJunction: inspectJunction,
  onOpenComparison: cid => openGlobalMode('comparisons', {cid}),
  onOrderChange: order => url({...state.query, tab: 'highlights', pin: active?.key, highlights_order: order}),
});

const rankedNovel = createLocusHighlightsPanel($('novel-ranked'), {
  api,
  onInspectJunction: inspectJunction,
  onOpenComparison: cid => openGlobalMode('comparisons', {cid}),
  onlyNovel: true,
  preview: (rows, key, select) => candidatePreview(rows, key, state.models, select, inspectJunction),
  onOrderChange: order => {
    novelOrder = order;
    url({...state.query, tab: 'novel', pin: active?.key, novel_mode: order});
  },
});

let novelOrder = 'rank';
function renderNovelTab() {
  const controls = $('novel-rankings');
  const canRank = hasNovelRankings();
  controls.hidden = !canRank;
  const requested = viewParam('novel_mode');
  const live = !canRank || requested === 'live';
  if (!live) novelOrder = Object.hasOwn(ATLAS3_ORDERS, requested) ? requested : 'rank';
  if (canRank) {
    controls.replaceChildren(
      el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Candidate source'},
        ...['All human samples', 'Live cohort'].map((label, i) => el('button', {
          type: 'button', className: 'ja-seg-btn', 'aria-pressed': String(live === Boolean(i)),
          onClick: () => {
            if (live === Boolean(i)) return;
            url({...state.query, tab: 'novel', pin: active?.key, novel_mode: i ? 'live' : novelOrder});
            renderNovelTab();
            controls.querySelector('[aria-pressed="true"]').focus({preventScroll: true});
          },
        }, label))),
      live ? 'Counts and arcs use the selected samples and thresholds.'
        : 'Ranked across all human collections, independent of sample filters.',
    );
  }
  // Cohort controls must appear below the source switch, so it stays in place.
  controls.after($('observation-controls'));
  $('observation-controls').hidden = !live;
  $('novel-live').hidden = !live;
  $('novel-ranked').hidden = live;
  if (live) novel(state, active, canRank);
  else rankedNovel.open(state.location, {order: novelOrder}, null, active?.key);
}

const globalHub = createGlobalExplorer($('atlas-hub'), {
  api,
  onInspectJunction: inspectJunction,
  onOpenGene: openGeneFromHighlight,
  onClose: () => closeGlobalHub(true),
  onStateChange: ({tab: hubTab, cid, ...filters}) => {
    syncHubButtons(hubTab);
    const base = state?.query ? {...state.query} : {assembly: 'GRCh38'};
    delete base.cid;
    const next = {...base, tab: hubTab};
    if (hubTab === 'comparisons' && cid) next.cid = cid;
    if (hubTab === 'comparisons' && 'search' in filters) next.comparison_search = filters.search;
    if (hubTab === 'discover') {
      for (const name of DISCOVER_FIELDS) if (name in filters) next[`discover_${name}`] = filters[name];
    }
    url(next, Boolean(filters.replace));
  },
});

if ($('open-discover')) {
  $('open-discover').onclick = () => {
    if (globalHub.isOpen() && $('open-discover').getAttribute('aria-pressed') === 'true' && state) {
      closeGlobalHub(true);
    } else {
      openGlobalMode('discover');
    }
  };
}
if ($('open-diseases')) $('open-diseases').onclick = () => openPage({assembly: 'GRCh38', tab: 'diseases'});
if ($('open-topics')) $('open-topics').onclick = () => openPage({assembly: 'GRCh38', tab: 'topics'});
if ($('open-comparisons')) {
  $('open-comparisons').onclick = () => {
    if (globalHub.isOpen() && $('open-comparisons').getAttribute('aria-pressed') === 'true' && state) {
      closeGlobalHub(true);
    } else {
      openGlobalMode('comparisons');
    }
  };
}

function renderBriefHighlights(row) {
  const slot = $('brief-hl');
  if (!slot) return;
  const hl = row ? highlightMap.get(row.key) : null;
  if (!hl) {
    slot.replaceChildren();
    slot.hidden = true;
    return;
  }
  const badges = parseBadges(hl.badges);
  slot.hidden = false;
  slot.replaceChildren(
    el('span', {className: 'ja-hl-scope-pill'}, 'Global highlight'),
    badges.length ? badgeList(badges, {max: 4, compact: true}) : null,
    hl.delta != null
      ? el('span', {className: 'ja-badge ja-badge-subtle ja-mono'},
          [`Top Δ ${fmtDelta(hl.delta)}`, fmtArmSizes(hl), hl.adjusted != null ? `adj. P ${fmtPval(hl.adjusted)}` : ''].filter(Boolean).join(' · '))
      : null,
  );
}

// Gene pages open with a short list of reasons. Genes without an Overview show it above Highlights.
function clearStart() {
  queries.get('start')?.abort();
  for (const id of ['start', 'start-large']) renderStart($(id), null, {});
}

async function loadStart(targetState) {
  const loc = targetState.location;
  const ctrl = new AbortController();
  queries.set('start', ctrl);
  try {
    const data = await fetchHighlights(api, {
      view: 'start', chrom: loc.chrom, lo: loc.lo, hi: loc.hi,
      strand: loc.strand === '+' || loc.strand === '-' ? loc.strand : '',
    }, ctrl.signal);
    if (state !== targetState || ctrl.signal.aborted) return;
    const shown = renderStart($(targetState.cohorts ? 'start' : 'start-large'), data.rows, {
      label: currentLocusLabel(),
      onInspect: inspectJunction,
      onSeeAll: () => {
        showTab('highlights');
        $('highlights-panel').scrollIntoView({block: 'start', behavior: 'smooth'});
      },
    });
    if (shown) $('locus-highlights').hidden = true;
  } catch {
    // The older summary stays in place when this list is unavailable.
  } finally {
    if (queries.get('start') === ctrl) queries.delete('start');
  }
}

async function loadLocusHighlights(targetState) {
  queries.get('hl-region')?.abort();
  if (!targetState || targetState.version?.assembly !== 'GRCh38') return;
  const loc = targetState.location;
  if (!loc || loc.hi - loc.lo + 1 > MAX_HIGHLIGHT_SPAN) return;
  const ctrl = new AbortController();
  queries.set('hl-region', ctrl);
  try {
    const data = await fetchHighlights(api, {
      view: 'region',
      chrom: loc.chrom,
      lo: loc.lo,
      hi: loc.hi,
      strand: loc.strand === '+' || loc.strand === '-' ? loc.strand : '',
      order: isMitochondrial(targetState) ? 'support' : 'rank',
      limit: 250,
    }, ctrl.signal);
    if (state !== targetState || ctrl.signal.aborted) return;
    atlasMeta = {available: Boolean(data.available), analysis: data.analysis, reference: data.reference, headline_model: data.headline_model ?? atlasMeta.headline_model ?? null};
    locusHighlights = data.available ? data : null;
    highlightMap = new Map();
    if (data.available && !isMitochondrial(targetState)) {
      for (const row of data.rows || []) {
        if (isHighlighted(row)) highlightMap.set(hlKey(row), row);
      }
    }
    syncAtlasUi();
    if (!data.available) return;
    setTabBadge('highlights', isMitochondrial(targetState) ? data.rows.length : highlightMap.size);
    renderLocusHighlightsStrip($('locus-highlights'), data, {
      mitochondrial: isMitochondrial(targetState),
      onInspectJunction: inspectJunction,
      onOpenHighlightsTab: preset => {
        pendingHlPreset = preset || {};
        showTab('highlights');
        document.querySelector('.ja-tabs').scrollIntoView({block: 'start', behavior: 'smooth'});
      },
      onOpenComparison: cid => openGlobalMode('comparisons', {cid}),
    });
    if (data.analysis === 'atlas3' && !isMitochondrial(targetState)) loadStart(targetState);
    if (active) renderBriefHighlights(active);
    if (queries.get('hl-region') === ctrl) queries.delete('hl-region');
    if (pendingAutoHlTab && !globalHub.isOpen()) {
      pendingAutoHlTab = false;
      showTab('highlights', false);
      return;
    }
    if (currentTab === 'overview' && !globalHub.isOpen()) draw();
    if (currentTab === 'highlights' && !globalHub.isOpen()) {
      locusHlPanel.open(loc, {order: regionOrder(), ...pendingHlPreset}, data, active?.key);
      pendingHlPreset = {};
    }
  } catch (err) {
    if (err.name === 'AbortError') return;
    if (queries.get('hl-region') === ctrl) queries.delete('hl-region');
    if (state === targetState && currentTab === 'highlights' && !globalHub.isOpen()) {
      showTab('highlights', false);
    }
  } finally {
    if (queries.get('hl-region') === ctrl) queries.delete('hl-region');
  }
}

async function loadEvidenceHighlights(page, row) {
  queries.get('hl-detail')?.abort();
  if (state.version.assembly !== 'GRCh38') return;
  if (row.strand !== '+' && row.strand !== '-') {
    page.status.textContent = 'Global evidence requires a resolved strand.';
    return;
  }
  const key = row.key;
  const ctrl = new AbortController();
  queries.set('hl-detail', ctrl);
  page.status.textContent = 'Reading global evidence…';
  try {
    const data = detailHlCache.get(key) || await fetchHighlights(api, {view: 'detail', key, limit: 250}, ctrl.signal);
    if (ctrl.signal.aborted || !page.status.isConnected) return;
    if (!data.available) {
      page.status.textContent = 'Global evidence is unavailable for this release.';
      return;
    }
    atlasMeta = {available: true, analysis: data.analysis, reference: data.reference, headline_model: data.headline_model ?? atlasMeta.headline_model ?? null};
    syncAtlasUi();
    if (detailHlCache.size >= 30) detailHlCache.delete(detailHlCache.keys().next().value);
    detailHlCache.set(key, data);
    page.status.textContent = '';
    renderEvidenceHighlights(page.slots, data, {
      api, key, onInspectJunction: inspectJunction,
      onOpenComparison: cid => openGlobalMode('comparisons', {cid: String(cid)}),
    });
    if (!isMitochondrial(state)) renderJunctionFindings(page.findings, data, page.openSection);
    page.finish();
  } catch (err) {
    if (err.name === 'AbortError') return;
    page.status.replaceChildren('Could not load global evidence. ',
      el('button', {type: 'button', className: 'ja-link', onClick: () => loadEvidenceHighlights(page, row)}, 'Retry'));
  }
}

const originalTitle = document.title;
const searchToggle = $('toggle-search');
function toggleSearch(expanded) {
  searchToggle.setAttribute('aria-expanded', String(expanded));
  searchToggle.textContent = expanded ? 'Close search' : 'New search';
}
searchToggle.onclick = () => {
  const open = searchToggle.getAttribute('aria-expanded') !== 'true';
  toggleSearch(open);
  if (open) qInput.focus();
};
const controls = $('observation-controls');
const runs = $('runs');
function restoreControls() {
  tabBar.after(controls);
  $('evidence').after(runs);
}

const tabs = document.querySelectorAll('#ja [data-tab]');

function url(values, replace = false) {
  const params = new URLSearchParams();
  for (const key of VIEW_PARAMS) {
    const previous = viewParam(key);
    if (previous && !Object.hasOwn(values, key)) params.set(key, previous);
  }
  for (const [k, v] of Object.entries(values)) {
    if (v !== '' && v != null) params.set(k, v);
    else if (k === 'compare') params.set(k, '');
  }
  const entry = values.tab === 'evidence' && values.q === active?.key ? history.state : null;
  history[replace ? 'replaceState' : 'pushState'](entry, '', '?' + params);
}

function showTab(tab, remember = true, lookup = null) {
  if (remember) pendingAutoHlTab = false;
  if (globalHub.isOpen()) {
    globalHub.close();
    syncHubButtons(null);
    if (state) $('results').hidden = false;
  }
  if (isMitochondrial(state) && tab === 'novel') tab = 'junctions';
  if (tab === 'evidence' && remember && active) return inspectJunction(active);
  if (tab !== 'evidence' && ![...tabs].some(b => b.dataset.tab === tab && !b.disabled && !b.hidden)) tab = 'overview';
  const junction = tab === 'evidence' && Boolean(active);
  if (tab === 'evidence' && !junction) tab = 'junctions';
  if (junction && state.query.mode === 'exact' && state.rows.length > 1 && !state.query.pin) tab = 'junctions';
  tabBar.hidden = tab === 'evidence';
  document.querySelector('.ja-locus-banner').hidden = tabBar.hidden;
  rootEl.classList.toggle('ja-inspecting', tabBar.hidden);
  toggleSearch(false);
  document.title = originalTitle;
  restoreControls();
  // The sample controls do not affect Start here, so they follow it.
  if (tab === 'overview') $('start').after(controls);
  if (tabBar.hidden) {
    const origin = history.state?.junctionOrigin;
    const returnToSource = () => {
      history.pushState(null, '', location.pathname + origin.source);
      restore();
      rootEl.scrollIntoView({block: 'start'});
    };
    $('junction-return').replaceChildren(...(origin?.label ? [
      el('button', {type: 'button', className: 'ja-link', onClick: returnToSource}, '← Back to ' + origin.label),
    ] : []));
  }
  queries.get('comparison-usage')?.abort();
  if (tab === 'compare' && remember && (!state.profiles || (active && !state.shown.some(row => row.key === active.key)))) {
    navigate({tab, pin: active?.key || ''});
    return;
  }
  currentTab = tab;
  if (state?.cohorts) renderGroups(state);
  for (const button of tabs) {
    if (button.dataset.tab === tab) button.setAttribute('aria-current', 'page');
    else button.removeAttribute('aria-current');
  }
  document.querySelectorAll('#ja [data-panel]').forEach(panel => {
    panel.hidden = panel.dataset.panel !== tab;
  });
  controls.hidden = tab === 'transcripts' || tab === 'highlights' || tab === 'evidence';
  field('compare').closest('label').hidden = !field('compare').value && tab !== 'studies';
  $('source-label').textContent = field('compare').value || tab === 'studies' ? 'Group A source' : 'Collection';
  for (const key of ['min_runs', 'rank', 'min_reads']) {
    field(key).closest('label').hidden =
      tab === 'studies' || (tab === 'novel' && key === 'rank') || (tab === 'evidence' && key !== 'min_reads');
  }
  const studiesBtn = document.querySelector('[data-go="studies"]');
  if (studiesBtn) studiesBtn.hidden = tab === 'studies';
  if (remember && state) url({...state.query, tab, pin: active?.key || ''});
  if (tab === 'transcripts') studio(state, active);
  if (tab === 'studies') finder.start(lookup);
  if (tab === 'overview') draw();
  if (tab === 'highlights' && state?.location) {
    if (queries.has('hl-region')) {
      if (!$('highlights-panel').childElementCount) {
        $('highlights-panel').append(el('section', {className: 'ja-card-surface'},
          el('p', {className: 'ja-loading-inline'}, 'Loading precomputed locus results…')));
      }
    } else {
      locusHlPanel.open(state.location, {order: regionOrder(), ...pendingHlPreset}, locusHighlights, active?.key);
      pendingHlPreset = {};
    }
  }
  if (tab === 'compare') comparisonView($('compare-panel'), state, active, {
    browseUrl,
    choose: row => select(row, true, false),
    inspect: () => inspectJunction(active),
    changeProfile: profile => navigate({profile, pin: active?.key || ''}),
    usage: () => request('detail', exact(), 'comparison-usage'),
  });
  if (tab === 'novel') renderNovelTab();
  if (tab === 'evidence' && active) loadEvidence();
}

rootEl.addEventListener('click', event => {
  const link = event.target.closest('[data-tab],[data-go]');
  if (link && state) {
    const dest = link.dataset.tab || link.dataset.go;
    showTab(dest);
  }
});

// The tab bar stays pinned while scrolling; expose its height for sticky table headers.
const tabBar = document.querySelector('#ja .ja-tabs');
new ResizeObserver(() => rootEl.style.setProperty('--ja-tabs-h', `${tabBar.offsetHeight}px`)).observe(tabBar);
new IntersectionObserver(([entry]) => tabBar.classList.toggle('ja-stuck', !entry.isIntersecting)).observe(
  document.querySelector('#ja .ja-locus-banner'),
);
const tabLocus = $('tab-locus');
if (tabLocus) tabLocus.onclick = () => rootEl.scrollIntoView({block: 'start', behavior: 'smooth'});

// "/" focuses the search box unless the user is typing in a field.
document.addEventListener('keydown', event => {
  if (event.key !== '/' || event.ctrlKey || event.metaKey || event.altKey) return;
  if (event.target.closest?.('input, textarea, select, [contenteditable]')) return;
  event.preventDefault();
  if (currentTab === 'evidence') toggleSearch(true);
  qInput.focus();
  qInput.select();
});

// Loose test for pasted coordinates. The server decides what they mean.
function isCoordinates(text) {
  return /^\s*[\w.-]+(?:\s*:\s*|[\s_]+)[\d,]+\s*(?:\.\.|[-–—:_]|\s)\s*[\d,]+/.test(text);
}

function needsResolving(p) {
  if (!p.q || !isCoordinates(p.q)) return false;
  return !p.mode || p.mode === 'auto' || !/^[\w.-]+:[\d,]+[-–][\d,]+(?::?[+.-]| ?\([+.-]\))?$/.test(p.q.trim());
}

function submit(keep = false, tab = currentTab) {
  if (!form.reportValidity()) return;
  closeSuggestions();
  const p = Object.fromEntries(new FormData(form));
  if (state?.query.profile && p.cohort === state.query.cohort && p.compare === state.query.compare) {
    p.profile = state.query.profile;
  }
  p.q = p.q.trim();
  if (!isCoordinates(p.q) && p.mode !== 'auto') {
    p.mode = 'auto';
    field('mode').value = 'auto';
  }
  if (keep && state?.query.q === p.q) {
    p.pin = active?.key || '';
    if (state.query.transcript) p.transcript = state.query.transcript;
    if (state.query.size) p.size = state.query.size;
  }
  p.tab = tab;
  if (tab === 'evidence' && keep) p.section = 'cohort';
  url(p);
  load(p);
}

form.onsubmit = event => {
  event.preventDefault();
  const qVal = field('q').value.trim();
  const nextMode = !isCoordinates(qVal) ? 'auto' : field('mode').value;
  submit(false, currentTab === 'compare' ? 'compare' : nextMode === 'exact' ? 'evidence' : 'overview');
};

function syncRankOptions() {
  const rankSel = field('rank');
  const hasCompare = Boolean(field('compare').value);
  const cohortVal = field('cohort').value;
  const mitochondrial = field('assembly').value === 'GRCh38' && /^chrM:/i.test(field('q').value.trim());
  for (const key of ['balanced', 'outside']) rankSel.querySelector(`[value="${key}"]`).disabled = mitochondrial;
  const eitherOpt = rankSel.querySelector('[value="either"]');
  if (eitherOpt) eitherOpt.disabled = !hasCompare;
  const recurringOpt = rankSel.querySelector('[value="recurring"]');
  if (recurringOpt) recurringOpt.disabled = mitochondrial || cohortVal === 'gtex' || cohortVal === 'ccle';
}

for (const key of ['cohort', 'compare', 'min_runs', 'min_reads', 'rank']) {
  field(key).onchange = () => {
    if (key === 'cohort' || key === 'compare') {
      const values = Object.fromEntries(new FormData(form));
      for (const f of [...projectFields, 'rail_ids']) delete values[f + (key === 'compare' ? '2' : '')];
      delete values[key === 'compare' ? 'name_b' : 'name_a'];
      if (key === 'cohort' && ['ccle', 'gtex'].includes(field(key).value) && field('rank').value === 'recurring') {
        field('rank').value = 'balanced';
      }
      if (!field('compare').value && field('rank').value === 'either') field('rank').value = 'prevalent';
      if (key === 'compare' && field(key).value && !state.query.compare) field('rank').value = 'either';
      syncRankOptions();
      finder.restore(values);
    }
    submit(key !== 'rank');
  };
}

$('reset').onclick = () => {
  field('compare').value = '';
  if (field('rank').value === 'either') field('rank').value = 'balanced';
  syncRankOptions();
  finder.restore();
  submit(true);
};

rootEl.addEventListener('click', e => {
  const b = e.target.closest('[data-eg]');
  if (!b) return;
  field('q').value = b.dataset.eg;
  field('mode').value = b.dataset.mode || (b.dataset.eg.includes(':') ? 'exact' : 'auto');
  form.requestSubmit();
});

let shortlistView = null;
function closeShortlist() {
  shortlistView?.close();
  shortlistView = null;
  $('shortlist').hidden = true;
}

function openPage(params) {
  history.pushState(null, '', '?' + new URLSearchParams(Object.entries(params).filter(([, value]) => value)));
  restore();
  rootEl.scrollIntoView({block: 'start'});
}

// The shortlist and the topics each take over the page below the search form.
function showPage(create) {
  state = active = null;
  rootEl.classList.remove('ja-inspecting');
  document.title = originalTitle;
  for (const ctrl of queries.values()) ctrl.abort();
  if (globalHub.isOpen()) globalHub.close();
  $('results').hidden = true;
  $('message').replaceChildren();
  $('shortlist').hidden = false;
  shortlistView = create($('shortlist'));
  syncHubButtons();
}

function showShortlist(keys) {
  showPage(container => shortlistPage(container, {
    api, shared: keys ? keys.split('|') : null, onInspect: inspectJunction, onOpenGene: openGeneFromHighlight,
  }));
}

// Tissues and single studies have no topic, so those words go to the comparison search.
async function searchTopics(text, skipDiseases = false) {
  const [rows, diseases] = await Promise.all([
    loadTopics(api).catch(() => []), skipDiseases ? [] : loadDiseases(api).catch(() => []),
  ]);
  const named = matchDiseases(diseases, text, false);
  if (named.length) {
    openPage({assembly: 'GRCh38', tab: 'diseases', ...(named.length === 1 ? {disease: named[0].disease} : {disease_search: text})});
    return;
  }
  openPage(matchTopics(rows, text).length
    ? {assembly: 'GRCh38', tab: 'topics', topic_search: text}
    : {assembly: 'GRCh38', tab: 'comparisons', comparison_search: text});
}

function showTopics(params) {
  showPage(container => topicsPage(container, {
    api, params, open: openPage, onInspect: inspectJunction, onOpenGene: openGeneFromHighlight,
    onOpenComparison: cid => openPage({assembly: 'GRCh38', tab: 'comparisons', cid}),
    onSearchComparisons: search => openPage({assembly: 'GRCh38', tab: 'comparisons', comparison_search: search}),
  }));
}

function showDiseases(params) {
  showPage(container => diseasesPage(container, {
    api, params, open: openPage, onInspect: inspectJunction, onOpenGene: openGeneFromHighlight,
    onOpenComparison: cid => openPage({assembly: 'GRCh38', tab: 'comparisons', cid}),
    onSearchTopics: text => searchTopics(text, true),
  }));
}

function showHome(id) {
  state = active = null;
  rootEl.classList.remove('ja-inspecting');
  document.title = originalTitle;
  for (const ctrl of queries.values()) ctrl.abort();
  if (globalHub.isOpen()) globalHub.close();
  $('results').hidden = true;
  $('message').replaceChildren();
  const assembly = field('assembly').value;
  const spec = builds[assembly];
  const draw = evidence => renderHome($('home'), {
    assembly, evidence,
    urls: {
      isoform: isoformUrl,
      browse: `${rootEl.dataset.browse}?${new URLSearchParams({assembly})}`,
      example: '?' + new URLSearchParams({
        assembly, q: spec.gene, ...(assembly === 'GRCh38' ? {pin: 'chr8:79613938-79615701:+'} : {}),
      }),
    },
    onFocusSearch: () => qInput.focus(),
    onDiscover: () => openGlobalMode('discover'),
    topics: evidence ? loadTopics(api).catch(() => []) : null,
    diseases: evidence ? loadDiseases(api).catch(() => []) : null,
    onOpenPage: openPage,
    onTopic: topic => {
      if (evidence) searchTopics(topic);
      else location.href = `${rootEl.dataset.browse}?${new URLSearchParams({assembly, text: topic})}`;
    },
  });
  $('home').hidden = false;
  if (assembly !== 'GRCh38') draw(false);
  else {
    ensureHighlightsProbe(id).then(info => {
      if (id === navigationId) draw(Boolean(info.available));
    });
  }
  syncAtlasUi();
}

function restore() {
  const id = ++navigationId;
  $('home').hidden = true;
  closeShortlist();
  const restoredSearch = location.search;
  const rawParams = new URLSearchParams(restoredSearch);
  const p = Object.fromEntries(rawParams);
  form.reset();
  try {
    setAssembly(p.assembly || (p.species === 'mouse' ? 'GRCm39' : undefined));
  } catch (error) {
    $('results').hidden = true;
    renderFailure($('message'), error);
    return;
  }
  p.assembly = field('assembly').value;
  if (p.species === 'mouse' && p.assembly === 'GRCh38') {
    $('results').hidden = true;
    renderFailure($('message'), new Error('Select a mouse assembly.'));
    return;
  }
  for (const [k, v] of Object.entries(p)) {
    const elField = field(k);
    if (elField && elField.tagName && k !== 'assembly') elField.value = v;
  }
  if (!rawParams.has('compare')) p.compare = '';
  if (p.compare === 'auto') {
    const defaultCompare = builds[p.assembly].compare;
    p.compare = field('cohort').value === defaultCompare ? 'bulk' : defaultCompare;
    field('compare').value = p.compare;
  }
  if ($('page-size') && p.size) {
    $('page-size').value = String(p.size);
  }
  syncRankOptions();
  finder.restore(p);
  const wantsHub = p.tab === 'discover' || p.tab === 'comparisons' || Boolean(p.cid);
  if (p.assembly === 'GRCh38') {
    ensureHighlightsProbe(id).then(info => {
      if (id !== navigationId || restoredSearch !== location.search || !isHumanAssembly()) return;
      if (wantsHub && !p.q) {
        if (info.available) {
          openGlobalMode(p.tab === 'comparisons' || p.cid ? 'comparisons' : 'discover', {
            cid: p.cid || '',
            remember: false,
          });
        } else {
          globalHub.close();
          syncHubButtons(null);
          $('results').hidden = true;
          $('message').replaceChildren(
            el('div', {className: 'ja-alert ja-alert-info'},
              'Precomputed human splicing highlights are not published for this catalog. Search a gene, transcript or region above to explore observed junctions.'),
          );
        }
      } else if (wantsHub && p.q && info.available) {
        openGlobalMode(p.tab === 'comparisons' || p.cid ? 'comparisons' : 'discover', {
          cid: p.cid || '',
          remember: false,
        });
      }
    });
  } else {
    syncAtlasUi();
  }
  if (wantsHub && !p.q && p.assembly === 'GRCh38') {
    state = active = null;
    rootEl.classList.remove('ja-inspecting');
    document.title = originalTitle;
    for (const ctrl of queries.values()) ctrl.abort();
    $('results').hidden = true;
    return;
  }
  if (p.tab === 'shortlist' && p.assembly === 'GRCh38') {
    showShortlist(p.keys);
    return;
  }
  if (p.tab === 'diseases' && p.assembly === 'GRCh38') {
    showDiseases(p);
    return;
  }
  if (p.tab === 'topics' && p.assembly === 'GRCh38') {
    showTopics(p);
    return;
  }
  if (!p.q) {
    showHome(id);
    return;
  }
  load(p, id);
}

window.addEventListener('popstate', restore);
syncShortlist();

function navigate(changes) {
  const p = {...state.query, tab: currentTab, ...changes};
  url(p);
  restore();
}

function studyLink(r) {
  return el(
    'a',
    {
      className: 'ja-mono ja-ext-link',
      href: `https://www.ncbi.nlm.nih.gov/sra/?term=${encodeURIComponent(r.label)}`,
      target: '_blank',
      rel: 'noopener noreferrer',
    },
    `${r.label} ↗`,
  );
}

function syncMitochondrialUi() {
  const mt = isMitochondrial(state);
  $('mitochondrial').hidden = !mt;
  $('list-tab-label').textContent = mt ? 'Split-read list' : 'Junction list';
  $('list-heading').textContent = mt ? 'Split-read list' : 'Junction list';
  $('landscape-label').textContent = mt ? 'Mitochondrial split-read landscape' : 'Splicing landscape';
  $('order-label').textContent = mt ? 'Detection order' : 'Discovery order';
  $('lg-reference').textContent = mt ? 'Split-read alignment' : 'Reference pair';
  $('lg-outside').hidden = mt;
  $('overview-legend').querySelector('.ja-lg-unknown').hidden = mt;
  $('overview-colors').hidden = mt;
  for (const key of ['balanced', 'outside']) field('rank').querySelector(`[value="${key}"]`).disabled = mt;
  field('rank').querySelector('[value="recurring"]').disabled = mt || state.cohorts?.[0].group_field !== 'study';
  $('tx').closest('label').hidden = mt;
  field('rank').querySelector('[value="all"]').textContent = mt ? 'All split-read intervals' : 'All source junctions';
  document.querySelector('#ja [data-tab="novel"]').hidden = mt;
}

function renderLocusHeader(data) {
  const l = data.location;
  const c = data.counts;
  const mt = isMitochondrial(data);
  const title = l.symbol || `${l.chrom}:${fmt(l.lo)}–${fmt(l.hi)}${l.strand ? ` (${l.strand})` : ''}`;
  $('heading').textContent = title;

  const spanText = `${l.chrom}:${fmt(l.lo)}–${fmt(l.hi)}${l.strand ? ` (${l.strand})` : ''}`;
  const metaItems = [
    l.gene_id ? el('code', {className: 'ja-meta-chip'}, l.gene_id) : null,
    l.symbol
      ? el(
          'button',
          {
            type: 'button',
            className: 'ja-meta-chip ja-copy-chip ja-mono',
            title: 'Copy genomic coordinates',
            onClick: e => copyText(`${l.chrom}:${l.lo}-${l.hi}${l.strand ? `:${l.strand}` : ''}`, e.currentTarget, 'Copied locus'),
          },
          `${spanText} · ${fmtSpan(l.lo, l.hi)}`,
        )
      : el('span', {className: 'ja-meta-chip'}, fmtSpan(l.lo, l.hi)),
    el('span', {className: 'ja-meta-chip'}, data.version.reference),
    el('span', {className: 'ja-meta-chip'}, `Release ${data.version.release}`),
  ].filter(Boolean);
  $('meta').replaceChildren(...metaItems);
  if (tabLocus) tabLocus.textContent = l.symbol ? `${l.symbol} · ${spanText}` : spanText;

  const kpis = $('kpis');
  if (kpis) {
    const primary = data.cohorts[0];
    const grouped = primary.group_field !== 'study';
    const comparison = c.shared != null;
    if (comparison) {
      const unit = primary.cohort === 'gtex' ? 'record' : 'run';
      const threshold = `≥${fmt(data.query.min_runs)} ${unit}${data.query.min_runs === 1 ? '' : 's'}`;
      kpis.replaceChildren(...[
        ['Either group', data.total, mt ? 'View split reads →' : 'View junctions →'],
        ['A only', c.primary_only, threshold],
        ['Both groups', c.shared, threshold + ' each'],
        ['B only', c.comparison_only, threshold],
      ].map(([label, n, note], i) => el(
        i ? 'div' : 'button',
        i ? {className: 'ja-kpi ja-kpi-static'} : {type: 'button', className: 'ja-kpi', onClick: () => showTab('junctions')},
        el('span', {className: 'ja-kpi-label'}, label),
        el('strong', {className: 'ja-kpi-value'}, fmt(n)),
        el('span', {className: 'ja-kpi-sub'}, note),
      )));
      return;
    }
    kpis.replaceChildren(
      el(
        'button',
        {type: 'button', className: 'ja-kpi', onClick: () => showTab('junctions')},
        el('span', {className: 'ja-kpi-label'}, mt ? 'Matching split-read intervals' : 'Matching junctions'),
        el('strong', {className: 'ja-kpi-value'}, fmt(data.total)),
        el('span', {className: 'ja-kpi-sub'}, `of ${fmt(data.unfiltered)} observed`),
      ),
      el(
        'div',
        {className: 'ja-kpi ja-kpi-static'},
        el('span', {className: 'ja-kpi-label'}, 'Meet support'),
        el('strong', {className: 'ja-kpi-value'}, fmt(c.prevalent)),
        el('span', {className: 'ja-kpi-sub'}, `≥${fmt(data.query.min_reads)} reads · ≥${fmt(data.query.min_runs)} runs`),
      ),
      ...(mt ? [] : [el(
        'button',
        {type: 'button', className: 'ja-kpi ja-kpi-novel', onClick: () => showTab('novel')},
        el('span', {className: 'ja-kpi-label'}, 'Outside reference'),
        el('strong', {className: 'ja-kpi-value'}, fmt(c.uncatalogued)),
        el('span', {className: 'ja-kpi-sub'}, 'Explore candidates →'),
      )]),
      ...(mt && !grouped ? [] : [grouped ? el(
        'button',
        {type: 'button', className: 'ja-kpi', onClick: () => showTab('studies')},
        el('span', {className: 'ja-kpi-label'}, primary.group_field === 'tissue' ? 'Tissues' : 'Cancer types'),
        el('strong', {className: 'ja-kpi-value'}, fmt(primary.group_count)),
        el('span', {className: 'ja-kpi-sub'}, 'In primary cohort'),
      ) : el(
        'button',
        {
          type: 'button',
          className: 'ja-kpi',
          onClick: () => {
            field('rank').value = 'recurring';
            submit(false, 'junctions');
          },
        },
        el('span', {className: 'ja-kpi-label'}, 'Recurring'),
        el('strong', {className: 'ja-kpi-value'}, fmt(c.recurring)),
        el('span', {className: 'ja-kpi-sub'}, '≥2 studies × ≥2 samples'),
      )]),
    );
  }
}

function geneStudies(data) {
  const recs = $('recs');
  const mt = isMitochondrial(data);
  const cancer = data.cohorts[0].group_field === 'cancer_type';
  recs.hidden = !data.recommendations.length || data.query.mode === 'exact';
  if (recs.hidden) {
    recs.replaceChildren();
    return;
  }
  const cards = data.recommendations.slice(0, 3).map(r => {
    const driver = data.shown.find(d => r.ids.includes(d.tracks[0].id));
    return el(
      'article',
      {className: 'ja-rec-card'},
      el(
        'div',
        {className: 'ja-rec-top'},
        cancer ? el('strong', null, r.label) : studyLink(r),
        el('span', {className: 'ja-badge ja-badge-subtle'}, `${r.multiple} recurrent`),
      ),
      cancer ? null : el('h3', null, r.title || 'Study title unavailable'),
      el('p', {className: 'ja-muted'}, `${fmt(r.runs)} / ${fmt(r.eligible)} runs · ${fmt(r.samples)} sample IDs`),
      driver
        ? el(
            'button',
            {
              type: 'button',
              className: 'ja-link ja-mono',
              dataset: {k: driver.key},
            },
            `Inspect ${pos(driver)} →`,
          )
        : null,
    );
  });
  recs.replaceChildren(
    el(
      'div',
      {className: 'ja-section-head'},
      el('h2', null, `Top ${cancer ? 'cancer types' : 'studies'} supporting the selected arcs`),
      el('p', {className: 'ja-muted'}, mt ? 'Ranked by split-read intervals with ≥2 supporting sample IDs, then distinct sample IDs.' : 'Ranked by junctions with ≥2 supporting sample IDs, then distinct sample IDs.'),
    ),
    el('div', {className: 'ja-recommendations'}, ...cards),
  );
}

// A word that is not a gene is often a tissue, disease, treatment or study.
function topicLinks(term) {
  const comparisons = isHumanAssembly() && atlasMeta.available;
  const browse = `${rootEl.dataset.browse}?${new URLSearchParams({assembly: field('assembly').value, text: term})}`;
  return el('div', {className: 'ja-alert ja-alert-info'},
    `Looking for a tissue, disease, treatment or study called “${term}”? `,
    comparisons ? el('button', {type: 'button', className: 'ja-link', onClick: () => searchTopics(term)}, 'Search topics and comparisons →') : null,
    ' ',
    el('a', {className: 'ja-link', href: browse}, 'Search studies and samples →'),
  );
}

async function load(p, id = ++navigationId) {
  for (const ctrl of queries.values()) ctrl.abort();
  queries.delete('hl-region');
  $('home').hidden = true;
  closeShortlist();
  const keepHub = (p.tab === 'discover' || p.tab === 'comparisons' || Boolean(p.cid)) && p.assembly === 'GRCh38';
  if (!keepHub && globalHub.isOpen()) {
    globalHub.close();
    syncHubButtons(null);
  }
  locusHighlights = null;
  highlightMap = new Map();
  pendingHlPreset = {};
  pendingAutoHlTab = false;
  locusHlPanel.clear();
  clearStart();
  if ($('locus-highlights')) {
    $('locus-highlights').hidden = true;
    $('locus-highlights').replaceChildren();
  }
  setTabBadge('highlights', 0);
  restoreControls();
  const hasVisibleResults = !$('results').hidden;
  if (hasVisibleResults) {
    $('results').dataset.loading = 'true';
  }
  $('message').replaceChildren(
    el('div', {className: 'ja-alert ja-alert-loading'}, el('span', {className: 'ja-loading-inline'}, 'Reading splice junctions and cohort evidence…')),
  );
  $('runs').hidden = true;
  let interval = false;
  try {
    if (needsResolving(p)) {
      const target = await request('resolve', {q: p.q});
      if (id !== navigationId) return;
      if (target.mode !== 'auto') {
        const automatic = !p.mode || p.mode === 'auto';
        interval = automatic && target.mode === 'contained';
        p = {...p, q: target.q, mode: automatic ? target.mode : p.mode};
        if (automatic && target.mode === 'exact' && (!p.tab || p.tab === 'overview')) p.tab = 'evidence';
        field('q').value = p.q;
        field('mode').value = p.mode;
        url(p, true);
      }
    }
    const params = {...p};
    for (const key of [...VIEW_PARAMS, 'section']) delete params[key];
    const nonSplicingRank = rank => !['prevalent', 'all', 'either'].includes(rank);
    if (p.assembly === 'GRCh38' && /^chrM:/i.test(p.q) && nonSplicingRank(p.rank)) {
      params.rank = field('rank').value = 'prevalent';
    }
    if (p.tab === 'compare') params.profile ||= 'auto';
    else delete params.profile;
    const result = await request('search', params);
    if (id !== navigationId) return;
    if (p.profile) result.query.profile = p.profile;
    state = result;
    if (isMitochondrial(state) && nonSplicingRank(state.query.rank)) {
      field('rank').value = 'prevalent';
      const adjusted = {...p, rank: 'prevalent'};
      url(adjusted, true);
      return load(adjusted, id);
    }
    view = null;
    $('message').replaceChildren();
    if (!keepHub) $('results').hidden = false;
    delete $('results').dataset.loading;
    globalHub.setLocusLabel(currentLocusLabel());

    const q = state.query;
    const m = state.models;
    field('rank').querySelector('[value="either"]').disabled = !q.compare;
    field('rank').querySelector('[value="recurring"]').disabled = state.cohorts[0].group_field !== 'study';
    syncMitochondrialUi();
    renderLocusHeader(state);
    const mt = isMitochondrial(state);
    for (const tab of tabs) tab.disabled = tab.dataset.tab === 'transcripts' && (mt || !m.genes.length);
    setTabBadge('transcripts', mt ? 0 : m.transcripts.length);
    setTabBadge('junctions', state.total);
    setTabBadge('novel', mt ? 0 : state.counts.uncatalogued);

    populateSelect(
      $('tx'),
      m.transcripts.map(t => [
        t.transcript_id,
        `${m.genes.find(g => g.gene_id === t.gene_id)?.symbol || ''} · ${t.transcript_id} · ${t.exon_count} exons`,
      ]),
      m.selected,
    );
    $('tx').disabled = !m.transcripts.length;
    $('show-cds').disabled = !Array.isArray(m.cds);
    $('show-cds').parentElement.title = Array.isArray(m.cds) ? `${m.cds.length} coding segments` : 'No CDS index available';
    $('tx').onchange = () => navigate({transcript: $('tx').value, pin: active?.key || ''});

    $('download').replaceChildren(downloadGroup(api, q, 'Export matching'));
    if ($('page-size')) $('page-size').value = String(q.size || 25);
    if ($('row-filter')) $('row-filter').value = '';

    const c = state.counts;
    const recurring = !mt && state.cohorts[0].group_field === 'study' ? ` · ${fmt(c.recurring)} recurring` : '';
    $('count').textContent = `${fmt(state.total)} matching · Primary cohort · ${fmt(c.prevalent)} meet support${mt ? '' : ` · ${fmt(c.outside)} outside reference`}${recurring}`;
    $('limit').textContent = `${state.shown.length} arcs shown from ${fmt(state.unfiltered)} source pairs · Width scales with log detection % · Crosses mark zero qualifying runs · ` +
      state.cohorts.map(g => `${g.displayName}: ${fmt(g.eligible)} eligible (${fmt(g.excluded)} excluded)`).join(' / ');

    geneStudies(state);
    table();
    renderPager($('pages'), state.total, q.page, q.size, page => navigate({page, pin: ''}));
    const pinned = state.shown.find(d => d.key === q.pin) || state.rows.find(d => d.key === q.pin);
    select(pinned || (p.tab === 'compare' && state.shown[0]) || state.rows[0] || state.shown[0], false);
    const initialTab = keepHub ? 'overview' : (p.tab || (q.mode === 'exact' ? 'evidence' : 'overview'));
    if (initialTab === 'evidence' && active && q.mode !== 'exact') {
      // Resolve older gene + pin links to a shareable junction address.
      history.replaceState(history.state, '', '?' + new URLSearchParams({
        assembly: q.assembly, q: active.key, mode: 'exact', tab: 'evidence',
        cohort: q.cohort, compare: q.compare, min_reads: q.min_reads, ...cohortFilters(q),
      }));
      return restore();
    }
    pendingAutoHlTab = !keepHub && initialTab === 'highlights' && state.version.assembly === 'GRCh38' && !atlasMeta.available;
    if (state.version.assembly === 'GRCh38' && initialTab !== 'evidence') {
      loadLocusHighlights(state);
    } else {
      syncAtlasUi();
    }
    if (!keepHub) showTab(initialTab, false);
    if (interval) {
      $('message').replaceChildren(el('div', {className: 'ja-alert ja-alert-info'},
        'No junction has exactly these ends, so this shows junctions inside the interval. ',
        el('button', {type: 'button', className: 'ja-link', onClick: () => navigate({mode: 'overlap', page: 1, pin: ''})}, 'Include junctions that cross its edges →')));
    }
  } catch (e) {
    if (id !== navigationId) return;
    delete $('results').dataset.loading;
    if (e.name === 'AbortError') return;
    rootEl.classList.remove('ja-inspecting');
    $('results').hidden = true;
    renderFailure($('message'), e);
    if (e.code === 'no_match') {
      if (p.assembly === 'GRCh38') {
        await ensureHighlightsProbe(id);
        if (id !== navigationId) return;
      }
      $('message').append(topicLinks(p.q));
    }
    if (p.q && !p.q.includes(':') && e.code === 'region_too_large') {
      try {
        const gene = await request('transcripts', {q: p.q});
        if (id !== navigationId) return;
        // The precomputed evidence has no live-query size limit, so large genes such as TTN and DMD still have results.
        const evidence = p.assembly === 'GRCh38' ? await ensureHighlightsProbe(id) : {available: false};
        if (id !== navigationId) return;
        const span = gene.hi - gene.lo + 1;
        const ranked = evidence.available && span <= MAX_HIGHLIGHT_SPAN;
        state = {
          query: {...Object.fromEntries(new FormData(form)), ...p},
          models: {genes: [gene], transcripts: []}, location: gene, version: {assembly: p.assembly},
        };
        syncMitochondrialUi();
        active = null;
        for (const tab of tabs) tab.disabled = !(tab.dataset.tab === 'transcripts' || (ranked && tab.dataset.tab === 'highlights'));
        $('heading').textContent = gene.symbol;
        if (tabLocus) tabLocus.textContent = gene.symbol;
        $('meta').replaceChildren(
          el('code', {className: 'ja-meta-chip'}, gene.gene_id),
          el('span', {className: 'ja-meta-chip'}, gene.reference),
        );
        if ($('kpis')) $('kpis').replaceChildren();
        if (!keepHub) $('results').hidden = false;
        if (ranked) {
          $('message').replaceChildren(el('div', {className: 'ja-alert ja-alert-info'},
            `${gene.symbol} is too large for a live cohort query. Highlights lists its ranked junctions from the precomputed evidence. Open a junction for its cohort counts.`));
          loadLocusHighlights(state);
        }
        if (!keepHub) showTab(ranked && p.tab !== 'transcripts' ? 'highlights' : 'transcripts', false);
      } catch (error) {
        if (id === navigationId && error.name !== 'AbortError') renderFailure($('message'), error);
      }
    }
  }
}

function table() {
  const filterTerm = ($('row-filter')?.value || '').trim().toLowerCase();
  const visibleRows = filterTerm
    ? state.rows.filter(d =>
        `${d.key} ${pos(d)} ${d.reference} ${d.top_study?.label || ''} ${d.top_study?.title || ''}`.toLowerCase().includes(filterTerm),
      )
    : state.rows;

  const mt = isMitochondrial(state);
  const isGtex = state.query.cohort === 'gtex';
  const cancer = state.cohorts[0].group_field === 'cancer_type';
  const thead = sortableHead(
    [
      {label: `${mt ? 'Interval' : 'Intron'} · ${state.location.chrom}`, sort: 'position', first: 'asc'},
      {label: 'Length', sort: 'length'},
      ...(mt ? [] : [{label: 'Reference', sort: 'reference', first: 'asc'}]),
      ...state.cohorts.map((g, i) => ({label: `${g.displayName} detection`, sort: i ? 'runs2' : 'runs'})),
      ...(state.cohorts.length === 2 ? [{label: 'Δ detection', sort: 'delta', title: 'Primary minus comparison, in percentage points'}] : []),
      {label: 'Primary reads', sort: 'reads'},
      {label: 'Primary median', sort: 'median'},
      {label: 'Samples', sort: 'samples'},
      isGtex ? {label: 'Donors', sort: 'donors'} : cancer ? {label: 'Cancer types', sort: 'group_count'} : {label: 'Studies', sort: 'studies'},
      {label: isGtex ? 'Top tissue' : state.cohorts[0].group_field === 'cancer_type' ? 'Top cancer type' : 'Top study', title: 'Group with the most qualifying primary runs: runs detected / runs in that group'},
    ],
    state.query.sort || '',
    next => navigate({sort: next, page: 1, pin: active?.key || ''}),
  );
  const tbody = el('tbody');
  for (const d of visibleRows) {
    tbody.append(
      el(
        'tr',
        {
          className: d.key === active?.key ? 'ja-active' : '',
          dataset: {k: d.key},
        },
        el('td', null, el('button', {type: 'button', className: 'ja-link ja-mono'}, pos(d))),
        el('td', {className: 'ja-muted'}, fmtSpan(d.lo, d.hi)),
        mt ? null : el('td', null, refBadge(d.reference)),
        ...d.tracks.map((r, i) => el('td', null, detectionCell(r.runs, state.cohorts[i].eligible))),
        d.tracks.length === 2 ? el('td', null, deltaLabel(d.tracks)) : null,
        el('td', null, fmt(d.tracks[0].reads)),
        el('td', null, fmt(d.tracks[0].median)),
        el('td', null, fmt(d.tracks[0].samples)),
        el('td', null, fmt(isGtex ? d.tracks[0].donors : d.tracks[0].group_count)),
        topStudyCell(d.top_study),
      ),
    );
  }

  if (!visibleRows.length) {
    $('rows').replaceChildren(
      el(
        'div',
        {className: 'ja-empty-card'},
        filterTerm
          ? `No junctions on this page match “${filterTerm}”.`
          : mt ? 'No qualifying split-read intervals. Lower the support threshold or choose All split-read intervals.' : 'No qualifying junctions in this view. Lower the support threshold or choose All source junctions.',
      ),
    );
    return;
  }

  $('rows').replaceChildren(
    filterTerm
      ? el('p', {className: 'ja-table-note ja-filter-status'}, `Showing ${fmt(visibleRows.length)} of ${fmt(state.rows.length)} rows on this page matching “${filterTerm}”.`)
      : null,
    scrollableTable(el('table', {className: 'ja-table'}, thead, tbody), 'Junction list'),
    el('p', {className: 'ja-table-note'}, mt ? 'Read totals, medians and distinct IDs summarize qualifying primary records. Select any interval to open its evidence.' : 'Read totals, medians and distinct IDs summarize qualifying primary records. Select any intron to open its evidence.'),
  );
}

if ($('row-filter')) {
  $('row-filter').oninput = debounce(() => {
    if (state) table();
  }, 120);
}
if ($('page-size')) {
  $('page-size').onchange = () => {
    if (state) navigate({size: $('page-size').value, page: 1});
  };
}

for (const key of ['rows', 'recs']) {
  $(key).onclick = e => {
    const k = e.target.closest('[data-k]')?.dataset.k;
    if (k) {
      inspectJunction([...state.rows, ...state.shown].find(d => d.key === k));
    }
  };
}

const browser = $('browser');
const overviewColors = {...TRACK_COLORS};
let drawnWidth = 0;

function moveOverview(next) {
  if (!state?.cohorts) return;
  view = next && fitWindow(next, trackBounds(state.location));
  draw();
}

function updateWeightReadout() {
  const readout = $('weight-val');
  if (readout) readout.textContent = `${Number($('weight').value).toFixed(2).replace(/\.00$/, '.0')}×`;
}

function draw() {
  if (!state?.cohorts) return;
  drawnWidth = browser.clientWidth;
  try {
    const chooseArc = row => row ? inspectJunction(row) : select(null, true, false);
    const legend = $('overview-legend');
    for (const name of ['pair', 'outside', 'unknown']) legend.style.setProperty('--ja-' + name, overviewColors[name]);
    const showHl = $('show-hl')?.checked !== false;
    if ($('lg-hl')) $('lg-hl').hidden = !atlasMeta.available || !highlightMap.size || !showHl;
    view = drawTracks(browser, state, active, view, chooseArc, $('caption'), {
      palette: overviewColors,
      showCDS: $('show-cds').checked,
      weight: Number($('weight').value),
      highlights: highlightMap,
      showHighlights: showHl,
      onZoom: moveOverview,
    });
    const lo = Math.round(view.lo);
    const hi = Math.round(view.hi);
    $('window').textContent = `${state.location.chrom}:${fmt(lo)}–${fmt(hi)} (${fmtSpan(lo, hi)})`;
  } catch {
    browser.textContent = 'Could not draw the tracks. Select junctions from the table.';
  }
}

new ResizeObserver(() => {
  if (state && currentTab === 'overview' && !$('results').hidden && browser.clientWidth !== drawnWidth) {
    draw();
  }
}).observe(browser);

$('weight').oninput = () => {
  updateWeightReadout();
  draw();
};
updateWeightReadout();
$('show-cds').onchange = draw;
if ($('show-hl')) $('show-hl').onchange = draw;
$('zoom').append(viewportControls(browser, () => view, moveOverview, () => state?.cohorts && trackBounds(state.location)));
$('overview-colors').append(plotPalette(overviewColors, {
  exon: 'Exons', cds: 'CDS', pair: 'Reference arcs', outside: 'Outside reference arcs', unknown: 'Unknown strand',
}, draw));

function exact() {
  return {...state.query, q: active.key, mode: 'exact', strand: '', page: 1, size: 10, pin: '', transcript: '', sort: ''};
}

function select(row, remember = true, redraw = remember) {
  const mt = isMitochondrial(state);
  active = row;
  if (remember) url({...state.query, tab: currentTab, pin: row?.key || ''}, true);
  $('rows').querySelectorAll('[data-k]').forEach(tr => tr.classList.toggle('ja-active', tr.dataset.k === row?.key));
  $('runs').hidden = true;
  queries.get('runs')?.abort();
  queries.get('detail')?.abort();
  queries.get('hl-detail')?.abort();
  if (currentTab === 'highlights') locusHlPanel.setSelected(row?.key || null);
  if (redraw) draw();
  $('brief').replaceChildren();
  delete $('caption').dataset.locked;
  delete $('caption').dataset.hovered;
  if (!row) {
    const emptyMsg = !state.cohorts[0].eligible
      ? 'No eligible primary records. Check the selected sample filters.'
      : state.rows.length
        ? (mt ? 'Select an arc or a split-read interval.' : 'Select an arc on the plot or an intron in the junction list.')
        : (mt ? 'No qualifying split-read intervals. Lower the minimum support.' : 'No qualifying junctions. Lower the minimum support or choose All source junctions.');
    $('evidence').replaceChildren(el('div', {className: 'ja-empty-card'}, emptyMsg));
    $('caption').textContent = emptyMsg;
    return;
  }
  $('caption').replaceChildren(
    el(
      'div',
      {className: 'ja-caption-row'},
      el('span', {className: 'ja-muted'}, 'Selected:'),
      el('strong', {className: 'ja-mono'}, row.key),
      refBadge(row.reference, mt),
      el('span', {className: 'ja-muted'}, fmtSpan(row.lo, row.hi)),
    ),
  );
  $('brief').replaceChildren(
    el(
      'div',
      {className: 'ja-brief-id'},
      el(
        'div',
        {className: 'ja-brief-title'},
        el('strong', {className: 'ja-mono'}, `${row.chrom}:${pos(row)}`),
        refBadge(row.reference, mt),
      ),
      el(
        'p',
        {className: 'ja-muted'},
        `${fmtSpan(row.lo, row.hi)} ${mt ? 'interval' : 'intron'} · ≥${fmt(state.query.min_reads)} reads per run`,
      ),
      el('div', {id: 'ja-brief-hl', className: 'ja-brief-hl', hidden: true}),
    ),
    el(
      'div',
      {className: 'ja-brief-tracks'},
      ...row.tracks.map((r, i) => {
        const group = state.cohorts[i];
        return el(
          'div',
          {className: 'ja-brief-metric'},
          el(
            'div',
            {className: 'ja-brief-metric-top'},
            el('span', {className: 'ja-muted'}, group.displayName),
            el('strong', null, pct(r.runs, group.eligible)),
          ),
          el(
            'div',
            {className: 'ja-mini-bar', 'aria-hidden': 'true'},
            el('span', {style: {width: pctWidth(r.runs, group.eligible)}}),
          ),
          el('small', null, `${fmt(r.runs)} / ${fmt(group.eligible)} · ${fmt(r.reads)} reads`),
        );
      }),
      row.tracks.length === 2 ? el('strong', {title: 'Difference in detection, primary minus comparison'}, `Δ ${deltaLabel(row.tracks)}`) : null,
    ),
    el(
      'div',
      {className: 'ja-brief-actions'},
      el(
        'button',
        {
          type: 'button',
          className: 'ja-btn-ghost',
          onClick: e => copyText(row.key, e.currentTarget, 'Copied'),
        },
        'Copy coord',
      ),
      el('button', {type: 'button', className: 'ja-primary', dataset: {go: 'evidence'}}, 'Inspect evidence →'),
    ),
  );
  detailPage = [1, 1];
  renderBriefHighlights(row);
}

async function showProjection(element, id) {
  const params = exact();
  try {
    const result = await request(`srav1m/liftover/${id}`, {}, 'projection');
    if (!result.mm39) {
      element.replaceChildren(
        el('span', {className: 'ja-badge ja-badge-warn'}, `Excluded from mm39 · ${result.reason.replaceAll('_', ' ')}`),
      );
      return;
    }
    const m = result.mm39;
    const q = `${m.chromosome}:${m.start}-${m.end}:${m.strand}`;
    element.replaceChildren(
      el(
        'a',
        {
          className: 'ja-pill-link ja-mono',
          href: `?${new URLSearchParams({...params, assembly: 'GRCm39', q, tab: 'evidence'})}`,
        },
        `Projected mm39 · ${q} ↗`,
      ),
    );
  } catch (error) {
    renderFailure(element, error);
  }
}

const geneModels = new Map();
let figureMode = 'local';
const evidenceColors = {...EVIDENCE_COLORS};
let evidenceCDS = true;
let evidenceWeight = 1;

const EVIDENCE_SVG_CSS = `
  svg { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: #ffffff; }
  .ja-svg-kicker { font-size: 11px; font-weight: 700; fill: #5e727c; text-transform: uppercase; letter-spacing: 0.04em; }
  .ja-svg-tick { font-size: 11px; fill: #526873; font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
  .ja-svg-track-title { font-size: 12.5px; font-weight: 700; fill: #152b36; }
  .ja-svg-track-sub { font-size: 11.5px; fill: #5c717b; }
  .ja-fig-end { font-size: 11px; font-weight: 600; fill: #203946; }
  .ja-fig-label { font-size: 11.5px; fill: #3f5560; font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
  .ja-fig-label-match { fill: #0b7268; font-weight: 700; }
`;

// Junction drawn against the reference transcripts of its gene; loads the model lazily.
function locusFigure(d) {
  const row = d.junction;
  const genes = state.models?.genes || [];
  const geneId =
    d.matching_transcripts?.[0]?.gene_id ||
    genes.find(g => g.strand === row.strand && g.lo <= row.lo && g.hi >= row.hi)?.gene_id ||
    genes.find(g => g.lo <= row.hi && g.hi >= row.lo)?.gene_id ||
    null;
  const modelKey = geneId ? `${state.query.assembly}:${geneId}` : null;
  const frame = el('div', {className: 'ja-figure-frame'}, el('p', {className: 'ja-loading-inline'}, 'Drawing reference transcripts…'));
  const note = el('span', {className: 'ja-muted'});
  let showAll = false;
  let model = null;
  let figureView = null;
  const limits = () => junctionBounds(row, model, figureMode);
  const windowLabel = el('span', {className: 'ja-window-pill ja-mono', role: 'status'});
  const legend = el('div', {className: 'ja-legend ja-fig-legend'},
    el('span', {className: 'ja-lg-exon'}, 'Exon'),
    el('span', {className: 'ja-lg-cds'}, 'CDS'),
    el('span', {className: 'ja-lg-touch'}, 'Exon sharing a junction boundary'),
    el('span', {className: 'ja-lg-new'}, 'New splice site'),
  );
  function move(next) {
    figureView = next && fitWindow(next, limits());
    render();
  }
  const modeButtons = [['local', 'Junction neighborhood'], ['gene', 'Whole gene']].map(([value, label]) =>
    el('button', {type: 'button', className: 'ja-seg-btn', dataset: {mode: value}, 'aria-pressed': String(figureMode === value)}, label),
  );
  const allBtn = el('button', {type: 'button', className: 'ja-btn-ghost', hidden: true});
  const svgBtn = el('button', {
    type: 'button',
    className: 'ja-btn-ghost',
    title: 'Download this junction locus figure as SVG',
    onClick: () => {
      const slug = row.key.replace(/[^A-Za-z0-9_.-]+/g, '_');
      downloadSvg(frame.querySelector('svg'), `junctionatlas-${slug}.svg`, EVIDENCE_SVG_CSS);
    },
  }, 'Download SVG');

  function render() {
    for (const btn of modeButtons) btn.setAttribute('aria-pressed', String(btn.dataset.mode === figureMode));
    const extent = figureView || limits();
    const info = junctionFigure(frame, row, model, {
      view: extent, showAll, showCDS: evidenceCDS, weight: evidenceWeight, palette: evidenceColors,
    });
    regionSelection(info.svg, () => info.mapping, move);
    windowLabel.textContent = `${row.chrom}:${fmt(extent.lo)}–${fmt(extent.hi)} (${fmtSpan(extent.lo, extent.hi)})`;
    for (const name of ['exon', 'cds', 'boundary']) legend.style.setProperty('--ja-' + name, evidenceColors[name]);
    legend.querySelector('.ja-lg-cds').hidden = !evidenceCDS || !model?.transcripts.some(t => t.cds?.length);
    note.textContent = model
      ? `${model.symbol} · ${fmt(info.matching)} of ${fmt(info.total)} transcripts in view carry this intron (● and coloured intron)`
      : 'No reference gene model overlaps this junction.';
    allBtn.hidden = info.total <= info.shown && !showAll;
    allBtn.textContent = showAll ? 'Show fewer transcripts' : `Show all ${fmt(info.total)} transcripts`;
  }
  for (const btn of modeButtons) {
    btn.onclick = () => {
      figureMode = btn.dataset.mode;
      move(null);
    };
  }
  allBtn.onclick = () => {
    showAll = !showAll;
    render();
  };

  let drawnAt = 0;
  new ResizeObserver(() => {
    if (frame.isConnected && frame.dataset.ready && Math.abs(frame.clientWidth - drawnAt) > 4) {
      drawnAt = frame.clientWidth;
      render();
    }
  }).observe(frame);

  (async () => {
    await new Promise(resolve => requestAnimationFrame(resolve));
    try {
      if (geneId) {
        if (!geneModels.has(modelKey)) geneModels.set(modelKey, await request('transcripts', {q: geneId}, 'evidence-model'));
        model = geneModels.get(modelKey);
      }
    } catch (error) {
      if (error.name === 'AbortError') return;
    }
    if (!frame.isConnected) return;
    frame.dataset.ready = '1';
    drawnAt = frame.clientWidth;
    if (figureView) figureView = fitWindow(figureView, limits());
    render();
  })();

  const formatWeight = v => `${Number(v).toFixed(2).replace(/\.00$/, '.0')}×`;
  const weightReadout = el('strong', {className: 'ja-mono'}, formatWeight(evidenceWeight));
  return el(
    'section',
    {className: 'ja-card-surface ja-locus-figure'},
    el(
      'div',
      {className: 'ja-bar'},
      el('div', null, el('h3', null, 'Where this junction sits'), note),
      el('div', {className: 'ja-action-group'}, el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Figure extent'}, ...modeButtons), allBtn, svgBtn),
    ),
    el(
      'div',
      {className: 'ja-toolbar'},
      el('label', {className: 'ja-check ja-toolbar-check'}, el('input', {
        type: 'checkbox', checked: evidenceCDS, onChange: e => { evidenceCDS = e.target.checked; render(); },
      }), 'Thick CDS'),
      el('label', {className: 'ja-range-label'},
        el('span', null, 'Arc weight ', weightReadout),
        el('input', {
          type: 'range', min: '0.5', max: '2.5', step: '0.25', value: evidenceWeight,
          onInput: e => {
            evidenceWeight = Number(e.target.value);
            weightReadout.textContent = formatWeight(evidenceWeight);
            render();
          },
        }),
      ),
      plotPalette(evidenceColors, {
        exon: 'Exons', cds: 'CDS', boundary: 'Flanking exons', pair: 'Reference arc', outside: 'Outside reference arc',
      }, render, EVIDENCE_COLORS),
      viewportControls(frame, () => figureView, move, limits),
    ),
    frame,
    el('div', {className: 'ja-plot-foot'}, legend, windowLabel),
  );
}

async function loadEvidence() {
  const mt = isMitochondrial(state);
  const panel = $('evidence');
  restoreControls();
  controls.hidden = true;
  panel.replaceChildren(
    el('h2', null, mt ? 'Split-read evidence' : 'Junction evidence'),
    el('p', {className: 'ja-loading-inline'}, 'Loading observed support across cohorts…'),
  );
  try {
    const d = await request('detail', {...exact(), page: detailPage[0], compare_page: detailPage[1]});
    studyDetail = d;
    const row = d.junction;

    const mm10Track = row.tracks.find(t => t.mm10_start != null);
    const idTrack = row.tracks.find(t => t.id != null);
    let liftoverNode = null;
    if (mm10Track) {
      const coordinate = `${row.chrom}:${mm10Track.mm10_start}-${mm10Track.mm10_end}`;
      const strand = ['+', '-'].includes(mm10Track.mm10_strand) ? `:${mm10Track.mm10_strand}` : ':.';
      const originalParams = {...exact(), assembly: 'GRCm38', q: coordinate + strand, tab: 'evidence'};
      liftoverNode = el(
        'a',
        {className: 'ja-pill-link ja-mono', href: `?${new URLSearchParams(originalParams)}`},
        `Source mm10 · ${coordinate + strand} ↗`,
      );
    } else if (idTrack && state.version.assembly === 'GRCm38' && field('assembly').querySelector('[value="GRCm39"]')) {
      liftoverNode = el('span', {id: 'ja-mapped-coordinate', role: 'status', className: 'ja-muted'}, 'Checking mm39 coordinates…');
    }

    const transcripts = mt ? [] : d.matching_transcripts || [];
    const geneButtons = [...new Map(transcripts.map(t => [t.gene_id, t.symbol])).entries()].map(([id, symbol]) =>
      el(
        'button',
        {type: 'button', className: 'ja-pill-btn', dataset: {eg: id}},
        el('strong', null, symbol),
        ' · ',
        el('code', null, id),
        ' ↗',
      ),
    );
    const isoformsBtn = transcripts.length
      ? el(
          'button',
          {type: 'button', className: 'ja-pill-btn ja-pill-accent', dataset: {go: 'transcripts'}},
          `${fmt(transcripts.length)} matching reference transcripts →`,
        )
      : null;

    const isoHref = `${isoformUrl}?${new URLSearchParams({
      assembly: state.query.assembly,
      cohort: state.query.cohort,
      compare: state.query.compare || '',
      min_reads: state.query.min_reads,
      format: 'text',
      ...cohortFilters(state.query),
      tx: row.key,
    })}`;

    // An exact pair absent from every source: point to the surrounding region instead.
    const unobserved = row.tracks.every(t => t.id == null);
    const goRegion = (q, mode) => {
      url({...state.query, q, mode, strand: '', pin: '', page: 1, sort: '', transcript: '', tab: 'overview'});
      restore();
    };
    const span = row.hi - row.lo + 1;
    const pad = Math.max(2000, Math.min(50000, span));
    const hostGene = !mt && (state.models?.genes || []).find(g => g.lo <= row.lo && g.hi >= row.hi && (row.strand === '.' || g.strand === row.strand));
    const strandSuffix = row.strand === '+' || row.strand === '-' ? ` (${row.strand})` : '';
    const missingNote = unobserved
      ? el(
          'div',
          {className: 'ja-alert ja-alert-info ja-missing'},
          el('strong', null, mt ? 'This exact split-read interval is absent from the selected datasets. ' : 'This exact junction is not observed in the selected source datasets. '),
          el('span', null, mt ? 'Explore overlapping split-read intervals.' : 'Its boundaries may still be used by other junctions. Explore the region instead:'),
          el(
            'div',
            {className: 'ja-choice-pills'},
            el('button', {type: 'button', className: 'ja-chip-btn ja-chip-accent', onClick: () => goRegion(`${row.chrom}:${row.lo}-${row.hi}${strandSuffix}`, 'overlap')},
              mt ? 'Overlapping split-read intervals' : 'Junctions overlapping this intron'),
            el('button', {type: 'button', className: 'ja-chip-btn ja-chip-accent', onClick: () => goRegion(`${row.chrom}:${Math.max(1, row.lo - pad)}-${row.hi + pad}${strandSuffix}`, 'contained')},
              `Region ±${fmtSpan(1, pad)}`),
            hostGene
              ? el('button', {type: 'button', className: 'ja-chip-btn ja-chip-accent', onClick: () => goRegion(hostGene.gene_id, 'auto')}, `Whole gene ${hostGene.symbol}`)
              : null,
          ),
        )
      : null;

    const primers = !mt && ['+', '-'].includes(row.strand) ? flankTool(row.key, request) : null;
    const actions = el('div', {className: 'ja-action-group'},
      el('button', {type: 'button', className: 'ja-btn-ghost',
        onClick: e => copyText(row.key, e.currentTarget, 'Copied coord')}, 'Copy coord'),
      el('button', {type: 'button', className: 'ja-btn-ghost',
        onClick: e => copyText(location.href, e.currentTarget, 'Link copied')}, 'Copy link'),
      isHumanAssembly() && !isMitochondrial(state) && ['+', '-'].includes(row.strand) ? starButton(row.key) : null,
      mt ? null : el('a', {className: 'ja-pill-link', href: isoHref}, 'Isoform check ↗'),
      primers?.button,
      downloadGroup(api, exact(), 'Export'));
    const links = el('div', {className: 'ja-junction-links'},
      ...geneButtons, isoformsBtn,
      !transcripts.length && hostGene ? el('button', {type: 'button', className: 'ja-link',
        dataset: {eg: hostGene.gene_id}}, 'Within ' + hostGene.symbol + ' ↗') : null,
      el('button', {type: 'button', className: 'ja-link',
        onClick: () => goRegion(`${row.chrom}:${row.lo}-${row.hi}${strandSuffix}`, 'overlap')}, 'Explore region →'),
      el('button', {type: 'button', className: 'ja-link', dataset: {go: 'compare'}}, 'Compare groups →'),
      liftoverNode);

    const cohortCards = row.tracks.map((r, i) => {
      const g = d.cohorts[i];
      const gt = g.cohort === 'gtex';
      const cancer = g.group_field === 'cancer_type';
      const selectedRuns = state.query[i ? 'rail_ids2' : 'rail_ids'];
      const list = d.groups[i] || [];
      const card = el('article', {className: 'ja-cohort-evidence'});

      card.append(
        el(
          'div',
          {className: 'ja-cohort-head'},
          el('h3', null, g.displayName),
          el('span', {className: 'ja-badge ja-badge-subtle'}, i === 0 ? 'Primary' : 'Comparison'),
        ),
        el(
          'div',
          {className: 'ja-total'},
          g.eligible ? `${fmt(r.runs)} / ${fmt(g.eligible)} ${gt ? 'records' : 'runs'}` : 'No eligible records',
          el('span', {className: 'ja-total-pct'}, pct(r.runs, g.eligible)),
        ),
        el(
          'div',
          {className: 'ja-progress-wide', 'aria-hidden': 'true'},
          el('span', {style: {width: pctWidth(r.runs, g.eligible)}}),
        ),
        el(
          'div',
          {className: 'ja-stats'},
          el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(r.reads)), el('span', null, 'Qualifying reads')),
          el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(r.median)), el('span', null, 'Median reads')),
          el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(r.samples)), el('span', null, 'Sample IDs')),
          ...(gt
            ? [el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(r.donors)), el('span', null, 'Donors'))]
            : cancer
              ? [el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(r.group_count)), el('span', null, 'Cancer types'))]
            : [
                el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(r.studies)), el('span', null, 'Studies')),
                el('div', {className: 'ja-stat-tile'}, el('b', null, fmt(r.repeated)), el('span', null, 'Studies ≥2 samples')),
              ]),
        ),
      );

      const sourceInfo = el('div', {className: 'ja-source-strip'});
      if (r.id == null) {
        sourceInfo.append(el('span', {className: 'ja-muted'}, 'No matching source row'));
      } else {
        sourceInfo.append(
          el('code', null, `${state.version.assembly === 'GRCm39' ? 'mm10 ' : ''}Snaptron #${r.id}`),
          ...(mt ? [] : [
            el('span', {className: `ja-badge ${r.snaptron_annotated ? 'ja-badge-subtle' : 'ja-badge-warn'}`}, r.snaptron_annotated ? 'Annotated' : 'Unannotated'),
            motifBadge(r.left_motif, r.right_motif, r.mm10_strand ?? row.strand),
          ]),
        );
      }
      sourceInfo.append(el('span', {className: 'ja-muted'}, `${fmt(g.excluded)} excluded`));
      card.append(sourceInfo);
      const usage = mt ? null : usageStrip(d.usage?.[i]);
      if (usage) card.append(usage);

      if (r.runs) {
        card.append(
          el('button', {type: 'button', className: 'ja-primary ja-btn-sm', dataset: {inspect: String(i)}}, 'View all supporting runs'),
        );
      }

      if (list.length) {
        card.append(
          el('h4', null, `${gt ? 'Tissue distribution' : cancer ? 'Cancer types by supporting sample IDs' : 'Studies ranked by supporting sample IDs'} (${fmt(list[0].total)})`),
        );
        if (gt) {
          card.append(tissueTable(list, i, mt));
        } else {
          const cardsWrap = el('div', {className: 'ja-study-list'});
          list.forEach((x, j) => {
            cardsWrap.append(
              el(
                'div',
                {className: 'ja-card'},
                el(
                  'div',
                  {className: 'ja-card-top'},
                  cancer ? el('strong', null, x.label) : studyLink(x),
                  el('span', {className: 'ja-card-ratio'}, `${fmt(x.runs)} / ${fmt(x.eligible)} runs · `, el('strong', null, pct(x.runs, x.eligible))),
                ),
                cancer ? null : el('p', {className: 'ja-card-title'}, x.title || 'Study title unavailable'),
                el(
                  'div',
                  {className: 'ja-card-foot'},
                  el(
                    'span',
                    {className: 'ja-muted'},
                    `${fmt(x.samples)} sample IDs · median ${fmt(x.med)} reads`,
                    !mt && 'donor_psi' in x
                      ? ` · donor use ${fmtFrac(x.donor_psi)} · acceptor use ${fmtFrac(x.acceptor_psi)} · gene share ${fmtFrac(x.gene_share)}`
                      : '',
                  ),
                  el(
                    'div',
                    {className: 'ja-card-actions'},
                    selectedRuns ? null : el('button', {
                      type: 'button',
                      className: 'ja-link',
                      dataset: {filterStudy: x.label, track: String(i)},
                      title: 'Filter this cohort to this group and inspect the junction',
                    }, 'Filter cohort'),
                    selectedRuns ? null : el('button', {type: 'button', className: 'ja-link', dataset: {look: x.label, track: String(i)}}, cancer ? 'Cancer type details' : 'Study details'),
                    selectedRuns ? null : el('a', {className: 'ja-pill-link', href: browseUrl(g.cohort, g.group_field, x.label)}, 'Browse runs'),
                    el('button', {type: 'button', className: 'ja-btn-soft', dataset: {inspect: String(i), group: String(j)}}, 'Inspect runs'),
                  ),
                ),
              ),
            );
          });
          card.append(cardsWrap, el('div', {id: `ja-group${i}`}));
        }
      }
      return card;
    });

    controls.hidden = false;
    const page = junctionPage(panel, {
      data: d, mt, actions, links, primers: primers?.panel, note: missingNote, controls, runs,
      cards: el('div', {className: 'ja-cohort-grid'}, ...cohortCards),
      figure: mt ? null : locusFigure(d),
    });
    loadEvidenceHighlights(page, row);

    const projection = panel.querySelector('#ja-mapped-coordinate');
    if (projection && idTrack) showProjection(projection, idTrack.id);

    d.groups.forEach((list, i) => {
      if (list.length && d.cohorts[i].cohort !== 'gtex') {
        renderPager($(`group${i}`), list[0].total, detailPage[i], 10, n => {
          detailPage[i] = n;
          loadEvidence();
        });
      }
    });

    panel.onclick = e => {
      const filterBtn = e.target.closest('[data-filter-study]');
      if (filterBtn) {
        const trackIdx = Number(filterBtn.dataset.track);
        const key = d.cohorts[trackIdx].group_field + (trackIdx ? '2' : '');
        const next = {...state.query, [key]: filterBtn.dataset.filterStudy, page: 1, tab: 'evidence', section: 'cohort'};
        url(next);
        restore();
        return;
      }
      const lookup = e.target.closest('[data-look]');
      if (lookup) {
        const track = Number(lookup.dataset.track);
        showTab('studies', true, {text: lookup.dataset.look, track, field: d.cohorts[track].group_field});
        document.querySelector('.ja-tabs').scrollIntoView({block: 'start', behavior: 'smooth'});
        return;
      }
      const b = e.target.closest('[data-inspect]');
      if (!b) return;
      const i = Number(b.dataset.inspect);
      const g = b.dataset.group == null ? undefined : (studyDetail.groups[i][Number(b.dataset.group)].label || '');
      showRuns(i, g, 1);
    };
  } catch (e) {
    if (e.name === 'AbortError') return;
    restoreControls();
    renderFailure(panel, e);
  }
}

let runsSort = '';
let runsScope = '';
let runsFilter = '';

async function showRuns(i, group, page, sort = '') {
  const container = $('runs');
  const scope = `${active?.key || ''}|${i}|${group ?? ''}`;
  const isNewScope = scope !== runsScope || container.hidden;
  runsScope = scope;
  if (isNewScope) runsFilter = '';
  container.hidden = false;
  runsSort = sort;
  if (isNewScope) {
    container.replaceChildren(el('p', {className: 'ja-loading-inline'}, 'Retrieving contributing runs…'));
    container.scrollIntoView({block: 'start', behavior: 'smooth'});
  } else {
    container.dataset.loading = 'true';
  }
  const p = {...exact(), page, size: 25, track: i};
  delete p.sort;
  if (group !== undefined) p.group = group;
  if (sort) p.sort = sort;
  const groupTitle = group === undefined ? 'All groups' : (group || 'Unlabeled tissue / group');
  try {
    const d = await request('runs', p);
    delete container.dataset.loading;
    const total = d.rows[0]?.total || 0;
    const gtex = d.cohorts[i].dataset === 'gtexv2';
    const tableWrap = el('div', {className: 'ja-scroll'});
    const filterInput = el('input', {
      type: 'search',
      className: 'ja-inline-search',
      value: runsFilter,
      placeholder: 'Filter this page (sample, attribute, study)…',
      'aria-label': 'Filter supporting runs on this page',
    });
    function drawRunsTable() {
      tableWrap.replaceChildren(
        runsTable(d, {sort, gtex, filterTerm: runsFilter, onSort: next => showRuns(i, group, 1, next)}),
      );
    }
    filterInput.oninput = debounce(() => {
      runsFilter = filterInput.value;
      drawRunsTable();
    }, 100);
    drawRunsTable();
    container.replaceChildren(
      el(
        'div',
        {className: 'ja-bar'},
        el(
          'div',
          null,
          el('h2', null, `${d.cohorts[i].displayName} · ${groupTitle}`),
          el(
            'p',
            {className: 'ja-muted'},
            `${fmt(total)} ${gtex ? 'records' : 'runs'} meet ≥${fmt(p.min_reads)} reads · Source dataset: ${d.cohorts[i].dataset} · `,
            el('code', null, active.key),
            d.sample_index === false ? ' · Sample descriptions unavailable (run index-samples)' : '',
          ),
        ),
        el(
          'div',
          {className: 'ja-action-group'},
          d.rows.length > 1 ? filterInput : null,
          downloadGroup(api, {...p, kind: 'runs'}, 'Export runs'),
          el('button', {type: 'button', className: 'ja-btn-ghost', onClick: () => { container.hidden = true; }}, 'Close'),
        ),
      ),
      tableWrap,
      el('div', {id: 'ja-more'}),
    );
    renderPager($('more'), total, page, p.size, n => showRuns(i, group, n, runsSort));
  } catch (e) {
    delete container.dataset.loading;
    if (e.name !== 'AbortError') renderFailure(container, e);
  }
}

restore();
