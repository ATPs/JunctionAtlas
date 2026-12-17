// Project & cohort browser: discover SRA studies, GTEx tissues, and CCLE cell lines,
// preview their samples, and launch directly into JunctionAtlas results or comparisons.
import {
  debounce,
  el,
  fmt,
  populateSelect,
  renderFailure,
  renderPager,
  safeUrl,
  srcLink,
} from './dom.js';

const $ = id => document.getElementById('ja-' + id);
const rootEl = document.getElementById('ja');
const root = rootEl.dataset.root;
const api = root + 'api/v1/';
const form = $('browse-form');
const field = name => form.elements.namedItem(name);
const geneInput = $('browse-gene');
const suggestMenu = $('browse-suggest');

const BUILDS = {
  GRCh38: {
    label: 'Human · GRCh38 / GENCODE v50',
    defaultGene: 'STMN2',
    genes: ['STMN2', 'TP53', 'MAPT', 'TARDBP', 'UNC13A', 'RBFOX1'],
    collections: [
      ['bulk:study', 'SRA bulk studies'],
      ['smartseq:study', 'SRA Smart-seq studies'],
      ['gtex:tissue', 'GTEx tissues'],
      ['ccle:cell_line', 'CCLE cell lines'],
      ['ccle:study', 'CCLE studies'],
    ],
  },
  GRCm39: {
    label: 'Mouse · GRCm39 / GENCODE M39',
    defaultGene: 'Stmn2',
    genes: ['Stmn2', 'Trp53', 'Mapt', 'Tardbp', 'Rbfox1'],
    collections: [
      ['bulk:study', 'Mouse SRA bulk studies'],
      ['smartseq:study', 'Mouse SRA Smart-seq studies'],
    ],
  },
  GRCm38: {
    label: 'Mouse · GRCm38 / GENCODE M25',
    defaultGene: 'Stmn2',
    genes: ['Stmn2', 'Trp53', 'Mapt', 'Tardbp', 'Rbfox1'],
    collections: [
      ['bulk:study', 'Mouse SRA bulk studies'],
      ['smartseq:study', 'Mouse SRA Smart-seq studies'],
    ],
  },
};

const TOPICS = {
  study: ['splicing', 'brain', 'TDP-43', 'knockdown', 'cancer', 'leukemia', 'liver', 'heart', 'neuron', 'iPSC'],
  tissue: ['Brain', 'Liver', 'Heart', 'Blood', 'Lung', 'Muscle', 'Skin', 'Testis', 'Colon'],
  cell_line: ['lung', 'breast', 'leukemia', 'melanoma', 'glioma', 'colon', 'pancreas', 'HEK', 'K562'],
};

const COHORT_NAMES = {
  bulk: 'SRA bulk',
  smartseq: 'SRA Smart-seq',
  ccle: 'CCLE within SRA',
  gtex: 'GTEx',
};

const queries = new Map();
let currentPage = 1;
let suggestItems = [];
let suggestIndex = -1;
let activeSampleTarget = null;
let sampleSearch = '';
// Compare tray: each track stores {cohort, field, items: Map<label, {label, title, n}>}
const tray = [
  {cohort: null, field: null, items: new Map()},
  {cohort: null, field: null, items: new Map()},
];

async function request(path, params, slot = path) {
  queries.get(slot)?.abort();
  const controller = new AbortController();
  queries.set(slot, controller);
  const full = {assembly: field('assembly').value, ...params};
  const res = await fetch(`${api}${path}/?${new URLSearchParams(full)}`, {signal: controller.signal});
  if (res.redirected || !res.headers.get('content-type')?.includes('application/json')) {
    throw new Error('This session may have expired. Reload the page and sign in again.');
  }
  const json = await res.json();
  if (!res.ok) throw new Error(json.error || 'Query failed.');
  return json;
}

function parseCollection() {
  const [cohort, filterField] = (field('collection').value || 'bulk:study').split(':');
  return {cohort, field: filterField};
}

function targetGene() {
  const spec = BUILDS[field('assembly').value] || BUILDS.GRCh38;
  return geneInput.value.trim() || spec.defaultGene;
}

function buildAtlasHref(options) {
  const q = targetGene();
  const mode = q.includes(':') ? 'contained' : 'auto';
  const params = new URLSearchParams();
  params.set('assembly', field('assembly').value);
  params.set('q', q);
  params.set('mode', mode);
  for (const [k, v] of Object.entries(options)) {
    if (v !== undefined && v !== null) params.set(k, String(v));
  }
  return `${root}?${params}`;
}

function singleProjectHref(item, tab = 'overview', overrideCohort = null) {
  const {cohort: curCohort, field: filterField} = parseCollection();
  const cohort = overrideCohort || curCohort;
  const spec = BUILDS[field('assembly').value] || BUILDS.GRCh38;
  const defaultCmp = field('assembly').value === 'GRCh38' ? (cohort === 'gtex' ? 'bulk' : 'gtex') : (cohort === 'smartseq' ? 'bulk' : 'smartseq');
  const params = {
    cohort,
    compare: defaultCmp,
    [filterField]: item.label,
    tab,
  };
  return buildAtlasHref(params);
}

// ---------------------------------------------------------------- gene combobox

function closeSuggestions() {
  queries.get('suggest')?.abort();
  suggestItems = [];
  suggestIndex = -1;
  suggestMenu.hidden = true;
  suggestMenu.replaceChildren();
  geneInput.setAttribute('aria-expanded', 'false');
  geneInput.removeAttribute('aria-activedescendant');
}

function chooseSuggestion(item) {
  const isTx = /^ENS(?:MUS)?T\d+(?:\.\d+)?$/i.test(item.label);
  geneInput.value = isTx ? item.label : item.symbol || item.gene_id;
  closeSuggestions();
  updateOpenLinks();
  syncUrl();
}

function highlightSuggestion(next) {
  if (!suggestItems.length) return;
  suggestIndex = (next + suggestItems.length) % suggestItems.length;
  const rows = suggestMenu.querySelectorAll('[role="option"]');
  rows.forEach((row, idx) => {
    const active = idx === suggestIndex;
    row.setAttribute('aria-selected', String(active));
    row.classList.toggle('ja-opt-active', active);
    if (active) {
      geneInput.setAttribute('aria-activedescendant', row.id);
      row.scrollIntoView({block: 'nearest'});
    }
  });
}

function renderSuggestions(items) {
  suggestItems = items;
  suggestIndex = -1;
  if (!items.length) {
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
          id: `ja-bopt-${idx}`,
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
  geneInput.setAttribute('aria-expanded', 'true');
}

const fetchSuggestions = debounce(async () => {
  const q = geneInput.value.trim();
  if (!q || q.includes(':')) {
    closeSuggestions();
    return;
  }
  try {
    const items = await request('suggest', {q}, 'suggest');
    if (geneInput.value.trim() === q && document.activeElement === geneInput) {
      renderSuggestions(items);
    }
  } catch (e) {
    if (e.name !== 'AbortError') closeSuggestions();
  }
}, 160);

geneInput.addEventListener('input', () => {
  fetchSuggestions();
  updateOpenLinks();
});
geneInput.addEventListener('change', syncUrl);
geneInput.addEventListener('keydown', e => {
  if (suggestMenu.hidden) return;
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
geneInput.addEventListener('blur', () => setTimeout(closeSuggestions, 150));

// ---------------------------------------------------------------- assembly & topics

function setupAssembly(assembly, preferredCollection = null) {
  const sel = field('assembly');
  const aliases = {hg38: 'GRCh38', grch38: 'GRCh38', mm39: 'GRCm39', grcm39: 'GRCm39', mm10: 'GRCm38', grcm38: 'GRCm38'};
  sel.value = aliases[assembly?.toLowerCase()] || assembly || sel.options[0].value;
  if (!sel.value) sel.value = sel.options[0].value;
  const spec = BUILDS[sel.value] || BUILDS.GRCh38;
  $('reference').textContent = spec.label;

  const valid = spec.collections.map(([v]) => v);
  const chosen = preferredCollection && valid.includes(preferredCollection) ? preferredCollection : valid[0];
  populateSelect(field('collection'), spec.collections, chosen);

  geneInput.placeholder = `${spec.genes.slice(0, 3).join(', ')} or coordinates`;
  $('browse-gene-chips').replaceChildren(
    ...spec.genes.map(g =>
      el(
        'button',
        {
          type: 'button',
          className: 'ja-eg-chip',
          onClick: () => {
            geneInput.value = g;
            updateOpenLinks();
            syncUrl();
          },
        },
        g,
      ),
    ),
  );
  renderTopics();
}

function renderTopics() {
  const {field: filterField} = parseCollection();
  const list = TOPICS[filterField] || TOPICS.study;
  $('browse-topics').replaceChildren(
    ...list.map(word =>
      el(
        'button',
        {
          type: 'button',
          className: 'ja-eg-chip',
          onClick: () => {
            field('text').value = word;
            loadProjects(1);
          },
        },
        word,
      ),
    ),
  );
}

// ---------------------------------------------------------------- comparison tray

function toggleTray(trackIdx, item) {
  const {cohort, field: filterField} = parseCollection();
  const slot = tray[trackIdx];
  if (slot.items.has(item.label) && slot.cohort === cohort && slot.field === filterField) {
    slot.items.delete(item.label);
    if (!slot.items.size) {
      slot.cohort = null;
      slot.field = null;
    }
  } else {
    if (slot.cohort !== cohort || slot.field !== filterField) {
      slot.items.clear();
      slot.cohort = cohort;
      slot.field = filterField;
    }
    slot.items.set(item.label, {label: item.label, title: item.title, n: item.n});
  }
  renderTray();
  syncCardButtons();
}

function clearTray() {
  for (const slot of tray) {
    slot.cohort = null;
    slot.field = null;
    slot.items.clear();
  }
  renderTray();
  syncCardButtons();
}

function trayLaunchHref(tab = 'overview') {
  const a = tray[0].items.size ? tray[0] : tray[1];
  const b = tray[0].items.size && tray[1].items.size ? tray[1] : null;
  if (!a || !a.items.size) return '#';
  const params = {
    cohort: a.cohort,
    [a.field]: [...a.items.keys()].join('|'),
    tab,
  };
  if (b) {
    params.compare = b.cohort;
    params[`${b.field}2`] = [...b.items.keys()].join('|');
  } else {
    const defaultCmp = field('assembly').value === 'GRCh38' ? (a.cohort === 'gtex' ? 'bulk' : 'gtex') : (a.cohort === 'smartseq' ? 'bulk' : 'smartseq');
    params.compare = defaultCmp;
  }
  return buildAtlasHref(params);
}

function renderTray() {
  const box = $('browse-tray');
  const totalCount = tray[0].items.size + tray[1].items.size;
  box.hidden = !totalCount;
  if (!totalCount) {
    box.replaceChildren();
    return;
  }
  const slotView = (slot, idx, heading) => {
    const chips = [...slot.items.values()].map(item =>
      el(
        'span',
        {className: 'ja-applied-chip'},
        el('span', {className: 'ja-mono'}, item.label),
        el('button', {
          type: 'button',
          className: 'ja-chip-remove',
          'aria-label': `Remove ${item.label}`,
          onClick: () => {
            slot.items.delete(item.label);
            if (!slot.items.size) { slot.cohort = null; slot.field = null; }
            renderTray();
            syncCardButtons();
          },
        }, '×'),
      ),
    );
    return el(
      'div',
      {className: 'ja-tray-slot'},
      el('span', {className: 'ja-tray-label'}, heading, slot.cohort ? ` (${COHORT_NAMES[slot.cohort]})` : ''),
      chips.length ? el('div', {className: 'ja-applied-list'}, ...chips) : el('span', {className: 'ja-muted'}, 'Optional — pick any project below'),
    );
  };
  const geneLabel = targetGene();
  box.replaceChildren(
    el('div', {className: 'ja-tray-slots'}, slotView(tray[0], 0, 'Primary cohort'), slotView(tray[1], 1, 'Compare with')),
    el(
      'div',
      {className: 'ja-action-group'},
      el('a', {className: 'ja-primary ja-browse-launch', href: trayLaunchHref('overview'), dataset: {launch: 'tray-overview'}}, `Open ${geneLabel} results →`),
      el('a', {className: 'ja-btn-soft ja-browse-launch', href: trayLaunchHref('novel'), dataset: {launch: 'tray-novel'}}, 'Novel candidates →'),
      el('button', {type: 'button', className: 'ja-btn-ghost', onClick: clearTray}, 'Clear selection'),
    ),
  );
}

function syncCardButtons() {
  const {cohort, field: filterField} = parseCollection();
  for (const btn of $('browse-grid').querySelectorAll('[data-pin-track]')) {
    const idx = Number(btn.dataset.pinTrack);
    const label = btn.dataset.pinLabel;
    const active = tray[idx].cohort === cohort && tray[idx].field === filterField && tray[idx].items.has(label);
    btn.setAttribute('aria-pressed', String(active));
    btn.textContent = idx === 0 ? (active ? '✓ Primary' : '+ Primary') : (active ? '✓ Compare' : '+ Compare');
  }
}

function updateOpenLinks() {
  const geneLabel = targetGene();
  for (const a of $('browse-grid').querySelectorAll('a[data-open-item]')) {
    const tab = a.dataset.openTab || 'overview';
    const override = a.dataset.overrideCohort || null;
    a.href = singleProjectHref({label: a.dataset.openItem}, tab, override);
    if (tab === 'overview' && !override) a.textContent = `Open ${geneLabel} →`;
  }
  const trayMain = $('browse-tray').querySelector('[data-launch="tray-overview"]');
  if (trayMain) {
    trayMain.href = trayLaunchHref('overview');
    trayMain.textContent = `Open ${geneLabel} results →`;
  }
  const trayNovel = $('browse-tray').querySelector('[data-launch="tray-novel"]');
  if (trayNovel) trayNovel.href = trayLaunchHref('novel');
}

// ---------------------------------------------------------------- sample preview drawer

function sampleCell(x) {
  const info = x.cell_line_info;
  const parts = [];
  if (info) {
    parts.push(el('strong', null, x.cell_line));
    const facts = [info.disease, info.site, info.stage].filter(Boolean).join(' · ');
    if (facts) parts.push(el('div', {className: 'ja-run-facts'}, facts));
  } else if (x.title) {
    parts.push(el('strong', null, x.title));
  } else {
    parts.push(el('span', {className: 'ja-muted'}, 'No sample description'));
  }
  if (x.attributes) {
    const attr = el('div', {className: 'ja-run-attrs', title: 'Click to expand'}, x.attributes);
    attr.onclick = () => attr.classList.toggle('ja-expanded');
    parts.push(attr);
  }
  return el('td', {className: 'ja-run-sample'}, ...parts);
}

async function openSamples(item, page = 1) {
  const {cohort, field: filterField} = parseCollection();
  const isNew = !activeSampleTarget || activeSampleTarget.label !== item.label || activeSampleTarget.cohort !== cohort;
  activeSampleTarget = {cohort, field: filterField, label: item.label, title: item.title};
  if (isNew) sampleSearch = '';
  const panel = $('browse-samples');
  panel.hidden = false;
  if (isNew) {
    panel.replaceChildren(el('p', {className: 'ja-loading-inline'}, `Loading samples for ${item.label}…`));
    panel.scrollIntoView({block: 'start', behavior: 'smooth'});
  } else {
    panel.dataset.loading = 'true';
  }
  try {
    const d = await request(
      'project-samples',
      {cohort, field: filterField, value: item.label, page, size: 25, text: sampleSearch},
      'project-samples',
    );
    delete panel.dataset.loading;
    const isGtex = d.dataset === 'gtexv2';
    const searchInput = el('input', {
      type: 'search',
      className: 'ja-inline-search',
      value: sampleSearch,
      placeholder: 'Filter samples by title, attribute or run…',
      'aria-label': 'Filter project samples',
    });
    const runSearch = debounce(() => {
      sampleSearch = searchInput.value.trim();
      openSamples(item, 1);
    }, 220);
    searchInput.addEventListener('input', runSearch);

    const head = el(
      'thead',
      null,
      el(
        'tr',
        null,
        el('th', {className: 'ja-left'}, isGtex ? 'Record' : 'Run'),
        el('th', {className: 'ja-left'}, 'Sample description'),
        el('th', {className: 'ja-left'}, isGtex ? 'Tissue' : 'Study / cell line'),
        el('th', null, 'Sex · age'),
        el('th', null, 'Total junctions'),
      ),
    );
    const body = el(
      'tbody',
      null,
      ...d.rows.map(x => {
        const info = x.cell_line_info || {};
        const demo = [x.sex || info.sex, (x.age || info.age) && `age ${x.age || info.age}`].filter(Boolean).join(' · ') || '—';
        return el(
          'tr',
          null,
          el(
            'td',
            {className: 'ja-run-id ja-left'},
            x.run && x.run !== 'NA' ? srcLink(x.run) : el('span', {className: 'ja-mono'}, x.sample_id || '—'),
            el('small', {className: 'ja-muted ja-mono'}, [x.sample_id !== x.run ? x.sample_id : null, x.donor && x.donor !== x.sample_id ? x.donor : null, `rail ${x.rail_id}`].filter(Boolean).join(' · ')),
          ),
          sampleCell(x),
          el('td', {className: 'ja-left'}, isGtex ? (x.tissue || '—') : [el('span', {className: 'ja-mono'}, x.study || '—'), x.cell_line ? el('small', {className: 'ja-muted'}, ` · ${x.cell_line}`) : null]),
          el('td', {className: 'ja-muted'}, demo),
          el('td', null, fmt(x.junction_count)),
        );
      }),
    );

    const pager = el('div');
    renderPager(pager, d.total, d.page, d.size, n => openSamples(item, n));

    panel.replaceChildren(
      el(
        'div',
        {className: 'ja-bar'},
        el(
          'div',
          null,
          el('h2', null, `Samples · ${item.label}`, item.title ? el('span', {className: 'ja-muted ja-browse-sub'}, ` — ${item.title}`) : null),
          el(
            'p',
            {className: 'ja-muted'},
            `${fmt(d.total)} eligible ${isGtex ? 'records' : 'runs'} in ${COHORT_NAMES[cohort]}${d.sample_index === false ? ' · Run index-samples for full sample descriptions' : ''}`,
          ),
        ),
        el(
          'div',
          {className: 'ja-action-group'},
          searchInput,
          el('a', {className: 'ja-primary', href: singleProjectHref(item, 'overview')}, `Open ${targetGene()} →`),
          el('button', {
            type: 'button',
            className: 'ja-btn-ghost',
            onClick: () => {
              panel.hidden = true;
              activeSampleTarget = null;
            },
          }, 'Close'),
        ),
      ),
      d.rows.length
        ? el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table ja-runs-table'}, head, body))
        : el('div', {className: 'ja-empty-card'}, sampleSearch ? `No samples in ${item.label} match “${sampleSearch}”.` : 'No eligible samples found.'),
      pager,
    );
    if (!isNew && sampleSearch) {
      searchInput.focus();
      searchInput.setSelectionRange(sampleSearch.length, sampleSearch.length);
    }
  } catch (e) {
    delete panel.dataset.loading;
    if (e.name !== 'AbortError') renderFailure(panel, e);
  }
}

// ---------------------------------------------------------------- project list

function syncUrl() {
  const params = new URLSearchParams();
  params.set('assembly', field('assembly').value);
  params.set('collection', field('collection').value);
  const text = field('text').value.trim();
  if (text) params.set('text', text);
  const q = geneInput.value.trim();
  if (q) params.set('q', q);
  if (currentPage > 1) params.set('page', currentPage);
  if (field('size').value !== '24') params.set('size', field('size').value);
  history.replaceState(null, '', `?${params}`);
}

function renderCard(item) {
  const {cohort, field: filterField} = parseCollection();
  const isStudy = filterField === 'study';
  const unit = cohort === 'gtex' ? 'records' : 'runs';
  const geneLabel = targetGene();
  const otherStrategy = cohort === 'bulk' ? 'smartseq' : 'bulk';

  const links = [];
  if (isStudy) {
    links.push(srcLink(item.label));
  } else {
    links.push(el('strong', {className: 'ja-browse-card-name'}, item.label));
  }
  for (const p of item.projects || []) {
    const safeHref = safeUrl(p.url);
    if (safeHref) {
      links.push(el('a', {className: 'ja-pill-link ja-mono', href: safeHref, target: '_blank', rel: 'noopener noreferrer', title: p.title || p.accession}, `${p.accession} ↗`));
    } else if (p.accession) {
      links.push(el('span', {className: 'ja-badge ja-badge-subtle ja-mono'}, p.accession));
    }
    if (p.geo) {
      links.push(el('a', {
        className: 'ja-pill-link ja-mono',
        href: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${encodeURIComponent(p.geo)}`,
        target: '_blank',
        rel: 'noopener noreferrer',
      }, `${p.geo} ↗`));
    }
  }

  const desc = item.description
    ? el('p', {
        className: 'ja-browse-desc',
        title: 'Click to expand or collapse description',
        onClick: e => e.currentTarget.classList.toggle('ja-expanded'),
      }, item.description)
    : null;

  const tags = (item.examples || []).length
    ? el('div', {className: 'ja-browse-tags'}, ...item.examples.slice(0, 7).map(tag => el('span', {className: 'ja-badge ja-badge-subtle'}, tag)))
    : null;

  const primaryAction = item.n > 0
    ? el('a', {
        className: 'ja-primary ja-btn-sm',
        href: singleProjectHref(item, 'overview'),
        dataset: {openItem: item.label, openTab: 'overview'},
      }, `Open ${geneLabel} →`)
    : item.other > 0
      ? el('a', {
          className: 'ja-primary ja-btn-sm',
          href: singleProjectHref(item, 'overview', otherStrategy),
          dataset: {openItem: item.label, openTab: 'overview', overrideCohort: otherStrategy},
        }, `Open in ${COHORT_NAMES[otherStrategy]} →`)
      : null;

  const novelAction = item.n > 0
    ? el('a', {
        className: 'ja-btn-soft ja-btn-sm',
        href: singleProjectHref(item, 'novel'),
        dataset: {openItem: item.label, openTab: 'novel'},
        title: `Open novel splice junction candidates for ${item.label}`,
      }, 'Novel →')
    : null;

  return el(
    'article',
    {className: 'ja-browse-card'},
    el(
      'div',
      {className: 'ja-browse-card-head'},
      el('div', {className: 'ja-browse-card-ids'}, ...links),
      el(
        'div',
        {className: 'ja-browse-card-counts'},
        el('span', {className: `ja-badge ${item.n > 0 ? 'ja-badge-ref' : 'ja-badge-muted'}`}, `${fmt(item.n)} ${unit}`),
        item.other > 0
          ? el('a', {
              className: 'ja-pill-link',
              href: singleProjectHref(item, 'overview', otherStrategy),
              dataset: {openItem: item.label, openTab: 'overview', overrideCohort: otherStrategy},
              title: `This study also has ${fmt(item.other)} eligible runs in ${COHORT_NAMES[otherStrategy]}`,
            }, `+${fmt(item.other)} ${otherStrategy === 'smartseq' ? 'Smart-seq' : 'bulk'}`)
          : null,
      ),
    ),
    item.title ? el('h3', {className: 'ja-browse-card-title'}, item.title) : null,
    desc,
    tags,
    el(
      'div',
      {className: 'ja-browse-card-foot'},
      el('div', {className: 'ja-action-group'}, primaryAction, novelAction),
      el(
        'div',
        {className: 'ja-action-group'},
        item.n > 0
          ? el('button', {type: 'button', className: 'ja-btn-ghost ja-btn-sm', onClick: () => openSamples(item, 1)}, 'Samples')
          : null,
        item.n > 0
          ? el('button', {
              type: 'button',
              className: 'ja-btn-ghost ja-btn-sm',
              dataset: {pinTrack: '0', pinLabel: item.label},
              'aria-pressed': 'false',
              onClick: () => toggleTray(0, item),
            }, '+ Primary')
          : null,
        item.n > 0
          ? el('button', {
              type: 'button',
              className: 'ja-btn-ghost ja-btn-sm',
              dataset: {pinTrack: '1', pinLabel: item.label},
              'aria-pressed': 'false',
              onClick: () => toggleTray(1, item),
            }, '+ Compare')
          : null,
      ),
    ),
  );
}

async function loadProjects(page = 1) {
  currentPage = page;
  syncUrl();
  const {cohort, field: filterField} = parseCollection();
  const text = field('text').value.trim();
  const size = Number(field('size').value || 24);
  const grid = $('browse-grid');
  const summary = $('browse-summary');
  const colLabel = field('collection').selectedOptions[0]?.textContent || 'Projects';
  $('browse-title').textContent = colLabel;
  summary.replaceChildren(el('span', {className: 'ja-loading-inline'}, `Loading ${colLabel.toLowerCase()}…`));
  $('browse-message').replaceChildren();

  try {
    const data = await request('browse', {cohort, field: filterField, text, page, size}, 'browse');
    const noun = filterField === 'tissue' ? 'tissues' : filterField === 'cell_line' ? 'cell lines' : 'studies';
    summary.textContent = `${fmt(data.total)} ${noun} ${text ? `matching “${text}”` : 'available'} · Ordered by ${text ? 'relevance and run count' : 'eligible run count'}${data.enriched ? ' · Enriched with BioProject & GEO metadata' : ''}`;

    if (!data.items.length) {
      grid.replaceChildren(el('div', {className: 'ja-empty-card'}, `No ${noun} match “${text}”. Try a broader keyword or switch collection.`));
      $('browse-pages').replaceChildren();
      return;
    }
    grid.replaceChildren(...data.items.map(renderCard));
    syncCardButtons();
    renderPager($('browse-pages'), data.total, data.page, data.size, n => {
      loadProjects(n);
      $('browse-title').scrollIntoView({block: 'start', behavior: 'smooth'});
    });
  } catch (e) {
    if (e.name !== 'AbortError') {
      summary.textContent = '';
      renderFailure($('browse-message'), e);
    }
  }
}

// ---------------------------------------------------------------- events & startup

form.addEventListener('submit', e => {
  e.preventDefault();
  loadProjects(1);
});

field('assembly').addEventListener('change', () => {
  const prevGene = geneInput.value.trim();
  const isDefault = Object.values(BUILDS).some(b => b.defaultGene.toLowerCase() === prevGene.toLowerCase());
  setupAssembly(field('assembly').value, field('collection').value);
  if (!prevGene || isDefault) geneInput.value = BUILDS[field('assembly').value].defaultGene;
  clearTray();
  $('browse-samples').hidden = true;
  activeSampleTarget = null;
  loadProjects(1);
});

field('collection').addEventListener('change', () => {
  renderTopics();
  $('browse-samples').hidden = true;
  activeSampleTarget = null;
  loadProjects(1);
});

field('size').addEventListener('change', () => loadProjects(1));
field('text').addEventListener('input', debounce(() => loadProjects(1), 260));

$('browse-clear').addEventListener('click', () => {
  field('text').value = '';
  loadProjects(1);
  field('text').focus();
});

// "/" focuses the project search box unless already typing.
document.addEventListener('keydown', e => {
  if (e.key !== '/' || e.ctrlKey || e.metaKey || e.altKey) return;
  if (e.target.closest?.('input, textarea, select, [contenteditable]')) return;
  e.preventDefault();
  field('text').focus();
  field('text').select();
});

(function start() {
  const p = new URLSearchParams(location.search);
  setupAssembly(p.get('assembly'), p.get('collection'));
  if (p.get('text')) field('text').value = p.get('text');
  if (p.get('size') && [...field('size').options].some(o => o.value === p.get('size'))) field('size').value = p.get('size');
  geneInput.value = p.get('q') || (BUILDS[field('assembly').value] || BUILDS.GRCh38).defaultGene;
  const page = Math.max(1, Number(p.get('page') || 1) || 1);
  loadProjects(page);
})();
