// Browse whole projects and launch JunctionAtlas with selected run groups.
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
import {ProjectRuns} from './browse-runs.js';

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
      ['ccle:cancer_type', 'CCLE cancer types'],
      ['ccle:cell_line', 'CCLE cell lines'],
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
  cancer_type: ['lung', 'breast', 'haematopoietic', 'melanoma', 'colon', 'pancreas'],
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
let browseTimer;
let suggestItems = [];
let suggestIndex = -1;
const SCOPE_LENGTH = 512;
const tray = [emptyTraySlot(), emptyTraySlot()];
let trayStatus = '';

function emptyTraySlot() {
  return {cohort: null, field: null, items: new Set()};
}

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
  controller.signal.throwIfAborted();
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
  const params = {
    cohort,
    compare: '',
    [item.field || filterField]: item.label,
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
geneInput.addEventListener('change', () => syncUrl());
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

  const collections = sel.value === 'GRCh38' && preferredCollection === 'ccle:study'
    ? [...spec.collections, ['ccle:study', 'CCLE studies']]
    : spec.collections;
  const valid = collections.map(([v]) => v);
  const chosen = preferredCollection && valid.includes(preferredCollection) ? preferredCollection : valid[0];
  populateSelect(field('collection'), collections, chosen);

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

function updateTray(note = '') {
  trayStatus = note;
  renderTray();
  syncCardButtons();
  syncUrl();
}

function toggleTray(trackIdx, item) {
  const {cohort, field: filterField} = parseCollection();
  const slot = tray[trackIdx];
  const otherIdx = 1 - trackIdx;
  const other = tray[otherIdx];
  const letter = trackIdx ? 'B' : 'A';
  const sameScope = slot.cohort === cohort && slot.field === filterField;
  if (sameScope && slot.items.has(item.label)) {
    removeTrayItem(trackIdx, item.label);
    return;
  }
  if (slot.items.size && !sameScope) {
    updateTray('Group ' + letter + ' already contains projects from another collection. Clear it or add the project to the other group.');
    return;
  }
  if ([...slot.items, item.label].join('|').length > SCOPE_LENGTH) {
    updateTray('Project labels in group ' + letter + ' may total at most 512 characters.');
    return;
  }
  slot.cohort = cohort;
  slot.field = filterField;
  slot.items.add(item.label);
  const moved = other.cohort === cohort && other.field === filterField && other.items.delete(item.label);
  if (!other.items.size) tray[otherIdx] = emptyTraySlot();
  updateTray(moved ? 'Moved ' + item.label + ' to group ' + letter + '.' : '');
}

function removeTrayItem(index, label) {
  tray[index].items.delete(label);
  if (!tray[index].items.size) tray[index] = emptyTraySlot();
  updateTray();
}

function clearTray() {
  tray[0] = emptyTraySlot();
  tray[1] = emptyTraySlot();
  updateTray();
}

function restoreTray(params) {
  trayStatus = '';
  for (const [i, key] of ['projects_a', 'projects_b'].entries()) {
    const raw = params.get(key);
    tray[i] = emptyTraySlot();
    if (!raw) continue;
    const [collection, ...labels] = raw.split('|');
    const [cohort, filterField] = collection.split(':');
    const assembly = field('assembly').value;
    const valid = BUILDS[assembly].collections.some(([value]) => value === collection)
      || (assembly === 'GRCh38' && collection === 'ccle:study');
    const other = tray[0];
    if (!valid || !labels.length || labels.some(label => !label) || new Set(labels).size !== labels.length
      || labels.join('|').length > SCOPE_LENGTH
      || (i && other.cohort === cohort && other.field === filterField && labels.some(label => other.items.has(label)))) {
      trayStatus = 'A saved whole-project group could not be restored. Check its collection and project labels.';
      continue;
    }
    tray[i] = {cohort, field: filterField, items: new Set(labels)};
  }
  renderTray();
}

function trayLaunchHref(tab = 'overview') {
  const a = tray[0].items.size ? tray[0] : tray[1];
  const b = tray[0].items.size && tray[1].items.size ? tray[1] : null;
  const params = {
    cohort: a.cohort,
    compare: b?.cohort || '',
    [a.field]: [...a.items].join('|'),
    tab: tab === 'overview' && (b || a.items.size > 1) ? 'compare' : tab,
  };
  if (b) {
    params[`${b.field}2`] = [...b.items].join('|');
    if (tab === 'overview') params.rank = 'either';
  }
  if (params.tab === 'compare' && (!b || a.field === b.field)) {
    params.profile = a.field;
    if (!b) params.rank = 'prevalent';
  }
  return buildAtlasHref(params);
}

function renderTray() {
  const box = $('browse-tray');
  const totalCount = tray[0].items.size + tray[1].items.size;
  box.hidden = !totalCount && !trayStatus;
  if (box.hidden) {
    box.replaceChildren();
    return;
  }
  const slotView = (slot, idx, heading) => {
    const chips = [...slot.items].map(label =>
      el(
        'span',
        {className: 'ja-applied-chip'},
        el('span', {className: 'ja-mono'}, label),
        el('button', {
          type: 'button',
          className: 'ja-chip-remove',
          'aria-label': `Remove ${label} from ${heading}`,
          onClick: () => removeTrayItem(idx, label),
        }, '×'),
      ),
    );
    return el(
      'div',
      {className: 'ja-tray-slot'},
      el('span', {className: 'ja-tray-label'}, heading, slot.cohort ? ` (${COHORT_NAMES[slot.cohort]})` : ''),
      chips.length ? el('div', {className: 'ja-applied-list'}, ...chips) : el('span', {className: 'ja-muted'}, 'Choose projects below'),
    );
  };
  box.replaceChildren(
    el('h2', {className: 'ja-tray-heading'}, 'Whole-project groups'),
    el('div', {className: 'ja-tray-slots'}, slotView(tray[0], 0, 'Group A'), slotView(tray[1], 1, 'Group B')),
    trayStatus ? el('p', {className: 'ja-muted', role: 'status'}, trayStatus) : null,
    totalCount ? el(
      'div',
      {className: 'ja-action-group'},
      el('a', {className: 'ja-primary ja-browse-launch', href: trayLaunchHref('overview'), dataset: {launch: 'tray-overview'}}, trayLaunchLabel()),
      el('a', {className: 'ja-btn-soft ja-browse-launch', href: trayLaunchHref('novel'), dataset: {launch: 'tray-novel'}}, 'Novel candidates →'),
      el('button', {type: 'button', className: 'ja-btn-ghost', onClick: () => {
        [tray[0], tray[1]] = [tray[1], tray[0]];
        updateTray('Swapped whole-project groups A and B.');
      }}, 'Swap A ↔ B'),
      el('button', {type: 'button', className: 'ja-btn-ghost', onClick: clearTray}, 'Clear selection'),
    ) : null,
  );
}

function trayLaunchLabel() {
  if (tray.every(slot => slot.items.size)) return `Compare A & B for ${targetGene()} →`;
  const index = tray[0].items.size ? 0 : 1;
  const group = index ? 'B' : 'A';
  return tray[index].items.size > 1
    ? `View group ${group} project heatmap for ${targetGene()} →`
    : `Open group ${group} for ${targetGene()} →`;
}

function syncCardButtons() {
  const {cohort, field: filterField} = parseCollection();
  for (const btn of $('browse-grid').querySelectorAll('[data-pin-track]')) {
    const idx = Number(btn.dataset.pinTrack);
    const label = btn.dataset.pinLabel;
    const active = tray[idx].cohort === cohort && tray[idx].field === filterField && tray[idx].items.has(label);
    btn.setAttribute('aria-pressed', String(active));
    btn.textContent = (active ? '✓ ' : '+ ') + (idx ? 'Group B' : 'Group A');
  }
}

function updateProfileLink() {
  const {cohort, field: profile} = parseCollection();
  const label = {study: 'study', tissue: 'tissue', cancer_type: 'cancer type', cell_line: 'cell line'}[profile];
  const link = $('browse-profile');
  link.href = buildAtlasHref({cohort, compare: '', rank: 'prevalent', tab: 'compare', profile});
  link.textContent = `View ${label} heatmap for ${targetGene()} →`;
}

function updateOpenLinks() {
  const geneLabel = targetGene();
  const {cohort} = parseCollection();
  const unit = cohort === 'gtex' ? 'records' : 'runs';
  for (const a of $('browse-grid').querySelectorAll('a[data-open-item]')) {
    const tab = a.dataset.openTab || 'overview';
    const override = a.dataset.overrideCohort || null;
    a.href = singleProjectHref({label: a.dataset.openItem}, tab, override);
    if (tab === 'overview' && !override) a.textContent = `All ${unit} · ${geneLabel} →`;
  }
  const trayMain = $('browse-tray').querySelector('[data-launch="tray-overview"]');
  if (trayMain) {
    trayMain.href = trayLaunchHref('overview');
    trayMain.textContent = trayLaunchLabel();
  }
  const trayNovel = $('browse-tray').querySelector('[data-launch="tray-novel"]');
  if (trayNovel) trayNovel.href = trayLaunchHref('novel');
  runs.updateLinks();
  updateProfileLink();
}

// ---------------------------------------------------------------- project list

const runs = new ProjectRuns({
  request,
  abort: slot => queries.get(slot)?.abort(),
  onChange: () => {
    syncUrl();
    syncRunButtons();
  },
  projectHref: singleProjectHref,
  atlasHref: buildAtlasHref,
  targetGene,
  onClose: closeProject,
});

function collectionFor() {
  return {
    ...parseCollection(),
    assembly: field('assembly').value,
    collection: field('collection').selectedOptions[0]?.textContent || 'Projects',
  };
}

function projectFor(item) {
  return {...collectionFor(), label: item.label, title: item.title};
}

function closeProject() {
  const closed = runs.current;
  runs.close();
  runs.renderGroups();
  syncRunButtons();
  syncUrl(true);
  const button = [...$('browse-grid').querySelectorAll('[data-open-runs]')].find(node => node.dataset.openRuns === closed?.label);
  const target = button || $('browse-title');
  target.focus({preventScroll: true});
  target.scrollIntoView({block: 'center'});
}

function selectProject(item) {
  const project = projectFor(item);
  const changed = !runs.isCurrent(project);
  runs.open(project, {focus: true});
  syncRunButtons();
  syncUrl(changed);
}

function syncRunButtons() {
  const total = runs.selectionCount();
  const review = $('browse-review');
  review.hidden = !total;
  review.textContent = 'Review ' + (parseCollection().cohort === 'gtex' ? 'record' : 'run') + ' groups (' + fmt(total) + ') ↑';
  for (const button of $('browse-grid').querySelectorAll('[data-open-runs]')) {
    const project = projectFor({label: button.dataset.openRuns});
    const count = runs.selectionCount(project);
    const label = project.cohort === 'gtex' ? 'Inspect records' : 'Inspect runs';
    button.textContent = label + (count ? ' · ' + fmt(count) + ' selected' : '');
    button.setAttribute('aria-expanded', String(Boolean(runs.isCurrent(project))));
  }
}

function syncUrl(push = false) {
  const params = new URLSearchParams();
  params.set('assembly', field('assembly').value);
  params.set('collection', field('collection').value);
  const text = field('text').value.trim();
  if (text) params.set('text', text);
  const q = geneInput.value.trim();
  if (q) params.set('q', q);
  if (currentPage > 1) params.set('page', currentPage);
  if (field('size').value !== '24') params.set('size', field('size').value);
  runs.writeParams(params);
  for (const [i, key] of ['projects_a', 'projects_b'].entries()) {
    const {cohort, field: filterField, items} = tray[i];
    if (items.size) params.set(key, [`${cohort}:${filterField}`, ...items].join('|'));
  }
  const search = '?' + params;
  if (search !== location.search) history[push ? 'pushState' : 'replaceState'](null, '', search);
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

  const resultsAction = item.n > 0
    ? el('a', {
        className: 'ja-btn-soft ja-btn-sm',
        href: singleProjectHref(item, 'overview'),
        dataset: {openItem: item.label, openTab: 'overview'},
      }, `All ${cohort === 'gtex' ? 'records' : 'runs'} · ${geneLabel} →`)
    : item.other > 0
      ? el('a', {
          className: 'ja-primary ja-btn-sm',
          href: singleProjectHref(item, 'overview', otherStrategy),
          dataset: {openItem: item.label, openTab: 'overview', overrideCohort: otherStrategy},
        }, `Open in ${COHORT_NAMES[otherStrategy]} →`)
      : null;

  const novelAction = item.n > 0
    ? el('a', {
        className: 'ja-btn-ghost ja-btn-sm',
        href: singleProjectHref(item, 'novel'),
        dataset: {openItem: item.label, openTab: 'novel'},
        title: `Open novel splice junction candidates for ${item.label}`,
      }, 'Novel →')
    : null;
  const inspectAction = item.n > 0 ? el('button', {
    type: 'button', className: 'ja-primary ja-btn-sm',
    'aria-controls': 'ja-browse-samples', 'aria-expanded': 'false',
    dataset: {openRuns: item.label},
    onClick: () => selectProject(item),
  }, cohort === 'gtex' ? 'Inspect records' : 'Inspect runs') : null;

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
      el('div', {className: 'ja-action-group'}, inspectAction, resultsAction, novelAction),
      el(
        'div',
        {className: 'ja-action-group'},
        item.n > 0
          ? el('button', {
              type: 'button',
              className: 'ja-btn-ghost ja-btn-sm',
              dataset: {pinTrack: '0', pinLabel: item.label},
              'aria-pressed': 'false',
              onClick: () => toggleTray(0, item),
            }, '+ Group A')
          : null,
        item.n > 0
          ? el('button', {
              type: 'button',
              className: 'ja-btn-ghost ja-btn-sm',
              dataset: {pinTrack: '1', pinLabel: item.label},
              'aria-pressed': 'false',
              onClick: () => toggleTray(1, item),
            }, '+ Group B')
          : null,
      ),
    ),
  );
}

async function loadProjects(page = 1, {push = false} = {}) {
  clearTimeout(browseTimer);
  currentPage = page;
  syncUrl(push);
  const {cohort, field: filterField} = parseCollection();
  const text = field('text').value.trim();
  const size = Number(field('size').value || 24);
  const grid = $('browse-grid');
  const summary = $('browse-summary');
  const colLabel = field('collection').selectedOptions[0]?.textContent || 'Projects';
  grid.replaceChildren();
  $('browse-pages').replaceChildren();
  $('browse-title').textContent = colLabel;
  summary.replaceChildren(el('span', {className: 'ja-loading-inline'}, `Loading ${colLabel.toLowerCase()}…`));
  $('browse-message').replaceChildren();

  try {
    const data = await request('browse', {cohort, field: filterField, text, page, size}, 'browse');
    const noun = {tissue: 'tissues', cell_line: 'cell lines', cancer_type: 'cancer types'}[filterField] || 'studies';
    const unit = cohort === 'gtex' ? 'record count' : 'run count';
    summary.textContent = `${fmt(data.total)} ${noun} ${text ? `matching “${text}”` : 'available'} · Ordered by ${text ? 'relevance and ' : 'eligible '}${unit}${data.enriched ? ' · Enriched with BioProject & GEO metadata' : ''}`;

    if (!data.items.length) {
      grid.replaceChildren(el('div', {className: 'ja-empty-card'}, `No ${noun} match “${text}”. Try a broader keyword or switch collection.`));
      $('browse-pages').replaceChildren();
      return;
    }
    grid.replaceChildren(...data.items.map(renderCard));
    syncCardButtons();
    syncRunButtons();
    const active = data.items.find(item => runs.isCurrent(projectFor(item)));
    if (active) runs.incorporateProject(projectFor(active));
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
  const changed = tray.some(slot => slot.items.size);
  tray[0] = emptyTraySlot();
  tray[1] = emptyTraySlot();
  trayStatus = changed ? 'Whole-project groups cleared after changing assembly.' : '';
  renderTray();
  changeCollection();
});

field('collection').addEventListener('change', () => {
  renderTopics();
  changeCollection();
});

function changeCollection() {
  runs.setCollection(collectionFor());
  syncRunButtons();
  updateOpenLinks();
  loadProjects(1, {push: true});
}

field('size').addEventListener('change', () => loadProjects(1));
$('browse-review').addEventListener('click', () => runs.revealGroups());
field('text').addEventListener('input', () => {
  clearTimeout(browseTimer);
  browseTimer = setTimeout(() => loadProjects(1), 260);
});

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

function restoreBrowse() {
  const p = new URLSearchParams(location.search);
  setupAssembly(p.get('assembly'), p.get('collection'));
  field('text').value = p.get('text') || '';
  const size = p.get('size');
  field('size').value = [...field('size').options].some(o => o.value === size) ? size : '24';
  geneInput.value = p.get('q') || (BUILDS[field('assembly').value] || BUILDS.GRCh38).defaultGene;
  const project = p.get('project')?.trim().slice(0, 256);
  restoreTray(p);
  runs.setCollection(collectionFor(), {params: p, project: project ? projectFor({label: project}) : null});
  syncRunButtons();
  const requestedPage = Number(p.get('page'));
  const page = Number.isInteger(requestedPage) && requestedPage >= 1 ? requestedPage : 1;
  updateOpenLinks();
  loadProjects(page);
}

window.addEventListener('popstate', restoreBrowse);
restoreBrowse();
