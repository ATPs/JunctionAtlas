import {
  detectionCell,
  downloadGroup,
  el,
  fmt,
  fmtSpan,
  motifBadge,
  pct,
  plotPalette,
  pos,
  renderFailure,
  renderPager,
  scrollableTable,
  sortableHead,
  topStudyCell,
} from './dom.js';
import {fetchHighlights, fmtArmSizes, fmtDelta, fmtPval, fmtSiteClass, fmtSite, hlKey} from './highlights-api.js';
import {structurePreview} from './evidence.js';
import {drawTracks, trackBounds, TRACK_COLORS} from './tracks.js';
import {fitWindow, viewportControls} from './zoom.js';

const CLASSES = {
  any: 'All candidates',
  pairing: 'Known sites, new pair',
  donor: 'New donor',
  acceptor: 'New acceptor',
  both: 'Both sites new',
};

const COLORS = {
  pairing: '#256396',
  donor: '#b54a18',
  acceptor: '#6e4ca3',
  both: '#0b7a6f',
};

// Preview only rows on this table page, in the order currently shown.
export function candidatePreview(rows, selectedKey, models, select, inspect) {
  const structure = structurePreview(models, 'ja-candidate');
  const effect = el('div', {className: 'ja-preview-effect', 'aria-live': 'polite'});
  const choice = el('select', {
    'aria-label': 'Preview candidate', onChange: () => show(choice.selectedIndex),
  }, ...rows.map((r, i) => el('option', {value: hlKey(r)}, (i + 1) + ' · ' + pos(r))));
  const step = (by, label) => el('button', {
    type: 'button', className: 'ja-btn-soft', 'aria-label': label,
    onClick: () => show(choice.selectedIndex + by),
  }, by < 0 ? '←' : '→');
  const previous = step(-1, 'Previous candidate');
  const next = step(1, 'Next candidate');
  const toolbar = el('div', {className: 'ja-preview-toolbar'},
    el('strong', null, 'Splice structure'), previous, choice, next,
    el('button', {type: 'button', className: 'ja-link',
      onClick: () => inspect(rows[choice.selectedIndex])}, 'Open junction evidence →'));
  const panel = el('div', null, toolbar, structure.panel, effect);

  function show(i) {
    const row = rows[i];
    previous.disabled = i === 0;
    next.disabled = i === rows.length - 1;
    choice.selectedIndex = i;
    select(hlKey(row));
    const sites = {pairing: [true, true], donor: [false, true], acceptor: [true, false], both: [false, false]};
    const [donor_known, acceptor_known] = sites[row.site_class] || [];
    structure.show({...row, key: hlKey(row), donor_known, acceptor_known}, 'Candidate ' + (i + 1));
    const difference = row.delta != null && row.arm_a && row.arm_b
      ? [fmtSite(row.site) + ' Δ ' + fmtDelta(row.delta), row.arm_a + ' − ' + row.arm_b,
        row.study, fmtArmSizes(row), row.adjusted == null ? 'Descriptive only' : 'Adjusted P ' + fmtPval(row.adjusted)]
      : ['No group difference available'];
    effect.replaceChildren(
      el('strong', null, fmtSiteClass(row)), ' · ', difference.filter(Boolean).join(' · '),
      el('span', {className: 'ja-muted'}, ' · Protein effects need additional evidence.'));
  }
  show(Math.max(0, rows.findIndex(row => hlKey(row) === selectedKey)));
  return {panel, preview(row) {
    show(rows.indexOf(row));
    toolbar.scrollIntoView({block: 'nearest'});
    choice.focus({preventScroll: true});
  }};
}

export function novelBrowser({$, api, request, inspect}) {
  const chart = $('novel-arcs');
  const status = $('novel-summary');
  const order = $('novel-order');
  const caption = $('novel-caption');
  const weight = $('novel-weight');
  const weightVal = $('novel-weight-val');
  const cds = $('novel-cds');
  const palette = {...TRACK_COLORS};
  let current = null;
  let data = null;
  let view = null;
  let width = 0;
  let category = 'any';
  let page = 1;
  let activeKey = null;
  let loadedSig = null;
  let sort = '';
  let withFindings = false;
  let findings = new Map();
  let findingsRequest;
  const filterBox = $('novel-filters');
  const FILTERS = ['motif', 'snaptron', 'compare_detected', 'min_studies', 'min_length', 'max_length'];
  const filterField = name => filterBox.querySelector(`[name="${name}"]`);

  function filterValues() {
    const out = {};
    for (const name of FILTERS) {
      const ctrl = filterField(name);
      if (ctrl.disabled) continue;
      const v = ctrl.value.trim();
      if (v && !(name === 'min_studies' && v === '1') && v !== 'any') out[name] = v;
    }
    return out;
  }

  function updateWeightReadout() {
    if (weightVal) weightVal.textContent = `${Number(weight.value).toFixed(2).replace(/\.00$/, '.0')}×`;
  }

  function draw() {
    if (!data || !chart.clientWidth) return;
    width = chart.clientWidth;
    const activeRow = data.rows.find(r => r.key === activeKey) || null;
    const options = {
      colors: COLORS,
      palette,
      showCDS: cds.checked,
      weight: Number(weight.value),
      onZoom: move,
    };
    delete caption.dataset.locked;
    view = drawTracks(chart, {...data, shown: data.rows}, activeRow, view, inspect, caption, options);
    caption.replaceChildren(
      el(
        'div',
        {className: 'ja-caption-row'},
        el('span', null, 'Arcs show the current page · Drag to pan or box zoom · Click an arc to inspect · '),
        el('strong', {className: 'ja-mono'}, `${data.location.chrom}:${fmt(Math.round(view.lo))}–${fmt(Math.round(view.hi))}`),
        el('span', {className: 'ja-muted'}, ` (${fmtSpan(view.lo, view.hi)})`),
      ),
    );
  }

  function renderClasses() {
    const counts = data.counts;
    const total = counts.novel_filtered ?? counts.uncatalogued ?? 0;
    const controls = $('classes');
    controls.replaceChildren();
    for (const [key, label] of Object.entries(CLASSES)) {
      const n = key === 'any' ? total : (counts.classes?.[key] || 0);
      const share = total ? `${Math.round((100 * n) / total)}%` : '0%';
      const button = el(
        'button',
        {
          type: 'button',
          className: 'ja-class-card',
          style: {'--category': COLORS[key] || '#3a5768'},
          'aria-pressed': String(key === category),
          onClick: () => {
            if (category === key) return;
            category = key;
            view = null;
            load(1);
          },
        },
        el(
          'div',
          {className: 'ja-class-top'},
          el('strong', null, fmt(n)),
          el('span', {className: 'ja-class-share'}, share),
        ),
        el('span', {className: 'ja-class-label'}, label),
        el(
          'span',
          {className: 'ja-class-track', 'aria-hidden': 'true'},
          el('span', {style: {width: `${total ? (100 * n) / total : 0}%`}}),
        ),
      );
      controls.append(button);
    }
  }

  function renderTable() {
    const container = $('novel-table');
    const isGtex = data.query.cohort === 'gtex';
    const cancer = data.cohorts[0].group_field === 'cancer_type';
    const breadthHeader = isGtex ? 'Donors' : cancer ? 'Cancer types' : 'Recurrent / all studies';
    const showFindings = findings.size > 0;
    const thead = sortableHead(
      [
        {label: `Intron · ${data.location.chrom}`, sort: 'position', first: 'asc'},
        ...(showFindings ? [{label: 'Global finding', align: 'left'}] : []),
        {label: 'Length', sort: 'length'},
        {label: 'Splice sites', sort: 'site_class', first: 'asc'},
        {label: data.version.assembly === 'GRCm39' ? 'mm10 motifs' : 'Motifs'},
        ...data.cohorts.map((c, i) => ({label: `${c.displayName} detection`, sort: i ? 'runs2' : 'runs'})),
        {label: 'Primary reads', sort: 'reads'},
        {label: breadthHeader, sort: isGtex ? 'donors' : cancer ? 'group_count' : 'repeated'},
        {label: isGtex ? 'Top tissue' : data.cohorts[0].group_field === 'cancer_type' ? 'Top cancer type' : 'Top study', title: 'Group with the most qualifying primary runs: runs detected / runs in that group'},
        {label: 'Snaptron'},
      ],
      sort,
      next => {
        sort = next;
        load(1);
      },
    );
    const tbody = el('tbody');
    const term = filterField('text').value.trim().toLowerCase();
    const rows = term
      ? data.rows.filter(r => `${r.key} ${pos(r)} ${CLASSES[r.site_class] || ''} ${r.top_study?.label || ''} ${r.top_study?.title || ''} ${findings.get(r.key) || ''}`.toLowerCase().includes(term))
      : data.rows;
    if (!rows.length) {
      container.replaceChildren(el('div', {className: 'ja-empty-card'}, `No candidates on this page match “${term}”.`));
      return;
    }
    rows.forEach(row => {
      const primary = row.tracks[0];
      const breadth = isGtex ? fmt(primary.donors) : cancer ? fmt(primary.group_count) : `${fmt(primary.repeated)} / ${fmt(primary.studies)}`;
      const color = COLORS[row.site_class] || '#3a5768';
      const finding = findings.get(row.key);
      const tr = el(
        'tr',
        {
          className: row.key === activeKey ? 'ja-active' : '',
          dataset: {k: row.key},
          onClick: () => {
            activeKey = row.key;
            inspect(row);
          },
        },
        el(
          'td',
          null,
          el('button', {type: 'button', className: 'ja-link ja-mono'}, pos(row)),
        ),
        showFindings ? el('td', {className: 'ja-left ja-atlas3-row-finding'},
          finding ? el('button', {type: 'button', className: 'ja-link'}, finding) : '—') : null,
        el('td', {className: 'ja-muted'}, fmtSpan(row.lo, row.hi)),
        el(
          'td',
          null,
          el(
            'span',
            {className: 'ja-site-pill', style: {'--pill-color': color}},
            CLASSES[row.site_class] || row.site_class,
          ),
        ),
        el('td', null, motifBadge(row.left_motif ?? primary.left_motif, row.right_motif ?? primary.right_motif, primary.mm10_strand ?? row.strand)),
        ...row.tracks.map((r, idx) => el('td', null, detectionCell(r.runs, data.cohorts[idx].eligible))),
        el('td', null, fmt(primary.reads)),
        el('td', null, breadth),
        topStudyCell(row.top_study),
        el(
          'td',
          null,
          el(
            'span',
            {className: `ja-badge ${(row.snaptron_annotated ?? primary.snaptron_annotated) ? 'ja-badge-subtle' : 'ja-badge-warn'}`},
            (row.snaptron_annotated ?? primary.snaptron_annotated) ? 'Annotated' : 'Unannotated',
          ),
        ),
      );
      tbody.append(tr);
    });
    container.replaceChildren(scrollableTable(el('table', {className: 'ja-table'}, thead, tbody), 'Live candidates'));
  }

  async function annotatePage(result) {
    const keys = result.rows.filter(row => row.strand === '+' || row.strand === '-').map(row => row.key);
    if (!withFindings || !keys.length) return;
    const ctrl = new AbortController();
    findingsRequest = ctrl;
    try {
      const annotations = await fetchHighlights(api, {view: 'keys', keys: keys.join('|')}, ctrl.signal);
      if (findingsRequest !== ctrl || data !== result || !annotations.available) return;
      findings = new Map((annotations.rows || []).filter(row => row.finding).map(row => [hlKey(row), row.finding]));
      renderTable();
    } catch (error) {
      if (error.name !== 'AbortError') findings.clear();
    } finally {
      if (findingsRequest === ctrl) findingsRequest = null;
    }
  }

  function signature(nextPage) {
    return JSON.stringify({
      q: current?.query,
      category,
      order: order.value,
      page: nextPage,
      sort,
      filters: filterValues(),
    });
  }

  async function load(nextPage, force = false) {
    const sig = signature(nextPage);
    if (!force && sig === loadedSig && data) {
      renderTable();
      if (chart.clientWidth) draw();
      return;
    }
    const activeFilters = filterValues();
    const filterCount = Object.keys(activeFilters).length;
    const params = {
      ...current.query,
      rank: 'uncatalogued',
      site_class: category,
      novel_order: order.value,
      page: nextPage,
      size: 15,
      pin: '',
      sort,
      ...activeFilters,
    };
    const resetBtn = $('novel-reset');
    resetBtn.hidden = !filterCount;
    resetBtn.textContent = filterCount ? `Reset filters (${filterCount})` : 'Reset filters';
    data = null;
    loadedSig = null;
    findingsRequest?.abort();
    findingsRequest = null;
    findings.clear();
    status.replaceChildren(el('span', {className: 'ja-loading-inline'}, 'Checking splice boundaries against the selected reference…'));
    for (const id of ['novel-arcs', 'novel-caption', 'novel-table', 'novel-pages', 'novel-download']) {
      $(id).replaceChildren();
    }
    try {
      data = await request('search', params, 'novel');
      page = nextPage;
      loadedSig = sig;
      renderClasses();
      const records = data.total;
      const scope = data.cohorts[0].displayName;
      status.replaceChildren(
        el(
          'span',
          null,
          el('strong', null, `${fmt(records)} matching`),
          data.counts.novel_filtered != null && data.counts.novel_filtered !== data.counts.uncatalogued
            ? ` · ${fmt(data.counts.novel_filtered)} of ${fmt(data.counts.uncatalogued)} pass filters`
            : '',
          ` · ${fmt(data.counts.uncatalogued)} outside ${data.version.reference} among ${fmt(data.counts.prevalent)} pairs meeting support in ${scope}. `,
          el('span', {className: 'ja-muted'}, '“New” refers to this stranded reference; unknown strands are excluded.'),
        ),
      );
      if (!records) {
        caption.replaceChildren(
          el('div', {className: 'ja-empty-card'}, 'No novel candidates in this selection. Choose another splice-site class or lower the minimum support threshold.'),
        );
        return;
      }
      $('novel-download').replaceChildren(downloadGroup(api, params, 'Export candidates'));
      draw();
      renderTable();
      annotatePage(data);
      renderPager($('novel-pages'), data.total, page, params.size, n => load(n));
    } catch (error) {
      renderFailure(status, error);
    }
  }

  new ResizeObserver(() => {
    if (chart.clientWidth && width !== chart.clientWidth && data) draw();
  }).observe(chart);

  const bounds = () => data && trackBounds(data.location);
  function move(next) {
    if (!data) return;
    view = next && fitWindow(next, bounds());
    draw();
  }
  $('novel-zoom').append(viewportControls(chart, () => view, move, bounds));
  $('novel-colors').append(plotPalette(palette, {exon: 'Exons', cds: 'CDS'}, draw));
  cds.onchange = draw;
  weight.oninput = () => {
    updateWeightReadout();
    draw();
  };
  order.onchange = () => {
    sort = '';
    load(1);
  };
  filterBox.addEventListener('change', e => {
    if (e.target.name !== 'text') load(1);
  });
  filterBox.addEventListener('keydown', e => {
    if (e.key === 'Enter' && e.target.tagName === 'INPUT' && e.target.name !== 'text') {
      e.preventDefault();
      load(1);
    }
  });
  filterField('text').addEventListener('input', () => {
    if (data) renderTable();
  });
  $('novel-reset').onclick = () => {
    for (const name of FILTERS) filterField(name).value = name === 'min_studies' ? '1' : name.endsWith('length') ? '' : 'any';
    load(1);
  };
  updateWeightReadout();

  return (state, selectedRow, showFindings = false) => {
    const findingsChanged = showFindings !== withFindings;
    withFindings = showFindings;
    activeKey = selectedRow?.key || null;
    const changed = current !== state;
    if (changed) {
      view = null;
      page = 1;
      if (current?.query.q !== state.query.q || current?.query.assembly !== state.query.assembly) {
        category = 'any';
      }
      current = state;
      loadedSig = null;
    }
    const cmpCtrl = filterField('compare_detected');
    cmpCtrl.disabled = !state.query.compare;
    if (cmpCtrl.disabled) cmpCtrl.value = 'any';
    const studiesCtrl = filterField('min_studies');
    studiesCtrl.disabled = state.cohorts[0].group_field !== 'study';
    if (studiesCtrl.disabled) studiesCtrl.value = '1';
    const option = order.querySelector('[value="recurrence"]');
    option.disabled = studiesCtrl.disabled;
    if (option.disabled && order.value === 'recurrence') order.value = 'support';
    if (!changed && findingsChanged && data) {
      if (withFindings) annotatePage(data);
      else {
        findingsRequest?.abort();
        findings.clear();
      }
    }
    load(page);
  };
}
