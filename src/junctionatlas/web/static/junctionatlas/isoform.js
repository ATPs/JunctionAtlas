// Isoform check: compare user transcript models with the reference and the junction compilations.
import {cohortFilters, labelCohorts, el, fmt, pct, refBadge, motifBadge, detectionCell, sortableHead, sortLocal, renderFailure, copyText, srcLink, downloadTsv, downloadSvg} from './dom.js';
import {niceTicks} from './tracks.js';

const $ = id => document.getElementById('ja-' + id);
const form = $('iso-form');
const field = name => form.elements.namedItem(name);
const root = document.getElementById('ja').dataset.root;
const NS = 'http://www.w3.org/2000/svg';
const SHARE_LIMIT = 1800;
let filters = cohortFilters(Object.fromEntries(new URLSearchParams(location.search)));

function showScope() {
  const notice = $('iso-scope');
  notice.hidden = !Object.keys(filters).length;
  if (notice.hidden) return;
  const describe = suffix => {
    const ids = filters['rail_ids' + suffix];
    const scope = ['study', 'cell_line', 'tissue', 'cancer_type'].map(k => filters[k + suffix]).filter(Boolean);
    if (ids) scope.push(ids.split(',').length + ' selected');
    return scope.length ? (suffix ? 'Comparison · ' : 'Primary · ') + scope.join(' · ') : '';
  };
  notice.replaceChildren(el('span', null, [describe(''), describe('2')].filter(Boolean).join(' / ')), ' ',
    el('button', {type: 'button', className: 'ja-link', onClick: clearScope}, 'Clear filters'));
}

function clearScope() {
  if (!Object.keys(filters).length) return;
  filters = {};
  if (field('compare').value === field('cohort').value) field('compare').value = '';
  showScope();
}

for (const key of ['assembly', 'cohort', 'compare']) field(key).addEventListener('change', clearScope);

const names = {bulk: 'SRA bulk', smartseq: 'SRA Smart-seq', ccle: 'CCLE within SRA', gtex: 'GTEx'};
const cohortsFor = assembly => (assembly === 'GRCh38' ? ['bulk', 'smartseq', 'ccle', 'gtex'] : ['bulk', 'smartseq']);
const defaultCompare = assembly => (assembly === 'GRCh38' ? 'gtex' : 'smartseq');

const CLASS_INFO = {
  FSM: ['good', 'Every intron matches a reference transcript, in the same order.'],
  ISM: ['good', 'A consecutive part of a reference intron chain (fragment or truncated model).'],
  NIC: ['warn', 'All splice sites are annotated, but they are combined in a new way (for example exon skipping).'],
  NNC: ['alt', 'Uses at least one splice site that is not in the reference annotation.'],
  fusion: ['alt', 'Shares splice sites with two or more genes.'],
  genic: ['alt', 'Inside a gene on the same strand but shares no annotated splice site.'],
  antisense: ['alt', 'Overlaps a gene only on the opposite strand.'],
  intergenic: ['alt', 'Overlaps no annotated gene.'],
  'mono-exon': ['muted', 'A single exon: junction data cannot assess it.'],
  'junction-set': ['muted', 'The junctions overlap each other, so they are checked one by one.'],
};

// Real TP53 models (GRCh38, minus strand). ENST00000269305 exons, then two variants.
const TP53 = [[7668421, 7669690], [7670609, 7670715], [7673535, 7673608], [7673701, 7673837], [7674181, 7674290], [7674859, 7674971], [7675053, 7675236], [7675994, 7676272], [7676382, 7676403], [7676521, 7676622], [7687377, 7687490]];
const gtfRows = (id, exons) => exons.map(([a, b]) => `chr17\tmydata\texon\t${a}\t${b}\t.\t-\t.\tgene_id "TP53"; transcript_id "${id}";`).join('\n');
const altDonor = TP53.map(e => (e[0] === 7675994 ? [7676194, 7676272] : e));
const skip7 = TP53.filter(e => e[0] !== 7674181);
const EXAMPLES = [
  {label: 'GTF · 3 TP53 models', format: 'gtf', text: [gtfRows('reference_copy', TP53), gtfRows('alt_donor', altDonor), gtfRows('skip_exon7', skip7)].join('\n')},
  {label: 'Exon list', format: 'text', text: `alt_donor chr17:${altDonor.map(([a, b]) => `${a}-${b}`).join(',')} (-)`},
  {label: 'Junction list', format: 'text', text: '>two_junctions\nchr17:7675237-7676193:-\nchr17:7676273-7676381:-'},
  {label: 'BED12', format: 'bed', text: 'chr17\t7676193\t7676622\tbed_fragment\t0\t-\t7676193\t7676622\t0\t3\t79,22,102,\t0,188,327,'},
];

let result = null;
let selected = 0;
let batchSort = '';
let intronSort = '';
const groupSort = {};
const groupFilter = {};
const showAll = {refs: false, groups: {}};
let scale = 'compressed';
let extent = 'model';
let pendingSelection = null;

const ISO_SVG_CSS = `
  svg { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: #ffffff; }
  .ja-iso-label { font-size: 11.5px; fill: #2c434e; font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
  .ja-iso-label-model { font-weight: 700; fill: #0f2530; }
  .ja-iso-label-closest { font-weight: 700; fill: #0b7268; }
  .ja-iso-sub { font-size: 10.5px; fill: #607580; }
  .ja-iso-backbone { stroke: #304754; stroke-width: 1.5; }
  .ja-iso-exon-known { fill: #2c5368; }
  .ja-iso-exon-partial { fill: #d08c2e; }
  .ja-iso-exon-new { fill: #c8471c; }
  .ja-iso-exon-stub { fill: #9fb0b7; }
  .ja-iso-arc { fill: none; stroke: #2c5368; opacity: 0.85; stroke-linecap: round; }
  .ja-iso-arc-novel { stroke: #c8471c; stroke-dasharray: 5 3; }
  .ja-iso-arc-unseen { stroke: #9fb0b7; opacity: 0.65; }
  .ja-iso-arc-label { font-size: 10.5px; fill: #48606c; font-weight: 600; }
  .ja-iso-arc-label-novel { fill: #a63612; }
  .ja-iso-site-line { stroke: #c8471c; stroke-width: 1; stroke-dasharray: 3 3; opacity: 0.7; }
  .ja-iso-ref-line { stroke: #9fb0b7; stroke-width: 1; }
  .ja-iso-ref-exon { fill: #8fa3ad; }
  .ja-iso-ref-closest { fill: #2c5368; }
  .ja-iso-tick { stroke: #9fb0b7; }
`;

// ---------------------------------------------------------------- form

function fillCohorts(cohort, compare) {
  const assembly = field('assembly').value;
  const list = cohortsFor(assembly);
  const primary = field('cohort');
  primary.replaceChildren(...list.map(c => el('option', {value: c}, names[c])));
  primary.value = list.includes(cohort) ? cohort : 'bulk';
  const second = field('compare');
  second.replaceChildren(el('option', {value: ''}, 'No comparison'), ...list.map(c => el('option', {value: c}, names[c])));
  second.value = compare != null && (compare === '' || list.includes(compare)) ? compare : defaultCompare(assembly);
  if (second.value === primary.value && !Object.keys(filters).length) second.value = '';
}

field('assembly').addEventListener('change', () => fillCohorts(field('cohort').value, field('compare').value));
field('cohort').addEventListener('change', () => {
  if (field('compare').value === field('cohort').value) field('compare').value = '';
});
field('compare').addEventListener('change', () => {
  if (field('compare').value && field('compare').value === field('cohort').value) {
    const alt = cohortsFor(field('assembly').value).find(c => c !== field('compare').value);
    if (alt) field('cohort').value = alt;
  }
});

function applyExample(ex) {
  clearFile();
  field('text').value = ex.text;
  field('format').value = ex.format;
  if (field('assembly').value !== 'GRCh38' && [...field('assembly').options].some(o => o.value === 'GRCh38')) {
    clearScope();
    field('assembly').value = 'GRCh38';
    fillCohorts(field('cohort').value, field('compare').value);
  }
}

$('iso-examples').replaceChildren(
  ...EXAMPLES.map(ex => el('button', {
    type: 'button',
    className: 'ja-eg-chip',
    title: 'Human GRCh38 example',
    onClick: () => {
      applyExample(ex);
      form.requestSubmit();
    },
  }, ex.label)),
);

function renderFileBadge() {
  const f = $('iso-file').files[0];
  const slot = $('iso-file-name');
  if (!f) {
    slot.replaceChildren();
    return;
  }
  slot.replaceChildren(
    el(
      'span',
      {className: 'ja-file-pill'},
      `${f.name} · ${fmt(Math.ceil(f.size / 1024))} KB`,
      el('button', {
        type: 'button',
        className: 'ja-file-pill-x',
        'aria-label': 'Remove uploaded file',
        onClick: () => clearFile(),
      }, '×'),
    ),
  );
}

function clearFile() {
  $('iso-file').value = '';
  renderFileBadge();
}

$('iso-file').addEventListener('change', renderFileBadge);
field('text').addEventListener('input', () => {
  if ($('iso-file').files.length) clearFile();
});
const textArea = field('text');
for (const evName of ['dragenter', 'dragover']) {
  textArea.addEventListener(evName, e => {
    e.preventDefault();
    textArea.classList.add('ja-drop-active');
  });
}
for (const evName of ['dragleave', 'drop']) {
  textArea.addEventListener(evName, e => {
    e.preventDefault();
    textArea.classList.remove('ja-drop-active');
  });
}
textArea.addEventListener('drop', e => {
  const file = e.dataTransfer?.files?.[0];
  if (!file) return;
  try {
    const dt = new DataTransfer();
    dt.items.add(file);
    $('iso-file').files = dt.files;
    renderFileBadge();
  } catch {
    // Fallback: read plain text files directly into textarea if DataTransfer assignment is unsupported.
    file.text().then(content => {
      clearFile();
      textArea.value = content;
    });
  }
});
$('iso-clear').addEventListener('click', () => {
  clearFile();
  field('text').value = '';
  field('text').focus();
});

const OPTION_KEYS = ['assembly', 'format', 'cohort', 'compare', 'min_reads', 'tolerance'];

function shareState() {
  const params = new URLSearchParams(filters);
  const text = field('text').value.trim();
  if (!$('iso-file').files.length && text && text.length <= SHARE_LIMIT) params.set('tx', text);
  for (const k of OPTION_KEYS) params.set(k, field(k).value);
  if (selected) params.set('sel', selected);
  history.replaceState(null, '', `?${params}`);
}

form.addEventListener('submit', async event => {
  event.preventDefault();
  const file = $('iso-file').files[0];
  if (!file && !field('text').value.trim()) {
    if ([...field('assembly').options].some(o => o.value === 'GRCh38')) {
      applyExample(EXAMPLES[0]);
    } else {
      renderFailure($('iso-message'), new Error('Paste a model or upload a file.'));
      return;
    }
  }
  const data = new FormData(form);
  const scope = {...filters};
  for (const [key, value] of Object.entries(scope)) data.set(key, value);
  if (file) data.delete('text');
  else data.delete('file');
  $('iso-message').replaceChildren(el('div', {className: 'ja-alert ja-alert-loading'}, 'Comparing with the reference and counting supporting runs…'));
  form.querySelector('.ja-iso-run').disabled = true;
  try {
    const res = await fetch(`${root}api/v1/isoform/`, {
      method: 'POST',
      body: data,
      headers: {'X-CSRFToken': field('csrfmiddlewaretoken')?.value || ''},
      credentials: 'same-origin',
    });
    if (res.redirected || !res.headers.get('content-type')?.includes('application/json')) {
      throw new Error('This session may have expired. Reload the page and sign in again.');
    }
    const json = await res.json();
    if (!res.ok) throw new Error(json.error || 'Analysis failed.');
    labelCohorts(json, scope, names);
    json.cohorts.forEach((c, i) => {
      c.exportKey = json.cohorts.length === 2 && json.cohorts[0].cohort === json.cohorts[1].cohort
        ? c.cohort + (i ? '_B' : '_A') : c.cohort;
    });
    result = json;
    const pick = pendingSelection != null ? pendingSelection : 0;
    selected = Number.isInteger(pick) && pick >= 0 && pick < json.transcripts.length ? pick : 0;
    pendingSelection = null;
    batchSort = '';
    intronSort = '';
    for (const k of Object.keys(groupSort)) delete groupSort[k];
    for (const k of Object.keys(groupFilter)) delete groupFilter[k];
    showAll.refs = false;
    showAll.groups = {};
    $('iso-message').replaceChildren();
    render();
    shareState();
  } catch (error) {
    $('iso-batch').hidden = true;
    $('iso-detail').hidden = true;
    renderFailure($('iso-message'), error);
  } finally {
    form.querySelector('.ja-iso-run').disabled = false;
  }
});

// ---------------------------------------------------------------- helpers

const primaryName = () => result.cohorts[0].displayName;
const cohortUnit = c => (c.dataset === 'gtexv2' ? 'records' : 'runs');

function browserLink(params) {
  const q = result.query;
  return `${root}?${new URLSearchParams({
    assembly: q.assembly,
    cohort: q.cohort,
    compare: q.compare || '',
    min_reads: q.min_reads,
    ...(params.cohort ? {} : cohortFilters(q)),
    ...params,
  })}`;
}

const junctionHref = r => browserLink({q: r.key, mode: 'exact', pin: r.key, tab: 'evidence'});
const locusHref = t => browserLink({q: `${t.chrom}:${t.lo}-${t.hi} (${t.strand})`, mode: 'contained', tab: 'overview'});

function classBadge(t) {
  const [tone, text] = CLASS_INFO[t.cls] || ['muted', ''];
  return el('span', {className: `ja-badge ja-iso-class ja-iso-class-${tone}`, title: text}, t.cls === t.class_label ? t.cls : `${t.cls} · ${t.class_label}`);
}

function closestText(t) {
  if (!t.closest) return el('span', {className: 'ja-muted'}, 'No overlapping reference transcript');
  return el(
    'span',
    null,
    el('strong', null, t.closest.symbol || t.closest.gene_id),
    ' · ',
    el('span', {className: 'ja-mono'}, t.closest.transcript_id),
    el('span', {className: 'ja-muted'}, ` · ${t.closest.shared}/${t.closest.introns} introns shared`),
  );
}

function share(n, d) {
  if (n == null) return el('span', {className: 'ja-muted'}, '—');
  return el('span', {className: 'ja-iso-share'}, el('strong', null, fmt(n)), el('small', {className: 'ja-muted'}, d ? ` ${pct(n, d)}` : ''));
}

// ---------------------------------------------------------------- batch table

function render() {
  const many = result.transcripts.length > 1;
  $('iso-batch').hidden = !many;
  if (many) renderBatch();
  renderDetail();
}

function renderBatch() {
  const c0 = result.cohorts[0];
  const getters = {
    name: t => t.name,
    pos: t => `${t.chrom}:${String(t.lo).padStart(10, '0')}`,
    cls: t => t.cls,
    gene: t => t.gene?.symbol || '',
    novel: t => t.novel_introns,
    sites: t => t.new_sites,
    novel_runs: t => t.support[0]?.novel_runs,
    full: t => t.support[0]?.all_runs,
  };
  const order = sortLocal(result.transcripts.map((t, i) => ({...t, index: i})), batchSort, getters);
  const head = sortableHead([
    {label: 'Model', sort: 'name', first: 'asc', align: 'left'},
    {label: 'Location', sort: 'pos', first: 'asc', align: 'left'},
    {label: 'Class', sort: 'cls', first: 'asc', align: 'left'},
    {label: 'Gene · closest reference', sort: 'gene', first: 'asc', align: 'left'},
    {label: 'Novel introns', sort: 'novel'},
    {label: 'New sites', sort: 'sites'},
    {label: 'Main difference', align: 'left'},
    {label: 'All novel junctions', sort: 'novel_runs', title: `${primaryName()} ${cohortUnit(c0)} carrying every novel junction of the model`},
    {label: 'Full chain', sort: 'full', title: `${primaryName()} ${cohortUnit(c0)} carrying every intron of the model`},
  ], batchSort, next => {
    batchSort = next;
    renderBatch();
  });
  const body = el('tbody', null, ...order.map((t, posIdx) => el(
    'tr',
    {
      className: `ja-iso-row ${t.index === selected ? 'ja-iso-row-active' : ''}`,
      tabIndex: 0,
      onClick: () => select(t.index),
      onKeydown: e => {
        if (e.key === 'Enter' || e.key === ' ') {
          e.preventDefault();
          select(t.index);
        } else if (e.key === 'ArrowDown' && posIdx + 1 < order.length) {
          e.preventDefault();
          select(order[posIdx + 1].index, false);
        } else if (e.key === 'ArrowUp' && posIdx > 0) {
          e.preventDefault();
          select(order[posIdx - 1].index, false);
        }
      },
    },
    el('td', {className: 'ja-left'}, el('strong', null, t.name)),
    el('td', {className: 'ja-left ja-mono'}, `${t.chrom}:${fmt(t.lo)}–${fmt(t.hi)} (${t.strand})`),
    el('td', {className: 'ja-left'}, classBadge(t)),
    el('td', {className: 'ja-left'}, t.closest ? [el('strong', null, t.closest.symbol), ' ', el('span', {className: 'ja-mono ja-muted'}, t.closest.transcript_id)] : (t.gene?.symbol || '—')),
    el('td', null, `${fmt(t.novel_introns)} / ${fmt(t.introns.length)}`),
    el('td', null, fmt(t.new_sites)),
    el('td', {className: 'ja-left ja-iso-diff-cell'}, t.events[0]?.text || (t.cls === 'FSM' ? 'Same intron chain' : '—')),
    el('td', null, t.support[0]?.novel_runs == null ? el('span', {className: 'ja-muted'}, 'none novel') : share(t.support[0].novel_runs, c0.eligible)),
    el('td', null, share(t.support[0]?.all_runs, c0.eligible)),
  )));
  $('iso-batch').replaceChildren(
    el('div', {className: 'ja-bar'}, el('div', null,
      el('h2', null, `${result.transcripts.length} models`),
      el('p', {className: 'ja-muted'}, `Parsed as ${result.format.toUpperCase()} · ${result.query.assembly} · reads/run ≥ ${result.query.min_reads}. Select a row for details.`),
    ), el('button', {type: 'button', className: 'ja-btn-ghost', onClick: exportTsv}, 'Download TSV')),
    ...[globalWarnings()].filter(Boolean),
    el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table ja-iso-batch-table'}, head, body)),
  );
}

function globalWarnings() {
  if (!result.warnings?.length) return null;
  return el('div', {className: 'ja-alert ja-iso-warn'}, el('strong', null, 'Input notes'), el('ul', null, ...result.warnings.map(w => el('li', null, w))));
}

function select(i, scroll = true) {
  selected = i;
  showAll.refs = false;
  showAll.groups = {};
  render();
  shareState();
  if (scroll) $('iso-detail').scrollIntoView({behavior: 'smooth', block: 'start'});
}

function exportTsv() {
  const cols = ['model', 'chrom', 'start', 'end', 'strand', 'class', 'gene', 'closest_transcript', 'shared_introns', 'introns', 'novel_introns', 'new_sites', 'differences'];
  for (const c of result.cohorts) cols.push(`${c.exportKey}_novel_runs`, `${c.exportKey}_full_chain_runs`, `${c.exportKey}_eligible`);
  const rows = result.transcripts.map(t => {
    const row = [t.name, t.chrom, t.lo, t.hi, t.strand, t.cls, t.gene?.symbol || '', t.closest?.transcript_id || '', t.closest?.shared ?? '', t.introns.length, t.novel_introns, t.new_sites, t.events.map(e => e.text).join('; ')];
    t.support.forEach((s, i) => row.push(s.novel_runs ?? '', s.all_runs, result.cohorts[i].eligible));
    return row;
  });
  downloadTsv('junctionatlas-isoforms.tsv', cols, rows);
}

function exportIntronsTsv(t) {
  const cols = ['model', 'intron_number', 'key', 'chrom', 'start', 'end', 'strand', 'length', 'reference', 'donor_known', 'acceptor_known', 'left_motif', 'right_motif', 'snaptron_annotated'];
  for (const c of result.cohorts) cols.push(`${c.exportKey}_runs`, `${c.exportKey}_eligible`, `${c.exportKey}_groups`, `${c.exportKey}_reads`, `${c.exportKey}_source_runs`);
  const sorted = [...t.introns].sort((a, b) => a.number - b.number);
  const rows = sorted.map(r => {
    const row = [t.name, r.number, r.key, r.chrom, r.lo, r.hi, r.strand, r.length, r.reference, r.donor_known ?? '', r.acceptor_known ?? '', r.left_motif || '', r.right_motif || '', r.snaptron_annotated ?? ''];
    result.cohorts.forEach((c, i) => {
      const tr = r.tracks[i] || {};
      row.push(tr.runs ?? 0, c.eligible, tr.studies ?? 0, tr.reads ?? 0, tr.source_runs ?? 0);
    });
    return row;
  });
  const slug = t.name.replace(/[^A-Za-z0-9_.-]+/g, '_');
  downloadTsv(`junctionatlas-introns-${slug}.tsv`, cols, rows);
}

// ---------------------------------------------------------------- detail

function renderDetail() {
  const t = result.transcripts[selected];
  const panel = $('iso-detail');
  panel.hidden = false;
  const c0 = result.cohorts[0];
  const s0 = t.support[0];
  const novelKeys = t.introns.filter(r => r.novel).map(r => r.key);
  const tiles = [
    tile(fmt(t.introns.length), 'Introns', `${fmt(t.novel_introns)} not in the reference`),
    tile(fmt(t.new_sites), 'New splice sites', 'donor or acceptor absent from the reference'),
    tile(fmt(t.new_exons), 'New exons', 'internal exons overlapping no reference exon'),
  ];
  if (s0) {
    if (s0.novel_runs != null) {
      tiles.push(tile(fmt(s0.novel_runs), `${cohortUnit(c0)} with every novel junction`, `${pct(s0.novel_runs, c0.eligible)} of ${fmt(c0.eligible)} · ${primaryName()}`, 'accent'));
    }
    tiles.push(tile(fmt(s0.all_runs), `${cohortUnit(c0)} with the full intron chain`, `${pct(s0.all_runs, c0.eligible)} · ${fmt(s0.group_count)} ${c0.field === 'tissue' ? 'tissues' : c0.field === 'cancer_type' ? 'cancer types' : 'studies'}`));
  }
  const hero = el(
    'section',
    {className: 'ja-card-surface ja-iso-hero'},
    el('div', {className: 'ja-iso-hero-head'},
      el('div', null,
        el('h2', null, t.name, ' ', classBadge(t)),
        el('p', {className: 'ja-iso-meta'},
          el('span', {className: 'ja-mono'}, `${t.chrom}:${fmt(t.lo)}–${fmt(t.hi)} (${t.strand})`),
          ' · ', closestText(t),
          t.antisense.length ? el('span', {className: 'ja-muted'}, ` · antisense to ${t.antisense.join(', ')}`) : null,
        ),
        el('p', {className: 'ja-muted ja-iso-class-text'}, CLASS_INFO[t.cls]?.[1] || ''),
      ),
      el('div', {className: 'ja-action-group'},
        result.transcripts.length > 1
          ? el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Switch model'},
              el('button', {type: 'button', className: 'ja-seg-btn', disabled: selected <= 0, onClick: () => select(selected - 1, false)}, '← Prev'),
              el('span', {className: 'ja-seg-status'}, `${selected + 1} / ${result.transcripts.length}`),
              el('button', {type: 'button', className: 'ja-seg-btn', disabled: selected >= result.transcripts.length - 1, onClick: () => select(selected + 1, false)}, 'Next →'),
            )
          : null,
        el('a', {className: 'ja-btn-ghost', href: locusHref(t)}, 'Open region in junction browser'),
        t.introns.length ? el('button', {type: 'button', className: 'ja-btn-ghost', onClick: e => copyText(t.introns.map(r => r.key).join('\n'), e.currentTarget)}, 'Copy junctions') : null,
        result.transcripts.length === 1 ? el('button', {type: 'button', className: 'ja-btn-ghost', onClick: exportTsv}, 'Download TSV') : null,
      ),
    ),
    el('div', {className: 'ja-iso-tiles'}, ...tiles),
    t.events.length
      ? el('div', {className: 'ja-iso-events'}, el('h3', null, `Differences from ${t.closest?.transcript_id || 'the reference'}`), el('ul', null, ...t.events.map(e => el('li', {className: `ja-iso-ev ja-iso-ev-${e.kind}`}, e.text))))
      : t.cls === 'FSM' ? el('p', {className: 'ja-iso-events'}, 'Same intron chain as ', el('span', {className: 'ja-mono'}, t.closest.transcript_id), '.') : null,
    t.warnings.length ? el('div', {className: 'ja-alert ja-iso-warn'}, el('ul', null, ...t.warnings.map(w => el('li', null, w)))) : null,
    !result.transcripts.length || result.transcripts.length === 1 ? globalWarnings() : null,
    novelKeys.length ? el('p', {className: 'ja-muted ja-iso-novel-links'}, 'Novel junction evidence: ', ...novelKeys.flatMap((k, i) => [i ? ' · ' : '', el('a', {className: 'ja-mono', href: junctionHref({key: k})}, k)])) : null,
  );
  const figureCard = el('section', {className: 'ja-card-surface ja-iso-figure-card'});
  panel.replaceChildren(hero, figureCard, intronTable(t), ...t.support.map((s, i) => supportCard(t, s, i)), caveats());
  drawFigure(figureCard, t);
}

function tile(value, label, note, tone = '') {
  return el('div', {className: `ja-iso-tile ${tone ? `ja-iso-tile-${tone}` : ''}`}, el('b', null, value), el('span', null, label), note ? el('small', null, note) : null);
}

function intronTable(t) {
  const cohorts = result.cohorts;
  const getters = {number: r => r.number, length: r => r.length, ref: r => r.reference};
  cohorts.forEach((c, i) => { getters[`runs${i}`] = r => r.tracks[i]?.runs; });
  const rows = sortLocal([...t.introns].sort((a, b) => a.number - b.number), intronSort, getters);
  const cols = [
    {label: '#', sort: 'number', first: 'asc'},
    {label: 'Intron', align: 'left'},
    {label: 'Length', sort: 'length'},
    {label: 'Reference', sort: 'ref', first: 'asc', align: 'left'},
    {label: 'Motif'},
    {label: 'Snaptron'},
    ...cohorts.flatMap((c, i) => [{label: `${c.displayName} ${cohortUnit(c)}`, sort: `runs${i}`}, {label: c.field === 'tissue' ? 'Tissues' : 'Studies'}]),
    {label: 'All runs, any depth', title: 'Runs with ≥1 read in the whole source compilation (Snaptron samples_count)'},
  ];
  const head = sortableHead(cols, intronSort, next => {
    intronSort = next;
    const card = $('iso-detail').querySelector('.ja-iso-introns');
    card.replaceWith(intronTable(t));
  });
  const body = el('tbody', null, ...rows.map(r => el(
    'tr',
    {className: r.novel ? 'ja-iso-novel' : ''},
    el('td', null, r.number),
    el('td', {className: 'ja-left'},
      el('a', {className: 'ja-mono', href: junctionHref(r), title: 'Open junction evidence'}, `${r.chrom}:${fmt(r.lo)}–${fmt(r.hi)}`),
      r.shifted_from ? el('small', {className: 'ja-muted ja-iso-shift'}, ` snapped from ${fmt(r.shifted_from[0])}–${fmt(r.shifted_from[1])}`) : null,
    ),
    el('td', null, fmt(r.length)),
    el('td', {className: 'ja-left'}, refBadge(r.reference), r.novel ? siteNote(r) : null),
    el('td', null, motifBadge(r.left_motif, r.right_motif, r.strand)),
    el('td', null, r.snaptron_annotated == null ? el('span', {className: 'ja-muted'}, '—') : el('span', {className: `ja-badge ${r.snaptron_annotated ? 'ja-badge-subtle' : 'ja-badge-warn'}`}, r.snaptron_annotated ? 'Annotated' : 'Unannotated')),
    ...cohorts.flatMap((c, i) => [el('td', null, detectionCell(r.tracks[i]?.runs || 0, c.eligible)), el('td', null, fmt(r.tracks[i]?.studies || 0))]),
    el('td', null, fmt(r.tracks[0]?.source_runs || 0)),
  )));
  return el(
    'section',
    {className: 'ja-card-surface ja-iso-introns'},
    el('div', {className: 'ja-bar'},
      el('div', null,
        el('h3', null, 'Introns'),
        el('p', {className: 'ja-muted'}, `Numbered 5′→3′ along the model. Counts use ${cohortUnit(result.cohorts[0])} with ≥ ${result.query.min_reads} reads. Select an intron to open its full evidence.`),
      ),
      t.introns.length ? el('button', {type: 'button', className: 'ja-btn-ghost', onClick: () => exportIntronsTsv(t)}, 'Download introns TSV') : null,
    ),
    el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table'}, head, body)),
  );
}

function siteNote(r) {
  if (r.reference === 'recombined') return el('small', {className: 'ja-iso-site'}, 'both sites known');
  const parts = [];
  if (r.donor_known === false) parts.push('new donor');
  if (r.acceptor_known === false) parts.push('new acceptor');
  return parts.length ? el('small', {className: 'ja-iso-site ja-iso-site-new'}, parts.join(' · ')) : null;
}

function supportCard(t, s, i) {
  const c = result.cohorts[i];
  const unit = cohortUnit(c);
  const k = t.introns.length;
  const label = c.field === 'tissue' ? 'Tissue' : c.field === 'cancer_type' ? 'Cancer type' : 'Study';
  const card = el('section', {className: 'ja-card-surface ja-iso-support'});
  if (!k || t.strand === '.') {
    card.append(el('h3', null, `${c.displayName}`), el('p', {className: 'ja-muted'}, 'No junctions to look up for this model.'));
    return card;
  }
  const max = Math.max(1, ...s.histogram.slice(1));
  const hist = el('div', {className: `ja-iso-hist ${k > 18 ? 'ja-iso-hist-wide' : ''}`, role: 'img', 'aria-label': `${unit} by number of model introns detected`},
    ...s.histogram.slice(1).map((n, j) => el('div', {className: `ja-iso-hist-col ${j + 1 === k ? 'ja-iso-hist-full' : ''}`, title: `${fmt(n)} ${unit} detect ${j + 1} of ${k} introns`},
      el('span', {className: 'ja-iso-hist-n'}, n ? fmt(n) : ''),
      el('span', {className: 'ja-iso-hist-bar', style: {height: `${n ? Math.max(2, (70 * n) / max) : 0}%`}}),
      el('span', {className: 'ja-iso-hist-k'}, j + 1),
    )),
  );
  const getters = {
    label: g => g.label,
    eligible: g => g.eligible,
    novel: g => g.novel_runs,
    novel_frac: g => (g.novel_runs == null ? null : g.novel_runs / g.eligible),
    full: g => g.full_runs,
    full_frac: g => g.full_runs / g.eligible,
  };
  const hasNovel = s.novel_runs != null;
  const term = (groupFilter[i] || '').trim().toLowerCase();
  const filteredGroups = term
    ? s.groups.filter(g => `${g.label || ''} ${g.title || ''}`.toLowerCase().includes(term))
    : s.groups;
  const sorted = sortLocal(filteredGroups, groupSort[i] || '', getters);
  const limit = showAll.groups[i] ? sorted.length : 15;
  const groupAtlasHref = g => {
    return browserLink({
      cohort: c.cohort,
      compare: '',
      q: `${t.chrom}:${t.lo}-${t.hi} (${t.strand})`,
      mode: 'contained',
      tab: 'overview',
      [c.field]: g.label,
      ...(c.filters.rail_ids ? {rail_ids: c.filters.rail_ids.join(','), name_a: result.query[i ? 'name_b' : 'name_a'] || ''} : {}),
    });
  };
  const head = sortableHead([
    {label, sort: 'label', first: 'asc', align: 'left'},
    {label: `Eligible ${unit}`, sort: 'eligible'},
    ...(hasNovel ? [{label: 'All novel junctions', sort: 'novel_frac', title: 'Share of the group carrying every novel junction'}] : []),
    {label: 'Full intron chain', sort: 'full_frac', title: 'Share of the group carrying every intron of the model'},
    {label: ''},
  ], groupSort[i] || '', next => {
    groupSort[i] = next;
    card.replaceWith(supportCard(t, s, i));
  });
  const body = el('tbody', null, ...sorted.slice(0, limit).map(g => el(
    'tr',
    null,
    el('td', {className: 'ja-left ja-iso-group-cell'}, c.field === 'study' ? srcLink(g.label) : el('strong', null, g.label), g.title ? el('small', {title: g.title}, g.title) : null),
    el('td', null, fmt(g.eligible)),
    ...(hasNovel ? [el('td', null, detectionCell(g.novel_runs, g.eligible))] : []),
    el('td', null, detectionCell(g.full_runs, g.eligible)),
    el('td', null, el('a', {className: 'ja-pill-link', href: groupAtlasHref(g), title: `Browse this locus filtered to ${g.label}`}, 'Browse ↗')),
  )));
  const searchBox = s.groups.length > 5
    ? el('input', {
        type: 'search',
        className: 'ja-inline-search ja-iso-group-search',
        value: groupFilter[i] || '',
        placeholder: `Filter ${label.toLowerCase()}s…`,
        'aria-label': `Filter ${label.toLowerCase()}s`,
        onInput: e => {
          groupFilter[i] = e.target.value;
          const pos = e.target.selectionStart;
          const next = supportCard(t, s, i);
          card.replaceWith(next);
          const inp = next.querySelector('.ja-iso-group-search');
          if (inp) {
            inp.focus();
            if (pos != null) inp.setSelectionRange(pos, pos);
          }
        },
      })
    : null;
  card.append(
    el('div', {className: 'ja-bar'},
      el('div', null,
        el('h3', null, `Where it is found · ${c.displayName}`, i ? el('span', {className: 'ja-badge ja-badge-subtle'}, 'Comparison') : null),
        el('p', {className: 'ja-muted'}, `${fmt(c.eligible)} eligible ${unit}${Object.keys(c.filters || {}).length ? ' (filtered)' : ''}. A ${unit.replace(/s$/, '')} counts when it has ≥ ${result.query.min_reads} reads on a junction.`),
      ),
      searchBox,
    ),
    el('div', {className: 'ja-iso-support-grid'},
      el('div', null,
        el('div', {className: 'ja-iso-tiles ja-iso-tiles-small'},
          hasNovel ? tile(fmt(s.novel_runs), `${unit} with all novel junctions`, pct(s.novel_runs, c.eligible), 'accent') : null,
          tile(fmt(s.all_runs), `${unit} with all ${k} introns`, pct(s.all_runs, c.eligible)),
          tile(fmt(s.histogram[0]), `${unit} with none`, pct(s.histogram[0], c.eligible)),
        ),
        el('h4', null, `${unit[0].toUpperCase() + unit.slice(1)} by number of model introns detected`),
        hist,
      ),
      el('div', null,
        s.groups.length
          ? sorted.length
            ? [
                el('div', {className: 'ja-scroll ja-iso-groups'}, el('table', {className: 'ja-table'}, head, body)),
                sorted.length > 15 ? el('button', {type: 'button', className: 'ja-btn-ghost', onClick: () => { showAll.groups[i] = !showAll.groups[i]; card.replaceWith(supportCard(t, s, i)); }}, showAll.groups[i] ? 'Show top 15' : `Show all ${fmt(sorted.length)}${!term && s.group_count > sorted.length ? ` of ${fmt(s.group_count)}` : ''}`) : null,
              ]
            : el('p', {className: 'ja-muted'}, `No ${label.toLowerCase()}s match “${groupFilter[i]}”.`)
          : el('p', {className: 'ja-muted'}, `No ${label.toLowerCase()} has a ${unit.replace(/s$/, '')} with ${hasNovel ? 'all novel junctions or ' : ''}the full chain.`),
      ),
    ),
  );
  return card;
}

function caveats() {
  return el('p', {className: 'ja-table-note ja-iso-caveat'},
    'Junction data come from short reads. Finding every junction of a model in one run is consistent with that isoform but does not prove that the junctions sit on one molecule. ',
    'Transcript starts and ends, retained introns and single-exon models cannot be confirmed from junction counts. ',
    'Classes follow SQANTI conventions against the selected GENCODE release.');
}

// ---------------------------------------------------------------- figure

function svgNode(tag, attrs, parent, text) {
  const n = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) if (v != null) n.setAttribute(k, v);
  if (text != null) n.textContent = text;
  if (parent) parent.append(n);
  return n;
}

// Exonic bases keep their size; intronic gaps shrink logarithmically.
function makeScale(lo, hi, blocks, x0, x1) {
  if (scale === 'genomic') {
    const k = (x1 - x0) / Math.max(1, hi - lo);
    return p => x0 + (p - lo) * k;
  }
  const merged = [];
  for (const [a, b] of blocks.map(([a, b]) => [Math.max(a, lo), Math.min(b, hi)]).filter(([a, b]) => a <= b).sort((p, q) => p[0] - q[0])) {
    const last = merged[merged.length - 1];
    if (last && a <= last[1] + 1) last[1] = Math.max(last[1], b);
    else merged.push([a, b]);
  }
  const gap = g => (g <= 0 ? 0 : g <= 120 ? g : 120 + 28 * Math.log2(1 + (g - 120) / 120));
  const knots = [[lo, 0]];
  let acc = 0;
  let cur = lo;
  for (const [a, b] of merged) {
    acc += gap(a - cur);
    knots.push([a, acc]);
    acc += b - a + 1;
    knots.push([b + 1, acc]);
    cur = b + 1;
  }
  acc += gap(hi - cur);
  knots.push([hi, acc]);
  const k = (x1 - x0) / Math.max(1, acc);
  return p => {
    let j = 1;
    while (j < knots.length - 1 && knots[j][0] < p) j++;
    const [pa, va] = knots[j - 1];
    const [pb, vb] = knots[j];
    const f = pb === pa ? 0 : Math.min(1, Math.max(0, (p - pa) / (pb - pa)));
    return x0 + (va + f * (vb - va)) * k;
  };
}

function drawFigure(card, t) {
  const refs = [...t.references];
  const shared = r => {
    const set = new Set(r.exons.slice(1).map((e, i) => `${r.exons[i][1] + 1}-${e[0] - 1}`));
    return t.introns.filter(x => set.has(`${x.lo}-${x.hi}`)).length;
  };
  refs.sort((a, b) => Number(b.transcript_id === t.closest?.transcript_id) - Number(a.transcript_id === t.closest?.transcript_id) || shared(b) - shared(a));
  const refExons = new Set(refs.flatMap(r => r.exons.map(e => `${e[0]}-${e[1]}`)));
  const refBounds = new Set(refs.flatMap(r => r.exons.flatMap(e => [`s${e[0]}`, `e${e[1]}`])));
  const modelExons = t.exons.map((e, i) => {
    const stub = !t.ends_known && (i === 0 || i === t.exons.length - 1);
    const known = refExons.has(`${e[0]}-${e[1]}`);
    const overlaps = refs.some(r => r.exons.some(x => x[0] <= e[1] && e[0] <= x[1]));
    const edge = refBounds.has(`s${e[0]}`) || refBounds.has(`e${e[1]}`);
    return {lo: e[0], hi: e[1], stub, tone: stub ? 'stub' : known ? 'known' : overlaps || edge ? 'partial' : 'new'};
  });
  // 'model' frames the model with a margin; 'gene' extends to every reference transcript.
  let lo = t.lo;
  let hi = t.hi;
  if (extent === 'gene') {
    for (const r of refs) {
      lo = Math.min(lo, r.exons[0][0]);
      hi = Math.max(hi, r.exons[r.exons.length - 1][1]);
    }
  }
  const margin = extent === 'gene' ? (hi - lo) * 0.01 : Math.max(250, (hi - lo) * 0.08);
  lo = Math.max(1, Math.floor(lo - margin));
  hi = Math.ceil(hi + margin);
  const inView = refs.filter(r => r.exons[0][0] <= hi && r.exons[r.exons.length - 1][1] >= lo);
  const shown = showAll.refs ? inView : inView.slice(0, 10);
  const clip = ([a, b]) => [Math.max(a, lo), Math.min(b, hi)];

  const wrap = el('div', {className: 'ja-iso-figure'});
  const controls = el('div', {className: 'ja-action-group'},
    el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'View extent'},
      ...[['model', 'Model region'], ['gene', 'Whole gene']].map(([v, label]) => el('button', {
        type: 'button',
        className: 'ja-seg-btn',
        'aria-pressed': String(extent === v),
        onClick: () => { extent = v; drawFigure(card, t); },
      }, label)),
    ),
    el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Horizontal scale'},
      ...[['compressed', 'Compressed introns'], ['genomic', 'Genomic scale']].map(([v, label]) => el('button', {
        type: 'button',
        className: 'ja-seg-btn',
        'aria-pressed': String(scale === v),
        onClick: () => { scale = v; drawFigure(card, t); },
      }, label)),
    ),
    inView.length > 10 ? el('button', {type: 'button', className: 'ja-btn-ghost', onClick: () => { showAll.refs = !showAll.refs; drawFigure(card, t); }}, showAll.refs ? 'Show 10 references' : `Show all ${inView.length} references`) : null,
    el('button', {
      type: 'button',
      className: 'ja-btn-ghost',
      title: 'Download this isoform diagram as SVG',
      onClick: () => {
        const slug = t.name.replace(/[^A-Za-z0-9_.-]+/g, '_');
        downloadSvg(wrap.querySelector('svg'), `junctionatlas-isoform-${slug}.svg`, ISO_SVG_CSS);
      },
    }, 'Download SVG'),
  );
  card.replaceChildren(
    el('div', {className: 'ja-bar'},
      el('div', null,
        el('h3', null, 'Model against reference transcripts'),
        el('p', {className: 'ja-muted'}, `${t.gene?.symbol || 'Overlapping'} ${t.reference_count ? `· ${t.reference_count} reference transcripts` : '· no reference transcripts on this strand'}. Arcs are model introns; thickness follows supporting ${cohortUnit(result.cohorts[0])}.`),
      ),
      controls,
    ),
    wrap,
    el('div', {className: 'ja-iso-legend'},
      ...[['known', 'Exon in reference'], ['partial', 'Exon with a new boundary'], ['new', 'New exon'], ['stub', 'Unknown end (junction input)']].map(([k, label]) => el('span', null, el('i', {className: `ja-iso-sw ja-iso-sw-${k}`}), label)),
      el('span', null, el('i', {className: 'ja-iso-sw ja-iso-sw-arc'}), 'Novel intron'),
      el('span', null, el('i', {className: 'ja-iso-sw ja-iso-sw-site'}), 'New splice site'),
    ),
  );
  const width = Math.max(820, wrap.clientWidth || card.clientWidth - 40);
  const left = 210;
  const right = width - 16;
  const x = makeScale(lo, hi, [...t.exons, ...shown.flatMap(r => r.exons)], left, right);
  const runs = t.introns.map(r => r.tracks[0]?.runs || 0);
  const maxRuns = Math.max(1, ...runs);
  const arcTop = 64;
  const modelY = arcTop + 30;
  const refTop = modelY + 46;
  const rowH = 19;
  const height = refTop + shown.length * rowH + 30;
  const svg = svgNode('svg', {viewBox: `0 0 ${width} ${height}`, width: '100%', role: 'img', 'aria-label': `${t.name} drawn over reference transcripts`, class: 'ja-iso-svg'});

  // New splice sites: a guide through every row.
  const sites = new Set();
  for (const r of t.introns) {
    const leftSite = r.lo;
    const rightSite = r.hi;
    const leftKnown = r.strand === '-' ? r.acceptor_known : r.donor_known;
    const rightKnown = r.strand === '-' ? r.donor_known : r.acceptor_known;
    if (leftKnown === false) sites.add(leftSite - 0.5);
    if (rightKnown === false) sites.add(rightSite + 0.5);
  }
  for (const p of sites) {
    svgNode('line', {x1: x(p), x2: x(p), y1: modelY - 14, y2: height - 22, class: 'ja-iso-site-line'}, svg);
  }

  // Model row.
  svgNode('text', {x: 8, y: modelY + 4, class: 'ja-iso-label ja-iso-label-model'}, svg, t.name.length > 28 ? `${t.name.slice(0, 27)}…` : t.name);
  svgNode('line', {x1: x(t.lo), x2: x(t.hi), y1: modelY, y2: modelY, class: 'ja-iso-backbone'}, svg);
  t.introns.forEach((r, k) => {
    const a = x(r.lo - 0.5);
    const b = x(r.hi + 0.5);
    const h = Math.min(arcTop - 8, 16 + (b - a) * 0.25);
    const w = 1 + 4 * Math.sqrt(runs[k] / maxRuns);
    const link = svgNode('a', {href: junctionHref(r)}, svg);
    const path = svgNode('path', {d: `M${a},${modelY - 7} C${a},${modelY - 7 - h} ${b},${modelY - 7 - h} ${b},${modelY - 7}`, class: `ja-iso-arc ${r.novel ? 'ja-iso-arc-novel' : ''} ${runs[k] ? '' : 'ja-iso-arc-unseen'}`, 'stroke-width': w.toFixed(2)}, link);
    svgNode('title', {}, path, `Intron ${r.number}: ${r.key}\n${r.reference}${r.novel ? ' (novel)' : ''} · ${fmt(runs[k])} ${cohortUnit(result.cohorts[0])} in ${primaryName()}`);
    if (r.novel || b - a > 46) {
      svgNode('text', {x: (a + b) / 2, y: modelY - 11 - h * 0.75, class: `ja-iso-arc-label ${r.novel ? 'ja-iso-arc-label-novel' : ''}`, 'text-anchor': 'middle'}, link, fmt(runs[k]));
    }
  });
  for (const e of modelExons) {
    const rect = svgNode('rect', {x: x(e.lo - 0.5), y: modelY - 7, width: Math.max(1.5, x(e.hi + 0.5) - x(e.lo - 0.5)), height: 14, rx: 2, class: `ja-iso-exon ja-iso-exon-${e.tone}`}, svg);
    svgNode('title', {}, rect, `${e.stub ? 'Unknown terminal exon' : `Exon ${fmt(e.lo)}–${fmt(e.hi)} (${fmt(e.hi - e.lo + 1)} bp)`}`);
  }
  const strandMark = t.strand === '-' ? '◀ 5′ → 3′ runs leftward' : t.strand === '+' ? '5′ → 3′ runs rightward ▶' : '';
  svgNode('text', {x: 8, y: modelY + 20, class: 'ja-iso-sub'}, svg, strandMark);

  // Reference rows.
  svgNode('text', {x: 8, y: refTop - 12, class: 'ja-iso-sub'}, svg, `Reference (${t.gene?.symbol || '—'})`);
  shown.forEach((r, n) => {
    const y = refTop + n * rowH + 6;
    const isClosest = r.transcript_id === t.closest?.transcript_id;
    svgNode('text', {x: 8, y: y + 4, class: `ja-iso-label ${isClosest ? 'ja-iso-label-closest' : ''}`}, svg, `${isClosest ? '★ ' : ''}${r.transcript_id}`);
    const [ra, rb] = clip([r.exons[0][0], r.exons[r.exons.length - 1][1]]);
    svgNode('line', {x1: x(ra), x2: x(rb), y1: y, y2: y, class: 'ja-iso-ref-line'}, svg);
    for (const [a, b] of r.exons.filter(e => e[1] >= lo && e[0] <= hi).map(clip)) {
      svgNode('rect', {x: x(a - 0.5), y: y - 5, width: Math.max(1.2, x(b + 0.5) - x(a - 0.5)), height: 10, rx: 1.5, class: `ja-iso-ref-exon ${isClosest ? 'ja-iso-ref-closest' : ''}`}, svg);
    }
  });

  // Axis.
  const axisY = height - 14;
  if (scale === 'genomic') {
    for (const tick of niceTicks(lo, hi, 8)) {
      svgNode('line', {x1: x(tick), x2: x(tick), y1: axisY - 8, y2: axisY - 4, class: 'ja-iso-tick'}, svg);
      svgNode('text', {x: x(tick), y: axisY + 6, 'text-anchor': 'middle', class: 'ja-iso-sub'}, svg, fmt(tick));
    }
  } else {
    svgNode('text', {x: left, y: axisY + 6, class: 'ja-iso-sub'}, svg, `${t.chrom}:${fmt(lo)}`);
    svgNode('text', {x: right, y: axisY + 6, 'text-anchor': 'end', class: 'ja-iso-sub'}, svg, `${fmt(hi)} · introns compressed`);
  }
  wrap.append(svg);
}

// ---------------------------------------------------------------- startup

(function start() {
  const p = new URLSearchParams(location.search);
  const assembly = p.get('assembly');
  if (assembly && [...field('assembly').options].some(o => o.value === assembly)) field('assembly').value = assembly;
  showScope();
  fillCohorts(p.get('cohort'), p.has('compare') ? p.get('compare') : null);
  for (const k of ['format', 'min_reads', 'tolerance']) if (p.get(k)) field(k).value = p.get(k);
  if (p.get('tx')) {
    field('text').value = p.get('tx');
    pendingSelection = Number(p.get('sel') || 0);
    form.requestSubmit();
  }
})();
