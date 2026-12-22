// Diseases: junctions that change the same way in independent studies of one tissue.
import {debounce, el, fmt, pos, renderFailure} from './dom.js';
import {fetchHighlights, highlightsTsvUrl, hlKey} from './highlights-api.js';
import {starButton} from './shortlist.js';
import {changeStrip} from './topics.js';

const LIMIT = 100;
const COLUMNS_LIMIT = 12; // More studies than this are drawn as one strip.
const CHANGE = 0.05;
const MATERIAL = {cells: 'Sorted or cultured cells', ipsc: 'Grown from stem cells or reprogrammed'};
const plural = (n, one, many = `${one}s`) => `${fmt(n)} ${n === 1 ? one : many}`;
const points = change => {
  const n = Math.round(Math.abs(change) * 100);
  return n ? `${change > 0 ? '+' : '−'}${n}` : '0';
};
const chanceText = chance => chance < 0.01 ? '<1%' : `${Math.round(chance * 100)}%`;
const plainClick = event => event.button === 0 && !event.metaKey && !event.ctrlKey && !event.shiftKey && !event.altKey;
const simple = text => String(text || '').toLowerCase().replace(/[^a-z0-9 ]/g, '');

let index = null;
export function loadDiseases(api) {
  index ||= fetchHighlights(api, {view: 'diseases'}).then(data => data.rows || []).catch(error => {
    index = null;
    throw error;
  });
  return index;
}

/* One entry per disease, led by the tissue with the longest list. */
export function byDisease(rows) {
  const found = new Map();
  for (const row of rows) {
    if (!found.has(row.disease)) found.set(row.disease, {disease: row.disease, label: row.label, groups: []});
    found.get(row.disease).groups.push(row);
  }
  return [...found.values()];
}

/* genes: also match the leading genes, which suits filtering but not a search for a disease. */
export function matchDiseases(rows, text, genes = true) {
  if (!String(text || '').trim()) return byDisease(rows);
  const words = simple(text).split(/\s+/).filter(Boolean);
  if (!words.length) return [];
  return byDisease(rows).filter(item => {
    const names = simple([item.label, item.disease, ...item.groups.flatMap(g => [g.group, ...(genes ? g.top_genes || [] : [])])].join(' '));
    return words.every(word => names.includes(word));
  });
}

function pageLink(query, open, label) {
  return el('a', {className: 'ja-link', href: '?' + new URLSearchParams(query), onClick: event => {
    if (!plainClick(event)) return;
    event.preventDefault();
    open(query);
  }}, label);
}

export function diseaseLink(disease, label, open, group = '') {
  return pageLink({assembly: 'GRCh38', tab: 'diseases', disease, ...(group ? {tissue: group} : {})}, open, label);
}

function diseaseItem(item, open) {
  const lead = item.groups[0];
  return el('li', {className: 'ja-topic-item'},
    el('div', null, diseaseLink(item.disease, item.label, open), ' ',
      el('span', {className: 'ja-muted'}, lead.genes ? plural(lead.genes, 'gene') : lead.junctions ? plural(lead.junctions, 'junction') : 'nothing repeats')),
    el('div', {className: 'ja-topic-genes'}, item.groups.map(g => `${g.group} (${plural(g.studies, 'study', 'studies')})`).join(' · ')),
    lead.top_genes?.length ? el('div', {className: 'ja-topic-genes'}, lead.top_genes.join(', ')) : null);
}

export function diseasePreview(rows, open) {
  const lead = ['psoriasis', 'liver_cancer', 'tb', 'colorectal_cancer', 'cll', 'lung_cancer', 'lupus', 'prostate_cancer'];
  const items = byDisease(rows);
  const chosen = lead.map(name => items.find(item => item.disease === name && item.groups[0].junctions)).filter(Boolean);
  if (!chosen.length) return null;
  return el('section', {className: 'ja-home-topics'},
    el('h2', null, 'Splicing changes in disease'),
    el('p', {className: 'ja-muted'}, 'Each page compares patients with controls in independent studies of the same tissue.'),
    el('ul', {className: 'ja-topic-list'}, ...chosen.map(item => diseaseItem(item, open))),
    el('p', null, pageLink({assembly: 'GRCh38', tab: 'diseases'}, open, `See all ${fmt(items.length)} diseases →`)));
}

function cell(entry, study) {
  if (!entry) return el('td', {className: 'ja-topic-cell ja-topic-none', title: `${study.study}: too few reads at this splice site`}, '·');
  const {change} = entry;
  const tone = change >= CHANGE ? '--topic-up' : change <= -CHANGE ? '--topic-down' : null;
  const strength = Math.min(60, 12 + Math.abs(change) * 60);
  return el('td', {
    className: 'ja-topic-cell',
    title: `${study.study}: ${points(change)} points, ${entry.n_case} cases and ${entry.n_control} controls with enough reads`,
    style: tone ? {background: `color-mix(in srgb, var(${tone}) ${strength}%, white)`} : {},
  }, points(change));
}

function gtexText(share) {
  if (!share) return 'not in GTEx';
  return share < 0.01 ? 'in under 1% of GTEx samples' : `in ${Math.round(share * 100)}% of GTEx samples`;
}

function junctionTable(data, gene, actions) {
  const {studies, rows} = data;
  const wide = studies.length > COLUMNS_LIMIT;
  const largest = Math.max(0.1, ...rows.flatMap(row => row.changes.map(entry => Math.abs(entry?.change ?? 0))));
  const head = ['Gene', 'Junction', 'Average change'];
  return el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table ja-topic-table'},
    el('thead', null, el('tr', null,
      ...head.map(label => el('th', {className: 'ja-left', scope: 'col'}, label)),
      ...(wide ? [el('th', {className: 'ja-left', scope: 'col'}, `Each of ${studies.length} studies`)]
        : studies.map(study => el('th', {className: 'ja-topic-study', scope: 'col', title: study.title || study.study}, el('span', null, study.study)))),
      el('th', {'aria-label': 'Save'}))),
    el('tbody', null, ...rows.map(row => el('tr', null,
      el('td', {className: 'ja-left'},
        row.symbol ? el('button', {type: 'button', className: 'ja-link', onClick: () => actions.onOpenGene(row.symbol, hlKey(row))}, row.symbol) : '—',
        row.copies ? el('small', {className: 'ja-muted ja-hl-block-sub', title: 'This gene has near-identical copies, so reads can align to the wrong one.'}, 'Similar copies exist') : null,
        row.rearranged ? el('small', {className: 'ja-muted ja-hl-block-sub', title: 'Immune cells rearrange the DNA of antibody and T-cell receptor genes, which looks like splicing.'}, 'Rearranged in immune cells') : null),
      el('td', {className: 'ja-left'},
        el('button', {type: 'button', className: 'ja-link ja-mono', title: 'Open the evidence for this junction', onClick: () => actions.onInspect(row)}, `${row.chrom}:${pos(row)}`),
        el('small', {className: 'ja-muted ja-hl-block-sub'}, row.known ? 'Known' : 'Novel', `, ${gtexText(row.gtex)}`, !gene && row.others && row.symbol ? [' · ',
          el('button', {type: 'button', className: 'ja-link', onClick: () => actions.onGene(row.symbol)}, `${fmt(row.others)} more in ${row.symbol}`)] : null),
        row.partner ? el('small', {className: 'ja-muted ja-hl-block-sub'}, row.mean > 0 ? 'replaces ' : 'replaced by ', el('span', {className: 'ja-mono'}, row.partner)) : null),
      el('td', {className: 'ja-left'}, `${row.mean > 0 ? '▲' : '▼'} ${points(row.mean)} points`,
        el('small', {className: 'ja-muted ja-hl-block-sub', title: studies.length > 2 ? `At least ${Math.round(Math.max(0, row.without_one) * 100)} points on average after leaving out any one study` : null},
          `${row.agree} of ${plural(row.covered, 'study', 'studies')} agree${row.opposite ? `, ${row.opposite} opposite` : ''}`),
        el('small', {className: 'ja-muted ja-hl-block-sub'}, `${chanceText(row.chance)} expected by chance`)),
      ...(wide ? [el('td', {className: 'ja-left'}, changeStrip(row.changes.map(entry => entry?.change ?? null), studies, largest, {threshold: CHANGE, gap: 'too few reads', room: 12}))]
        : row.changes.map((entry, i) => cell(entry, studies[i]))),
      el('td', null, starButton(hlKey(row))))))));
}

function studyTable(studies, onOpenComparison) {
  return el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table ja-topic-studies'},
    el('thead', null, el('tr', null, ...['Study', 'Patients or cases', 'Controls', 'Compared', ''].map(label => el('th', {className: 'ja-left', scope: 'col'}, label)))),
    el('tbody', null, ...studies.map(study => el('tr', null,
      el('td', {className: 'ja-left ja-topic-label'}, el('span', {className: 'ja-mono'}, study.study), study.title ? el('small', {className: 'ja-muted ja-hl-block-sub'}, study.title) : null),
      el('td', {className: 'ja-left ja-topic-label'}, study.case_label, study.only ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `Only samples labeled “${study.only}”`) : null),
      el('td', {className: 'ja-left ja-topic-label'}, study.control_label, study.note ? el('small', {className: 'ja-muted ja-hl-block-sub'}, study.note) : null),
      el('td', {className: 'ja-left'}, `${fmt(study.n_case)} vs ${fmt(study.n_control)} ${study.counted}`),
      el('td', {className: 'ja-left'}, study.cid ? el('button', {type: 'button', className: 'ja-link', onClick: () => onOpenComparison(study.cid)}, 'All changes in this study →') : null))))));
}

function leftOut(studies) {
  if (!studies.length) return null;
  return el('details', {className: 'ja-topic-empty'},
    el('summary', null, `${plural(studies.length, 'study', 'studies')} left out, with reasons`),
    el('ul', null, ...studies.map(study => el('li', null, el('span', {className: 'ja-mono'}, study.study), ` ${study.note}.`))));
}

/* params: disease, tissue, kind (known or novel), gene and rare come from the page address. */
export function diseasesPage(container, {api, params, open, ...actions}) {
  const controller = new AbortController();
  const {signal} = controller;
  const show = (...nodes) => container.replaceChildren(el('section', {className: 'ja-card-surface'}, ...nodes.filter(Boolean)));

  async function list() {
    show(el('p', {className: 'ja-loading-inline'}, 'Reading diseases…'));
    const rows = await loadDiseases(api);
    if (signal.aborted) return;
    if (!rows.length) return show(el('h2', null, 'Diseases'), el('p', null, 'This release has no disease pages.'));
    const results = el('div', {className: 'ja-topic-groups'});
    const input = el('input', {type: 'search', maxLength: 128, value: params.disease_search || '', placeholder: 'Disease, tissue or gene…', 'aria-label': 'Filter diseases'});
    const draw = () => {
      const text = input.value.trim();
      const found = matchDiseases(rows, text);
      const full = found.filter(item => item.groups[0].junctions);
      const empty = found.filter(item => !item.groups[0].junctions);
      results.replaceChildren(...[
        full.length ? el('ul', {className: 'ja-topic-list'}, ...full.map(item => diseaseItem(item, open))) : null,
        empty.length ? el('details', {className: 'ja-topic-empty', open: !full.length},
          el('summary', null, `${plural(empty.length, 'disease')} without a change that repeats beyond chance`),
          el('ul', {className: 'ja-topic-list'}, ...empty.map(item => diseaseItem(item, open)))) : null,
        text ? el('p', null, found.length ? null : `No disease page matches “${text}”. `,
          el('button', {type: 'button', className: 'ja-link', onClick: () => actions.onSearchTopics(text)}, `Search topics and comparisons for “${text}” →`)) : null,
      ].filter(Boolean));
    };
    input.addEventListener('input', debounce(draw, 120));
    show(
      el('h2', null, 'Diseases'),
      el('p', null, 'Each page gathers independent studies that compare patients with controls, and lists the junctions that change in the same direction. Tissues are kept apart, and cells grown in the lab are never averaged with patient tissue.'),
      el('div', {className: 'ja-topic-filter'}, input), results);
    draw();
  }

  async function detail() {
    const kind = ['known', 'novel'].includes(params.kind) ? params.kind : '';
    const gene = params.gene || '';
    const rare = params.rare === 'yes' ? 'yes' : '';
    const request = {view: 'disease', topic: params.disease, group: params.tissue || '', kind, q: gene, rare, limit: LIMIT};
    const here = changes => open({assembly: 'GRCh38', tab: 'diseases', disease: params.disease, tissue: params.tissue || '', kind, gene, rare, ...changes});
    show(el('p', {className: 'ja-loading-inline'}, 'Reading studies…'));
    const data = await fetchHighlights(api, request, signal);
    const back = el('p', null, el('button', {type: 'button', className: 'ja-link', onClick: () => open({assembly: 'GRCh38', tab: 'diseases'})}, '← All diseases'));
    if (!data.definition) return show(back, el('h2', null, 'Disease not found'), el('p', null, 'This disease is not in the current release.'));
    const {definition: d, studies, rows} = data;
    const hasFindings = d.junctions > 0;
    const filter = el('input', {type: 'search', value: gene, maxLength: 64, placeholder: 'Gene symbol', 'aria-label': 'Show one gene'});
    const rareBox = el('input', {type: 'checkbox', checked: Boolean(rare), onChange: () => here({rare: rareBox.checked ? 'yes' : ''})});
    show(
      back,
      el('div', {className: 'ja-bar'},
        el('div', null, el('h2', null, d.label),
          el('p', null, `${d.group}: `, d.genes
            ? `${plural(d.genes, 'gene has', 'genes have')} a junction that changes in the same direction across ${plural(d.studies, 'study', 'studies')}, including ${plural(d.novel, 'novel junction')}.`
            : hasFindings
              ? `${plural(d.junctions, 'junction changes', 'junctions change')} in the same direction across ${plural(d.studies, 'study', 'studies')}, outside annotated genes.`
              : `no junction changes in the same direction across these ${plural(d.studies, 'study', 'studies')} more often than expected by chance.`,
          ` ${MATERIAL[d.material] ? `${MATERIAL[d.material]}. ` : ''}${fmt(d.n_case)} cases and ${fmt(d.n_control)} controls.`)),
        hasFindings ? el('a', {className: 'ja-pill-link', href: highlightsTsvUrl(api, {...request, limit: 250})}, 'TSV') : null),
      d.groups.length > 1 ? el('div', {className: 'ja-topic-controls'}, el('span', {className: 'ja-muted'}, 'Tissue'),
        el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Tissue'}, ...d.groups.map(g =>
          el('button', {type: 'button', className: 'ja-seg-btn', 'aria-pressed': String(g.group === d.group), title: `${plural(g.studies, 'study', 'studies')}, ${g.genes ? plural(g.genes, 'gene') : plural(g.junctions, 'junction')}`, onClick: () => here({tissue: g.group, gene: ''})}, g.group)))) : null,
      d.studies === 2 && hasFindings ? el('p', {className: 'ja-alert ja-alert-info'}, 'Only two studies cover this tissue, so treat these as leads.') : null,
      hasFindings ? el('div', {className: 'ja-topic-controls'},
        el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Known or novel junctions'},
          ...[['', 'All'], ['known', 'Known'], ['novel', 'Novel']].map(([value, label]) =>
            el('button', {type: 'button', className: 'ja-seg-btn', 'aria-pressed': String(kind === value), onClick: () => here({kind: value})}, label))),
        el('label', {className: 'ja-check', title: 'Found in at most 1% of GTEx samples'}, rareBox, ' Rare in healthy tissue'),
        el('form', {onSubmit: event => { event.preventDefault(); here({gene: filter.value.trim()}); }}, filter, el('button', {type: 'submit', className: 'ja-btn-soft'}, 'Show gene')),
        gene ? el('button', {type: 'button', className: 'ja-link', onClick: () => here({gene: ''})}, 'Show all genes') : null) : null,
      hasFindings ? rows.length
        ? junctionTable(data, gene, {...actions, onGene: symbol => here({gene: symbol})})
        : el('p', null, `No ${rare ? 'rare ' : ''}${kind ? `${kind} ` : ''}junction${gene ? ` in ${gene}` : ''} is listed here.`) : null,
      hasFindings ? el('p', {className: 'ja-muted'},
        'Changes are percentage points of the reads at a shared splice site, patients minus controls. ',
        studies.length > COLUMNS_LIMIT
          ? 'Each bar is one study, in the order of the table below, and a gap means too few reads. Point at a bar for its value. '
          : 'A dot means too few reads in that study, and a small number means little change. ',
        'A study agrees when it moves at least 5 points in the average direction. ',
        'Expected by chance is the share of junctions with evidence at least this strong that random directions would also produce. ',
        'A different mix of cells in patients and controls can also cause these changes.',
        rows.length >= LIMIT ? ` The first ${LIMIT} genes are shown.` : '') : null,
      el('h3', null, 'Studies'),
      el('p', {className: 'ja-muted'}, 'Chosen by reading labels, titles and sample details before looking at splicing. A few were removed later because marker genes contradicted their labels.'),
      studyTable(studies, actions.onOpenComparison), leftOut(data.left_out));
  }

  (params.disease ? detail() : list()).catch(error => {
    if (error.name !== 'AbortError' && !signal.aborted) renderFailure(container, error);
  });
  return {close: () => controller.abort()};
}
