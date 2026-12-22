// Topics: junctions that change the same way in independent studies of one question.
import {debounce, el, fmt, pos, renderFailure} from './dom.js';
import {fetchHighlights, highlightsTsvUrl, hlKey} from './highlights-api.js';
import {starButton} from './shortlist.js';

const KINDS = [
  ['gene', 'Lost or mutated genes'],
  ['disease', 'Diseases'],
  ['treatment', 'Treatments'],
  ['infection', 'Infections'],
];
const COLUMNS_LIMIT = 12; // More studies than this are drawn as one strip.
const CHANGE = 0.1;
const LIMIT = 100;
const SVG = 'http://www.w3.org/2000/svg';

const simple = text => String(text || '').toLowerCase().replace(/[^a-z0-9 ]/g, '');
const points = change => {
  const n = Math.round(Math.abs(change) * 100);
  return n ? `${change > 0 ? '+' : '−'}${n}` : '0';
};
const chanceText = chance => chance < 0.01 ? '<1%' : `${Math.round(chance * 100)}%`;

let index = null;
export function loadTopics(api) {
  index ||= fetchHighlights(api, {view: 'topics'}).then(data => data.rows || []).catch(error => {
    index = null;
    throw error;
  });
  return index;
}

// Words match a topic name, a gene alias or a leading gene. Punctuation is ignored.
export function matchTopics(rows, text) {
  if (!String(text || '').trim()) return rows;
  const words = simple(text).split(/\s+/).filter(Boolean);
  if (!words.length) return [];
  return rows.filter(row => {
    const names = simple([row.label, row.aliases, ...(row.top_genes || []), ...(row.top_novel || [])].join(' '));
    return words.every(word => names.includes(word));
  });
}

export function topicLink(row, open, label = row.label) {
  const query = {assembly: 'GRCh38', tab: 'topics', topic: row.topic};
  return el('a', {
    className: 'ja-link', href: '?' + new URLSearchParams(query),
    onClick: event => {
      if (event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      event.preventDefault();
      open(query);
    },
  }, label);
}

const studyCount = n => `${fmt(n)} ${n === 1 ? 'study' : 'studies'}`;

function topicItem(row, open) {
  const genes = row.top_genes || [];
  const count = row.genes ? `${fmt(row.genes)} ${row.genes === 1 ? 'gene' : 'genes'}` : `${fmt(row.junctions)} ${row.junctions === 1 ? 'junction' : 'junctions'}`;
  return el('li', {className: 'ja-topic-item'},
    el('div', null, topicLink(row, open), ' ',
      el('span', {className: 'ja-muted'}, `${studyCount(row.studies)} · ${count}`)),
    genes.length ? el('div', {className: 'ja-topic-genes'}, genes.join(', ')) : null);
}

/* The home page shows a few topics of each kind, so visitors see what repeats. */
export function topicPreview(rows, open) {
  const lead = ['loss_TARDBP', 'loss_PTBP1', 'splicing_factor_mutant', 'hypoxia', 'p53_activation', 'ifng'];
  const chosen = lead.map(name => rows.find(row => row.topic === name && row.junctions)).filter(Boolean);
  if (!chosen.length) return null;
  return el('section', {className: 'ja-home-topics'},
    el('h2', null, 'Changes that repeat across studies'),
    el('p', {className: 'ja-muted'}, 'Each topic compares independent studies of one question and lists the genes with a junction that changes the same way.'),
    el('ul', {className: 'ja-topic-list'}, ...chosen.map(row => topicItem(row, open))),
    el('p', null, el('a', {className: 'ja-link', href: '?assembly=GRCh38&tab=topics', onClick: event => {
      if (event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      event.preventDefault();
      open({assembly: 'GRCh38', tab: 'topics'});
    }}, `See all ${fmt(rows.length)} topics →`)));
}

/* One bar per study. Studies without a value leave a gap. */
export function changeStrip(changes, studies, largest, {threshold = CHANGE, gap = 'little change or too few samples', room = 6} = {}) {
  const width = Math.max(2, Math.min(room, Math.floor(420 / changes.length)));
  const svg = document.createElementNS(SVG, 'svg');
  const total = width * changes.length;
  for (const [name, value] of Object.entries({width: total, height: 30, viewBox: `0 0 ${total} 30`, role: 'img', class: 'ja-topic-strip'})) svg.setAttribute(name, value);
  const stored = changes.filter(change => change != null);
  svg.setAttribute('aria-label', `${stored.filter(c => c >= threshold).length} studies up, ${stored.filter(c => c <= -threshold).length} down, ${stored.filter(c => Math.abs(c) < threshold).length} with little change, ${changes.length - stored.length} ${gap}`);
  const shape = (tag, attributes, title) => {
    const node = document.createElementNS(SVG, tag);
    for (const [name, value] of Object.entries(attributes)) node.setAttribute(name, value);
    if (title) {
      const text = document.createElementNS(SVG, 'title');
      text.textContent = title;
      node.append(text);
    }
    svg.append(node);
  };
  shape('line', {x1: 0, x2: total, y1: 15, y2: 15, class: 'ja-topic-axis'});
  changes.forEach((change, i) => {
    if (change == null) return;
    const height = Math.max(1, Math.abs(change) / largest * 14);
    const tone = change >= threshold ? 'up' : change <= -threshold ? 'down' : 'flat';
    shape('rect', {x: i * width, y: change >= 0 ? 15 - height : 15, width: Math.max(1, width - 1), height, class: `ja-topic-${tone}`},
      `${studies[i].study}: ${points(change)} points`);
  });
  return svg;
}

/* known: whether this release counted every study, so that a gap has one meaning. */
function cell(change, study, known) {
  if (change == null) return el('td', {className: 'ja-topic-cell ja-topic-none', title: `${study.study}: ${known ? 'too few samples with enough reads' : 'change below 5 points, or too few samples'}`}, '·');
  const strength = Math.min(60, 12 + Math.abs(change) * 60);
  const tone = change >= CHANGE ? '--topic-up' : change <= -CHANGE ? '--topic-down' : null;
  return el('td', {
    className: 'ja-topic-cell', title: `${study.study}: ${points(change)} points in ${study.case_label} versus ${study.control_label}`,
    style: tone ? {background: `color-mix(in srgb, var(${tone}) ${strength}%, white)`} : {},
  }, points(change));
}

function junctionTable(data, gene, actions) {
  const {studies, rows} = data;
  const wide = studies.length > COLUMNS_LIMIT;
  // One scale for the whole table, so bars can be compared between rows.
  const largest = Math.max(CHANGE, ...rows.flatMap(row => row.changes.map(change => Math.abs(change ?? 0))));
  const head = ['Gene', 'Junction', 'Direction', 'Studies that agree', 'Expected by chance'];
  return el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table ja-topic-table'},
    el('thead', null, el('tr', null,
      ...head.map(label => el('th', {className: 'ja-left', scope: 'col'}, label)),
      ...(wide ? [el('th', {className: 'ja-left', scope: 'col'}, `Change in each of ${studies.length} studies (tallest bar ${Math.round(largest * 100)} points)`)]
        : studies.map(study => el('th', {className: 'ja-topic-study', scope: 'col', title: `${study.case_label} versus ${study.control_label}`}, el('span', null, study.study)))),
      el('th', {'aria-label': 'Save'}))),
    el('tbody', null, ...rows.map(row => el('tr', null,
      el('td', {className: 'ja-left'},
        row.symbol ? el('button', {type: 'button', className: 'ja-link', onClick: () => actions.onOpenGene(row.symbol, hlKey(row))}, row.symbol) : '—',
        row.copies ? el('small', {className: 'ja-muted ja-hl-block-sub', title: 'This gene has near-identical copies, so reads can align to the wrong one.'}, 'Similar copies exist') : null),
      el('td', {className: 'ja-left'},
        el('button', {type: 'button', className: 'ja-link ja-mono', title: 'Open the evidence for this junction', onClick: () => actions.onInspect(row)}, `${row.chrom}:${pos(row)}`),
        el('small', {className: 'ja-muted ja-hl-block-sub'}, row.known ? 'Known junction' : 'Novel junction', !gene && row.others && row.symbol ? [' · ',
          el('button', {type: 'button', className: 'ja-link', onClick: () => actions.onGene(row.symbol)}, `${fmt(row.others)} more in ${row.symbol}`)] : null)),
      el('td', {className: 'ja-left'}, row.rising ? '▲ Used more' : '▼ Used less', el('small', {className: 'ja-muted ja-hl-block-sub'}, `${Math.round(row.size * 100)} points on average`)),
      el('td', {className: 'ja-left'}, el('strong', null, `${row.agree} of ${row.covered ?? studies.length}`), row.opposite ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `${row.opposite} opposite`) : null),
      el('td', {className: 'ja-left'}, chanceText(row.chance)),
      ...(wide ? [el('td', {className: 'ja-left'}, changeStrip(row.changes, studies, largest, row.covered != null ? {gap: 'too few samples'} : {}))] : row.changes.map((change, i) => cell(change, studies[i], row.covered != null))),
      el('td', null, starButton(hlKey(row))))))));
}

function studyTable(studies, onOpenComparison) {
  return el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table ja-topic-studies'},
    el('thead', null, el('tr', null, ...['Study', 'Case group', 'Comparison group', 'Samples', ''].map(label => el('th', {className: 'ja-left', scope: 'col'}, label)))),
    el('tbody', null, ...studies.map(study => el('tr', null,
      el('td', {className: 'ja-left ja-mono'}, study.study),
      el('td', {className: 'ja-left ja-topic-label'}, study.case_label, study.review ? el('small', {className: 'ja-muted ja-hl-block-sub'}, `Added by hand. ${study.review}`) : null),
      el('td', {className: 'ja-left ja-topic-label'}, study.control_label),
      el('td', {className: 'ja-left'}, `${fmt(study.n_case)} vs ${fmt(study.n_control)}`),
      el('td', {className: 'ja-left'}, el('button', {type: 'button', className: 'ja-link', onClick: () => onOpenComparison(study.cid)}, 'All changes in this study →')))))));
}

/* params: topic, topic_kind (known or novel) and topic_gene come from the page address. */
export function topicsPage(container, {api, params, open, ...actions}) {
  const controller = new AbortController();
  const {signal} = controller;
  const show = (...nodes) => container.replaceChildren(el('section', {className: 'ja-card-surface'}, ...nodes.filter(Boolean)));

  async function list() {
    show(el('p', {className: 'ja-loading-inline'}, 'Reading topics…'));
    const rows = await loadTopics(api);
    if (signal.aborted) return;
    if (!rows.length) return show(el('h2', null, 'Topics'), el('p', null, 'This release has no topics.'));
    const results = el('div', {className: 'ja-topic-groups'});
    const input = el('input', {type: 'search', maxLength: 128, value: params.topic_search || '', placeholder: 'Gene, treatment, infection…', 'aria-label': 'Filter topics'});
    const draw = () => {
      const text = input.value.trim();
      const found = matchTopics(rows, text);
      const full = found.filter(row => row.junctions);
      const empty = found.filter(row => !row.junctions);
      results.replaceChildren(...[
        text ? el('p', null, found.length ? 'Looking for a tissue or a single study? ' : `No topic matches “${text}”. `,
          el('button', {type: 'button', className: 'ja-link', onClick: () => actions.onSearchComparisons(text)}, `Search group comparisons for “${text}” →`)) : null,
        ...KINDS.map(([kind, title]) => {
          const members = full.filter(row => row.kind === kind).sort((a, b) => (b.genes - a.genes) || (b.junctions - a.junctions));
          return members.length ? el('section', null, el('h3', null, title), el('ul', {className: 'ja-topic-list'}, ...members.map(row => topicItem(row, open)))) : null;
        }),
        empty.length ? el('details', {className: 'ja-topic-empty', open: !full.length},
          el('summary', null, `${fmt(empty.length)} ${empty.length === 1 ? 'topic has' : 'topics have'} no junction that repeats beyond chance`),
          el('ul', {className: 'ja-topic-list'}, ...empty.map(row => topicItem(row, open)))) : null,
      ].filter(Boolean));
    };
    input.addEventListener('input', debounce(draw, 120));
    show(
      el('h2', null, 'Topics'),
      el('p', null, 'Each topic gathers independent studies of one treatment, infection or lost gene, and lists junctions that change the same way in them. One study can be misleading. Agreement between studies is stronger evidence.'),
      el('div', {className: 'ja-topic-filter'}, input), results);
    draw();
  }

  async function detail() {
    const kind = ['known', 'novel'].includes(params.topic_kind) ? params.topic_kind : '';
    const gene = params.topic_gene || '';
    const request = {view: 'topic', topic: params.topic, kind, q: gene, limit: LIMIT};
    const here = changes => open({assembly: 'GRCh38', tab: 'topics', topic: params.topic, topic_kind: kind, topic_gene: gene, ...changes});
    show(el('p', {className: 'ja-loading-inline'}, 'Reading studies…'));
    const data = await fetchHighlights(api, request, signal);
    const back = el('p', null, el('button', {type: 'button', className: 'ja-link', onClick: () => open({assembly: 'GRCh38', tab: 'topics'})}, '← All topics'));
    if (!data.definition) return show(back, el('h2', null, 'Topic not found'), el('p', null, 'This topic is not in the current release.'));
    const {definition: topic, studies, rows} = data;
    const hasFindings = topic.junctions > 0;
    const filter = el('input', {type: 'search', value: gene, maxLength: 64, placeholder: 'Gene symbol', 'aria-label': 'Show one gene'});
    show(
      back,
      el('div', {className: 'ja-bar'},
        el('div', null, el('h2', null, topic.label),
          el('p', null, topic.genes
            ? `${fmt(topic.genes)} ${topic.genes === 1 ? 'gene has' : 'genes have'} a junction that changes the same way across ${studyCount(topic.studies)}, including ${fmt(topic.novel)} novel ${topic.novel === 1 ? 'junction' : 'junctions'}.`
            : hasFindings
              ? `${fmt(topic.junctions)} ${topic.junctions === 1 ? 'junction changes' : 'junctions change'} the same way across ${studyCount(topic.studies)}, outside annotated genes.`
              : `No junction changes the same way across these ${studyCount(topic.studies)} more often than expected by chance.`)),
        hasFindings ? el('a', {className: 'ja-pill-link', href: highlightsTsvUrl(api, {...request, limit: 250})}, 'TSV') : null),
      hasFindings ? el('div', {className: 'ja-topic-controls'},
        el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Known or novel junctions'},
          ...[['', 'All'], ['known', 'Known'], ['novel', 'Novel']].map(([value, label]) =>
            el('button', {type: 'button', className: 'ja-seg-btn', 'aria-pressed': String(kind === value), onClick: () => here({topic_kind: value})}, label))),
        el('form', {onSubmit: event => { event.preventDefault(); here({topic_gene: filter.value.trim()}); }}, filter, el('button', {type: 'submit', className: 'ja-btn-soft'}, 'Show gene')),
        gene ? el('button', {type: 'button', className: 'ja-link', onClick: () => here({topic_gene: ''})}, 'Show all genes') : null) : null,
      hasFindings ? rows.length
        ? junctionTable(data, gene, {...actions, onGene: symbol => here({topic_gene: symbol})})
        : el('p', null, gene ? `No junction in ${gene} repeats in this topic.` : `No ${kind} junction repeats in this topic.`) : null,
      hasFindings ? el('p', {className: 'ja-muted'},
        'Changes are percentage points of the reads at a shared splice site, case group minus comparison group. A study counts when both groups have at least 3 covered samples and the change is at least 10 points. ', rows[0]?.covered != null
          ? 'A dot means too few samples with enough reads. '
          : 'A dot means that the change was below 5 points or that there were too few samples. This release does not tell these apart. ',
        'Expected by chance is the share of similar findings that luck would produce, judged from junctions where studies disagree.',
        rows.length >= LIMIT ? ` The first ${LIMIT} genes are shown.` : '') : null,
      el('h3', null, 'Studies'),
      el('p', {className: 'ja-muted'}, 'Chosen from submitted group labels before looking at splicing. Studies differ in tissue, dose and library method. Check that they fit your question.'),
      studyTable(studies, actions.onOpenComparison));
  }

  (params.topic ? detail() : list()).catch(error => {
    if (error.name !== 'AbortError' && !signal.aborted) renderFailure(container, error);
  });
  return {close: () => controller.abort()};
}
