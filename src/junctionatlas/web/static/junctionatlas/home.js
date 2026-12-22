// Start page: three ways in, by what the visitor already has.
import {el} from './dom.js';
import {diseasePreview} from './diseases.js';
import {topicPreview} from './topics.js';

const EXAMPLES = {
  GRCh38: {
    genes: ['STMN2', 'UNC13A', 'PKM', 'MET'],
    coordinates: [['chr8:79611215-79616821:+'], ['chr17:7668000-7690000:-', 'contained']],
    topics: ['TDP-43', 'Psoriasis', 'Hypoxia'],
  },
  GRCm39: {
    genes: ['Stmn2', 'Trp53', 'Mapt'],
    coordinates: [['chr3:8610806-8619851:+'], ['chr3:8600000-8630000:+', 'contained']],
    topics: ['brain', 'muscle', 'knockout'],
  },
  GRCm38: {
    genes: ['Stmn2', 'Trp53', 'Mapt'],
    coordinates: [['chr3:8545746-8554791:+'], ['chr3:8535000-8565000:+', 'contained']],
    topics: ['brain', 'muscle', 'knockout'],
  },
};

function chips(label, buttons) {
  return el('div', {className: 'ja-home-examples'}, el('span', {className: 'ja-muted'}, label), ...buttons);
}

function chip(text, props) {
  return el('button', {type: 'button', className: `ja-eg-chip${/\d-\d/.test(text) ? ' ja-mono' : ''}`, ...props}, text);
}

function way(title, text, ...rest) {
  return el('section', {className: 'ja-home-way'}, el('h2', null, title), el('p', null, text), ...rest);
}

/* evidence: whether group comparisons are published for this assembly.
   Example genes and coordinates use data-eg, which the page submits as a search. */
export function renderHome(container, {assembly, evidence, topics, diseases, urls, onTopic, onDiscover, onFocusSearch, onOpenPage}) {
  const examples = EXAMPLES[assembly];
  const search = el('input', {
    type: 'search', name: 'topic', required: true, maxLength: 128,
    'aria-label': 'Tissue, disease, treatment or study', placeholder: 'Tissue, disease, treatment…',
  });
  const preview = el('div');
  const diseaseList = el('div');
  container.replaceChildren(
    el('div', {className: 'ja-home-intro'},
      el('h1', null, 'Find splice junctions worth following up'),
      el('p', null, 'JunctionAtlas shows where a splice junction is used across public RNA-seq, and which samples and studies support it. What do you have?'),
    ),
    el('div', {className: 'ja-home-ways'},
      way('A gene',
        evidence
          ? 'See the junctions that stand out in it, each with the reason in one sentence.'
          : 'See its known and novel junctions and the studies that support them.',
        el('button', {type: 'button', className: 'ja-btn-soft', onClick: onFocusSearch}, 'Type a gene name'),
        chips('Try', examples.genes.map(gene => chip(gene, {dataset: {eg: gene, mode: 'auto'}}))),
      ),
      way('A junction or transcript',
        'Paste coordinates to see where a junction is used, or check a whole transcript model against the reference.',
        el('a', {className: 'ja-btn-soft', href: urls.isoform}, 'Check a transcript model'),
        chips('Try', examples.coordinates.map(([text, mode = 'exact']) => chip(text, {
          dataset: {eg: text, mode}, title: mode === 'exact' ? 'One junction' : 'All junctions in a region',
        }))),
      ),
      way('A tissue, disease or treatment',
        evidence
          ? 'See the junctions that change the same way in independent studies, or find a single comparison.'
          : 'Find studies and samples, then compare groups in a gene.',
        el('form', {className: 'ja-home-topic', onSubmit: event => {
          event.preventDefault();
          if (search.value.trim()) onTopic(search.value.trim());
        }}, search, el('button', {type: 'submit', className: 'ja-btn-soft'}, 'Search')),
        chips('Try', examples.topics.map(topic => chip(topic, {onClick: () => onTopic(topic)}))),
      ),
    ),
    diseaseList,
    preview,
    el('p', {className: 'ja-home-more'},
      evidence ? [el('button', {type: 'button', className: 'ja-link', onClick: onDiscover}, 'Browse top junctions across the genome'), ' · '] : null,
      el('a', {className: 'ja-link', href: urls.browse}, 'Browse studies and samples'), ' · ',
      evidence ? [el('a', {className: 'ja-link', href: '?assembly=GRCh38&q=chrM%3A1-1000&mode=contained&tab=overview'}, 'Mitochondrial split reads'), ' · '] : null,
      el('a', {className: 'ja-link', href: urls.example}, `Open the ${examples.genes[0]} example (the earlier start page)`),
    ),
  );
  topics?.then(rows => {
    const section = topicPreview(rows, onOpenPage);
    if (section) preview.replaceChildren(section);
  });
  diseases?.then(rows => {
    const section = diseasePreview(rows, onOpenPage);
    if (section) diseaseList.replaceChildren(section);
  });
}
