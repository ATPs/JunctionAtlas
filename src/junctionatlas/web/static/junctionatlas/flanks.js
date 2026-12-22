// Exon sequence around one junction, for primers and probes.
import {copyText, el, fmt, renderFailure} from './dom.js';

const NOTES = {
  annotated: 'annotated exon',
  'inside an exon': 'new splice site inside an annotated exon',
  'not annotated': 'no annotated exon here, so its far end is unknown',
};

function side(label, flank) {
  return el('li', null, el('strong', null, label), ` · ${fmt(flank.sequence.length)} bases · ${NOTES[flank.exon]}`,
    flank.whole_exon ? ' · the whole exon is shown' : '');
}

/* request: the page's API caller. Returns a button and the panel that it opens. */
export function flankTool(key, request) {
  const panel = el('section', {className: 'ja-card-surface ja-flanks', hidden: true, 'aria-label': 'Sequence for primers'});
  async function draw(length = 150) {
    panel.replaceChildren(el('p', {className: 'ja-loading-inline'}, 'Reading the reference sequence…'));
    try {
      const data = await request('flanks', {key, length});
      const size = el('select', {'aria-label': 'Bases on each side', onChange: event => draw(Number(event.target.value))},
        ...[60, 100, 150, 250, 500].map(n => el('option', {value: String(n), selected: n === length}, `${n} bases each side`)));
      panel.replaceChildren(
        el('div', {className: 'ja-bar'}, el('h2', null, 'Sequence for primers'),
          el('div', {className: 'ja-action-group'}, size,
            el('button', {type: 'button', className: 'ja-btn-ghost', onClick: event => copyText(data.fasta, event.currentTarget)}, 'Copy FASTA'),
            el('button', {type: 'button', className: 'ja-btn-ghost', title: 'Input for primer3_core. It asks for a primer across the join.', onClick: event => copyText(data.primer3, event.currentTarget)}, 'Copy Primer3 input'))),
        el('p', {className: 'ja-mono ja-flank-sequence'}, data.upstream.sequence, el('mark', {title: 'The junction joins the exons here'}, '|'), data.downstream.sequence),
        el('ul', null, side('Before the junction', data.upstream), side('After the junction', data.downstream)),
        el('p', {className: 'ja-muted'}, 'Reference genome sequence in transcript direction, 5′ to 3′. It contains no sample variants. Check primers for other matches in the genome before ordering.'));
    } catch (error) {
      if (error.name === 'AbortError') return;
      renderFailure(panel, error);
    }
  }
  const button = el('button', {type: 'button', className: 'ja-btn-ghost', 'aria-expanded': 'false', onClick: () => {
    panel.hidden = !panel.hidden;
    button.setAttribute('aria-expanded', String(!panel.hidden));
    if (!panel.hidden && !panel.childElementCount) draw();
  }}, 'Primer sequence');
  return {button, panel};
}
