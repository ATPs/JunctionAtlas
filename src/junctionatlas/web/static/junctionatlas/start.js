// "Start here": a few junctions per gene, each with the reason it was chosen.
import {el, pos} from './dom.js';
import {hlKey} from './highlights-api.js';
import {starButton} from './shortlist.js';

const FIRST = 4;

// Short names for the further reasons that support the same junction.
const REASON_TAGS = {
  disease: 'Repeats in a disease',
  topic: 'Repeats across studies',
  tested: 'Tested difference',
  observed: 'Observed difference',
  specific: 'Specific to a group',
  repeated: 'Reviewed study set',
  long_read: 'Long-read support',
  protein: 'Protein effect',
  recurrent: 'Many studies',
};

function card(row, onInspect) {
  const [lead, ...others] = row.reasons;
  return el('li', {className: 'ja-start-item', dataset: {k: hlKey(row)}},
    el('p', {className: 'ja-start-reason'}, lead.text),
    el('div', {className: 'ja-start-foot'},
      el('button', {type: 'button', className: 'ja-link ja-mono', title: 'Open the evidence for this junction', onClick: () => onInspect(row)}, pos(row)),
      ...others.map(reason => el('span', {className: 'ja-start-tag', title: reason.text}, REASON_TAGS[reason.kind] || reason.kind)),
      starButton(hlKey(row)),
    ),
  );
}

function column(title, note, rows, onInspect) {
  const list = el('ul', {className: 'ja-start-list'}, ...rows.slice(0, FIRST).map(row => card(row, onInspect)));
  const rest = rows.slice(FIRST);
  const more = rest.length ? el('button', {
    type: 'button', className: 'ja-link',
    onClick: () => {
      list.append(...rest.map(row => card(row, onInspect)));
      more.remove();
      list.children[FIRST].querySelector('button').focus({preventScroll: true});
    },
  }, `Show ${rest.length} more`) : null;
  return el('div', {className: 'ja-start-col'},
    el('h3', null, title),
    el('p', {className: 'ja-muted'}, note),
    rows.length ? list : el('p', {className: 'ja-muted'}, 'None stands out in this region.'),
    more,
  );
}

// Returns whether there was anything to show, so the caller can keep its older summary.
export function renderStart(container, rows, {label, onInspect, onSeeAll}) {
  container.hidden = !rows?.length;
  if (!rows?.length) {
    container.replaceChildren();
    return false;
  }
  container.replaceChildren(
    el('div', {className: 'ja-bar'},
      el('div', null,
        el('h2', null, 'Start here'),
        el('p', {className: 'ja-muted'}, `Junctions worth a first look in ${label}, from all indexed human RNA-seq. Your sample filters do not change this list. Points are percentage points of the reads at a shared splice site.`),
      ),
      el('button', {type: 'button', className: 'ja-btn-soft', onClick: onSeeAll}, 'See all ranked junctions →'),
    ),
    el('div', {className: 'ja-start-grid'},
      column('Known junctions', 'In the reference annotation.', rows.filter(row => row.known), onInspect),
      column('Novel junctions', 'Not in the reference annotation. Check for alignment errors.', rows.filter(row => !row.known), onInspect),
    ),
  );
  return true;
}
