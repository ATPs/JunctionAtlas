// A personal shortlist of human junctions. It lives in this browser and travels as a link.
import {copyText, el, fmt, pos, renderFailure} from './dom.js';
import {fetchHighlights, fmtArmSizes, fmtDelta, fmtSiteClass, highlightsTsvUrl, hlKey} from './highlights-api.js';

const STORE = 'junctionatlas.shortlist';
const LIMIT = 100;
const KEY = /^[\w.-]+:\d+-\d+:[+-]$/;

let memory = null; // Used when the browser blocks local storage.

const clean = keys => [...new Set(keys.filter(key => typeof key === 'string' && KEY.test(key)))].slice(0, LIMIT);

export function shortlist() {
  if (memory) return memory;
  try {
    return clean(JSON.parse(localStorage.getItem(STORE)) || []);
  } catch {
    return [];
  }
}

function save(keys) {
  const next = clean(keys);
  try {
    localStorage.setItem(STORE, JSON.stringify(next));
    memory = null;
  } catch {
    memory = next;
  }
  syncShortlist();
}

function paint(button) {
  const saved = shortlist().includes(button.dataset.star);
  button.setAttribute('aria-pressed', String(saved));
  button.textContent = saved ? '★ Saved' : '☆ Save';
}

// Every button for the same junction changes together, and the header shows the count.
export function syncShortlist() {
  document.querySelectorAll('#ja [data-star]').forEach(paint);
  const link = document.getElementById('ja-shortlist-link');
  if (link) {
    const n = shortlist().length;
    link.hidden = !n;
    link.textContent = `★ Shortlist (${n})`;
  }
}

window.addEventListener('storage', event => { if (event.key === STORE) syncShortlist(); });

export function starButton(key) {
  const button = el('button', {
    type: 'button', className: 'ja-star', dataset: {star: key}, title: 'Keep this junction in your shortlist',
    onClick: event => {
      event.stopPropagation();
      const keys = shortlist();
      if (keys.includes(key)) save(keys.filter(other => other !== key));
      else if (keys.length >= LIMIT) button.textContent = `Shortlist full (${LIMIT})`;
      else save([...keys, key]);
    },
  });
  paint(button);
  return button;
}

function downloadBed(rows) {
  const lines = rows.map(row => [row.chrom, row.lo - 1, row.hi, row.symbol || hlKey(row), 0, row.strand].join('\t'));
  const href = URL.createObjectURL(new Blob([lines.join('\n') + '\n'], {type: 'text/plain'}));
  el('a', {href, download: 'junctionatlas-shortlist.bed'}).click();
  setTimeout(() => URL.revokeObjectURL(href), 1500);
}

/* shared: keys from a link, or null for this browser's own list. */
export function shortlistPage(container, {api, shared, onInspect, onOpenGene}) {
  let controller = null;

  async function draw() {
    controller?.abort();
    const request = controller = new AbortController();
    const keys = shared ? [...new Set(shared.filter(Boolean))] : shortlist();
    const title = shared ? 'Shared shortlist' : 'Your shortlist';
    if (!keys.length) {
      container.replaceChildren(el('section', {className: 'ja-card-surface'},
        el('h2', null, title),
        el('p', null, 'No junctions saved yet. Choose ☆ Save beside a junction to keep it here.')));
      return;
    }
    container.replaceChildren(el('p', {className: 'ja-loading-inline'}, 'Reading saved junctions…'));
    let data;
    const params = {view: 'shortlist', keys: keys.join('|')};
    try {
      data = await fetchHighlights(api, params, request.signal);
    } catch (error) {
      if (error.name !== 'AbortError') renderFailure(container, error);
      return;
    }
    const found = new Map(data.rows.map(row => [hlKey(row), row]));
    const link = () => {
      const url = new URL(location.pathname, location.href);
      url.search = new URLSearchParams({assembly: 'GRCh38', tab: 'shortlist', keys: keys.join('|')});
      return url.href;
    };
    container.replaceChildren(el('section', {className: 'ja-card-surface'},
      el('div', {className: 'ja-bar'},
        el('div', null,
          el('h2', null, `${title} · ${fmt(keys.length)}`),
          el('p', {className: 'ja-muted'}, shared
            ? 'This list came from a link. Save it to keep it in this browser.'
            : 'Saved in this browser only. Copy a link to share it or open it elsewhere.')),
        el('div', {className: 'ja-action-group'},
          shared ? el('button', {type: 'button', className: 'ja-btn-soft', onClick: event => {
            save([...shortlist(), ...shared]);
            event.currentTarget.textContent = 'Saved';
          }}, 'Save all to my shortlist') : null,
          el('button', {type: 'button', className: 'ja-btn-ghost', onClick: event => copyText(link(), event.currentTarget, 'Link copied')}, 'Copy link'),
          el('a', {className: 'ja-pill-link', href: highlightsTsvUrl(api, params)}, 'TSV'),
          el('button', {type: 'button', className: 'ja-btn-ghost', title: '0-based intron intervals', onClick: () => downloadBed(keys.map(key => found.get(key)).filter(Boolean))}, 'BED'),
          shared ? null : el('button', {type: 'button', className: 'ja-btn-ghost', onClick: () => {
            if (confirm(`Remove all ${keys.length} saved junctions?`)) { save([]); draw(); }
          }}, 'Clear')),
      ),
      el('div', {className: 'ja-scroll'}, el('table', {className: 'ja-table ja-shortlist-table'},
        el('thead', null, el('tr', null, ...['Junction', 'Gene', 'Why it stands out', 'Largest difference', 'Records ≥4 reads', 'Studies', ''].map(label =>
          el('th', {className: 'ja-left'}, label)))),
        el('tbody', null, ...keys.map(key => {
          const row = found.get(key);
          if (!row) return el('tr', null, el('td', {className: 'ja-left ja-mono'}, key),
            el('td', {className: 'ja-left ja-muted', colSpan: 5}, 'No precomputed evidence for this junction.'), el('td', null, starButton(key)));
          return el('tr', null,
            el('td', {className: 'ja-left'},
              el('button', {type: 'button', className: 'ja-link ja-mono', onClick: () => onInspect(row)}, `${row.chrom}:${pos(row)}`),
              el('small', {className: 'ja-muted ja-hl-block-sub'}, fmtSiteClass(row))),
            el('td', {className: 'ja-left'}, row.symbol ? el('button', {type: 'button', className: 'ja-link', onClick: () => onOpenGene(row.symbol, key)}, row.symbol) : '—'),
            el('td', {className: 'ja-left ja-shortlist-why'}, row.reasons.length
              ? row.reasons.slice(0, 3).map(reason => el('div', null, reason.text)) : el('span', {className: 'ja-muted'}, 'No single reason passes the Start here conditions.')),
            el('td', {className: 'ja-left'}, row.delta == null ? '—' : [el('strong', null, fmtDelta(row.delta)), el('small', {className: 'ja-muted ja-hl-block-sub'}, [`${row.arm_a} − ${row.arm_b}`, fmtArmSizes(row)].filter(Boolean).join(' · '))]),
            el('td', {className: 'ja-left'}, fmt(row.n4)),
            el('td', {className: 'ja-left'}, fmt(row.studies)),
            el('td', null, starButton(key)));
        })))),
    ));
  }

  draw();
  return {close: () => controller?.abort()};
}
