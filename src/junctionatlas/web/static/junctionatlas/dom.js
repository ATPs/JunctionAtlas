// Safe DOM builders, formatting helpers, and shared UI primitives.

const BOOL_PROPS = new Set([
  'disabled', 'checked', 'hidden', 'selected', 'required', 'multiple', 'readOnly',
]);
const DIRECT_PROPS = new Set([
  'className', 'id', 'textContent', 'value', 'type', 'name', 'href', 'target',
  'rel', 'title', 'placeholder', 'alt', 'src', 'tabIndex', 'maxLength', 'min',
  'max', 'step', 'htmlFor', 'download', 'autocomplete',
]);

export function el(tag, props, ...children) {
  const node = document.createElement(tag);
  if (props) {
    for (const [k, v] of Object.entries(props)) {
      if (v === undefined || v === null || v === false) continue;
      if (k === 'dataset') {
        for (const [dk, dv] of Object.entries(v)) {
          if (dv !== undefined && dv !== null) node.dataset[dk] = String(dv);
        }
      } else if (k === 'style' && typeof v === 'object') {
        for (const [sk, sv] of Object.entries(v)) {
          if (sv === undefined || sv === null) continue;
          if (sk.startsWith('--')) node.style.setProperty(sk, String(sv));
          else node.style[sk] = String(sv);
        }
      } else if (k.startsWith('on') && typeof v === 'function') {
        node.addEventListener(k.slice(2).toLowerCase(), v);
      } else if (BOOL_PROPS.has(k)) {
        node[k] = Boolean(v);
      } else if (DIRECT_PROPS.has(k)) {
        node[k] = v;
      } else {
        node.setAttribute(k, v === true ? '' : String(v));
      }
    }
  }
  appendChildren(node, children);
  return node;
}

function appendChildren(parent, items) {
  for (const item of items) {
    if (item === undefined || item === null || item === false) continue;
    if (Array.isArray(item)) appendChildren(parent, item);
    else if (item instanceof Node) parent.append(item);
    else parent.append(document.createTextNode(String(item)));
  }
}

export function safeUrl(raw) {
  if (typeof raw !== 'string') return null;
  const trimmed = raw.trim();
  if (!trimmed) return null;
  if (trimmed.startsWith('/') || trimmed.startsWith('?') || trimmed.startsWith('#')) {
    return trimmed.startsWith('//') ? null : trimmed;
  }
  try {
    const parsed = new URL(trimmed, window.location.origin);
    if (parsed.protocol === 'http:' || parsed.protocol === 'https:') return parsed.href;
  } catch {
    return null;
  }
  return null;
}

export const fmt = n => (n == null ? '—' : Number(n).toLocaleString('en-US'));

export function fmtSpan(lo, hi) {
  const bp = Math.max(1, Math.round(hi - lo + 1));
  if (bp >= 1_000_000) return `${(bp / 1_000_000).toFixed(2)} Mb`;
  if (bp >= 10_000) return `${(bp / 1_000).toFixed(1)} kb`;
  return `${fmt(bp)} bp`;
}

export function pct(n, d) {
  if (!d) return 'unavailable';
  const ratio = n / d;
  return `${(100 * ratio).toLocaleString('en-US', {
    maximumFractionDigits: ratio > 0 && ratio < 0.001 ? 4 : 2,
  })}%`;
}

export function pctWidth(n, d) {
  if (!d || !n) return '0%';
  const raw = (100 * n) / d;
  return `${Math.min(100, Math.max(raw > 0 ? 1.5 : 0, raw))}%`;
}

export const pos = r => `${fmt(r.lo)}–${fmt(r.hi)} (${r.strand})`;

export function debounce(fn, delay = 180) {
  let timer;
  return (...args) => {
    clearTimeout(timer);
    timer = setTimeout(() => fn(...args), delay);
  };
}

export function populateSelect(select, entries, selectedValue) {
  select.replaceChildren();
  const list = Array.isArray(entries) ? entries : Object.entries(entries);
  for (const [value, label] of list) {
    select.add(new Option(label, value, false, value === selectedValue));
  }
}

export function copyText(text, button, doneLabel = 'Copied') {
  const finish = ok => {
    if (!button) return;
    const prev = button.dataset.origLabel || button.textContent;
    button.dataset.origLabel = prev;
    button.textContent = ok ? doneLabel : 'Copy failed';
    button.dataset.copied = ok ? 'true' : 'false';
    clearTimeout(button._copyTimer);
    button._copyTimer = setTimeout(() => {
      button.textContent = button.dataset.origLabel || prev;
      delete button.dataset.copied;
    }, 1800);
  };
  if (navigator.clipboard?.writeText) {
    navigator.clipboard.writeText(text).then(() => finish(true), () => fallbackCopy(text, finish));
  } else {
    fallbackCopy(text, finish);
  }
}

function fallbackCopy(text, finish) {
  try {
    const area = el('textarea', {
      value: text,
      readOnly: true,
      style: {position: 'fixed', top: '-9999px', left: '-9999px'},
    });
    document.body.append(area);
    area.select();
    const ok = document.execCommand('copy');
    area.remove();
    finish(ok);
  } catch {
    finish(false);
  }
}

const REF_META = {
  pair: {label: 'Reference pair', tone: 'ref'},
  recombined: {label: 'Recombined pair', tone: 'novel'},
  'one site': {label: 'One new site', tone: 'novel'},
  neither: {label: 'Both sites new', tone: 'novel'},
  unknown: {label: 'Unresolved strand', tone: 'muted'},
};

export function refBadge(reference) {
  const meta = REF_META[reference] || {label: reference || 'Unknown', tone: 'muted'};
  return el('span', {className: `ja-badge ja-badge-${meta.tone}`}, meta.label);
}

const CANONICAL_MOTIFS = new Set(['GT/AG', 'GC/AG', 'AT/AC']);
const MINUS_STRAND_MOTIFS = new Set(['CT/AC', 'CT/GC', 'GT/AT']);

export function motifBadge(left, right, strand) {
  if (!left && !right) return el('span', {className: 'ja-muted'}, '—');
  const pair = `${(left || '?').toUpperCase()}/${(right || '?').toUpperCase()}`;
  const motifs = strand === '+' ? CANONICAL_MOTIFS : strand === '-' ? MINUS_STRAND_MOTIFS : null;
  const canonical = motifs?.has(pair);
  const style = canonical == null ? 'ja-muted' : canonical ? 'ja-motif-canonical' : 'ja-motif-noncanonical';
  const title = canonical == null
    ? 'Source motifs in genomic order · unresolved strand'
    : canonical ? 'Canonical splice dinucleotides' : 'Non-canonical splice dinucleotides';
  return el(
    'span',
    {
      className: `ja-motif ${style}`,
      title,
    },
    `${left || '?'} / ${right || '?'}`,
  );
}

export function detectionCell(runs, eligible) {
  if (!eligible) return el('span', {className: 'ja-muted'}, '—');
  return el(
    'div',
    {className: 'ja-det-cell'},
    el(
      'div',
      {className: 'ja-det-nums'},
      el('strong', null, pct(runs, eligible)),
      el('span', {className: 'ja-muted'}, `${fmt(runs)} / ${fmt(eligible)}`),
    ),
    el(
      'div',
      {className: 'ja-mini-bar', 'aria-hidden': 'true'},
      el('span', {style: {width: pctWidth(runs, eligible)}}),
    ),
  );
}

export function downloadGroup(api, params, label) {
  return el(
    'div',
    {className: 'ja-dl-group'},
    el('span', {className: 'ja-dl-label'}, label),
    ...['tsv', 'csv'].map(format =>
      el(
        'a',
        {
          className: 'ja-pill-link',
          href: `${api}export/?${new URLSearchParams({...params, format})}`,
        },
        format.toUpperCase(),
      ),
    ),
  );
}

export function renderPager(container, total, page, size, go) {
  container.replaceChildren();
  if (total <= size) return;
  const pages = Math.max(1, Math.ceil(total / size));
  const from = (page - 1) * size + 1;
  const to = Math.min(total, page * size);
  container.append(
    el(
      'div',
      {className: 'ja-pager', role: 'navigation', 'aria-label': 'Pagination'},
      el('span', {className: 'ja-pager-range'}, `Showing ${fmt(from)}–${fmt(to)} of ${fmt(total)}`),
      el(
        'div',
        {className: 'ja-pager-controls'},
        el('button', {
          type: 'button',
          disabled: page <= 1,
          'aria-label': 'First page',
          onClick: () => go(1),
        }, '«'),
        el('button', {
          type: 'button',
          disabled: page <= 1,
          onClick: () => go(page - 1),
        }, '← Prev'),
        el('span', {className: 'ja-pager-status'}, `Page ${fmt(page)} of ${fmt(pages)}`),
        el('button', {
          type: 'button',
          disabled: page >= pages,
          onClick: () => go(page + 1),
        }, 'Next →'),
        el('button', {
          type: 'button',
          disabled: page >= pages,
          'aria-label': 'Last page',
          onClick: () => go(pages),
        }, '»'),
      ),
    ),
  );
}

export function renderFailure(container, error, onChoose) {
  if (error?.name === 'AbortError') return;
  const box = el(
    'div',
    {className: 'ja-alert ja-alert-error', role: 'alert'},
    el('span', {className: 'ja-error'}, error?.message || 'Query failed.'),
  );
  if (Array.isArray(error?.choices) && error.choices.length) {
    const list = el('div', {className: 'ja-choice-pills'});
    for (const g of error.choices) {
      list.append(
        el(
          'button',
          {
            type: 'button',
            className: 'ja-chip-btn',
            dataset: {eg: g.gene_id},
            onClick: onChoose ? () => onChoose(g.gene_id) : undefined,
          },
          el('strong', null, g.symbol),
          ` · ${g.chrom} · `,
          el('code', null, g.gene_id),
        ),
      );
    }
    box.append(list);
  }
  container.replaceChildren(box);
}
