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

export function isMitochondrial(data) {
  return data?.version?.assembly === 'GRCh38' && data.location?.chrom === 'chrM';
}

export function refBadge(reference, mitochondrial = false) {
  if (mitochondrial) return el('span', {className: 'ja-badge ja-badge-subtle'}, 'Mitochondrial split read');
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
  const leftText = (left || '?').toUpperCase();
  const rightText = (right || '?').toUpperCase();
  return el(
    'span',
    {
      className: `ja-motif ${style}`,
      title,
    },
    `${leftText} / ${rightText}`,
  );
}

export function deltaLabel(tracks) {
  if (tracks.length !== 2 || tracks.some(r => r.fraction == null)) return '—';
  const pp = 100 * (tracks[0].fraction - tracks[1].fraction);
  if (pp === 0) return '0 pp';
  const magnitude = Math.abs(pp);
  return `${pp > 0 ? '+' : '−'}${magnitude < 0.01 ? '<0.01' : Number(magnitude.toFixed(2))} pp`;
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

// Keep horizontal navigation reachable even when the native scrollbar is auto-hidden.
export function scrollableTable(table, label) {
  const frame = el('div', {className: 'ja-scroll ja-table-scroll', role: 'region', 'aria-label': label, tabIndex: 0}, table);
  const slider = el('input', {
    type: 'range', min: 0, value: 0, 'aria-label': 'Scroll columns of ' + label,
    onInput: () => { frame.scrollLeft = slider.valueAsNumber; },
  });
  const bar = el('div', {className: 'ja-table-pan', hidden: true}, 'Scroll columns', slider);
  const sync = () => { slider.value = frame.scrollLeft; };
  const resize = new ResizeObserver(() => {
    const overflow = frame.scrollWidth - frame.clientWidth;
    bar.hidden = overflow <= 0;
    slider.max = overflow;
    sync();
  });
  resize.observe(frame);
  resize.observe(table);
  frame.addEventListener('scroll', sync);
  return el('div', null, bar, frame);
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
          g.label && g.label !== g.symbol && g.label !== g.gene_id ? ` (${g.label})` : null,
          ` · ${g.chrom} · `,
          el('code', null, g.gene_id),
        ),
      );
    }
    box.append(list);
  }
  container.replaceChildren(box);
}

// Fraction (0–1) as a percentage; null means the denominator lacked coverage.
export function fmtFrac(x) {
  if (x == null || Number.isNaN(x)) return '—';
  const v = 100 * x;
  return `${v.toLocaleString('en-US', {maximumFractionDigits: v > 0 && v < 1 ? 2 : 1})}%`;
}

// Three-state sortable header: first direction → opposite → default order ('').
// columns: [{label, sort?, first?: 'asc'|'desc', className?, title?}]
export function sortableHead(columns, sort, onSort) {
  const key = (sort || '').replace(/^-/, '');
  const desc = (sort || '').startsWith('-');
  return el(
    'thead',
    null,
    el(
      'tr',
      null,
      ...columns.map(c => {
        if (!c.sort) {
          return el(
            'th',
            {className: `${c.align === 'left' ? 'ja-left ' : ''}${c.className || ''}`.trim(), title: c.title},
            c.label,
          );
        }
        const isActive = key === c.sort;
        const firstDesc = c.first !== 'asc';
        let next;
        if (!isActive) next = firstDesc ? `-${c.sort}` : c.sort;
        else if (desc === firstDesc) next = firstDesc ? c.sort : `-${c.sort}`;
        else next = '';
        return el(
          'th',
          {
            className: `ja-sortable ${isActive ? 'ja-sorted' : ''} ${c.align === 'left' ? 'ja-left' : ''} ${c.className || ''}`,
            'aria-sort': isActive ? (desc ? 'descending' : 'ascending') : 'none',
            title: c.title,
          },
          el(
            'button',
            {
              type: 'button',
              className: 'ja-sort-btn',
              title: next ? `Sort by ${c.label.toLowerCase()} (${next.startsWith('-') ? 'descending' : 'ascending'})` : 'Restore default order',
              onClick: () => onSort(next),
            },
            el('span', null, c.label),
            el('span', {className: 'ja-sort-ind', 'aria-hidden': 'true'}, isActive ? (desc ? '▼' : '▲') : '↕'),
          ),
        );
      }),
    ),
  );
}

// Client-side sort; null/undefined always last. getters: {key: row => value}.
export function sortLocal(rows, sort, getters) {
  if (!sort) return rows;
  const desc = sort.startsWith('-');
  const get = getters[sort.replace(/^-/, '')];
  if (!get) return rows;
  return [...rows].sort((a, b) => {
    const x = get(a);
    const y = get(b);
    if (x == null && y == null) return 0;
    if (x == null) return 1;
    if (y == null) return -1;
    const cmp = typeof x === 'string' ? x.localeCompare(y) : x - y;
    return desc ? -cmp : cmp;
  });
}

export function srcLink(accession) {
  if (!accession || accession === 'NA') return el('span', {className: 'ja-mono'}, accession || '—');
  return el(
    'a',
    {
      className: 'ja-mono ja-ext-link',
      href: `https://www.ncbi.nlm.nih.gov/sra/?term=${encodeURIComponent(accession)}`,
      target: '_blank',
      rel: 'noopener noreferrer',
    },
    accession,
  );
}

// Best-supported study (or tissue) for one junction: detected runs / runs in that group.
export function topStudyCell(t) {
  if (!t) return el('td', {className: 'ja-muted'}, '—');
  return el(
    'td',
    {className: 'ja-top-study', title: t.title ? `${t.label} · ${t.title}` : t.label},
    el('span', {className: t.title ? 'ja-mono' : ''}, t.label || 'Unlabeled'),
    el('small', null, `${fmt(t.runs)} / ${fmt(t.eligible)} runs · ${pct(t.runs, t.eligible)}`),
  );
}

function safeCell(value) {
  const s = value == null ? '' : String(value).replace(/[\t\r\n]+/g, ' ');
  return s.length > 1 && /^[=+\-@]/.test(s.trimStart()) ? `'${s}` : s;
}

export function downloadTsv(filename, columns, rows) {
  const lines = [columns.map(safeCell).join('\t'), ...rows.map(r => r.map(safeCell).join('\t'))];
  const blob = new Blob([lines.join('\n') + '\n'], {type: 'text/tab-separated-values;charset=utf-8'});
  const href = URL.createObjectURL(blob);
  const a = el('a', {href, download: filename});
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(href), 1500);
}

export function downloadSvg(svgElement, filename, cssText = '') {
  if (!svgElement) return;
  const clone = svgElement.cloneNode(true);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  if (cssText) {
    const style = document.createElementNS('http://www.w3.org/2000/svg', 'style');
    style.textContent = cssText;
    clone.prepend(style);
  }
  const xml = '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(clone);
  const blob = new Blob([xml], {type: 'image/svg+xml;charset=utf-8'});
  const href = URL.createObjectURL(blob);
  const a = el('a', {href, download: filename});
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(href), 1500);
}

// Pass only sample filters when navigating between analyses.
export function cohortFilters(query) {
  const keys = ['study', 'cell_line', 'tissue', 'cancer_type', 'rail_ids'];
  return Object.fromEntries([...keys, ...keys.map(k => k + '2'), 'name_a', 'name_b', 'origin']
    .filter(k => query[k]).map(k => [k, query[k]]));
}

let paletteCount = 0;

export function plotPalette(colors, labels, redraw, defaults = {...colors}) {
  const isDefault = () => Object.keys(labels).every(
    name => String(colors[name]).toLowerCase() === String(defaults[name]).toLowerCase(),
  );
  const swatches = new Map();
  let resetBtn;
  const syncState = () => {
    for (const [name, dot] of swatches) dot.style.background = colors[name];
    if (resetBtn) resetBtn.disabled = isDefault();
  };
  const inputs = Object.entries(labels).map(([name, label]) => {
    const input = el('input', {type: 'color', value: colors[name]});
    input.value = colors[name];
    input.addEventListener('input', () => {
      colors[name] = input.value;
      syncState();
      redraw();
    });
    swatches.set(name, el('span', {className: 'ja-color-swatch', style: {background: colors[name]}}));
    return {name, input, control: el('label', null, label, input)};
  });
  resetBtn = el('button', {
    type: 'button',
    className: 'ja-btn-ghost',
    disabled: isDefault(),
    onClick: () => {
      for (const {name, input} of inputs) {
        colors[name] = input.value = defaults[name];
      }
      syncState();
      redraw();
    },
  }, 'Reset colors');
  const panel = el('div', {
    id: `ja-plot-palette-${++paletteCount}`,
    className: 'ja-palette ja-plot-palette',
    popover: 'auto',
    role: 'group',
    'aria-label': 'Plot colors',
  }, ...inputs.map(item => item.control),
    el('div', {className: 'ja-plot-palette-foot'},
      resetBtn,
      el('button', {type: 'button', className: 'ja-btn-ghost', onClick: () => panel.hidePopover()}, 'Done'),
    ),
  );
  const button = el('button', {
    type: 'button',
    className: 'ja-btn-ghost ja-plot-colors-btn',
    popovertarget: panel.id,
    'aria-expanded': 'false',
  },
    el('span', {className: 'ja-color-swatches', 'aria-hidden': 'true'}, ...swatches.values()),
    'Plot colors',
  );
  const wrapper = el('div', {className: 'ja-plot-style'}, button, panel);

  function positionPanel() {
    if (!panel.isConnected || !panel.matches(':popover-open')) {
      window.removeEventListener('resize', positionPanel);
      return;
    }
    panel.style.maxHeight = '';
    const anchor = button.getBoundingClientRect();
    const edge = 8;
    const gap = 6;
    const viewportWidth = document.documentElement.clientWidth;
    const left = Math.max(edge, Math.min(anchor.left, viewportWidth - panel.offsetWidth - edge));
    const below = innerHeight - anchor.bottom - gap - edge;
    const above = anchor.top - gap - edge;
    const placeAbove = panel.scrollHeight > below && above > below;
    const height = Math.max(1, placeAbove ? above : below);
    panel.style.maxHeight = `${height}px`;
    panel.style.left = `${left + scrollX}px`;
    panel.style.top = `${scrollY + (placeAbove ? anchor.top - gap - panel.offsetHeight : anchor.bottom + gap)}px`;
  }

  panel.addEventListener('toggle', () => {
    const open = panel.matches(':popover-open');
    button.setAttribute('aria-expanded', String(open));
    if (open) {
      syncState();
      positionPanel();
      window.addEventListener('resize', positionPanel);
    } else {
      window.removeEventListener('resize', positionPanel);
    }
  });
  return wrapper;
}

export function labelCohorts(json, params, names) {
  // Labels are presentation state. Keep them on links and out of cohort identity.
  json.cohorts?.forEach((group, i) => {
    const key = i ? 'name_b' : 'name_a';
    const manual = params[i ? 'rail_ids2' : 'rail_ids'];
    const custom = manual && params[key]?.trim().slice(0, 40);
    if (custom && json.query) json.query[key] = custom;
    const singleB = manual && !i && params.origin === 'b' && !params.rail_ids2;
    if (singleB && json.query) json.query.origin = 'b';
    const letter = i || singleB ? 'B' : 'A';
    const distinguish = manual || (json.cohorts.length > 1 && json.cohorts[0].cohort === json.cohorts[1].cohort);
    group.displayName = distinguish
      ? custom === 'Group ' + letter ? custom : `${letter} · ${custom || names[group.cohort]}`
      : names[group.cohort];
  });
}
