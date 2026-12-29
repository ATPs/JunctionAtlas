// Junction evidence views: locus figure, tissue table, run table and splice-site usage.
import {el, fmt, fmtFrac, fmtSpan, pct, pctWidth, sortableHead, sortLocal, srcLink} from './dom.js';
import {niceTicks} from './tracks.js';

const NS = 'http://www.w3.org/2000/svg';
const MAX_ROWS = 14;

function svgNode(tag, attrs, parent, text) {
  const n = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, v);
  if (text != null) n.textContent = text;
  if (parent) parent.append(n);
  return n;
}

// A transcript carries the junction when two consecutive exons flank the intron exactly.
function carries(tx, row) {
  const ex = [...tx.exons].sort((a, b) => a[0] - b[0]);
  return ex.some((e, k) => k > 0 && ex[k - 1][1] + 1 === row.lo && e[0] - 1 === row.hi);
}

/**
 * Draws the junction against reference transcripts of one gene.
 * mode 'local' frames the intron and its flanking exons; 'gene' shows the whole gene.
 */
export function junctionBounds(row, model, mode) {
  let lo;
  let hi;
  if (mode === 'gene' && model) {
    lo = Math.min(model.lo, row.lo);
    hi = Math.max(model.hi, row.hi);
  } else {
    const span = row.hi - row.lo + 1;
    lo = row.lo - Math.max(120, span * 0.6);
    hi = row.hi + Math.max(120, span * 0.6);
    // Pull in the exons that share either boundary so the flanking structure is visible.
    const limit = Math.max(4000, span * 4);
    for (const t of model?.transcripts || []) {
      for (const [a, b] of t.exons) {
        if (b === row.lo - 1 && a > row.lo - limit) lo = Math.min(lo, a - 40);
        if (a === row.hi + 1 && b < row.hi + limit) hi = Math.max(hi, b + 40);
      }
    }
  }
  const pad = (hi - lo) * 0.02;
  return {lo: Math.max(1, Math.floor(lo - pad)), hi: Math.ceil(hi + pad)};
}

export const EVIDENCE_COLORS = {
  exon: '#638596', cds: '#143f56', boundary: '#0b7268', pair: '#2c5368', outside: '#bd4a20',
};

export function junctionFigure(container, row, model, options = {}) {
  const {showAll, showCDS, weight, palette} = options;
  const known = row.reference === 'pair';
  const arcColor = known ? palette.pair : palette.outside;
  const txs = (model?.transcripts || []).map(t => ({...t, match: carries(t, row)}));
  const {lo, hi} = options.view;

  const inView = txs.filter(t => {
    const a = Math.min(...t.exons.map(e => e[0]));
    const b = Math.max(...t.exons.map(e => e[1]));
    return b >= lo && a <= hi;
  });
  inView.sort((p, q) => Number(q.match) - Number(p.match) || (q.bases || 0) - (p.bases || 0));
  const rows = showAll ? inView : inView.slice(0, MAX_ROWS);

  const compact = options.label && container.clientWidth < 1040;
  const W = compact ? container.clientWidth : Math.max(760, container.clientWidth || 760);
  const labelW = compact ? 10 : 190;
  const right = compact ? 10 : 24;
  const plotW = W - labelW - right;
  const axisY = 22;
  const arcBase = 104;
  const rowH = 22;
  const top = arcBase + (compact ? W < 480 ? 47 : 32 : 22);
  const H = top + Math.max(1, rows.length) * rowH + 14;
  const x = n => labelW + (plotW * (n - lo)) / (hi - lo);
  const clamp = n => Math.max(labelW, Math.min(labelW + plotW, n));

  const svg = svgNode('svg', {
    class: 'ja-junction-figure',
    viewBox: `0 0 ${W} ${H}`,
    width: '100%',
    role: 'img',
    'aria-label': `Junction ${row.key} relative to reference transcripts`,
  });
  const clipId = options.clipId || 'ja-evidence-coordinate-clip';
  const clip = svgNode('clipPath', {id: clipId}, svgNode('defs', {}, svg));
  svgNode('rect', {x: labelW, y: 0, width: plotW, height: H}, clip);
  const plot = svgNode('g', {'clip-path': `url(#${clipId})`}, svg);

  // Axis
  if (!compact) svgNode('text', {x: 8, y: axisY - 6, class: 'ja-svg-kicker'}, svg, `${row.chrom} · bp`);
  svgNode('path', {d: `M${labelW} ${axisY}h${plotW}`, stroke: '#c4d3d5', fill: 'none'}, svg);
  for (const t of niceTicks(lo, hi, Math.floor(plotW / 150))) {
    const z = x(t);
    if (z < labelW + 42 || z > labelW + plotW - 42) continue;
    svgNode('path', {d: `M${z} ${axisY - 4}v4`, stroke: '#9eb0b7'}, svg);
    svgNode('text', {x: z, y: axisY - 7, 'text-anchor': 'middle', class: 'ja-svg-tick'}, svg, fmt(t));
  }

  // Boundary guides through all rows.
  const a = x(row.lo);
  const b = x(row.hi + 1);
  for (const z of [a, b]) {
    svgNode('path', {d: `M${z} ${axisY + 4}V${H - 6}`, stroke: arcColor, 'stroke-dasharray': '3 3', opacity: 0.55}, plot);
  }
  svgNode('rect', {x: a, y: axisY + 4, width: Math.max(1, b - a), height: H - axisY - 10, fill: arcColor, opacity: 0.05}, plot);

  // The junction arc.
  const h = Math.min(64, 18 + Math.sqrt(Math.max(1, b - a)) * 2.2);
  if (!compact) svgNode('text', {x: 8, y: arcBase - 22, class: 'ja-svg-track-title'}, svg, options.label || 'Selected junction');
  if (!compact) svgNode('text', {x: 8, y: arcBase - 6, class: 'ja-svg-track-sub'}, svg, `${fmtSpan(row.lo, row.hi)} · ${row.strand} strand`);
  svgNode('path', {
    d: `M${a} ${arcBase}Q${(a + b) / 2} ${arcBase - 2 * h} ${b} ${arcBase}`,
    fill: 'none',
    stroke: arcColor,
    'stroke-width': 3.2 * weight,
    'stroke-dasharray': known ? 'none' : '6 4',
    'stroke-linecap': 'round',
  }, plot);
  const donorAt = row.strand === '-' ? 'hi' : 'lo';
  const ends = [
    [a, row.lo, donorAt === 'lo' ? 'donor' : 'acceptor', row.strand === '-' ? row.acceptor_known : row.donor_known, 'left'],
    [b, row.hi, donorAt === 'hi' ? 'donor' : 'acceptor', row.strand === '-' ? row.donor_known : row.acceptor_known, 'right'],
  ];
  if (!['+', '-'].includes(row.strand)) ends.forEach(e => { e[2] = 'end'; e[3] = null; });
  const plotLeft = labelW;
  const plotRight = labelW + plotW;
  for (const [z, coord, role, isKnown, side] of ends) {
    if (z < plotLeft || z > plotRight) continue;
    svgNode('circle', {cx: z, cy: arcBase, r: 4, fill: isKnown === false ? '#bd4a20' : '#0b7268'}, svg);
    const text = `${role} ${fmt(coord)}${isKnown == null ? '' : isKnown ? ' · known' : ' · new'}`;
    if (compact) {
      // Reserve a caption below the arc, with one line per endpoint on phones.
      const left = side === 'left';
      svgNode('text', {
        x: left ? 6 : W - 6, y: arcBase + 18 + (!left && W < 480 ? 17 : 0),
        'text-anchor': left ? 'start' : 'end', class: 'ja-fig-end',
      }, svg, text);
      continue;
    }
    const estW = Math.min(200, text.length * 6.4);
    let anchor = side === 'left' ? 'end' : 'start';
    let lx = side === 'left' ? z - 7 : z + 7;
    let ly = arcBase + 4;
    if (side === 'left' && z - 7 - estW < plotLeft) {
      anchor = 'start';
      lx = Math.max(plotLeft + 2, z + 6);
      ly = arcBase - 12;
    } else if (side === 'right' && z + 7 + estW > plotRight) {
      anchor = 'end';
      lx = Math.min(plotRight - 2, z - 6);
      ly = arcBase - 12;
    }
    svgNode('text', {x: lx, y: ly, 'text-anchor': anchor, class: 'ja-fig-end'}, svg, text);
  }

  // Transcript rows.
  rows.forEach((t, k) => {
    const y = top + k * rowH + rowH / 2;
    const g = svgNode('g', {class: t.match ? 'ja-fig-tx ja-fig-match' : 'ja-fig-tx'}, svg);
    svgNode('title', {}, g, `${t.transcript_id}${t.match ? ' · contains this junction' : ''} · ${t.exons.length} exons`);
    if (!compact) svgNode('text', {x: 8, y: y + 4, class: t.match ? 'ja-fig-label ja-fig-label-match' : 'ja-fig-label'}, g,
      `${t.match ? '● ' : ''}${t.transcript_id}`);
    const ex = [...t.exons].sort((p, q) => p[0] - q[0]);
    const s = clamp(x(ex[0][0]));
    const e = clamp(x(ex.at(-1)[1] + 1));
    if (e > s) svgNode('path', {d: `M${s} ${y}H${e}`, stroke: '#9eb0b7', 'stroke-width': 1.2}, g);
    if (t.match) {
      svgNode('path', {d: `M${a} ${y}H${b}`, stroke: arcColor, 'stroke-width': 2.6 * weight, 'clip-path': `url(#${clipId})`}, g);
    }
    const cds = showCDS ? t.cds || [] : [];
    for (const [p, q] of ex) {
      if (q < lo || p > hi) continue;
      const touches = q === row.lo - 1 || p === row.hi + 1;
      const fill = touches ? palette.boundary : palette.exon;
      const left = clamp(x(p));
      const rightEdge = clamp(x(q + 1));
      svgNode('rect', {x: left, y: y - 4, width: Math.max(1.5, rightEdge - left), height: 8, rx: 1, fill}, g);
      for (const [c1, c2] of cds) {
        const u = Math.max(p, c1);
        const v = Math.min(q, c2);
        if (u > v || v < lo || u > hi) continue;
        const l2 = clamp(x(u));
        const r2 = clamp(x(v + 1));
        svgNode('rect', {
          x: l2, y: y - 7, width: Math.max(1.5, r2 - l2), height: 14, rx: 1,
          fill: palette.cds, stroke: touches ? palette.boundary : 'none', 'data-feature': 'CDS',
        }, g);
      }
    }
  });
  if (!rows.length) {
    svgNode('text', {x: labelW, y: top + 14, class: 'ja-svg-track-sub'}, svg,
      model ? 'No reference transcript overlaps this window.' : 'No reference gene model for this junction.');
  }
  container.replaceChildren(svg);
  return {
    svg, total: inView.length, shown: rows.length, matching: inView.filter(t => t.match).length,
    mapping: {left: labelW / W, right: (W - right) / W, start: lo, end: hi, breakpoints: [[0, lo], [1, hi]]},
  };
}

// Use the transcript already returned by the locus query. Overlap is a geometric
// description relative to that transcript, not a prediction of an expressed isoform.
function transcriptContext(row, tx) {
  const {lo, hi} = row;
  const overlaps = ([a, b]) => Math.max(0, Math.min(hi, b) - Math.max(lo, a) + 1);
  const exons = tx.exons;
  const intron = exons.findIndex(([a, b], i) => b < lo && exons[i + 1]?.[0] > hi);
  if (intron >= 0) {
    const n = row.strand === '-' ? exons.length - 1 - intron : intron + 1;
    const exact = exons[intron][1] + 1 === lo && exons[intron + 1][0] - 1 === hi;
    return (exact ? 'Matches intron ' : 'Within intron ') + n + ' between exons ' + n + ' and ' + (n + 1) + '.';
  }
  const bases = exons.reduce((total, interval) => total + overlaps(interval), 0);
  if (!bases) return 'Outside the displayed transcript.';
  const full = exons.filter(([a, b]) => a >= lo && b <= hi).length;
  const coding = tx.cds?.reduce((total, interval) => total + overlaps(interval), 0);
  return 'The junction spans ' + fmt(bases) + ' exonic bp' +
    (full ? ', including ' + full + ' complete exon' + (full > 1 ? 's' : '') : '') +
    (coding ? ' (' + fmt(coding) + ' coding bp)' : '') + ' in this transcript.';
}

// Keep a whole-gene locator above the magnified intron, including on narrow screens.
function geneMap(width, row, model) {
  const {lo, hi} = junctionBounds(row, model, 'gene');
  const tx = model.transcripts[0];
  const labelWidth = width < 650 ? 78 : 190;
  const x = n => labelWidth + (width - labelWidth - 16) * (n - lo) / (hi - lo);
  const svg = svgNode('svg', {
    viewBox: '0 0 ' + width + ' 48', width: '100%', role: 'img',
    'aria-label': tx.transcript_id + ' exons and selected junction at gene scale',
  });
  svgNode('text', {x: 8, y: 21, class: 'ja-svg-track-title'}, svg, 'Gene ' + (row.strand === '-' ? '←' : '→'));
  svgNode('text', {x: 8, y: 38, class: 'ja-svg-track-sub'}, svg, fmtSpan(model.lo, model.hi));
  svgNode('path', {d: 'M' + x(tx.exons[0][0]) + ' 20H' + x(tx.exons.at(-1)[1] + 1), stroke: '#9eb0b7'}, svg);
  const color = row.reference === 'pair' ? EVIDENCE_COLORS.pair : EVIDENCE_COLORS.outside;
  const start = x(row.lo), end = x(row.hi + 1);
  svgNode('rect', {x: start - 2, y: 5, width: end - start + 4, height: 24, fill: color, opacity: 0.16}, svg);
  svgNode('path', {d: 'M' + (start - 2) + ' 6H' + (end + 2), stroke: color, 'stroke-width': 3}, svg);
  const labels = [];
  tx.exons.forEach(([a, b], i) => {
    const n = row.strand === '-' ? tx.exons.length - i : i + 1;
    const touches = b === row.lo - 1 || a === row.hi + 1;
    const block = svgNode('rect', {
      x: x(a), y: 13, width: Math.max(3, x(b + 1) - x(a)), height: 14,
      fill: touches ? EVIDENCE_COLORS.boundary : EVIDENCE_COLORS.exon,
    }, svg);
    svgNode('title', {}, block, 'Exon ' + n + ' · ' + fmt(a) + '–' + fmt(b));
    const center = (x(a) + x(b + 1)) / 2;
    const previous = labels.at(-1);
    if (previous && center - previous.x < 46) previous.end = n;
    else labels.push({x: center, start: n, end: n});
  });
  for (const label of labels) {
    const numbers = label.start === label.end ? label.start : label.start + '–' + label.end;
    svgNode('text', {x: Math.min(width - 25, label.x), y: 41, 'text-anchor': 'middle', class: 'ja-svg-tick'}, svg, numbers);
  }
  return svg;
}

export function structurePreview(models, id) {
  let wholeGene = false;
  const map = el('div', {className: 'ja-gene-map'});
  const frame = el('div', {className: 'ja-figure-frame'});
  const description = el('span');
  const compactLabel = el('small', {className: 'ja-muted'});
  const toggle = el('button', {type: 'button', className: 'ja-link', onClick: () => {
    wholeGene = !wholeGene;
    draw();
  }});
  const legend = el('div', {className: 'ja-fig-legend ja-structure-key'},
    el('span', {className: 'ja-lg-exon'}, 'Exon'),
    models.cds?.length ? el('span', {className: 'ja-lg-cds'}, 'Coding sequence') : null,
    el('span', {className: 'ja-lg-touch'}, 'Shared boundary'));
  const panel = el('div', {className: 'ja-structure'},
    el('div', {className: 'ja-structure-head'}, description, legend, toggle), map, compactLabel, frame);
  const exons = models.exons.map(e => [e.lo, e.hi]);
  const tx = {transcript_id: models.selected, exons, cds: models.cds};
  const selected = models.transcripts.find(t => t.transcript_id === models.selected);
  const gene = models.genes.find(g => g.gene_id === selected?.gene_id);
  let row, label, model;
  function draw() {
    if (!row || !frame.clientWidth) return;
    toggle.textContent = wholeGene ? 'Zoom to junction' : 'Show whole gene';
    map.replaceChildren();
    if (!wholeGene && model) map.append(geneMap(frame.clientWidth, row, model));
    const view = junctionBounds(row, model, wholeGene ? 'gene' : 'local');
    compactLabel.hidden = frame.clientWidth >= 1040;
    compactLabel.textContent = [label, row.chrom, fmtSpan(row.lo, row.hi), model && models.selected].filter(Boolean).join(' · ');
    junctionFigure(frame, row, model, {
      weight: 1, palette: EVIDENCE_COLORS, showCDS: true, label, view, clipId: id + '-clip',
    });
  }
  new ResizeObserver(draw).observe(frame);
  return {panel, show(next, title) {
    label = title;
    row = next;
    const sameGene = gene && gene.strand === row.strand && exons.length && gene.lo <= row.hi && gene.hi >= row.lo;
    model = sameGene ? {...gene, transcripts: [tx]} : null;
    legend.hidden = toggle.hidden = !model;
    description.textContent = model
      ? gene.symbol + ' · ' + exons.length + ' exons · ' + transcriptContext(row, tx)
      : 'No matching reference transcript selected for this strand.';
    draw();
  }};
}

// Usage tiles shown in each cohort card.
export function usageStrip(u) {
  if (!u) return null;
  const tile = (label, m, hint) =>
    el(
      'div',
      {className: 'ja-usage-tile', title: hint},
      el('span', {className: 'ja-usage-label'}, label),
      el('b', null, m ? fmtFrac(m.median) : '—'),
      el('small', null, m && m.covered ? `pooled ${fmtFrac(m.pooled)} · ${fmt(m.covered)} covered` : 'insufficient coverage'),
    );
  const cov = u.min_coverage ?? 10;
  return el(
    'div',
    {className: 'ja-usage'},
    el(
      'div',
      {className: 'ja-usage-head'},
      el('h4', null, 'Splice-site usage'),
      el('span', {className: 'ja-muted'}, `Median over eligible records with ≥${cov} reads at the site${u.gene ? ` · gene ${u.gene.symbol}` : ''}`),
    ),
    el(
      'div',
      {className: 'ja-usage-grid'},
      tile('Donor usage (PSI5)', u.donor, `Reads of this junction ÷ all reads leaving the same donor (same strand), per record with ≥${cov} reads at the donor.`),
      tile('Acceptor usage (PSI3)', u.acceptor, `Reads of this junction ÷ all reads entering the same acceptor, per record with ≥${cov} reads at the acceptor.`),
      tile('Share of gene junction reads', u.gene_share, `Reads of this junction ÷ all same-strand junction reads inside the gene, per record with ≥${cov} gene junction reads.`),
    ),
    u.note ? el('p', {className: 'ja-muted ja-usage-note'}, u.note) : null,
  );
}

// GTEx tissues: one aligned table with client-side sorting and filtering.
export function tissueTable(list, trackIndex, mitochondrial = false) {
  const hasUsage = !mitochondrial && list.some(x => 'donor_psi' in x);
  const nonzero = list.filter(x => x.runs > 0).length;
  let hideZero = nonzero > 0 && nonzero < list.length;
  let term = '';
  let sort = '-detect';
  const getters = {
    label: r => (r.x.label || 'Unknown tissue').toLowerCase(),
    detect: r => (r.x.eligible ? r.x.runs / r.x.eligible : null),
    runs: r => r.x.runs,
    eligible: r => r.x.eligible,
    reads: r => r.x.med,
    donor: r => r.x.donor_psi,
    acceptor: r => r.x.acceptor_psi,
    share: r => r.x.gene_share,
  };
  const columns = [
    {label: 'Tissue', sort: 'label', first: 'asc'},
    {label: 'Detection', sort: 'detect', className: 'ja-col-bar'},
    {label: 'Records', sort: 'runs'},
    {label: 'Median reads', sort: 'reads'},
    ...(hasUsage
      ? [
          {label: 'Donor use', sort: 'donor', title: 'Median donor usage (PSI5) among covered records'},
          {label: 'Acceptor use', sort: 'acceptor', title: 'Median acceptor usage (PSI3) among covered records'},
          {label: 'Gene share', sort: 'share', title: 'Median share of gene junction reads'},
        ]
      : []),
  ];
  const box = el('div', {className: 'ja-tissue-scroll'});
  const filter = el('input', {type: 'search', className: 'ja-inline-search', placeholder: 'Filter tissues…', 'aria-label': 'Filter GTEx tissues'});
  const zero = el('input', {type: 'checkbox', checked: hideZero});

  function render() {
    const t = term.trim().toLowerCase();
    let items = list.map((x, idx) => ({x, idx})).filter(({x}) =>
      !(hideZero && !x.runs) && (!t || (x.label || 'Unknown tissue').toLowerCase().includes(t)));
    items = sortLocal(items, sort, getters);
    const body = el(
      'tbody',
      null,
      ...items.map(({x, idx}) =>
        el(
          'tr',
          {className: x.runs ? '' : 'ja-tissue-zero', dataset: {inspect: String(trackIndex), group: String(idx)}, title: 'Inspect records in this tissue'},
          el('td', null, x.label || 'Unknown tissue'),
          el(
            'td',
            {className: 'ja-col-bar'},
            el('div', {className: 'ja-tbar'},
              el('span', {className: 'ja-tissue-bar', 'aria-hidden': 'true'}, el('i', {style: {width: pctWidth(x.runs, x.eligible)}})),
              el('strong', null, pct(x.runs, x.eligible))),
          ),
          el('td', {className: 'ja-muted'}, `${fmt(x.runs)} / ${fmt(x.eligible)}`),
          el('td', null, fmt(x.med)),
          ...(hasUsage ? [el('td', null, fmtFrac(x.donor_psi)), el('td', null, fmtFrac(x.acceptor_psi)), el('td', null, fmtFrac(x.gene_share))] : []),
        ),
      ),
    );
    box.replaceChildren(
      items.length
        ? el('table', {className: 'ja-table ja-tissue-table'}, sortableHead(columns, sort, next => { sort = next || '-detect'; render(); }), body)
        : el('p', {className: 'ja-muted'}, 'No matching tissues.'),
    );
  }
  filter.oninput = () => { term = filter.value; render(); };
  zero.onchange = () => { hideZero = zero.checked; render(); };
  render();
  return el(
    'div',
    {className: 'ja-tissue-panel'},
    el('div', {className: 'ja-tissue-toolbar'}, filter, el('label', {className: 'ja-check'}, zero, `Active only (${nonzero}/${list.length})`)),
    box,
  );
}

function sampleCell(x) {
  const info = x.cell_line_info;
  const lines = [];
  if (info) {
    lines.push(el('strong', null, x.cell_line));
    const facts = [info.disease, info.site, info.stage].filter(Boolean).join(' · ');
    if (facts) lines.push(el('div', {className: 'ja-run-facts'}, facts));
  } else if (x.title) {
    lines.push(el('strong', null, x.title));
  } else {
    lines.push(el('span', {className: 'ja-muted'}, 'No sample description'));
  }
  if (x.group_labels) lines.push(el('div', {className: 'ja-run-facts'}, x.group_labels));
  if (x.attributes) {
    const attr = el('div', {className: 'ja-run-attrs', title: 'Click to expand'}, x.attributes);
    attr.onclick = () => attr.classList.toggle('ja-expanded');
    lines.push(attr);
  }
  return el('td', {className: 'ja-run-sample'}, ...lines);
}

function demographics(x) {
  const info = x.cell_line_info || {};
  const sex = x.sex || info.sex;
  const age = x.age || info.age;
  return [sex, age && `age ${age}`].filter(Boolean).join(' · ') || '—';
}

// Supporting runs with sample descriptions and per-run usage; sorting is server-side.
export function runsTable(d, {sort, onSort, gtex, filterTerm = ''}) {
  const term = filterTerm.trim().toLowerCase();
  const rows = term
    ? d.rows.filter(x => {
        const info = x.cell_line_info || {};
        return [
          x.run, x.sample_id, x.donor, x.study, x.tissue, x.cell_line, x.cancer_type,
          x.title, x.group_labels, x.attributes, x.sex, x.age,
          info.disease, info.site, info.stage, info.sex, info.age,
        ].filter(Boolean).join(' ').toLowerCase().includes(term);
      })
    : d.rows;
  if (!d.rows.length) {
    return el('div', {className: 'ja-empty-card'}, 'No qualifying records in this selection.');
  }
  if (!rows.length) {
    return el('div', {className: 'ja-empty-card'}, `No records on this page match “${filterTerm.trim()}”.`);
  }
  const hasUsage = d.rows.some(
    x => x.donor_total != null || x.acceptor_total != null || x.gene_total != null
      || x.donor_psi != null || x.acceptor_psi != null || x.gene_share != null,
  );
  const cancer = d.rows.some(x => x.cancer_type);
  const columns = [
    {label: gtex ? 'Record' : 'Run', sort: 'run', first: 'asc'},
    {label: 'Sample', sort: 'title', first: 'asc', align: 'left'},
    {label: gtex ? 'Tissue' : cancer ? 'Cancer type · study' : 'Study', sort: gtex ? 'tissue' : cancer ? 'cancer_type' : 'study', first: 'asc', align: 'left'},
    {label: 'Sex · age'},
    {label: 'Reads', sort: 'reads'},
    ...(hasUsage
      ? [
          {label: 'Donor use', sort: 'donor_psi', title: 'Junction reads ÷ reads at the same donor in this record'},
          {label: 'Acceptor use', sort: 'acceptor_psi', title: 'Junction reads ÷ reads at the same acceptor in this record'},
          {label: 'Gene share', sort: 'gene_share', title: 'Junction reads ÷ all junction reads in the gene for this record'},
        ]
      : []),
  ];
  const usageCell = (v, tot) => el('td', {title: tot == null ? '' : `${fmt(tot)} reads at denominator`}, fmtFrac(v));
  const body = el(
    'tbody',
    null,
    ...rows.map(x =>
      el(
        'tr',
        null,
        el(
          'td',
          {className: 'ja-run-id'},
          x.run && x.run !== 'NA' ? srcLink(x.run) : el('span', {className: 'ja-mono'}, x.sample_id || '—'),
          el('small', {className: 'ja-muted ja-mono'}, [x.sample_id !== x.run ? x.sample_id : null, x.donor && x.donor !== x.sample_id ? x.donor : null, `rail ${x.rail_id}`].filter(Boolean).join(' · ')),
        ),
        sampleCell(x),
        el('td', null,
          x.cancer_type ? el('div', null, x.cancer_type) : null,
          gtex ? (x.tissue || '—') : el('span', {className: 'ja-mono'}, x.study || '—'),
          !gtex && x.tissue ? el('small', {className: 'ja-muted'}, x.tissue) : null,
        ),
        el('td', {className: 'ja-muted'}, demographics(x)),
        el('td', null, el('strong', null, fmt(x.reads))),
        ...(hasUsage ? [usageCell(x.donor_psi, x.donor_total), usageCell(x.acceptor_psi, x.acceptor_total), usageCell(x.gene_share, x.gene_total)] : []),
      ),
    ),
  );
  return el('table', {className: 'ja-table ja-runs-table'}, sortableHead(columns, sort, onSort), body);
}
