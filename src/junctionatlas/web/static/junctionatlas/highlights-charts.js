// Zero-dependency interactive SVG & HTML visualizations for precomputed junction evidence.
import {downloadSvg, downloadTsv, el, fmt, fmtSpan} from './dom.js';
import {
  badgeList,
  finiteNumber,
  fmtDelta,
  fmtDeltaShort,
  fmtPval,
  fmtSiteShort,
  fmtUsage,
  hlKey,
  parseBadges,
  pValue,
} from './highlights-api.js';
import {niceTicks} from './tracks.js';

const NS = 'http://www.w3.org/2000/svg';

function svgEl(tag, attrs = {}, parent = null, text = null) {
  const n = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v !== undefined && v !== null) n.setAttribute(k === 'className' ? 'class' : k, String(v));
  }
  if (text != null) n.textContent = String(text);
  if (parent) parent.append(n);
  return n;
}

const CHART_SVG_CSS = `
  svg { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: #ffffff; }
  .ja-svg-kicker { font-size: 11px; font-weight: 700; fill: #5e727c; text-transform: uppercase; letter-spacing: 0.04em; }
  .ja-svg-tick { font-size: 10.5px; fill: #526873; font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
  .ja-hl-chart-label { font-size: 11.5px; fill: #152e3a; font-weight: 560; }
  .ja-hl-chart-sub { font-size: 10.5px; fill: #647984; }
  .ja-hl-chart-val { font-size: 11px; fill: #152e3a; font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
  .ja-hl-pt-label { font-size: 10.5px; font-weight: 650; fill: #102733; }
`;

function positionTip(tip, clientX, clientY) {
  tip.hidden = false;
  const box = tip.getBoundingClientRect();
  const left = Math.min(window.innerWidth - box.width - 10, Math.max(10, clientX + 14));
  const top = clientY - box.height - 14 < 10 ? clientY + 18 : clientY - box.height - 14;
  tip.style.left = `${left}px`;
  tip.style.top = `${top}px`;
}

function bindTip(target, tip, show) {
  target.addEventListener('mouseenter', e => show(e.clientX, e.clientY));
  target.addEventListener('mousemove', e => positionTip(tip, e.clientX, e.clientY));
  target.addEventListener('mouseleave', () => { tip.hidden = true; });
  target.addEventListener('focus', () => {
    const box = target.getBoundingClientRect();
    show(box.left + box.width / 2, box.top);
  });
  target.addEventListener('blur', () => { tip.hidden = true; });
}

function detectionRatio(detected, total) {
  const n = finiteNumber(detected);
  const d = finiteNumber(total);
  return n != null && d > 0 && n >= 0 && n <= d ? n / d : null;
}

function profileDepthLabel(site) {
  return site === 'cassette' ? 'Total scaled cassette depth' : 'Total site depth';
}

const CASSETTE_SCOPE = 'Cassette inclusion PSI uses the two annotated inclusion introns and the skip intron, which identifies the event. Depth is the sum of inclusion reads plus twice the skip reads.';

function profileScope(site) {
  return site === 'cassette'
    ? `${CASSETTE_SCOPE} Detection requires ≥8 combined inclusion reads. Coverage requires scaled depth ≥20.`
    : 'Detection requires ≥4 focal reads per unit. Coverage requires ≥10 reads at the splice site per unit.';
}

function truncateText(text, maxChars) {
  const chars = Array.from(String(text || ''));
  return chars.length > maxChars ? chars.slice(0, maxChars - 1).join('') + '…' : chars.join('');
}

// ---------------------------------------------------------------------------
// 1. Read-threshold support ladder (n1, n2, n4, n10, n20)
// ---------------------------------------------------------------------------
export function supportLadder(row) {
  const steps = [
    ['≥1 read', row.n1],
    ['≥2 reads', row.n2],
    ['≥4 reads', row.n4],
    ['≥10 reads', row.n10],
    ['≥20 reads', row.n20],
  ];
  const maxVal = Math.max(1, ...steps.map(([, v]) => Number(v || 0)));
  return el(
    'div',
    {className: 'ja-hl-ladder', role: 'group', 'aria-label': 'Supporting records by read threshold'},
    ...steps.map(([label, val]) => {
      const n = Number(val || 0);
      const frac = n > 0 ? Math.max(4, Math.round((Math.log1p(n) / Math.log1p(maxVal)) * 100)) : 0;
      return el(
        'div',
        {className: 'ja-hl-ladder-step', title: `${fmt(val)} records with ${label}`},
        el('span', {className: 'ja-hl-ladder-lbl'}, label),
        el('div', {className: 'ja-hl-ladder-track', 'aria-hidden': 'true'},
          el('span', {style: {width: `${frac}%`}})),
        el('strong', {className: 'ja-mono'}, fmt(val)),
      );
    }),
  );
}

// ---------------------------------------------------------------------------
// 2. Interactive Volcano / Effect Scatter Plot (SVG)
// ---------------------------------------------------------------------------
export function volcanoPlot(rows, options = {}) {
  const {
    title = 'Precomputed usage effects',
    subtitle = 'Click any point to inspect its junction evidence',
    onSelect = null,
    selectedKey = null,
    filename = 'junctionatlas-volcano.svg',
    height = 310,
    materialPp = 10,
  } = options;

  const withDelta = rows.filter(r => finiteNumber(r.delta) != null);
  if (!withDelta.length) {
    return el(
      'div',
      {className: 'ja-hl-chart-empty'},
      'No precomputed usage effects are present in the currently filtered rows.',
    );
  }

  const testedP = (row, field) => row.method === 'descriptive' ? null : pValue(row[field]);
  const hasAdj = withDelta.some(r => testedP(r, 'adjusted') != null);
  const hasRawP = !hasAdj && withDelta.some(r => testedP(r, 'p') != null);
  const yMode = hasAdj ? 'adjusted' : hasRawP ? 'p' : 'support';
  const pLabel = hasAdj ? 'Adjusted P' : 'Raw P';
  const pDescription = hasAdj ? 'adjusted P' : 'raw P';
  const plotted = yMode === 'support' ? withDelta : withDelta.filter(r => testedP(r, yMode) != null);
  const chartTitle = yMode === 'support' ? 'Usage effects and read support' : title;

  // Compute finite Y values; cap exact-zero p-values gracefully above the maximum finite value.
  let maxFiniteNegLog = 0;
  for (const r of plotted) {
    const pv = testedP(r, yMode);
    if (pv > 0) maxFiniteNegLog = Math.max(maxFiniteNegLog, -Math.log10(pv));
  }
  const zeroCap = Math.max(12, Math.ceil(maxFiniteNegLog * 1.12));

  const points = plotted.map(r => {
    const dx = Number(r.delta) * 100;
    const pv = testedP(r, yMode);
    const capped = pv === 0;
    const yVal = yMode === 'support'
      ? Math.log10(1 + Math.max(0, finiteNumber(r.n4) ?? 0))
      : capped ? zeroCap : -Math.log10(pv);
    const emphasis = Math.abs(dx) >= materialPp && (yMode === 'support' || pv <= 0.05);
    return {row: r, key: hlKey(r), dx, yVal, capped, emphasis, pv};
  });

  const maxAbsX = Math.max(25, Math.min(100, Math.ceil(Math.max(...points.map(p => Math.abs(p.dx))) / 10) * 10 + 5));
  const maxY = Math.max(
    yMode === 'support' ? 2 : 3,
    Math.ceil(Math.max(...points.map(p => p.yVal)) * 1.12),
  );

  const W = 760;
  const H = height;
  const pad = {top: 22, right: 24, bottom: 42, left: 56};
  const plotW = W - pad.left - pad.right;
  const plotH = H - pad.top - pad.bottom;

  const xPos = v => pad.left + ((v + maxAbsX) / (2 * maxAbsX)) * plotW;
  const yPos = v => pad.top + plotH - (Math.max(0, Math.min(maxY, v)) / maxY) * plotH;

  const svg = svgEl('svg', {
    class: 'ja-hl-svg ja-hl-volcano',
    viewBox: `0 0 ${W} ${H}`,
    role: onSelect ? 'group' : 'img',
    'aria-label': chartTitle,
  });

  // Background frame
  svgEl('rect', {
    x: pad.left, y: pad.top, width: plotW, height: plotH,
    fill: '#fafcfc', stroke: '#dae3e6', 'stroke-width': 1, rx: 4,
  }, svg);

  // X ticks & grid
  const xStep = maxAbsX <= 40 ? 10 : 20;
  for (let v = -Math.floor(maxAbsX / xStep) * xStep; v <= maxAbsX; v += xStep) {
    const x = xPos(v);
    svgEl('line', {
      x1: x, y1: pad.top, x2: x, y2: pad.top + plotH,
      stroke: v === 0 ? '#9ab0b8' : '#e6eef0',
      'stroke-width': v === 0 ? 1.2 : 1,
      'stroke-dasharray': v === 0 ? '4 3' : null,
    }, svg);
    svgEl('text', {x, y: pad.top + plotH + 16, 'text-anchor': 'middle', class: 'ja-svg-tick'}, svg,
      v === 0 ? '0' : `${v > 0 ? '+' : '−'}${Math.abs(v)}`);
  }

  // Effect-size threshold guides for the selected release.
  for (const guide of [-materialPp, materialPp]) {
    if (Math.abs(guide) < maxAbsX) {
      const gx = xPos(guide);
      svgEl('line', {
        x1: gx, y1: pad.top, x2: gx, y2: pad.top + plotH,
        stroke: '#c9d7dc', 'stroke-width': 1, 'stroke-dasharray': '2 4',
      }, svg);
    }
  }

  // Y ticks & grid
  const yTicks = niceTicks(0, maxY, 5);
  if (!yTicks.includes(0)) yTicks.unshift(0);
  for (const v of yTicks) {
    if (v > maxY) continue;
    const y = yPos(v);
    svgEl('line', {
      x1: pad.left, y1: y, x2: pad.left + plotW, y2: y,
      stroke: '#e6eef0', 'stroke-width': 1,
    }, svg);
    svgEl('text', {x: pad.left - 8, y: y + 3.5, 'text-anchor': 'end', class: 'ja-svg-tick'}, svg, String(v));
  }

  // P = 0.05 threshold line for the displayed P value.
  if (yMode !== 'support') {
    const threshold = -Math.log10(0.05);
    if (threshold <= maxY) {
      const qy = yPos(threshold);
      svgEl('line', {
        x1: pad.left, y1: qy, x2: pad.left + plotW, y2: qy,
        stroke: '#bd4a20', 'stroke-width': 1, 'stroke-dasharray': '4 3', opacity: 0.65,
      }, svg);
      svgEl('text', {
        x: pad.left + plotW - 4, y: qy - 4, 'text-anchor': 'end',
        class: 'ja-hl-chart-sub', style: 'fill: #bd4a20',
      }, svg, `${pLabel} = 0.05`);
    }
  }

  // Axis labels
  svgEl('text', {
    x: pad.left + plotW / 2, y: H - 6, 'text-anchor': 'middle', class: 'ja-svg-kicker',
  }, svg, 'Δ usage or PSI (percentage points · Arm A − Arm B)');
  svgEl('text', {
    x: 15, y: pad.top + plotH / 2, 'text-anchor': 'middle',
    transform: `rotate(-90 15 ${pad.top + plotH / 2})`, class: 'ja-svg-kicker',
  }, svg, yMode === 'support' ? 'log10(1 + records ≥4 reads)' : `−log10(${pLabel})`);

  const tip = el('div', {className: 'ja-arc-tip ja-hl-tip', role: 'tooltip', hidden: true});
  const ptsGroup = svgEl('g', {}, svg);
  const labelGroup = svgEl('g', {'pointer-events': 'none'}, svg);

  const ordered = [...points].sort((a, b) => Number(a.emphasis) - Number(b.emphasis) || Math.abs(a.dx) - Math.abs(b.dx));
  for (const pt of ordered) {
    const cx = xPos(pt.dx);
    const cy = yPos(pt.yVal);
    const r = pt.row;
    const isSel = selectedKey && pt.key === selectedKey;
    const fill = !pt.emphasis
      ? '#9db0b8'
      : pt.dx >= 0
        ? (r.known ? '#0a7167' : '#d97706')
        : (r.known ? '#186493' : '#bc491f');
    const g = svgEl('g', {
      class: `ja-hl-vpt${isSel ? ' ja-hl-vpt-sel' : ''}`,
      tabindex: onSelect ? 0 : null,
      role: onSelect ? 'button' : null,
      'aria-label': `${r.symbol || pt.key} · Δ ${fmtDelta(r.delta)} · ${yMode === 'support' ? `${fmt(r.n4)} supporting records` : `${pLabel} ${fmtPval(pt.pv)}`}`,
    }, ptsGroup);

    if (r.known) {
      svgEl('circle', {
        cx, cy, r: isSel ? 6.5 : pt.emphasis ? 4.8 : 3.6,
        fill, 'fill-opacity': pt.emphasis ? 0.86 : 0.45,
        stroke: isSel ? '#102733' : '#ffffff',
        'stroke-width': isSel ? 2 : 0.8,
      }, g);
    } else {
      const s = isSel ? 6.8 : pt.emphasis ? 5.2 : 4;
      svgEl('polygon', {
        points: `${cx},${cy - s} ${cx + s},${cy} ${cx},${cy + s} ${cx - s},${cy}`,
        fill, 'fill-opacity': pt.emphasis ? 0.9 : 0.55,
        stroke: isSel ? '#102733' : '#ffffff',
        'stroke-width': isSel ? 2 : 0.8,
      }, g);
    }

    const showPtTip = (clientX, clientY) => {
      tip.replaceChildren(
        el('div', {className: 'ja-arc-tip-head'},
          el('strong', null, r.symbol || pt.key),
          el('span', {className: `ja-badge ${r.known ? 'ja-badge-ref' : 'ja-badge-novel'}`}, r.known ? 'Known' : 'Novel'),
        ),
        el('div', {className: 'ja-arc-tip-sub ja-mono'}, pt.key),
        r.arm_a && r.arm_b
          ? el('div', {className: 'ja-arc-tip-sub'}, `${r.arm_a} vs ${r.arm_b}${r.site ? ` · ${fmtSiteShort(r.site)}` : ''}`)
          : null,
        el('div', {className: 'ja-arc-tip-row'},
          el('span', null, r.site === 'cassette' ? 'Δ exon inclusion PSI (A − B)' : 'Δ usage (A − B)'),
          el('strong', null, fmtDelta(r.delta)),
        ),
        yMode !== 'support'
          ? el('div', {className: 'ja-arc-tip-row'},
              el('span', null, pLabel),
              el('strong', null, `${fmtPval(pt.pv)}${pt.capped ? ' (capped on axis)' : ''}`),
            )
          : null,
        r.n4 != null
          ? el('div', {className: 'ja-arc-tip-row'},
              el('span', null, 'Global support (≥4 reads)'),
              el('strong', null, `${fmt(r.n4)} records · ${fmt(r.studies)} studies`),
            )
          : null,
        parseBadges(r.badges).length ? el('div', {className: 'ja-hl-tip-badges'}, badgeList(r.badges, {max: 4, compact: true})) : null,
        onSelect ? el('div', {className: 'ja-arc-tip-hint'}, 'Click to inspect junction evidence') : null,
      );
      positionTip(tip, clientX, clientY);
    };

    bindTip(g, tip, showPtTip);
    if (onSelect) {
      g.addEventListener('click', () => onSelect(r));
      g.addEventListener('keydown', e => {
        if (e.key === 'Enter' || e.key === ' ') {
          e.preventDefault();
          onSelect(r);
        }
      });
    }
  }

  // Annotate up to 8 top notable points without label overlap.
  const placed = [];
  const labelCandidates = [...points]
    .filter(p => p.emphasis)
    .sort((a, b) => (b.yVal * Math.abs(b.dx)) - (a.yVal * Math.abs(a.dx)))
    .slice(0, 14);
  for (const pt of labelCandidates) {
    if (placed.length >= 8) break;
    const text = pt.row.symbol || `${pt.row.chrom}:${pt.row.lo}`;
    const cx = xPos(pt.dx);
    const cy = yPos(pt.yVal);
    const rightSide = cx < pad.left + plotW * 0.72;
    const lx = rightSide ? cx + 7 : cx - 7;
    const ly = Math.max(pad.top + 12, cy - 5);
    const estW = text.length * 6.5;
    const box = {x1: rightSide ? lx : lx - estW, x2: rightSide ? lx + estW : lx, y1: ly - 11, y2: ly + 3};
    const collides = placed.some(b => !(box.x2 < b.x1 - 4 || box.x1 > b.x2 + 4 || box.y2 < b.y1 - 2 || box.y1 > b.y2 + 2));
    if (collides) continue;
    placed.push(box);
    svgEl('text', {
      x: lx, y: ly, 'text-anchor': rightSide ? 'start' : 'end', class: 'ja-hl-pt-label',
    }, labelGroup, text);
  }

  const legend = el(
    'div',
    {className: 'ja-hl-chart-legend'},
    el('span', {className: 'ja-hl-lg-item'}, el('i', {className: 'ja-hl-sw-circle', style: {background: '#0a7167'}}), 'Known (+Δ)'),
    el('span', {className: 'ja-hl-lg-item'}, el('i', {className: 'ja-hl-sw-circle', style: {background: '#186493'}}), 'Known (−Δ)'),
    el('span', {className: 'ja-hl-lg-item'}, el('i', {className: 'ja-hl-sw-diamond', style: {background: '#d97706'}}), 'Novel (+Δ)'),
    el('span', {className: 'ja-hl-lg-item'}, el('i', {className: 'ja-hl-sw-diamond', style: {background: '#bc491f'}}), 'Novel (−Δ)'),
  );

  return el(
    'div',
    {className: 'ja-hl-chart-card'},
    el(
      'div',
      {className: 'ja-hl-chart-head'},
      el('div', null,
        el('h4', null, chartTitle),
        el('p', {className: 'ja-muted'}, `${fmt(points.length)} effects from the displayed precomputed results · ${subtitle}`),
        plotted.length < withDelta.length
          ? el('p', {className: 'ja-muted'}, `Effects without ${pDescription} appear in the results table (${fmt(withDelta.length - plotted.length)}).`)
          : null,
        el('p', {className: 'ja-muted'}, yMode === 'support'
          ? `Color emphasizes effects of at least ${materialPp} percentage points. The vertical axis measures global read support.`
          : `Color emphasizes effects of at least ${materialPp} percentage points with ${pDescription} ≤ 0.05.`),
      ),
      el('div', {className: 'ja-action-group'},
        legend,
        el('button', {
          type: 'button',
          className: 'ja-btn-ghost ja-btn-xs',
          onClick: () => downloadSvg(svg, filename, CHART_SVG_CSS),
        }, 'Download SVG'),
      ),
    ),
    el('div', {className: 'ja-hl-svg-wrap'}, svg, tip),
  );
}

// ---------------------------------------------------------------------------
// 3. Tissue & Group Usage Heatmap (for junction detail profiles)
// ---------------------------------------------------------------------------
export function usageHeatmap(profiles, options = {}) {
  const {key = '', tsvUrl = null} = options;
  if (!profiles?.length) {
    return el('div', {className: 'ja-hl-chart-empty'}, 'No precomputed tissue or study-group usage profiles available for this junction.');
  }

  const sites = [...new Set(profiles.map(p => p.site).filter(Boolean))];
  const fields = [...new Set(profiles.map(p => p.field).filter(Boolean))];
  let site = sites[0] || '';
  let metric = 'median';
  let fieldFilter = 'all';
  let sortBy = 'value';
  let term = '';
  let onlyCovered = true;

  const wrap = el('div', {className: 'ja-hl-viz-block'});
  const body = el('div', {className: 'ja-hl-heat-body'});
  const readout = el('div', {className: 'ja-hl-readout', role: 'status'}, 'Point to a tile to inspect coverage, depth and quartiles.');

  const METRICS = {
    median: 'Median',
    mean: 'Mean',
    conditional: 'Conditional detection',
    detected: 'Overall detection',
  };

  function metricVal(p) {
    if (metric === 'median' || metric === 'mean') return detectionRatio(p[metric], 1);
    if (metric === 'conditional') return detectionRatio(p.conditional, p.covered);
    return detectionRatio(p.detected, p.eligible);
  }

  function render() {
    const q = term.trim().toLowerCase();
    let rows = profiles.filter(p => {
      if (site && p.site !== site) return false;
      if (fieldFilter !== 'all' && p.field !== fieldFilter) return false;
      if (onlyCovered && !(p.covered > 0)) return false;
      if (q && !`${p.label || ''} ${p.study || ''} ${p.field || ''}`.toLowerCase().includes(q)) return false;
      return true;
    });

    rows = [...rows].sort((a, b) => {
      if (sortBy === 'label') return String(a.label || '').localeCompare(String(b.label || ''));
      if (sortBy === 'covered') return (b.covered || 0) - (a.covered || 0) || (metricVal(b) ?? -1) - (metricVal(a) ?? -1);
      if (sortBy === 'conditional') {
        const ca = detectionRatio(a.conditional, a.covered) ?? -1;
        const cb = detectionRatio(b.conditional, b.covered) ?? -1;
        return cb - ca || (b.covered || 0) - (a.covered || 0);
      }
      return (metricVal(b) ?? -1) - (metricVal(a) ?? -1) || (b.covered || 0) - (a.covered || 0);
    });

    if (!rows.length) {
      body.replaceChildren(el('div', {className: 'ja-hl-chart-empty'}, 'No groups match the current filters.'));
      return;
    }

    const tiles = rows.map(p => {
      const frac = metricVal(p);
      const level = frac == null ? 0 : Math.round(frac * 100);
      const darkTile = level >= 86;
      const condPct = fmtUsage(detectionRatio(p.conditional, p.covered));
      const ovPct = fmtUsage(detectionRatio(p.detected, p.eligible));
      const detailText = [
        `${p.label || p.gid} (${p.study || 'group'}${p.field ? ` · ${p.field}` : ''})`,
        `Median ${fmtUsage(p.median)} (IQR ${fmtUsage(p.q1)}–${fmtUsage(p.q3)}, mean ${fmtUsage(p.mean)})`,
        `Covered units ${fmt(p.covered)}/${fmt(p.eligible)}`,
        `Conditional detection ${condPct} (${fmt(p.conditional)}/${fmt(p.covered)} covered)`,
        `Overall detection ${ovPct} (${fmt(p.detected)}/${fmt(p.eligible)} eligible)`,
        p.depth != null ? `${profileDepthLabel(p.site)} ${fmt(p.depth)}` : null,
      ].filter(Boolean).join(' · ');

      return el(
        'button',
        {
          type: 'button',
          className: `ja-hl-heat-tile${frac == null ? ' ja-hl-heat-na' : ''}${darkTile ? ' ja-hl-heat-dark' : ''}`,
          style: {'--hl-heat': `${level}%`, color: frac == null ? null : darkTile ? '#ffffff' : '#000000'},
          title: detailText,
          onMouseEnter: () => { readout.textContent = detailText; },
          onFocus: () => { readout.textContent = detailText; },
          onClick: () => { readout.textContent = detailText; },
        },
        el('span', {className: 'ja-hl-heat-name'}, p.label || p.gid),
        el('strong', {className: 'ja-hl-heat-val ja-mono'}, frac == null ? 'NA' : fmtUsage(frac)),
        el('small', {className: 'ja-hl-heat-meta', style: {color: 'inherit'}}, `${p.study ? `${p.study} · ` : ''}${fmt(p.covered)}/${fmt(p.eligible)} cov`),
      );
    });

    body.replaceChildren(
      el('div', {className: 'ja-hl-heat-grid'}, ...tiles),
      el('p', {className: 'ja-muted ja-hl-foot-note'},
        `Showing ${fmt(rows.length)} of ${fmt(profiles.length)} available precomputed profiles. ${profileScope(site)}`),
    );
  }

  const siteSel = el('select', {
    'aria-label': 'Splice site definition',
    onChange: e => { site = e.target.value; render(); },
  }, ...sites.map(s => el('option', {value: s, selected: s === site}, fmtSiteShort(s))));

  const metricSel = el('select', {
    'aria-label': 'Heatmap metric',
    onChange: e => { metric = e.target.value; render(); },
  }, ...Object.entries(METRICS).map(([k, lbl]) => el('option', {value: k, selected: k === metric}, lbl)));

  const fieldSel = el('select', {
    'aria-label': 'Grouping category',
    onChange: e => { fieldFilter = e.target.value; render(); },
  }, el('option', {value: 'all'}, 'All fields'), ...fields.map(f => el('option', {value: f}, f)));

  const sortSel = el('select', {
    'aria-label': 'Sort groups',
    onChange: e => { sortBy = e.target.value; render(); },
  },
    el('option', {value: 'value'}, 'Selected metric'),
    el('option', {value: 'covered'}, 'Covered units'),
    el('option', {value: 'conditional'}, 'Conditional detection'),
    el('option', {value: 'label'}, 'Group name'),
  );

  const searchInp = el('input', {
    type: 'search',
    className: 'ja-inline-search',
    placeholder: 'Filter tissues or groups…',
    'aria-label': 'Filter tissues or groups',
    onInput: e => { term = e.target.value; render(); },
  });

  const covCheck = el('input', {
    type: 'checkbox',
    checked: onlyCovered,
    onChange: e => { onlyCovered = e.target.checked; render(); },
  });

  const controls = el(
    'div',
    {className: 'ja-hl-controls'},
    sites.length > 1 ? el('label', null, 'Site', siteSel) : null,
    el('label', null, 'Color by', metricSel),
    fields.length > 1 ? el('label', null, 'Field', fieldSel) : null,
    el('label', null, 'Order', sortSel),
    el('label', {className: 'ja-hl-search-lbl'}, 'Filter', searchInp),
    el('label', {className: 'ja-check ja-hl-check'}, covCheck, 'Covered only'),
    tsvUrl
      ? el('a', {className: 'ja-pill-link', href: tsvUrl}, 'Export all profiles (TSV)')
      : el('button', {
          type: 'button',
          className: 'ja-btn-ghost ja-btn-xs',
          onClick: () => downloadTsv(
            `junctionatlas-profiles-${(key || 'junction').replace(/[^A-Za-z0-9_.-]+/g, '_')}.tsv`,
            ['site', 'study', 'field', 'label', 'eligible', 'covered', 'detected', 'conditional', 'reads', 'depth', 'mean', 'median', 'q1', 'q3'],
            profiles.map(p => [p.site, p.study, p.field, p.label, p.eligible, p.covered, p.detected, p.conditional, p.reads, p.depth, p.mean, p.median, p.q1, p.q3]),
          ),
        }, 'Export all profiles (TSV)'),
  );

  const scale = el(
    'div',
    {className: 'ja-hl-scale-bar'},
    el('span', null, '0%'),
    el('i', {'aria-hidden': 'true'}),
    el('span', null, '100%'),
  );

  wrap.append(
    el('div', {className: 'ja-hl-subbar'}, controls, scale),
    readout,
    body,
  );
  render();
  return wrap;
}

// ---------------------------------------------------------------------------
// 4. Group-level Box / Quartile Plot (SVG: Q1, Median, Q3, Mean)
// ---------------------------------------------------------------------------
export function groupBoxPlot(profiles, options = {}) {
  const {key = ''} = options;
  const usable = (profiles || []).filter(p => detectionRatio(p.median, 1) != null && p.covered > 0);
  if (!usable.length) {
    return el('div', {className: 'ja-hl-chart-empty'}, 'No covered group quartile distributions (Q1 / median / Q3) available.');
  }

  const sites = [...new Set(usable.map(p => p.site).filter(Boolean))];
  const studies = [...new Set(usable.map(p => p.study).filter(Boolean))];
  let site = sites[0] || '';
  let studyFilter = 'all';
  let sortBy = 'median';
  let maxRows = 25;
  let term = '';

  const wrap = el('div', {className: 'ja-hl-viz-block'});
  const stage = el('div', {className: 'ja-hl-svg-wrap'});
  const tip = el('div', {className: 'ja-arc-tip ja-hl-tip', role: 'tooltip', hidden: true});
  let lastSvg = null;

  function render() {
    const q = term.trim().toLowerCase();
    let rows = usable.filter(p => {
      if (site && p.site !== site) return false;
      if (studyFilter !== 'all' && p.study !== studyFilter) return false;
      if (q && !`${p.label || ''} ${p.study || ''} ${p.field || ''}`.toLowerCase().includes(q)) return false;
      return true;
    });

    rows = [...rows].sort((a, b) => {
      if (sortBy === 'iqr') {
        const ia = (a.q3 ?? a.median) - (a.q1 ?? a.median);
        const ib = (b.q3 ?? b.median) - (b.q1 ?? b.median);
        return ib - ia || (b.median - a.median);
      }
      if (sortBy === 'covered') return (b.covered || 0) - (a.covered || 0) || (b.median - a.median);
      if (sortBy === 'label') return String(a.label || '').localeCompare(String(b.label || ''));
      return (b.median ?? -1) - (a.median ?? -1) || (b.covered || 0) - (a.covered || 0);
    });

    const total = rows.length;
    const shown = rows.slice(0, maxRows);
    if (!shown.length) {
      stage.replaceChildren(el('div', {className: 'ja-hl-chart-empty'}, 'No groups match the current filters.'));
      lastSvg = null;
      return;
    }

    const W = 820;
    const rowH = 26;
    const labelW = 240;
    const rightW = 160;
    const plotW = W - labelW - rightW;
    const topPad = 30;
    const botPad = 24;
    const H = topPad + shown.length * rowH + botPad;
    const x = frac => labelW + Math.max(0, Math.min(1, Number(frac || 0))) * plotW;

    const svg = svgEl('svg', {
      class: 'ja-hl-svg ja-hl-boxplot',
      viewBox: `0 0 ${W} ${H}`,
      role: 'group',
      'aria-label': `Group usage quartile plot for ${key}`,
    });

    // Header labels
    svgEl('text', {x: 8, y: 17, className: 'ja-svg-kicker'}, svg, 'Group / tissue');
    svgEl('text', {x: labelW + plotW + 10, y: 17, className: 'ja-svg-kicker'}, svg, 'Med · Cov/Elig');

    for (const tick of [0, 0.25, 0.5, 0.75, 1]) {
      const tx = x(tick);
      svgEl('line', {
        x1: tx, y1: topPad - 6, x2: tx, y2: H - botPad,
        stroke: tick === 0 || tick === 1 ? '#c4d3d5' : '#e6eef0',
        'stroke-dasharray': tick > 0 && tick < 1 ? '3 3' : null,
      }, svg);
      svgEl('text', {x: tx, y: 18, 'text-anchor': 'middle', class: 'ja-svg-tick'}, svg, `${Math.round(tick * 100)}%`);
    }

    shown.forEach((p, idx) => {
      const yMid = topPad + idx * rowH + rowH / 2;
      const g = svgEl('g', {
        class: 'ja-hl-box-row', tabindex: 0, role: 'group',
        'aria-label': `${p.label || p.gid} · median ${fmtUsage(p.median)} · ${fmt(p.covered)} covered of ${fmt(p.eligible)} eligible`,
      }, svg);
      svgEl('rect', {
        x: 0, y: topPad + idx * rowH, width: W, height: rowH,
        fill: idx % 2 === 0 ? '#ffffff' : '#f7fafb',
      }, g);

      const lbl = p.label || p.gid;
      const sub = p.study && p.study !== lbl ? ` (${p.study})` : '';
      svgEl('text', {x: 8, y: yMid + 4, className: 'ja-hl-chart-label'}, g, truncateText(lbl + sub, 33));

      // Subtle baseline
      svgEl('line', {x1: labelW, y1: yMid, x2: labelW + plotW, y2: yMid, stroke: '#edf2f4', 'stroke-width': 1}, g);

      const q1 = detectionRatio(p.q1, 1);
      const med = Number(p.median);
      const q3 = detectionRatio(p.q3, 1);
      const xm = x(med);

      // IQR box
      if (q1 != null && q3 != null && q1 <= med && q3 >= med) {
        const x1 = x(q1);
        const x3 = x(q3);
        svgEl('rect', {
          x: x1, y: yMid - 7, width: Math.max(3, x3 - x1), height: 14, rx: 3,
          fill: '#bce4dc', stroke: '#0a7167', 'stroke-width': 1.2,
        }, g);
      }

      // Median line
      svgEl('line', {
        x1: xm, y1: yMid - 8.5, x2: xm, y2: yMid + 8.5,
        stroke: '#0d222c', 'stroke-width': 2.2,
      }, g);

      // Mean diamond
      if (detectionRatio(p.mean, 1) != null) {
        const xMean = x(p.mean);
        const d = 3.5;
        svgEl('polygon', {
          points: `${xMean},${yMid - d} ${xMean + d},${yMid} ${xMean},${yMid + d} ${xMean - d},${yMid}`,
          fill: '#bc491f', stroke: '#ffffff', 'stroke-width': 0.7,
        }, g);
      }

      // Right numeric summary
      svgEl('text', {x: labelW + plotW + 10, y: yMid + 4, className: 'ja-hl-chart-val'}, g,
        `${fmtUsage(med)}  ${fmt(p.covered)}/${fmt(p.eligible)}`);

      const showBoxTip = (clientX, clientY) => {
        const cond = fmtUsage(detectionRatio(p.conditional, p.covered));
        tip.replaceChildren(
          el('div', {className: 'ja-arc-tip-head'}, el('strong', null, p.label || p.gid)),
          el('div', {className: 'ja-arc-tip-sub'}, [p.study, p.field, fmtSiteShort(p.site)].filter(Boolean).join(' · ')),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Median (IQR)'), el('strong', null, `${fmtUsage(p.median)} (${fmtUsage(p.q1)}–${fmtUsage(p.q3)})`)),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Mean usage'), el('strong', null, fmtUsage(p.mean))),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Covered / eligible'), el('strong', null, `${fmt(p.covered)} / ${fmt(p.eligible)}`)),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Conditional detection'), el('strong', null, `${cond} (${fmt(p.conditional)}/${fmt(p.covered)})`)),
          p.depth != null ? el('div', {className: 'ja-arc-tip-row'}, el('span', null, profileDepthLabel(p.site)), el('strong', null, fmt(p.depth))) : null,
        );
        positionTip(tip, clientX, clientY);
      };
      bindTip(g, tip, showBoxTip);
    });

    lastSvg = svg;
    stage.replaceChildren(
      svg,
      tip,
      el('p', {className: 'ja-muted ja-hl-foot-note'},
        `Showing ${fmt(shown.length)} of ${fmt(total)} covered groups after filtering. Box = Q1–Q3, vertical bar = median, diamond = mean. ${profileScope(site)}`),
    );
  }

  const controls = el(
    'div',
    {className: 'ja-hl-controls'},
    sites.length > 1
      ? el('label', null, 'Site', el('select', {onChange: e => { site = e.target.value; render(); }},
          ...sites.map(s => el('option', {value: s, selected: s === site}, fmtSiteShort(s)))))
      : null,
    studies.length > 1
      ? el('label', null, 'Source', el('select', {onChange: e => { studyFilter = e.target.value; render(); }},
          el('option', {value: 'all'}, `All (${studies.length})`),
          ...studies.slice(0, 60).map(s => el('option', {value: s}, s))))
      : null,
    el('label', null, 'Order', el('select', {onChange: e => { sortBy = e.target.value; render(); }},
      el('option', {value: 'median'}, 'Median usage'),
      el('option', {value: 'iqr'}, 'IQR spread'),
      el('option', {value: 'covered'}, 'Covered units'),
      el('option', {value: 'label'}, 'Group name'),
    )),
    el('label', null, 'Show', el('select', {onChange: e => { maxRows = Number(e.target.value); render(); }},
      el('option', {value: '15'}, 'Top 15'),
      el('option', {value: '25', selected: true}, 'Top 25'),
      el('option', {value: '50'}, 'Top 50'),
      el('option', {value: '250'}, 'All'),
    )),
    el('label', {className: 'ja-hl-search-lbl'}, 'Filter', el('input', {
      type: 'search',
      className: 'ja-inline-search',
      placeholder: 'Filter groups…',
      onInput: e => { term = e.target.value; render(); },
    })),
    el('button', {
      type: 'button',
      className: 'ja-btn-ghost ja-btn-xs',
      onClick: () => lastSvg && downloadSvg(lastSvg, `junctionatlas-boxplot-${(key || 'junction').replace(/[^A-Za-z0-9_.-]+/g, '_')}.svg`, CHART_SVG_CSS),
    }, 'Download SVG'),
  );

  wrap.append(controls, stage);
  render();
  return wrap;
}

// ---------------------------------------------------------------------------
// 5. Comparison Forest Plot (SVG: delta + CI whiskers across comparisons)
// ---------------------------------------------------------------------------
export function comparisonForestPlot(effects, options = {}) {
  const {key = '', onOpenComparison = null, tsvUrl = null} = options;
  const usable = (effects || []).filter(e => finiteNumber(e.delta) != null);
  if (!usable.length) {
    return el('div', {className: 'ja-hl-chart-empty'}, 'No precomputed comparison effects available for this junction.');
  }

  const sites = [...new Set(usable.map(e => e.site).filter(Boolean))];
  const adjusted = e => e.method === 'descriptive' ? null : pValue(e.adjusted);
  const raw = e => e.method === 'descriptive' ? null : pValue(e.p);
  const interval = e => {
    const low = finiteNumber(e.ci_low);
    const high = finiteNumber(e.ci_high);
    return e.method !== 'descriptive' && low != null && high != null && low <= high ? [low, high] : [];
  };
  let site = 'all';
  let sortBy = 'priority';
  let maxRows = 10;
  let term = '';

  const wrap = el('div', {className: 'ja-hl-viz-block'});
  const stage = el('div', {className: 'ja-hl-svg-wrap'});
  const tip = el('div', {className: 'ja-arc-tip ja-hl-tip', role: 'tooltip', hidden: true});
  let lastSvg = null;

  function render() {
    const q = term.trim().toLowerCase();
    let rows = usable.filter(e => {
      if (site !== 'all' && e.site !== site) return false;
      if (q && !`${e.cid || ''} ${e.study || ''} ${e.arm_a || ''} ${e.arm_b || ''} ${e.method || ''}`.toLowerCase().includes(q)) return false;
      return true;
    });

    if (sortBy !== 'priority') {
      rows.sort((a, b) => {
        if (sortBy === 'adjusted') return (adjusted(a) ?? 2) - (adjusted(b) ?? 2) || Math.abs(b.delta) - Math.abs(a.delta);
        if (sortBy === 'delta') return b.delta - a.delta;
        if (sortBy === 'study') return String(a.study || a.cid || '').localeCompare(String(b.study || b.cid || ''));
        return Math.abs(b.delta) - Math.abs(a.delta) || (adjusted(a) ?? 2) - (adjusted(b) ?? 2);
      });
    }

    const total = rows.length;
    const shown = rows.slice(0, maxRows);
    if (!shown.length) {
      stage.replaceChildren(el('div', {className: 'ja-hl-chart-empty'}, 'No comparisons match the current filters.'));
      lastSvg = null;
      return;
    }

    const vals = [];
    for (const r of shown) {
      vals.push(...[r.delta, ...interval(r)].map(v => Math.abs(v * 100)));
    }
    const maxAbs = Math.max(25, Math.min(100, Math.ceil((Math.max(20, ...vals)) / 10) * 10));

    const W = 930;
    const rowH = 30;
    const labelW = 300;
    const rightW = 235;
    const plotW = W - labelW - rightW;
    const topPad = 30;
    const botPad = 24;
    const H = topPad + shown.length * rowH + botPad;
    const x = pp => labelW + ((Math.max(-maxAbs, Math.min(maxAbs, pp)) + maxAbs) / (2 * maxAbs)) * plotW;

    const svg = svgEl('svg', {
      class: 'ja-hl-svg ja-hl-forest',
      viewBox: `0 0 ${W} ${H}`,
      role: 'group',
      'aria-label': `Comparison forest plot for ${key}`,
    });

    svgEl('text', {x: 8, y: 17, className: 'ja-svg-kicker'}, svg, 'Comparison (Arm A vs Arm B)');
    const columns = [labelW + plotW + 22, labelW + plotW + 96, labelW + plotW + 165];
    ['Δ (pp)', 'Adj. P', 'nA/nB'].forEach((label, col) => {
      svgEl('text', {x: columns[col], y: 17, class: 'ja-svg-kicker'}, svg, label);
    });

    const step = maxAbs <= 40 ? 10 : maxAbs <= 60 ? 20 : 25;
    for (let v = -Math.floor(maxAbs / step) * step; v <= maxAbs; v += step) {
      const tx = x(v);
      svgEl('line', {
        x1: tx, y1: topPad - 6, x2: tx, y2: H - botPad,
        stroke: v === 0 ? '#78909a' : '#e6eef0',
        'stroke-width': v === 0 ? 1.3 : 1,
        'stroke-dasharray': v === 0 ? '4 3' : null,
      }, svg);
      svgEl('text', {x: tx, y: 18, 'text-anchor': 'middle', class: 'ja-svg-tick'}, svg,
        v === 0 ? '0' : `${v > 0 ? '+' : '−'}${Math.abs(v)}`);
    }

    shown.forEach((e, idx) => {
      const yMid = topPad + idx * rowH + rowH / 2;
      const interactive = onOpenComparison && e.cid != null && e.cid !== '';
      const contrast = `${e.arm_a || 'A'} vs ${e.arm_b || 'B'}`;
      const [low, high] = interval(e);
      const comparisonP = adjusted(e);
      const g = svgEl('g', {
        class: `ja-hl-forest-row${interactive ? ' ja-hl-clickable' : ''}`,
        tabindex: 0,
        role: interactive ? 'button' : 'group',
        'aria-label': `${contrast} · ${fmtSiteShort(e.site)} · Δ ${fmtDelta(e.delta)} · ${comparisonP == null ? 'adjusted P unavailable' : `adjusted P ${fmtPval(comparisonP)}`}`,
      }, svg);
      svgEl('rect', {
        x: 0, y: topPad + idx * rowH, width: W, height: rowH,
        fill: idx % 2 === 0 ? '#ffffff' : '#f7fafb',
      }, g);

      const metaLine = [e.study || e.cid, fmtSiteShort(e.site), e.method === 'descriptive' ? 'Descriptive' : null].filter(Boolean).join(' · ');
      svgEl('text', {x: 8, y: yMid - 1, className: 'ja-hl-chart-label'}, g, truncateText(contrast, 40));
      svgEl('text', {x: 8, y: yMid + 11, className: 'ja-hl-chart-sub'}, g, truncateText(metaLine, 44));

      const deltaPp = Number(e.delta) * 100;
      const sig = comparisonP != null && comparisonP <= 0.05;
      const color = !sig ? '#7f939c' : (deltaPp >= 0 ? '#0a7167' : '#bc491f');

      if (low != null) {
        const lx = x(low * 100);
        const rx = x(high * 100);
        svgEl('line', {x1: lx, y1: yMid, x2: rx, y2: yMid, stroke: color, 'stroke-width': 2}, g);
        svgEl('line', {x1: lx, y1: yMid - 4, x2: lx, y2: yMid + 4, stroke: color, 'stroke-width': 1.4}, g);
        svgEl('line', {x1: rx, y1: yMid - 4, x2: rx, y2: yMid + 4, stroke: color, 'stroke-width': 1.4}, g);
      }
      const cx = x(deltaPp);
      const minN = Math.max(0, Math.min(finiteNumber(e.n_a) ?? 0, finiteNumber(e.n_b) ?? 0));
      const half = Math.max(3.5, Math.min(6.5, 2.8 + Math.log10(1 + minN) * 1.4));
      svgEl('rect', {
        x: cx - half, y: yMid - half, width: half * 2, height: half * 2, rx: 1.5,
        fill: comparisonP == null ? '#ffffff' : color,
        stroke: comparisonP == null ? color : '#ffffff', 'stroke-width': 1.2,
      }, g);

      const nStr = e.n_a != null || e.n_b != null ? `${fmt(e.n_a)}/${fmt(e.n_b)}` : '—';
      [fmtDeltaShort(e.delta), fmtPval(comparisonP), nStr].forEach((value, col) => {
        svgEl('text', {x: columns[col], y: yMid + 4, class: 'ja-hl-chart-val'}, g, value);
      });

      const showForestTip = (clientX, clientY) => {
        tip.replaceChildren(
          el('div', {className: 'ja-arc-tip-head'}, el('strong', null, contrast)),
          el('div', {className: 'ja-arc-tip-sub'}, [e.study, e.cid, e.method, fmtSiteShort(e.site)].filter(Boolean).join(' · ')),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Arm A usage'), el('strong', null, `${fmtUsage(e.usage_a)} (n=${fmt(e.n_a)})`)),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Arm B usage'), el('strong', null, `${fmtUsage(e.usage_b)} (n=${fmt(e.n_b)})`)),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, e.site === 'cassette' ? 'Δ exon inclusion PSI (A − B)' : 'Δ usage (A − B)'), el('strong', null, fmtDelta(e.delta))),
          low != null
            ? el('div', {className: 'ja-arc-tip-row'}, el('span', null, '95% confidence interval'), el('strong', null, `${fmtDeltaShort(low)} to ${fmtDeltaShort(high)}`))
            : null,
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Adjusted P / raw P'), el('strong', null, `${fmtPval(comparisonP)} / ${fmtPval(raw(e))}`)),
          interactive ? el('div', {className: 'ja-arc-tip-hint'}, 'Open comparison') : null,
        );
        positionTip(tip, clientX, clientY);
      };

      bindTip(g, tip, showForestTip);
      if (interactive) {
        g.addEventListener('click', () => onOpenComparison(e.cid));
        g.addEventListener('keydown', ev => {
          if (ev.key === 'Enter' || ev.key === ' ') {
            ev.preventDefault();
            onOpenComparison(e.cid);
          }
        });
      }
    });

    lastSvg = svg;
    stage.replaceChildren(
      svg,
      tip,
      el('p', {className: 'ja-muted ja-hl-foot-note'},
        `Showing ${fmt(shown.length)} of ${fmt(total)} precomputed effects after filtering. Adjusted P ≤ 0.05 is teal for higher in Arm A and terracotta for higher in Arm B. Grey indicates adjusted P > 0.05. Open markers indicate missing adjusted P. Bars show 95% confidence intervals where available.${shown.some(e => e.site === 'cassette') ? ` ${CASSETTE_SCOPE}` : ''}`),
    );
  }

  const controls = el(
    'div',
    {className: 'ja-hl-controls'},
    sites.length > 1
      ? el('label', null, 'Site', el('select', {onChange: e => { site = e.target.value; render(); }},
          el('option', {value: 'all'}, 'All sites'),
          ...sites.map(s => el('option', {value: s}, fmtSiteShort(s)))))
      : null,
    el('label', null, 'Order', el('select', {onChange: e => { sortBy = e.target.value; render(); }},
      el('option', {value: 'priority'}, 'Screening priority'),
      el('option', {value: 'abs_delta'}, 'Largest |Δ usage|'),
      el('option', {value: 'adjusted'}, 'Lowest adjusted P'),
      el('option', {value: 'delta'}, 'Signed Δ usage'),
      el('option', {value: 'study'}, 'Study'),
    )),
    el('label', null, 'Show', el('select', {onChange: e => { maxRows = Number(e.target.value); render(); }},
      el('option', {value: '10'}, 'Top 10'),
      el('option', {value: '25'}, 'Top 25'),
      el('option', {value: '50'}, 'Top 50'),
      el('option', {value: '250'}, 'All'),
    )),
    el('label', {className: 'ja-hl-search-lbl'}, 'Filter', el('input', {
      type: 'search',
      className: 'ja-inline-search',
      placeholder: 'Study, tissue, arm…',
      onInput: e => { term = e.target.value; render(); },
    })),
    el('button', {
      type: 'button',
      className: 'ja-btn-ghost ja-btn-xs',
      onClick: () => lastSvg && downloadSvg(lastSvg, `junctionatlas-forest-${(key || 'junction').replace(/[^A-Za-z0-9_.-]+/g, '_')}.svg`, CHART_SVG_CSS),
    }, 'Download SVG'),
    tsvUrl ? el('a', {className: 'ja-pill-link', href: tsvUrl}, 'Export effects (TSV)') : null,
  );

  wrap.append(controls, stage);
  render();
  return wrap;
}

// ---------------------------------------------------------------------------
// 6. Local Competing Splice Graph (SVG: focal + shared-endpoint competitors)
// ---------------------------------------------------------------------------
export function competingSpliceGraph(focal, competitors, options = {}) {
  const {onInspect = null} = options;
  if (!focal) {
    return el('div', {className: 'ja-hl-chart-empty'}, 'No focal junction summary available for local splice graph.');
  }

  const focalKey = hlKey(focal);
  const items = [focal, ...(competitors || []).filter(c => hlKey(c) !== focalKey)];
  const span = Math.max(1, Math.max(...items.map(r => r.hi)) - Math.min(...items.map(r => r.lo)) + 1);
  let scaleMode = span > 40_000 && items.length > 2 ? 'compressed' : 'linear';

  const wrap = el('div', {className: 'ja-hl-viz-block'});
  const stage = el('div', {className: 'ja-hl-svg-wrap'});
  const tip = el('div', {className: 'ja-arc-tip ja-hl-tip', role: 'tooltip', hidden: true});
  let lastSvg = null;

  function render() {
    const W = 820;
    const H = 225;
    const padL = 44;
    const padR = 44;
    const plotW = W - padL - padR;
    const baseY = 170;

    // Collect sorted unique boundary coordinates for compressed scale or linear range.
    const coords = [...new Set(items.flatMap(r => [r.lo, r.hi]))].sort((a, b) => a - b);
    const minC = coords[0];
    const maxC = coords.at(-1);
    const linPad = Math.max(20, Math.round((maxC - minC) * 0.05));
    const viewLo = Math.max(1, minC - linPad);
    const viewHi = maxC + linPad;

    let xOf;
    if (scaleMode === 'compressed' && coords.length > 1) {
      // Piecewise log-compressed spacing between consecutive unique splice sites.
      const cum = [0];
      for (let i = 1; i < coords.length; i++) {
        cum.push(cum[i - 1] + Math.log10(10 + (coords[i] - coords[i - 1])));
      }
      const total = cum.at(-1) || 1;
      const map = new Map(coords.map((c, idx) => [c, padL + (cum[idx] / total) * plotW]));
      xOf = c => map.get(c) ?? padL;
    } else {
      xOf = c => padL + ((c - viewLo) / Math.max(1, viewHi - viewLo)) * plotW;
    }

    const svg = svgEl('svg', {
      class: 'ja-hl-svg ja-hl-splice-graph',
      viewBox: `0 0 ${W} ${H}`,
      role: 'group',
      'aria-label': `Competing splice graph around ${focalKey}`,
    });

    // Top axis / mode info
    svgEl('text', {x: padL, y: 18, className: 'ja-svg-kicker'}, svg,
      `${focal.chrom} (${focal.strand} strand) · ${scaleMode === 'compressed' ? 'Compressed splice-site spacing' : 'Linear genomic coordinates'}`);

    if (scaleMode === 'linear') {
      for (const tick of niceTicks(viewLo, viewHi, 6)) {
        const tx = xOf(tick);
        if (tx < padL + 20 || tx > W - padR - 20) continue;
        svgEl('line', {x1: tx, y1: 24, x2: tx, y2: baseY, stroke: '#edf2f4', 'stroke-dasharray': '3 4'}, svg);
        svgEl('text', {x: tx, y: 32, 'text-anchor': 'middle', className: 'ja-svg-tick'}, svg, fmt(tick));
      }
    }

    // Backbone line
    svgEl('line', {x1: padL - 14, y1: baseY, x2: W - padR + 14, y2: baseY, stroke: '#8ea4ae', 'stroke-width': 2}, svg);

    const logSupport = r => Math.log1p(Math.max(0, finiteNumber(r.n4) ?? 0));
    const maxSupp = Math.max(1, ...items.map(logSupport));

    // Draw competitors first, focal junction last on top.
    const ordered = [...items.slice(1), focal];
    ordered.forEach(r => {
      const isFocal = hlKey(r) === focalKey;
      const a = xOf(r.lo);
      const b = xOf(r.hi);
      const mid = (a + b) / 2;
      const spanPx = Math.max(16, Math.abs(b - a));
      const h = Math.min(116, 22 + 94 * Math.sqrt(Math.min(1, spanPx / plotW)));
      const supp = logSupport(r);
      const sw = isFocal ? 3.8 : 1.4 + (supp / maxSupp) * 2.8;
      const color = isFocal
        ? (r.known ? '#0a7167' : '#bc491f')
        : (r.known ? '#3a6680' : '#d05b2c');
      const d = `M${a} ${baseY}Q${mid} ${baseY - 2 * h} ${b} ${baseY}`;

      const g = svgEl('g', {
        class: `ja-hl-sg-arc${isFocal ? ' ja-hl-sg-focal' : ''}${!isFocal && onInspect ? ' ja-hl-clickable' : ''}`,
        tabindex: 0,
        role: !isFocal && onInspect ? 'button' : 'group',
        'aria-label': `${isFocal ? 'Selected junction ' : 'Competitor '}${hlKey(r)}`,
      }, svg);

      svgEl('path', {d, fill: 'none', stroke: 'transparent', 'stroke-width': 14}, g);
      if (isFocal) {
        svgEl('path', {d, fill: 'none', stroke: '#8ee0d0', 'stroke-width': sw + 5, opacity: 0.75, 'stroke-linecap': 'round'}, g);
      }
      svgEl('path', {
        d,
        fill: 'none',
        stroke: color,
        'stroke-width': sw,
        'stroke-dasharray': r.known ? null : '5 4',
        'stroke-linecap': 'round',
        opacity: isFocal ? 1 : 0.78,
      }, g);

      // The apex identifies the selected arc. The tooltip gives contrast context.
      const apexY = baseY - h;
      if (isFocal) {
        svgEl('circle', {cx: mid, cy: apexY, r: 4, fill: color, stroke: '#ffffff', 'stroke-width': 1}, g);
        svgEl('text', {
          x: mid, y: apexY - 7, 'text-anchor': 'middle',
          class: 'ja-hl-pt-label', style: `fill: ${color}`,
        }, g, 'Selected');
      }

      const showArcTip = (clientX, clientY) => {
        const sharedSide = r.lo === focal.lo && r.hi === focal.hi
          ? 'Focal junction'
          : r.lo === focal.lo
            ? (focal.strand === '-' ? 'Shares acceptor site' : 'Shares donor site')
            : (focal.strand === '-' ? 'Shares donor site' : 'Shares acceptor site');
        tip.replaceChildren(
          el('div', {className: 'ja-arc-tip-head'},
            el('strong', {className: 'ja-mono'}, hlKey(r)),
            el('span', {className: `ja-badge ${r.known ? 'ja-badge-ref' : 'ja-badge-novel'}`}, r.known ? 'Known' : 'Novel'),
          ),
          el('div', {className: 'ja-arc-tip-sub'}, `${sharedSide} · ${fmtSpan(r.lo, r.hi)} intron`),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Records ≥4 reads'), el('strong', null, `${fmt(r.n4)} · ${fmt(r.studies)} studies`)),
          el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Global reads'), el('strong', null, fmt(r.reads))),
          r.peak_label
            ? el('div', {className: 'ja-arc-tip-row'}, el('span', null, 'Peak context'), el('strong', null, `${r.peak_label} (${fmtUsage(r.peak_usage)})`))
            : null,
          finiteNumber(r.delta) != null && r.arm_a && r.arm_b
            ? el('div', {className: 'ja-arc-tip-row'},
                el('span', null, `${r.arm_a} − ${r.arm_b} · ${fmtSiteShort(r.site)}`),
                el('strong', null, `${fmtDelta(r.delta)}${pValue(r.adjusted) != null ? ` (adj. P ${fmtPval(r.adjusted)})` : ''}`))
            : null,
          parseBadges(r.badges).length ? el('div', {className: 'ja-hl-tip-badges'}, badgeList(r.badges, {max: 4, compact: true})) : null,
          !isFocal && onInspect ? el('div', {className: 'ja-arc-tip-hint'}, 'Click to inspect this competing junction') : null,
        );
        positionTip(tip, clientX, clientY);
      };
      bindTip(g, tip, showArcTip);
      if (!isFocal && onInspect) {
        g.addEventListener('click', () => onInspect(r));
        g.addEventListener('keydown', ev => {
          if (ev.key === 'Enter' || ev.key === ' ') {
            ev.preventDefault();
            onInspect(r);
          }
        });
      }
    });

    // Draw splice site nodes on backbone
    const donorCoord = focal.strand === '-' ? focal.hi : focal.lo;
    const acceptorCoord = focal.strand === '-' ? focal.lo : focal.hi;
    const labelX = c => Math.max(76, Math.min(W - 76, xOf(c)));
    const staggerLabels = Math.abs(labelX(donorCoord) - labelX(acceptorCoord)) < 142;
    for (const c of coords) {
      const cx = xOf(c);
      const isDonor = c === donorCoord;
      const isAcc = c === acceptorCoord;
      const isShared = isDonor || isAcc;
      svgEl('circle', {
        cx, cy: baseY, r: isShared ? 5 : 3.2,
        fill: isDonor ? '#0a7167' : isAcc ? '#186493' : '#647984',
        stroke: '#ffffff', 'stroke-width': 1.3,
      }, svg);
    }
    [[donorCoord, 'Donor', '#0a7167'], [acceptorCoord, 'Acceptor', '#186493']].forEach(([coord, label, color], i) => {
      svgEl('text', {
        x: labelX(coord), y: baseY + 18 + (staggerLabels ? i * 16 : 0),
        'text-anchor': 'middle', class: 'ja-hl-pt-label', style: `fill: ${color}`,
      }, svg, `${label} ${fmt(coord)}`);
    });

    lastSvg = svg;
    stage.replaceChildren(
      svg,
      tip,
      el('p', {className: 'ja-muted ja-hl-foot-note'},
        `${fmt(items.length - 1)} displayed alternatives share a splice site with the selected junction. Solid arcs are known and dashed arcs are novel. Alternative arc widths scale with the global number of records with ≥4 reads on a logarithmic scale.`),
    );
  }

  const modeButtons = [['linear', 'Linear genomic'], ['compressed', 'Compressed sites']].map(([val, lbl]) =>
    el('button', {
      type: 'button',
      className: 'ja-seg-btn',
      dataset: {mode: val},
      'aria-pressed': String(scaleMode === val),
      onClick: () => {
        scaleMode = val;
        for (const b of modeButtons) b.setAttribute('aria-pressed', String(b.dataset.mode === scaleMode));
        render();
      },
    }, lbl),
  );

  wrap.append(
    el('div', {className: 'ja-hl-controls'},
      el('div', {className: 'ja-seg', role: 'group', 'aria-label': 'Splice graph scale'}, ...modeButtons),
      el('button', {
        type: 'button',
        className: 'ja-btn-ghost ja-btn-xs',
        onClick: () => lastSvg && downloadSvg(lastSvg, `junctionatlas-splice-graph-${focalKey.replace(/[^A-Za-z0-9_.-]+/g, '_')}.svg`, CHART_SVG_CSS),
      }, 'Download SVG'),
    ),
    stage,
  );
  render();
  return wrap;
}
