// Full precision genomic coordinates stay in the model; only drawing uses floats.
import {el, fmt, fmtSpan, pct, refBadge, isMitochondrial} from './dom.js';
import {badgeList, fmtDelta, fmtPval, fmtSiteShort, fmtUsage, parseBadges} from './highlights-api.js';
import {regionSelection} from './zoom.js';

// Round genomic tick positions (1, 2 or 5 × 10^n bp) spaced to fit the plot width.
export function niceTicks(lo, hi, target) {
  const raw = (hi - lo) / Math.max(2, target);
  const mag = 10 ** Math.floor(Math.log10(Math.max(1, raw)));
  const step = Math.max(1, [1, 2, 5, 10].map(m => m * mag).find(s => s >= raw) ?? 10 * mag);
  const ticks = [];
  for (let t = Math.ceil(lo / step) * step; t <= hi; t += step) ticks.push(t);
  return ticks;
}

export const TRACK_COLORS = {
  exon: '#638596', cds: '#143f56', pair: '#2c5368', outside: '#bd4a20', unknown: '#767e87',
};

export function trackBounds({lo, hi}) {
  const pad = Math.max(10, Math.ceil((hi - lo) * 0.025));
  return {lo: Math.max(1, lo - pad), hi: hi + pad};
}

export function drawTracks(elContainer, data, selected, view, choose, caption, options = {}) {
  const mt = isMitochondrial(data);
  const weight = options.weight ?? 1;
  const palette = options.palette || TRACK_COLORS;
  const highlights = !mt && options.showHighlights !== false ? (options.highlights || null) : null;
  const NS = 'http://www.w3.org/2000/svg';
  function node(tag, attrs, parent, txt) {
    const n = document.createElementNS(NS, tag);
    for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, v);
    if (txt != null) n.textContent = txt;
    if (parent) parent.append(n);
    return n;
  }

  const l = data.location;
  const sets = data.cohorts;
  const laneH = 136;
  const headerH = 92;
  const H = headerH + sets.length * laneH;
  const svgWidth = Math.max(820, elContainer.clientWidth || 820);
  const start = 162;
  const rightPad = 32;
  const width = svgWidth - start - rightPad;
  const svg = node('svg', {
    class: 'ja-tracks',
    viewBox: `0 0 ${svgWidth} ${H}`,
    'aria-label': mt ? 'Reference annotation and observed mitochondrial split reads' : 'Exons and observed splice junctions',
  });
  const label = (xPos, yPos, s, attrs = {}) => node('text', {x: xPos, y: yPos, ...attrs}, svg, s);
  const path = (d, stroke, parent = svg, other = {}) => node('path', {d, fill: 'none', stroke, ...other}, parent);

  const list = data.shown.filter(r => r.key !== selected?.key);
  if (selected) {
    if (list.length >= 30) list.pop();
    list.push(selected);
  }

  view = view || trackBounds(l);
  const x = n => start + (width * (n - view.lo)) / (view.hi - view.lo);

  // Subtle band backgrounds for exon row and cohort lanes.
  node('rect', {x: 0, y: 28, width: svgWidth, height: 48, fill: '#f7faf9', rx: 4}, svg);
  for (let i = 0; i < sets.length; i++) {
    const laneTop = headerH + i * laneH;
    node('rect', {
      x: 0,
      y: laneTop,
      width: svgWidth,
      height: laneH - 6,
      fill: i % 2 === 0 ? '#ffffff' : '#fafcfc',
      stroke: '#e6eeef',
      'stroke-width': 1,
      rx: 6,
    }, svg);
  }

  // Coordinate ruler and centered tick labels.
  label(8, 18, `${l.chrom} · bp`, {class: 'ja-svg-kicker'});
  for (const coord of niceTicks(view.lo, view.hi, Math.floor(width / 150))) {
    const z = x(coord);
    if (z < start + 30 || z > start + width - 30) continue;
    label(z, 18, fmt(coord), {'text-anchor': 'middle', class: 'ja-svg-tick'});
    path(`M${z} 22v4`, '#9eb0b7', svg);
    path(`M${z} 26V${H - 8}`, '#e1eaeb', svg, {'stroke-dasharray': '3 4'});
  }

  // Reference exon and CDS model track.
  const exons = data.models.exons || [];
  const coding = data.models.cds;
  const showCDS = options.showCDS !== false && Array.isArray(coding);
  const strandArrow = exons.length ? (exons[0].strand === '+' ? '5′→3′ (+)' : '3′←5′ (−)') : '';
  label(8, 49, exons.length ? 'Reference model' : 'No reference model', {class: 'ja-svg-track-title'});
  if (strandArrow) label(8, 65, strandArrow, {class: 'ja-svg-track-sub'});

  if (exons.length) {
    path(`M${start} 52h${width}`, '#9eb0b7', svg, {'stroke-width': Math.min(2, Math.max(0.9, weight * 0.9))});
    const dir = exons[0].strand === '-' ? -1 : 1;
    const step = Math.max(70, width / 10);
    for (let cx = start + step / 2; cx < start + width - 14; cx += step) {
      path(`M${cx - dir * 3.5} 48.5L${cx + dir * 2.5} 52L${cx - dir * 3.5} 55.5`, '#9eb0b7', svg, {
        'stroke-width': 1.1,
        'stroke-linecap': 'round',
        'stroke-linejoin': 'round',
      });
    }
  }

  function block(lo, hi, height, kind) {
    const left = Math.max(start, x(lo));
    const right = Math.min(start + width, x(hi + 1));
    if (right <= left) return;
    const box = node('rect', {
      x: left,
      y: 52 - height / 2,
      width: Math.max(2, right - left),
      height,
      rx: 1.5,
      fill: kind === 'CDS' ? palette.cds : palette.exon,
      'data-feature': kind,
    }, svg);
    node('title', {}, box, `${kind} · ${l.chrom}:${fmt(lo)}–${fmt(hi)} (${fmtSpan(lo, hi)})`);
  }
  for (const exon of exons) block(exon.lo, exon.hi, showCDS ? 8 : 16, 'Exon');
  if (showCDS) for (const [lo, hi] of coding) block(lo, hi, 19, 'CDS');

  const clipId = `${elContainer.id || 'ja'}-clipping`;
  const clip = node('clipPath', {id: clipId}, node('defs', {}, svg));
  node('rect', {x: start, y: 78, width, height: H - 78}, clip);
  const group = node('g', {'clip-path': `url(#${clipId})`}, svg);

  const selectionBand = node('rect', {y: 82, height: H - 88, fill: '#0b7268', opacity: 0.08, 'pointer-events': 'none'}, group);
  const targets = [];

  // Floating tooltip next to the pointer; fixed positioning escapes the scroll frame.
  const tip = el('div', {className: 'ja-arc-tip', role: 'tooltip', hidden: true});
  function showTip(row, clientX, clientY) {
    const hl = highlights?.get(row.key) || null;
    const hlBadges = hl ? parseBadges(hl.badges) : [];
    tip.replaceChildren(
      el(
        'div',
        {className: 'ja-arc-tip-head'},
        el('strong', {className: 'ja-mono'}, row.key),
        refBadge(row.reference, mt),
      ),
      el('div', {className: 'ja-arc-tip-sub'}, `${fmtSpan(row.lo, row.hi)} ${mt ? 'interval' : 'intron'}`),
      ...sets.map((cohort, j) => {
        const r = row.tracks[j] || {};
        return el(
          'div',
          {className: 'ja-arc-tip-row'},
          el('span', null, cohort.displayName),
          el('strong', null, pct(r.runs, cohort.eligible)),
          el('small', null, `${fmt(r.runs)} / ${fmt(cohort.eligible)} · ${fmt(r.reads)} reads`),
        );
      }),
      hl && hl.delta != null
        ? el(
            'div',
            {className: 'ja-arc-tip-row'},
            el('span', null, 'Global top Δ usage (A − B)'),
            el('strong', null, fmtDelta(hl.delta)),
            el('small', null, [
              hl.arm_a && hl.arm_b ? `${hl.arm_a} − ${hl.arm_b}` : hl.cid,
              fmtSiteShort(hl.site),
              hl.adjusted != null ? `adj. P ${fmtPval(hl.adjusted)}` : null,
            ].filter(Boolean).join(' · ')),
          )
        : null,
      hl && hl.peak_label
        ? el(
            'div',
            {className: 'ja-arc-tip-row'},
            el('span', null, 'Global peak usage'),
            el('strong', null, fmtUsage(hl.peak_usage)),
            el('small', null, hl.peak_label),
          )
        : null,
      hlBadges.length
        ? el('div', {className: 'ja-hl-tip-badges'}, badgeList(hlBadges, {max: 4, compact: true}))
        : null,
      el('div', {className: 'ja-arc-tip-hint'}, 'Click to select · double-click for evidence'),
    );
    tip.hidden = false;
    const box = tip.getBoundingClientRect();
    const left = Math.min(window.innerWidth - box.width - 8, Math.max(8, clientX + 14));
    const top = clientY - box.height - 14 < 8 ? clientY + 18 : clientY - box.height - 14;
    tip.style.left = `${left}px`;
    tip.style.top = `${top}px`;
  }
  function setHot(hotRow) {
    const key = hotRow?.key ?? null;
    svg.classList.toggle('ja-hovering', key != null);
    for (const t of targets) {
      const isHot = key != null && t.row.key === key;
      const isCompeting = !mt && hotRow != null && !isHot
        && t.row.strand === hotRow.strand && (hotRow.strand === '+' || hotRow.strand === '-')
        && (t.row.lo === hotRow.lo || t.row.hi === hotRow.hi);
      t.g.classList.toggle('ja-hot', isHot);
      t.g.classList.toggle('ja-hl-competing', isCompeting);
    }
  }
  function clearHover() {
    tip.hidden = true;
    setHot(null);
    if (caption?.dataset.hovered === '1') {
      delete caption.dataset.hovered;
      if (caption.dataset.locked !== '1') caption.replaceChildren(...captionBeforeHover);
    }
  }
  svg.addEventListener('mouseleave', clearHover);
  svg.addEventListener('pointerdown', () => {
    tip.hidden = true;
  });

  function updateSelection(row) {
    selected = row;
    selectionBand.setAttribute('visibility', row ? 'visible' : 'hidden');
    if (row) {
      selectionBand.setAttribute('x', x(row.lo));
      selectionBand.setAttribute('width', Math.max(3, x(row.hi + 1) - x(row.lo)));
    }
    for (const target of targets) {
      const pressed = row?.key === target.row.key;
      target.g.setAttribute('aria-pressed', String(pressed));
      target.highlight.setAttribute('visibility', pressed ? 'visible' : 'hidden');
    }
  }

  function chooseRow(row) {
    // Keep arc nodes mounted so a second click and keyboard focus reach the same arc.
    updateSelection(row);
    choose(row);
  }

  let captionBeforeHover = [];
  function renderCaptionHover(cohort, row, r) {
    if (!caption || caption.dataset.locked === '1') return;
    if (!caption.dataset.hovered) captionBeforeHover = [...caption.childNodes];
    caption.dataset.hovered = '1';
    caption.replaceChildren(
      el(
        'div',
        {className: 'ja-caption-row'},
        el('strong', {className: 'ja-mono'}, row.key),
        refBadge(row.reference, mt),
        el('span', {className: 'ja-muted'}, fmtSpan(row.lo, row.hi)),
        el(
          'span',
          {className: 'ja-caption-stat'},
          `${cohort.displayName}: ${fmt(r.runs)} / ${fmt(cohort.eligible)} (${pct(r.runs, cohort.eligible)}) · ${fmt(r.reads)} reads`,
        ),
      ),
    );
  }

  function showDisambiguation(matches, cohort, trackIdx) {
    if (!caption) return;
    caption.dataset.locked = '1';
    const items = matches.map(t => {
      const r = t.row.tracks[trackIdx];
      return el(
        'button',
        {
          type: 'button',
          className: 'ja-disambig-btn',
          onClick: () => {
            delete caption.dataset.locked;
            chooseRow(t.row);
          },
        },
        el('span', {className: 'ja-mono'}, t.row.key),
        el('span', {className: 'ja-muted'}, ` · ${pct(r.runs, cohort.eligible)}`),
      );
    });
    const dismiss = el(
      'button',
      {
        type: 'button',
        className: 'ja-disambig-close',
        'aria-label': 'Dismiss overlapping junction picker',
        onClick: () => {
          delete caption.dataset.locked;
          if (selected) {
            caption.replaceChildren(
              el('span', {className: 'ja-caption-row'}, 'Selected: ', el('strong', {className: 'ja-mono'}, selected.key), refBadge(selected.reference, mt)),
            );
          } else {
            caption.replaceChildren();
          }
        },
      },
      '×',
    );
    caption.replaceChildren(
      el(
        'div',
        {className: 'ja-disambig-bar'},
        el('span', {className: 'ja-disambig-label'}, `${matches.length} overlapping ${mt ? 'split-read intervals' : 'junctions'} — choose one:`),
        el('div', {className: 'ja-disambig-list'}, ...items),
        dismiss,
      ),
    );
  }

  for (const [i, cohort] of sets.entries()) {
    const laneTop = headerH + i * laneH;
    const y = laneTop + laneH - 22;
    const hasFilters = cohort.filters && Object.keys(cohort.filters).length > 0;
    const titleLabel = label(10, laneTop + 36, cohort.displayName, {class: 'ja-svg-track-title'});
    const chars = Array.from(cohort.displayName);
    if (chars.length > 17) {
      titleLabel.textContent = chars.slice(0, 16).join('') + '…';
      node('title', {}, titleLabel, cohort.displayName);
    }
    label(10, laneTop + 54, `${fmt(cohort.eligible)} eligible`, {class: 'ja-svg-track-sub'});
    if (hasFilters) {
      label(10, laneTop + 70, 'Filtered subset', {class: 'ja-svg-track-filter'});
    }
    path(`M${start} ${y}h${width}`, '#c4d3d5', group, {'stroke-width': 1.2});

    for (const row of list) {
      if (row.hi < view.lo || row.lo > view.hi) continue;
      const a = x(row.lo);
      const b = x(row.hi + 1);
      const mid = (a + b) / 2;
      const r = row.tracks[i];
      const spanPx = Math.max(0, b - a);
      const h = Math.min(laneH - 34, 14 + (laneH - 50) * Math.sqrt(Math.min(1, spanPx / width)));
      const known = row.reference === 'pair';
      const unknown = row.reference === 'unknown';
      const color = mt ? palette.pair : options.colors?.[row.site_class] || palette[unknown ? 'unknown' : known ? 'pair' : 'outside'];
      const thick = weight * (1.5 + Math.log1p(100 * (r.fraction || 0)) * 1.65);
      const d = r.runs
        ? `M${a} ${y}Q${mid} ${y - 2 * h} ${b} ${y}`
        : `M${mid - 4.5} ${y - 4.5}l9 9m0-9l-9 9`;
      const title = `${cohort.displayName} · ${row.key} · ${mt ? 'Mitochondrial split read' : row.reference} · ${fmt(r.runs)} / ${fmt(cohort.eligible)} eligible (${pct(r.runs, cohort.eligible)}) · ${fmt(r.reads)} reads`;
      const g = node('g', {
        tabindex: 0,
        role: 'button',
        'aria-label': title,
        'stroke-linecap': 'round',
      }, group);
      const hit = path(d, 'transparent', g, {'stroke-width': 13});
      const compHalo = path(d, '#6366f1', g, {
        class: 'ja-hl-comp-halo',
        'stroke-width': thick + 4.5,
        opacity: 0.28,
        visibility: 'hidden',
        'pointer-events': 'none',
      });
      const hl = highlights?.get(row.key) || null;
      if (hl && r.runs) {
        const hlBadges = parseBadges(hl.badges);
        const isSwitch = hlBadges.includes('Switch');
        const haloColor = !hl.known ? '#d97706' : isSwitch ? '#5b3cc4' : '#0a7167';
        path(d, haloColor, g, {
          'stroke-width': thick + 4.8,
          opacity: 0.24,
          'pointer-events': 'none',
        });
      }
      const highlight = node('g', {'pointer-events': 'none'}, g);
      path(d, '#8ee0d0', highlight, {'stroke-width': thick + 5.5, opacity: 0.9});
      path(d, r.runs ? color : '#7e8990', g, {
        class: 'ja-line',
        'stroke-width': thick,
        'stroke-dasharray': mt || options.colors || known || !r.runs ? 'none' : unknown ? '1 4' : '5 4',
      });
      if (hl && r.runs && mid >= start + 4 && mid <= start + width - 4) {
        const apexY = y - h;
        const markerColor = hl.known ? '#0a7167' : '#d97706';
        const marker = node('g', {class: 'ja-hl-apex-marker'}, g);
        if (!hl.known) {
          const s = 4.6;
          node('polygon', {
            points: `${mid},${apexY - s} ${mid + s},${apexY} ${mid},${apexY + s} ${mid - s},${apexY}`,
            fill: markerColor,
            stroke: '#ffffff',
            'stroke-width': 1.2,
          }, marker);
        } else {
          node('circle', {
            cx: mid,
            cy: apexY,
            r: 4,
            fill: markerColor,
            stroke: '#ffffff',
            'stroke-width': 1.2,
          }, marker);
        }
      }
      if (r.runs) {
        node('circle', {cx: a, cy: y, r: 3, fill: '#0b7268'}, highlight);
        node('circle', {cx: b, cy: y, r: 3, fill: '#0b7268'}, highlight);
      }
      targets.push({g, hit, highlight, compHalo, row, i});
      g.onmouseenter = e => {
        renderCaptionHover(cohort, row, r);
        setHot(row);
        showTip(row, e.clientX, e.clientY);
      };
      g.onmousemove = e => showTip(row, e.clientX, e.clientY);
      g.onmouseleave = clearHover;
      g.onfocus = () => {
        renderCaptionHover(cohort, row, r);
        setHot(row);
        const box = g.getBoundingClientRect();
        showTip(row, box.left + box.width / 2, box.top);
      };
      g.onblur = clearHover;
      g.onclick = e => {
        const ctm = svg.getScreenCTM();
        if (!ctm) {
          delete caption?.dataset.locked;
          chooseRow(row);
          return;
        }
        const point = new DOMPoint(e.clientX, e.clientY).matrixTransform(ctm.inverse());
        const matches = targets.filter(t => t.i === i && t.hit.isPointInStroke(point));
        if (matches.length <= 1) {
          if (caption) delete caption.dataset.locked;
          chooseRow(row);
          return;
        }
        showDisambiguation(matches, cohort, i);
      };
      if (options.onInspect) {
        g.ondblclick = e => {
          e.stopPropagation();
          if (caption) delete caption.dataset.locked;
          options.onInspect(row);
        };
      }
      g.onkeydown = e => {
        if (e.key === 'Enter' || e.key === ' ') {
          e.preventDefault();
          if (caption) delete caption.dataset.locked;
          chooseRow(row);
          elContainer.querySelectorAll('g[aria-pressed="true"]')[i]?.focus();
          return;
        }
        if (e.key === 'Escape') {
          if (caption) delete caption.dataset.locked;
          chooseRow(null);
          return;
        }
        if (!e.key.startsWith('Arrow')) return;
        e.preventDefault();
        const lane = targets.filter(t => t.i === i).sort((p, q) => p.row.lo - q.row.lo || p.row.hi - q.row.hi);
        const k = lane.findIndex(t => t.g === g);
        const target = e.key === 'ArrowLeft'
          ? lane.at(k - 1)
          : e.key === 'ArrowRight'
            ? lane[(k + 1) % lane.length]
            : targets.find(t => t.i !== i && t.row.key === row.key);
        target?.g.focus();
      };
    }
  }
  updateSelection(selected);

  if (options.onZoom) {
    regionSelection(
      svg,
      () => ({
        left: start / svgWidth,
        right: (start + width) / svgWidth,
        start: Math.ceil(view.lo),
        end: Math.floor(view.hi),
        breakpoints: [[0, view.lo], [1, view.hi]],
      }),
      options.onZoom,
    );
  }
  elContainer.replaceChildren(svg, tip);
  return view;
}
