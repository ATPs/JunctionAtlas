// Drag in screen coordinates, then invert the exact scale used by the renderer.
import {el, fmtSpan} from './dom.js';

export function fitWindow(view, bounds) {
  const minLo = Math.round(bounds.lo);
  const maxHi = Math.round(bounds.hi);
  const maxSpan = Math.max(1, maxHi - minLo);
  const span = Math.max(1, Math.min(maxSpan, Math.round(view.hi - view.lo)));
  const lo = Math.max(minLo, Math.min(maxHi - span, Math.round(view.lo)));
  return {lo, hi: lo + span};
}

export function viewportControls(container, getWindow, setWindow, getBounds, fitLabel = 'Fit', isReversed = null) {
  let mode = 'pan';
  const pan = el('button', {
    type: 'button', 'aria-pressed': 'true', title: 'Drag to move along the genome (Shift+drag for box zoom)',
    onClick: () => setMode('pan'),
  }, 'Pan');
  const select = el('button', {
    type: 'button', 'aria-pressed': 'false', title: 'Drag to select a region to zoom into',
    onClick: () => setMode('zoom'),
  }, 'Box zoom');

  function setMode(next) {
    mode = next;
    pan.setAttribute('aria-pressed', String(mode === 'pan'));
    select.setAttribute('aria-pressed', String(mode === 'zoom'));
    container.dataset.dragMode = mode;
  }
  setMode(mode);

  function change(factor, offset) {
    const bounds = getBounds();
    if (!bounds) return;
    const view = getWindow() || bounds;
    const span = view.hi - view.lo;
    const dir = isReversed?.() ? -1 : 1;
    const mid = (view.lo + view.hi) / 2 + span * offset * dir;
    const half = Math.max(1, span * factor) / 2;
    setWindow(fitWindow({lo: mid - half, hi: mid + half}, bounds));
  }
  const button = (label, action, accessibleName) => el('button', {
    type: 'button', onClick: action, 'aria-label': accessibleName,
  }, label);
  const controls = el('div', {className: 'ja-viewport-controls'},
    el('div', {className: 'ja-zoom-group', role: 'group', 'aria-label': 'Plot drag mode'}, pan, select),
    el('div', {className: 'ja-zoom-group', role: 'group', 'aria-label': 'Plot navigation'},
      button('←', () => change(1, -0.3), 'Pan left'),
      button('Zoom in', () => change(0.5, 0)),
      button('Zoom out', () => change(2, 0)),
      button('→', () => change(1, 0.3), 'Pan right'),
      button(fitLabel, () => { if (getBounds()) setWindow(null); }),
    ),
  );
  controls.addEventListener('keydown', event => {
    if (event.key === 'ArrowLeft' || event.key === 'ArrowRight') {
      event.preventDefault();
      change(1, event.key === 'ArrowLeft' ? -0.3 : 0.3);
    }
  });
  return controls;
}

export function coordinateAt(mapping, fraction) {
  const span = mapping.right - mapping.left;
  if (!span) return mapping.start;
  const t = (fraction - mapping.left) / span;
  const x = Math.max(0, Math.min(1, mapping.reverse ? 1 - t : t));
  const points = mapping.breakpoints;
  if (!points || points.length < 2) return mapping.start;
  let index = points.findIndex(([position], i) => i > 0 && position >= x);
  if (index < 1) index = points.length - 1;
  const [a, start] = points[index - 1];
  const [b, end] = points[index];
  const position = b === a ? Math.round(start) : Math.round(start + ((end - start) * (x - a)) / (b - a));
  return Math.max(mapping.start, Math.min(mapping.end, position));
}

export function regionSelection(element, getMapping, onRegion) {
  const selection = document.createElement('div');
  selection.className = 'ja-drag-selection';
  selection.setAttribute('aria-hidden', 'true');
  const label = document.createElement('span');
  selection.append(label);
  const panHud = document.createElement('div');
  panHud.className = 'ja-drag-pan-hud';
  panHud.setAttribute('aria-hidden', 'true');
  let drag;
  let moved = false;

  function onKey(event) {
    if (drag && event.key === 'Escape') {
      finish();
    }
  }

  function finish() {
    window.removeEventListener('keydown', onKey);
    selection.remove();
    panHud.remove();
    delete element.dataset.dragging;
    drag = null;
  }

  function region(event) {
    const {bounds, mapping, origin} = drag;
    const x = Math.min(mapping.right, Math.max(mapping.left, (event.clientX - bounds.left) / bounds.width));
    const first = coordinateAt(mapping, origin);
    const last = coordinateAt(mapping, x);
    return {
      left: bounds.left + bounds.width * Math.min(origin, x),
      width: Math.abs(x - origin) * bounds.width,
      lo: Math.min(first, last),
      hi: Math.max(first, last),
    };
  }

  element.draggable = false;
  element.classList.add('ja-zoomable');
  element.addEventListener('pointerdown', event => {
    if (event.button !== 0 || !event.isPrimary) return;
    moved = false;
    const mapping = getMapping();
    if (!mapping) return;
    const bounds = element.getBoundingClientRect();
    if (!bounds.width) return;
    const origin = (event.clientX - bounds.left) / bounds.width;
    if (origin < mapping.left || origin > mapping.right) return;
    const configured = element.closest('[data-drag-mode]')?.dataset.dragMode || 'zoom';
    const mode = event.shiftKey ? 'zoom' : configured;
    drag = {origin, mapping, bounds, mode, pointer: event.pointerId};
    window.addEventListener('keydown', onKey);
  });
  element.addEventListener('pointermove', event => {
    if (!drag || drag.pointer !== event.pointerId) return;
    const area = region(event);
    if (!moved && area.width < 6) return;
    if (!moved) {
      try {
        element.setPointerCapture(event.pointerId);
      } catch {
        // Synthetic or detached pointers may not support capture.
      }
    }
    moved = true;
    element.dataset.dragging = drag.mode;
    const bounds = element.getBoundingClientRect();
    if (drag.mode === 'pan') {
      const {mapping, origin} = drag;
      const shift = coordinateAt(mapping, origin) - coordinateAt(mapping, (event.clientX - drag.bounds.left) / drag.bounds.width);
      const nextLo = Math.max(1, Math.round(mapping.start + shift));
      const nextHi = Math.max(nextLo, Math.round(mapping.end + shift));
      if (!panHud.isConnected) document.body.append(panHud);
      const top = Math.max(8, Math.min(innerHeight - 38, bounds.top + 8));
      const center = Math.max(110, Math.min(innerWidth - 110, bounds.left + bounds.width / 2));
      Object.assign(panHud.style, {left: `${center}px`, top: `${top}px`});
      panHud.textContent = `Pan → ${nextLo.toLocaleString('en-US')} – ${nextHi.toLocaleString('en-US')} (${fmtSpan(nextLo, nextHi)})`;
      return;
    }
    if (!selection.isConnected) document.body.append(selection);
    const top = Math.max(0, bounds.top);
    Object.assign(selection.style, {
      left: `${area.left}px`,
      width: `${area.width}px`,
      top: `${top}px`,
      height: `${Math.max(0, Math.min(innerHeight, bounds.bottom) - top)}px`,
    });
    label.textContent = `${area.lo.toLocaleString('en-US')} – ${area.hi.toLocaleString('en-US')} (${fmtSpan(area.lo, area.hi)})`;
    label.style.right = area.left > innerWidth - 260 ? '0' : 'auto';
  });
  element.addEventListener('pointerup', event => {
    if (!drag || drag.pointer !== event.pointerId) return;
    const {mapping, origin, mode, bounds} = drag;
    const area = region(event);
    finish();
    if (!moved) return;
    if (mode === 'pan') {
      const shift = coordinateAt(mapping, origin) - coordinateAt(mapping, (event.clientX - bounds.left) / bounds.width);
      onRegion({lo: mapping.start + shift, hi: mapping.end + shift});
    } else if (area.width >= 6 && area.hi > area.lo) {
      onRegion({lo: area.lo, hi: area.hi});
    }
  });
  element.addEventListener(
    'click',
    event => {
      if (moved) {
        event.stopImmediatePropagation();
        event.preventDefault();
        moved = false;
      }
    },
    true,
  );
  for (const name of ['pointercancel', 'lostpointercapture']) element.addEventListener(name, finish);
  element.addEventListener('pointerleave', () => {
    if (drag && !moved) finish();
  });
}
