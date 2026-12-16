// Drag in screen coordinates, then invert the exact scale used by the renderer.
import {fmtSpan} from './dom.js';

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

export function regionSelection(element, getMapping, zoom) {
  const selection = document.createElement('div');
  selection.className = 'ja-drag-selection';
  selection.setAttribute('aria-hidden', 'true');
  const label = document.createElement('span');
  selection.append(label);
  let drag;
  let moved = false;

  function onKey(event) {
    if (drag && event.key === 'Escape') {
      moved = false;
      finish();
    }
  }

  function finish() {
    window.removeEventListener('keydown', onKey);
    selection.remove();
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
    drag = {origin, mapping, bounds, pointer: event.pointerId, target: event.target};
    window.addEventListener('keydown', onKey);
  });
  element.addEventListener('pointermove', event => {
    if (!drag || drag.pointer !== event.pointerId) return;
    const area = region(event);
    if (!moved && area.width < 6) return;
    if (!moved) drag.target.setPointerCapture(event.pointerId);
    moved = true;
    if (!selection.isConnected) document.body.append(selection);
    const bounds = element.getBoundingClientRect();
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
    const area = region(event);
    finish();
    if (moved && area.width >= 6 && area.hi > area.lo) zoom({lo: area.lo, hi: area.hi});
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
