import {debounce, el, fmt, fmtSpan, populateSelect, renderFailure} from './dom.js';
import {fitWindow, regionSelection, viewportControls} from './zoom.js';

// The preview and downloads go through the same server-side renderer.
export function transcriptStudio({$, api, request}) {
  const form = $('style');
  const input = name => form.elements.namedItem(name);
  const image = $('figure');
  const previewWrap = $('figure-wrap');
  const status = $('figure-status');
  const genes = $('gene');
  const modelFilter = $('model-filter');
  const modelCount = $('model-count');
  let current = null;
  let model = null;
  let junction = null;
  let carrying = [];
  let chosen = new Set();
  let previewURL = null;
  let controller = null;
  let mapping = null;
  let region = null;
  const zoomHistory = [];

  function setLoading(flag) {
    if (previewWrap) previewWrap.dataset.loading = flag ? 'true' : 'false';
  }

  function updateCount() {
    if (!model || !modelCount) return;
    modelCount.textContent = `${fmt(chosen.size)} of ${fmt(model.transcripts.length)} selected`;
  }

  function changeRegion(next) {
    region = next;
    $('undo-region').disabled = !zoomHistory.length;
    $('region-label').textContent = region
      ? `${model.chrom}:${fmt(region.lo)}–${fmt(region.hi)} (${fmtSpan(region.lo, region.hi)})`
      : `Full gene (${fmtSpan(model.lo, model.hi)})`;
    update();
  }

  const bounds = () => model && {lo: model.lo, hi: model.hi};
  function navigate(next) {
    const limits = bounds();
    if (!limits) return;
    const fitted = next && fitWindow(next, limits);
    const target = fitted && (fitted.lo !== limits.lo || fitted.hi !== limits.hi) ? fitted : null;
    if (target?.lo === region?.lo && target?.hi === region?.hi) return;
    zoomHistory.push(region);
    changeRegion(target);
  }
  regionSelection(image, () => mapping, navigate);
  $('transcript-viewport').prepend(viewportControls(previewWrap, () => region, navigate, bounds, 'Fit gene', () => Boolean(mapping?.reverse)));
  $('undo-region').onclick = () => changeRegion(zoomHistory.pop());

  function sorted() {
    const tx = model.transcripts;
    const ids = [...chosen];
    const order = input('order').value;
    if (order === 'id') {
      return ids.sort((a, b) => tx[a].transcript_id.localeCompare(tx[b].transcript_id));
    }
    if (order === 'exons') {
      return ids.sort((a, b) => tx[b].exons.length - tx[a].exons.length || a - b);
    }
    return ids.sort((a, b) => a - b);
  }

  function parameters(format) {
    if (!chosen.size) throw new Error('Select at least one transcript to draw.');
    if (!form.reportValidity()) throw new Error('Check the figure settings.');
    const params = new URLSearchParams(new FormData(form));
    params.delete('order');
    params.set('format', format);
    params.set('assembly', model.assembly);
    if (region) {
      params.set('start', region.lo);
      params.set('end', region.hi);
    }
    params.set('q', model.gene_id);
    params.set('rows', sorted().join(','));
    for (const box of form.querySelectorAll('[type="checkbox"]')) params.set(box.name, box.checked);
    return params;
  }

  async function render(format = 'svg', download = false, triggerBtn = null) {
    if (!model) return;
    const sourceModel = model;
    const preview = !download;
    let pending;
    if (preview) {
      controller?.abort();
      pending = controller = new AbortController();
      setLoading(true);
    } else if (triggerBtn) {
      triggerBtn.disabled = true;
      triggerBtn.dataset.origLabel = triggerBtn.textContent;
      triggerBtn.textContent = '…';
    }
    try {
      const params = parameters(format);
      if (preview) params.set('preview', '1');
      status.replaceChildren(
        el('span', {className: 'ja-loading-inline'}, download ? `Preparing ${format.toUpperCase()} download…` : 'Updating preview…'),
      );
      const response = await fetch(`${api}figure/?${params}`, {signal: pending?.signal});
      if (response.redirected) throw new Error('Sign in again to view the figure.');
      if (!response.ok) {
        let msg = `Figure rendering failed (${response.status}).`;
        if (response.headers.get('content-type')?.includes('application/json')) {
          const payload = await response.json();
          if (payload?.error) msg = payload.error;
        }
        throw new Error(msg);
      }
      let blob;
      const data = preview ? await response.json() : null;
      blob = data ? new Blob([data.svg], {type: 'image/svg+xml'}) : await response.blob();
      if (model !== sourceModel || pending?.signal.aborted) return;
      const url = URL.createObjectURL(blob);
      if (preview) {
        if (previewURL) URL.revokeObjectURL(previewURL);
        previewURL = url;
        image.src = url;
        image.alt = `${model.symbol} · ${chosen.size} reference transcript structures`;
        image.hidden = false;
        mapping = data.mapping;
      } else {
        const link = el('a', {
          href: url,
          download: `${model.symbol}-${params.get('scale')}.${format}`,
        });
        link.click();
        setTimeout(() => URL.revokeObjectURL(url), 30000);
      }
      status.textContent = `${fmt(chosen.size)} of ${fmt(model.transcripts.length)} transcripts · ` +
        (params.get('scale') === 'compressed'
          ? `Shared intronic gaps longer than ${fmt(Number(params.get('max_intron')))} bp are shortened.`
          : 'Exon and intron lengths use a proportional genomic scale.');
    } catch (error) {
      if (error.name === 'AbortError') return;
      if (preview && error?.name !== 'AbortError' && !chosen.size) {
        image.hidden = true;
      }
      renderFailure(status, error);
    } finally {
      if (preview && controller === pending && !pending.signal.aborted) setLoading(false);
      if (triggerBtn) {
        triggerBtn.disabled = false;
        if (triggerBtn.dataset.origLabel) triggerBtn.textContent = triggerBtn.dataset.origLabel;
      }
    }
  }

  const schedule = debounce(() => render(), 220);

  function update() {
    if (!model) return;
    controller?.abort();
    mapping = null;
    updateCount();
    const ref = input('reference');
    const previous = ref.value;
    const refOptions = [['', 'No comparison']];
    for (const i of sorted()) {
      const id = model.transcripts[i].transcript_id;
      refOptions.push([id, id]);
    }
    populateSelect(ref, refOptions, refOptions.some(([v]) => v === previous) ? previous : '');
    input('max_intron').disabled = input('scale').value !== 'compressed';
    input('cds_color').disabled = !input('show_cds').checked;
    $('figure-name').textContent = `${model.symbol} · ${model.chrom} (${model.strand})`;
    if (!chosen.size) {
      image.hidden = true;
      setLoading(false);
      renderFailure(status, new Error('Select at least one transcript to draw.'));
      return;
    }
    setLoading(true);
    schedule();
  }

  function applyModelFilter() {
    if (!modelFilter) return;
    const term = modelFilter.value.trim().toLowerCase();
    for (const label of $('models').querySelectorAll('label')) {
      label.hidden = Boolean(term) && !label.textContent.toLowerCase().includes(term);
    }
  }

  function reset() {
    if (!model) return;
    form.reset();
    zoomHistory.length = 0;
    if (modelFilter) modelFilter.value = '';
    const indexed = model.transcripts.every(tx => Array.isArray(tx.cds));
    input('show_cds').disabled = !indexed;
    input('show_cds').checked = indexed;
    $('cds-note').textContent = indexed
      ? `${fmt(model.transcripts.filter(tx => tx.cds.length).length)} of ${fmt(model.transcripts.length)} models have CDS annotation. Thick blocks mark CDS.`
      : 'CDS annotation is unavailable for this catalog.';
    input('reference').value = '';
    input('title').value = model.symbol;
    chosen = new Set(model.transcripts.keys());
    const items = $('models');
    items.replaceChildren();
    model.transcripts.forEach((tx, i) => {
      const coding = tx.cds?.reduce((total, [lo, hi]) => total + hi - lo + 1, 0);
      const meta = [
        `${tx.exons.length} ${tx.exons.length === 1 ? 'exon' : 'exons'}`,
        tx.bases ? `${fmt(tx.bases)} bp` : null,
        coding == null ? null : coding ? `${fmt(coding)} bp CDS` : 'Non-coding',
      ].filter(Boolean).join(' · ');
      const box = el('input', {type: 'checkbox', checked: true, value: String(i)});
      const label = el(
        'label',
        {className: 'ja-check ja-model-item'},
        box,
        el(
          'span',
          {className: 'ja-model-text'},
          el('strong', {className: 'ja-mono'}, tx.transcript_id),
          el('span', {className: 'ja-model-meta'}, meta),
        ),
      );
      items.append(label);
    });
    changeRegion(null);
  }

  function markJunction() {
    carrying = [];
    if (junction && junction.strand === model.strand && junction.chrom === model.chrom) {
      model.transcripts.forEach((tx, index) => {
        const found = tx.exons.some(
          ([start], i) => i > 0 && tx.exons[i - 1][1] + 1 === junction.lo && start - 1 === junction.hi,
        );
        if (found) carrying.push(index);
      });
    }
    $('carrying').hidden = carrying.length === 0;
    $('carrying').textContent = `Only matching (${carrying.length})`;
    $('model-note').textContent = junction
      ? `${carrying.length} reference ${carrying.length === 1 ? 'transcript contains' : 'transcripts contain'} ${junction.key}.`
      : '';
    for (const box of $('models').querySelectorAll('input[type="checkbox"]')) {
      box.parentElement.classList.toggle('ja-matching', carrying.includes(Number(box.value)));
    }
  }

  async function fetchGene() {
    model = null;
    controller?.abort();
    image.hidden = true;
    setLoading(true);
    $('models').replaceChildren();
    status.replaceChildren(el('span', {className: 'ja-loading-inline'}, 'Loading transcript models…'));
    try {
      model = await request('transcripts', {q: genes.value});
      reset();
      markJunction();
    } catch (error) {
      setLoading(false);
      renderFailure(status, error);
    }
  }

  $('models').onchange = event => {
    const box = event.target;
    if (!box || box.type !== 'checkbox') return;
    if (box.checked) chosen.add(Number(box.value));
    else chosen.delete(Number(box.value));
    update();
  };
  if (modelFilter) modelFilter.oninput = applyModelFilter;

  for (const action of ['all', 'none', 'carrying']) {
    $(action).onclick = () => {
      if (!model) return;
      const selection = action === 'carrying' ? carrying : model.transcripts.keys();
      chosen = action === 'none' ? new Set() : new Set(selection);
      for (const box of $('models').querySelectorAll('input[type="checkbox"]')) {
        box.checked = chosen.has(Number(box.value));
      }
      update();
    };
  }
  $('figure-reset').onclick = () => {
    reset();
    markJunction();
  };
  form.oninput = update;
  form.onsubmit = event => event.preventDefault();
  genes.onchange = fetchGene;
  for (const button of document.querySelectorAll('#ja [data-format]')) {
    button.onclick = () => render(button.dataset.format, true, button);
  }

  return (data, active) => {
    junction = active;
    const options = data.models.genes;
    const key = `${data.version?.assembly || ''}:${data.location.chrom}:${data.location.lo}:${data.location.hi}:${options.map(g => g.gene_id).join(',')}`;
    if (current === key && model) {
      if (junction?.genes?.length && !junction.genes.includes(model.gene_id)) {
        const matching = options.find(g => junction.genes.includes(g.gene_id));
        if (matching) {
          genes.value = matching.gene_id;
          fetchGene();
          return;
        }
      }
      markJunction();
      return;
    }
    current = key;
    genes.replaceChildren();
    for (const g of options) genes.add(new Option(`${g.symbol} · ${g.gene_id}`, g.gene_id));
    const matching = options.find(g => junction?.genes?.includes(g.gene_id));
    if (matching) genes.value = matching.gene_id;
    if (options.length) fetchGene();
    else status.textContent = 'No reference gene overlaps this region.';
  };
}
