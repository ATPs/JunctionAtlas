// The host supplies project links. The filter itself always uses local study IDs.
import {debounce, el, fmt, renderFailure, renderPager, safeUrl} from './dom.js';

export function sampleFinder({$, names, field, request, submit, onFilterCount}) {
  const target = $('target');
  const kind = $('kind');
  const search = $('keywords');
  const list = $('options');
  const info = $('finder-info');
  const applyBtn = $('apply');
  const clearBtn = $('clear');
  const labels = {study: 'SRA studies', cell_line: 'CCLE cell lines', tissue: 'GTEx tissues'};
  const fields = ['study', 'cell_line', 'tissue'];
  const selected = {};
  const suffix = () => (target.value === 'compare' ? '2' : '');
  const cohort = () => field(target.value)?.value || '';
  const id = () => kind.value + suffix();
  let version = 0;

  function appliedSet(key) {
    const input = field(key);
    return new Set((input?.value || '').split('|').filter(Boolean));
  }

  function hasPendingChanges() {
    for (const key of Object.keys(selected)) {
      const staged = selected[key];
      const applied = appliedSet(key);
      if (staged.size !== applied.size) return true;
      for (const value of staged) {
        if (!applied.has(value)) return true;
      }
    }
    return false;
  }

  function totalStaged() {
    return Object.values(selected).reduce((sum, set) => sum + set.size, 0);
  }

  function totalApplied() {
    let count = 0;
    for (const key of Object.keys(selected)) count += appliedSet(key).size;
    return count;
  }

  function selections() {
    const chips = $('chips');
    const appliedEl = $('applied');
    chips.replaceChildren();
    appliedEl.replaceChildren();

    for (const key of Object.keys(selected)) {
      const trackLabel = key.endsWith('2') ? 'Comparison' : 'Primary';
      const appliedValues = [...appliedSet(key)];
      for (const value of appliedValues) {
        appliedEl.append(
          el(
            'span',
            {className: 'ja-applied-pill'},
            el('span', {className: 'ja-pill-track'}, trackLabel),
            el('span', null, value.replaceAll('_', ' ')),
            el(
              'button',
              {
                type: 'button',
                className: 'ja-pill-remove',
                'aria-label': `Remove ${trackLabel} filter ${value}`,
                onClick: () => {
                  const next = appliedValues.filter(v => v !== value);
                  field(key).value = next.join('|');
                  selected[key].delete(value);
                  selections();
                  submit(true);
                },
              },
              '×',
            ),
          ),
        );
      }

      for (const value of selected[key]) {
        chips.append(
          el(
            'button',
            {
              type: 'button',
              className: 'ja-staged-chip',
              onClick: () => {
                selected[key].delete(value);
                selections();
                for (const box of list.querySelectorAll('input[type="checkbox"]')) {
                  box.checked = selected[id()]?.has(box.value) || false;
                }
              },
            },
            el('span', {className: 'ja-pill-track'}, trackLabel),
            ` ${value.replaceAll('_', ' ')} `,
            el('span', {'aria-hidden': 'true'}, '×'),
          ),
        );
      }
    }

    const appliedCount = totalApplied();
    const stagedCount = totalStaged();
    const pending = hasPendingChanges();

    $('reset').hidden = appliedCount === 0;
    if (onFilterCount) onFilterCount(appliedCount);

    applyBtn.textContent = stagedCount
      ? `Apply selection (${stagedCount})`
      : pending
        ? 'Apply cleared filters'
        : 'Apply selection';
    applyBtn.classList.toggle('ja-dirty', pending);
    clearBtn.disabled = stagedCount === 0;

    const pendingEl = $('finder-pending');
    if (pendingEl) {
      pendingEl.hidden = !pending;
    }
  }

  function restore(values = {}) {
    $('fields').replaceChildren();
    for (const key of Object.keys(selected)) delete selected[key];
    target.replaceChildren();
    for (const track of ['cohort', 'compare']) {
      const group = field(track).value;
      if (!group) continue;
      const second = track === 'compare';
      target.add(new Option(`${second ? 'Comparison' : 'Primary'} · ${names[group]}`, track));
      for (const key of fields) {
        if (key === 'cell_line' && field('assembly').value !== 'GRCh38') continue;
        if ((key === 'tissue') !== (group === 'gtex')) continue;
        const input = el('input', {
          type: 'hidden',
          name: key + (second ? '2' : ''),
          form: 'ja-form',
          value: values[key + (second ? '2' : '')] || '',
        });
        selected[input.name] = new Set(input.value.split('|').filter(Boolean));
        $('fields').append(input);
      }
    }
    selections();
  }

  function entry(row) {
    const unit = kind.value === 'tissue' ? 'records' : 'runs';
    const checked = selected[id()]?.has(row.label) || false;
    const other = cohort() === 'bulk' ? 'smartseq' : 'bulk';

    const card = el('article', {className: 'ja-choice'});

    const header = el(
      'div',
      {className: 'ja-choice-head'},
      el(
        'label',
        {className: 'ja-check ja-choice-check'},
        el('input', {
          type: 'checkbox',
          value: row.label,
          checked,
          disabled: !row.n,
        }),
        el('strong', {className: kind.value === 'study' ? 'ja-mono' : ''}, row.label.replaceAll('_', ' ')),
      ),
      el(
        'span',
        {className: `ja-badge ${row.n ? 'ja-badge-subtle' : 'ja-badge-muted'}`},
        `${fmt(row.n)} eligible ${unit}`,
      ),
    );
    card.append(header);

    if (row.other) {
      card.append(
        el(
          'button',
          {
            type: 'button',
            className: 'ja-switch-btn',
            dataset: {switch: other, study: row.label},
          },
          `Switch to ${fmt(row.other)} ${names[other]} runs →`,
        ),
      );
    }

    if (row.title) {
      card.append(el('h3', null, row.title));
    }

    if (row.projects?.length) {
      const projRow = el('div', {className: 'ja-project-links'});
      for (const p of row.projects) {
        const href = safeUrl(p.url);
        const chip = el('span', {className: 'ja-project-item'});
        if (href) {
          chip.append(
            el('a', {href, target: '_blank', rel: 'noopener noreferrer'}, `${p.accession} ↗`),
          );
        } else {
          chip.append(el('strong', {className: 'ja-mono'}, p.accession));
        }
        if (p.geo) chip.append(el('span', {className: 'ja-badge ja-badge-subtle'}, p.geo));
        if (p.title && p.title !== row.title) {
          chip.append(el('span', {className: 'ja-muted'}, ` · ${p.title}`));
        }
        projRow.append(chip);
      }
      card.append(projRow);
    }

    if (row.description) {
      const desc = el('p', {className: 'ja-choice-desc', title: 'Click to expand or collapse'}, row.description);
      desc.onclick = () => desc.classList.toggle('ja-expanded');
      card.append(desc);
    }

    if (row.examples?.length) {
      const tags = el('div', {className: 'ja-example-tags'});
      for (const ex of row.examples.slice(0, 6)) {
        tags.append(el('span', {className: 'ja-attr-tag'}, ex));
      }
      card.append(tags);
    }

    return card;
  }

  async function results(page = 1) {
    const stamp = ++version;
    list.replaceChildren();
    $('option-pages').replaceChildren();
    info.replaceChildren(el('span', {className: 'ja-loading-inline'}, 'Searching available records…'));
    try {
      const data = await request('browse', {cohort: cohort(), field: kind.value, text: search.value, page});
      if (stamp !== version) return;
      info.replaceChildren(
        el(
          'span',
          null,
          el('strong', null, `${fmt(data.total)} ${data.total === 1 ? 'match' : 'matches'}`),
          ` · ${names[cohort()]}`,
          data.enriched ? ' · Includes local BioProjects.' : '.',
          kind.value === 'study'
            ? ' Study matches describe metadata; inspect a junction to check read support.'
            : '',
        ),
      );
      if (!data.items.length) {
        list.replaceChildren(
          el(
            'div',
            {className: 'ja-empty-card'},
            `No ${labels[kind.value].toLowerCase()} matched “${search.value.trim()}”. Try a broader keyword or accession.`,
          ),
        );
        return;
      }
      list.replaceChildren(...data.items.map(entry));
      renderPager($('option-pages'), data.total, page, data.size, n => {
        results(n);
        search.focus();
        search.scrollIntoView({block: 'center'});
      });
    } catch (error) {
      renderFailure(info, error);
    }
  }

  function setKind(text = '') {
    search.value = text;
    search.placeholder = {
      study: field('assembly').value === 'GRCh38'
        ? 'e.g. SRP156452, PRJNA484735, immune stimulation'
        : 'e.g. cortex, development or an SRA study ID',
      tissue: 'e.g. brain, artery, whole blood',
      cell_line: 'e.g. A549, lung, breast',
    }[kind.value] || '';
    results();
  }

  function start(lookup = null) {
    if (lookup) target.value = lookup.track ? 'compare' : 'cohort';
    kind.replaceChildren();
    const order = cohort() === 'ccle' && !lookup
      ? ['cell_line', 'study', 'tissue']
      : fields;
    for (const key of order) {
      if (selected[key + suffix()]) kind.add(new Option(labels[key], key));
    }
    setKind(lookup?.text || '');
  }

  function apply() {
    const filters = Object.entries(selected).map(([key, values]) => [key, [...values].join('|')]);
    if (filters.some(([, value]) => value.length > 512)) {
      renderFailure(info, new Error('Choose fewer items. Each filter field accepts up to 512 characters.'));
      return;
    }
    for (const [key, value] of filters) field(key).value = value;
    selections();
    submit(true, 'overview');
  }

  target.onchange = () => start();
  kind.onchange = () => setKind();
  search.oninput = debounce(() => results());
  list.onchange = event => {
    const box = event.target;
    if (!box || box.type !== 'checkbox') return;
    if (box.checked) selected[id()].add(box.value);
    else selected[id()].delete(box.value);
    selections();
  };
  list.onclick = event => {
    const button = event.target.closest('[data-switch]');
    if (!button) return;
    const track = target.value;
    const which = suffix();
    field(track).value = button.dataset.switch;
    selected['study' + which] = new Set([button.dataset.study]);
    if (selected['cell_line' + which]) selected['cell_line' + which].clear();
    apply();
  };
  applyBtn.onclick = apply;
  clearBtn.onclick = () => {
    for (const values of Object.values(selected)) values.clear();
    for (const box of list.querySelectorAll('input[type="checkbox"]')) box.checked = false;
    selections();
  };
  return {start, restore, selections};
}
