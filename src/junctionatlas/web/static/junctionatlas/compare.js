// Profiles use the same ordered junctions and support thresholds as the landscape.
import {deltaLabel, el, fmt, fmtFrac, pct, populateSelect, pos, refBadge, isMitochondrial, renderPager} from './dom.js';
import {structurePreview} from './evidence.js';

const fields = {study: 'Studies', tissue: 'Tissues', cancer_type: 'Cancer types', cell_line: 'Cell lines', run: 'Runs / records'};
const singularFields = {study: 'study', tissue: 'tissue', cancer_type: 'cancer type', cell_line: 'cell line'};
const pageSize = 50;

function selector(label, options, value, change) {
  const input = el('select', {onChange: event => change(event.target.value)});
  populateSelect(input, options, value);
  return el('label', null, label, input);
}

function groupName(group, index) {
  const letter = index ? 'B' : 'A';
  const ids = group.filters.rail_ids;
  if (ids) return group.displayName;
  const labels = Object.values(group.filters).flat();
  const name = labels.length ? labels.join(', ') : group.displayName;
  return name.startsWith(letter + ' · ') ? name : letter + ' · ' + name;
}

function pairedPlot(state, selectColumn) {
  const mt = isMitochondrial(state);
  const legend = el('div', {className: 'ja-pair-legend'},
    state.cohorts.map((group, i) => el('strong', null, groupName(group, i))));
  const chart = el('div', {className: 'ja-pair-chart'});
  const rows = state.shown.map((row, index) => {
    const [a, b] = row.tracks.map(track => track.fraction);
    const delta = a == null || b == null ? null : a - b;
    return {row, index, a, b, delta};
  });
  rows.sort((x, y) => Math.abs(y.delta) - Math.abs(x.delta));
  chart.append(el('div', {className: 'ja-pair-head'},
    el('span', null, (mt ? 'Interval · ' : 'Intron · ') + state.location.chrom),
    el('span', null, 'A'),
    el('span', {className: 'ja-pair-axis'}, ['0%', '50%', '100%'].map(t => el('span', null, t))),
    el('span', null, 'B'), el('span', null, 'Δ A − B')));
  for (const {row, index, a, b, delta} of rows) {
    const rates = row.tracks.map((track, i) => pct(track.runs, state.cohorts[i].eligible));
    const title = row.key + ' · ' + row.tracks.map((track, i) =>
      (i ? 'B ' : 'A ') + fmt(track.runs) + '/' + fmt(state.cohorts[i].eligible) + ' (' + rates[i] + ')').join(' · ');
    chart.append(el('button', {
      type: 'button', className: 'ja-pair-row', title, dataset: {column: index},
      onClick: () => selectColumn(index),
    },
    el('span', {className: 'ja-pair-label'}, el('small', null, index + 1), pos(row)),
    el('span', null, a == null ? '—' : rates[0]),
    el('span', {className: 'ja-pair-track', 'aria-hidden': 'true'},
      delta == null ? null : el('i', {style: {left: Math.min(a, b) * 100 + '%', width: Math.abs(delta) * 100 + '%'}}),
      a == null ? null : el('span', {className: 'ja-dot-a', style: {left: a * 100 + '%'}}),
      b == null ? null : el('span', {className: 'ja-dot-b', style: {left: b * 100 + '%'}})),
    el('span', null, b == null ? '—' : rates[1]),
    el('strong', {className: delta > 0 ? 'ja-favors-a' : delta < 0 ? 'ja-favors-b' : ''}, deltaLabel(row.tracks))));
  }
  return el('div', {className: 'ja-pair-plot'},
    el('h2', null, mt ? 'Detection by split-read interval' : 'Detection by junction'), legend, chart,
    el('p', {className: 'ja-muted'}, mt ? 'Select an interval to highlight its column below. Δ is a descriptive detection difference in percentage points.' : 'Select a junction to see splice-site usage and highlight its column below. Δ is in percentage points.'));
}

async function usagePlot(box, state, row, usage) {
  if (!['+', '-'].includes(row.strand)) {
    box.textContent = 'Splice-site usage requires a known strand.';
    return;
  }
  box.replaceChildren(el('span', {className: 'ja-loading-inline'}, 'Reading splice-site coverage…'));
  try {
    const data = await usage();
    if (!box.isConnected) return;
    const floor = data.usage[0].min_coverage;
    const measures = [['donor', 'Donor usage'], ['acceptor', 'Acceptor usage'], ['gene_share', 'Gene share']];
    box.replaceChildren(...measures.map(([key, label]) => {
      const values = data.usage.map(u => u[key]);
      const delta = deltaLabel(values.map(value => ({fraction: value.median})));
      return el('div', {className: 'ja-usage-pair'},
        el('div', null, el('strong', null, label), el('span', null, 'Δ ' + delta)),
        values.map(({median, covered}, i) => el('div', {className: 'ja-usage-rate'},
          el('b', null, i ? 'B' : 'A'),
          el('span', {className: 'ja-rate-bar'}, median == null ? null : el('i', {style: {width: median * 100 + '%'}})),
          el('strong', null, fmtFrac(median)),
          el('span', {title: 'Covered / eligible'}, fmt(covered) + ' / ' + fmt(state.cohorts[i].eligible)))));
    }), el('p', {className: 'ja-muted'}, 'Medians over covered records (covered / eligible). Each denominator needs ≥' + floor + ' reads. A dash means unavailable.'),
    data.usage[0].note ? el('p', {className: 'ja-muted'}, data.usage[0].note) : '');
  } catch (error) {
    if (error.name !== 'AbortError') box.textContent = 'Splice-site usage unavailable. ' + error.message;
  }
}

function profileOptions(state) {
  const options = {auto: 'Automatic'};
  for (const group of state.cohorts) {
    options[group.group_field] = fields[group.group_field];
    if (group.cohort === 'ccle') options.cell_line = fields.cell_line;
    if (Object.keys(group.filters).length) options.run = fields.run;
  }
  return options;
}

function rowDescription(row) {
  if (row.rail_id == null) return [row.label || 'Unlabelled', row.title, ...(row.sample_titles || [])].filter(Boolean).join(' · ');
  return [...new Set([row.label, row.sample_id, row.title, row.tissue || row.cell_line || row.study, 'Rail ' + row.rail_id].filter(Boolean))].join(' · ');
}

// A study link still opens the records. Its adjacent info button also works on touch screens.
function studyLabel(link, row, column, id, mt) {
  const tip = el('div', {className: 'ja-study-tip', id, popover: 'auto', role: 'tooltip'},
    el('strong', null, row.title || 'Study title unavailable'),
    el('div', null, row.label, ' · ', fmt(row.hits[column]), ' of ', fmt(row.eligible),
      ' eligible runs with detection at ', mt ? 'interval ' : 'junction ', column + 1),
    row.sample_titles?.length ? el('div', null, 'Example sample titles from eligible runs',
      el('ul', null, ...row.sample_titles.map(title => el('li', null, title)))) : null,
  );
  const info = el('button', {
    type: 'button', className: 'ja-study-info', 'aria-label': 'Study details for ' + row.label,
    'aria-describedby': id, onClick: show,
  }, 'ⓘ');
  link.setAttribute('aria-describedby', id);
  const anchor = el('span', {
    onMouseEnter: show, onMouseLeave: hide, onFocusIn: show,
    onFocusOut: e => { if (!anchor.contains(e.relatedTarget)) hide(); },
  }, link, info, tip);
  function hide() {
    if (tip.matches(':popover-open')) tip.hidePopover();
  }
  function show() {
    if (tip.matches(':popover-open')) return;
    tip.showPopover();
    const box = anchor.getBoundingClientRect();
    tip.style.left = Math.max(8, Math.min(box.left, innerWidth - tip.offsetWidth - 8)) + 'px';
    tip.style.top = (box.bottom + tip.offsetHeight + 8 < innerHeight
      ? box.bottom : Math.max(8, box.top - tip.offsetHeight)) + 'px';
  }
  return anchor;
}

function heatmap(state, column, selectColumn, {changeProfile, browseUrl, inspect}) {
  const mt = isMitochondrial(state);
  const {profiles, shown, query, cohorts} = state;
  const paired = cohorts.length === 2;
  const combined = profiles.flatMap((profile, i) => profile.rows.map(row => ({
    row, group: i, label: row.label || 'Unlabelled', description: rowDescription(row),
  })));
  // Use full-track totals, including eligible records outside a truncated profile.
  const summaries = paired && profiles.some(p => p.total > 1) ? cohorts.flatMap((group, i) => {
    if (!group.eligible) return [];
    return [{
      group: i, summary: true, label: 'All selected', description: groupName(group, i),
      row: {
        eligible: group.eligible,
        reads: shown.map(item => item.tracks[i].reads),
        hits: shown.map(item => item.tracks[i].runs),
      },
    }];
  }) : [];
  let reads = profiles.every(p => p.field === 'run' || p.field === 'cell_line');
  let order = 'selected';
  // One fixed scale across pages, both groups and all visible junctions.
  const peak = [...combined, ...summaries].reduce((max, {row}) => Math.max(max, ...row.reads.map(n => n / row.eligible)), 0);
  const metric = (row, j) => (reads ? row.reads[j] : row.hits[j]) / row.eligible;
  const strength = value => reads ? Math.log1p(value) / Math.log1p(peak || 1) : value;
  const measure = (row, j) => reads ? fmt(metric(row, j)) : pct(row.hits[j], row.eligible);
  const filter = el('input', {type: 'search', placeholder: 'Study, sample title, group…', onInput: () => drawRows()});
  const threshold = (min, placeholder, title, max) => el('input', {
    type: 'number', min, max, placeholder, title, step: max ? 'any' : 1, onInput: () => drawRows(),
  });
  const eligible = threshold(1, '1', 'Minimum eligible records in a row');
  const detected = threshold(0, '0', 'Minimum records meeting the read threshold in the selected column');
  const minimum = threshold(0, '0', 'Minimum percentage detected in the selected column', 100);
  const maximum = threshold(0, '100', 'Maximum percentage detected in the selected column', 100);
  const inputs = [filter, eligible, detected, minimum, maximum];
  const reset = el('button', {type: 'button', className: 'ja-link', onClick: () => {
    for (const input of inputs) input.value = '';
    drawRows();
  }}, 'Reset rows');
  const summary = el('div', {className: 'ja-heat-summary', role: 'status'});
  const scale = el('div', {className: 'ja-heat-scale'});
  const caption = el('div', {className: 'ja-heat-caption'});
  const structure = mt ? null : structurePreview(state.models, 'ja-compare');
  const chooseColumn = el('select', {
    'aria-label': 'Heatmap column', onChange: e => selectColumn(Number(e.target.value)),
  }, ...shown.map((r, i) => el('option', {value: i, selected: i === column}, 'Column ' + (i + 1) + ' · ' + pos(r))));
  const evidence = el('button', {type: 'button', className: 'ja-link', onClick: inspect},
    mt ? 'Split-read evidence →' : 'Junction evidence →');
  const annotation = el('span');
  caption.append(chooseColumn, annotation, evidence);
  function updateColumn() {
    const junction = shown[column];
    chooseColumn.value = column;
    structure?.show(junction, 'Junction ' + (column + 1));
    annotation.replaceChildren(refBadge(junction.reference, mt));
  }
  const readout = el('div', {className: 'ja-heat-readout', role: 'status'});
  const pager = el('div');
  const frame = el('div', {className: 'ja-heat-scroll'});
  frame.addEventListener('scroll', () => frame.querySelector('.ja-study-tip:popover-open')?.hidePopover());
  const body = el('tbody');
  const header = el('tr');
  const head = el('thead', null, header);
  frame.append(el('table', {className: 'ja-heat-table', 'aria-label': mt ? 'Split-read support by group' : 'Junction support by group'},
    head, body));

  function drawRows(page = 1) {
    const term = filter.value.trim().toLowerCase();
    const low = Number(minimum.value);
    const high = maximum.value === '' ? 100 : Number(maximum.value);
    const valid = inputs.every(input => input.validity.valid) && low <= high;
    reset.hidden = inputs.every(input => !input.value && input.validity.valid);
    const rows = valid ? combined.filter(({row, description}) => {
      const hits = row.hits[column];
      return row.eligible >= Number(eligible.value) && hits >= Number(detected.value)
        && 100 * hits >= low * row.eligible && 100 * hits <= high * row.eligible
        && description.toLowerCase().includes(term);
    }) : [];
    const positive = rows.filter(({row}) => row.hits[column] > 0).length;
    summary.textContent = valid
      ? fmt(rows.length) + ' of ' + fmt(combined.length) + ' loaded rows match · ' +
        fmt(positive) + ' with detection at column ' + (column + 1) +
        (summaries.length ? ' · All selected totals include filtered-out rows.' : '')
      : 'Check the row filters. Use whole counts and a detection range from 0 to 100%.';
    rows.sort((a, b) => {
      if (a.group !== b.group) return a.group - b.group;
      if (order === 'name') return a.label.localeCompare(b.label);
      if (order === 'size') return b.row.eligible - a.row.eligible;
      return metric(b.row, column) - metric(a.row, column) || b.row.eligible - a.row.eligible;
    });
    const visible = rows.slice((page - 1) * pageSize, page * pageSize);
    const label = reads ? 'Qualifying reads / eligible record' : 'Detection';
    scale.replaceChildren('0', el('span'), reads ? fmt(peak) + ' · log scale' : '100%');
    readout.textContent = !rows.length ? 'No matching rows.'
      : mt ? 'Select a column to filter by that interval.'
      : 'Select a numbered junction to update the diagram and filters. Point to a cell for counts.';
    const focused = header.contains(document.activeElement) ? document.activeElement.dataset.column : null;
    header.replaceChildren(el('th', {scope: 'col'}, 'Group · eligible'),
      ...shown.map((item, j) => el('th', {scope: 'col'},
        el('button', {
          type: 'button', dataset: {column: j}, title: item.key,
          'aria-label': 'Select junction ' + item.key, 'aria-pressed': String(j === column),
          onClick: () => selectColumn(j),
        }, j + 1))),
      el('th', {scope: 'col'}, label + ' · ' + (column + 1)));
    function renderRow({row, label, description, group, summary}, index) {
      const context = row.tissue || row.cell_line || row.study;
      const field = profiles[group].field;
      const project = !summary && field !== 'run' && row.label;
      const study = project && field === 'study';
      const text = project ? el('a', {href: browseUrl(cohorts[group].cohort, field, project), title: study ? null : 'Browse records for ' + project}, label) : label;
      const name = el('th', {scope: 'row', title: study ? null : description},
        paired ? el('b', null, group ? 'B' : 'A') : null,
        study ? studyLabel(text, row, column, 'ja-study-' + index, mt) : el('span', null, text, context && context !== label ? el('small', null, context) : null),
        el('small', null, fmt(row.eligible)));
      const cells = shown.map((item, j) => {
        const level = strength(metric(row, j));
        const title = [label, item.key, fmt(row.hits[j]) + ' / ' + fmt(row.eligible) + ' detected',
          fmt(row.reads[j]) + ' qualifying reads', description === label ? '' : description].filter(Boolean).join(' · ');
        return el('td', {
          className: 'ja-heat-cell', title, dataset: {column: j, selected: j === column},
          style: {'--level': level ? (12 + 88 * level) + '%' : '0%'},
          onMouseEnter: () => { readout.textContent = title; },
          onClick: () => {
            if (column !== j) selectColumn(j);
            readout.textContent = title;
          },
        }, el('span', null, measure(row, j)));
      });
      const bar = el('td', null, el('div', {className: 'ja-heat-rate'},
        el('span', {className: 'ja-rate-bar'}, el('i', {style: {width: strength(metric(row, column)) * 100 + '%'}})),
        el('strong', null, measure(row, column))));
      return el('tr', {dataset: {group}}, name, cells, bar);
    }
    head.replaceChildren(header, ...summaries.map(renderRow));
    if (focused != null) header.querySelector('[data-column="' + focused + '"]').focus({preventScroll: true});
    body.replaceChildren(...visible.map(renderRow));
    frame.scrollTop = 0;
    renderPager(pager, rows.length, page, pageSize, n => {
      drawRows(n);
      frame.scrollIntoView({block: 'nearest'});
    });
  }

  const controls = el('div', {className: 'ja-heat-controls'},
    selector('Group by', profileOptions(state), query.profile || 'auto', changeProfile),
    selector('Color by', {detection: 'Detection (%)', reads: 'Reads / eligible record'}, reads ? 'reads' : 'detection', value => {
      reads = value === 'reads';
      drawRows();
    }),
    selector('Order within groups', {selected: 'Selected junction', size: 'Eligible records', name: 'Name'}, order, value => {
      order = value;
      drawRows();
    }),
    el('label', null, 'Search rows', filter),
    el('label', null, 'Eligible ≥', eligible),
    el('label', null, 'Detected ≥', detected),
    el('label', null, 'Detection % ≥', minimum),
    el('label', null, 'Detection % ≤', maximum), reset);
  const scope = profiles.map((profile, i) => {
    const prefix = paired ? (i ? 'B · ' : 'A · ') : '';
    if (profile.error) return prefix + profile.error;
    const count = profile.rows.length;
    let label = profile.total === 1 ? singularFields[profile.field] : fields[profile.field].toLowerCase();
    if (profile.field === 'run') {
      const unit = cohorts[i].cohort === 'gtex' ? 'record' : 'run';
      label = profile.total === 1 ? unit : unit + 's';
    }
    return prefix + (count < profile.total
      ? fmt(count) + ' of ' + fmt(profile.total) + ' ' + label + (mt ? ' with the most support across these intervals' : ' with the most support across these junctions')
      : fmt(count) + ' ' + label);
  });
  const panel = el('section', {className: 'ja-card-surface ja-heatmap'},
    el('h2', null, mt ? 'Split-read heatmap' : 'Junction heatmap'),
    el('p', {className: 'ja-muted'}, scope.join('  /  ') + ' · ' + fmt(shown.length) +
      (mt ? (shown.length === 1 ? ' interval shown · ' : ' intervals shown · ') : (shown.length === 1 ? ' junction shown · ' : ' junctions shown · ')) + fmt(state.total) +
      ' matching · Reads below ' + fmt(query.min_reads) + ' per record count as zero.'),
    el('div', {className: 'ja-heat-key'}, caption, scale),
    structure?.panel, controls, summary, readout, frame, pager);
  updateColumn();
  drawRows();
  return {panel, highlight(index) {
    column = index;
    updateColumn();
    drawRows();
  }};
}

export function comparisonView(panel, state, active, actions) {
  const mt = isMitochondrial(state);
  panel.replaceChildren();
  if (!state.shown.length) {
    panel.append(el('div', {className: 'ja-empty-card'}, mt ? 'No split-read intervals to compare. Lower the read or run threshold, or change the selected groups.' : 'No junctions to compare. Lower the read or run threshold, or change the selected groups.'));
    return;
  }
  const index = Math.max(0, state.shown.findIndex(row => row.key === active?.key));
  const paired = state.cohorts.length === 2;
  const focus = el('div', {className: 'ja-compare-focus'});
  const heat = heatmap(state, index, selectColumn, actions);
  const chart = paired ? pairedPlot(state, selectColumn) : null;
  const intro = el('section', {className: 'ja-card-surface ja-compare-summary'}, chart, focus);
  if (paired) panel.append(intro);
  panel.append(heat.panel);
  function selectColumn(j) {
    actions.choose(state.shown[j]);
    heat.highlight(j);
    highlight(j);
  }
  function highlight(j) {
    if (!paired) return;
    const row = state.shown[j];
    chart.querySelectorAll('.ja-pair-row').forEach(button => {
      button.setAttribute('aria-pressed', String(Number(button.dataset.column) === j));
    });
    if (mt) {
      focus.replaceChildren(el('h2', null, 'Selected split-read interval'), el('code', null, row.key),
        el('button', {type: 'button', className: 'ja-btn-soft', onClick: actions.inspect}, 'Split-read evidence →'));
      return;
    }
    const bars = el('div', {className: 'ja-compare-usage'});
    focus.replaceChildren(el('div', {className: 'ja-compare-title'},
      el('h2', null, 'Splice-site usage'),
      el('button', {type: 'button', className: 'ja-btn-soft', onClick: actions.inspect}, 'Junction evidence →')),
      el('code', null, row.key), bars);
    usagePlot(bars, state, row, actions.usage);
  }
  highlight(index);
}
