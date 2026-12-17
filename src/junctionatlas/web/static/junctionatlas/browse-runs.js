import {el, fmt, renderFailure, renderPager, srcLink} from './dom.js';

const $ = id => document.getElementById('ja-' + id);
const GROUPS = ['a', 'b'];
const LIMIT = 150;
const PAGE_SIZE = 25;
const DEFAULT_SORT = '-junction_count';
const ID_PARAM = {a: 'rail_ids', b: 'rail_ids2'};
const groupLetter = key => key.toUpperCase();

function projectKey({assembly, cohort, field, label}) {
  return JSON.stringify([assembly, cohort, field, label]);
}

function railId(value) {
  const id = String(value ?? '').trim();
  return /^\d+$/.test(id) ? id.replace(/^0+(?=\d)/, '') : null;
}

function runAccession(row) {
  return row?.run && row.run !== 'NA' ? row.run : null;
}

function runLabel(row, id) {
  return runAccession(row) || row?.sample_id || 'Rail ' + id;
}

function pluralRuns(count, isGtex) {
  return isGtex ? (count === 1 ? 'record' : 'records') : (count === 1 ? 'run' : 'runs');
}

function wordList(...items) {
  return [...new Set(items.filter(Boolean))].join(' · ');
}

function runDetails(row) {
  const info = row.cell_line_info;
  const context = wordList(info?.disease, info?.site, info?.stage);
  const demographics = wordList(row.sex || info?.sex, (row.age || info?.age) && 'age ' + (row.age || info?.age));
  return el('td', {className: 'ja-run-description', role: 'cell'},
    row.title ? el('strong', null, row.title) : null,
    context ? el('div', {className: 'ja-muted'}, context) : null,
    demographics ? el('small', {className: 'ja-run-demographics'}, demographics) : null,
    row.attributes ? el('details', {className: 'ja-run-attributes'},
      el('summary', {'aria-label': 'Sample metadata'},
        el('span', {className: 'ja-run-attributes-preview'}, row.attributes),
        el('span', {className: 'ja-run-attributes-label'}, 'Sample metadata'),
      ),
      el('div', null, row.attributes),
    ) : null,
    !row.title && !context && !demographics && !row.attributes ? el('span', {className: 'ja-muted'}, '—') : null,
  );
}

export class ProjectRuns {
  constructor({request, abort, onChange, projectHref, atlasHref, targetGene, onClose}) {
    this.request = request;
    this.abort = abort;
    this.onChange = onChange;
    this.projectHref = projectHref;
    this.atlasHref = atlasHref;
    this.targetGene = targetGene;
    this.drafts = new Map();
    this.current = null;
    this.panel = $('browse-samples');
    this.search = $('run-search');
    this.sort = $('run-sort');
    this.status = $('run-status');
    this.launch = $('run-launch');
    this.swap = $('run-swap');
    this.tally = $('run-tally');
    $('run-review').addEventListener('click', () => this.reveal(true));
    if (this.swap) this.swap.addEventListener('click', () => this.swapGroups());
    this.table = $('run-rows');
    this.pager = $('run-pages');
    this.summary = $('run-summary');
    this.all = $('project-all');
    this.pageButtons = Object.fromEntries(GROUPS.map(key => [key, $('run-page-' + key)]));
    this.groupViews = Object.fromEntries(GROUPS.map(key => [key, this.makeGroup(key)]));
    $('run-groups').append(...GROUPS.map(key => this.groupViews[key].box));

    $('project-close').addEventListener('click', onClose);
    this.search.addEventListener('input', () => {
      clearTimeout(this.searchTimer);
      // A page action must never apply to the previous filter while typing.
      this.abort('project-samples');
      this.load = null;
      this.rows = [];
      this.table.replaceChildren();
      this.pager.replaceChildren();
      this.summary.textContent = 'Filtering…';
      this.updateRowButtons();
      this.searchTimer = setTimeout(() => this.loadPage(1), 230);
    });
    this.search.addEventListener('keydown', event => {
      if (event.key === 'Enter') {
        event.preventDefault();
        this.loadPage(1);
      }
    });
    this.sort.addEventListener('change', () => this.loadPage(1));
    for (const key of GROUPS) {
      this.pageButtons[key].addEventListener('click', () => this.addPage(key));
    }
  }

  makeGroup(key) {
    const letter = groupLetter(key);
    const name = el('input', {
      type: 'text', maxLength: 40, placeholder: 'Group ' + letter,
      'aria-label': 'Group ' + letter + ' name (optional)',
      onInput: event => {
        if (!this.current) return;
        this.current.groups[key].name = event.target.value;
        this.updateLinks();
        this.onChange();
      },
    });
    const count = el('strong', {className: 'ja-run-group-count'});
    const summary = el('summary', null, 'Review selected');
    const list = el('ul', {className: 'ja-run-review-list'});
    const empty = el('p', null, 'Assign runs below to see them here.');
    const details = el('details', {className: 'ja-run-review'}, summary, empty, list);
    const clear = el('button', {
      type: 'button', className: 'ja-btn-ghost',
      'aria-label': 'Clear group ' + letter,
      onClick: () => {
        this.current.groups[key].selected.clear();
        this.selectionChanged('Group ' + letter + ' cleared.');
        summary.focus();
      },
    }, 'Clear');
    const open = el('a', {className: 'ja-btn-ghost', hidden: true}, 'Open ' + letter + ' only');
    const heading = 'ja-run-group-heading-' + key;
    const box = el('section', {className: 'ja-run-group', dataset: {runGroup: key}, 'aria-labelledby': heading},
      el('div', {className: 'ja-run-group-head'},
        el('h4', {id: heading}, 'Group ' + letter),
        count,
      ),
      el('label', {className: 'ja-run-group-name'}, 'Name (optional)', name),
      el('div', {className: 'ja-run-group-actions'}, details, clear, open),
    );
    return {box, name, count, summary, list, empty, clear, open, details};
  }

  selectionCount(project = this.current) {
    const draft = project && this.drafts.get(projectKey(project));
    return draft ? GROUPS.reduce((n, key) => n + draft.groups[key].selected.size, 0) : 0;
  }

  isCurrent(project) {
    return this.current && projectKey(this.current) === projectKey(project);
  }

  open(project, {params = null, focus = false} = {}) {
    if (!params && this.isCurrent(project)) {
      this.reveal(focus);
      return;
    }
    this.close();
    const key = projectKey(project);
    const prior = this.drafts.get(key);
    let draft = prior;
    let invalid = false;
    if (params || !draft) {
      draft = {text: '', sort: DEFAULT_SORT, page: 1, groups: {}};
      for (const group of GROUPS) {
        const raw = params?.get(ID_PARAM[group]);
        const ids = raw ? raw.split(',').map(railId) : [];
        const used = draft.groups.a?.selected;
        const valid = [...new Set(ids)].filter(id => id !== null && !used?.has(id));
        if (ids.length !== valid.length || valid.length > LIMIT) invalid = true;
        draft.groups[group] = {
          name: (params?.get('name_' + group) || '').slice(0, 40),
          selected: new Map(valid.slice(0, LIMIT).map(id => [
            id,
            prior?.groups[group].selected.get(id) || prior?.groups[group === 'a' ? 'b' : 'a'].selected.get(id) || null,
          ])),
        };
      }
      draft.text = (params?.get('run_text') || '').slice(0, 160);
      const sort = params?.get('run_sort');
      if ([...this.sort.options].some(option => option.value === sort)) draft.sort = sort;
      const page = Number(params?.get('run_page'));
      if (Number.isInteger(page) && page > 0 && page <= 100000) draft.page = page;
      this.drafts.set(key, draft);
    }
    Object.assign(draft, {...project, title: project.title || prior?.title});
    this.current = draft;
    this.search.value = draft.text;
    this.sort.value = draft.sort;
    for (const group of GROUPS) {
      this.groupViews[group].name.value = draft.groups[group].name;
      this.groupViews[group].details.open = false;
    }
    this.setProjectHead();
    this.panel.hidden = false;
    this.renderGroups();
    const note = invalid ? 'The link contained repeated or invalid IDs, or more than 150 runs in a group. Review the restored groups.' : '';
    this.setStatus(note);
    this.validateSaved(note);
    this.loadPage(draft.page, {sync: false});
    this.reveal(focus || !!params?.get('project'));
  }

  reveal(focus) {
    if (!focus) return;
    $('project-heading').focus({preventScroll: true});
    this.panel.scrollIntoView({block: 'start'});
  }

  close() {
    clearTimeout(this.searchTimer);
    this.validation = null;
    this.abort('project-samples');
    for (const key of GROUPS) this.abort('review-' + key);
    this.current = null;
    this.rows = [];
    this.panel.hidden = true;
  }

  setProjectHead() {
    const project = this.current;
    $('project-collection').textContent = project.collection;
    $('project-heading').textContent = project.label;
    const title = $('project-title');
    title.textContent = project.title || '';
    title.hidden = !project.title;
    const isGtex = project.cohort === 'gtex';
    $('run-search').parentElement.firstChild.textContent = isGtex ? 'Filter records ' : 'Filter runs ';
    $('run-sort').parentElement.firstChild.textContent = isGtex ? 'Sort records ' : 'Sort runs ';
    const pageLabel = $('run-page-label');
    if (pageLabel) pageLabel.textContent = isGtex ? 'Add unassigned records on this page' : 'Add unassigned runs on this page';
  }

  incorporateProject(project) {
    if (!this.isCurrent(project)) return;
    this.current.title = project.title;
    this.setProjectHead();
  }

  writeParams(params) {
    const project = this.current;
    if (!project) return;
    params.set('project', project.label);
    if (project.text) params.set('run_text', project.text);
    if (project.sort !== DEFAULT_SORT) params.set('run_sort', project.sort);
    if (project.page > 1) params.set('run_page', project.page);
    for (const key of GROUPS) {
      const {selected, name} = project.groups[key];
      if (selected.size) params.set(ID_PARAM[key], [...selected.keys()].join(','));
      if (name.trim()) params.set('name_' + key, name.trim());
    }
  }

  groupHref(keys) {
    const {cohort, field, label, groups} = this.current;
    const params = {cohort, compare: '', [field]: label, rank: 'prevalent', tab: 'overview'};
    keys.forEach((key, index) => {
      const {selected, name} = groups[key];
      params[index ? 'rail_ids2' : 'rail_ids'] = [...selected.keys()].join(',');
      params[index ? 'name_b' : 'name_a'] = name.trim() || 'Group ' + groupLetter(key);
    });
    if (keys.length === 2) Object.assign(params, {compare: cohort, [field + '2']: label, rank: 'either'});
    else if (keys[0] === 'b') params.origin = 'b';
    return this.atlasHref(params);
  }

  updateLinks() {
    if (!this.current) return;
    const gene = this.targetGene();
    this.all.href = this.projectHref(this.current);
    this.all.textContent = (this.current.cohort === 'gtex' ? 'Open all records for ' : 'Open all runs for ') + gene;
    const keys = GROUPS.filter(key => this.current.groups[key].selected.size);
    const verified = key => ![...this.current.groups[key].selected.values()].includes(null);
    if (this.swap) this.swap.hidden = !keys.length;
    this.launch.hidden = !keys.length || !keys.every(verified);
    if (!this.launch.hidden) {
      this.launch.href = this.groupHref(keys);
      this.launch.textContent = keys.length === 2 ? 'Compare A & B for ' + gene + ' →' : 'Open group ' + groupLetter(keys[0]) + ' for ' + gene + ' →';
    }
    for (const key of GROUPS) {
      const link = this.groupViews[key].open;
      link.hidden = keys.length !== 2 || !verified(key);
      if (!link.hidden) link.href = this.groupHref([key]);
    }
  }

  setStatus(message = '', retry = false) {
    const text = el('span', null, message);
    this.status.replaceChildren(text);
    if (retry) {
      this.status.append(el('button', {
        type: 'button', className: 'ja-btn-ghost',
        onClick: () => {
          this.validateSaved();
          this.status.tabIndex = -1;
          this.status.focus({preventScroll: true});
        },
      }, 'Check saved runs'));
    }
  }

  async validateSaved(note = '') {
    const project = this.current;
    this.validation = null;
    const pending = GROUPS.map(key => [key, [...project.groups[key].selected].filter(([, row]) => !row).map(([id]) => id)]);
    if (!pending.some(([, ids]) => ids.length)) return;
    const validation = Symbol('validation');
    this.validation = validation;
    this.setStatus(wordList(note, 'Checking saved run IDs…'));
    const outcomes = await Promise.all(pending.map(async ([key, ids]) => {
      this.abort('review-' + key);
      if (!ids.length) return null;
      try {
        const rows = [];
        for (let offset = 0; offset < ids.length; offset += 100) {
          const {rows: batch} = await this.request('project-samples', {
            cohort: project.cohort, field: project.field, value: project.label,
            rail_ids: ids.join(','), page: offset / 100 + 1, size: 100,
          }, 'review-' + key);
          if (this.current !== project || this.validation !== validation) return null;
          rows.push(...batch);
        }
        const group = project.groups[key].selected;
        for (const row of rows) {
          const id = railId(row.rail_id);
          if (group.has(id)) group.set(id, row);
        }
        if (ids.every(id => !group.has(id) || group.get(id))) return null;
        return 'Group ' + groupLetter(key) + ' returned incomplete metadata.';
      } catch (error) {
        return 'Group ' + groupLetter(key) + ' — ' + error.message;
      }
    }));
    if (this.current !== project || this.validation !== validation) return;
    const failed = outcomes.some(Boolean);
    outcomes.forEach((problem, index) => {
      if (problem) this.groupViews[GROUPS[index]].details.open = true;
    });
    const failure = 'Some saved IDs could not be verified. Remove unavailable records or check them again.';
    this.setStatus(failed ? wordList(note, failure, ...outcomes) : wordList(note, 'Saved run groups restored.'), failed);
    this.renderGroups();
  }

  renderGroups() {
    const {a, b} = this.current.groups;
    const ids = (group, key) => new Set([...group.selected.values()].map(row => row?.[key]).filter(Boolean));
    const warnings = [];
    for (const [key, unit] of [['sample_id', 'sample'], ['donor', 'donor']]) {
      const first = ids(a, key);
      const shared = [...ids(b, key)].filter(id => first.has(id));
      if (shared.length) warnings.push(`${shared.length} ${unit} ID${shared.length === 1 ? '' : 's'} in both groups`);
    }
    $('run-warning').hidden = !warnings.length;
    $('run-warning').textContent = warnings.length ? warnings.join(' · ') + '. Check whether these records are paired or repeated measurements.' : '';
    this.tally.hidden = false;
    $('run-totals').textContent = `A · ${a.selected.size}   B · ${b.selected.size}`;
    $('run-review').textContent = warnings.length ? 'Review overlap ↑' : 'Review groups ↑';
    for (const key of GROUPS) {
      const {selected} = this.current.groups[key];
      const {count, list, empty, summary, clear} = this.groupViews[key];
      const letter = groupLetter(key);
      const size = selected.size;
      const runWord = pluralRuns(size, this.current.cohort === 'gtex');
      count.textContent = fmt(size) + ' ' + runWord;
      summary.textContent = 'Review ' + fmt(size) + ' selected';
      summary.setAttribute('aria-label', 'Review ' + fmt(size) + ' selected in group ' + letter);
      clear.disabled = !size;
      empty.hidden = Boolean(size);
      list.hidden = !size;
      const focused = list.contains(document.activeElement) ? document.activeElement.dataset.railId : null;
      list.replaceChildren(...[...selected].map(([id, row]) => {
        const accession = runLabel(row, id);
        const subtitle = row
          ? wordList(row.sample_id !== accession && row.sample_id, row.title, 'rail ' + id)
          : 'Saved rail ID';
        return el('li', null,
          el('div', null, el('strong', null, accession), el('small', null, subtitle)),
          el('button', {
            type: 'button', className: 'ja-btn-ghost', dataset: {railId: id},
            'aria-label': 'Remove ' + accession + ' (rail ' + id + ') from group ' + letter,
            onClick: () => {
              selected.delete(id);
              this.selectionChanged('Removed ' + accession + ' from group ' + letter + '.');
            },
          }, 'Remove'),
        );
      }));
      if (focused) {
        const next = [...list.querySelectorAll('button')].find(button => button.dataset.railId === focused);
        (next || summary).focus();
      }
    }
    this.updateLinks();
    this.updateRowButtons();
  }

  swapGroups() {
    if (!this.current) return;
    const {a, b} = this.current.groups;
    this.current.groups.a = b;
    this.current.groups.b = a;
    for (const key of GROUPS) {
      this.groupViews[key].name.value = this.current.groups[key].name;
    }
    this.selectionChanged('Swapped groups A and B.');
  }

  selectionChanged(note) {
    this.setStatus(note);
    this.renderGroups();
    this.onChange();
    this.validateSaved(note);
  }

  assignRow(key, id, row) {
    const {groups} = this.current;
    const selected = groups[key].selected;
    const otherKey = key === 'a' ? 'b' : 'a';
    const other = groups[otherKey].selected;
    const letter = groupLetter(key);
    const label = runLabel(row, id);
    if (selected.delete(id)) {
      this.selectionChanged('Removed ' + label + ' from group ' + letter + '.');
      return;
    }
    if (selected.size === LIMIT) {
      this.setStatus('Group ' + letter + ' is full. Remove a run before adding another.');
      return;
    }
    selected.set(id, row);
    const moved = other.delete(id);
    const action = moved ? 'Moved ' + label + ' from group ' + groupLetter(otherKey) : 'Added ' + label;
    this.selectionChanged(action + ' to group ' + letter + '.');
  }

  addPage(key) {
    const {groups, cohort} = this.current;
    const selected = groups[key].selected;
    const rows = this.rows.filter(([id]) => GROUPS.every(group => !groups[group].selected.has(id)));
    const letter = groupLetter(key);
    if (selected.size + rows.length > LIMIT) {
      const room = LIMIT - selected.size;
      this.setStatus('Group ' + letter + ' has room for ' + fmt(room) + ' more. Add individual runs or remove some from the group first.');
      return;
    }
    for (const [id, row] of rows) selected.set(id, row);
    this.selectionChanged('Added ' + fmt(rows.length) + ' ' + pluralRuns(rows.length, cohort === 'gtex') + ' to group ' + letter + '.');
    if (this.pageButtons[key].disabled) {
      this.summary.tabIndex = -1;
      this.summary.focus({preventScroll: true});
    }
  }

  updateRowButtons() {
    const {groups} = this.current;
    for (const row of this.table.querySelectorAll('tbody tr[data-rail-id]')) {
      const id = row.dataset.railId;
      const owner = GROUPS.find(key => groups[key].selected.has(id));
      if (owner) row.dataset.assigned = owner;
      else delete row.dataset.assigned;
    }
    for (const button of this.table.querySelectorAll('[data-assign-id]')) {
      const {assignId, runGroup} = button.dataset;
      button.setAttribute('aria-pressed', String(groups[runGroup].selected.has(assignId)));
    }
    const available = this.rows.some(([id]) => GROUPS.every(key => !groups[key].selected.has(id)));
    for (const key of GROUPS) this.pageButtons[key].disabled = !available;
  }

  async loadPage(page, {sync = true, focus = false} = {}) {
    clearTimeout(this.searchTimer);
    const project = this.current;
    if (!project) return;
    const isGtex = project.cohort === 'gtex';
    project.page = page;
    project.text = this.search.value.trim();
    project.sort = this.sort.value;
    if (sync) this.onChange();
    const load = Symbol('load');
    this.load = load;
    this.rows = [];
    this.table.replaceChildren();
    this.pager.replaceChildren();
    this.updateRowButtons();
    this.summary.textContent = isGtex ? 'Loading records…' : 'Loading runs…';
    try {
      const data = await this.request('project-samples', {
        cohort: project.cohort, field: project.field, value: project.label,
        page, size: PAGE_SIZE, text: project.text, sort: project.sort,
      });
      if (this.current !== project || this.load !== load) return;
      if (!data.rows.length && page > 1) {
        this.loadPage(Math.max(1, Math.ceil(data.total / PAGE_SIZE)), {focus});
        return;
      }
      const from = (data.page - 1) * data.size + 1;
      const range = data.total ? 'Showing ' + fmt(from) + '–' + fmt(from + data.rows.length - 1) + ' of ' : '';
      const unit = pluralRuns(data.total, isGtex);
      this.summary.textContent = range + fmt(data.total) + ' ' + unit
        + (project.text ? ' matching “' + project.text + '”' : ' in ' + project.label)
        + (data.sample_index === false ? ' · Extended sample metadata unavailable' : '');
      if (data.rows.length) this.renderTable(data.rows, isGtex);
      else this.table.append(el('div', {className: 'ja-empty-card'}, project.text ? 'Try a broader search.' : 'No eligible ' + unit + ' found.'));
      renderPager(this.pager, data.total, data.page, data.size, next => this.loadPage(next, {focus: true}));
      this.pager.querySelector('nav, [role="navigation"]')?.setAttribute('aria-label', 'Run pages');
      this.renderGroups();
      if (focus) {
        this.summary.tabIndex = -1;
        this.summary.focus();
      }
    } catch (error) {
      if (this.current !== project || this.load !== load || error.name === 'AbortError') return;
      this.summary.textContent = '';
      renderFailure(this.table, error);
    }
  }

  renderTable(rows, isGtex) {
    const {cohort} = this.current;
    const type = isGtex ? 'Tissue' : cohort === 'ccle' ? 'Cell line / cancer type' : 'Study / cell line';
    const headings = [isGtex ? 'Record / sample' : 'Run / sample', 'Sample details', type, 'Total junctions', 'Assign group'];
    const head = el('thead', {role: 'rowgroup'},
      el('tr', {role: 'row'}, ...headings.map(text => el('th', {scope: 'col', role: 'columnheader'}, text))),
    );
    this.rows = rows.flatMap(row => {
      const id = railId(row.rail_id);
      return id === null ? [] : [[id, row]];
    });
    const body = el('tbody', {role: 'rowgroup'}, ...rows.map(row => this.renderRow(row, isGtex)));
    this.table.replaceChildren(el('table', {className: 'ja-table ja-project-run-table', role: 'table', 'aria-label': 'Eligible runs'}, head, body));
  }

  renderRow(row, isGtex) {
    const {cohort} = this.current;
    const id = railId(row.rail_id);
    const label = runLabel(row, id);
    const identifier = runAccession(row) ? srcLink(runAccession(row)) : el('strong', {className: 'ja-mono'}, label);
    const ids = wordList(row.sample_id !== label && row.sample_id, row.donor !== label && row.donor, 'rail ' + id);
    const context = isGtex
      ? row.tissue
      : cohort === 'ccle'
        ? wordList(row.cell_line, row.cancer_type)
        : wordList(row.study, row.cell_line);
    return el('tr', {role: 'row', dataset: id !== null ? {railId: id} : undefined},
      el('td', {className: 'ja-run-identifier', role: 'cell'},
        identifier, el('small', null, ids),
      ),
      runDetails(row),
      el('td', {className: 'ja-run-context', role: 'cell'}, context || '—'),
      el('td', {className: 'ja-run-total', role: 'cell'}, fmt(row.junction_count)),
      el('td', {className: 'ja-run-assignment', role: 'cell'},
        el('div', {className: 'ja-run-assign-buttons'},
          ...GROUPS.map(key => el('button', {
            type: 'button', className: 'ja-btn-ghost ja-assign', dataset: {assignId: id, runGroup: key},
            disabled: id === null, 'aria-pressed': 'false',
            'aria-label': 'Group ' + groupLetter(key) + ' for ' + label + ' (rail ' + id + ')',
            onClick: () => this.assignRow(key, id, row),
          }, groupLetter(key))),
        ),
      ),
    );
  }
}
