import {el, fmt, renderFailure, renderPager, srcLink} from './dom.js';

const $ = id => document.getElementById('ja-' + id);
const GROUPS = ['a', 'b'];
const LIMIT = 150;
const SCOPE_LENGTH = 512;
const PAGE_SIZE = 25;
const DEFAULT_SORT = '-junction_count';
const ID_PARAM = {a: 'rail_ids', b: 'rail_ids2'};
const groupLetter = key => key.toUpperCase();

function collectionKey({assembly, cohort, field}) {
  return JSON.stringify([assembly, cohort, field]);
}

function newGroups() {
  return Object.fromEntries(GROUPS.map(key => [key, {name: '', scopes: [], selected: new Map()}]));
}

function scopeParam(field, key) {
  return field + (key === 'b' ? '2' : '');
}

function groupScopes({scopes, selected}) {
  const sources = [...selected.values()];
  const labels = sources.flatMap(entry => entry ? [entry.project] : scopes);
  return [...new Set(labels)];
}

function railId(value) {
  const id = String(value ?? '').trim();
  return /^[0-9]{1,10}$/.test(id) && Number(id) <= 4294967295 ? String(Number(id)) : null;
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
    row.group_labels ? el('div', {className: 'ja-run-labels'}, row.group_labels) : null,
    context ? el('div', {className: 'ja-muted'}, context) : null,
    demographics ? el('small', {className: 'ja-run-demographics'}, demographics) : null,
    row.attributes ? el('details', {className: 'ja-run-attributes'},
      el('summary', {'aria-label': 'Sample metadata'},
        el('span', {className: 'ja-run-attributes-preview'}, row.attributes),
        el('span', {className: 'ja-run-attributes-label'}, 'Sample metadata'),
      ),
      el('div', null, row.attributes),
    ) : null,
    !row.title && !context && !demographics && !row.attributes && !row.group_labels ? el('span', {className: 'ja-muted'}, '—') : null,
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
    this.projectViews = new Map();
    this.workspace = $('run-workspace');
    this.current = null;
    this.panel = $('browse-samples');
    this.search = $('run-search');
    this.sort = $('run-sort');
    this.status = $('run-status');
    this.launch = $('run-launch');
    this.swap = $('run-swap');
    this.tally = $('run-tally');
    $('run-review').addEventListener('click', () => this.revealGroups());
    if (this.swap) this.swap.addEventListener('click', () => this.swapGroups());
    this.table = $('run-rows');
    this.pager = $('run-pages');
    this.summary = $('run-summary');
    this.design = $('study-design');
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
        this.groups[key].name = event.target.value;
        this.updateLinks();
        this.onChange();
      },
    });
    const count = el('strong', {className: 'ja-run-group-count'});
    const summary = el('summary', null, 'Review selected');
    const list = el('ul', {className: 'ja-run-review-list'});
    const empty = el('p', null, 'Inspect a project and assign runs to see them here.');
    const details = el('details', {className: 'ja-run-review'}, summary, empty, list);
    const clear = el('button', {
      type: 'button', className: 'ja-btn-ghost',
      'aria-label': 'Clear group ' + letter,
      onClick: () => {
        this.groups[key].selected.clear();
        this.selectionChanged('Group ' + letter + ' cleared.');
        summary.focus();
      },
    }, 'Clear');
    const open = el('a', {className: 'ja-btn-ghost', hidden: true}, 'Open ' + letter + ' only');
    const heading = 'ja-run-group-heading-' + key;
    const box = el('section', {className: 'ja-run-group', dataset: {runGroup: key}, 'aria-labelledby': heading},
      el('div', {className: 'ja-run-group-head'},
        el('h3', {id: heading}, 'Group ' + letter),
        count,
      ),
      el('label', {className: 'ja-run-group-name'}, 'Name (optional)', name),
      el('div', {className: 'ja-run-group-actions'}, details, clear, open),
    );
    return {box, name, count, summary, list, empty, clear, open, details};
  }

  selectionCount(project = null) {
    return GROUPS.reduce((count, key) => {
      const selections = this.groups[key].selected;
      if (!project) return count + selections.size;
      return count + [...selections.values()].filter(entry => entry?.project === project.label).length;
    }, 0);
  }

  isCurrent(project) {
    return this.current?.label === project.label && collectionKey(this.current) === collectionKey(project);
  }

  setCollection(collection, {params = null, project = null} = {}) {
    this.close();
    this.validation = null;
    this.abort('review');
    this.collection = collection;
    const id = collectionKey(collection);
    this.groups = params ? newGroups() : this.drafts.get(id) || newGroups();
    this.drafts.set(id, this.groups);
    const notices = [];
    for (const key of GROUPS) {
      const group = this.groups[key];
      if (params) {
        const rawIds = params.get(ID_PARAM[key]);
        const ids = rawIds ? rawIds.split(',').map(railId) : [];
        if (ids.includes(null) || ids.length > LIMIT || new Set(ids).size !== ids.length) {
          notices.push('Group ' + groupLetter(key) + ' could not be restored. Provide up to 150 unique unsigned run IDs.');
        } else {
          group.selected = new Map(ids.map(id => [id, null]));
          const rawScope = params.get(scopeParam(collection.field, key)) ?? project?.label ?? '';
          group.scopes = [...new Set(rawScope.split('|').map(label => label.trim()).filter(Boolean))];
        }
        group.name = (params.get('name_' + key) || '').slice(0, 40);
      }
      const view = this.groupViews[key];
      view.name.value = group.name;
      view.details.open = false;
    }
    if (project) this.open(project, {params, focus: true});
    this.setStatus(notices.join(' '));
    this.renderGroups();
    this.validateSaved(notices.join(' '));
    if (!project && notices.length) this.revealGroups();
  }

  open(project, {params = null, focus = false} = {}) {
    if (!params && this.isCurrent(project)) {
      this.reveal(focus);
      return;
    }
    this.close();
    const key = JSON.stringify([collectionKey(project), project.label]);
    const prior = this.projectViews.get(key);
    const draft = {text: '', sort: DEFAULT_SORT, page: 1, ...prior, ...project, title: project.title || prior?.title};
    if (params) {
      draft.text = (params.get('run_text') || '').slice(0, 160);
      const sort = params.get('run_sort');
      draft.sort = [...this.sort.options].some(option => option.value === sort) ? sort : DEFAULT_SORT;
      const page = Number(params.get('run_page'));
      draft.page = Number.isInteger(page) && page > 0 && page <= 100000 ? page : 1;
    }
    this.projectViews.set(key, draft);
    this.current = draft;
    this.design.hidden = true;
    this.design.replaceChildren();
    this.search.value = draft.text;
    this.sort.value = draft.sort;
    this.setProjectHead();
    this.panel.hidden = false;
    this.renderGroups();
    this.loadPage(draft.page, {sync: false});
    this.reveal(focus);
  }

  reveal(focus) {
    if (!focus) return;
    this.revealGroups();
  }

  revealGroups() {
    $('run-heading').focus({preventScroll: true});
    this.workspace.scrollIntoView({block: 'start'});
  }

  close() {
    clearTimeout(this.searchTimer);
    this.abort('project-samples');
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
    if (project) {
      params.set('project', project.label);
      if (project.text) params.set('run_text', project.text);
      if (project.sort !== DEFAULT_SORT) params.set('run_sort', project.sort);
      if (project.page > 1) params.set('run_page', project.page);
    }
    for (const key of GROUPS) {
      const group = this.groups[key];
      if (group.selected.size) {
        params.set(ID_PARAM[key], [...group.selected.keys()].join(','));
        params.set(scopeParam(this.collection.field, key), groupScopes(group).join('|'));
      }
      if (group.name.trim()) params.set('name_' + key, group.name.trim());
    }
  }

  groupHref(keys) {
    const {cohort, field} = this.collection;
    const compare = keys.length === 2;
    const params = {cohort, compare: compare ? cohort : '', rank: compare ? 'either' : 'prevalent', tab: compare ? 'compare' : 'overview'};
    keys.forEach((key, index) => {
      const dest = GROUPS[index];
      const group = this.groups[key];
      params[ID_PARAM[dest]] = [...group.selected.keys()].join(',');
      params['name_' + dest] = group.name.trim() || 'Group ' + groupLetter(key);
      params[scopeParam(field, dest)] = groupScopes(group).join('|');
    });
    if (!compare && keys[0] === 'b') params.origin = 'b';
    return this.atlasHref(params);
  }

  updateLinks() {
    if (!this.groups) return;
    const gene = this.targetGene();
    if (this.current) {
      this.all.href = this.projectHref(this.current);
      this.all.textContent = (this.current.cohort === 'gtex' ? 'Open all records for ' : 'Open all runs for ') + gene;
      this.design.querySelectorAll('[data-comparison]').forEach((link, i) => {
        const {cohort, label, comparisons} = this.current;
        const item = comparisons[i];
        link.href = this.atlasHref({
          cohort, compare: cohort, study: label, study2: label, rank: 'either', tab: 'compare',
          rail_ids: item.a_ids.join(','), rail_ids2: item.b_ids.join(','),
          name_a: item.group_a.slice(0, 40), name_b: item.group_b.slice(0, 40),
        });
      });
    }
    const keys = GROUPS.filter(key => this.groups[key].selected.size);
    const verified = key => {
      const group = this.groups[key];
      return ![...group.selected.values()].includes(null) && groupScopes(group).join('|').length <= SCOPE_LENGTH;
    };
    this.swap.hidden = !keys.length;
    this.launch.hidden = !keys.length || !keys.every(verified) || this.overlap().length > 0;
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

  overlap() {
    return [...this.groups.a.selected.keys()].filter(id => this.groups.b.selected.has(id));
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
    const groups = this.groups;
    const {assembly, cohort, field} = this.collection;
    this.validation = null;
    this.abort('review');
    const pending = GROUPS.map(key => [key, [...groups[key].selected].filter(([, entry]) => !entry).map(([id]) => id)]);
    if (!pending.some(([, ids]) => ids.length)) return;
    const validation = Symbol('validation');
    this.validation = validation;
    this.setStatus(wordList(note, 'Checking saved run IDs…'));
    this.renderGroups();
    const problems = [];
    for (const [key, ids] of pending) {
      if (!ids.length) continue;
      const group = groups[key];
      const scopes = groupScopes(group);
      const values = scopes.join('|');
      try {
        if (!values || values.length > SCOPE_LENGTH) {
          throw new Error('Provide project labels totaling at most 512 characters.');
        }
        const scope = scopes.length === 1 ? {value: scopes[0]} : {values};
        for (let offset = 0; offset < ids.length; offset += 100) {
          const chunk = ids.slice(offset, offset + 100);
          const {rows} = await this.request('project-samples', {
            assembly, cohort, field, ...scope, rail_ids: chunk.join(','), page: 1, size: 100,
          }, 'review');
          if (this.validation !== validation) return;
          for (const row of rows) {
            const id = railId(row.rail_id);
            if (group.selected.has(id) && scopes.includes(row[field])) {
              group.selected.set(id, {row, project: row[field]});
            }
          }
        }
        if (ids.some(id => !group.selected.get(id))) throw new Error('Incomplete project metadata.');
      } catch (error) {
        if (this.validation !== validation) return;
        problems.push('Group ' + groupLetter(key) + ' — ' + error.message);
        this.groupViews[key].details.open = true;
      }
    }
    const failed = problems.length > 0;
    const failure = 'Some saved IDs could not be verified. Remove unavailable records or check them again.';
    this.setStatus(failed ? wordList(note, failure, ...problems) : wordList(note, 'Saved run groups restored.'), failed);
    this.renderGroups();
    this.onChange();
  }

  renderGroups() {
    const {a, b} = this.groups;
    this.workspace.hidden = !this.current && !this.selectionCount() && !this.status.textContent.trim();
    const isGtex = this.collection.cohort === 'gtex';
    $('run-heading').textContent = isGtex ? 'Build GTEx record groups' : 'Build run groups';
    $('run-instructions').textContent = 'Assign ' + (isGtex ? 'records' : 'runs') + ' to A or B from any project in this collection. Select the same group again to remove a ' + pluralRuns(1, isGtex) + '.';
    const ids = (group, key) => new Set([...group.selected.values()].map(entry => {
      const row = entry?.row;
      if (key === 'donor' && row?.study_donor) return [row.study, row.study_donor].join('\u0000');
      return row?.[key];
    }).filter(Boolean));
    const overlap = this.overlap();
    const warnings = [];
    if (overlap.length) {
      warnings.push(fmt(overlap.length) + ' ' + pluralRuns(overlap.length, isGtex) + ' in both groups. Remove or reassign the shared IDs to compare A and B.');
    }
    for (const [key, unit] of [['sample_id', 'sample'], ['donor', 'donor']]) {
      const first = ids(a, key);
      const shared = [...ids(b, key)].filter(id => first.has(id));
      if (shared.length && !overlap.length) warnings.push(`${shared.length} ${unit} ID${shared.length === 1 ? '' : 's'} in both groups. Check for paired or repeated measurements.`);
    }
    $('run-warning').hidden = !warnings.length;
    $('run-warning').textContent = warnings.join(' ');
    this.tally.hidden = false;
    $('run-totals').textContent = `A · ${a.selected.size}   B · ${b.selected.size}`;
    $('run-review').textContent = warnings.length ? 'Review overlap ↑' : 'Review groups ↑';
    for (const key of GROUPS) {
      const {selected} = this.groups[key];
      const {count, list, empty, summary, clear} = this.groupViews[key];
      const letter = groupLetter(key);
      const size = selected.size;
      count.textContent = fmt(size) + ' ' + pluralRuns(size, isGtex);
      summary.textContent = 'Review ' + fmt(size) + ' selected';
      summary.setAttribute('aria-label', 'Review ' + fmt(size) + ' selected in group ' + letter);
      clear.disabled = !size;
      empty.hidden = Boolean(size);
      list.hidden = !size;
      const focused = list.contains(document.activeElement) ? document.activeElement.dataset.railId : null;
      list.replaceChildren(...[...selected].map(([id, entry]) => {
        const row = entry?.row;
        const accession = runLabel(row, id);
        const subtitle = row
          ? wordList(entry.project, row.sample_id !== accession && row.sample_id, row.title, 'rail ' + id)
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
    if (this.current) this.updateRowButtons();
  }

  swapGroups() {
    const {a, b} = this.groups;
    this.groups.a = b;
    this.groups.b = a;
    for (const key of GROUPS) this.groupViews[key].name.value = this.groups[key].name;
    this.selectionChanged('Swapped groups A and B.');
  }

  selectionChanged(note) {
    this.setStatus(note);
    this.renderGroups();
    this.onChange();
    this.validateSaved(note);
  }

  addRows(key, rows) {
    const group = this.groups[key];
    const project = this.current.label;
    const letter = groupLetter(key);
    if (group.selected.size + rows.length > LIMIT) {
      const room = LIMIT - group.selected.size;
      this.setStatus('Group ' + letter + ' has room for ' + fmt(room) + ' more. Add individual runs or remove some from the group first.');
      return false;
    }
    const scope = new Set([...groupScopes(group), project]);
    if ([...scope].join('|').length > SCOPE_LENGTH) {
      this.setStatus('Project labels in group ' + letter + ' may total at most 512 characters. Remove a project’s runs before adding a new project.');
      return false;
    }
    for (const [id, row] of rows) group.selected.set(id, {row, project});
    return true;
  }

  assignRow(key, id, row) {
    const selected = this.groups[key].selected;
    const otherKey = key === 'a' ? 'b' : 'a';
    const other = this.groups[otherKey].selected;
    const letter = groupLetter(key);
    const label = runLabel(row, id);
    if (selected.delete(id)) {
      this.selectionChanged('Removed ' + label + ' from group ' + letter + '.');
      return;
    }
    if (!this.addRows(key, [[id, row]])) return;
    const moved = other.delete(id);
    const action = moved ? 'Moved ' + label + ' from group ' + groupLetter(otherKey) : 'Added ' + label;
    this.selectionChanged(action + ' to group ' + letter + '.');
  }

  addPage(key) {
    const rows = this.rows.filter(([id]) => GROUPS.every(group => !this.groups[group].selected.has(id)));
    const letter = groupLetter(key);
    if (!this.addRows(key, rows)) return;
    this.selectionChanged('Added ' + fmt(rows.length) + ' ' + pluralRuns(rows.length, this.collection.cohort === 'gtex') + ' to group ' + letter + '.');
    if (this.pageButtons[key].disabled) {
      this.summary.tabIndex = -1;
      this.summary.focus({preventScroll: true});
    }
  }

  updateRowButtons() {
    const groups = this.groups;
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
      this.renderDesign(data.study_design);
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

  renderDesign(design) {
    this.design.replaceChildren();
    this.design.hidden = !design;
    if (!design) return;
    const descriptions = {
      insufficient_samples: 'Limited sample replication',
      single_group: 'One documented group',
      inaccessible: 'Some design records require access',
      partial: 'Partial grouping information',
    };
    const fields = design.fields?.replaceAll('_', ' ');
    const partial = design.assessment === 'partial_groups';
    this.design.append(el('div', null, fields
      ? [partial ? 'Partial grouping fields · ' : 'Candidate grouping fields · ', fields]
      : descriptions[design.assessment] || 'Study groups unresolved'));
    if (design.recovery_fields) {
      this.design.append(el('div', null, ['Additional run labels · ',
        design.recovery_fields.replaceAll('_', ' ')]));
    }
    if (partial || design.recovery_fields) {
      this.design.append(el('div', {className: 'ja-muted'},
        'Some runs may lack labels. Groups can share a sample or reflect technical differences.'));
    }
    this.current.comparisons = design.comparisons;
    if (!design.comparisons.length) return;
    const options = el('details', null,
      el('summary', null, 'Suggested comparisons (' + design.comparisons.length + ')'),
      el('p', null, 'Open a descriptive comparison with the selected gene. Counts refer to SRA sample IDs. Check donor independence and study design before interpreting differences.'),
    );
    for (const item of design.comparisons) {
      options.append(el('a', {dataset: {comparison: item.comparison_id}},
        item.grouping_field.replaceAll('_', ' ') + ' · ' + item.group_a + ' (' + fmt(item.a_samples) +
        ') vs ' + item.group_b + ' (' + fmt(item.b_samples) + ') →'));
    }
    this.design.append(options);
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
