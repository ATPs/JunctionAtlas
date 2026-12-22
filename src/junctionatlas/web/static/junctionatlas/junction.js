// Junction navigation is local to one exact query. Keep plots, sorts and run filters
// mounted when readers move between a finding and its supporting measurements.
import {el, fmt, pct, fmtSpan, motifBadge, pos} from './dom.js';

const sections = {
  overview: 'Overview',
  studies: 'Study comparisons',
  patterns: 'Tissues & groups',
  structure: 'Splice structure',
  protein: 'Long reads & protein',
  cohort: 'Cohorts & runs',
};

function identity(row, version, mt) {
  const unresolved = row.strand === '.';
  const label = mt ? 'Mitochondrial split read' : unresolved ? 'Unresolved strand'
    : row.reference === 'pair' ? 'Reference junction'
    : row.tracks.every(t => t.id == null) ? 'Outside the reference · no matching source row'
    : row.reference === 'recombined' ? 'Novel junction · known sites, new pair'
    : row.reference === 'neither' ? 'Novel junction · both sites new'
    : row.donor_known ? 'Novel junction · new acceptor' : 'Novel junction · new donor';
  const site = (role, at, known) => el('span', {className: known ? '' : 'ja-new-site'},
    role + ' ', el('b', null, fmt(at)), known ? ' · known' : ' · new');
  const minus = row.strand === '-';
  return el('div', {className: 'ja-junction-identity'},
    el('div', {className: 'ja-junction-kind'},
      el('strong', {className: label.startsWith('Novel') ? 'ja-new-site' : ''}, label),
      el('span', null, [version.assembly, mt ? null : version.reference, fmtSpan(row.lo, row.hi)].filter(Boolean).join(' · '))),
    el('h1', {id: 'ja-junction-heading', tabIndex: -1}, row.chrom + ':' + pos(row)),
    !mt && !unresolved ? el('div', {className: 'ja-junction-sites'},
      site('Donor', minus ? row.hi : row.lo, row.donor_known),
      site('Acceptor', minus ? row.lo : row.hi, row.acceptor_known),
      row.left_motif || row.right_motif ? el('span', null,
        version.assembly === 'GRCm39' ? 'mm10 motif ' : 'Genomic motif ',
        motifBadge(row.left_motif, row.right_motif, row.tracks.find(t => t.mm10_strand)?.mm10_strand || row.strand)) : null,
    ) : null,
  );
}

export function junctionPage(root, {data, mt, actions, links, primers, note, controls, runs, cards, figure}) {
  const row = data.junction;
  const nav = el('nav', {className: 'ja-junction-nav', 'aria-label': 'Junction sections'});
  const panels = {}, slots = {}, buttons = {};
  const status = el('p', {role: 'status'});
  const findings = el('div', {'aria-label': 'Junction findings'});
  const currentSection = () => new URLSearchParams(location.search).get('section') || 'overview';
  function openSection(name, targetId, initial = false) {
    if (!Object.hasOwn(buttons, name) || buttons[name].hidden) name = 'overview';
    for (const [key, button] of Object.entries(buttons)) {
      panels[key].hidden = key !== name;
      if (key === name) button.setAttribute('aria-current', 'page');
      else button.removeAttribute('aria-current');
    }
    if (initial) return;
    const url = new URL(location.href);
    url.hash = targetId || '';
    if (name === 'overview') url.searchParams.delete('section');
    else url.searchParams.set('section', name);
    history.replaceState(history.state, '', url);
    focusSection(name, targetId);
  }
  function focusSection(name, targetId) {
    const target = targetId && document.getElementById(targetId);
    if (target && panels[name].contains(target)) {
      if (target instanceof HTMLDetailsElement) target.open = true;
      target.focus({preventScroll: true});
      target.scrollIntoView({block: 'start'});
    } else {
      buttons[name].focus({preventScroll: true});
      if (nav.getBoundingClientRect().top < 1) nav.scrollIntoView({block: 'start'});
    }
  }
  for (const [key, label] of Object.entries(sections)) {
    const id = 'ja-junction-' + key;
    buttons[key] = el('button', {type: 'button', 'aria-controls': id, dataset: {section: key},
      onClick: () => openSection(key)}, label);
    nav.append(buttons[key]);
    panels[key] = el('section', {id, 'aria-label': label, className: 'ja-junction-panel'});
    slots[key] = el('div', {className: 'ja-junction-content'});
    panels[key].append(slots[key]);
  }
  const live = el('div', {className: 'ja-junction-live'},
    el('strong', null, 'Live detection'),
    ...row.tracks.map((r, i) => {
      const g = data.cohorts[i];
      return el('span', null, g.displayName + ' ', el('b', null, fmt(r.runs) + ' / ' + fmt(g.eligible)),
        g.eligible ? ' (' + pct(r.runs, g.eligible) + ')' : ' · no eligible records');
    }),
    el('span', null, '≥' + fmt(data.query.min_reads) + ' reads per record'),
    el('button', {type: 'button', className: 'ja-link', onClick: () => openSection('cohort')},
      row.tracks.some(t => t.runs) ? 'Inspect runs →' : 'Change cohort →'));
  panels.overview.prepend(status, findings, note || '', live);
  panels.cohort.replaceChildren(controls, cards, runs);
  if (figure) panels.structure.prepend(figure);
  function refresh() {
    for (const key of Object.keys(buttons)) {
      buttons[key].hidden = !panels[key].textContent.trim();
    }
    openSection(currentSection(), null, true);
  }
  root.replaceChildren(
    el('header', {className: 'ja-junction-head'},
      identity(row, data.version, mt), actions, links),
    primers || '', nav, ...Object.values(panels));
  const heading = root.querySelector('h1');
  document.title = row.key + ' · JunctionAtlas';
  heading.focus({preventScroll: true});
  refresh();
  return {slots, status, findings, openSection, finish() {
    // Honor a deep link after asynchronous evidence arrives, unless the reader moved on.
    refresh();
    const name = currentSection();
    if (location.hash && panels[name]?.hidden === false) focusSection(name, location.hash.slice(1));
  }};
}
