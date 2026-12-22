import {el, fmt} from './dom.js';
import {fmtDelta, fmtPval, fmtUsage} from './highlights-api.js';

const FINDINGS = {
  differential: ['Adjusted study comparison', 'studies', 'ja-study-effects', 'View study comparison'],
  replicated: ['Matched studies · descriptive', 'studies', 'ja-family-evidence', 'View study estimates'],
  related: ['Related studies · exploratory', 'studies', 'ja-family-evidence', 'View study estimates'],
  long_read: ['Exact long-read support', 'protein', 'ja-functional-evidence', 'View long-read models'],
  protein: ['Predicted protein consequence', 'protein', 'ja-protein-evidence', 'View sequence alignment'],
  rare: ['Concentrated detection · exploratory', 'patterns', 'ja-abundance-evidence', 'View group counts'],
  abundance: ['Normalized abundance', 'patterns', 'ja-abundance-evidence', 'View group counts'],
  usage: ['Conditional splice-site usage', 'patterns', 'ja-global-usage', 'View group usage'],
  support: ['Detection', 'overview', 'ja-global-support', 'View supporting records'],
};

const MEASURES = {
  donor: 'donor usage',
  acceptor: 'acceptor usage',
  cassette: 'cassette exon inclusion',
};

const UNITS = {
  donor: 'donors',
  cell_line: 'cell lines',
};

function evidenceLink(kind, openSection) {
  const [, section, id, label] = FINDINGS[kind];
  const url = new URL(location.href);
  url.searchParams.set('section', section);
  url.hash = id;
  return el('a', {
    className: 'ja-link ja-junction-finding-link',
    href: url.href,
    onClick: event => {
      if (!openSection || event.button !== 0 || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
      event.preventDefault();
      openSection(section, id);
    },
  }, label, el('span', {'aria-hidden': 'true'}, ' →'));
}

function comparisonChart(effect) {
  const arms = [
    ['A', effect.arm_a, effect.usage_a, effect.n_a],
    ['B', effect.arm_b, effect.usage_b, effect.n_b],
  ];
  const units = UNITS[effect.unit] || 'units';
  return el('figure', {className: 'ja-junction-finding-chart'},
    el('figcaption', null, `Mean ${MEASURES[effect.site]} among covered ${units}`),
    ...arms.map(([arm, label, usage, count]) =>
      el('div', {className: 'ja-junction-finding-arm'},
        el('div', {className: 'ja-junction-finding-arm-label'},
          el('span', null, `${arm} · ${label}`),
          el('span', {className: 'ja-junction-finding-arm-value'},
            count != null ? el('small', null, `n = ${fmt(count)}`) : null,
            el('strong', null, fmtUsage(usage)),
          ),
        ),
        el('div', {className: 'ja-junction-finding-track', 'aria-hidden': 'true'},
          el('span', {style: {width: `${usage * 100}%`}})),
      )),
    el('div', {className: 'ja-junction-finding-scale', 'aria-hidden': 'true'},
      el('span', null, '0%'), el('span', null, '50%'), el('span', null, '100%')),
  );
}

function renderLead(finding, data, openSection) {
  const effect = finding.kind === 'differential'
    ? data.effects?.find(row => row.cid === finding.cid && row.site === finding.site)
    : null;
  const showChart = effect && Number.isFinite(effect.delta) && MEASURES[effect.site] && effect.arm_a && effect.arm_b
    && [effect.usage_a, effect.usage_b].every(usage => Number.isFinite(usage) && usage >= 0 && usage <= 1);
  const label = FINDINGS[finding.kind][0];
  const title = showChart
    ? `${effect.delta < 0 ? 'Lower' : 'Higher'} ${MEASURES[effect.site]} in ${effect.arm_a} than ${effect.arm_b}`
    : finding.text;
  const context = showChart ? [
    effect.study,
    `Adjusted P ${fmtPval(effect.adjusted)}`,
    effect.method === 'paired' ? 'Paired design' : null,
    Math.min(effect.n_a, effect.n_b) < 30 ? 'Small covered cohort' : null,
  ].filter(Boolean).join(' · ') : null;
  return el('article', {
    className: `ja-junction-finding-lead${showChart ? ' ja-junction-finding-with-chart' : ''}`,
    dataset: {finding: finding.kind},
  },
    el('div', null,
      el('div', {className: 'ja-junction-finding-label'}, label),
      el('h3', null, title),
      showChart ? el('p', {className: 'ja-junction-finding-context'},
        el('strong', null, fmtDelta(effect.delta)), ' A − B · ', context) : null,
      evidenceLink(finding.kind, openSection),
    ),
    showChart ? comparisonChart(effect) : null,
  );
}

function evidenceLimit(summary, kind) {
  return [
    kind === 'differential'
      ? 'The P value uses Benjamini–Hochberg adjustment within this comparison. Selection across studies is exploratory.' : null,
    summary?.n4 != null && summary.n4 < 3
      ? 'Inspect the per-run counts and independent evidence before interpreting the sparse signal.' : null,
    summary?.known === false
      ? 'Functional isoform assignment requires validation beyond this unannotated junction.' : null,
    kind === 'protein'
      ? 'The predicted consequence depends on the modeled transcript.' : null,
  ].filter(Boolean).join(' ');
}

// Agreement between independent studies comes before any single comparison.
function renderTopics(topics) {
  return el('article', {className: 'ja-junction-finding-topics', dataset: {finding: 'topics'}},
    el('div', {className: 'ja-junction-finding-label'}, 'Repeats across studies'),
    el('ul', null, ...topics.slice(0, 4).map(topic => el('li', null, topic.text, ' ',
      el('a', {className: 'ja-link', href: '?' + new URLSearchParams({assembly: 'GRCh38', tab: 'topics', topic: topic.topic})}, 'See the studies →')))),
    topics.some(topic => topic.copies) ? el('p', {className: 'ja-muted'}, 'This gene has near-identical copies, so reads can align to the wrong one.') : null);
}

const signed = mean => `${mean > 0 ? '+' : '−'}${Math.round(Math.abs(mean) * 100)}`;

/* Every disease with enough reads is shown, so a change in one can be weighed against the rest. */
function renderDiseases(rows) {
  const listed = rows.filter(row => row.listed);
  const largest = Math.max(0.1, ...rows.map(row => Math.abs(row.mean)));
  const line = row => el('li', {className: row.listed ? 'ja-disease-listed' : null},
    el('a', {className: 'ja-link', href: '?' + new URLSearchParams({assembly: 'GRCh38', tab: 'diseases', disease: row.disease, tissue: row.group})}, row.label),
    el('span', {className: 'ja-muted'}, row.group),
    el('span', {className: 'ja-disease-bar', 'aria-hidden': 'true'}, el('span', {
      className: row.mean > 0 ? 'ja-disease-up' : 'ja-disease-down',
      style: row.mean > 0 ? {left: '50%', width: `${row.mean / largest * 50}%`} : {right: '50%', width: `${-row.mean / largest * 50}%`},
    })),
    el('strong', null, signed(row.mean)),
    el('span', {className: 'ja-muted'}, `${row.agree} of ${row.covered} studies agree`));
  const first = listed.length ? listed : rows.slice(0, 5);
  const rest = rows.filter(row => !first.includes(row));
  return el('article', {className: 'ja-junction-finding-topics', dataset: {finding: 'diseases'}},
    el('div', {className: 'ja-junction-finding-label'}, 'Across diseases'),
    el('p', {className: 'ja-muted'}, listed.length
      ? 'Average change in patients, in points. These diseases list this junction.'
      : 'Average change in patients, in points. No disease page lists this junction, so these can be noise.'),
    el('ul', {className: 'ja-disease-lines'}, ...first.map(line)),
    rest.length ? el('details', null, el('summary', null, `${rest.length} more with enough reads`),
      el('ul', {className: 'ja-disease-lines'}, ...rest.map(line))) : null);
}

/* One line per organ and one dot per tissue, because parts of an organ can differ. */
function renderOrgans(data) {
  const percent = value => (value > 0 && value < 0.005 ? '<1%' : `${Math.round(value * 100)}%`);
  const range = ({low, high}) => (percent(low) === percent(high) ? percent(high) : `${Math.round(low * 100)}–${percent(high)}`);
  const line = organ => el('li', null,
    el('strong', null, organ.organ),
    el('span', {className: 'ja-muted'}, organ.tissues.length > 1 ? `${organ.tissues.length} tissues` : ''),
    el('span', {className: 'ja-organ-track', 'aria-hidden': 'true'}, ...organ.tissues.map(tissue =>
      el('span', {style: {left: `${tissue.mean * 100}%`}, title: `${tissue.label}: ${percent(tissue.mean)}, ${tissue.covered} samples with enough reads`}))),
    el('strong', null, range(organ)),
    el('span', {className: 'ja-muted'}, `found in ${percent(organ.detected / organ.eligible)} of samples`));
  const first = data.organs.slice(0, 5);
  const rest = data.organs.slice(5);
  return el('article', {className: 'ja-junction-finding-topics', dataset: {finding: 'organs'}},
    el('div', {className: 'ja-junction-finding-label'}, 'Across healthy organs'),
    el('p', null, data.text),
    el('p', {className: 'ja-muted'}, `Average share of the reads at the ${data.site} site that use this junction, in GTEx. Each dot is one tissue.`),
    el('ul', {className: 'ja-disease-lines ja-organ-lines'}, ...first.map(line)),
    rest.length ? el('details', null, el('summary', null, `${rest.length} more ${rest.length === 1 ? 'organ' : 'organs'}`),
      el('ul', {className: 'ja-disease-lines ja-organ-lines'}, ...rest.map(line))) : null);
}

export function renderJunctionFindings(container, data, openSection) {
  if (!container) return;
  const [lead, ...support] = (data?.findings || [])
    .filter(finding => Object.hasOwn(FINDINGS, finding.kind) && finding.text)
    .slice(0, 3);
  const topics = data?.topics || [];
  const diseases = data?.diseases || [];
  const organs = data?.organs?.organs?.length ? data.organs : null;
  container.hidden = !lead && !topics.length && !diseases.length && !organs;
  if (container.hidden) {
    container.replaceChildren();
    return;
  }

  container.classList.add('ja-junction-findings');
  const limit = lead ? evidenceLimit(data.rows?.[0], lead.kind) : '';
  // replaceChildren prints null as text, so drop the absent parts first.
  container.replaceChildren(...[
    diseases.length ? renderDiseases(diseases) : null,
    organs ? renderOrgans(organs) : null,
    topics.length ? renderTopics(topics) : null,
    lead ? renderLead(lead, data, openSection) : null,
    limit ? el('p', {className: 'ja-junction-finding-limit'}, limit) : null,
    support.length ? el('div', {className: 'ja-junction-finding-support'}, ...support.map(finding =>
      el('article', {dataset: {finding: finding.kind}},
        el('h3', null, FINDINGS[finding.kind][0]),
        el('p', null, finding.text),
        evidenceLink(finding.kind, openSection),
      ))) : null,
  ].filter(Boolean));
}
