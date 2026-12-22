// Precomputed human evidence API client, formatting helpers, and badge metadata.
import {el, fmtFrac} from './dom.js';

export const MAX_HIGHLIGHT_SPAN = 3_000_000;
export const TIERS = ['Trace', 'Supported', 'Exploratory', 'Adjusted'];
// Plain names for the values stored in the evidence release.
export const TIER_LABELS = {
  Trace: 'Very few reads', Supported: 'No clear difference', Exploratory: 'Untested difference', Adjusted: 'Tested difference',
};
const BADGE_LABELS = {
  Differential: 'Tested difference',
  Switch: 'Isoform switch',
  Recurrent: 'Many studies',
  Hotspot: 'Several alternatives',
  Unannotated: 'Not in reference',
  Trace: 'Very few reads',
  Exploratory: 'Untested difference',
  'Few samples': 'Too few samples to compare',
};

export function badgeLabel(name) {
  return BADGE_LABELS[name] || name;
}

export const ATLAS2_BADGES = ['Trace', 'Exploratory', 'Long read'];
export const HEADLINE_BADGES = [...ATLAS2_BADGES, 'Few samples'];
export const MIN_GROUP = 3;

export const BADGES = [
  'Differential',
  'Switch',
  'Recurrent',
  'High usage',
  'Tissue enriched',
  'Hotspot',
  'Repeated direction',
  'Unannotated',
];

export const BADGE_META = {
  Differential: {
    tone: 'diff',
    desc: 'Passes this release’s effect and adjusted P screen. Small, skewed groups can give misleadingly low P values. Check unit counts and replication.',
  },
  Switch: {
    tone: 'switch',
    desc: 'Two junctions sharing a splice site exchange dominance in the same comparison. Each has usage ≥60% in one arm and ≤40% in the other and adjusted P ≤0.05.',
  },
  Recurrent: {
    tone: 'recurrent',
    desc: 'At least two study accessions each have two distinct samples supported at the ≥4-read threshold.',
  },
  'High usage': {
    tone: 'usage',
    desc: 'Median usage meets the release’s high-usage cutoff in a qualifying group with competing splice junctions.',
  },
  'Tissue enriched': {
    tone: 'tissue',
    desc: 'Leading median usage in at least five GTEx tissues. Atlas 2 requires ≥15% usage and a gap of ≥10 percentage points. Atlas 1 requires ≥20% and ≥15 points.',
  },
  Hotspot: {
    tone: 'hotspot',
    desc: 'At least two supported alternatives and multiple records with ≥4 focal reads and ≥10% focal usage. The cutoff is three records in Atlas 2 and five in Atlas 1.',
  },
  'Repeated direction': {
    tone: 'repeat',
    desc: 'A material effect in the same direction across multiple curated SRA study cohorts.',
  },
  Unannotated: {
    tone: 'novel',
    desc: 'Absent from the configured reference gene annotation.',
  },
  Trace: {tone: 'neutral', desc: 'Fewer than three records with at least four reads. Check read counts and the available corroborating evidence.'},
  Exploratory: {tone: 'tissue', desc: 'A displayed usage difference of at least five percentage points without an adjusted hit.'},
  'Few samples': {tone: 'neutral', desc: 'Every stored difference has fewer than three covered samples in a group. The evidence page lists them.'},
  'Long read': {tone: 'usage', desc: 'Exact stranded junction observed in a collapsed long-read transcript model.'},
};

export const ORDERS = {
  rank: 'Highlight rank',
  effect: 'Largest |Δ usage|',
  support: 'Support (≥4 reads)',
  position: 'Genomic position',
};

export const ATLAS2_ORDERS = {
  rank: 'Importance score',
  effect: 'Largest |Δ usage|',
  adjusted: 'Lowest adjusted P',
  usage: 'Highest peak usage',
  support: 'Support (≥4 reads)',
  replication: 'Replicated studies',
  position: 'Genomic position',
};

export const ATLAS3_RANKINGS = {
  rank: 'Importance score',
  rare: 'Rare and specific',
  replicated: 'Replicated differences',
};

export const ATLAS3_ORDERS = {...ATLAS3_RANKINGS, ...ATLAS2_ORDERS};

export const SITE_LABELS = {
  donor: 'Donor usage (5′)',
  acceptor: 'Acceptor usage (3′)',
  cassette: 'Cassette exon inclusion PSI',
};

export const SITE_SHORT = {
  donor: 'Donor',
  acceptor: 'Acceptor',
  cassette: 'Cassette inclusion',
};

const SITE_CLASS_LABELS = {
  pair: 'Reference pair',
  known: 'Reference pair',
  pairing: 'Known sites, new pair',
  recombined: 'Known sites, new pair',
  donor: 'New donor site',
  acceptor: 'New acceptor site',
  'one site': 'One new splice site',
  both: 'Both sites new',
  neither: 'Both sites new',
};

const CANONICAL_PLUS = new Set(['GT-AG', 'GC-AG', 'AT-AC', 'GT/AG', 'GC/AG', 'AT/AC']);
const CANONICAL_MINUS = new Set(['CT-AC', 'CT-GC', 'GT-AT', 'CT/AC', 'CT/GC', 'GT/AT']);

export function hlKey(row) {
  if (!row) return '';
  if (row.key) return row.key;
  return `${row.chrom}:${row.lo}-${row.hi}:${row.strand}`;
}

export function parseBadges(raw) {
  if (!raw) return [];
  if (Array.isArray(raw)) return raw.map(s => String(s).trim()).filter(Boolean);
  return String(raw).split(',').map(s => s.trim()).filter(Boolean);
}

export function isHighlighted(row) {
  return parseBadges(row?.badges).some(name => (BADGES.includes(name) || name === 'Long read') && name !== 'Unannotated');
}

export function finiteNumber(value) {
  if (typeof value !== 'number' && (typeof value !== 'string' || value.trim() === '')) return null;
  const n = Number(value);
  return Number.isFinite(n) ? n : null;
}

export function pValue(value) {
  const p = finiteNumber(value);
  return p != null && p >= 0 && p <= 1 ? p : null;
}

export function fmtDelta(frac) {
  const value = finiteNumber(frac);
  if (value == null) return '—';
  const pp = value * 100;
  if (Math.abs(pp) < 0.005) return '0.0 pp';
  const mag = Math.abs(pp);
  const digits = mag >= 10 ? 1 : 2;
  return `${pp > 0 ? '+' : '−'}${mag.toFixed(digits)} pp`;
}

export function fmtDeltaShort(frac) {
  const value = finiteNumber(frac);
  if (value == null) return '—';
  const pp = value * 100;
  if (Math.abs(pp) < 0.05) return '0 pp';
  return `${pp > 0 ? '+' : '−'}${Math.abs(pp).toFixed(1)} pp`;
}

export function fmtPval(val) {
  const p = pValue(val);
  if (p == null) return '—';
  if (p === 0) return '< 1e-300';
  if (p < 0.001) return p.toExponential(1);
  if (p < 0.01) return p.toFixed(4);
  return p.toFixed(3);
}

export function fmtUsage(frac) {
  const value = finiteNumber(frac);
  return value == null ? '—' : fmtFrac(value);
}

export function fmtScore(val) {
  const n = finiteNumber(val);
  if (n == null) return '—';
  return n >= 100 ? n.toFixed(0) : n.toFixed(2);
}

export function fmtSite(site) {
  if (!site) return '—';
  return SITE_LABELS[site] || site;
}

export function fmtSiteShort(site) {
  if (!site) return '—';
  return SITE_SHORT[site] || site;
}

export function fmtSiteClass(row) {
  if (!row) return '—';
  if (row.known) return 'Known intron';
  const raw = (row.site_class || '').toLowerCase();
  return SITE_CLASS_LABELS[raw] || row.site_class || 'Novel junction';
}

export function hlMotifBadge(motif, strand) {
  if (!motif) return el('span', {className: 'ja-muted'}, '—');
  const norm = String(motif).trim().toUpperCase().replace(/\s+/g, '');
  const canonical = strand === '+' ? CANONICAL_PLUS.has(norm) : strand === '-' && CANONICAL_MINUS.has(norm);
  return el(
    'span',
    {
      className: `ja-motif ${canonical ? 'ja-motif-canonical' : 'ja-motif-noncanonical'}`,
      title: strand !== '+' && strand !== '-' ? 'Strand unavailable' : canonical ? 'Canonical splice motif' : 'Non-canonical splice motif',
    },
    norm.replace('/', '–').replace('-', '–'),
  );
}

export function badgePill(name, extra = {}) {
  const meta = BADGE_META[name] || {tone: 'neutral', desc: name};
  return el(
    'span',
    {
      className: `ja-hl-badge ja-hl-badge-${meta.tone}${extra.compact ? ' ja-hl-badge-sm' : ''}`,
      title: meta.desc,
    },
    badgeLabel(name),
  );
}

export function badgeList(raw, {max = 6, compact = false} = {}) {
  const list = parseBadges(raw);
  if (!list.length) return el('span', {className: 'ja-muted'}, '—');
  const shown = list.slice(0, max);
  const rest = list.length - shown.length;
  return el(
    'div',
    {className: 'ja-hl-badges'},
    ...shown.map(name => badgePill(name, {compact})),
    rest > 0
      ? el(
          'span',
          {
            className: `ja-hl-badge ja-hl-badge-neutral${compact ? ' ja-hl-badge-sm' : ''}`,
            title: list.slice(max).map(badgeLabel).join(', '),
          },
          `+${rest}`,
        )
      : null,
  );
}

export function highlightsParams(params = {}) {
  const sp = new URLSearchParams();
  sp.set('assembly', 'GRCh38');
  for (const [k, v] of Object.entries(params)) {
    if (v === undefined || v === null || v === '') continue;
    sp.set(k, String(v));
  }
  return sp;
}

// Group sizes behind a contrast. A large difference between single samples is weak evidence.
export function fmtArmSizes(row) {
  if (row?.n_a == null || row?.n_b == null) return '';
  return `n = ${row.n_a} vs ${row.n_b}${Math.min(row.n_a, row.n_b) < MIN_GROUP ? ' · too few samples to compare' : ''}`;
}

export function highlightsTsvUrl(api, params = {}) {
  return `${api}highlights/?${highlightsParams({...params, format: 'tsv'})}`;
}

export async function fetchHighlights(api, params = {}, signal = undefined) {
  const url = `${api}highlights/?${highlightsParams({...params, format: 'json'})}`;
  const res = await fetch(url, {signal});
  if (res.redirected || !res.headers.get('content-type')?.includes('application/json')) {
    throw new Error('This session may have expired. Reload the page and sign in again.');
  }
  const json = await res.json();
  if (signal?.aborted) {
    throw new DOMException('Aborted', 'AbortError');
  }
  if (!res.ok) {
    throw Object.assign(new Error(json.error || 'Could not load precomputed evidence.'), {
      code: json.code,
      status: res.status,
    });
  }
  return json;
}

// Known junctions usually outrank novel ones, so a joint list can hide every novel junction.
export async function fetchClasses(api, params, split, signal) {
  if (!split) return fetchHighlights(api, params, signal);
  const parts = await Promise.all(['known', 'novel'].map(kind => fetchHighlights(api, {...params, kind}, signal)));
  return {...parts[0], rows: parts.flatMap(part => part.rows || [])};
}

const probes = new Map();

export function resetHighlightProbe() {
  probes.clear();
}

export async function probeHighlights(api) {
  if (!probes.has(api)) {
    const probe = fetchHighlights(api, {view: 'discover', limit: 1}).then(data => ({
      available: Boolean(data?.available),
      analysis: data?.analysis || null,
      reference: data?.reference || null,
      headline_model: data?.headline_model || null,
      scope: data?.scope || 'global',
    }), () => {
      if (probes.get(api) === probe) probes.delete(api);
      return {available: false, analysis: null, reference: null, headline_model: null, scope: 'global'};
    });
    probes.set(api, probe);
  }
  return probes.get(api);
}
