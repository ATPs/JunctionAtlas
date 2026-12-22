"""Find junctions that change the same way in independent studies of one topic.

Membership uses submitted group labels only. It is fixed before any splicing result
is read, and every topic carries a chance rate from flipping whole studies.
"""

import argparse
import csv
import json
import re
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import duckdb
import numpy as np

from . import require_staging

MIN_UNITS = 3
MIN_STUDIES = 2
CHANGE = 0.10
# Studies deposited together often share samples, so they count once.
NEARBY = 25
# Junctions are listed while at most this share of the list is expected by chance.
MAX_CHANCE = 0.20
VOCABULARY = Path(__file__).with_name("data") / "topics.tsv"
ADDITIONS = VOCABULARY.with_name("topic_additions.tsv")
# Families with near-identical copies, where a read can fit several genes.
COPIES = (
    "^(NPIP|NBPF|PKD1P|HLA-|WASH[0-9C]|HERC2P|GOLGA[68]|POTE|SMPD4BP|POLR1HASP|LSP1P|TBC1D3|"
    "ANKRD(20|36)|GTF2I(RD2)?P|PMS2P|STAG3L|AGAP([4-9]|1[0-9])|DUX4|ZDHHC11|SMN[12]$|RGPD|FAM(90|157))"
)

CONTROL = re.compile(
    r"(?<![\w-])(controls?|ctrl\w*|ctl|ctr|untreated|un-treated|dmso|vehicle|veh|mock\w*|healthy|"
    r"normal|wt|wild[ -]?type|unstimulated|non[- ]?stimulated|uninfected|un-infected|"
    r"non[- ]?infected|none|no treatment|no drug|placebo|pbs(?!-\d)|unaffected|adjacent|non[- ]?tumou?r\w*|"
    r"non[- ]?demented|non[- ]?treated|etoh|ethanol|medium|media|normoxia\w*|21 ?% ?o2|hc|hd|nc|"
    r"unexposed|non[- ]?lesional|uninvolved|non[- ]?psychiatric|non[- ]?failing|donor|lean|disomic|"
    r"disomy\w*|euploid|non[- ]?irradiated|unirradiated|0 ?gy|hiv[- ]?(?:negative|neg))(?!\w)",
    re.I,
)
# Transfection and guide controls used by gene-loss experiments.
LOSS_CONTROL = re.compile(
    r"scrambl\w*|\bscr\b|non[- ]?target\w*|\bnt\b|luciferase|\b(?:si|sh|sg)?[-_ ]?"
    r"(?:ctrl?\w*|control\w*|nc\d*|nt\d*|luc\w*|e?gfp|lacz|scr\w*|neg\w*|aavs1|rosa\w*)\b|"
    r"\bempty\b|\bparental\b|\bwt\b|wild[ -]?type|\brescued?\b|non-specific target control",
    re.I,
)
COMBINATION = re.compile(
    r"\+(?!/)|\bplus\b|\bcombin\w*|\bcombo\b|\bthen\b|\bfollowed by\b| & | and ", re.I
)
LOSS = re.compile(
    r"knock(?:ed)?[- _]?(?:down|out)s?|\bk[od]\d*\b|sirnas?|shrnas?|sgrnas?|crispri?\b|deplet\w*|"
    r"silenc\w*|(?<!\w)null\b|-/-|\bdeficien\w*",
    re.I,
)
NOT_LOSS = re.compile(
    r"over[- ]?expres\w*|rescue\w*|\+/-|\bhet\w*|\bmut\w*|re-?express\w*|\boe\b|resistan\w*", re.I
)
# Titles of libraries that do not measure ordinary mRNA splicing.
OTHER_ASSAY = re.compile(
    r"\b(?:hits-|par-|mi|i|e)?clip\b|\b(?:cage|gro|pro|rip|chip)-?seq|nascent rna|"
    r"ribosome (?:profiling|footprint)|\bcirc(?:ular )?rnas?\b|(?-i:\bcirc[A-Z0-9]\w+)",
    re.I,
)
# A mixed study can still contribute its RNA-seq libraries.
WITH_RNASEQ = re.compile(r"rna-?seq\b|\bmrna\b", re.I)
NEVER = re.compile(r"rna-?seq of micro ?rnas?|tissue degradation|impact of rna degradation|rip-seq", re.I)
REAGENT = re.compile(r"^(?:si|sh|sg)[-_ ]?(?=[a-z0-9]{3})(?!gma\b)", re.I)
# ENCODE names the target of a knockdown or knockout this way.
ENCODE_TARGET = re.compile(r"([A-Z0-9]+)-human", re.I)
# Names that are also ordinary words, cell lines or reagents in sample labels.
WORDS = frozenset(
    """RNA CELL CELLS DAY DAYS HOUR CAS CAS9 WAS NOT AND THE FOR WITH KD KO SI SH SG CTRL CONTROL
    HELA K562 HEK293 HEK293T 293T HCT116 A549 MCF7 HEPG2 LNCAP U2OS MCF10A HAP1 JURKAT THP1 GFP LUC
    TARGET TYPE WILD LINE CLONE POOL TREATED DOX SCR NEG POS NC NT WT DMSO TET PLKO H9 H1 IPS IPSC ES
    ESC MSC HMEC NHEK CRISPR KRAB GUIDE""".split()
)
# HGNC lists YAP under YY1AP1, but sample labels mean YAP1.
COMMON = {"YAP": "YAP1"}
# Names that readers use more often than the approved symbol.
FAMILIAR = {"TARDBP": "TDP-43", "TP53": "p53", "EXOSC3": "RRP40", "MTREX": "MTR4", "KMT2C": "MLL3"}


class Entry(NamedTuple):
    topic: str
    kind: str
    label: str
    case: re.Pattern
    exclude: re.Pattern | None
    control_exclude: re.Pattern | None


class Member(NamedTuple):
    topic: str
    kind: str
    label: str
    study: str
    cid: int
    sign: int
    case_label: str
    control_label: str
    n_case: int
    n_control: int
    mismatch: int
    review: str = ""


def vocabulary(path=VOCABULARY):
    def pattern(text):
        return re.compile(text, re.I) if text else None

    with open(path, encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        return [
            Entry(
                r["topic"], r["kind"], r["label"], pattern(r["case_pattern"]),
                pattern(r["exclude_pattern"]), pattern(r["control_exclude_pattern"]),
            )
            for r in rows
        ]


def plain(text):
    return re.sub(r"[^A-Z0-9]", "", text.upper())


def gene_names(connection):
    """Map each unambiguous gene name, without punctuation, to its symbol."""
    symbols = {}
    # An exact spelling wins when two symbols differ only by punctuation.
    for (symbol,) in connection.execute(
        """SELECT DISTINCT symbol FROM genes WHERE symbol IS NOT NULL AND symbol NOT LIKE 'ENSG%'
           ORDER BY regexp_matches(symbol, '[^A-Z0-9]'), symbol"""
    ).fetchall():
        symbols.setdefault(plain(symbol), symbol)
    found = defaultdict(set)
    for alias, symbol in connection.execute(
        "SELECT alias, symbol FROM aliases JOIN genes USING (gene_id)"
    ).fetchall():
        found[plain(alias)].add(symbol)
    names = {
        a: next(iter(s)) for a, s in found.items() if len(s) == 1 and len(a) >= 3
    }
    names.update(symbols)
    names.update(COMMON)
    return {name: s for name, s in names.items() if name not in WORDS and len(name) >= 3}


def lost_gene(label, names):
    """Return the one gene a label says was removed or reduced, if it is clear."""
    if NOT_LOSS.search(label) or COMBINATION.search(label):
        return None
    target = ENCODE_TARGET.fullmatch(label)
    if target:
        return names.get(plain(target[1]))
    has_loss = bool(LOSS.search(label))
    genes = set()
    for token in re.split(r"[\s,;:()\[\]/_|]+", label):
        token = re.sub(r"^anti-", "", token.strip(".#'\""), flags=re.I)
        bare = REAGENT.sub("", token)
        reagent = bare != token
        # The whole word comes first, so SIRT1 is not read as an siRNA against RT1.
        for part in (token, bare, re.sub(r"[-.]\d+$", "", bare)):
            symbol = names.get(plain(part))
            if symbol and (has_loss or (reagent and part != token)):
                genes.add(symbol)
                break
    return genes.pop() if len(genes) == 1 else None


def other_assay(title):
    """Whether a study title names an assay that cannot support a splicing topic."""
    title = title or ""
    return bool(
        NEVER.search(title)
        or (OTHER_ASSAY.search(title) and not WITH_RNASEQ.search(title))
    )


def loss_label(gene):
    return f"{gene} ({FAMILIAR[gene]}) loss" if gene in FAMILIAR else f"{gene} loss"


def _leftover(label):
    """Words that describe neither the perturbation nor its control."""
    text = LOSS_CONTROL.sub(" ", LOSS.sub(" ", CONTROL.sub(" ", label.lower())))
    return set(re.findall(r"[a-z0-9.]+", text))


def _orientations(row):
    cid, study, a, b, na, nb = row
    yield cid, study, 1, a, b, na, nb
    yield cid, study, -1, b, a, nb, na


def match(rows, entries, names):
    """Assign comparisons to topics from labels alone."""
    members = []
    for row in rows:
        if not row[2] or not row[3] or min(row[4] or 0, row[5] or 0) < MIN_UNITS:
            continue
        for cid, study, sign, case, control, n_case, n_control in _orientations(row):
            is_control = bool(CONTROL.search(control)) and not CONTROL.search(case)
            transfected = re.search(r"sirna|shrna|sgrna", control, re.I) and not re.search(
                r"\bsi|\bsh|sgrna|sirna|shrna", case, re.I
            )
            for e in entries if is_control and not transfected else ():
                if not e.case.search(case) or (e.exclude and e.exclude.search(case)):
                    continue
                if e.control_exclude and e.control_exclude.search(control):
                    continue
                if e.kind != "disease" and COMBINATION.search(case):
                    continue
                # Adjacent tissue names the tumour, but a drug must be absent from its control.
                if e.case.search(control) and e.topic not in ("tumor", "hiv", "psoriasis", "crohn"):
                    continue
                members.append(
                    Member(e.topic, e.kind, e.label, study, cid, sign, case, control,
                           n_case, n_control, 0)
                )
            gene = lost_gene(case, names)
            if gene and LOSS_CONTROL.search(control) and lost_gene(control, names) is None:
                extra = _leftover(case) ^ _leftover(control)
                extra = {w for w in extra if names.get(plain(REAGENT.sub("", w))) != gene}
                members.append(
                    Member(f"loss_{gene}", "gene", loss_label(gene), study, cid, sign, case, control,
                           n_case, n_control, sum(not w.isdigit() for w in extra))
                )
    return members


def add_reviewed(members, rows, path=ADDITIONS):
    """Add comparisons whose labels need a reader, each with its written reason."""
    known = {m.topic: m for m in reversed(members)}
    added = []
    with open(path, encoding="utf-8", newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            for row in rows:
                for cid, study, sign, case, control, n_case, n_control in _orientations(row):
                    if (study, case, control) == (r["study"], r["case_label"], r["control_label"]):
                        like = known[r["topic"]]
                        added.append(
                            Member(like.topic, like.kind, like.label, study, cid, sign, case,
                                   control, n_case, n_control, 0, r["reason"])
                        )
    return members + added


def _accession(study):
    found = re.fullmatch(r"([A-Z]+)(\d+)", study)
    return (found[1], int(found[2])) if found else (study, 0)


def choose(members):
    """Keep one comparison per study and one study per nearby deposit."""
    topics = defaultdict(dict)
    for m in members:
        key = (m.mismatch, -min(m.n_case, m.n_control), -(m.n_case + m.n_control), m.cid)
        best = topics[m.topic].get(m.study)
        if best is None or key < best[0]:
            topics[m.topic][m.study] = (key, m)
    chosen = {}
    for topic, studies in topics.items():
        kept = []
        for key, m in sorted(studies.values(), key=lambda x: (x[0][1:], x[0][0])):
            prefix, number = _accession(m.study)
            near = any(
                _accession(k.study)[0] == prefix and abs(_accession(k.study)[1] - number) <= NEARBY
                for k in kept
            )
            if not near or not number:
                kept.append(m)
        if len(kept) >= MIN_STUDIES:
            chosen[topic] = sorted(kept, key=lambda m: m.study)
    return chosen


def shared_samples(connection, chosen, registry):
    """List samples that two studies of one topic have in common."""
    pairs = [(t, m.study, m.cid) for t, ms in chosen.items() for m in ms]
    connection.execute("CREATE OR REPLACE TEMP TABLE topic_cid(topic VARCHAR, study VARCHAR, cid INTEGER)")
    connection.executemany("INSERT INTO topic_cid VALUES (?,?,?)", pairs)
    return connection.execute(
        """SELECT topic, sample_id, list(DISTINCT t.study ORDER BY t.study)
           FROM topic_cid t JOIN read_parquet(?) c USING (cid)
           JOIN read_parquet(?) m ON m.gid IN (c.ga, c.gb) JOIN read_parquet(?) r USING (rid)
           WHERE coalesce(sample_id,'')<>'' GROUP BY ALL HAVING count(DISTINCT t.study)>1""",
        [str(registry / f"{n}.parquet") for n in ("comparisons", "members", "runs")],
    ).fetchall()


PARTS_SQL = """
WITH effects AS (
    SELECT 'donor' AS kind, * FROM read_parquet('{numeric}/donor_effects.parquet')
    UNION ALL SELECT 'acceptor', * FROM read_parquet('{numeric}/acceptor_effects.parquet')
), oriented AS (
    SELECT t.topic, t.position, e.kind, e.jid, e.site, (e.usage_a - e.usage_b) * t.sign AS delta,
           if(t.sign > 0, e.usage_a, e.usage_b) AS usage_case,
           if(t.sign > 0, e.usage_b, e.usage_a) AS usage_control
    FROM effects e JOIN chosen t USING (cid) WHERE least(e.n_a, e.n_b) >= {units}
), changed AS (
    SELECT *, count(*) FILTER (abs(delta) >= {change} - 1e-9)
                  OVER (PARTITION BY topic, kind, jid, site) AS changes
    FROM oriented QUALIFY changes >= 2
)
SELECT c.topic, c.kind, c.jid, c.site, max(c.changes)::INTEGER AS changes, j.chrom, j.lo, j.hi,
       j.strand, j.known, list(c.position ORDER BY c.position) AS positions,
       list(round(c.delta, 4)::FLOAT ORDER BY c.position) AS deltas,
       list(round(c.usage_case, 4)::FLOAT ORDER BY c.position) AS usage_case,
       list(round(c.usage_control, 4)::FLOAT ORDER BY c.position) AS usage_control
FROM changed c JOIN read_parquet('{numeric}/junctions.parquet') j USING (jid)
WHERE j.strand IN ('+', '-') AND j.chrom <> 'chrM'
GROUP BY ALL
"""


def agreement_odds(changed, rises):
    """Chance that studies agree when each picks a direction independently.

    ``changed`` marks the studies in which each junction changed, and ``rises`` is each study's
    own share of rises, so a study with mostly rises does not look like agreement.
    """
    rows, studies = changed.shape
    total = changed.sum(1)
    result = np.zeros(rows)
    # Exact for few studies. Larger sets use their mean share of rises.
    small = total <= 12
    ways = np.zeros((int(small.sum()), 13))
    ways[:, 0] = 1
    subset = changed[small]
    for s in range(studies):
        use = subset[:, s]
        if use.any():
            up = np.zeros((int(use.sum()), 13))
            up[:, 1:] = ways[use, :-1] * rises[s]
            ways[use] = up + ways[use] * (1 - rises[s])
    counts = np.arange(13)
    t = total[small][:, None]
    result[small] = np.where(agrees(counts, t - counts) & (counts <= t), ways, 0).sum(1)
    if (~small).any():
        mean = (changed[~small] * rises).sum(1) / total[~small]
        keys = np.stack([total[~small], np.round(mean, 2) * 100], 1).astype(int)
        values, back = np.unique(keys, axis=0, return_inverse=True)
        table = np.array([_binomial_agreement(n, p / 100) for n, p in values])
        result[~small] = table[back.reshape(-1)]
    return result


def agrees(up, down):
    """One study may disagree for every five that agree."""
    return np.minimum(up, down) * 5 <= np.maximum(up, down)


def _binomial_agreement(n, p):
    from math import comb

    p = min(max(p, 0.01), 0.99)
    return sum(comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(n + 1) if agrees(i, n - i))


def score(deltas):
    """Rank junction views by agreement and estimate how many agree by chance.

    ``deltas`` holds one signed change per study. NaN means that no change was stored: the study
    has too few samples, or its change is below the 5 points that the release keeps.
    A junction in which studies disagree cannot be a shared effect, so those junctions show how
    often a pattern of the same size and study count agrees by luck.
    """
    changed = np.abs(np.nan_to_num(deltas)) >= CHANGE - 1e-9
    up = (changed & (np.nan_to_num(deltas) > 0)).sum(1)
    total = changed.sum(1)
    down = total - up
    same = agrees(up, down)
    rises = np.array(
        [
            (1 + (deltas[changed[:, s], s] > 0).sum()) / (2 + changed[:, s].sum())
            for s in range(deltas.shape[1])
        ]
    )
    luck = np.clip(agreement_odds(changed, rises), 0, 1 - 1e-9)
    size = np.where(changed, np.abs(np.nan_to_num(deltas)), 0).sum(1) / total
    chance = np.ones(len(deltas))
    for count in np.unique(total):
        rows = np.flatnonzero(total == count)
        rows = rows[np.argsort(-size[rows], kind="stable")]
        odds = luck[rows] / (1 - luck[rows])
        false = np.cumsum(np.where(same[rows], 0, odds)) + odds.min()
        rate = np.minimum(1, false / np.maximum(1, np.cumsum(same[rows])))
        chance[rows] = np.minimum.accumulate(rate[::-1])[::-1]
    return dict(up=up, down=down, same=same, size=size, chance=chance, net=np.abs(up - down))


MEMBER_COLUMNS = (
    "topic", "position", "study", "cid", "sign", "case_label", "control_label", "n_case",
    "n_control", "review",
)


def _extract(numeric, members, output, threads, memory):
    with duckdb.connect(config={"threads": threads, "memory_limit": memory}) as c:
        c.execute("SET enable_progress_bar=false")
        c.execute(
            """CREATE TEMP TABLE chosen AS SELECT topic, position::INTEGER AS position,
               cid::UINTEGER AS cid, sign FROM read_parquet(?)""",
            [str(members)],
        )
        query = PARTS_SQL.format(numeric=numeric, units=MIN_UNITS, change=CHANGE)
        c.execute(f"COPY ({query}) TO '{output}' (FORMAT PARQUET, COMPRESSION ZSTD)")


def _rank(records, studies):
    """Score one topic and keep the better-supported splice-site view of each junction."""
    deltas = np.full((len(records), studies), np.nan)
    for i, record in enumerate(records):
        deltas[i, record[7]] = record[8]
    s = score(deltas)
    kept, seen = [], set()
    for i in np.lexsort((-s["size"], -s["net"])):
        junction = records[i][2:6]
        if s["same"][i] and s["chance"][i] <= MAX_CHANCE and junction not in seen:
            seen.add(junction)
            rising = bool(s["up"][i] > s["down"][i])
            kept.append(
                (*junction, records[i][6], records[i][0], len(kept) + 1, rising,
                 int(max(s["up"][i], s["down"][i])), int(min(s["up"][i], s["down"][i])),
                 round(float(s["size"][i]), 4), round(float(s["chance"][i]), 4),
                 *(list(x) for x in records[i][7:11]))
            )
    return kept


def build(root, catalog, workers=6, threads=6, memory="24GB"):
    """Write the topic index, its studies and its junctions into a staged release."""
    require_staging(root)
    web = root / "web"
    with duckdb.connect(str(catalog), read_only=True) as source:
        names = gene_names(source)
        aliases = defaultdict(list)
        for symbol, alias in source.execute(
            "SELECT symbol, alias FROM genes JOIN aliases USING (gene_id) ORDER BY 1, 2"
        ).fetchall():
            aliases[symbol].append(alias)
        excluded = {
            study: title
            for study, title in source.execute("SELECT study, title FROM studies").fetchall()
            if other_assay(title)
        }
    c = duckdb.connect(config={"threads": threads * 2, "memory_limit": memory})
    c.execute("SET enable_progress_bar=false")
    comparisons = c.execute(
        """SELECT cid, study, arm_a, arm_b, n_a_units, n_b_units FROM read_parquet(?)
           WHERE strategy='bulk' ORDER BY cid""",
        [str(root / "comparisons.parquet")],
    ).fetchall()
    comparisons = [row for row in comparisons if row[1] not in excluded]
    chosen = choose(add_reviewed(match(comparisons, vocabulary(), names), comparisons))
    shared = shared_samples(c, chosen, root / "registry")
    if shared:
        raise ValueError(f"Studies of one topic share samples: {shared[:3]}")
    c.execute(
        """CREATE TEMP TABLE members(topic VARCHAR, position INTEGER, study VARCHAR, cid INTEGER,
           sign INTEGER, case_label VARCHAR, control_label VARCHAR, n_case INTEGER,
           n_control INTEGER, review VARCHAR)"""
    )
    c.executemany(
        f"INSERT INTO members VALUES ({','.join('?' * len(MEMBER_COLUMNS))})",
        [
            (t, i, m.study, m.cid, m.sign, m.case_label, m.control_label, m.n_case, m.n_control,
             m.review)
            for t, ms in chosen.items() for i, m in enumerate(ms)
        ],
    )
    with TemporaryDirectory(dir=root) as scratch:
        scratch = Path(scratch)
        members = scratch / "members.parquet"
        c.execute(f"COPY members TO '{members}' (FORMAT PARQUET)")
        parts = sorted(p.name for p in (root / "numeric").iterdir() if p.is_dir())
        with ProcessPoolExecutor(workers, get_context("spawn")) as pool:
            jobs = [
                pool.submit(_extract, root / "numeric" / p, members, scratch / f"part_{p}.parquet",
                            threads, memory)
                for p in parts
            ]
            for job in jobs:
                job.result()
        c.execute(
            """CREATE TEMP TABLE found(topic VARCHAR, chrom VARCHAR, lo UINTEGER, hi UINTEGER,
               strand VARCHAR, known BOOLEAN, site VARCHAR, place INTEGER, rising BOOLEAN,
               agree INTEGER, opposite INTEGER, size DOUBLE, chance DOUBLE,
               positions INTEGER[], deltas FLOAT[], usage_case FLOAT[], usage_control FLOAT[])"""
        )
        audit = {}
        for topic, ms in chosen.items():
            records = c.execute(
                """SELECT kind, jid, chrom, lo, hi, strand, known, positions, deltas, usage_case,
                   usage_control FROM read_parquet(?) WHERE topic=? ORDER BY chrom, lo, hi, strand, kind""",
                [str(scratch / "part_*.parquet"), topic],
            ).fetchall()
            ranked = _rank(records, len(ms)) if records else []
            audit[topic] = dict(studies=len(ms), views=len(records), listed=len(ranked))
            if ranked:
                import pyarrow as pa

                columns = [d[0] for d in c.execute("FROM found LIMIT 0").description][1:]
                table = pa.table({n: list(v) for n, v in zip(columns, zip(*ranked))})
                c.register("ranked", table)
                c.execute("INSERT INTO found SELECT ?, * FROM ranked", [topic])
                c.unregister("ranked")
        c.execute(
            f"""CREATE TEMP TABLE named AS SELECT f.*, r.symbol,
                coalesce(regexp_matches(r.symbol, '{COPIES}'), false) AS copies FROM found f
                LEFT JOIN read_parquet('{web}/region/*.parquet', hive_partitioning=false) r
                USING (chrom, lo, hi, strand)"""
        )
        labels = [
            (t, ms[0].kind, ms[0].label, len(ms),
             " ".join(aliases[t.removeprefix("loss_")]) if ms[0].kind == "gene" else "")
            for t, ms in chosen.items()
        ]
        c.execute(
            "CREATE TEMP TABLE labels(topic VARCHAR, kind VARCHAR, label VARCHAR, studies INTEGER, aliases VARCHAR)"
        )
        c.executemany("INSERT INTO labels VALUES (?,?,?,?,?)", labels)
        genes = """(SELECT list(symbol ORDER BY best)[:5] FROM (SELECT symbol, min(place) AS best
                    FROM named n WHERE n.topic=l.topic AND symbol IS NOT NULL
                    AND NOT starts_with(symbol, 'ENSG') AND NOT copies {} GROUP BY symbol ORDER BY best LIMIT 5))"""
        outputs = {
            "topics": f"""SELECT l.*, count(DISTINCT n.symbol) AS genes, count(n.lo) AS junctions,
                count(n.lo) FILTER (NOT n.known) AS novel, {genes.format("")} AS top_genes,
                {genes.format("AND NOT known")} AS top_novel
                FROM labels l LEFT JOIN named n USING (topic) GROUP BY ALL ORDER BY kind, label""",
            "topic_members": "SELECT * FROM members ORDER BY topic, position",
            "topic_junctions": "SELECT * FROM named ORDER BY topic, place",
        }
        for name, query in outputs.items():
            partial = scratch / f"{name}.parquet"
            c.execute(f"COPY ({query}) TO '{partial}' (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 8192)")
        for name in outputs:
            (scratch / f"{name}.parquet").replace(web / f"{name}.parquet")
    c.close()
    (root / "topics.json").write_text(json.dumps(audit, indent=1, sort_keys=True) + "\n")
    return audit


def cover(root, raw, scratch, workers=4, threads=12, memory="60GB"):
    """Add the studies with little or no change to every listed junction.

    The release stores only larger changes, so the build cannot tell a small change from too few
    reads. This recounts the listed junctions and adds ``covered``, the studies with enough reads.
    """
    from .diseases import count_sets

    require_staging(root)
    web = root / "web"
    c = duckdb.connect(config={"threads": threads, "memory_limit": memory})
    c.execute("SET enable_progress_bar=false")
    rows = c.execute(
        """SELECT topic, position, sign, if(side='a', ga, gb), side='a',
             list(DISTINCT struct_pack(k := CASE unit WHEN 'sample' THEN coalesce(sample_id, run)
               WHEN 'donor' THEN analysis_donor WHEN 'cell_line' THEN cell_line ELSE rid::VARCHAR END, rid))
           FROM read_parquet(?) JOIN read_parquet(?) c USING (cid) CROSS JOIN (VALUES ('a'),('b')) s(side)
           JOIN read_parquet(?) m ON m.gid=if(side='a', ga, gb) JOIN read_parquet(?) r USING (rid)
           WHERE junction_count>0 GROUP BY ALL ORDER BY 1, 2, 5""",
        [str(web / "topic_members.parquet"),
         *(str(root / "registry" / f"{n}.parquet") for n in ("comparisons", "members", "runs"))],
    ).fetchall()
    groups = {t: i for i, t in enumerate(sorted({r[0] for r in rows}))}
    uids, units, sets = {}, [], []
    for topic, position, sign, _, first, members in rows:
        people = defaultdict(list)
        for m in members:
            if m["k"] is not None:
                people[m["k"]].append(m["rid"])
        for key in sorted(people):
            runs = tuple(sorted(people[key]))
            if runs not in uids:
                uids[runs] = len(uids)
                units.extend((uids[runs], rid) for rid in runs)
            sets.append((groups[topic], groups[topic] * 1000 + position, position, first == (sign > 0), uids[runs]))
    scratch.mkdir(parents=True, exist_ok=True)
    c.execute("CREATE TABLE names(topic VARCHAR, grp INTEGER)")
    c.executemany("INSERT INTO names VALUES (?,?)", list(groups.items()))
    c.execute(f"CREATE TABLE listed AS SELECT * FROM read_parquet('{web}/topic_junctions.parquet')")
    wanted = scratch / "wanted.parquet"
    c.execute(
        f"COPY (SELECT DISTINCT grp, chrom, lo, hi, strand FROM listed JOIN names USING (topic)) TO '{wanted}' (FORMAT PARQUET)"
    )
    count_sets(raw, root, scratch, units, sets, workers, threads, memory, wanted=wanted)
    c.execute(
        f"""CREATE TABLE full_list AS SELECT l.* REPLACE (
              coalesce(p.positions, l.positions) AS positions,
              coalesce(list_transform(p.deltas, lambda x: round(x,4)::FLOAT), l.deltas) AS deltas,
              coalesce(list_transform(p.usage_case, lambda x: round(x,4)::FLOAT), l.usage_case) AS usage_case,
              coalesce(list_transform(p.usage_control, lambda x: round(x,4)::FLOAT), l.usage_control) AS usage_control),
              len(coalesce(p.positions, l.positions))::INTEGER AS covered, l.positions AS old_p, l.deltas AS old_d
            FROM listed l JOIN names USING (topic)
            LEFT JOIN read_parquet('{scratch}/part_*.parquet') p USING (grp, chrom, lo, hi, strand, site)"""
    )
    # Every stored change must come back from the reads, or the recount is not the same comparison.
    # Paired donors are averaged differently in the release, so they are left out of the check.
    wrong = c.execute(
        """WITH old AS (SELECT topic, chrom, lo, hi, strand, site, unnest(old_p) AS position, unnest(old_d) AS d FROM full_list),
             new AS (SELECT topic, chrom, lo, hi, strand, site, unnest(positions) AS position, unnest(deltas) AS d FROM full_list)
           SELECT count(*), count(*) FILTER (new.d IS NULL OR abs(new.d-old.d)>0.0002)
           FROM old LEFT JOIN new USING (topic, chrom, lo, hi, strand, site, position)
           WHERE (topic, position) NOT IN (SELECT (topic, position) FROM read_parquet(?)
             JOIN read_parquet(?) USING (cid) WHERE method='paired')""",
        [str(web / "topic_members.parquet"), str(root / "registry/comparisons.parquet")],
    ).fetchone()
    added = c.execute("SELECT count(*), count(*) FILTER (covered>len(old_p)) FROM full_list").fetchone()
    if wrong[1]:
        raise ValueError(f"{wrong[1]} of {wrong[0]} stored changes differ from the recount")
    partial = scratch / "topic_junctions.parquet"
    c.execute(
        f"""COPY (SELECT * EXCLUDE (old_p, old_d) FROM full_list ORDER BY topic, place)
            TO '{partial}' (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 8192)"""
    )
    c.close()
    partial.replace(web / "topic_junctions.parquet")
    return dict(checked=wrong[0], listed=added[0], with_more_studies=added[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="staged release directory")
    parser.add_argument("catalog", type=Path, help="reference catalog with gene names")
    parser.add_argument("--reads", type=Path, help="raw count folder, to add studies with little change")
    arguments = parser.parse_args()
    audit = build(arguments.root, arguments.catalog)
    print(f"{len(audit)} topics, {sum(t['listed'] for t in audit.values()):,} junctions")
    if arguments.reads:
        with TemporaryDirectory(dir=arguments.root) as scratch:
            print(cover(arguments.root, arguments.reads, Path(scratch)))


if __name__ == "__main__":
    main()
