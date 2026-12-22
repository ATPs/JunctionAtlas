"""Find junctions whose usage changes in the same direction across studies of one disease.

The studies in data/diseases.tsv were chosen by reading labels, titles and sample details. A few were
removed later, when marker genes contradicted their labels. Studies are pooled only within one tissue group, so blood is never averaged
with brain, or cultured cells with patient tissue. Every covered study is recounted from the reads,
including those without a change.
"""

import argparse
import csv
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from multiprocessing import get_context
from pathlib import Path
import tomllib
from typing import NamedTuple

import duckdb
import numpy as np

from . import require_staging
from .ingest import DATASETS, PARTS

STUDIES = Path(__file__).with_name("data") / "diseases.tsv"
MIN_UNITS = 3  # People or samples with enough reads in each arm of a study.
MIN_DEPTH = 10  # Reads at the splice site before a sample counts.
CHANGE = 0.05  # Smallest average change that is listed.
AGREE = 0.75  # Share of covered studies that must change in the leading direction.
FLOOR = 0.02  # Smallest standard error, so near-identical samples cannot dominate.
MAX_CHANCE = 0.10
FLIPS = 60
# Antibody and T-cell receptor genes are rearranged in immune cells, which looks like splicing.
REARRANGED = (
    ("chr14", 105586437, 106879844), ("chr2", 88857361, 90235368), ("chr22", 22026076, 22922913),
    ("chr14", 21621904, 22552132), ("chr7", 142299011, 142813287), ("chr7", 38240024, 38368055),
)


class Arm(NamedTuple):
    disease: str
    group: str
    row: int
    case: bool
    units: list  # One tuple of run numbers per person or sample.
    counted: str


def studies(path=STUDIES):
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def _by_unit(runs, details, kind):
    units = defaultdict(list)
    for rid in runs:
        sample, donor = details[rid]
        units[donor if kind == "people" else sample].append(rid)
    return units


def arms(connection, registry, table):
    """Resolve each used row to the runs of both arms. People count once when they are recorded."""
    used = [r for r in table if r["group"]]
    names = sorted({r["study"] for r in used})
    runs, details = defaultdict(set), {}
    for study, field, label, rid, sample, donor in connection.execute(
        f"""SELECT g.study, g.field, lower(g.label), rid, coalesce(sample_id, run), analysis_donor
            FROM read_parquet('{registry}/groups.parquet') g
            JOIN read_parquet('{registry}/members.parquet') USING (gid)
            JOIN read_parquet('{registry}/runs.parquet') r USING (rid)
            WHERE g.strategy='bulk' AND junction_count>0 AND g.study IN (SELECT unnest(?))""",
        [names],
    ).fetchall():
        runs[study, field, label].add(rid)
        details[rid] = (sample, donor)
    output = []
    for row, r in enumerate(used):
        def group(label):
            found = runs.get((r["study"], r["field"], label.lower()))
            if not found:
                raise ValueError(f"No runs for {r['study']} {r['field']}={label}")
            return found

        case, control = group(r["case_label"]), group(r["control_label"])
        if r["only"]:
            field, label = r["only"].split(":", 1)
            subset = runs[r["study"], field, label.lower()]
            case = case & subset
            if r["only_arm"] != "case":
                control = control & subset
        if case & control:
            raise ValueError(f"{r['study']} has runs in both arms")
        people = [{details[x][1] for x in arm} for arm in (case, control)]
        recorded = all(None not in p and len(p) >= MIN_UNITS for p in people)
        kind = "people" if recorded else "samples"
        sides = [_by_unit(arm, details, kind) for arm in (case, control)]
        if r["study"].startswith("TCGA-"):
            # Tumors are compared with normal tissue of the same people when possible.
            both = sides[0].keys() & sides[1].keys()
            if len(both) >= MIN_UNITS:
                sides = [{k: side[k] for k in both} for side in sides]
        if min(map(len, sides)) < MIN_UNITS:
            raise ValueError(f"{r['study']} has {[len(s) for s in sides]} {kind}")
        for is_case, side in zip((True, False), sides):
            units = [tuple(sorted(side[k])) for k in sorted(side)]
            output.append(Arm(r["disease"], r["group"], row, is_case, units, kind))
    return used, output


SITES = {"donor": "if(strand='+',lo,hi)", "acceptor": "if(strand='+',hi,lo)"}


def recount(raw, root, part, units, sets, output, threads, memory, wanted=None):
    """Write per-study usage changes for one chromosome.

    ``units`` lists (uid, rid) and ``sets`` lists (grp, row, position, is_case, uid). ``wanted`` names
    the junctions of each group. Without it, every junction with enough support is tested.
    """
    with duckdb.connect(config={"threads": threads, "memory_limit": memory}) as c:
        c.execute("SET enable_progress_bar=false")
        q = c.execute
        q(f"CREATE TABLE unit AS FROM read_parquet('{units}')")
        q(f"CREATE TABLE sets AS FROM read_parquet('{sets}')")
        q("CREATE TABLE obs(jid UINTEGER, uid INTEGER, x UINTEGER)")
        for source, dataset in enumerate(DATASETS):
            q(
                f"""CREATE OR REPLACE TEMP TABLE rail AS SELECT rail_id, uid FROM unit
                    JOIN read_parquet('{root}/registry/runs.parquet') USING (rid) WHERE dataset='{dataset}'"""
            )
            if not q("SELECT count(*) FROM rail").fetchone()[0]:
                continue
            reads = f"{raw}/{dataset}/junction_reads/junction_reads_{part}_*.parquet"
            q(
                f"""INSERT INTO obs SELECT jid, uid, sum(reads)::UINTEGER FROM (
                      SELECT snaptron_id AS sid, uid, reads
                      FROM read_parquet('{reads}', union_by_name=true) JOIN rail USING (rail_id))
                    JOIN (SELECT sid, jid FROM read_parquet('{root}/base/{part}/map.parquet')
                          WHERE src={source}) USING (sid) GROUP BY ALL"""
            )
        q(
            f"""CREATE TABLE place AS SELECT jid, dense_rank() OVER (ORDER BY chrom, strand, {SITES['donor']}) AS donor,
                  dense_rank() OVER (ORDER BY chrom, strand, {SITES['acceptor']}) AS acceptor
                FROM read_parquet('{root}/numeric/{part}/junctions.parquet')
                WHERE strand IN ('+','-') AND chrom<>'chrM' AND jid IN (SELECT jid FROM obs)"""
        )
        # A junction is tested in a tissue group when three people or samples there have four reads.
        q(
            """CREATE TABLE focal AS SELECT grp, jid FROM obs JOIN sets USING (uid) WHERE x>=4
               GROUP BY grp, jid HAVING count(DISTINCT uid)>=3"""
            if wanted is None
            else f"""CREATE TABLE focal AS SELECT DISTINCT grp, jid FROM read_parquet('{wanted}')
                     JOIN read_parquet('{root}/numeric/{part}/junctions.parquet') USING (chrom,lo,hi,strand)"""
        )
        q("CREATE TABLE member AS SELECT DISTINCT row, is_case, uid FROM sets")
        q("CREATE TABLE study AS SELECT DISTINCT grp, row, position FROM sets")
        parts = []
        for role in SITES:
            q(
                f"""CREATE OR REPLACE TEMP TABLE site AS SELECT DISTINCT grp, {role} AS site FROM focal
                    JOIN place USING (jid) GROUP BY grp, {role} HAVING count(*)>{int(wanted is None)}"""
            )
            q(
                f"""CREATE OR REPLACE TEMP TABLE depth AS SELECT {role} AS site, uid, sum(x) AS depth
                    FROM obs JOIN place USING (jid) WHERE {role} IN (SELECT site FROM site)
                    GROUP BY ALL HAVING sum(x)>={MIN_DEPTH}"""
            )
            q(
                """CREATE OR REPLACE TEMP TABLE cover AS SELECT * FROM (
                     SELECT site, row, count(*) FILTER (is_case) AS n1, count(*) FILTER (NOT is_case) AS n0
                     FROM depth JOIN member USING (uid) GROUP BY ALL)
                   WHERE least(n1,n0)>="""
                + str(MIN_UNITS)
            )
            q(
                f"""CREATE OR REPLACE TEMP TABLE used AS
                    SELECT jid, row, sum(y) FILTER (is_case) AS s1, sum(y*y) FILTER (is_case) AS q1,
                           sum(y) FILTER (NOT is_case) AS s0, sum(y*y) FILTER (NOT is_case) AS q0
                    FROM (SELECT o.jid, o.uid, o.x/d.depth AS y FROM obs o JOIN place p USING (jid)
                          JOIN depth d ON d.site=p.{role} AND d.uid=o.uid
                          WHERE o.jid IN (SELECT jid FROM focal)) JOIN member USING (uid) GROUP BY ALL"""
            )
            parts.append(f"""SELECT '{role}' AS site, * FROM r_{role}""")
            q(
                f"""CREATE TABLE r_{role} AS WITH a AS (
                      SELECT f.grp, f.jid, t.position, c.n1, c.n0,
                             coalesce(s1,0)/n1 AS u1, coalesce(s0,0)/n0 AS u0,
                             greatest(coalesce(q1,0)-coalesce(s1,0)^2/n1,0)/(n1-1)/n1 AS v1,
                             greatest(coalesce(q0,0)-coalesce(s0,0)^2/n0,0)/(n0-1)/n0 AS v0
                      FROM focal f JOIN place p USING (jid) JOIN site s ON s.grp=f.grp AND s.site=p.{role}
                      JOIN study t ON t.grp=f.grp JOIN cover c ON c.site=p.{role} AND c.row=t.row
                      LEFT JOIN used u ON u.jid=f.jid AND u.row=t.row)
                    SELECT grp, jid, list(position ORDER BY position) AS positions,
                           list((u1-u0)::FLOAT ORDER BY position) AS deltas,
                           list(sqrt(v1+v0)::FLOAT ORDER BY position) AS errors,
                           list(u1::FLOAT ORDER BY position) AS usage_case,
                           list(u0::FLOAT ORDER BY position) AS usage_control,
                           list(n1::INTEGER ORDER BY position) AS n_case,
                           list(n0::INTEGER ORDER BY position) AS n_control,
                           max(abs(u1-u0))>={CHANGE} AS changes
                    FROM a GROUP BY grp, jid HAVING count(*)>={2 if wanted is None else 1}"""
            )
        q(
            f"""COPY (SELECT r.*, chrom, lo, hi, strand, known FROM ({' UNION ALL '.join(parts)}) r
                      JOIN read_parquet('{root}/numeric/{part}/junctions.parquet') USING (jid)
                      ORDER BY grp, jid, site) TO '{output}' (FORMAT PARQUET, COMPRESSION ZSTD)"""
        )
    return part


def pool(deltas, errors):
    """Random-effects average of study changes, with a small-sample error that cannot shrink."""
    seen = ~np.isnan(deltas)
    d = np.nan_to_num(deltas)
    variance = np.where(seen, np.maximum(np.nan_to_num(errors), FLOOR) ** 2, 1)
    k = seen.sum(1)
    w = seen / variance
    total = w.sum(1)
    mean = (w * d).sum(1) / total
    spread = (w * (d - mean[:, None]) ** 2).sum(1)
    scale = total - (w**2).sum(1) / total
    between = np.maximum(0, (spread - (k - 1)) / np.maximum(scale, 1e-9))
    w = seen / (variance + between[:, None])
    total = w.sum(1)
    mean = (w * d).sum(1) / total
    adjusted = (w * (d - mean[:, None]) ** 2).sum(1) / (np.maximum(k - 1, 1) * total)
    return mean, np.sqrt(np.maximum(adjusted, 1 / total)), k


def strength(deltas, errors, needed):
    """Absolute z for junctions that meet the listing rules, and zero for the rest."""
    mean, error, k = pool(deltas, errors)
    same = (np.sign(np.nan_to_num(deltas)) == np.sign(mean)[:, None]) & ~np.isnan(deltas)
    passes = (np.abs(mean) >= CHANGE) & (same.sum(1) >= AGREE * k) & (k >= needed)
    return np.where(passes, np.abs(mean) / error, 0)


def flips(count, limit=FLIPS, seed=1):
    """Direction patterns that differ from the real one. Flipping every study changes nothing."""
    if count <= 7:
        return [np.array((1, *p)) for p in product((1, -1), repeat=count - 1)][1:]
    rng = np.random.default_rng(seed)
    found = {}
    while len(found) < limit:
        p = np.array((1, *rng.choice((1, -1), count - 1)))
        if (p < 0).any():
            found[tuple(p)] = p
    return list(found.values())


def lucky_strengths(deltas, errors, least):
    """Strengths after flipping whole studies, weighted to one expected set of junctions.

    A pattern that flips all or none of the studies that cover a junction leaves its result as it
    was, so that pattern says nothing about luck for that junction and is not counted.
    """
    seen = ~np.isnan(deltas)
    patterns = flips(deltas.shape[1])
    values = np.zeros((len(patterns), len(deltas)))
    differs = np.zeros(values.shape, bool)
    for i, p in enumerate(patterns):
        flipped = (seen & (p < 0)).sum(1)
        differs[i] = (flipped > 0) & (flipped < seen.sum(1))
        values[i] = np.where(differs[i], strength(deltas * p, errors, least), 0)
    return values, 1 / np.maximum(1, differs.sum(0))


def chance(observed, values, weights):
    """Share of the list at least this strong that random directions would produce."""
    result = np.ones(len(observed))
    order = np.argsort(-observed, kind="stable")
    order = order[observed[order] > 0]
    if not len(order):
        return result
    spread = np.broadcast_to(weights, values.shape)
    hit = values > 0
    by_size = np.argsort(values[hit])
    lucky, share = values[hit][by_size], spread[hit][by_size]
    above = np.append(np.cumsum(share[::-1])[::-1], 0)
    strongest = observed[order]
    # One more lucky junction than seen, so that a short list is never called certain.
    expected = above[np.searchsorted(lucky, strongest, "left")] + 1 / max(1, len(values))
    listed = np.searchsorted(-strongest, -strongest, "right")
    rate = np.minimum(1, expected / listed)
    result[order] = np.minimum.accumulate(rate[::-1])[::-1]
    return result


def needed(count):
    """Studies that must have enough reads: at least half, and never fewer than two."""
    return max(2, (count + 1) // 2)


def weight(mean, agree, covered):
    """Order of a list: large changes, then agreement, then more studies (up to six)."""
    return np.abs(mean) * agree / covered * np.minimum(covered, 6)


def rank(rows, count):
    """Score one tissue group. Rows are dicts from recount, with one entry per covered study."""
    deltas, errors = _matrix(rows, count)
    least = needed(count)
    observed = strength(deltas, errors, least)
    rates = np.ones(len(rows))
    known = np.array([bool(r["known"]) for r in rows])
    values, weights = lucky_strengths(deltas, errors, least)
    mean, error, k = pool(deltas, errors)
    # Two studies agree by luck far more often than three, so each kind has its own rate.
    for kind in (True, False):
        for pair in (True, False):
            pick = (known == kind) & ((k == 2) == pair)
            if pick.any():
                rates[pick] = chance(observed[pick], values[:, pick], weights[pick])
    smallest = np.abs(mean)
    if count > 2:
        for left in range(count):
            # Leaving a study out matters only where it was covered.
            rest = deltas.copy()
            rest[:, left] = np.nan
            enough = (~np.isnan(rest)).any(1) & ~np.isnan(deltas[:, left])
            if enough.any():
                part = pool(rest[enough], errors[enough])[0] * np.sign(mean[enough])
                smallest[enough] = np.minimum(smallest[enough], part)
    lead = np.nan_to_num(deltas) * np.sign(mean)[:, None]
    agree, opposite = (lead >= CHANGE).sum(1), (lead <= -CHANGE).sum(1)
    kept, seen = [], set()
    for i in np.argsort(-weight(mean, agree, k), kind="stable"):
        row = rows[i]
        key = (row["chrom"], row["lo"], row["hi"], row["strand"])
        if observed[i] <= 0 or rates[i] > MAX_CHANCE or key in seen:
            continue
        seen.add(key)
        kept.append(
            dict(
                row, place=len(kept) + 1, mean=round(float(mean[i]), 4), error=round(float(error[i]), 4),
                chance=round(float(rates[i]), 4), covered=int(k[i]),
                agree=int(agree[i]), opposite=int(opposite[i]),
                without_one=round(float(smallest[i]), 4),
            )
        )
    expected = float(((values > 0) * weights).sum())
    return kept, dict(tested=len(rows), candidates=int((observed > 0).sum()), candidates_by_chance=round(expected, 1))


def _matrix(rows, count):
    deltas = np.full((len(rows), count), np.nan)
    errors = deltas.copy()
    for i, row in enumerate(rows):
        deltas[i, row["positions"]] = row["deltas"]
        errors[i, row["positions"]] = row["errors"]
    return deltas, errors


def _read(scratch, where, values):
    with duckdb.connect(config={"threads": 4, "memory_limit": "16GB"}) as c:
        cursor = c.execute(
            f"""SELECT * FROM read_parquet('{scratch}/part_*.parquet') WHERE {where}
                ORDER BY chrom, lo, hi, strand, site""",
            values,
        )
        columns = [d[0] for d in cursor.description]
        return [dict(zip(columns, r)) for r in cursor.fetchall()]


def _ranked(scratch, number, count):
    rows = _read(scratch, "grp=? AND changes", [number])
    return rank(rows, count) if rows else ([], dict(tested=0))


def _elsewhere(scratch, number, count):
    """The result of every listed junction in one tissue group, whether or not it is listed there."""
    rows = _read(
        scratch,
        f"grp=? AND (chrom,lo,hi,strand) IN (SELECT (chrom,lo,hi,strand) FROM read_parquet('{scratch}/listed.parquet'))",
        [number],
    )
    if not rows:
        return []
    deltas, errors = _matrix(rows, count)
    mean, _, k = pool(deltas, errors)
    lead = np.nan_to_num(deltas) * np.sign(mean)[:, None]
    best = {}
    for i in np.lexsort((-np.abs(mean), -k)):
        r = rows[i]
        best.setdefault(
            (r["chrom"], r["lo"], r["hi"], r["strand"]),
            (number, r["site"], round(float(mean[i]), 4), int(k[i]),
             int((lead[i] >= CHANGE).sum()), int((lead[i] <= -CHANGE).sum())),
        )
    return [(*key, *value) for key, value in best.items()]


GROUPS = """CREATE TABLE disease_groups(grp INTEGER, disease VARCHAR, label VARCHAR, "group" VARCHAR,
    material VARCHAR, studies INTEGER, n_case INTEGER, n_control INTEGER, tested INTEGER,
    genes INTEGER, junctions INTEGER, novel INTEGER)"""
MEMBERS = """CREATE TABLE disease_studies(disease VARCHAR, "group" VARCHAR, position INTEGER, study VARCHAR,
    cid INTEGER, sign INTEGER, case_label VARCHAR, control_label VARCHAR, "only" VARCHAR,
    n_case INTEGER, n_control INTEGER, counted VARCHAR, note VARCHAR, title VARCHAR)"""
JUNCTIONS = """CREATE TABLE found(grp INTEGER, chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR,
    known BOOLEAN, site VARCHAR, place INTEGER, mean DOUBLE, error DOUBLE, chance DOUBLE, covered INTEGER,
    agree INTEGER, opposite INTEGER, without_one DOUBLE, positions INTEGER[], deltas FLOAT[],
    usage_case FLOAT[], usage_control FLOAT[], n_case INTEGER[], n_control INTEGER[])"""


def prepare(root, table_path=STUDIES):
    """Return the study rows, their arms, the tissue groups and the unit tables."""
    c = duckdb.connect(config={"threads": 8, "memory_limit": "16GB"})
    used, sides = arms(c, root / "registry", studies(table_path))
    groups, positions = {}, {}
    for row, r in enumerate(used):
        key = (r["disease"], r["group"])
        groups.setdefault(key, []).append(row)
        positions[row] = len(groups[key]) - 1
    numbers = {key: i for i, key in enumerate(groups)}
    uids, units, sets = {}, [], []
    for a in sides:
        for runs in a.units:
            uid = uids.setdefault(runs, len(uids))
            if len(uids) == uid + 1 and (not units or units[-1][0] != uid):
                units.extend((uid, rid) for rid in runs)
            sets.append((numbers[a.disease, a.group], a.row, positions[a.row], a.case, uid))
    return used, sides, groups, units, sets


def _write(connection, name, columns, rows, path):
    import pyarrow as pa

    table = pa.table({n: pa.array(v, t) for (n, t), v in zip(columns, zip(*rows))})
    connection.register(name, table)
    connection.execute(f"COPY {name} TO '{path}' (FORMAT PARQUET)")
    connection.unregister(name)


def count_sets(raw, root, scratch, units, sets, workers=4, threads=12, memory="60GB", parts=PARTS, wanted=None):
    """Recount every chromosome for the given people or samples and study arms."""
    import pyarrow as pa

    scratch.mkdir(parents=True, exist_ok=True)
    with duckdb.connect() as c:
        _write(c, "unit_table", [("uid", pa.int32()), ("rid", pa.int32())], units, scratch / "units.parquet")
        _write(
            c, "set_table",
            [("grp", pa.int32()), ("row", pa.int32()), ("position", pa.int32()),
             ("is_case", pa.bool_()), ("uid", pa.int32())],
            sets, scratch / "sets.parquet",
        )
    with ProcessPoolExecutor(workers, get_context("spawn")) as pool_:
        jobs = [
            pool_.submit(
                recount, raw, root, part, scratch / "units.parquet", scratch / "sets.parquet",
                scratch / f"part_{part}.parquet", threads, memory, wanted,
            )
            for part in parts
        ]
        for job in jobs:
            print(job.result(), "counted", flush=True)


def count_all(raw, root, scratch, workers=4, threads=12, memory="60GB", parts=PARTS, table=STUDIES):
    _, _, groups, units, sets = prepare(root, table)
    count_sets(raw, root, scratch, units, sets, workers, threads, memory, parts)
    return groups


def build(config, root, scratch, workers=4, threads=12, memory="60GB"):
    """Write the disease tables of a staged release."""
    require_staging(root)
    settings = tomllib.loads(config.read_text())
    raw, catalog = (config.parent / settings[k] for k in ("raw", "catalog"))
    count_all(raw, root, scratch, workers, threads, memory)
    return assemble(root, catalog, scratch)


def assemble(root, catalog, scratch):
    require_staging(root)
    import pyarrow as pa

    web = root / "web"
    table = studies()
    used, sides, groups, _, _ = prepare(root)
    sizes = {(a.row, a.case): (len(a.units), a.counted) for a in sides}
    c = duckdb.connect(config={"threads": 16, "memory_limit": "48GB"})
    c.execute("SET enable_progress_bar=false")
    c.execute(f"ATTACH '{catalog}' AS source (READ_ONLY)")
    titles = dict(c.execute("SELECT study, any_value(title) FROM source.studies GROUP BY study").fetchall())
    ids = {}
    for cid, study, a, b in c.execute(
        f"""SELECT cid, study, lower(label_a), lower(label_b) FROM read_parquet('{root}/comparisons.parquet')
            WHERE strategy='bulk' ORDER BY cid DESC"""
    ).fetchall():
        ids[study, a, b], ids[study, b, a] = (cid, 1), (cid, -1)
    for sql in (GROUPS, MEMBERS, JUNCTIONS):
        c.execute(sql)
    names = [d[0] for d in c.execute("FROM found LIMIT 0").description]
    audit = {}
    pool_ = ProcessPoolExecutor(10, get_context("spawn"))
    results = [pool_.submit(_ranked, scratch, i, len(rows)) for i, rows in enumerate(groups.values())]
    for number, ((disease, group), rows) in enumerate(groups.items()):
        kept, stats = results[number].result()
        audit[f"{disease} / {group}"] = dict(stats, studies=len(rows), listed=len(kept))
        if kept:
            c.register("kept", pa.table({n: [k[n] for k in kept] for n in names}))
            c.execute("INSERT INTO found SELECT * FROM kept")
            c.unregister("kept")
        first = used[rows[0]]
        c.execute(
            "INSERT INTO disease_groups VALUES (?,?,?,?,?,?,?,?,?,0,0,0)",
            [number, disease, first["label"], group, first["material"], len(rows),
             sum(sizes[r, True][0] for r in rows), sum(sizes[r, False][0] for r in rows), stats["tested"]],
        )
        for position, row in enumerate(rows):
            r = used[row]
            cid, sign = (None, None)
            if not r["only"]:
                cid, sign = ids.get((r["study"], r["case_label"].lower(), r["control_label"].lower()), (None, None))
            c.execute(
                f"INSERT INTO disease_studies VALUES ({','.join('?' * 14)})",
                [disease, group, position, r["study"], cid, sign, r["case_label"], r["control_label"],
                 r["only"].split(":", 1)[-1] or None, sizes[row, True][0], sizes[row, False][0],
                 sizes[row, True][1], r["note"] or None, titles.get(r["study"])],
            )
    for r in table:
        if not r["group"]:
            c.execute(
                f"INSERT INTO disease_studies VALUES ({','.join('?' * 14)})",
                [r["disease"], None, None, r["study"], None, None, None, None, None, None, None, None,
                 r["note"], titles.get(r["study"])],
            )
    c.execute(f"COPY (SELECT DISTINCT chrom, lo, hi, strand FROM found) TO '{scratch}/listed.parquet' (FORMAT PARQUET)")
    c.execute(
        """CREATE TABLE elsewhere(chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR, grp INTEGER,
           site VARCHAR, mean DOUBLE, covered INTEGER, agree INTEGER, opposite INTEGER)"""
    )
    names = [d[0] for d in c.execute("FROM elsewhere LIMIT 0").description]
    for job in [pool_.submit(_elsewhere, scratch, i, len(rows)) for i, rows in enumerate(groups.values())]:
        found = job.result()
        if found:
            c.register("rows", pa.table({n: list(v) for n, v in zip(names, zip(*found))}))
            c.execute("INSERT INTO elsewhere SELECT * FROM rows")
            c.unregister("rows")
    pool_.shutdown()
    from .topics import COPIES

    rearranged = " OR ".join(f"(chrom='{a}' AND lo>={b} AND hi<={e})" for a, b, e in REARRANGED)

    c.execute(
        f"""CREATE TABLE gtex AS SELECT chrom, lo, hi, strand, max(n) AS runs
            FROM read_parquet('{root}/base/*/map.parquet') WHERE src={DATASETS.index('gtexv2')}
            AND (chrom,lo,hi,strand) IN (SELECT (chrom,lo,hi,strand) FROM found) GROUP BY ALL"""
    )
    total = c.execute(
        f"SELECT count(*) FROM read_parquet('{root}/registry/runs.parquet') WHERE dataset='gtexv2' AND junction_count>0"
    ).fetchone()[0]
    c.execute(
        f"""CREATE TABLE disease_junctions AS SELECT d.disease, d."group", f.* EXCLUDE (grp), r.symbol,
              coalesce(regexp_matches(r.symbol, '{COPIES}'), false) AS copies,
              ({rearranged}) AS rearranged,
              coalesce(t.runs,0)/{total} AS gtex
            FROM found f JOIN disease_groups d USING (grp)
            LEFT JOIN read_parquet('{web}/region/*.parquet', hive_partitioning=false) r USING (chrom,lo,hi,strand)
            LEFT JOIN gtex t USING (chrom,lo,hi,strand)"""
    )
    # The junction at the same splice site that moves most in the other direction.
    c.execute(
        """CREATE TABLE other AS SELECT a.disease, a."group", a.place, max_by(b.lo||'-'||b.hi, abs(b.mean)) AS partner
           FROM disease_junctions a JOIN disease_junctions b ON a.disease=b.disease AND a."group"=b."group"
             AND a.chrom=b.chrom AND a.strand=b.strand AND sign(a.mean)<>sign(b.mean) AND a.site=b.site
             AND ((a.site='donor')=(a.strand='+') AND a.lo=b.lo OR (a.site='donor')<>(a.strand='+') AND a.hi=b.hi)
           GROUP BY ALL"""
    )
    c.execute(
        """UPDATE disease_groups d SET genes=s.genes, junctions=s.junctions, novel=s.novel FROM (
             SELECT disease, "group", count(DISTINCT symbol) AS genes, count(*) AS junctions,
                    count(*) FILTER (NOT known) AS novel FROM disease_junctions GROUP BY ALL) s
           WHERE d.disease=s.disease AND d."group"=s."group" """
    )
    outputs = {
        "disease_groups": "SELECT * EXCLUDE (grp) FROM disease_groups ORDER BY grp",
        "disease_studies": 'SELECT * FROM disease_studies ORDER BY disease, "group" NULLS LAST, position, study',
        "disease_junctions": """SELECT j.*, partner FROM disease_junctions j LEFT JOIN other USING (disease, "group", place)
                                ORDER BY disease, "group", place""",
        "disease_elsewhere": """SELECT chrom, lo, hi, strand, d.disease, d.label, d."group", d.material, d.studies,
                                  e.site, e.mean, e.covered, e.agree, e.opposite, j.place IS NOT NULL AS listed
                                FROM elsewhere e JOIN disease_groups d USING (grp)
                                LEFT JOIN disease_junctions j USING (disease, "group", chrom, lo, hi, strand)
                                ORDER BY chrom, lo, hi, strand""",
    }
    for name, query in outputs.items():
        partial = scratch / f"{name}.parquet"
        c.execute(f"COPY ({query}) TO '{partial}' (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 8192)")
        partial.replace(web / partial.name)
    c.close()
    (root / "diseases.json").write_text(json.dumps(audit, indent=1, sort_keys=True) + "\n")
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("root", type=Path, help="staged release directory")
    parser.add_argument("scratch", type=Path, help="folder for per-chromosome counts")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--threads", type=int, default=12)
    a = parser.parse_args()
    for name, stats in build(a.config.resolve(), a.root, a.scratch, a.workers, a.threads).items():
        print(name, stats)


if __name__ == "__main__":
    main()
