"""Numerical analysis of one complete chromosome, checkpointed by input identity."""

import argparse
from collections import defaultdict
import ctypes
import json
from pathlib import Path
import resource
import time

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .ingest import PARTS, library, ptr, save_json, sha


def layout(*fields):
    return np.dtype([(n, t) for t, names in fields for n in names.split()], align=True)


SUPPORT = layout(
    ("u8", "reads"), ("u4", "n2 n4 n10 n20 samples donors studies replicated_studies")
)
SCHEMA = {
    "sites": layout(
        ("u4", "jid site degree supported covered detected high profiled"),
        ("u8", "depth numerator"),
    ),
    "profiles": layout(
        ("u4", "jid site gid eligible covered detected conditional high"),
        ("u8", "reads depth"),
        ("f4", "mean median q1 q3"),
    ),
    "effects": layout(
        ("u4", "jid site cid n_a n_b positive"),
        ("f8", "usage_a usage_b ci_low ci_high p"),
    ),
}


def array(rows):
    return np.ascontiguousarray(rows, dtype=np.uint32)


def registry(c, root):
    for t in ("runs", "groups", "members", "comparisons"):
        c.execute(f"create view reg_{t} as from '{root}/registry/{t}.parquet'")
    r = c.sql("""select rid,
        if(study is null,0,dense_rank() over(order by dataset,study)),
        if(sample_id is null,0,dense_rank() over(order by dataset,sample_id)),
        if(analysis_donor is null,0,dense_rank() over(order by dataset,study,analysis_donor))
        from reg_runs order by rid""").fetchall()
    if (
        any(v[0] != i for i, v in enumerate(r))
        or c.sql("""select count(*) from
        (select rid,row_number() over(order by dataset,rail_id)-1 idx from reg_runs)
        where rid!=idx""").fetchall()[0][0]
    ):
        raise ValueError("registry record order differs from scatter")
    records = array([row[1:] for row in r])
    if c.execute("""select gid from (select unnest([ga,gb]) gid,unit from reg_comparisons)
        group by gid having count(distinct unit)>1""").fetchall():
        raise ValueError("group has incompatible definitions of analysis unit")
    data = c.sql("""with selected as
        (select distinct unnest([ga,gb]) gid,unit from reg_comparisons)
        select gid,mode in ('gtex','ccle','tcga','tcga_paired') as core,
        case unit when 'donor' then if(n_donors=0, 'control:'||reg_groups.label,analysis_donor) when 'cell_line' then cell_line
        when 'sample' then sample_id else rid::varchar end identity_key,
        list(rid order by rid)
        from reg_groups join reg_members using(gid) join reg_runs using(rid)
        left join selected using(gid)
        where (reg_groups.profile or unit is not null) and junction_count>0
        group by all order by gid,identity_key""").fetchall()
    units = []
    members = []
    groups = []
    lookup = {}
    names = defaultdict(dict)
    for gid, core, key, rr in data:
        if key is None:
            continue
        if gid not in lookup:
            lookup[gid] = len(groups)
            groups.append([gid, len(units), 0, int(core)])
        names[gid][key] = len(units)
        units.append([len(members), len(members) + len(rr)])
        members.extend(rr)
        groups[-1][2] = len(units)
    comparisons = []
    pairs = []
    for cid, a, b, method, matched in c.sql(
        "select cid,ga,gb,method,n_matched from reg_comparisons order by cid"
    ).fetchall():
        first = len(pairs)
        if method == "paired":
            for key in sorted(names[a].keys() & names[b].keys()):
                pairs.append([names[a][key], names[b][key]])
            if len(pairs) - first != matched:
                raise ValueError((cid, "pairing mismatch", len(pairs) - first, matched))
        comparisons.append(
            [
                cid,
                lookup[a],
                lookup[b],
                ["descriptive", "paired", "independent"].index(method),
                first,
                len(pairs),
            ]
        )
    return records, *map(array, (groups, units, members, comparisons, pairs))


def table(values):
    result = {}
    for k in values.dtype.names:
        data = values[k]
        if k in ("ci_low", "ci_high", "p", "se", "df"):
            result[k] = pa.array(data, mask=(values["p"] < 0))
        else:
            result[k] = data
    return pa.table(result)


def pack(folder, name, dtype, threads, dest):
    rows = 0
    schema = table(np.empty(0, dtype)).schema
    with pq.ParquetWriter(dest, schema, compression="zstd") as writer:
        for k in range(threads):
            path = folder / f"{name}{k}.bin"
            if path.stat().st_size % dtype.itemsize:
                raise ValueError("truncated output")
            with path.open("rb") as f:
                while len(x := np.fromfile(f, dtype, 262144)):
                    writer.write_table(table(x))
                    rows += len(x)
            path.unlink()
    return rows


ESTIMATE = layout(
    ("u4", "jid site cid n_a n_b positive"),
    ("f8", "usage_a usage_b ci_low ci_high p se"),
    ("u4", "df"),
)


def run(root, scratch, part, threads, discovery=False, refresh_from=None):
    from . import require_staging

    require_staging(root)
    folder = scratch / part
    base = root / "base" / part
    out = root / "numeric" / part
    out.mkdir(parents=True, exist_ok=True)
    inputs = {
        p.name: sha(p)
        for p in [
            *sorted((root / "registry").glob("*.parquet")),
            root / "events/cassette.parquet",
            Path(__file__),
            Path(__file__).with_suffix(".cpp"),
            base / "ingest.json",
            base / "map.parquet",
        ]
    }
    if discovery:
        inputs["discovery.cpp"] = sha(Path(__file__).with_name("discovery.cpp"))
    if refresh_from:
        from . import refresh

        if not discovery:
            raise ValueError("Only Atlas 2 discovery screens can be refreshed")
        inputs["refresh.py"] = sha(refresh.__file__)
        inputs["parent"] = sha(refresh_from / "manifest.json")
        if part == "other":
            refresh_from = None
    done = out / "summary.json"
    if (
        done.exists()
        and json.loads(done.read_text())["inputs"] == inputs
        and all(
            (out / k).is_file() and (out / k).stat().st_size == n
            for k, n in json.loads(done.read_text())["files"].items()
        )
    ):
        return
    done.unlink(missing_ok=True)
    t = time.monotonic()
    c = duckdb.connect(config={"threads": threads, "memory_limit": "12GB"})
    c.execute("set enable_progress_bar=false")
    lib = library("discovery" if discovery else "reduce", scratch)
    records, groups, units, members, contrasts, pairs = registry(c, root)
    if refresh_from:
        changed = refresh.changes(c, root, refresh_from, part)
        groups, contrasts = refresh.select(groups, contrasts, changed)
        print("Updated identifiers", changed, flush=True)
    off = np.load(folder / "offsets.npy")
    edges = np.memmap(folder / "edges.bin", dtype="u4", mode="r").reshape(-1, 2)
    if len(edges) != off[-1] or off[0] or np.any(off[1:] < off[:-1]):
        raise ValueError("bad edge file")
    n = len(off) - 1
    print(
        part,
        "start support",
        n,
        len(edges),
        len(groups),
        len(units),
        len(pairs),
        flush=True,
    )
    support = np.empty(n, SUPPORT)
    if lib.support(
        threads, n, len(records), ptr(off), ptr(edges), ptr(records), ptr(support)
    ):
        raise ValueError("duplicate record in junction slice")
    pq.write_table(
        table(support).append_column("jid", pa.array(np.arange(n, dtype="u4"))),
        out / "support.parquet",
        compression="zstd",
    )
    c.execute(f"""create table jm as select jid,any_value(chrom) chrom,any_value(lo) lo,
        any_value(hi) hi,any_value(strand) strand,bool_or(src=4) as known,
        sum(total)::ubigint total,sum(n)::uinteger n1,
        first(raw_motif order by src) filter(src<4) raw_motif,
        min(src) src from '{base}/map.parquet' group by jid""")
    if c.sql(f"""select count(*) from jm join '{out}/support.parquet' using(jid)
        where total!=reads or n1<n2 or n2<n4 or n4<n10 or n10<n20""").fetchall()[0][0]:
        raise ValueError("failed junction sum reconciliation")
    c.execute(
        f"copy (from jm order by jid) to '{out}/junctions.parquet' (format parquet,compression zstd)"
    )
    known = array(c.sql("select known from jm order by jid").fetchnumpy()["known"])
    results = {}
    for role, site in enumerate(("donor", "acceptor", "cassette")):
        if role < 2:
            coord = "if(strand='+',lo,hi)" if not role else "if(strand='+',hi,lo)"
            ordered = c.sql(f"""select jid, (dense_rank() over(order by chrom,strand,{coord}))::uinteger idx
                from jm where chrom<>'chrM' and strand in ('+','-') and (n1>0 or known) order by idx,jid""").fetchnumpy()
            ids = array(ordered["jid"])
            idx = ordered["idx"]
            starts = array(np.r_[0, np.flatnonzero(idx[1:] != idx[:-1]) + 1, len(ids)])
            if not len(ids):
                starts = array([0])
        else:
            triples = c.sql(f"""select j.jid,l.jid,r.jid from '{root}/events/cassette.parquet' e
                join jm j using(chrom,lo,hi,strand)
                join jm l on l.chrom=e.chrom and l.strand=e.strand and l.lo=e.lo and l.hi=e.left_hi
                join jm r on r.chrom=e.chrom and r.strand=e.strand and r.lo=e.right_lo and r.hi=e.hi
                where j.chrom<>'chrM' order by j.jid""").fetchall()
            ids = array(triples).ravel()
            starts = np.arange(0, len(ids) + 1, 3, dtype="u4")
        print(
            part,
            site,
            "start",
            len(starts) - 1,
            round(time.monotonic() - t, 2),
            flush=True,
        )
        kernel = lib.screen if discovery else lib.reduce_sites
        kernel.restype = None
        kernel(
            threads,
            len(records),
            ptr(off),
            ptr(edges),
            ptr(support),
            ptr(known),
            len(groups),
            ptr(groups),
            len(units),
            ptr(units),
            ptr(members),
            len(contrasts),
            ptr(contrasts),
            ptr(pairs),
            len(starts) - 1,
            ptr(starts),
            ptr(ids),
            role,
            ctypes.c_char_p(bytes(folder)),
        )
        for name, dtype in SCHEMA.items():
            if discovery and name == "effects":
                dtype = ESTIMATE
            file = f"{site}_{name}.parquet"
            if refresh_from and name != "sites":
                updated = folder / file
                pack(folder, name, dtype, threads, updated)
                results[file] = refresh.merge(
                    c, refresh_from, part, file, name, updated, out / file
                )
            else:
                results[file] = pack(folder, name, dtype, threads, out / file)
        print(part, site, "done", results, round(time.monotonic() - t, 2), flush=True)
    result = dict(
        inputs=inputs,
        seconds=time.monotonic() - t,
        threads=threads,
        rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        rows=results,
        files={p.name: p.stat().st_size for p in out.glob("*.parquet")},
    )
    save_json(done, result)
    print(part, "DONE", result["seconds"], result["rss_kb"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("part", choices=PARTS)
    parser.add_argument("--threads", type=int, default=6)
    parser.add_argument("--discovery", action="store_true")
    parser.add_argument("--refresh-from", type=Path)
    run(**vars(parser.parse_args()))
