"""Validate a full human atlas, build reverse indexes and atomically change releases."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import tomllib
import uuid

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from .ingest import PARTS, DATASETS, save_json, sha
from .index import copy
from .serving import HighlightQuery, load, compatible


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pointer(root):
    link = root.parent / "current"
    require(not link.exists() or link.is_symlink(), "current is not a symlink")
    return link


def publish(root):
    link = pointer(root)
    info = json.loads((root / "manifest.json").read_text())
    require(info["status"] == "PASS" and info["schema"] == 1, "unvalidated release")
    require(
        info["catalog_sha256"] == sha(root / "catalog.duckdb"),
        "changed analysis catalog",
    )
    require(root.parent.name == "analyses" and root.name != "current", "invalid target")
    with duckdb.connect(
        str(root.parent.parent / "catalog.duckdb"), read_only=True
    ) as c:
        require(
            compatible(c, dict(c.execute("from catalog_info").fetchall()), info),
            "snapshot changed",
        )
    old = os.readlink(link) if link.is_symlink() else None
    tmp = link.with_name(".current-" + uuid.uuid4().hex)
    tmp.symlink_to(root.name, target_is_directory=True)
    tmp.replace(link)
    print("published", root.name, "previous", old)


def rollup_discovery(c, root):
    """Stratified discovery lists and coordinate-independent comparison buckets."""
    web = root / "web"
    output = web / "comparison"
    output.mkdir(exist_ok=True)
    keys = []
    metrics = [
        "rank_score",
        "n4",
        "abs(delta)",
        "peak_usage",
        "replication_score",
        "1-adjusted",
        "structure_score",
    ]
    for part in PARTS:
        file = web / "region" / f"{part}.parquet"
        # A genome-wide top-250 can have all of its members in one partition.
        ranks = ",".join(
            f"arg_max(jid,struct_pack(val:={expr}, tie:= -jid::bigint),250) filter(where {expr} is not null) as m{i}"
            for i, expr in enumerate(metrics)
        )
        lists = ",".join("m" + str(i) for i in range(len(metrics)))
        candidates = f"""with base as (select jid,known,tier,rank_score,n4,delta,peak_usage,
           replication_score,adjusted,structure_score from '{file}'),
           chosen as (select {ranks} from base group by known,tier)
           select distinct unnest(list_concat({lists})) jid from chosen"""
        key = web / "picks" / f"{part}.parquet"
        copy(c, key, f"""select * from '{file}' semi join ({candidates}) using(jid)""")
        keys.append(str(key))
    ranks = " or ".join(
        f"row_number() over(partition by known,tier order by {expr} desc nulls last,chrom,lo,hi,strand)<=250"
        for expr in metrics
    )
    copy(
        c,
        web / "discover.parquet",
        f"""select * from read_parquet({keys})
         qualify {ranks}
         order by rank_score desc,chrom,lo,hi,strand""",
    )
    print("Discovery index complete", flush=True)
    query = f"""select * from '{web}/reverse/*.parquet'
        qualify row_number() over(partition by cid,known order by rank_score desc,chrom,lo,hi,strand,site)<=150
        order by cid,rank_score desc,chrom,lo,hi,strand,site"""
    import numpy as np

    pending = []
    previous = None

    def flush():
        if pending:
            path = output / f"b{previous}.parquet"
            tmp = path.with_suffix(".tmp")
            pq.write_table(
                pa.Table.from_batches(pending),
                tmp,
                compression="zstd",
                row_group_size=2048,
            )
            tmp.replace(path)
            pending.clear()

    for b in c.sql(query).to_arrow_reader(65536):
        bucket = b.column("cid").to_numpy() // 256
        positions = np.r_[0, np.flatnonzero(bucket[1:] != bucket[:-1]) + 1, len(bucket)]
        for a, z in zip(positions, positions[1:]):
            if bucket[a] != previous:
                flush()
                previous = int(bucket[a])
            pending.append(b.slice(a, z - a))
    flush()
    print("Comparison buckets complete", flush=True)


def rollup(c, root):
    """Materialize top lists; preserve all tested effects in numerical partitions."""
    web = root / "web"
    copy(
        c,
        root / "comparisons.parquet",
        f"""select a.*,label_a arm_a,label_b arm_b,
        coalesce(results,0)::bigint results,coalesce(tested,0)::bigint tested,coalesce(large_effects,0)::bigint large_effects
        from '{root}/registry/comparisons.parquet' a left join
        (select cid,sum(results) results,sum(tested) tested,sum(large_effects) large_effects
        from '{web}/counts/*.parquet' group by cid) using(cid) order by cid""",
    )
    if (root / "adjustment.parquet").exists():
        return rollup_discovery(c, root)
    copy(
        c,
        web / "discover.parquet",
        f"""with ranked as (
        select * from '{web}/region/*.parquet' where rank_score>0
        qualify row_number() over (partition by known,badges order by rank_score desc,chrom,lo,hi,strand)<=300)
        select * from ranked order by rank_score desc,chrom,lo,hi,strand""",
    )
    target = web / "comparison"
    target.mkdir(exist_ok=True)
    # Sorted record batches permit one bounded writer at a time, including IDs
    # spanning batches. Retain both classes even when annotated effects dominate.
    sql = f"""select * from '{web}/reverse/*.parquet'
        qualify row_number() over(partition by cid,known order by rank_score desc,chrom,lo,hi,strand,site)<=150
        order by cid, rank_score desc,chrom,lo,hi,strand,site"""
    import numpy as np

    previous = None
    pending = []

    def flush():
        if pending:
            path = target / f"{previous}.parquet"
            tmp = path.with_suffix(".tmp")
            pq.write_table(pa.Table.from_batches(pending), tmp, compression="zstd")
            tmp.replace(path)
            pending.clear()

    for b in c.execute(sql).to_arrow_reader(65536):
        ids = b.column("cid").to_numpy()
        positions = np.r_[0, np.flatnonzero(ids[1:] != ids[:-1]) + 1, len(ids)]
        for a, z in zip(positions, positions[1:]):
            if ids[a] != previous:
                flush()
                previous = int(ids[a])
            pending.append(b.slice(a, z - a))
    flush()
    print("global indexes ready", flush=True)


def aggregate(c, root, part):
    num = root / "numeric" / part
    web = root / "web"
    summary = json.loads((num / "summary.json").read_text())
    report = json.loads((web / "checks" / f"{part}.json").read_text())
    require(
        report["inputs"]["summary.json"] == sha(num / "summary.json"), "stale web index"
    )
    for name, size in summary["files"].items():
        require((num / name).stat().st_size == size, f"damaged {part}/{name}")
    for table in ("region", "profiles", "effects", "reverse", "counts", "context"):
        path = web / table / f"{part}.parquet"
        count = pq.ParquetFile(path).metadata.num_rows
        key = {"reverse": "candidates", "counts": "contrasts"}.get(table, table)
        if key in report:
            require(count == report[key], f"row mismatch {part}/{table}")

    def row(sql):
        r = c.execute(sql)
        return dict(zip([i[0] for i in r.description], r.fetchone()))

    stats = row(f"""select count(*) identities,sum(n1) observations,
        countif(known) annotated, countif(known and n1>0) known_observed,
        countif(not known and strand in ('+','-')) novel,
        countif(strand not in ('+','-')) unknown_strand,
        count(distinct chrom) contigs from '{num}/junctions.parquet'""")
    require(
        stats["identities"]
        == stats["annotated"] + stats["novel"] + stats["unknown_strand"],
        "class error",
    )
    stats.update(
        row(f"""select count(*) indexed,countif(known) indexed_known,
         countif(not known) indexed_novel,countif(contains(badges,'Recurrent')) recurrent,
         countif(contains(badges,'Switch')) switches,countif(contains(badges,'Differential')) differential,
         countif(contains(badges,'Differential') and not known) differential_novel,
         countif(contains(badges,'Repeated direction')) repeated,
         countif(contains(badges,'Tissue enriched')) enriched,
         countif(n1<n2 or n2<n4 or n4<n10 or n10<n20 or donors>n4 or samples>n4 or
         (adjusted is not null and (adjusted<0 or adjusted>1)) or abs(delta)>1) bad
         from '{web}/region/{part}.parquet'""")
    )
    if (root / "adjustment.parquet").exists():
        require(
            stats["indexed"] == stats["known_observed"] + stats["novel"],
            "incomplete stranded universe",
        )
        stats.update(
            row(f"""select countif(tier='Trace') trace,
            countif(tier='Exploratory') exploratory,countif(n1=1) singletons,
            countif(rank_score is null or rank_score not between 0 and 100.001 or
            abs(rank_score-(support_score+replication_score+usage_score+effect_score+structure_score))>.002
            or ((tier='Adjusted')<>coalesce(adjusted<=.05,false))) invalid_scores
            from '{web}/region/{part}.parquet'""")
        )
        require(not stats["invalid_scores"], "invalid scores")
        require(
            not c.execute(
                f"select sum(bad) from '{web}/counts/{part}.parquet'"
            ).fetchone()[0],
            "bad effects",
        )
    require(not stats["bad"], "impossible support")
    stats.update(
        row(f"""select countif(qualifying) sra_concordant,
        countif(consistency_across_indications) tcga_concordant from '{root}/replication/{part}.parquet'""")
    )
    stats["significant_effects"] = report["significant"][0]
    for key, val in summary["rows"].items():
        stats[key.split("_")[1].split(".")[0]] = (
            stats.get(key.split("_")[1].split(".")[0], 0) + val
        )
    stats.update(
        row(
            f"""select count(*) event_estimates from '{num}/cassette_sites.parquet' where covered>0"""
        )
    )
    return stats


def catalog(root):
    path = root / "catalog.duckdb"
    tmp = path.with_name("staged.duckdb")
    tmp.unlink(missing_ok=True)
    with duckdb.connect(str(tmp)) as db:
        for table in ("runs", "groups", "members", "comparisons"):
            file = (
                root
                / ("" if table == "comparisons" else "registry")
                / (table + ".parquet")
            )
            db.execute(f"""create table "{table}" as from '{file}'""")
        for table, pattern in {
            "junctions": "numeric/*/junctions",
            "junction_sources": "base/*/map",
            "junction_support": "numeric/*/support",
            "splice_sites": "numeric/*/*_sites",
            "group_statistics": "numeric/*/*_profiles",
            "differential": "numeric/*/*_effects",
            "replication": "replication/*",
            "highlights": "web/region/*",
            "structures": "events/structures",
            "coding": "events/coding",
            "cassette": "events/cassette",
            "context": "web/context/*",
        }.items():
            path_expr = str(root / pattern).replace("'", "''")
            if pattern.startswith(("base/", "numeric/")):
                db.execute(f"""create view {table} as select * exclude(filename),
                    regexp_extract(filename,'/([^/]+)/[^/]+$',1) as part
                    from read_parquet('{path_expr}.parquet',filename=true)""")
            elif table == "replication":
                db.execute(f"""create view {table} as select * exclude(filename),
                    regexp_extract(filename,'/([^/]+)[.]parquet$',1) as part
                    from read_parquet('{path_expr}.parquet',filename=true)""")
            else:
                db.execute(f"create view {table} as from '{path_expr}.parquet'")
        if (root / "adjustment.parquet").exists():
            from .aggregate import macros

            macros(db)
            db.execute(f"create table adjustment as from '{root}/adjustment.parquet'")
            db.execute("""create view differential_adjusted as
                select e.*,a.adjusted from differential e left join adjustment a
                on e.cid=a.cid and pbin(e.p)=a.bin""")
            for label, source in [
                ("functional", "web/functional/*"),
                ("longitudinal", "advanced/longitudinal"),
                ("hcc_meta", "advanced/hcc_meta"),
            ]:
                if list(root.glob(source + ".parquet")):
                    db.execute(f"create view {label} as from '{root}/{source}.parquet'")
        db.execute("create index lookup on comparisons(cid)")
        db.execute("checkpoint")
    tmp.replace(path)


def validate(config, root, scratch):
    require(pointer(root).resolve() != root.resolve(), "active releases are immutable")
    cfg = tomllib.loads(config.read_text())
    src = config.parent / cfg["catalog"]
    require(
        root.parent.resolve() == (src.parent / "analyses").resolve(),
        "unexpected release directory",
    )
    from . import require_staging

    require_staging(root)
    with duckdb.connect(str(src), read_only=True) as main:
        info = dict(main.execute("from catalog_info").fetchall())
        sources = dict(
            main.execute("select dataset,manifest_sha256 from sources").fetchall()
        )
        observations = main.execute(
            "select sum(rows) from junction_files where dataset!='ccle' and read_group!='junction'"
        ).fetchone()[0]
    meta = {k: info[k] for k in ("assembly", "reference", "release", "gtf_sha256")}
    analysis = "atlas2" if (root / "adjustment.parquet").exists() else "atlas1"
    totals = Counter()
    by_part = {}
    hashes = {}
    with duckdb.connect(
        config={
            "threads": 8,
            "memory_limit": "24GB",
            "temp_directory": str(scratch / "final"),
        }
    ) as c:
        for part in PARTS:
            by_part[part] = aggregate(c, root, part)
            totals.update(by_part[part])
            for directory, filename in [
                ("base", "ingest.json"),
                ("numeric", "summary.json"),
                ("web", "checks"),
            ]:
                path = (
                    root / directory / part / filename
                    if directory != "web"
                    else root / "web/checks" / f"{part}.json"
                )
                for k, v in json.loads(path.read_text())["inputs"].items():
                    if k in (
                        "map.parquet",
                        "ingest.json",
                        "summary.json",
                        "facts_hash",
                    ):
                        continue
                    require(hashes.setdefault(k, v) == v, f"inconsistent {k} in {part}")
            print(part, "checked", flush=True)
        require(totals["observations"] == observations, "incomplete source coverage")
        require(sha(src) == hashes["catalog"], "main catalog changed")
        if analysis == "atlas2":
            for part in PARTS:
                facts = root / "facts" / f"{part}.json"
                checks = json.loads((root / "web/checks" / f"{part}.json").read_text())
                require(sha(facts) == checks["inputs"]["facts_hash"], "stale facts")
                for key, value in json.loads(facts.read_text())["inputs"].items():
                    if key in ("points", "priority.py"):
                        require(
                            hashes.setdefault(key, value) == value,
                            "inconsistent scoring",
                        )
            totals["tested"] = c.execute(
                f"select sum(freq) from '{root}/adjustment.parquet'"
            ).fetchone()[0]
            require(
                totals["tested"]
                == c.execute(
                    f"select sum(tested) from '{root}/web/counts/*.parquet'"
                ).fetchone()[0],
                "unreconciled tests",
            )
        rollup(c, root)
        r = c.execute(f"""select source,method,count(*),countif(results>0),sum(tested),sum(results),sum(large_effects)
                  from '{root}/comparisons.parquet' group by all order by 1,2""").fetchall()
        require(sum(row[5] for row in r) == totals["effects"], "incomplete results")
        pk = load(
            c,
            root,
            HighlightQuery(view="detail", key="chr15:72202621-72206727:-", limit=250),
            {"analysis": analysis},
        )
        require(
            pk["rows"]
            and "Switch" in pk["rows"][0]["badges"]
            and pk["profiles"]
            and pk["effects"],
            "PKM failed",
        )
        for name in ("region", "discover", "registry", "comparison"):
            q = HighlightQuery(
                view=name,
                chrom="chr15",
                lo=72199000,
                hi=72235000,
                cid=str(pk["rows"][0]["cid"]),
            )
            require(load(c, root, q, {"analysis": analysis})["rows"], f"{name} failed")
    catalog(root)
    save_json(
        root / "validation.json",
        dict(totals=dict(totals), partitions=by_part, contrasts=r),
    )
    with duckdb.connect(str(root / "catalog.duckdb"), read_only=True) as db:
        require(
            db.execute("select count(*) from junctions").fetchone()[0]
            == totals["identities"],
            "view mismatch",
        )
        require(
            db.execute("select count(*) from differential").fetchone()[0]
            == totals["effects"],
            "effect mismatch",
        )
    save_json(
        root / "manifest.json",
        dict(
            **meta,
            status="PASS",
            schema=1,
            analysis=analysis,
            snapshot=root.name,
            sources={d: sources[d] for d in DATASETS},
            inputs=hashes,
            catalog_sha256=sha(root / "catalog.duckdb"),
            created=datetime.now(timezone.utc).isoformat(),
            totals=dict(totals),
        ),
    )
    print(dict(totals), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("config", "root", "scratch"):
        p.add_argument(k, type=Path)
    p.add_argument("--publish", action="store_true")
    args = p.parse_args()
    if args.publish:
        publish(args.root)
    else:
        validate(args.config, args.root.resolve(), args.scratch)
