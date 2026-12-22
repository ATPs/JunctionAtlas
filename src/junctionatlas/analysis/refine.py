"""Refine a sealed release: supported headline differences and exact filtered lists.

Stage a copy of the parent release first. This step rewrites the junction summaries,
rebuilds the lists that depend on them and seals the result for release.publish.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import duckdb

from . import ranking3, repeats, require_staging
from .aggregate import macros
from .index import copy
from .ingest import PARTS, save_json, sha
from .priority import POINTS, score_macros
from .release import require
from .serving import (
    BADGES,
    CONTROL_FILTER,
    FEW_SAMPLES,
    MIN_GROUP,
    ORDERS,
    TIERS,
    HighlightQuery,
    load,
)

MODEL = "three-per-group-v1"
SITES = "case e.site when 0 then 'donor' when 1 then 'acceptor' else 'cassette' end"
# Junctions kept in the search index: every tier above Trace and every badge that needs evidence.
EVIDENT = "Differential|Switch|High usage|Tissue enriched|Hotspot|Repeated direction|Long read|"
EVIDENT += FEW_SAMPLES
SEARCHABLE = f"""not {CONTROL_FILTER} and (known or tier<>'Trace' or repeat_score>0
    or regexp_matches(badges,'{EVIDENT}'))"""


def _connect(scratch, threads, memory):
    scratch.mkdir(parents=True, exist_ok=True)
    c = duckdb.connect(
        config={"threads": threads, "memory_limit": memory, "temp_directory": str(scratch)}
    )
    c.execute("set enable_progress_bar=false")
    macros(c)
    score_macros(c, POINTS)
    return c


def headlines(c, root, parent, part):
    """Replace differences between groups with too few samples by the best supported one."""
    old = f"{parent}/web/region/{part}.parquet"
    c.execute(f"""create temp table thin as select jid from '{old}'
        where delta is not null and least(n_a,n_b)<{MIN_GROUP} and tier<>'Adjusted'""")
    c.execute(f"""create temp table better as
        select {SITES} site,e.* exclude(site),magnitude(usage_a,usage_b,n_a,n_b) mag
        from read_parquet('{root}/numeric/{part}/*_effects.parquet') e semi join thin using(jid)
        where least(n_a,n_b)>={MIN_GROUP} and abs(usage_a-usage_b)>=0.05
        qualify row_number() over(partition by jid order by magnitude(usage_a,usage_b,n_a,n_b) desc,
            abs(usage_a-usage_b) desc,e.site,cid)=1""")
    changed = dict(
        # Without a comparison the site column names the peak, as in the parent release.
        site="coalesce(b.site,nullif(regexp_extract(r.peak_label,' · (donor|acceptor)$',1),''))",
        cid="b.cid",
        arm_a="c.label_a",
        arm_b="c.label_b",
        delta="b.usage_a-b.usage_b",
        adjusted="a.adjusted",
        n_a="b.n_a",
        n_b="b.n_b",
        method="if(b.cid is null,null,if(b.p is null,'descriptive',c.method))",
        study="c.study",
        p="b.p",
        se="b.se",
        effect_score="effect_points(b.mag,false,false)",
        tier="grade(false,b.usage_a-b.usage_b,r.n4)",
        badges=f"if(b.jid is null,replace(r.badges,'Exploratory','{FEW_SAMPLES}'),r.badges)",
        rank_score="""round(r.usage_score+effect_points(b.mag,false,false)+r.structure_score
            +r.replication_score+r.support_score,3)::float""",
    )
    swap = ",".join(
        f"if(t.jid is null,r.{name},{value}) as {name}" for name, value in changed.items()
    )
    return copy(
        c,
        root / "web/region" / f"{part}.parquet",
        f"""with peaks as (
            select chrom,lo,hi,strand,concat(study,' · ',label,' · ',site) peak_label,
                max(covered) peak_units
            from '{root}/web/profiles/{part}.parquet' group by all)
        select r.* replace({swap}),k.peak_units from '{old}' r
        left join thin t using(jid) left join better b using(jid)
        left join '{root}/registry/comparisons.parquet' c on c.cid=b.cid
        left join '{root}/adjustment.parquet' a on a.cid=b.cid and a.bin=pbin(b.p)
        left join peaks k using(chrom,lo,hi,strand,peak_label) order by r.jid""",
    )


def search_index(c, root):
    """One file with every junction that the genome-wide filters cover."""
    return copy(
        c,
        root / "web/search.parquet",
        f"""select * from '{root}/web/region/*.parquet' where {SEARCHABLE}
        order by known desc,rank_score desc,chrom,lo,hi,strand""",
    )


def rebind_catalog(root, parent, tables=("topics", "topic_members", "topic_junctions")):
    """Point the analysis views at this release and add its topic or disease tables."""
    with duckdb.connect(str(root / "catalog.duckdb")) as c:
        views = c.execute(
            "select view_name,sql from duckdb_views() where not internal order by view_oid"
        ).fetchall()
        for name, sql in views:
            if str(parent) in sql:
                sql = sql.replace(f"{parent}/", f"{root}/")
                c.execute(sql.replace("CREATE VIEW", "CREATE OR REPLACE VIEW", 1))
        for name in tables:
            c.execute(f"create or replace table {name} as from '{root}/web/{name}.parquet'")
        c.execute(f"create or replace view search as from '{root}/web/search.parquet'")
        left = c.execute(
            "select count(*) from duckdb_views() where contains(sql,?)", [f"{parent}/"]
        ).fetchone()[0]
        require(not left, "a catalog view still reads the parent release")
        c.execute("checkpoint")


def check_headlines(c, root, parent):
    """Compare the new summaries with the parent, and return what changed."""
    new, old = f"'{root}/web/region/*.parquet'", f"'{parent}/web/region/*.parquet'"
    fixed = [
        name
        for (name, *_) in c.execute(f"describe from {old}").fetchall()
        if name not in (
            "site", "cid", "arm_a", "arm_b", "delta", "adjusted", "n_a", "n_b", "method", "study",
            "p", "se", "effect_score", "rank_score", "tier", "badges",
        )
    ]
    digest = f"select count(*),bit_xor(hash({','.join(fixed)})) from "
    require(
        c.execute(digest + new).fetchone() == c.execute(digest + old).fetchone(),
        "a column that should not change differs from the parent",
    )
    stats = c.execute(f"""select countif(delta is not null and least(n_a,n_b)<{MIN_GROUP}) thin,
        countif((delta is null)<>(cid is null)) incomplete,
        countif(rank_score is null or rank_score not between 0 and 100) invalid,
        countif(abs(rank_score-round(usage_score+effect_score+structure_score+replication_score
            +support_score,3))>0.002 and chrom<>'chrM') mismatched,
        countif(tier='Adjusted') adjusted,countif(contains(badges,'{FEW_SAMPLES}')) few_samples,
        countif(tier='Exploratory') exploratory from {new}""")
    stats = dict(zip([d[0] for d in stats.description], stats.fetchone()))
    for name in ("thin", "incomplete", "invalid", "mismatched"):
        require(stats.pop(name) == 0, name)
    before = c.execute(f"select countif(tier='Adjusted'),countif(delta is not null) from {old}").fetchone()
    require(stats["adjusted"] == before[0], "tested findings changed")
    stats["differences_before"] = before[1]
    return stats


def check_lists(c, root, manifest):
    """Every order, class, tier and badge must return the exact top 250 of all junctions."""
    c.execute(f"create or replace temp view everything as from '{root}/web/region/*.parquet'")
    done = 0
    badges = [b for b in BADGES if b not in ("Trace", "Unannotated", "Recurrent")]
    columns = """chrom,lo,hi,strand,site,cid,tier,badges,rare_score,rank_score,repeat_score,n4,reads,
        delta,adjusted,peak_usage,peak_units,studies,replicated_studies"""
    for novel in (False, True):
        c.execute(f"""create or replace temp table pool as select {columns} from everything
            where known={not novel} and not {CONTROL_FILTER}""")
        c.execute(f"""create or replace temp table flagged as select * from pool
            where regexp_matches(badges,'{"|".join(badges)}')""")
        filters = [("tier", t) for t in ("", *TIERS)]
        filters += [("badge", b) for b in badges]
        for order, sort in ORDERS.items():
            for name, value in filters:
                q = HighlightQuery(
                    view="discover", order=order, kind="novel" if novel else "known",
                    limit=250, **{name: value},
                )
                served = [
                    (r["chrom"], r["lo"], r["hi"], r["strand"])
                    for r in load(c, root, q, manifest)["rows"]
                ]
                where = "true" if not value else (
                    f"tier='{value}'" if name == "tier"
                    else f"list_contains(string_split(badges,','),'{value}')"
                )
                source = "flagged" if name == "badge" else "pool"
                expected = c.execute(f"""select chrom,lo,hi,strand from {source} where {where}
                    order by {sort} limit 250""").fetchall()
                require(served == expected, (order, novel, name, value))
                done += 1
    return done


def build(root, parent, workers=5, threads=5, memory="31GB"):
    require_staging(root)
    root, parent = root.resolve(), parent.resolve()
    info = json.loads((parent / "manifest.json").read_text())
    require(info["status"] == "PASS" and info.get("rare_model"), "Invalid parent")
    scratch = root / "scratch"

    def worker(part):
        with _connect(scratch / part, threads, memory) as c:
            region = root / "web/region" / f"{part}.parquet"
            names = [n for n, *_ in c.execute(f"describe from '{region}'").fetchall()]
            # A resumed build keeps finished partitions. They are written in one move.
            n = "kept" if "peak_units" in names else headlines(c, root, parent, part)
            ranking3.picks(c, root, parent, part)
            print(part, n, flush=True)

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(worker, PARTS))
    with _connect(scratch / "all", workers * threads, "64GB") as c:
        ranking3.discovery(c, root, parent)
        searchable = search_index(c, root)
        rebind_catalog(root, parent)
        manifest = dict(info, headline_model=MODEL, snapshot=root.name, parent=parent.name)
        stats = check_headlines(c, root, parent)
        lists = check_lists(c, root, manifest)
        topics = len(repeats.index(c, root / "web", _plain_rows)["rows"])
        require(topics > 0, "no topics")
    for folder in sorted(scratch.rglob("*"), reverse=True):
        folder.unlink() if folder.is_file() else folder.rmdir()
    scratch.rmdir()
    here = Path(__file__)
    totals = dict(
        info["totals"], **stats, searchable=searchable, topics=topics, lists_checked=lists,
        discovery=duckdb.connect().execute(
            f"select count(*) from '{root}/web/discover.parquet'"
        ).fetchone()[0],
    )
    inputs = {f"parent:{name}": value for name, value in info["inputs"].items()}
    for name in ("refine.py", "topics.py", "repeats.py", "serving.py", "ranking3.py"):
        inputs[name] = sha(here.with_name(name))
    for name in ("topics.tsv", "topic_additions.tsv"):
        inputs[name] = sha(here.with_name("data") / name)
    inputs["parent"] = sha(parent / "manifest.json")
    inputs["topics"] = sha(root / "topics.json")
    save_json(root / "validation.json", dict(totals=totals, partitions=PARTS))
    save_json(
        root / "manifest.json",
        dict(
            manifest, inputs=inputs, totals=totals,
            catalog_sha256=sha(root / "catalog.duckdb"),
            created=datetime.now(timezone.utc).isoformat(),
        ),
    )
    print(json.dumps(stats | dict(searchable=searchable, topics=topics, lists=lists)), flush=True)


def _plain_rows(connection, sql, values):
    result = connection.execute(sql, values)
    names = [d[0] for d in result.description]
    return [dict(zip(names, row)) for row in result.fetchall()]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, help="staged copy of the parent, with topics built")
    p.add_argument("parent", type=Path, help="sealed parent release")
    p.add_argument("--workers", type=int, default=5)
    build(**vars(p.parse_args()))
