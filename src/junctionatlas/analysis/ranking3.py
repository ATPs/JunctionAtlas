"""Atlas 3 ranking indexes. Keep every parent row and original importance score."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import duckdb

from . import require_staging, rare
from .ingest import PARTS, save_json, sha
from .index import copy
from .serving import CONTROL_FILTER, orders


def family_scores(c, root, part):
    # Only a repeated, supported direction is scored. Every non-uncertain
    # cohort remains in the divisor, including missing and opposing arms.
    c.execute(f"""create temp table scores as
    with input as (
        select f.*,r.family,r.label,r.review,
            detected>=2 and competing>=2 and abs(delta)>=0.05 reliable,
            least(1,least(n_a,n_b)/8)*least(1,abs(delta)/0.3) strength
        from '{root}/web/families/{part}.parquet' f join '{root}/families.parquet' r using(cid)
        where review<>'uncertain'
    ), counts as (
        select jid,site,family,label,review,count(*) studies,
            count(*) filter(reliable and delta>=0.05) pos,
            count(*) filter(reliable and delta<=-0.05) neg,
            count(*) filter(delta>=0.05) all_pos,
            count(*) filter(delta<=-0.05) all_neg,
            sum(if(reliable and delta>=0.05,strength,0)) positive,
            sum(if(reliable and delta<=-0.05,strength,0)) negative
        from input group by all
    )
    select *,if(review='exact',50,0)+50*if(pos>neg,positive,negative)
        /studies*(1-if(pos>neg,all_neg,all_pos)/studies) score
    from counts where greatest(pos,neg)>=2 and if(pos>neg,pos>all_neg,neg>all_pos)""")


def rank(c, root, parent, part):
    web = root / "web"
    family_scores(c, root, part)
    c.execute(f"""create temp table peaks as
        select a.jid,r.gid,r.rare_score,r.study_rank,r.raw_score,a.specificity,
        if(a.other_eligible>0,a.contrast_cid,null) contrast_cid,
        a.detected,a.eligible,a.mean_jpm,g.study,g.label,x.assay
        from '{root}/rare_rank/{part}.parquet' r
        join '{web}/abundance/{part}.parquet' a using(jid,gid)
        join '{root}/registry/groups.parquet' g using(gid)
        left join '{root}/assays.parquet' x using(gid)""")
    # Human mitochondrial alignments have support only. They remain addressable
    # by their original keys but cannot become splice candidates via a filter.
    replacements = {
        "badges": "'Mitochondrial'",
        "tier": "'Split read'",
        **dict.fromkeys(
            (
                "usage_score",
                "effect_score",
                "structure_score",
                "replication_score",
                "support_score",
                "rank_score",
                "competitors",
            ),
            "0",
        ),
        **dict.fromkeys(
            (
                "known",
                "site_class",
                "motif",
                "peak_usage",
                "peak_label",
                "site",
                "cid",
                "arm_a",
                "arm_b",
                "delta",
                "adjusted",
                "n_a",
                "n_b",
                "method",
                "study",
                "p",
                "se",
            ),
            "null",
        ),
    }
    project = (
        "j.* replace ("
        + ",".join(
            f"if(j.chrom='chrM',{value},j.{key}) as {key}"
            for key, value in replacements.items()
        )
        + ")"
    )
    return copy(
        c,
        web / "region" / f"{part}.parquet",
        f"""
        with best as (select * from scores qualify row_number() over
          (partition by jid order by score desc,family,site)=1),
        protein as (select chrom,lo,hi,strand,protein_label from '{web}/protein/{part}.parquet'
          where prediction_count>0)
        select {project},
            p.study rare_study,p.label rare_group,p.assay rare_assay,
            p.detected/p.eligible rare_detection,p.detected rare_units,
            p.gid rare_gid,p.contrast_cid rare_contrast,p.specificity rare_specificity,
            p.study_rank rare_study_rank,p.raw_score rare_base,
            coalesce(p.rare_score,0)::float rare_score,
            round(coalesce(b.score,0),5)::float repeat_score,
            case when j.chrom='chrM' then 'Mitochondrial split reads · possible deletion, RNA processing or mapping artifact'
              when b.jid is not null then concat(if(b.review='exact','Matched','Related'),
                ' · ',b.label,' · ',greatest(b.pos,b.neg),'/',b.studies,' ',b.site,
                if(b.pos>b.neg,' increases',' decreases'))
              when protein_label is not null then protein_label
              when p.detected>0 then concat(substr(p.label,1,55),' · ',p.detected,'/',p.eligible,' detected · ',
                printf('%.3g',p.mean_jpm),' mean JPM')
              when j.n4>0 then concat(j.n4,' records with ≥4 reads')
              when j.n1=1 then 'Single supporting record'
              else 'Fewer than four reads per record' end finding
        from '{parent}/web/region/{part}.parquet' j
        left join best b using(jid) left join peaks p using(jid)
        left join protein using(chrom,lo,hi,strand) order by j.jid""",
    )


def discover_orders(c, files):
    """Every genome-wide order offered by the API, keyed by its exact SQL order."""
    return orders([name for name, *_ in c.execute(f"describe from '{files}'").fetchall()])


def picks(c, root, parent, part):
    # Exact local top-250 sets for every API order, using the API's own sort
    # expression so ties and zero-score tails match an exhaustive query. Keep
    # the parent's candidates so badge filters still search a broad index.
    # Spike-in controls are not genomic splice candidates.
    file = root / "web/region" / f"{part}.parquet"
    candidates = [
        f"""select jid from '{file}' where not {CONTROL_FILTER}
        qualify row_number() over(partition by known,tier order by {order})<=250"""
        for order in discover_orders(c, file).values()
    ]
    candidates.append(f"""select j.jid from '{file}' j semi join '{parent}/web/discover.parquet' d
        using(chrom,lo,hi,strand) where not {CONTROL_FILTER}""")
    copy(
        c,
        root / "web/picks" / f"{part}.parquet",
        f"select * from '{file}' semi join ({' union all '.join(candidates)}) using(jid)",
    )


def discovery(c, root, parent):
    """Global discovery index: the exact top 250 per order, class and tier."""
    ranks = " or ".join(
        f"row_number() over(partition by known,tier order by {order})<=250"
        for order in discover_orders(c, f"{root}/web/picks/*.parquet").values()
    )
    return copy(
        c,
        root / "web/discover.parquet",
        f"""select * from '{root}/web/picks/*.parquet'
        qualify {ranks}
        or (chrom,lo,hi,strand) in (select (chrom,lo,hi,strand) from '{parent}/web/discover.parquet')
        order by rank_score desc,chrom,lo,hi,strand""",
    )


def build(root, scratch, parent, workers):
    require_staging(root)
    rare.build(root, scratch, parent)
    # Discovery sort expressions are shared with the serving layer.
    source = [sha(Path(__file__)), sha(Path(__file__).with_name("serving.py"))]

    def worker(part):
        begin = time.monotonic()
        marker = root / "base" / part / "ranking.json"
        files = [
            root / "web" / k / f"{part}.parquet"
            for k in ("families", "abundance", "abundance_changes", "protein")
        ]
        inputs = [
            *source,
            sha(parent / "manifest.json"),
            sha(root / "families.parquet"),
            sha(root / "rare.json"),
            sha(root / "rare_rank" / f"{part}.parquet"),
            *map(sha, files),
        ]
        if (
            marker.exists()
            and json.loads(marker.read_text())["inputs"] == inputs
            and all(
                (root / "web" / k / f"{part}.parquet").exists()
                for k in ("picks", "region")
            )
        ):
            return
        with duckdb.connect(
            config={
                "threads": 5,
                "memory_limit": "31GB",
                "temp_directory": str(scratch / part / "rank"),
            }
        ) as c:
            c.execute("set enable_progress_bar=false")
            n = rank(c, root, parent, part)
            picks(c, root, parent, part)
            if (
                n
                != c.execute(
                    f"select count(*) from '{parent}/web/region/{part}.parquet'"
                ).fetchone()[0]
            ):
                raise ValueError(part)
            save_json(
                marker, dict(inputs=inputs, rows=n, seconds=time.monotonic() - begin)
            )
            print(part, n, round(time.monotonic() - begin, 2), flush=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(worker, PARTS))
    with duckdb.connect(config={"threads": 6}) as c:
        discovery(c, root, parent)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("root", "scratch", "parent"):
        p.add_argument(k, type=Path)
    p.add_argument("--workers", type=int, default=5)
    build(**vars(p.parse_args()))
