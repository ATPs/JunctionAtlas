"""Atlas 3 ranking indexes. Keep every parent row and original importance score."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import duckdb

from . import require_staging
from .ingest import PARTS, save_json, sha
from .index import copy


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
        with g as (select *,detected/eligible*least(1,detected/5) concentration
            from '{web}/abundance/{part}.parquet'
            qualify row_number() over(partition by jid order by concentration desc,weight desc,gid)=1),
        d as (select jid,max(weight) contrast_weight from '{web}/abundance_changes/{part}.parquet' group by jid)
        select jid,concentration,coalesce(contrast_weight,0) w,detected,eligible,
               mean_jpm,substr(label,1,55) label from g join '{root}/registry/groups.parquet' using(gid)
               left join d using(jid)""")
    return copy(
        c,
        web / "region" / f"{part}.parquet",
        f"""
        with best as (select * from scores qualify row_number() over
          (partition by jid order by score desc,family,site)=1),
        protein as (select chrom,lo,hi,strand,protein_label from '{web}/protein/{part}.parquet'
          where prediction_count>0)
        select j.*,
            round(coalesce(100*p.concentration*(0.5+0.5*p.w/(p.w+25))
                /sqrt(greatest(1,j.studies)),0),5)::float rare_score,
            round(coalesce(b.score,0),5)::float repeat_score,
            case when b.jid is not null then concat(if(b.review='exact','Matched','Related'),
                ' · ',b.label,' · ',greatest(b.pos,b.neg),'/',b.studies,' ',b.site,
                if(b.pos>b.neg,' increases',' decreases'))
              when protein_label is not null then protein_label
              when p.detected>0 then concat(p.label,' · ',p.detected,'/',p.eligible,' detected · ',
                printf('%.3g',p.mean_jpm),' mean JPM')
              when j.n4>0 then concat(j.n4,' records with ≥4 reads')
              when j.n1=1 then 'Single supporting record'
              else 'Fewer than four reads per record' end finding
        from '{parent}/web/region/{part}.parquet' j
        left join best b using(jid) left join peaks p using(jid)
        left join protein using(chrom,lo,hi,strand) order by j.jid""",
    )


def picks(c, root, parent, part):
    # Existing discovery metrics plus independent local top-250 sets, with
    # identical tie handling to the live query. Restrict windows to positive
    # scores. The unchanged importance list fills the zero-score tail.
    file = root / "web/region" / f"{part}.parquet"
    candidates = [
        f"""select jid from '{file}' where {metric}>0
        qualify row_number() over(partition by known,tier order by {metric} desc,
        rank_score desc,chrom,lo,hi,strand)<=250"""
        for metric in ("rare_score", "repeat_score")
    ]
    candidates.append(f"""select j.jid from '{file}' j semi join '{parent}/web/discover.parquet' d
        using(chrom,lo,hi,strand)""")
    copy(
        c,
        root / "web/picks" / f"{part}.parquet",
        f"select * from '{file}' semi join ({' union all '.join(candidates)}) using(jid)",
    )


def build(root, scratch, parent, workers):
    require_staging(root)
    source = sha(Path(__file__))

    def worker(part):
        begin = time.monotonic()
        marker = root / "base" / part / "ranking.json"
        files = [
            root / "web" / k / f"{part}.parquet"
            for k in ("families", "abundance", "abundance_changes", "protein")
        ]
        inputs = [
            source,
            sha(parent / "manifest.json"),
            sha(root / "families.parquet"),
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
        copy(
            c,
            root / "web/discover.parquet",
            f"""select * from '{root}/web/picks/*.parquet'
        qualify row_number() over(partition by known,tier order by rare_score desc,rank_score desc,chrom,lo,hi,strand)<=250
        or row_number() over(partition by known,tier order by repeat_score desc,rank_score desc,chrom,lo,hi,strand)<=250
        or (chrom,lo,hi,strand) in (select (chrom,lo,hi,strand) from '{parent}/web/discover.parquet')
        order by rank_score desc,chrom,lo,hi,strand""",
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("root", "scratch", "parent"):
        p.add_argument(k, type=Path)
    p.add_argument("--workers", type=int, default=5)
    build(**vars(p.parse_args()))
