"""Re-estimate entire frozen families from unselected counts, retaining missing arms."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import duckdb
import numpy as np

from . import require_staging
from .ingest import PARTS, save_json, sha
from .abundance import partition_inputs
from .longitudinal import _collect, _units


def study_units(root, samples):
    with duckdb.connect(config={"threads": 4}) as c:
        lookup, _ = _units(c, root / "registry", samples)
        c.register(
            "link", {"rid": np.flatnonzero(lookup >= 0), "uid": lookup[lookup >= 0]}
        )
        c.execute(f"""create temp table membership as
        select f.family,c.cid,r.rid,((m.gid=c.ga)<>f.reverse)::int arm,
        f.family='hcc_tumor_normal' paired,
        case when paired then u.donor
        when c.study='SRP108496' then nullif(regexp_extract(s.title,'^(IPF|HC)[1-3]'),'')
        when c.study='SRP073813' then nullif(regexp_extract(s.title,'^X[0-9]+'),'') else coalesce(r.analysis_donor,r.sample_id) end identity_key,
        case when paired then 'paired donor' when c.study='SRP108496' then 'putative donor' when r.analysis_donor is not null or c.study='SRP073813' then 'donor' else 'sample' end unit
        from '{root}/families.parquet' f join comparisons c using(cid)
        join members m on m.gid in (c.ga,c.gb) join runs r using(rid)
        left join specimen.sample_info s on (s.dataset,s.rail_id)=(r.dataset,r.rail_id)
        left join link l using(rid) left join units u using(uid)
        where not r.scope_flag and r.junction_count>0 and r.run is distinct from 'SRR6342033'""")
        for check in [
            "where identity_key is null",
            "group by rid having count(*)>1",
            "group by cid having count(distinct arm)<>2 or count(distinct unit)<>1",
            "where not paired group by cid,identity_key having count(distinct arm)>1",
        ]:
            if c.execute(f"select 1 from membership {check}").fetchall():
                raise ValueError(check)
        if (
            c.execute("select count(distinct cid) from membership").fetchone()
            != c.execute(f"select count(*) from '{root}/families.parquet'").fetchone()
        ):
            raise ValueError("Selected cohort absent")
        c.execute("""create temp table numbered as
            select *, (dense_rank() over(order by cid,arm,identity_key)-1)::integer uid from membership""")
        ids = c.sql("select rid,uid from numbered").fetchnumpy()
        lookup.fill(-1)
        if ids["uid"].max() > 32767:
            raise ValueError("Cohort too large for lookup")
        lookup[ids["rid"]] = ids["uid"]
        return lookup, c.sql(
            "select distinct family,cid,uid,arm,paired,unit,identity_key from numbered"
        ).to_arrow_table()


# Depth includes even weak competing edges. Restrict candidate *sites* once per family.
# Preserve covered zeros, weak, opposite and unmeasurable arms for each chosen edge.
def estimate(c, mapping, counts, units):
    c.register("cohort", units)
    c.register("selected", counts)
    c.execute(f"""create temp table numer as
        with sums as (select jid,uid,sum(reads)::bigint as reads from selected group by all)
        select j.jid,j.chrom,j.strand,u.family,u.uid,n.reads,
               if(strand='+',lo,hi) as donor,if(strand='+',hi,lo) as acceptor
        from sums n join cohort u using(uid) join '{mapping}' j using(jid)
        where j.chrom<>'chrM' and strand in ('+','-')""")
    for site in ("donor", "acceptor"):
        c.execute(f"""create or replace temp table support as
          select jid,chrom,strand,family,{site} pos from numer where reads>=4 group by 1,2,3,4,5
          qualify count(*) over(partition by chrom,strand,family,pos)>=2""")
        c.execute(f"""create or replace temp table covered as
          with depth as (
            select chrom,strand,family,{site} pos,uid,sum(reads)::bigint depth
            from numer group by all having sum(reads)>=10
          ), d as (select * from depth join cohort using(uid,family))
          select * from d qualify not paired or count(*) over
              (partition by chrom,strand,cid,pos,identity_key)=2""")
        c.execute(f"""create temp table {site}_result as
          with vals as (
            select s.jid,c.cid,c.unit,d.arm,coalesce(n.reads,0) reads,d.depth
            from support s join (select distinct family,cid,unit from cohort) c using(family)
            left join covered d using(chrom,strand,family,pos,cid,unit)
            left join numer n on n.jid=s.jid and n.uid=d.uid
          ), stats as (select jid,cid,unit,'{site}' as site,
            count(*) filter(arm=1)::integer n_a,count(*) filter(arm=0)::integer n_b,
            count(*) filter(arm=1 and reads=0)::integer zero_a,count(*) filter(arm=0 and reads=0)::integer zero_b,
            coalesce(sum(reads) filter(arm=1),0)::bigint reads_a,coalesce(sum(reads) filter(arm=0),0)::bigint reads_b,
            coalesce(sum(depth) filter(arm=1),0)::bigint depth_a,coalesce(sum(depth) filter(arm=0),0)::bigint depth_b,
            avg(reads/depth) filter(arm=1) usage_a,avg(reads/depth) filter(arm=0) usage_b,
            count(*) filter(reads>=4)::integer detected,
            count(*) filter(depth-reads>=4)::integer competing
            from vals group by all)
          select *,if(least(n_a,n_b)>=2,usage_a-usage_b,null) delta from stats""")


def build(root, scratch, samples, workers):
    require_staging(root)
    lookup, units = study_units(root, samples)
    print(units.num_rows, "arm units", int((lookup >= 0).sum()), "runs", flush=True)
    inputs = [
        sha(x)
        for x in (
            Path(__file__),
            Path(__file__).with_name("longitudinal.py"),
            root / "families.parquet",
            root / "registry/manifest.json",
            samples,
        )
    ]
    folder = root / "web/families"
    folder.mkdir(exist_ok=True)

    def one(part):
        mark = root / "base" / part / "families.json"
        dest = folder / f"{part}.parquet"
        part_inputs = inputs + partition_inputs(root, part)
        if (
            mark.exists()
            and json.loads(mark.read_text())["inputs"] == part_inputs
            and dest.exists()
        ):
            return
        start = time.monotonic()
        if json.loads((scratch / part / "ingest.json").read_text()) != json.loads(
            (root / "base" / part / "ingest.json").read_text()
        ):
            raise ValueError(f"Mismatched ingest markers in {part}")
        counts = _collect(scratch / part, lookup)
        with duckdb.connect(config={"threads": 5, "memory_limit": "30GB"}) as c:
            c.execute("set enable_progress_bar=false")
            estimate(c, root / "numeric" / part / "junctions.parquet", counts, units)
            n = c.execute(f"""copy (select * from (from donor_result union all from acceptor_result)
                            order by jid,site,cid) to '{dest}' (format parquet,compression zstd,row_group_size 16384)""").fetchone()[
                0
            ]
        save_json(
            mark,
            dict(
                inputs=part_inputs,
                seconds=time.monotonic() - start,
                rows=n,
                counts=counts.num_rows,
            ),
        )
        print(part, n, round(time.monotonic() - start, 2), flush=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one, ["chr21", *[p for p in PARTS if p != "chr21"]]))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("root", "scratch", "samples"):
        p.add_argument(name, type=Path)
    p.add_argument("--workers", type=int, default=5)
    build(**vars(p.parse_args()))
