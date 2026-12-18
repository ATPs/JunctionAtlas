"""Materialize comparison and genome-wide evidence after per-contrast adjustment."""

import argparse
import json
import time
from pathlib import Path
import pyarrow.parquet as pq

from . import require_staging
from .ingest import PARTS, save_json, sha
from .index import connect, copy
from .priority import score_macros, limits
from .aggregate import macros


# The same components and criteria apply in both directions of the index.
def ranked_sql(join, extra=False):
    return f"""with linked as (select f.*,b.site as role,b.cid,b.n_a,b.n_b,b.usage_a,b.usage_b,
        b.ci_low,b.ci_high,b.p,b.se,b.adjusted,b.usage_a-b.usage_b as delta,
        coalesce(b.adjusted<=.05,false) hit,coalesce(b.switched,false) sw,
        effect_points(b.mag,b.adjusted<=.05,b.switched) effect_score
        from fact f {join})
        select a.jid,a.chrom,a.lo,a.hi,a.strand,a.symbol,a.known,a.motif,a.site_class,
         a.n1,a.n2,a.n4,a.n10,a.n20,a.reads,a.samples,a.donors,a.studies,a.replicated_studies,
         a.usage_score,a.effect_score,a.structure_score,a.replication_score,a.support_score,
         round(a.usage_score+a.effect_score+a.structure_score+a.replication_score+a.support_score,3)::float rank_score,
         a.peak_label,a.peak_usage,a.competitors,
         if(coalesce(a.role,a.peak_site) is null,NULL,site_name(coalesce(a.role,a.peak_site))) as site,
         a.cid,c.label_a arm_a,c.label_b arm_b,a.delta,a.adjusted,a.n_a,a.n_b,
         if(a.cid is null,null,if(a.p is null,'descriptive',c.method)) as method,c.study,a.p,a.se,
         {"a.usage_a,a.usage_b,a.ci_low,a.ci_high," if extra else ""}
         grade(a.hit,a.delta,a.n4) tier,
         concat_ws(',',if(a.hit,'Differential',null),if(a.sw,'Switch',null),
           if(a.delta is not null and not a.hit,'Exploratory',null),
           if(not a.known and a.replicated_studies>=2,'Recurrent',null),
           if(not a.known and a.peak_usage>=.15 and a.competitors>0 and a.usage_score>=4 and a.peak_others>=10 and a.peak_units>=5,'High usage',null),
           if(a.enriched,'Tissue enriched',null),if(a.hot,'Hotspot',null),
           if(a.repeated,'Repeated direction',null),if(a.long_read,'Long read',null),
           if(a.n4<3,'Trace',null),if(not a.known,'Unannotated',null)) badges
        from linked a left join cmp c on a.cid=c.cid"""


def build(config, root, scratch, part, threads=5):
    require_staging(root)
    t = time.monotonic()
    c, _ = connect(config, root, scratch / part / "ranking", threads)
    macros(c)
    score_macros(c, limits(config))
    web = root / "web"
    num = root / "numeric" / part
    marker = web / "checks" / f"{part}.json"
    marker.parent.mkdir(exist_ok=True, parents=True)
    inputs = {
        p.name: sha(p)
        for p in [Path(__file__), root / "adjustment.parquet", num / "summary.json"]
    }
    inputs["facts_hash"] = sha(root / "facts" / f"{part}.json")
    if marker.exists() and json.loads(marker.read_text())["inputs"] == inputs:
        return
    marker.unlink(missing_ok=True)
    report = dict(inputs=inputs)

    def stage(name, sql):
        c.execute(sql)
        print(part, name, round(time.monotonic() - t, 2), flush=True)

    def output(name, sql):
        k = {"reverse": "candidates"}.get(name, name)
        report[k] = copy(c, web / name / f"{part}.parquet", sql)
        print(part, name, report[k], round(time.monotonic() - t, 2), flush=True)

    # Penalize a near-100% peak if alternatives are scarce in that specific
    # group. Preserve the underlying median and sparse-context evidence.
    c.execute(f"""create temp table peak_support as
        select p.jid,p.site,p.depth-p.reads as peak_others,p.covered as peak_units
        from '{num}/*_profiles.parquet' p join '{web}/peaks/{part}.parquet' k
        on p.jid=k.jid and p.site=k.site and p.gid=k.peak_gid""")
    c.execute(f"""create view fact as
        select j.* exclude(usage_score),coalesce(g.peak_others,0) peak_others,coalesce(g.peak_units,0) peak_units,
        round(j.usage_score * if(j.peak_usage is null,0.5,
          sqrt(least(1.,coalesce(g.peak_others,0)/20.)*least(1.,coalesce(g.peak_units,0)/10.))),3)::float usage_score
        from '{root}/facts/{part}.parquet' j left join peak_support g
        on j.jid=g.jid and j.peak_site=g.site""")
    c.execute(f"create view bh as from '{root}/adjustment.parquet'")
    c.execute(f"create view es as from '{num}/*_effects.parquet'")
    # Restrict the adjustment join to bins observed in this partition.
    stage(
        "adjustment",
        f"""create temp table adj as select cid,bin,adjusted
        from '{web}/bins/{part}.parquet' join bh using(cid,bin)""",
    )
    stage(
        "hits",
        """create temp table hits as select jid,site,e.cid,n_a,n_b,usage_a,usage_b,p,se,ci_low,ci_high,
        magnitude(usage_a,usage_b,n_a,n_b) mag,adjusted
        from (select * from es where p<=.05 and abs(usage_a-usage_b)>=.05) e
        join (select * from adj where adjusted<=.05) a on e.cid=a.cid and pbin(e.p)=a.bin""",
    )
    report["significant"] = c.execute(
        "select count(*),count(distinct jid) from hits"
    ).fetchone()
    stage(
        "switches",
        """create temp table switches as with sig as (
        select e.jid,e.site,e.cid,sign(usage_a-usage_b) d,j.chrom,j.strand,
        if((e.site=0)=(j.strand='+'),j.lo,j.hi) pos from hits e join fact j using(jid)
        where e.site<2 and greatest(usage_a,usage_b)>=.6 and least(usage_a,usage_b)<=.4)
        select distinct a.jid,a.site,a.cid from sig a join sig b using(site,cid,chrom,strand,pos) where a.d=-b.d""",
    )
    report["switches"] = c.execute(
        "select count(distinct jid) from switches"
    ).fetchone()[0]
    # Always include adjusted hits, even if they were outside the short list.
    stage(
        "effects",
        f"""create temp table candidates as with combined as (
        select * from hits union all
        select e.*,a.adjusted from '{web}/shortlist/{part}.parquet' e
        left join adj a on e.cid=a.cid and pbin(e.p)=a.bin
        where a.adjusted is null or a.adjusted>.05)
        select e.*,s.cid is not null switched from combined e left join switches s using(jid,site,cid)""",
    )
    stage(
        "order",
        """create temp table selected as select *,
        row_number() over(partition by jid order by switched desc,coalesce(adjusted<=.05,false) desc,
           mag desc,abs(usage_a-usage_b) desc,site,cid) priority
        from candidates qualify priority<=120""",
    )
    c.execute("drop table candidates")
    stage("best", """create temp table best as from selected where priority=1""")
    output(
        "effects",
        """select j.chrom,j.lo,j.hi,j.strand,site_name(e.site) site,e.cid,
        c.label_a arm_a,c.label_b arm_b,usage_a-usage_b delta,e.adjusted,n_a,n_b,usage_a,usage_b,
        ci_low,ci_high,e.p,e.se,if(e.p is null,'descriptive',method) as method,c.study
        from selected e join fact j using(jid) join cmp c using(cid) order by j.lo,j.hi,j.strand,e.priority""",
    )
    c.execute("drop table selected")
    stage(
        "comparison",
        f"""create temp table compared as with combined as (
        select h.*,f.known from hits h join fact f using(jid) union all by name
        select e.*,a.adjusted from '{web}/leaders/{part}.parquet' e left join adj a
        on e.cid=a.cid and pbin(e.p)=a.bin where a.adjusted is null or a.adjusted>.05)
        select e.*,s.cid is not null switched from combined e left join switches s using(jid,site,cid)
        qualify row_number() over(partition by e.cid,e.known order by (s.cid is not null) desc,
            coalesce(e.adjusted<=.05,false) desc,mag desc,e.jid,e.site)<=10""",
    )
    output(
        "reverse",
        ranked_sql("join compared b using(jid)", True)
        + " order by cid,rank_score desc,lo,hi,site",
    )
    c.execute("drop table compared")
    output(
        "region",
        ranked_sql("left join best b using(jid)") + " order by lo,hi,strand,chrom",
    )
    for name in ("counts", "profiles"):
        report[{"counts": "contrasts"}.get(name, name)] = pq.ParquetFile(
            web / name / f"{part}.parquet"
        ).metadata.num_rows
    report["seconds"] = time.monotonic() - t
    save_json(marker, report)
    print("DONE", part, report, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("config", "root", "scratch"):
        p.add_argument(k, type=Path)
    p.add_argument("part", choices=PARTS)
    p.add_argument("--threads", type=int, default=5)
    build(**vars(p.parse_args()))
