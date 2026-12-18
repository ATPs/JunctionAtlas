"""Evidence scores and display labels for observed stranded junctions, including singletons."""

import argparse
from pathlib import Path
import json
import time
import tomllib

from .ingest import PARTS, save_json, sha
from .index import connect, copy
from . import require_staging

POINTS = {"support": 20, "usage": 20, "effect": 25, "structure": 15, "replication": 20}


def limits(config):
    weights = POINTS | tomllib.loads(config.read_text()).get("discovery_points", {})
    if (
        weights.keys() != POINTS.keys()
        or any(type(v) != int or v < 0 for v in weights.values())
        or sum(weights.values()) != 100
    ):
        raise ValueError(
            "Expected five nonnegative integer score components totaling 100"
        )
    return weights


def score_macros(c, weights):
    for name, points in weights.items():
        c.execute(f"create macro pts_{name}() as {points}")
    c.execute("""create macro effect_points(mag,hit,sw) as
       round(pts_effect()*(.68*coalesce(mag,0)+if(hit,.16,0)+if(sw,.16,0)),3)::float""")
    c.execute("""create macro grade(hit,delta,n4) as case when hit then 'Adjusted'
             when delta is not null then 'Exploratory' when n4<3 then 'Trace' else 'Supported' end""")


def facts(config, root, scratch, part, threads):
    require_staging(root)
    t = time.monotonic()
    c, _ = connect(config, root, scratch / part / "facts", threads)
    weights = limits(config)
    score_macros(c, weights)
    num = root / "numeric" / part
    web = root / "web"
    out = root / "facts"
    out.mkdir(exist_ok=True)
    marker = out / f"{part}.json"
    inputs = {
        p.name: sha(p)
        for p in [
            Path(__file__),
            web / "prepared" / f"{part}.json",
            num / "summary.json",
        ]
    }
    inputs["points"] = weights
    if (
        marker.exists()
        and json.loads(marker.read_text())["inputs"] == inputs
        and (out / f"{part}.parquet").is_file()
    ):
        return
    marker.unlink(missing_ok=True)

    def stage(label, sql):
        c.execute(sql)
        print(part, label, round(time.monotonic() - t, 2), flush=True)

    stage(
        "edges",
        f"""create temp table j as select * from '{num}/junctions.parquet'
        join '{num}/support.parquet' using(jid) where n1>0 and strand in ('+','-')""",
    )
    stage(
        "loci",
        """create temp table loci as with bins as (
        select gene_id,chrom,strand,symbol,lo,hi,unnest(range(lo//50000,hi//50000+1)) bin from ref.genes)
        select j.jid,arg_min(g.symbol,struct_pack(span:=g.hi-g.lo,id:=g.gene_id)) symbol
        from j join bins g on j.chrom=g.chrom and j.strand=g.strand and j.lo//50000=g.bin
            and j.lo>=g.lo and j.hi<=g.hi group by j.jid""",
    )
    # Site support excludes the target itself. Usage cannot earn points without
    # evidence at the other end of a branching site from at least one competitor.
    stage(
        "branch",
        f"""create temp table branch as
        with candidates as (
        select s.jid,s.site,s.supported-(j.n4>=2)::uinteger competitors,s.covered,
           s.depth,s.numerator,s.high,p.enriched,p.peak_gid,p.peak_usage,
           if(competitors>0 and depth>numerator and covered>0,
             least(1.,sqrt(covered/10.))*least(1.,sqrt((depth-numerator)/20.))*
             sqrt(coalesce(p.peak_usage,numerator/nullif(depth,0))),0.) value_used
        from '{num}/*_sites.parquet' s join (select jid,n4 from j) j using(jid)
        left join '{web}/peaks/{part}.parquet' p using(jid,site)
        where s.site<2 and (s.covered>0 or s.supported>0))
        select jid,site as peak_site,competitors,high,peak_gid,peak_usage,
           coalesce(enriched and competitors>0,false) enriched,
           round(value_used*pts_usage(),3)::float usage_score
        from candidates qualify row_number() over(partition by jid order by
           coalesce(enriched,false) desc,value_used desc,competitors desc,site)=1""",
    )
    stage(
        "annotation",
        f"""create temp table anno as
        with lefts as (select distinct chrom,strand,lo,true as l from ref.introns),
        rights as (select distinct chrom,strand,hi,true as r from ref.introns),
        lr as (select chrom,lo,hi,strand,true as lr_hit from '{web}/context/{part}.parquet'
               where long_read_model_count>0)
        select j.jid,j.chrom,j.lo,j.hi,j.strand,symbol,j.known,
          case when src=3 and j.strand='-' then translate(reverse(raw_motif),'ACGT','TGCA') else raw_motif end motif,
          case when j.known then 'known' when l and r then 'pairing'
          when l then if(j.strand='+','acceptor','donor') when r then if(j.strand='+','donor','acceptor')
          else 'both' end site_class,
          coalesce(lr_hit,false) long_read,
          j.n1,j.n2,j.n4,j.n10,j.n20,j.reads,j.samples,j.donors,j.studies,j.replicated_studies
        from j left join loci using(jid) left join lefts using(chrom,strand,lo)
        left join rights using(chrom,strand,hi) left join lr using(chrom,lo,hi,strand)""",
    )
    n = copy(
        c,
        out / f"{part}.parquet",
        f"""with repeated as (
        select distinct jid,true as rep from '{root}/replication/{part}.parquet' where qualifying)
        select a.*,b.peak_site,coalesce(b.competitors,0) competitors,
          if(b.peak_usage>0,concat(g.study,' · ',g.label,' · ',site_name(b.peak_site)),NULL) peak_label,
          b.peak_usage,coalesce(b.enriched,false) enriched,
          coalesce(b.high>=3 and b.competitors>=2,false) hot,coalesce(rep,false) repeated,
          coalesce(b.usage_score,0)::float usage_score,
          round(pts_support()*least(1.,.18*log10(1+n1)+.07*log10(1+reads)),3)::float support_score,
          round(pts_replication()*(least(.5,.15*log10(1+samples)+.10*log10(1+donors))+
             least(.30,.12*log2(1+replicated_studies))+if(rep,.2,0)),3)::float replication_score,
          round(pts_structure()*(
             if((strand='+' and motif in ('GT-AG','GC-AG','AT-AC')) or
                (strand='-' and motif in ('CT-AC','CT-GC','GT-AT')),.3,0)+
             case when site_class in ('known','pairing') then .3 when site_class='both' then 0 else .15 end+
             if(long_read,.4,0)),3)::float structure_score
        from anno a left join branch b using(jid) left join repeated using(jid)
        left join grp g on g.gid=b.peak_gid order by a.jid""",
    )
    save_json(marker, dict(inputs=inputs, rows=n, seconds=time.monotonic() - t))
    print(part, "facts", n, time.monotonic() - t, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("config", "root", "scratch"):
        p.add_argument(k, type=Path)
    p.add_argument("part", choices=PARTS)
    p.add_argument("--threads", type=int, default=4)
    facts(**vars(p.parse_args()))
