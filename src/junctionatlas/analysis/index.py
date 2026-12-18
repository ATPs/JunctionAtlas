"""Build bounded query materializations. Raw profile and effect files remain immutable."""

import argparse
import json
from pathlib import Path
import time
import tomllib

import duckdb

from .ingest import PARTS, save_json, sha


# Split family error equally between annotated and unannotated edges. For
# unannotated introns use an upper bound on *all* possible oriented endpoints.
def families(c, bases):
    tests = c.execute(
        "select count(*) from cmp where method!='descriptive'"
    ).fetchone()[0]
    known = c.execute(
        "select count(distinct (chrom,lo,hi,strand)) from ref.introns"
    ).fetchone()[0]
    cassette = c.execute("select count(*) from cassette").fetchone()[0]
    return (2 * tests * (2 * known + cassette), 8 * tests * bases**2)


def connect(config, root, scratch, threads):
    cfg = tomllib.loads(config.read_text())
    c = duckdb.connect(
        config={
            "threads": threads,
            "memory_limit": "18GB",
            "temp_directory": str(scratch),
        }
    )
    c.execute("set enable_progress_bar=false")
    c.execute("set preserve_insertion_order=false")
    c.execute(f"attach '{config.parent / cfg['catalog']}' as ref (read_only)")
    c.execute(f"create view cmp as from '{root}/registry/comparisons.parquet'")
    c.execute(f"create view grp as from '{root}/registry/groups.parquet'")
    c.execute(f"create view cassette as from '{root}/events/cassette.parquet'")
    c.execute(
        "create macro site_name(x) as case x when 0 then 'donor' when 1 then 'acceptor' else 'cassette' end"
    )
    with (config.parent / cfg["fai"]).open() as f:
        bases = sum(int(r.split()[1]) for r in f)
    fam = families(c, bases)
    c.execute(f"""create macro correction(pval,annot) as if(pval is null,NULL,
           least(1.,pval*if(annot,{float(fam[0])},{float(fam[1])})))""")
    return c, fam


def copy(c, path, sql):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    n = c.execute(
        f"copy ({sql}) to '{tmp}' (format parquet, compression zstd, row_group_size 16384)"
    ).fetchone()[0]
    tmp.replace(path)
    return n


DEFAULT_WEIGHTS = dict(
    differential=50,
    switch=30,
    enrichment=12,
    repeated=12,
    hotspot=3,
    recurrence=8,
    high_usage=12,
    magnitude=15,
)


def weights(config):
    options = tomllib.loads(config.read_text()).get("highlight_weights", {})
    if set(options) - DEFAULT_WEIGHTS.keys() or any(
        type(x) is not int or not 0 <= x <= 1000 for x in options.values()
    ):
        raise ValueError("Unknown ranking weight or integer outside 0..1000")
    return DEFAULT_WEIGHTS | options


def build(config, root, scratch, part, threads=4):
    from . import require_staging

    require_staging(root)
    from . import replication

    t = time.monotonic()
    c, fam = connect(config, root, scratch / part / "spill", threads)
    web = root / "web"
    num = root / "numeric" / part
    marker = web / "checks" / (part + ".json")
    marker.parent.mkdir(exist_ok=True, parents=True)
    inputs = {
        p.name: sha(p)
        for p in [
            Path(__file__),
            Path(replication.__file__),
            num / "summary.json",
            root / "registry/comparisons.parquet",
            root / "registry/groups.parquet",
        ]
    }
    inputs["weights"] = weights(config)
    if (
        marker.exists()
        and json.loads(marker.read_text())["inputs"] == inputs
        and all(
            (web / d / (part + ".parquet")).exists()
            for d in ("region", "profiles", "effects", "counts", "reverse")
        )
        and (root / "replication" / (part + ".parquet")).exists()
    ):
        return
    marker.unlink(missing_ok=True)
    report = dict(inputs=inputs, family=fam)
    for key, value in inputs["weights"].items():
        c.execute(f"create macro weight_{key}() as {value}")

    def stage(name, sql):
        c.execute(sql)
        print(part, name, round(time.monotonic() - t, 1), flush=True)

    c.execute(
        f"create view js as from '{num}/junctions.parquet' join '{num}/support.parquet' using(jid)"
    )
    c.execute(f"create view es as from '{num}/*_effects.parquet'")
    c.execute(f"create view ps as from '{num}/*_profiles.parquet'")
    c.execute(f"create view ss as from '{num}/*_sites.parquet'")
    stage(
        "candidates",
        """create table j as
        select * from js where strand in ('+','-') and n1>0 and (known or n4>=3)""",
    )
    stage(
        "local",
        """create table local_stats as
        select jid,site, supported-1 as competitors,covered,depth,numerator,high,
        depth>=100 and depth-numerator>=20 and supported>=2 and covered>=5 as informative
        from ss where site<2 and profiled=1""",
    )
    # Retain all covered GTEx groups and strong observations in other contexts.
    # All group statistics before display filtering are in numeric/.
    stage(
        "contexts",
        """create table contexts as
        select p.*,g.mode from ps p join (select gid,mode from grp) g using(gid)
        where (g.mode='gtex' or (p.covered>=3 and p.conditional>=2 and p.mean>=0.05))""",
    )
    stage(
        "peak",
        """create table peaks as
        with values_by_group as (
        select p.jid,p.site,gid,median,mode,p.covered,p.conditional,
          row_number() over (partition by p.jid,p.site,mode order by median desc, p.covered desc,gid) r
        from contexts p join local_stats s using(jid,site)
        where informative and p.covered>=10 and p.depth>=200 and (p.conditional>=3 or mode='gtex')),
        ranked as (select jid,site,
            max(median) filter(where mode='gtex' and r=1)-
            max(median) filter(where mode='gtex' and r=2) gap,
            count(*) filter(where mode='gtex') nt,max(median) filter(where mode='gtex') top_tissue,
            max(median) filter(where conditional>=3) peak_usage,
            arg_max(gid,struct_pack(m:=median,n:=covered,g:=-gid::bigint)) filter(where conditional>=3) peak_gid
            from values_by_group group by all)
        select jid,site,peak_gid,peak_usage,coalesce(nt>=5 and gap>=.15 and top_tissue>=.2,false) enriched
        from ranked qualify row_number() over(partition by jid order by enriched desc,peak_usage desc,site)=1""",
    )
    report["profiles"] = copy(
        c,
        web / "profiles" / f"{part}.parquet",
        """
        with display as (select * from contexts qualify row_number() over
        (partition by jid,site order by (mode='gtex') desc,covered desc,gid)<=80)
        select j.chrom,j.lo,j.hi,j.strand,site_name(d.site) site,d.gid,g.study,g.field,g.label,
          eligible,covered,detected,conditional,reads,depth,mean,median,q1,q3
        from display d join grp g using(gid) join (select jid,chrom,lo,hi,strand from j) j using(jid)
        order by j.lo,j.hi,j.strand,d.site,d.gid""",
    )
    c.execute("drop table contexts")
    stage(
        "contrasts",
        """create table changes as
        select e.*,j.known,usage_a-usage_b delta,correction(p,j.known) as adjusted
        from es e join (select jid,known from j) j using(jid)
        where abs(usage_a-usage_b)>=0.10""",
    )
    # Opposite edges must exchange dominance at the same physical site, for
    # the same comparison, and each must pass the global family criterion.
    stage(
        "switches",
        """create table switches as
        with sig as (
            select e.jid,site,cid,sign(delta) d,j.chrom,j.strand,
            if((site=0)=(j.strand='+'),j.lo,j.hi) pos from changes e join j using(jid)
            where site<2 and adjusted<=.05 and greatest(usage_a,usage_b)>=.6 and least(usage_a,usage_b)<=.4)
        select distinct a.jid,a.site,a.cid from sig a join sig b using(site,cid,chrom,strand,pos)
        where a.d=-b.d""",
    )
    stage(
        "best",
        """create table best as
        select e.jid,e.site,e.cid,e.adjusted,e.delta,s.cid is not null as switched,
          e.n_a,e.n_b from changes e left join switches s using(jid,site,cid)
        qualify row_number() over(partition by e.jid order by (s.cid is not null) desc,
           coalesce(e.adjusted<=.05,false) desc, (e.p is not null) desc,
           (least(n_a,n_b)>=10) desc,abs(delta) desc,least(n_a,n_b) desc,e.site,e.cid)=1""",
    )
    report["effects"] = copy(
        c,
        web / "effects" / f"{part}.parquet",
        """
        with display as (select e.* from changes e
          qualify row_number() over(partition by jid,site order by coalesce(adjusted<=.05,false) desc,
          (p is not null) desc, (least(n_a,n_b)>=10) desc,abs(delta) desc,cid)<=60)
        select j.chrom,j.lo,j.hi,j.strand,site_name(e.site) site,e.cid,
         label_a arm_a,label_b arm_b,delta,adjusted,n_a,n_b,usage_a,usage_b,ci_low,ci_high,p,method,study
        from display e join cmp c using(cid) join j using(jid)
        order by j.lo,j.hi,j.strand,e.site,e.cid""",
    )
    report["contrasts"] = copy(
        c,
        web / "counts" / f"{part}.parquet",
        """
        select cid,count(*) results,count(p) tested,countif(abs(usage_a-usage_b)>=.1) large_effects
        from es group by cid order by cid""",
    )
    report["significant"] = c.execute(
        "select count(*),count(distinct jid) from changes where adjusted<=.05"
    ).fetchone()
    report["switches"] = c.execute(
        "select count(distinct jid) from switches"
    ).fetchone()[0]
    replication.build(c, root, part)
    copy(
        c,
        web / "replication" / f"{part}.parquet",
        f"""select j.chrom,j.lo,j.hi,j.strand,site_name(site) site,
          contrast,scope,repl.studies,mean_delta, effects from '{root}/replication/{part}.parquet' repl
          join j using(jid) where qualifying or consistency_across_indications order by lo,hi,strand,site""",
    )
    stage(
        "replication",
        f"""create table repeated as select distinct jid from '{root}/replication/{part}.parquet' where qualifying""",
    )
    # Name the annotated host, or the smallest same-strand span that contains
    # both ends. Co-localization of a novel edge is not transcript membership.
    stage(
        "loci",
        """create table loci as
        with bins as (select gene_id,chrom,strand,symbol,lo,hi,
            unnest(range(lo//100000,hi//100000+1)) bin from ref.genes)
        select j.jid,arg_min(g.symbol,struct_pack(span:=g.hi-g.lo,id:=g.gene_id)) symbol
        from j join bins g on j.chrom=g.chrom and j.strand=g.strand and j.lo//100000=g.bin
            and j.lo>=g.lo and j.hi<=g.hi group by j.jid""",
    )
    stage(
        "region",
        """create table region as
        with lefts as (select distinct chrom,strand,lo,true as l from ref.introns),
        rights as (select distinct chrom,strand,hi,true as r from ref.introns),
        tagged as (select j.jid,j.chrom,j.lo,j.hi,j.strand,symbol,j.known,
          case when src=3 and j.strand='-' then translate(reverse(raw_motif),'ACGT','TGCA') else raw_motif end motif,
          case when j.known then 'known' when l and r then 'pairing'
          when l then if(j.strand='+','acceptor','donor') when r then if(j.strand='+','donor','acceptor')
          else 'both' end site_class,
          j.n1,j.n2,j.n4,j.n10,j.n20,j.reads,j.samples,j.donors,j.studies,j.replicated_studies,
          if(coalesce(b.site,p.site,s.site) is null,NULL,site_name(coalesce(b.site,p.site,s.site))) as site,b.cid,c.label_a arm_a,c.label_b arm_b,b.delta,b.adjusted,
          if(p.peak_usage>0,concat(g.study,' · ',g.label,' · ',site_name(p.site)),NULL) peak_label,
          nullif(p.peak_usage,0) peak_usage,coalesce(f.competitors,s.competitors,0) competitors,
          coalesce(b.adjusted<=.05,false) diff,coalesce(b.switched,false) sw,
          j.replicated_studies>=2 recurrent,coalesce(p.peak_usage>=.2,false) high_usage,
          coalesce(p.enriched,false) enriched,coalesce(s.competitors>=2 and s.high>=5 and s.informative,false) hot,
          repeated.jid is not null rep
        from j left join loci using(jid) left join lefts using(chrom,strand,lo) left join rights using(chrom,strand,hi)
        left join best b using(jid) left join peaks p using(jid) left join grp g on g.gid=p.peak_gid
        left join cmp c on c.cid=b.cid left join repeated on j.jid=repeated.jid
        left join local_stats f on f.jid=j.jid and f.site=coalesce(b.site,p.site)
        left join (select * from local_stats qualify row_number() over(partition by jid order by informative desc,competitors desc,site)=1) s on s.jid=j.jid)
        select * exclude(diff,sw,recurrent,high_usage,enriched,hot,rep),
          concat_ws(',',if(diff,'Differential',NULL),if(sw,'Switch',NULL),
            if(recurrent and not known,'Recurrent',NULL),if(high_usage and not known,'High usage',NULL),
            if(enriched,'Tissue enriched',NULL),if(hot,'Hotspot',NULL),if(rep,'Repeated direction',NULL),
            if(not known,'Unannotated',NULL)) badges,
          (diff::int*weight_differential()+sw::int*weight_switch()+enriched::int*weight_enrichment()+
            rep::int*weight_repeated()+hot::int*weight_hotspot()+
            if(known,0,recurrent::int*weight_recurrence()+high_usage::int*weight_high_usage())+if(diff,abs(delta)*weight_magnitude(),0)+
            log10(n4+1))::float rank_score from tagged""",
    )
    report["region"] = copy(
        c, web / "region" / f"{part}.parquet", "from region order by lo,hi,strand,chrom"
    )
    report["candidates"] = copy(
        c,
        web / "reverse" / f"{part}.parquet",
        """
        with top_rows as (select e.* from changes e qualify row_number() over(partition by cid,known
           order by coalesce(adjusted<=.05,false) desc,(least(n_a,n_b)>=10) desc,abs(delta) desc,jid,site)<=30)
        select r.* exclude(jid,cid,site,arm_a,arm_b,delta,adjusted,badges,rank_score),e.cid,site_name(e.site) site,
           label_a arm_a,label_b arm_b,e.delta,e.adjusted,e.n_a,e.n_b,e.usage_a,e.usage_b,
           e.ci_low,e.ci_high,e.p,c.method,c.study,
           concat_ws(',',if(e.adjusted<=.05,'Differential',NULL),if(s.cid is not null,'Switch',NULL),
           if(not e.known,'Unannotated',NULL)) badges,
           (if(e.adjusted<=.05,weight_differential(),0)+if(least(e.n_a,e.n_b)>=10,10,0)+abs(e.delta)*10) rank_score
        from top_rows e join region r using(jid) join cmp c on c.cid=e.cid left join switches s
        on e.jid=s.jid and e.site=s.site and e.cid=s.cid order by e.cid,rank_score desc,lo,hi""",
    )
    report["seconds"] = time.monotonic() - t
    save_json(marker, report)
    print(part, report, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ["config", "root", "scratch"]:
        p.add_argument(name, type=Path)
    p.add_argument("part", choices=PARTS)
    p.add_argument("--threads", type=int, default=4)
    build(**vars(p.parse_args()))
