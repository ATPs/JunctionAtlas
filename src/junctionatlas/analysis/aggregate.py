"""Prepare discovery profiles, comparison counts and a conservative log-grid BH adjustment."""

from pathlib import Path
import argparse
import json
import time
import duckdb

from . import require_staging, replication
from .index import copy, connect
from .ingest import PARTS, save_json, sha


def macros(c):
    # Round P upwards in steps of 0.01 log10 units. No underflow becomes
    # evidence of exact certainty. Tied bins use their common maximum rank.
    c.execute("""create macro pbin(x) as if(x is null, NULL,
              floor(-100*log10(greatest(1e-300,x)))::usmallint)""")
    c.execute("""create macro magnitude(x,y,n,m) as
        (abs(x-y)*sqrt(least(n,m)/(least(n,m)+5.0)))""")


def summarize(c, groups):
    return f"""with b as (
           select cid,bin,sum(freq)::bigint as freq from {groups} group by cid,bin),
         cumulative as (
           select *,sum(freq) over(partition by cid) as total,
                  sum(freq) over(partition by cid order by bin desc) as r from b)
         select cid,bin,freq,least(1.,min(pow(10.,-bin::double/100.)*total/r)
               over(partition by cid order by bin)) adjusted
         from cumulative order by cid,bin"""


def finalize(root, threads=6):
    require_staging(root)
    web = root / "web"
    with duckdb.connect(config={"threads": threads, "memory_limit": "14GB"}) as c:
        for part in PARTS:
            if not (web / "prepared" / f"{part}.json").is_file():
                raise ValueError("incomplete partition " + part)
        copy(c, root / "adjustment.parquet", summarize(c, f"'{web}/bins/*.parquet'"))
        totals = c.execute(f"""select sum(freq),count(distinct cid),countif(adjusted<0 or adjusted>1 or
           not isfinite(adjusted)) from '{root}/adjustment.parquet'""").fetchone()
        expected = c.execute(
            f"select sum(tested) from '{web}/counts/*.parquet'"
        ).fetchone()[0]
        if totals[0] != expected or totals[2]:
            raise ValueError("inconsistent adjustment universe")
        print("adjustment complete", totals, flush=True)


def prepare(config, root, scratch, part, threads):
    require_staging(root)
    t = time.monotonic()
    c, _ = connect(config, root, scratch / part / "prep", threads)
    # Rank compact group keys only. Wide profile columns are fetched after
    # truncation so common junctions do not force a sort of all measurements.
    c.execute("set memory_limit='36GB'")
    macros(c)
    web = root / "web"
    num = root / "numeric" / part
    marker = web / "prepared" / f"{part}.json"
    marker.parent.mkdir(exist_ok=True, parents=True)
    inputs = {
        p.name: sha(p)
        for p in [num / "summary.json", Path(__file__), Path(replication.__file__)]
    }
    if marker.exists() and json.loads(marker.read_text())["inputs"] == inputs:
        return
    marker.unlink(missing_ok=True)
    report = dict(inputs=inputs)

    def st(name, sql):
        report[name] = copy(c, web / name / f"{part}.parquet", sql)
        print(part, name, report[name], round(time.monotonic() - t, 1), flush=True)

    c.execute(f"create view es as from '{num}/*_effects.parquet'")
    c.execute(f"create view ps as from '{num}/*_profiles.parquet'")
    c.execute(f"create view j as from '{num}/junctions.parquet'")
    st(
        "counts",
        """select cid,count(*) results,count(p) tested,countif(abs(usage_a-usage_b)>=.05) large_effects,
        countif(n_a<1 or n_b<1 or not (usage_a between 0 and 1 and usage_b between 0 and 1)
        or (p is null)<>(ci_low is null) or (p is null)<>(se is null) or (p is not null and
        (se<=0 or not isfinite(se) or p<0 or p>1 or least(n_a,n_b)<3 or df<2 or
           ci_low>usage_a-usage_b+1e-10 or ci_high<usage_a-usage_b-1e-10))) bad
        from es group by cid order by cid""",
    )
    st(
        "bins",
        """select cid,pbin(p) bin,count(*) freq from es where p is not null group by all order by cid,bin""",
    )
    # Narrow physical subsets ahead of window ranking. The complete numerical
    # tables remain available for alternative ranking rules and small effects.
    c.execute("""create temp table contexts as
        select jid,site,gid,covered,conditional,mean,median,mode='gtex' tissue,depth>=30 deep
        from ps p join (select gid,mode from grp) g using(gid)
        where mode='gtex' or (p.covered>=2 and p.conditional>=1 and p.mean>=.03)""")
    st(
        "peaks",
        """with grouped as (select jid,site,
        max(median,2) filter(where tissue) top_two,
        count(*) filter(where tissue) tissues,
        arg_max(gid,struct_pack(m:=median,n:=covered,g:=-gid::bigint)) filter(where conditional>=2) peak_gid,
        max(median) filter(where conditional>=2) peak_usage,
        max(covered) filter(where conditional>=2) unit_max
        from contexts where covered>=3 and deep group by jid,site)
        select jid,site,top_two[1] tissue_peak,top_two[2] runner,tissues,peak_gid,peak_usage,unit_max,
          coalesce(tissues>=5 and tissue_peak>=.15 and tissue_peak-runner>=.1,false) enriched
        from grouped where peak_usage>0 order by jid,site""",
    )
    c.execute("""create temp table display as
        select jid,site,gid from contexts qualify row_number() over(partition by jid,site
        order by tissue desc,covered desc,mean desc,gid)<=80""")
    c.execute("drop table contexts")
    st(
        "profiles",
        """select j.chrom,j.lo,j.hi,j.strand,site_name(d.site) site,d.gid,g.study,g.field,g.label,
          eligible,covered,detected,conditional,reads,depth,mean,median,q1,q3
        from ps d semi join display using(jid,site,gid)
        join grp g using(gid) join j using(jid)
        order by j.lo,j.hi,j.strand,d.site,d.gid""",
    )
    c.execute("drop table display")
    replication.build(c, root, part)
    st(
        "replication",
        f"""select j.chrom,j.lo,j.hi,j.strand,site_name(site) site,
          contrast,scope,r.studies,mean_delta,effects from '{root}/replication/{part}.parquet' r
          join j using(jid) where qualifying or consistency_across_indications order by lo,hi,strand,site""",
    )
    # Pre-select high magnitude contrasts separately by evidence status. All
    # adjusted hits will also be considered at the final ranking pass.
    c.execute("""create temp table eligible as select jid,site,cid,n_a,n_b,usage_a,usage_b,p,se,ci_low,ci_high,
        magnitude(usage_a,usage_b,n_a,n_b) mag
        from es where abs(usage_a-usage_b)>=.05""")
    st(
        "shortlist",
        """select * from eligible qualify row_number() over(partition by jid,site,(p is null)
        order by mag desc,cid)<=if(p is null,16,36)""",
    )
    st(
        "leaders",
        """select e.*,j.known from eligible e join j using(jid)
          qualify row_number() over(partition by cid,known order by mag desc,e.jid,e.site)<=10""",
    )
    report["seconds"] = time.monotonic() - t
    save_json(marker, report)
    print("DONE", part, report["seconds"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("config", "root", "scratch"):
        p.add_argument(k, type=Path)
    p.add_argument("part", choices=[*PARTS, "adjust"])
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    if a.part == "adjust":
        finalize(a.root, a.threads)
    else:
        prepare(**vars(a))
