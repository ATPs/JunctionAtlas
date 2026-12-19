"""Calibrated discovery priorities for concentrated signals, including single studies."""

import argparse
import json
from pathlib import Path

import duckdb

from . import require_staging
from .index import copy
from .ingest import PARTS, save_json, sha
from .serving import CONTROL_FILTER

MODEL = "concentration-v2"


def candidates(c, root, parent, part):
    """Keep detection, comparison advantage and assay evidence on the same group."""
    return copy(
        c,
        root / "rare_inputs" / f"{part}.parquet",
        f"""
    with profiles as (
        select jid,gid,detected,eligible,specificity,
            detected/eligible * detected/(detected+3.) as concentration,
            if(assay is null,1.,0.35) protocol_factor
        from '{root}/web/abundance/{part}.parquet' left join '{root}/assays.parquet' using(gid)
        where detected>0
    ), peaks as (
        select *,concentration*(0.6+0.4*specificity)*protocol_factor peak
        from profiles
        qualify row_number() over(partition by jid order by peak desc,detected desc,gid)=1
    )
    select '{part}' part,j.jid,p.gid,j.known,g.study,g.dataset,
        p.detected,p.eligible,p.specificity,
        100*peak
        * (0.65 + 0.25*j.structure_score/15 + if(j.symbol is null,0,0.10))
        * (0.75 + 0.25*least(1.,greatest(0,j.replicated_studies::bigint-1)/2.))
        / sqrt(1.+j.n4/200.+greatest(0,j.studies::bigint-1)/12.) as raw_score
    from peaks p join '{parent}/web/region/{part}.parquet' j using(jid)
    join '{root}/registry/groups.parquet' g using(gid)
    where not {CONTROL_FILTER}
    order by j.jid""",
    )


def calibrate(c, root):
    """Soft discount for additional candidates from one accession, no hard quota."""
    folder = root / "rare_rank"
    folder.mkdir(exist_ok=True)
    c.execute(f"""create temp table calibrated as
      with ordered as (
        select *,row_number() over(partition by known,dataset,study
          order by raw_score desc,part,jid) study_rank from '{root}/rare_inputs/*.parquet'
      )
      select part,jid,gid,study_rank,raw_score,specificity,
          round(raw_score/(1+0.12*log2(1+(study_rank-1)/4.)),5)::float rare_score
      from ordered order by part,jid
    """)
    for part in PARTS:
        copy(
            c,
            folder / f"{part}.parquet",
            f"select * exclude(part) from calibrated where part='{part}' order by jid",
        )


def build(root, scratch, parent):
    require_staging(root)
    sources = [
        sha(Path(__file__)),
        sha(Path(__file__).with_name("serving.py")),
        sha(root / "registry/groups.parquet"),
        sha(root / "assays.parquet"),
    ]
    with duckdb.connect(
        config={
            "threads": 10,
            "memory_limit": "30GB",
            "temp_directory": str(scratch / "rare"),
        }
    ) as c:
        c.execute("set enable_progress_bar=false")
        keys = {}
        for part in PARTS:
            keys[part] = [
                sha(root / f"web/abundance/{part}.parquet"),
                sha(parent / f"web/region/{part}.parquet"),
            ]
            stamp = root / "base" / part / "rare.json"
            if not (
                stamp.exists()
                and json.loads(stamp.read_text()) == sources + keys[part]
                and (root / "rare_inputs" / f"{part}.parquet").exists()
            ):
                print(part, candidates(c, root, parent, part), flush=True)
                save_json(stamp, sources + keys[part])
        # Only the final, complete genome can determine a study rank.
        marker = root / "rare.json"
        marker.unlink(missing_ok=True)
        calibrate(c, root)
        for part in PARTS:
            file = root / "rare_rank" / f"{part}.parquet"
            expected = c.execute(
                f"select count(*) from '{root}/rare_inputs/{part}.parquet'"
            ).fetchone()[0]
            n, bad = (
                c.execute(f"""select count(*),countif(rare_score not between 0 and 100 or not isfinite(rare_score))
                from '{file}'""").fetchone()
            )
            if n != expected or bad:
                raise ValueError(f"Invalid rare scores for {part}")
        save_json(marker, dict(model=MODEL, inputs=sources, partitions=keys))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("root", "scratch", "parent"):
        parser.add_argument(k, type=Path)
    build(**vars(parser.parse_args()))
