"""Map reviewed run-level assay evidence to stable group membership."""

import argparse
from pathlib import Path

import duckdb

from . import require_staging
from .index import copy


def build(root: Path, decisions: Path, registry: Path | None = None) -> int:
    """Write specialized assay annotations only for fully classified groups.

    Decisions identify runs by compilation and rail ID. Every group's members
    must be covered by reviewed evidence so ordinary RNA-seq signals in mixed
    groups retain their eligibility.
    """
    require_staging(root)
    registry = registry or root / "registry"
    with duckdb.connect(config={"threads": 4}) as c:
        for table in ("groups", "members", "runs"):
            c.from_parquet(str(registry / f"{table}.parquet")).create_view(table)
        c.execute(
            """create temp table decisions as select * from read_csv(?, delim='\t',
            header=true, all_varchar=true, types={'rail_id':'UINTEGER'})""",
            [str(decisions)],
        )
        for message, query in {
            "duplicate assay decisions": """
                select dataset,rail_id from decisions group by all having count(*)>1
            """,
            "invalid assay decision": """
                select * from decisions where nullif(trim(assay),'') is null
                   or nullif(trim(reason),'') is null
            """,
            "unknown run": """
                select d.dataset,d.rail_id from decisions d
                left join runs r using(dataset,rail_id)
                where r.rid is null or d.run is distinct from r.run
                   or d.study is distinct from r.study
            """,
        }.items():
            if c.execute(query).fetchone() is not None:
                raise ValueError(message)
        return copy(
            c,
            root / "assays.parquet",
            """select g.gid,
                case when count(distinct a.assay)=1 then min(a.assay)
                    else 'Multiple specialized assays' end assay,
                string_agg(distinct a.reason, ' | ' order by a.reason) reason
            from groups g join members m using(gid)
            join runs r using(rid)
            left join decisions a on a.dataset=r.dataset and a.rail_id=r.rail_id
            group by g.gid, g.n_runs
            having count(*)=g.n_runs and count(a.assay)=g.n_runs
            order by g.gid""",
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("decisions", type=Path)
    p.add_argument("--registry", type=Path)
    print(build(**vars(p.parse_args())))
