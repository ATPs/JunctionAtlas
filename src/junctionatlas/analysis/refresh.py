"""Refresh changed registry groups against immutable discovery counts."""

import json
from pathlib import Path

import numpy as np

from .ingest import sha


def changes(c, root, parent, part):
    """Only allow reuse with identical counts, run identities, event paths and kernel."""
    previous = json.loads((parent / "numeric" / part / "summary.json").read_text())[
        "inputs"
    ]
    for f in [
        root / "registry/runs.parquet",
        root / "events/cassette.parquet",
        Path(__file__).with_name("discovery.cpp"),
        Path(__file__).with_name("reduce.cpp"),
    ]:
        if previous[f.name] != sha(f):
            raise ValueError(f"Incompatible refresh input {f.name}")
    for p in [root, parent]:
        h = json.loads((p / "base" / part / "ingest.json").read_text())["inputs"]
        if (
            h["catalog"]
            != json.loads((parent / "manifest.json").read_text())["inputs"]["catalog"]
        ):
            raise ValueError("Counts are from different snapshots")
    if c.execute(f"""select 1 from '{root}/base/{part}/map.parquet' a
        full join '{parent}/base/{part}/map.parquet' b using(jid,src)
        where a.chrom is null or b.chrom is null or
        (a.chrom,a.lo,a.hi,a.strand,a.sid,a.n,a.total) is distinct from
        (b.chrom,b.lo,b.hi,b.strand,b.sid,b.n,b.total) limit 1""").fetchall():
        raise ValueError("Source mapping changed")
    # IDs can be sparse. Compare memberships and units, ignoring display-only labels.
    for alias, p in [("old", parent), ("new", root)]:
        reg = p / "registry"
        c.execute(f"""create temp table {alias}_c as select cid,ga,gb,method,unit,n_matched
            from '{reg}/comparisons.parquet'""")
        c.execute(f"""create temp table {alias}_g as
          with used as (select distinct unnest([ga,gb]) gid,unit from {alias}_c)
          select g.gid,coalesce(unit,'run') unit,g.mode,g.n_donors,list(rid order by rid) members
          from '{reg}/groups.parquet' g join '{reg}/members.parquet' using(gid)
          left join used using(gid) where profile or used.gid is not null group by all""")
    c.execute("""create temp table changed_g as select gid from old_g a full join new_g b using(gid)
        where a is distinct from b""")
    c.execute("""create temp table changed_c as select cid from old_c a full join new_c b using(cid)
        where a is distinct from b or b.ga in (from changed_g) or b.gb in (from changed_g)""")
    # Both comparison arms are refreshed. An unaltered arm can retain other contrasts.
    c.execute("""create temp table refresh_g as from changed_g union
        select unnest([ga,gb]) gid from new_c semi join changed_c using(cid)""")
    return {
        k: [r[0] for r in c.sql(f"from {t} order by 1").fetchall()]
        for k, t in [("gid", "refresh_g"), ("cid", "changed_c")]
    }


def select(groups, contrasts, changed):
    keep = np.isin(groups[:, 0], changed["gid"])
    tests = contrasts[np.isin(contrasts[:, 0], changed["cid"])].copy()
    if not keep[tests[:, 1:3]].all():
        raise ValueError("Missing comparison arm")
    tests[:, 1:3] = (np.cumsum(keep) - 1)[tests[:, 1:3]]
    return groups[keep], tests


def merge(c, parent, part, file, name, tmp, dest):
    exclude = "refresh_g" if name == "profiles" else "changed_c"
    key = "gid" if name == "profiles" else "cid"
    old = parent / "numeric" / part / file
    # Rebuild other contigs in full to remove mitochondrial tests from BH.
    n = c.execute(f"""copy (select * from '{old}' where {key} not in (from {exclude})
            union all from '{tmp}') to '{dest}' (format parquet,compression zstd,compression_level 1)""").fetchone()[
        0
    ]
    tmp.unlink()
    return n
