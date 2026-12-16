"""Bounded reads from one chromosome of one immutable compilation."""

from pathlib import Path
import hashlib
from .query import COHORTS, QueryError, Unavailable, junction_key
from .locus import rows


def files(c, cfg, dataset, chrom):
    folder = Path(cfg["raw"]) / dataset
    group = (
        chrom
        if chrom in {"chr" + str(i) for i in range(1, 23)} | {"chrX", "chrY"}
        else "other"
    )
    manifest = (folder / "_manifest.json").read_bytes()
    stamp = c.execute(
        "SELECT manifest_sha256 FROM sources WHERE dataset=?", [dataset]
    ).fetchone()
    if not stamp or hashlib.sha256(manifest).hexdigest() != stamp[0]:
        raise Unavailable("Compilation changed. Revalidate the catalog.")
    result = {}
    for part, size, name in c.execute(
        "SELECT read_group,bytes,relative_path FROM junction_files WHERE dataset=? AND chrom=?",
        [dataset, group],
    ).fetchall():
        path = Path(cfg["raw"]) / name
        if path.stat().st_size != size:
            raise Unavailable("Unexpected Parquet file size.")
        result[part] = str(path)
    if set(result) != {"junction", "1", "2", "3", "gt3"}:
        raise Unavailable("Incomplete chromosome partitions.")
    return result


def cohort_filter(q):
    params = [COHORTS[q.cohort]]
    cond = ["dataset=?"]
    if q.cohort != "gtex":
        cond.append("strategy=?")
        params.append("smartseq" if q.cohort == "smartseq" else "bulk")
    if q.cohort == "ccle":
        cond.append("cell_line IS NOT NULL AND cell_line<>''")
    for field, vals in q.filters().items():
        cond.append(f"{field} IN (SELECT unnest(?))")
        params.append(vals)
    return " AND ".join(cond), params


def options(c, q, field, prefix):
    if field not in ("cell_line", "study", "tissue") or len(prefix) > 160:
        raise QueryError("Invalid metadata filter.")
    cond, args = cohort_filter(q)
    return rows(
        c,
        f"""SELECT {field} AS label,count(*) AS n FROM samples
        WHERE {cond} AND junction_count>0 AND {field} IS NOT NULL
        AND contains(upper({field}),upper(?)) GROUP BY 1 ORDER BY n DESC,label LIMIT 100""",
        [*args, prefix],
    )


def load(c, cfg, q, loc, i):
    """Tables j0/j1 hold candidate junctions, s0/s1 the denominator, o0/o1 qualifying runs."""
    ds = COHORTS[q.cohort]
    paths = files(c, cfg, ds, loc["chrom"])
    if q.mode == "exact":
        pred = 'start=? AND "end"=?'
    elif q.mode == "overlap":
        pred = '"end">=? AND start<=?'
    else:
        pred = 'start>=? AND "end"<=?'
    params = [paths["junction"], loc["chrom"], loc["lo"], loc["hi"]]
    if loc["strand"]:
        pred += " AND strand=?"
        params.append(loc["strand"])
    c.execute(
        f"""CREATE TEMP TABLE j{i} AS
         SELECT snaptron_id AS id, chromosome AS chrom,start AS lo,"end" AS hi,strand,
         annotated AS snaptron_annotated,left_annotated,right_annotated,left_motif,right_motif,
         samples_count AS source_runs,coverage_sum AS source_reads
         FROM read_parquet(?) WHERE chromosome=? AND {pred} LIMIT 50001""",
        params,
    )
    n, work, first, last = c.execute(
        f"SELECT count(*), sum(source_runs), min(id), max(id) FROM j{i}"
    ).fetchone()
    if (
        n > 50000
        or (work or 0) > cfg.get("max_observations", 12_000_000)
        or (last or 0) - (first or 0) > 2_000_000
    ):
        raise QueryError(
            "This selection is too large. Narrow the interval or use exact matching."
        )
    cond, args = cohort_filter(q)
    c.execute(
        f"""CREATE TEMP TABLE s{i} AS SELECT rail_id,run,sample_id,donor,study,tissue,cell_line,
              junction_count FROM samples WHERE {cond}""",
        args,
    )
    total, eligible = c.execute(
        f"SELECT count(*),count(*) FILTER(WHERE junction_count>0) FROM s{i}"
    ).fetchone()
    if not n:
        c.execute(
            f"CREATE TEMP TABLE o{i}(id UINTEGER,rail_id UINTEGER,reads UINTEGER)"
        )
    else:
        chunks = [
            paths[k]
            for k in ("1", "2", "3", "gt3")
            if k == "gt3" or int(k) >= q.min_reads
        ]
        c.execute(
            f"""CREATE TEMP TABLE o{i} AS
            SELECT r.snaptron_id AS id,r.rail_id,r.reads::UINTEGER AS reads
            FROM read_parquet(?,union_by_name=true) r SEMI JOIN j{i} j ON j.id=r.snaptron_id
            WHERE snaptron_id BETWEEN ? AND ? AND reads>=?""",
            [chunks, first, last, q.min_reads],
        )
        unmapped = c.execute(
            f"""SELECT 1 FROM o{i} o ANTI JOIN
           (SELECT rail_id FROM samples WHERE dataset=?) s USING(rail_id) LIMIT 1""",
            [ds],
        ).fetchone()
        if unmapped:
            raise Unavailable("Unmapped observations. Rebuild the sample catalog.")
    c.execute(f"""CREATE TEMP VIEW hit{i} AS SELECT o.id,o.reads,s.* FROM o{i} o
             JOIN s{i} s USING(rail_id) WHERE s.junction_count>0""")
    return dict(
        cohort=q.cohort,
        dataset=ds,
        eligible=eligible,
        excluded=total - eligible,
        filters=q.filters(),
    )


def aggregate(c, i):
    stats = rows(
        c,
        f"""WITH a AS (
         SELECT id,count(*) AS runs,sum(reads)::BIGINT AS reads,median(reads) AS median,
           count(DISTINCT sample_id) AS samples,count(DISTINCT donor) AS donors,
           count(DISTINCT study) AS studies FROM hit{i} GROUP BY id),
        b AS (SELECT id,count(*) AS repeated FROM
            (SELECT id,study FROM hit{i} WHERE study IS NOT NULL GROUP BY id,study
             HAVING count(DISTINCT sample_id)>=2) GROUP BY id)
        SELECT j.*,coalesce(a.runs,0) AS runs,coalesce(a.reads,0) AS reads,a.median,
          coalesce(a.samples,0) AS samples,coalesce(a.donors,0) AS donors,
          coalesce(a.studies,0) AS studies,coalesce(b.repeated,0) AS repeated
        FROM j{i} j LEFT JOIN a USING(id) LEFT JOIN b USING(id)""",
    )
    return {junction_key(r): r for r in stats}


def groups(c, i, cohort, ids, limit=30, offset=0, union=False):
    tissue = cohort["dataset"] == "gtexv2"
    field = "tissue" if tissue else "study"
    order = (
        "runs DESC"
        if tissue
        else (
            "multiple DESC,samples DESC"
            if union
            else "samples DESC,runs/eligible DESC,med DESC"
        )
    )
    # Keep every eligible tissue in the display, including zero support.
    return rows(
        c,
        f"""WITH denom AS (
       SELECT {field} AS label,count(*) AS eligible FROM s{i} WHERE junction_count>0 GROUP BY 1),
       hits AS (SELECT * FROM hit{i} WHERE id IN (SELECT unnest(?::UINTEGER[]))),
       agg AS (SELECT {field} AS label,count(DISTINCT rail_id) AS runs,
            count(DISTINCT sample_id) AS samples,count(DISTINCT donor) AS donors,
            median(reads) AS med,sum(reads)::BIGINT AS reads, list(DISTINCT id ORDER BY id) AS ids
            FROM hits GROUP BY 1),
       replicates AS (SELECT label,count(*) AS multiple FROM
          (SELECT {field} AS label,id FROM hits GROUP BY 1,id HAVING count(DISTINCT sample_id)>=2)
           GROUP BY label)
       SELECT d.label,d.eligible,coalesce(a.runs,0) AS runs,coalesce(a.samples,0) AS samples,
         coalesce(a.donors,0) AS donors,a.med,coalesce(a.reads,0) AS reads,
         coalesce(m.multiple,0) AS multiple,a.ids,st.title,count(*) OVER() AS total
       FROM denom d LEFT JOIN agg a ON a.label IS NOT DISTINCT FROM d.label
       LEFT JOIN replicates m ON m.label IS NOT DISTINCT FROM d.label
       LEFT JOIN studies st ON st.dataset=? AND st.study=d.label
       WHERE (? OR (a.runs>0 AND d.label IS NOT NULL))
       ORDER BY {order},d.label LIMIT ? OFFSET ?""",
        [ids, cohort["dataset"], tissue, limit, offset],
    )
