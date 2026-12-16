"""Bounded reads from one chromosome of one immutable compilation."""

from pathlib import Path
import hashlib
import json
from .query import COHORTS, QueryError, RegionTooLarge, Unavailable, junction_key
from .locus import rows


def projection_manifest(cfg, dataset, stamp):
    if not cfg.get("lifted"):
        raise Unavailable("This assembly needs a validated mm10 to GRCm39 projection.")
    root = Path(cfg["lifted"])
    projection = json.loads((root / "_manifest.json").read_text())
    if (
        projection.get("status") != "PASS"
        or projection.get("version") != 1
        or projection.get("dataset") != dataset
        or projection.get("original_assembly") != "GRCm38"
        or projection.get("assembly") != "GRCm39"
        or projection.get("source_manifest_sha256") != stamp
    ):
        raise Unavailable("The junction projection does not match this compilation.")
    if (root / "rejected.parquet").stat().st_size != projection["rejected"]["bytes"]:
        raise Unavailable("Incomplete projection rejection ledger.")
    return projection


def _source_stamp(c, cfg, dataset):
    manifest = (Path(cfg["raw"]) / dataset / "_manifest.json").read_bytes()
    stamp = c.execute(
        "SELECT manifest_sha256 FROM sources WHERE dataset=?", [dataset]
    ).fetchone()
    if not stamp or hashlib.sha256(manifest).hexdigest() != stamp[0]:
        raise Unavailable("Compilation changed. Revalidate the catalog.")
    return stamp[0]


def _projected_path(cfg, projection, chrom):
    part = projection["partitions"].get(chrom)
    if not part:
        raise QueryError(
            "No projected junction partition is available for this contig."
        )
    path = Path(cfg["lifted"]) / f"junction_{chrom}.parquet"
    if path.stat().st_size != part["bytes"]:
        raise Unavailable("Incomplete projected junction partition.")
    return str(path)


def files(c, cfg, dataset, chrom):
    group = (
        chrom
        if chrom in {"chr" + str(i) for i in range(1, 23)} | {"chrX", "chrY"}
        else "other"
    )
    stamp = _source_stamp(c, cfg, dataset)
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
    if cfg.get("assembly") == "GRCm39":
        projection = projection_manifest(cfg, dataset, stamp)
        result["junction"] = _projected_path(cfg, projection, chrom)
    return result


def mapping(c, cfg, identifier):
    """Resolve one source ID, including unsupported contigs in the other partition."""
    if cfg.get("assembly") != "GRCm39":
        raise QueryError("Select GRCm39 for the srav1m mapping index.")
    if type(identifier) is not int or not 0 <= identifier <= 4294967295:
        raise QueryError("Identifier is out of range.")
    stamp = _source_stamp(c, cfg, "srav1m")
    manifest = projection_manifest(cfg, "srav1m", stamp)
    # Accepted records already carry the original coordinates. Only a rejection
    # needs to read a raw junction file, identified by the ledger partition.
    rejected = c.execute(
        "SELECT reason_code,source_partition FROM read_parquet(?) WHERE snaptron_id=? LIMIT 2",
        [str(Path(cfg["lifted"]) / "rejected.parquet"), identifier],
    ).fetchall()
    if rejected:
        reason, group = rejected[0]
        size, name = c.execute(
            """SELECT bytes,relative_path FROM junction_files
               WHERE dataset='srav1m' AND chrom=? AND read_group='junction'""",
            [group],
        ).fetchone()
        path = Path(cfg["raw"]) / name
        if path.stat().st_size != size:
            raise Unavailable("Unexpected Parquet file size.")
        original = rows(
            c,
            """SELECT chromosome,start,"end",strand FROM read_parquet(?)
                            WHERE snaptron_id=? LIMIT 2""",
            [str(path), identifier],
        )
        if len(rejected) != 1 or len(original) != 1:
            raise Unavailable("Inconsistent projection rejection ledger.")
        reasons = {v: k for k, v in manifest["rejected"]["reason_codes"].items()}
        return dict(
            dataset="srav1m",
            snaptron_id=identifier,
            status="rejected",
            reason=reasons[reason],
            mm10=original[0],
            mm39=None,
        )
    paths = [_projected_path(cfg, manifest, chrom) for chrom in manifest["partitions"]]
    mapped = rows(
        c,
        """SELECT chromosome,start,"end",strand,mm10_start,mm10_end,mm10_strand
                        FROM read_parquet(?) WHERE snaptron_id=? LIMIT 2""",
        [paths, identifier],
    )
    if not mapped:
        return None
    if len(mapped) != 1:
        raise Unavailable("Expected one mapping decision per source identifier.")
    target = mapped[0]
    original = {"chromosome": target["chromosome"]}
    for key in ("start", "end", "strand"):
        original[key] = target.pop("mm10_" + key)
    return dict(
        dataset="srav1m",
        snaptron_id=identifier,
        status="mapped",
        reason=None,
        mm10=original,
        mm39=target,
    )


def dataset_for(config, q):
    if config.get("species") == "mouse":
        if q.cohort not in ("bulk", "smartseq") or q.tissue or q.cell_line:
            raise QueryError(
                "Use mouse SRA bulk or Smart-seq, optionally filtered by study."
            )
        return "srav1m"
    return COHORTS[q.cohort]


def cohort_filter(q, dataset):
    params = [dataset]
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


def options(c, config, q, field, prefix):
    if field not in ("cell_line", "study", "tissue") or len(prefix) > 160:
        raise QueryError("Invalid metadata filter.")
    cond, args = cohort_filter(q, dataset_for(config, q))
    return rows(
        c,
        f"""SELECT {field} AS label,count(*) AS n FROM samples
        WHERE {cond} AND junction_count>0 AND {field} IS NOT NULL
        AND contains(upper({field}),upper(?)) GROUP BY 1 ORDER BY n DESC,label LIMIT 100""",
        [*args, prefix],
    )


def load(c, cfg, q, loc, i):
    """Tables j0/j1 hold candidate junctions, s0/s1 the denominator, o0/o1 qualifying runs."""
    ds = dataset_for(cfg, q)
    paths = files(c, cfg, ds, loc["chrom"])
    if q.mode == "exact":
        pred = 'start=? AND "end"=?'
    elif q.mode == "overlap":
        pred = '"end">=? AND start<=?'
    else:
        pred = 'start>=? AND "end"<=?'
    params = [paths["junction"], loc["chrom"], loc["lo"], loc["hi"]]
    provenance = (
        ", mm10_start,mm10_end,mm10_strand" if cfg.get("assembly") == "GRCm39" else ""
    )
    if loc["strand"]:
        if loc["strand"] == ".":
            pred += " AND strand IN ('.','?')"
        else:
            pred += " AND strand=?"
            params.append(loc["strand"])
    c.execute(
        f"""CREATE TEMP TABLE j{i} AS
         SELECT snaptron_id AS id, chromosome AS chrom,start AS lo,"end" AS hi,
         CASE WHEN strand='?' THEN '.' ELSE strand END AS strand,
         annotated AS snaptron_annotated,left_annotated,right_annotated,left_motif,right_motif,
         samples_count AS source_runs,coverage_sum AS source_reads {provenance}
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
        raise RegionTooLarge(
            "This selection is too large. Narrow the interval or use exact matching."
        )
    cond, args = cohort_filter(q, ds)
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
