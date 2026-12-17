"""Bounded reads from one chromosome of one immutable compilation."""

from pathlib import Path
import hashlib
import json
from .query import COHORTS, QueryError, RegionTooLarge, Unavailable, junction_key
from .locus import rows

# Splice-site usage is reported for a run only when the denominator is at least this deep.
MIN_COVERAGE = 10
# The other end of an intron is searched within this distance of the acceptor side.
SITE_WINDOW = 2_000_000
GENE_MAX_JUNCTIONS = 50_000
GENE_MAX_OBSERVATIONS = 40_000_000
READ_PARTITIONS = ("1", "2", "3", "gt3")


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


def has_table(c, name):
    return (
        c.execute(
            "SELECT 1 FROM duckdb_tables() WHERE temporary AND table_name=? LIMIT 1",
            [name],
        ).fetchone()
        is not None
    )


def usage(c, cfg, q, row, gene, i):
    """Create temp table u{i}: one row per eligible run of cohort i with exact-site read totals.

    Totals sum all four read partitions and ignore min_reads. The donor and acceptor
    sets contain every same-strand junction sharing that splice site, J included; the
    gene set contains every same-strand junction inside the gene span. Returns None
    (no table) for an unknown strand, else a dict with the gene availability.
    """
    strand = row["strand"]
    if strand not in ("+", "-"):
        return None
    ds = dataset_for(cfg, q)
    suffix = ds
    if not has_table(c, f"ut_{suffix}"):
        _site_totals(c, cfg, ds, suffix, row, gene)
    gene_ok, gene_junctions = c.execute(
        f"SELECT gene_ok, gene_junctions FROM ui_{suffix}"
    ).fetchone()
    donor, acceptor = ("left", "right") if strand == "+" else ("right", "left")
    floor = MIN_COVERAGE
    c.execute(
        f"""CREATE OR REPLACE TEMP TABLE u{i} AS
        WITH base AS (
          SELECT s.rail_id, coalesce(t.j,0)::BIGINT AS j,
                 coalesce(t.left_total,0)::BIGINT AS left_total,
                 coalesce(t.right_total,0)::BIGINT AS right_total,
                 CASE WHEN {bool(gene_ok)} THEN coalesce(t.gene_total,0) END::BIGINT AS gene_total
          FROM s{i} s LEFT JOIN ut_{suffix} t USING(rail_id) WHERE s.junction_count>0),
        totals AS (
          SELECT *, {donor}_total AS donor_total, {acceptor}_total AS acceptor_total FROM base)
        SELECT *,
          CASE WHEN donor_total>={floor} THEN j::DOUBLE/donor_total END AS donor_psi,
          CASE WHEN acceptor_total>={floor} THEN j::DOUBLE/acceptor_total END AS acceptor_psi,
          CASE WHEN gene_total>={floor} THEN j::DOUBLE/gene_total END AS gene_share
        FROM totals"""
    )
    note = None
    if gene is None:
        note = "No gene on this strand contains the junction, so the gene share is unavailable."
    elif not gene_ok:
        note = "Gene share unavailable: gene too large."
    return dict(gene_ok=bool(gene_ok), gene_junctions=gene_junctions, note=note)


def _site_totals(c, cfg, ds, suffix, row, gene):
    """Cache per-run read totals for one dataset. Cohorts of that dataset share them."""
    paths = files(c, cfg, ds, row["chrom"])
    junction = paths["junction"]
    chrom, lo, hi, strand = row["chrom"], row["lo"], row["hi"], row["strand"]
    gene_ok = False
    gene_junctions = 0
    if gene is not None:
        gene_junctions, observations = c.execute(
            """SELECT count(*), coalesce(sum(samples_count),0) FROM read_parquet(?)
               WHERE chromosome=? AND strand=? AND start BETWEEN ? AND ? AND "end"<=?""",
            [junction, chrom, strand, gene["lo"], gene["hi"], gene["hi"]],
        ).fetchone()
        gene_ok = (
            gene_junctions <= GENE_MAX_JUNCTIONS
            and observations <= GENE_MAX_OBSERVATIONS
        )
    window = max(1, min(lo, hi - SITE_WINDOW))
    sql = """SELECT snaptron_id AS id, true AS l, false AS r, false AS g
             FROM read_parquet(?) WHERE chromosome=? AND strand=? AND start=?
             UNION ALL
             SELECT snaptron_id, false, true, false FROM read_parquet(?)
             WHERE chromosome=? AND strand=? AND "end"=? AND start BETWEEN ? AND ?"""
    args = [junction, chrom, strand, lo, junction, chrom, strand, hi, window, hi]
    if gene_ok:
        sql += """ UNION ALL
             SELECT snaptron_id, false, false, true FROM read_parquet(?)
             WHERE chromosome=? AND strand=? AND start BETWEEN ? AND ? AND "end"<=?"""
        args += [junction, chrom, strand, gene["lo"], gene["hi"], gene["hi"]]
    c.execute(
        f"""CREATE TEMP TABLE uj_{suffix} AS
        SELECT id, bool_or(l) AS in_left, bool_or(r) AS in_right, bool_or(g) AS in_gene,
               bool_or(l) AND bool_or(r) AS is_j FROM ({sql}) GROUP BY id""",
        args,
    )
    n, first, last = c.execute(
        f"SELECT count(*), min(id), max(id) FROM uj_{suffix}"
    ).fetchone()
    if n:
        c.execute(
            f"""CREATE TEMP TABLE ut_{suffix} AS
            SELECT x.rail_id,
              sum(x.reads) FILTER (WHERE a.is_j)::BIGINT AS j,
              sum(x.reads) FILTER (WHERE a.in_left)::BIGINT AS left_total,
              sum(x.reads) FILTER (WHERE a.in_right)::BIGINT AS right_total,
              sum(x.reads) FILTER (WHERE a.in_gene)::BIGINT AS gene_total
            FROM read_parquet(?,union_by_name=true) x JOIN uj_{suffix} a ON a.id=x.snaptron_id
            WHERE x.snaptron_id BETWEEN ? AND ? GROUP BY x.rail_id""",
            [[paths[k] for k in READ_PARTITIONS], first, last],
        )
    else:
        c.execute(
            f"""CREATE TEMP TABLE ut_{suffix}(rail_id UINTEGER, j BIGINT,
                left_total BIGINT, right_total BIGINT, gene_total BIGINT)"""
        )
    c.execute(
        f"CREATE TEMP TABLE ui_{suffix} AS SELECT ?::BOOLEAN AS gene_ok, ?::BIGINT AS gene_junctions",
        [gene_ok, gene_junctions],
    )


def usage_summary(c, i):
    """Median per-run ratio, pooled ratio and covered runs for u{i}."""
    out = {}
    for name, total, ratio in (
        ("donor", "donor_total", "donor_psi"),
        ("acceptor", "acceptor_total", "acceptor_psi"),
        ("gene_share", "gene_total", "gene_share"),
    ):
        median, pooled, covered = c.execute(
            f"""SELECT median({ratio}),
                sum(j) FILTER (WHERE {total}>={MIN_COVERAGE})::DOUBLE
                  / nullif(sum({total}) FILTER (WHERE {total}>={MIN_COVERAGE}),0),
                count(*) FILTER (WHERE {total}>={MIN_COVERAGE}) FROM u{i}"""
        ).fetchone()
        out[name] = dict(median=median, pooled=pooled, covered=covered)
    return out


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
    with_usage = has_table(c, f"u{i}")
    usage_cte = (
        f""",
       uagg AS (SELECT s.{field} AS label,median(u.donor_psi) AS donor_psi,
            median(u.acceptor_psi) AS acceptor_psi,median(u.gene_share) AS gene_share
            FROM u{i} u JOIN s{i} s USING(rail_id) GROUP BY 1)"""
        if with_usage
        else ""
    )
    usage_cols = ",ua.donor_psi,ua.acceptor_psi,ua.gene_share" if with_usage else ""
    usage_join = (
        "LEFT JOIN uagg ua ON ua.label IS NOT DISTINCT FROM d.label"
        if with_usage
        else ""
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
           GROUP BY label){usage_cte}
       SELECT d.label,d.eligible,coalesce(a.runs,0) AS runs,coalesce(a.samples,0) AS samples,
         coalesce(a.donors,0) AS donors,a.med,coalesce(a.reads,0) AS reads,
         coalesce(m.multiple,0) AS multiple,a.ids,st.title{usage_cols},count(*) OVER() AS total
       FROM denom d LEFT JOIN agg a ON a.label IS NOT DISTINCT FROM d.label
       LEFT JOIN replicates m ON m.label IS NOT DISTINCT FROM d.label
       LEFT JOIN studies st ON st.dataset=? AND st.study=d.label {usage_join}
       WHERE (? OR (a.runs>0 AND d.label IS NOT NULL))
       ORDER BY {order},d.label LIMIT ? OFFSET ?""",
        [ids, cohort["dataset"], tissue, limit, offset],
    )
