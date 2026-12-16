"""Bounded local subset of Snaptron's junction and sample query interface."""

import re
from decimal import Decimal

from . import locus, source
from .query import Query, QueryError, RegionTooLarge

HUMAN = ("srav3h", "gtexv2", "ccle", "tcgav2", "encode1159")
MOUSE = ("srav1m",)
FIELDS = (
    "snaptron_id",
    "chromosome",
    "start",
    "end",
    "length",
    "strand",
    "annotated",
    "left_motif",
    "right_motif",
    "left_annotated",
    "right_annotated",
    "samples_count",
    "coverage_sum",
    "coverage_avg",
    "coverage_median",
    "source_dataset_id",
)
SAMPLE_FIELDS = (
    "rail_id",
    "run",
    "sample_id",
    "donor",
    "study",
    "tissue",
    "cell_line",
    "strategy",
    "junction_count",
)
NUMERIC = {
    "snaptron_id",
    "start",
    "end",
    "length",
    "samples_count",
    "coverage_sum",
    "coverage_avg",
    "coverage_median",
    "annotated",
    "source_dataset_id",
}
OPERATORS = {
    ":": "=",
    "=:": "=",
    "!:": "!=",
    ">:": ">=",
    "<:": "<=",
    ">": ">",
    "<": "<",
    "=": "=",
    ">=": ">=",
    "<=": "<=",
    "!=": "!=",
}


def _range_filters(values):
    clauses, args = [], []
    for term in values:
        m = re.fullmatch(
            r"([a-z_]+)(>=|<=|!=|[!<>=]:|[:<>=])([0-9]{1,13}(?:\.[0-9]{1,6})?)",
            term.strip(),
        )
        if not m or m[1] not in NUMERIC:
            raise QueryError(
                "Use numeric rfilter terms such as samples_count>:10 or annotated:0."
            )
        clauses.append(f'"{m[1]}" {OPERATORS[m[2]]} ?')
        args.append(Decimal(m[3]))
    return clauses, args


def _sample_filters(dataset, filters, sids):
    conditions = ["dataset=?"]
    args = [dataset]
    for item in filters:
        column, sep, value = item.partition(":")
        if not sep or column not in SAMPLE_FIELDS or not value or len(value) > 250:
            raise QueryError(
                "Use an exact sample field, for example sfilter=study:SRP156452."
            )
        if column in {"rail_id", "junction_count"} and not re.fullmatch(
            r"[0-9]{1,10}", value
        ):
            raise QueryError("Use an integer for the selected sample field.")
        conditions.append(f'"{column}"=?')
        args.append(value)
    if sids:
        ids = sids.split(",")
        if len(ids) > 500 or any(
            not re.fullmatch(r"[0-9]{1,10}", v) or int(v) > 4294967295 for v in ids
        ):
            raise QueryError("Use up to 500 comma-separated rail IDs.")
        conditions.append("rail_id IN (SELECT unnest(?::UINTEGER[]))")
        args.append([int(i) for i in ids])
    return " AND ".join(conditions), args


def _project_columns(fields, allowed):
    names = fields.split(",") if fields else list(allowed)
    if len(set(names)) != len(names) or not set(names).issubset(allowed):
        raise QueryError("Choose unique fields listed in Help.")
    return names, ",".join(f'"{name}"' for name in names)


def query(atlas, dataset, resource, params, identifier=None):
    """Return a bounded page and its column order without expanding sparse reads."""
    if dataset not in (MOUSE if atlas.species == "mouse" else HUMAN):
        raise QueryError("Compilation and genome assembly disagree.")
    supported = {
        "format",
        "assembly",
        "species",
        "limit",
        "offset",
        "fields",
        "sids",
        "sfilter",
    }
    if resource == "snaptron":
        supported.update({"rfilter", "regions", "exact", "contains", "strand"})
    if set(params) - supported:
        raise QueryError(
            "Unsupported query parameter. See the Snaptron API section in Help."
        )
    try:
        limit = int(params.get("limit", 1000))
        offset = int(params.get("offset", 0))
    except ValueError:
        raise QueryError("Use integers for limit and offset.") from None
    if not 1 <= limit <= 10000 or not 0 <= offset <= 500000000:
        raise QueryError("Limit must be 1–10000 and offset must be nonnegative.")
    if identifier is not None and not 0 <= identifier <= 4294967295:
        raise QueryError("Identifier is out of range.")
    sample_sql, sample_args = _sample_filters(
        dataset, params.getlist("sfilter"), params.get("sids", "")
    )
    with atlas._connection() as (c, info):
        if resource == "samples":
            names, columns = _project_columns(params.get("fields"), SAMPLE_FIELDS)
            if identifier is not None:
                sample_sql += " AND rail_id=?"
                sample_args.append(identifier)
            sql = f"SELECT {columns} FROM samples WHERE {sample_sql} ORDER BY rail_id"
            args = sample_args
        else:
            lifted = atlas.assembly == "GRCm39"
            allowed = FIELDS + (
                ("mm10_start", "mm10_end", "mm10_strand") if lifted else ()
            )
            names, columns = _project_columns(params.get("fields"), allowed)
            where, args = _range_filters(params.getlist("rfilter"))
            region = params.get("regions", "").strip()
            strand = params.get("strand", "")
            if region:
                exact = params.get("exact", "0")
                contains = params.get("contains", "0")
                if (
                    exact not in ("0", "1")
                    or contains not in ("0", "1")
                    or exact == contains == "1"
                ):
                    raise QueryError(
                        "Choose exact=1 or contains=1, or omit both for overlap."
                    )
                if exact == "1" and ":" not in region:
                    raise QueryError("Exact matching requires both intron coordinates.")
                q = Query(
                    region,
                    mode="exact"
                    if exact == "1"
                    else "contained"
                    if contains == "1"
                    else "overlap",
                    strand=strand,
                )
                loc = locus.region(c, q)
                if atlas.sizes and (
                    loc["chrom"] not in atlas.sizes
                    or loc["hi"] > atlas.sizes[loc["chrom"]]
                ):
                    raise QueryError("Coordinates outside the selected assembly.")
                if loc["hi"] - loc["lo"] >= 2000000 and q.mode != "exact":
                    raise RegionTooLarge("Use an interval of up to 2 Mb.")
                paths = [source.files(c, atlas.config, dataset, loc["chrom"])]
                where.append("chromosome=?")
                args.append(loc["chrom"])
                where.append(
                    {
                        "exact": 'start=? AND "end"=?',
                        "contained": 'start>=? AND "end"<=?',
                        "overlap": '"end">=? AND start<=?',
                    }[q.mode]
                )
                args.extend([loc["lo"], loc["hi"]])
                strand = loc["strand"]
            elif identifier is not None:
                chroms = c.execute(
                    "SELECT chrom FROM junction_files WHERE dataset=? AND read_group='junction'",
                    [dataset],
                ).fetchall()
                paths = [
                    source.files(
                        c,
                        atlas.config,
                        dataset,
                        "chrM" if lifted and chrom == "other" else chrom,
                    )
                    for (chrom,) in chroms
                ]
            else:
                raise QueryError("Provide regions or append a Snaptron ID to the path.")
            if strand:
                if strand not in ("+", "-", "."):
                    raise QueryError("Strand must be +, - or .")
                if strand == ".":
                    where.append("strand IN ('.','?')")
                else:
                    where.append("strand=?")
                    args.append(strand)
            if identifier is not None:
                where.append("snaptron_id=?")
                args.append(identifier)
            predicate = " AND ".join(where)
            stats = [p["junction"] for p in paths]
            sql = f"SELECT {columns} FROM read_parquet(?) j WHERE {predicate}"
            args = [stats, *args]
            if params.get("sids") or params.get("sfilter"):
                minimum, maximum, work = c.execute(
                    f"SELECT min(snaptron_id),max(snaptron_id),sum(samples_count) FROM read_parquet(?) WHERE {predicate}",
                    args,
                ).fetchone()
                if minimum is not None:
                    if (
                        work > atlas.config.get("max_observations", 12000000)
                        or maximum - minimum > 2000000
                    ):
                        raise RegionTooLarge("Narrow the region for sample filtering.")
                    reads = [p[k] for p in paths for k in ("1", "2", "3", "gt3")]
                    sql += f""" AND j.snaptron_id IN (
                        SELECT snaptron_id FROM read_parquet(?,union_by_name=true)
                        WHERE snaptron_id BETWEEN ? AND ?
                        AND rail_id IN (SELECT rail_id FROM samples WHERE {sample_sql}))"""
                    args.extend([reads, minimum, maximum, *sample_args])
            sql += ' ORDER BY j.chromosome,j.start,j."end",j.snaptron_id'
        data = locus.rows(c, sql + " LIMIT ? OFFSET ?", [*args, limit + 1, offset])
    return {
        "dataset": dataset,
        "assembly": info["assembly"],
        "fields": names,
        "rows": data[:limit],
        "next_offset": offset + limit if len(data) > limit else None,
    }
