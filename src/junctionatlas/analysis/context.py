"""Index annotated event context and exact FLAIR junction matches for detail queries."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from ..locus import rows
from .events import _long_reads, _sql_string


PARTITIONS = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX", "chrY", "other")
MAX_EVENTS = 6
MAX_PREVIEW_JUNCTIONS = 12
MAX_EVIDENCE_IDS = 4


CODING_SQL = """
SELECT event_id, path_id,
       count(*) FILTER (WHERE cds_transcript_bases > 0)::UINTEGER AS coding_transcripts,
       any_value(coding_signals) AS coding_signals,
       CASE WHEN count(openprot_peptide_supported_orfs) > 0
            THEN list_sort(list_distinct(flatten(list(openprot_peptide_supported_orfs))))
       END AS orfs
FROM read_parquet(?, hive_partitioning=false)
GROUP BY event_id, path_id
"""


CONTEXT_SQL = f"""
WITH local_paths AS MATERIALIZED (
    SELECT event_id, event_type, gene_id, gene_name, lo AS event_lo, hi AS event_hi,
           cassette_psi_eligible, chrom, strand, path_id, junctions,
           len(transcript_ids)::UINTEGER AS transcripts, long_read_model_ids
    FROM annotation_paths
    WHERE {{filter}}
), path_members AS MATERIALIZED (
    SELECT p.event_id, p.chrom, p.strand, p.path_id, p.transcripts, p.long_read_model_ids,
           j.lo, j.hi, len(p.junctions) AS path_junctions
    FROM local_paths p, unnest(p.junctions) AS junction(j)
), event_members AS (
    SELECT p.chrom, p.lo, p.hi, p.strand, p.event_id,
           count(*)::UINTEGER AS member_path_count, min(p.path_junctions) AS shortest_path,
           sum(p.transcripts)::UINTEGER AS member_transcript_count,
           sum(c.coding_transcripts)::UINTEGER AS member_cds_transcript_count,
           CASE WHEN count(p.long_read_model_ids) > 0
                THEN len(list_distinct(flatten(list(p.long_read_model_ids))))::UINTEGER
           END AS member_path_long_read_model_count,
           any_value(c.coding_signals) AS coding_signals,
           CASE WHEN count(c.orfs) > 0
                THEN list_sort(list_distinct(flatten(list(c.orfs))))
           END AS orfs
    FROM path_members p
    LEFT JOIN coding_paths c USING (event_id, path_id)
    GROUP BY p.chrom, p.lo, p.hi, p.strand, p.event_id
), event_details AS (
    SELECT event_id, any_value(event_type) AS event_type, any_value(gene_id) AS gene_id,
           any_value(gene_name) AS gene_name, any_value(event_lo) AS event_lo,
           any_value(event_hi) AS event_hi, bool_or(cassette_psi_eligible) AS cassette_psi_eligible,
           count(*)::UINTEGER AS path_count
    FROM local_paths
    GROUP BY event_id
), event_geometry AS (
    SELECT event_id, count(*)::UINTEGER AS event_junction_count,
           list_slice(list(j ORDER BY j.lo, j.hi), 1, {MAX_PREVIEW_JUNCTIONS}) AS junctions
    FROM (
        SELECT DISTINCT event_id, struct_pack(lo := lo, hi := hi) AS j
        FROM path_members
    )
    GROUP BY event_id
), ranked AS (
    SELECT m.*, d.event_type, d.gene_id, d.gene_name, d.event_lo, d.event_hi,
           d.cassette_psi_eligible, d.path_count,
           row_number() OVER (
               PARTITION BY m.chrom, m.lo, m.hi, m.strand
               ORDER BY d.cassette_psi_eligible DESC, d.event_type = 'complex_local',
                        d.path_count, d.event_hi - d.event_lo, m.event_id
           ) AS position
    FROM event_members m
    JOIN event_details d USING (event_id)
), summaries AS (
    SELECT chrom, lo, hi, strand, count(*)::UINTEGER AS event_count,
           list(
               struct_pack(
                   event_id := r.event_id, event_type := r.event_type,
                   gene_id := r.gene_id, gene_name := r.gene_name,
                   lo := r.event_lo, hi := r.event_hi,
                   role := CASE WHEN r.event_type <> 'cassette' THEN 'member'
                                WHEN r.shortest_path = 1 THEN 'skip'
                                ELSE 'inclusion' END,
                   cassette_psi_eligible := r.cassette_psi_eligible,
                   path_count := r.path_count, member_path_count := r.member_path_count,
                   member_transcript_count := r.member_transcript_count,
                   member_cds_transcript_count := r.member_cds_transcript_count,
                   member_path_long_read_model_count := r.member_path_long_read_model_count,
                   coding_signals := r.coding_signals,
                   openprot_orf_count := len(r.orfs)::UINTEGER,
                   openprot_orf_ids := list_slice(r.orfs, 1, {MAX_EVIDENCE_IDS}),
                   event_junction_count := g.event_junction_count, junctions := g.junctions
               ) ORDER BY r.position
           ) FILTER (WHERE r.position <= {MAX_EVENTS}) AS events
    FROM ranked r
    JOIN event_geometry g USING (event_id)
    GROUP BY chrom, lo, hi, strand
), direct AS (
    SELECT * FROM direct_long_reads WHERE {{filter}}
)
SELECT chrom, lo, hi, strand, coalesce(s.event_count, 0)::UINTEGER AS event_count,
       coalesce(s.events, []) AS events,
       CASE WHEN {{has_long_reads}} THEN coalesce(d.model_count, 0) END AS long_read_model_count,
       CASE WHEN {{has_long_reads}} THEN coalesce(d.model_ids, []) END AS long_read_model_ids
FROM summaries s
FULL OUTER JOIN direct d USING (chrom, lo, hi, strand)
ORDER BY lo, hi, strand, chrom
"""


def _prepare_long_reads(connection, staging: Path, long_read_gtf: Path | None) -> None:
    connection.execute("""
        CREATE TEMP TABLE direct_long_reads (
            chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR,
            model_count UINTEGER, model_ids VARCHAR[]
        )
    """)
    if long_read_gtf is None:
        return
    source = staging / "direct-long-read.jsonl"
    with source.open("w", encoding="utf-8") as stream:
        for (chrom, strand, (lo, hi)), entries in _long_reads(long_read_gtf).items():
            models = sorted({entry[0] for entry in entries})
            row = {
                "chrom": chrom, "lo": lo, "hi": hi, "strand": strand,
                "model_count": len(models), "model_ids": models[:MAX_EVIDENCE_IDS],
            }
            stream.write(json.dumps(row, separators=(",", ":")) + "\n")
    connection.execute("""
        INSERT INTO direct_long_reads
        SELECT * FROM read_json(?, format='newline_delimited', columns={
            chrom: 'VARCHAR', lo: 'UINTEGER', hi: 'UINTEGER', strand: 'VARCHAR',
            model_count: 'UINTEGER', model_ids: 'VARCHAR[]'
        })
    """, [str(source)])


def build_context(root: Path, *, long_read_gtf: Path | None = None, threads: int = 4) -> dict[str, int]:
    """Create compact detail partitions inside a staged analysis release."""
    from . import require_staging
    require_staging(root)
    events = root / "events"
    output = root / "web" / "context"
    output.mkdir(parents=True, exist_ok=True)
    source = _sql_string((events / "structures.parquet").resolve(strict=True))
    coding = events / "coding.parquet"
    named_chromosomes = ", ".join(f"'{chrom}'" for chrom in PARTITIONS[:-1])
    counts = {}
    with TemporaryDirectory(prefix=".junctionatlas-context-", dir=output) as directory:
        staging = Path(directory)
        config = {"threads": threads, "memory_limit": "3GB", "temp_directory": str(staging / "spill")}
        with duckdb.connect(config=config) as connection:
            connection.execute("SET enable_progress_bar=false")
            connection.execute(f"""
                CREATE TEMP VIEW annotation_paths AS
                SELECT * FROM read_parquet({source}, hive_partitioning=false)
            """)
            if coding.is_file():
                connection.execute("CREATE TEMP TABLE coding_paths AS " + CODING_SQL, [str(coding)])
            else:
                connection.execute("""
                    CREATE TEMP TABLE coding_paths (
                        event_id VARCHAR, path_id VARCHAR, coding_transcripts UINTEGER,
                        coding_signals VARCHAR[], orfs VARCHAR[]
                    )
                """)
            _prepare_long_reads(connection, staging, long_read_gtf)
            for partition in PARTITIONS:
                chrom_filter = (
                    f"chrom NOT IN ({named_chromosomes})" if partition == "other"
                    else f"chrom = '{partition}'"
                )
                sql = CONTEXT_SQL.format(filter=chrom_filter, has_long_reads=long_read_gtf is not None)
                counts[partition] = connection.execute(
                    f"COPY ({sql}) TO ? (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 4096)",
                    [str(staging / f"{partition}.parquet")],
                ).fetchone()[0]
        for partition in PARTITIONS:
            filename = f"{partition}.parquet"
            os.replace(staging / filename, output / filename)
    return counts


def load(connection, web: Path, partition: str, coords) -> list[dict]:
    """Return the optional context row for one exact, stranded junction."""
    if not partition.endswith(".parquet") or partition.removesuffix(".parquet") not in PARTITIONS:
        return []
    path = web / "context" / partition
    if not path.is_file():
        return []
    try:
        return rows(
            connection,
            """
            SELECT chrom, lo, hi, strand, event_count, events, long_read_model_count, long_read_model_ids
            FROM read_parquet(?, hive_partitioning=false)
            WHERE chrom = ? AND lo = ? AND hi = ? AND strand = ?
            LIMIT 1
            """,
            [str(path), *coords],
        )
    except (duckdb.Error, OSError):
        return []


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path, help="Staged analysis release directory")
    parser.add_argument("--long-read-gtf", type=Path, help="GRCh38 collapsed FLAIR transcript GTF")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    counts = build_context(args.root, long_read_gtf=args.long_read_gtf, threads=args.threads)
    print(f"{sum(counts.values()):,} junctions across {len(counts)} context partitions")


if __name__ == "__main__":
    main()
