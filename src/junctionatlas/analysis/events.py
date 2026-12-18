"""Build transcript-supported splicing event definitions from an annotation catalog."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, groupby, pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from ..build import ATTRIBUTES, _input_text
from ..cds import SCHEMA_VERSION as CDS_SCHEMA_VERSION
from ..query import configuration

MAX_PATH_JUNCTIONS = 6
PRIMARY_GRCH38 = {*(f"chr{chrom}" for chrom in range(1, 23)), "chrX", "chrY", "chrM"}
Interval = tuple[int, int]
Chain = tuple[Interval, ...]

CASSETTE_SQL = """
CREATE TEMP TABLE cassette_events AS
WITH edges AS (
    SELECT chrom, strand, lo, hi, min(gene_id) AS gene_id,
           count(DISTINCT gene_id) AS genes, count(DISTINCT transcript_id) AS transcripts
    FROM introns
    GROUP BY chrom, strand, lo, hi
), endpoints AS (
    SELECT *, count(*) OVER (PARTITION BY chrom, strand, lo) AS left_degree,
           count(*) OVER (PARTITION BY chrom, strand, hi) AS right_degree
    FROM edges
), consecutive AS (
    SELECT chrom, strand, gene_id, transcript_id, lo, hi AS left_hi,
           lead(lo) OVER tx AS right_lo, lead(hi) OVER tx AS hi
    FROM introns
    WINDOW tx AS (PARTITION BY gene_id, transcript_id, chrom, strand ORDER BY lo, hi)
), candidates AS (
    SELECT chrom, strand, gene_id, lo, hi, left_hi, right_lo,
           count(DISTINCT transcript_id) AS transcripts
    FROM consecutive
    WHERE right_lo > left_hi + 1
    GROUP BY chrom, strand, gene_id, lo, hi, left_hi, right_lo
)
SELECT c.chrom, c.strand, c.lo, c.hi, c.left_hi, c.right_lo
FROM candidates c
JOIN endpoints skip USING (chrom, strand, lo, hi, gene_id)
JOIN endpoints l ON (l.chrom, l.strand, l.lo, l.hi, l.gene_id)
                  = (c.chrom, c.strand, c.lo, c.left_hi, c.gene_id)
JOIN endpoints r ON (r.chrom, r.strand, r.lo, r.hi, r.gene_id)
                  = (c.chrom, c.strand, c.right_lo, c.hi, c.gene_id)
WHERE skip.genes = 1 AND l.genes = 1 AND r.genes = 1
  AND skip.left_degree = 2 AND skip.right_degree = 2
  AND l.right_degree = 1 AND r.left_degree = 1
  AND c.transcripts = l.transcripts AND c.transcripts = r.transcripts
  AND NOT EXISTS (
      SELECT 1 FROM exons e
      WHERE e.gene_id = c.gene_id AND e.chrom = c.chrom AND e.strand = c.strand
        AND (
            (e.lo < c.lo AND e.hi > c.left_hi)
            OR (e.lo < c.right_lo AND e.hi > c.hi)
        )
  )
"""


@dataclass
class Transcript:
    exons: Chain
    junctions: Chain
    cds: Chain


@dataclass
class Event:
    kind: str
    lo: int
    hi: int
    paths: dict[Chain, list[str]]
    terminal_edge: int | None = None


STRUCTURE_COLUMNS = {
    "event_id": "VARCHAR",
    "event_type": "VARCHAR",
    "gene_id": "VARCHAR",
    "gene_name": "VARCHAR",
    "chrom": "VARCHAR",
    "strand": "VARCHAR",
    "lo": "UINTEGER",
    "hi": "UINTEGER",
    "path_id": "VARCHAR",
    "junctions": "STRUCT(lo UINTEGER, hi UINTEGER)[]",
    "terminal_exons": "STRUCT(lo UINTEGER, hi UINTEGER)[]",
    "transcript_ids": "VARCHAR[]",
    "long_read_model_ids": "VARCHAR[]",
    "conservation_track": "VARCHAR",
    "conservation_exons": "STRUCT(lo UINTEGER, hi UINTEGER, covered_bases UINTEGER, mean_score DOUBLE)[]",
    "cassette_psi_eligible": "BOOLEAN",
}

CODING_COLUMNS = {
    "event_id": "VARCHAR",
    "path_id": "VARCHAR",
    "transcript_id": "VARCHAR",
    "cds_local": "STRUCT(lo UINTEGER, hi UINTEGER)[]",
    "cds_local_bases": "UINTEGER",
    "cds_transcript_bases": "UINTEGER",
    "cds_spans_both_anchors": "BOOLEAN",
    "coding_signals": "VARCHAR[]",
    "openprot_peptide_supported_orfs": "VARCHAR[]",
}


def _merged_exons(intervals) -> Chain:
    exons = []
    for lo, hi in sorted(intervals):
        if exons and lo <= exons[-1][1] + 1:
            exons[-1] = (exons[-1][0], max(exons[-1][1], hi))
        else:
            exons.append((lo, hi))
    return tuple(exons)


def _gaps(intervals: Chain) -> Chain:
    return tuple((left[1] + 1, right[0] - 1) for left, right in pairwise(intervals))


def _long_reads(path: Path | None):
    if path is None:
        return None
    transcripts = defaultdict(list)
    with _input_text(path) as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, feature, lo, hi, _, strand, _, attrs = line.rstrip().split("\t", 8)
            if feature == "exon" and chrom in PRIMARY_GRCH38 and strand in {"+", "-"}:
                transcript = dict(ATTRIBUTES.findall(attrs))["transcript_id"]
                transcripts[chrom, strand, transcript].append((int(lo), int(hi)))
    by_junction = defaultdict(list)
    for (chrom, strand, transcript), raw_exons in transcripts.items():
        exons = _merged_exons(raw_exons)
        chain = _gaps(exons)
        for index, junction in enumerate(chain):
            by_junction[chrom, strand, junction].append((transcript, chain, index, exons[0], exons[-1]))
    return by_junction


def _openprot(path: Path | None):
    if path is None:
        return None
    proteins = defaultdict(set)
    with _input_text(path) as source:
        for line in source:
            if line.startswith(("#", "track ", "browser ")) or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            chrom, start, stop, accession, _, strand, thick_start, thick_stop, _, count, sizes, starts = fields
            if chrom not in PRIMARY_GRCH38 or strand not in {"+", "-"} or not accession.startswith(("II_", "IP_")):
                continue
            start, stop, thick_start, thick_stop = map(int, (start, stop, thick_start, thick_stop))
            sizes = list(map(int, sizes.rstrip(",").split(",")))
            starts = list(map(int, starts.rstrip(",").split(",")))
            if len(sizes) != int(count) or len(starts) != int(count):
                raise ValueError(f"Invalid BED12 block count for {accession}")
            if not start <= thick_start < thick_stop <= stop:
                raise ValueError(f"Invalid BED12 coding range for {accession}")
            blocks = tuple(
                (max(start + offset, thick_start) + 1, min(start + offset + size, thick_stop))
                for size, offset in zip(sizes, starts)
            )
            cds = _remove_stop_codon(tuple((lo, hi) for lo, hi in blocks if lo <= hi), strand)
            if cds:
                proteins[chrom, strand, cds].add(accession)
    return proteins


def _remove_stop_codon(blocks: Chain, strand: str) -> Chain:
    # OpenProt BED spans include the stop codon. GENCODE CDS excludes it.
    ordered = list(blocks if strand == "+" else reversed(blocks))
    remaining = 3
    while remaining and ordered:
        lo, hi = ordered.pop()
        size = hi - lo + 1
        if size > remaining:
            interval = (lo, hi - remaining) if strand == "+" else (lo + remaining, hi)
            ordered.append(interval)
        remaining = max(0, remaining - size)
    return tuple(ordered if strand == "+" else reversed(ordered))


def _conservation(connection, path: Path | None, assembly: str):
    if path is None:
        return None, {}
    tracks = connection.execute(
        "SELECT DISTINCT assembly, track FROM read_parquet(?)", [str(path)]
    ).fetchall()
    if len(tracks) != 1 or tracks[0][0] != assembly or not tracks[0][1]:
        raise ValueError("Conservation source must describe one track on the catalog assembly")
    rows = connection.execute("""
        SELECT chrom, lo, hi, covered_bases, mean_score::DOUBLE
        FROM read_parquet(?)
    """, [str(path)])
    scores = {}
    while batch := rows.fetchmany(4096):
        for chrom, lo, hi, covered, mean in batch:
            key = (chrom, lo, hi)
            if (
                key in scores
                or not chrom
                or not all(isinstance(x, int) for x in (lo, hi, covered))
                or not 1 <= lo <= hi <= 4294967295
                or not 1 <= covered <= hi - lo + 1
                or mean is None
                or not math.isfinite(mean)
            ):
                raise ValueError("Invalid or duplicate conservation interval")
            scores[key] = (covered, mean)
    return tracks[0][1], scores


def _is_disjoint(left: Interval, right: Interval) -> bool:
    return left[1] < right[0] or right[1] < left[0]


def _internal_events(transcripts: dict[str, Transcript]):
    by_anchors = defaultdict(lambda: defaultdict(list))
    exon_transcripts = defaultdict(set)
    for name, model in transcripts.items():
        for exon in model.exons:
            exon_transcripts[exon].add(name)
        for start, (lo, _) in enumerate(model.junctions):
            for end in range(start + 1, min(len(model.junctions), start + MAX_PATH_JUNCTIONS) + 1):
                chain = model.junctions[start:end]
                by_anchors[lo, chain[-1][1]][chain].append(name)

    for (lo, hi), paths in by_anchors.items():
        if len(paths) < 2:
            continue
        chains = sorted(paths, key=lambda path: (len(path), path))
        if len({chain[0] for chain in chains}) == 1 or len({chain[-1] for chain in chains}) == 1:
            continue
        internal_exons = [set(_gaps(chain)) for chain in chains]
        if set.intersection(*internal_exons) or set.intersection(*(set(chain) for chain in chains)):
            continue
        kind = "complex_local"
        if len(chains) == 2 and [len(chain) for chain in chains] == [1, 2]:
            kind = "cassette"
        if len(chains) == 2 and all(len(chain) == 2 for chain in chains):
            left, right = (_gaps(chain)[0] for chain in chains)
            if _is_disjoint(left, right) and exon_transcripts[left].isdisjoint(exon_transcripts[right]):
                kind = "mutually_exclusive_candidate"
        yield Event(kind, lo, hi, paths)


def _terminal_events(transcripts: dict[str, Transcript], strand: str):
    for side in (0, -1):
        by_anchor = defaultdict(lambda: defaultdict(list))
        for name, model in transcripts.items():
            if model.junctions:
                junction = model.junctions[side]
                anchor = junction[1] if side == 0 else junction[0]
                by_anchor[anchor][(junction,)].append(name)

        first = (side == 0) == (strand == "+")
        kind = "alternative_first" if first else "alternative_last"
        for anchor, paths in by_anchor.items():
            if len(paths) < 2:
                continue
            exons = {
                chain: {transcripts[name].exons[side] for name in names}
                for chain, names in paths.items()
            }
            candidates = set()
            for left, right in combinations(paths, 2):
                if all(_is_disjoint(a, b) for a in exons[left] for b in exons[right]):
                    candidates.update((left, right))
            if candidates:
                subset = {chain: paths[chain] for chain in candidates}
                termini = [exon[side] for chain in candidates for exon in exons[chain]]
                lo, hi = (min(termini), anchor) if side == 0 else (anchor, max(termini))
                yield Event(kind, lo, hi, subset, side)


def _model_matches(long_reads, chrom, strand, chain, side, terminal_exons):
    if long_reads is None:
        return None
    matches = set()
    for name, candidate, index, first_exon, last_exon in long_reads.get((chrom, strand, chain[0]), ()):
        if candidate[index:index + len(chain)] != chain:
            continue
        if side == 0 and (index != 0 or all(_is_disjoint(first_exon, exon) for exon in terminal_exons)):
            continue
        if side == -1 and (index != len(candidate) - 1 or all(_is_disjoint(last_exon, exon) for exon in terminal_exons)):
            continue
        matches.add(name)
    return sorted(matches)


def _coding_signals(coding_paths):
    if not any(bases for path in coding_paths for _, _, bases in path):
        return ["no_annotated_cds"]
    if not any(cds for path in coding_paths for cds, _, _ in path):
        return ["no_local_cds"]
    signals = set()
    for left, right in combinations(coding_paths, 2):
        for left_cds, left_anchored, _ in left:
            for right_cds, right_anchored, _ in right:
                if left_cds == right_cds:
                    signals.add("shared_local_cds")
                elif left_anchored and right_anchored:
                    delta = _bases(left_cds) - _bases(right_cds)
                    if delta % 3:
                        signals.add("anchored_cds_length_delta_modulo_3")
                    elif delta:
                        signals.add("anchored_cds_length_difference_multiple_of_3")
                    else:
                        signals.add("anchored_cds_equal_length_different_intervals")
                else:
                    signals.add("local_cds_difference_without_shared_coding_anchors")
    return sorted(signals)


def _bases(intervals) -> int:
    return sum(hi - lo + 1 for lo, hi in intervals)


def _interval_objects(intervals):
    return [{"lo": lo, "hi": hi} for lo, hi in intervals]


def _identifier(*parts) -> str:
    payload = json.dumps(parts, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()[:24]


def _event_rows(
    assembly, gene, gene_name, chrom, strand, event, transcripts,
    cassette, long_reads, openprot, conservation,
):
    side = event.terminal_edge
    if side == 0:
        anchors = (event.hi,)
    elif side == -1:
        anchors = (event.lo,)
    else:
        anchors = (event.lo, event.hi)
    event_id = _identifier(assembly, gene.split(".")[0], chrom, strand, event.kind, anchors)
    psi = False
    if event.kind == "cassette":
        left, right = next(chain for chain in event.paths if len(chain) == 2)
        psi = (chrom, strand, event.lo, event.hi, left[1], right[0]) in cassette
    structure_rows = []
    coding_rows = []
    coding_paths = []
    conservation_track, conservation_scores = conservation
    for chain, names in sorted(event.paths.items()):
        path_id = _identifier(event_id, chain)
        termini = sorted({transcripts[name].exons[side] for name in names}) if side is not None else []
        scores = None
        if conservation_track is not None:
            scores = []
            for lo, hi in termini if side is not None else _gaps(chain):
                value = conservation_scores.get((chrom, lo, hi))
                if value is not None:
                    covered, mean = value
                    scores.append({"lo": lo, "hi": hi, "covered_bases": covered, "mean_score": mean})
        structure_rows.append({
            "event_id": event_id, "event_type": event.kind, "gene_id": gene, "gene_name": gene_name,
            "chrom": chrom, "strand": strand, "lo": event.lo, "hi": event.hi, "path_id": path_id,
            "junctions": _interval_objects(chain), "terminal_exons": _interval_objects(termini),
            "transcript_ids": names, "long_read_model_ids": _model_matches(long_reads, chrom, strand, chain, side, termini),
            "conservation_track": conservation_track, "conservation_exons": scores,
            "cassette_psi_eligible": psi,
        })
        coding_path = set()
        for name in names:
            cds = transcripts[name].cds
            local_cds = tuple(
                (max(lo, event.lo), min(hi, event.hi))
                for lo, hi in cds
                if lo <= event.hi and hi >= event.lo
            )
            bases = _bases(cds)
            anchored = side is None and (
                any(lo <= event.lo - 1 <= hi for lo, hi in cds)
                and any(lo <= event.hi + 1 <= hi for lo, hi in cds)
            )
            coding_path.add((local_cds, anchored, bool(bases)))
            coding_rows.append({
                "event_id": event_id, "path_id": path_id, "transcript_id": name,
                "cds_local": _interval_objects(local_cds), "cds_local_bases": _bases(local_cds),
                "cds_transcript_bases": bases, "cds_spans_both_anchors": anchored,
                "openprot_peptide_supported_orfs": (
                    None if openprot is None else sorted(openprot.get((chrom, strand, cds), ()))
                ),
            })
        coding_paths.append(coding_path)
    signals = _coding_signals(coding_paths)
    for row in coding_rows:
        row["coding_signals"] = signals
    return structure_rows, coding_rows


TRANSCRIPTS_SQL = """
WITH coding AS (
    SELECT gene_id, transcript_id, list([lo, hi] ORDER BY lo, hi) AS intervals
    FROM cds_catalog.main.cds
    GROUP BY gene_id, transcript_id
), models AS (
    SELECT gene_id, transcript_id, chrom, strand, list([lo, hi] ORDER BY lo, hi) AS intervals
    FROM exons
    GROUP BY gene_id, transcript_id, chrom, strand
)
SELECT m.gene_id, g.symbol, m.chrom, m.strand, m.transcript_id, m.intervals, c.intervals
FROM models m JOIN genes g USING (gene_id, chrom, strand)
LEFT JOIN coding c USING (gene_id, transcript_id)
ORDER BY m.chrom, m.gene_id, m.strand, m.transcript_id
"""


def _iter_transcripts(connection):
    result = connection.execute(TRANSCRIPTS_SQL)
    while rows := result.fetchmany(4096):
        yield from rows


def _copy_event_rows(connection, staging, identity, long_read_gtf, openprot_bed, conservation_parquet):
    long_reads = _long_reads(long_read_gtf)
    openprot = _openprot(openprot_bed)
    conservation = _conservation(connection, conservation_parquet, identity["assembly"])
    cassette = set(connection.execute("SELECT * FROM cassette_events").fetchall())
    with (staging / "structures.jsonl").open("w", encoding="utf-8") as structures, (
        staging / "coding.jsonl"
    ).open("w", encoding="utf-8") as coding:
        for (gene, gene_name, chrom, strand), rows in groupby(_iter_transcripts(connection), lambda row: row[:4]):
            transcripts = {}
            for _, _, _, _, name, exons, cds in rows:
                merged = _merged_exons(exons)
                transcripts[name] = Transcript(merged, _gaps(merged), tuple(tuple(block) for block in cds or ()))
            for events in (_internal_events(transcripts), _terminal_events(transcripts, strand)):
                for event in events:
                    structure_rows, coding_rows = _event_rows(
                        identity["assembly"], gene, gene_name, chrom, strand, event, transcripts,
                        cassette, long_reads, openprot, conservation,
                    )
                    for row in structure_rows:
                        structures.write(json.dumps(row, separators=(",", ":")) + "\n")
                    for row in coding_rows:
                        coding.write(json.dumps(row, separators=(",", ":")) + "\n")

    for table, columns, order in (
        ("structures", STRUCTURE_COLUMNS, "chrom, lo, hi, strand, event_id, path_id"),
        ("coding", CODING_COLUMNS, "event_id, path_id, transcript_id"),
    ):
        source = _sql_string(staging / f"{table}.jsonl")
        connection.execute(
            f"CREATE TEMP VIEW {table} AS FROM read_json({source}, columns={columns!s}, format='newline_delimited')"
        )
        _copy_parquet(connection, table, staging / f"{table}.parquet", order)


def _sql_string(path: Path) -> str:
    return "'" + str(path).replace("'", "''") + "'"


def _attach_cds(connection, catalog, identity) -> None:
    path = catalog.with_suffix(".cds.duckdb").resolve(strict=True)
    connection.execute(f"ATTACH {_sql_string(path)} AS cds_catalog (READ_ONLY)")
    cds_info = dict(connection.execute("SELECT key, value FROM cds_catalog.main.cds_info").fetchall())
    expected = {key: identity[key] for key in ("assembly", "release", "gtf_sha256")}
    if cds_info != {**expected, "schema_version": CDS_SCHEMA_VERSION}:
        raise ValueError("CDS index identity differs from its annotation catalog")


def _copy_parquet(connection, table: str, path: Path, order: str) -> None:
    connection.execute(
        f"COPY (SELECT * FROM {table} ORDER BY {order}) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)",
        [str(path)],
    )


def build_events(
    config: dict,
    output: Path,
    *,
    cassette_only: bool = False,
    long_read_gtf: Path | None = None,
    openprot_bed: Path | None = None,
    conservation_parquet: Path | None = None,
) -> dict[str, int]:
    """Stage and validate event artifacts from a read-only catalog."""
    from . import require_staging
    require_staging(output.parent)
    catalog = Path(config["catalog"]).resolve(strict=True)
    output.mkdir(parents=True, exist_ok=True)
    settings = {
        "threads": int(config.get("threads", 4)),
        "memory_limit": f"{int(config.get('memory_mb', 3072))} MiB",
    }
    with TemporaryDirectory(prefix=".junctionatlas-events-", dir=output) as directory:
        staging = Path(directory)
        with duckdb.connect(str(catalog), read_only=True, config=settings) as connection:
            connection.execute("SET enable_progress_bar=false")
            identity = dict(connection.execute("SELECT key, value FROM catalog_info").fetchall())
            if identity.get("release") != str(config["release"]):
                raise ValueError("Catalog release differs from the configuration")
            if (long_read_gtf or openprot_bed) and identity["assembly"] != "GRCh38":
                raise ValueError("Optional transcript and protein resources require GRCh38")
            connection.execute(CASSETTE_SQL)
            _copy_parquet(connection, "cassette_events", staging / "cassette.parquet", "chrom, lo, hi, strand")
            counts = {"cassette": connection.execute("SELECT count(*) FROM cassette_events").fetchone()[0]}
            if not cassette_only:
                _attach_cds(connection, catalog, identity)
                _copy_event_rows(
                    connection, staging, identity, long_read_gtf, openprot_bed, conservation_parquet,
                )
                counts.update(_validate_staged(connection, staging, counts["cassette"]))
        for table in counts:
            filename = f"{table}.parquet"
            os.replace(staging / filename, output / filename)
    return counts


def _validate_staged(connection, staging, cassette_count):
    structures = _sql_string(staging / "structures.parquet")
    coding = _sql_string(staging / "coding.parquet")
    connection.execute(f"""
        CREATE TEMP VIEW staged_structures AS FROM read_parquet({structures});
        CREATE TEMP VIEW staged_coding AS FROM read_parquet({coding});
    """)
    path_count, path_keys, psi_count = connection.execute("""
        SELECT count(*), count(DISTINCT (event_id, path_id)),
               count(DISTINCT event_id) FILTER (WHERE cassette_psi_eligible)
        FROM staged_structures
    """).fetchone()
    if path_count != path_keys or psi_count != cassette_count:
        raise ValueError("Duplicate event paths or incomplete PSI event definitions")
    coding_count, coding_keys = connection.execute("""
        SELECT count(*), count(DISTINCT (event_id, path_id, transcript_id))
        FROM staged_coding
    """).fetchone()
    if coding_count != coding_keys:
        raise ValueError("Duplicate transcript coding annotations")
    return {"structures": path_count, "coding": coding_count}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--cassette-only", action="store_true")
    parser.add_argument("--long-read-gtf", type=Path, help="GRCh38 collapsed long-read transcript GTF")
    parser.add_argument("--openprot-bed", type=Path, help="GRCh38 OpenProt minimum-two-peptide BED12")
    parser.add_argument("--conservation-parquet", type=Path, help="Assembly-matched exon conservation scores")
    args = parser.parse_args()
    counts = build_events(
        configuration(args.config), args.output, cassette_only=args.cassette_only,
        long_read_gtf=args.long_read_gtf, openprot_bed=args.openprot_bed,
        conservation_parquet=args.conservation_parquet,
    )
    for table, count in counts.items():
        print(f"{table}\t{count:,}", flush=True)


if __name__ == "__main__":
    main()
