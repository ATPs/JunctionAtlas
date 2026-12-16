"""Build the mm39 junction metadata from reciprocal UCSC chain mappings."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import logging
import os
import subprocess
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

LOGGER = logging.getLogger(__name__)
REJECTION_SCHEMA = pa.schema(
    [
        ("source_partition", pa.string()),
        ("source_row", pa.uint32()),
        ("snaptron_id", pa.uint32()),
        ("reason_code", pa.uint8()),
    ]
)
CHROMOSOMES = tuple(f"chr{suffix}" for suffix in (*range(1, 20), "X", "Y", "M"))
REASONS = {
    name: index
    for index, name in enumerate(
        (
            "mapped",
            "invalid_input",
            "ambiguous_forward",
            "unmapped_forward",
            "incoherent_forward",
            "cross_chromosome",
            "ambiguous_reverse",
            "unmapped_reverse",
            "incoherent_reverse",
            "nonreciprocal",
            "unsupported_contig",
            "target_collision",
        )
    )
}
NO_BLOCK = -1
AMBIGUOUS = -2
SOURCE_COLUMNS = (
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


@dataclass(frozen=True)
class Chain:
    target_chromosome: str
    orientation: int


@dataclass(frozen=True)
class Segments:
    starts: np.ndarray
    chain_ids: np.ndarray
    orientations: np.ndarray
    offsets: np.ndarray

    def map_bases(self, positions):
        segments = np.searchsorted(self.starts, positions, side="right") - 1
        valid = segments >= 0
        segments = np.maximum(segments, 0)
        return (
            np.where(valid, self.chain_ids[segments], NO_BLOCK),
            self.orientations[segments] * positions + self.offsets[segments],
        )


def _segments(blocks):
    events = defaultdict(list)
    for block_id, (lo, hi, *_) in enumerate(blocks):
        events[lo].append((True, block_id))
        events[hi].append((False, block_id))
    active = set()
    segments = []
    for position, changes in sorted(events.items()):
        for opening, block_id in changes:
            (active.add if opening else active.remove)(block_id)
        if len(active) == 1:
            _, _, chain_id, orientation, offset = blocks[next(iter(active))]
        else:
            chain_id = AMBIGUOUS if active else NO_BLOCK
            orientation, offset = 0, 0
        segments.append((position, chain_id, orientation, offset))
    if not segments:
        segments.append((0, NO_BLOCK, 0, 0))
    starts, ids, orientations, offsets = np.asarray(segments, dtype=np.int64).T
    return Segments(starts, ids.astype(np.int32), orientations.astype(np.int8), offsets)


class ChainIndex:
    def __init__(self, compressed):
        blocks = defaultdict(list)
        self.chains = []
        self.sizes = {}
        active = False
        with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(compressed))) as stream:
            for line in stream:
                fields = line.split()
                if not fields or fields[0].startswith("#"):
                    continue
                if fields[0] == "chain":
                    if active or len(fields) != 13:
                        raise ValueError("Malformed UCSC chain header")
                    (
                        _,
                        _,
                        chrom,
                        size,
                        strand,
                        start,
                        end,
                        target,
                        target_size,
                        target_strand,
                        target_start,
                        target_end,
                        _,
                    ) = fields
                    size, position, end = int(size), int(start), int(end)
                    target_size, target_position, target_end = (
                        int(target_size),
                        int(target_start),
                        int(target_end),
                    )
                    if (
                        strand != "+"
                        or target_strand not in {"+", "-"}
                        or not 0 <= position < end <= size
                        or not 0 <= target_position < target_end <= target_size
                        or self.sizes.setdefault(chrom, size) != size
                    ):
                        raise ValueError("Invalid UCSC chain coordinates")
                    orientation = 1 if target_strand == "+" else -1
                    chain_id = len(self.chains)
                    self.chains.append(Chain(target, orientation))
                    active = True
                    continue
                if not active or len(fields) not in (1, 3):
                    raise ValueError("Malformed UCSC chain block")
                length, *gaps = map(int, fields)
                if length <= 0 or any(gap < 0 for gap in gaps):
                    raise ValueError("Invalid UCSC chain block length")
                offset = (
                    target_position - position
                    if orientation == 1
                    else target_size - 1 - target_position + position
                )
                blocks[chrom].append(
                    (position, position + length, chain_id, orientation, offset)
                )
                position += length
                target_position += length
                if gaps:
                    position += gaps[0]
                    target_position += gaps[1]
                    if position >= end or target_position >= target_end:
                        raise ValueError("UCSC chain block exceeds declared bounds")
                else:
                    if position != end or target_position != target_end:
                        raise ValueError(
                            "UCSC chain blocks do not match declared bounds"
                        )
                    active = False
        if active or not self.chains:
            raise ValueError("Incomplete or empty UCSC chain file")
        self.segments = {chrom: _segments(values) for chrom, values in blocks.items()}
        self.empty = _segments([])
        self.orientation = np.asarray(
            [chain.orientation for chain in self.chains], dtype=np.int8
        )

    def map_boundaries(self, chrom, points, status, direction):
        ids, coordinates = self.segments.get(chrom, self.empty).map_bases(points)
        first_chain = ids[:, 0]
        chain_indexes = np.maximum(first_chain, 0)
        orientation = self.orientation[chain_indexes]
        same_chromosome = np.asarray(
            [chain.target_chromosome == chrom for chain in self.chains]
        )[chain_indexes]
        _reject(status, f"ambiguous_{direction}", (ids == AMBIGUOUS).any(axis=1))
        _reject(status, f"unmapped_{direction}", (ids == NO_BLOCK).any(axis=1))
        coherent = (
            (ids == first_chain[:, None]).all(axis=1)
            & (coordinates[:, 1] - coordinates[:, 0] == orientation)
            & (coordinates[:, 3] - coordinates[:, 2] == orientation)
            & ((coordinates[:, 2] - coordinates[:, 1]) * orientation >= 0)
        )
        _reject(status, f"incoherent_{direction}", ~coherent)
        _reject(status, "cross_chromosome", ~same_chromosome)
        return coordinates, orientation


def _reject(status, reason, mask):
    status[(status == 0) & mask] = REASONS[reason]


def lift_boundaries(chrom, start, end, valid_strand, forward, reverse):
    """Map [start-1, start] and [end, end+1] in 1-based coordinates."""
    status = np.zeros(len(start), dtype=np.uint8)
    _reject(
        status,
        "invalid_input",
        (start < 2)
        | (end < start)
        | (end >= forward.sizes.get(chrom, 2**32))
        | ~valid_strand,
    )
    start = start.astype(np.int64)
    end = end.astype(np.int64)
    points = np.column_stack((start - 2, start - 1, end - 1, end))
    target, orientation = forward.map_boundaries(chrom, points, status, "forward")
    flipped = orientation == -1
    reverse_points = np.where(flipped[:, None], target[:, ::-1], target)
    original, reverse_orientation = reverse.map_boundaries(
        chrom, reverse_points, status, "reverse"
    )
    _reject(
        status,
        "nonreciprocal",
        (original != np.where(flipped[:, None], points[:, ::-1], points)).any(axis=1)
        | (orientation != reverse_orientation),
    )
    return (
        np.minimum(target[:, 1], target[:, 2]) + 1,
        np.maximum(target[:, 1], target[:, 2]) + 1,
        flipped,
        status,
    )


def _bool_numpy(array):
    return pc.fill_null(array, False).to_numpy(zero_copy_only=False)


def _lift_batch(batch, chrom, forward, reverse):
    start = batch["start"]
    end = batch["end"]
    strand = batch["strand"]
    valid = (
        _bool_numpy(pc.is_in(strand, value_set=pa.array(["+", "-", "?", "."])))
        & _bool_numpy(pc.is_valid(start))
        & _bool_numpy(pc.is_valid(end))
        & _bool_numpy(pc.is_valid(batch["snaptron_id"]))
    )
    lo, hi, flipped, status = lift_boundaries(
        chrom,
        pc.fill_null(start, 0).to_numpy(),
        pc.fill_null(end, 0).to_numpy(),
        valid,
        forward,
        reverse,
    )
    counts = {
        reason: int(value)
        for reason, value in zip(REASONS, np.bincount(status, minlength=len(REASONS)))
        if value
    }
    accepted = status == 0
    selected = pa.array(accepted)
    mapped = pa.Table.from_batches([batch]).filter(selected)
    mapped = mapped.append_column("mm10_start", start.filter(selected))
    mapped = mapped.append_column("mm10_end", end.filter(selected))
    mapped = mapped.append_column("mm10_strand", strand.filter(selected))
    mapped = mapped.append_column("chain_inverted", pa.array(flipped[accepted]))
    unknown = pc.is_in(mapped["strand"], value_set=pa.array(["?", "."]))
    replacement = {
        "start": pa.array(lo[accepted], type=start.type),
        "end": pa.array(hi[accepted], type=end.type),
        "length": pa.array(hi[accepted] - lo[accepted] + 1, type=batch["length"].type),
        "strand": pc.if_else(
            unknown,
            ".",
            pc.if_else(
                mapped["chain_inverted"],
                pc.if_else(pc.equal(mapped["strand"], "+"), "-", "+"),
                mapped["strand"],
            ),
        ),
    }
    for name, array in replacement.items():
        mapped = mapped.set_column(
            mapped.schema.get_field_index(name), mapped.schema.field(name), array
        )
    return mapped, counts, status


def _without_collisions(table):
    """Drop every row whose target chromosome, interval and strand are shared."""
    lo = table["start"].to_numpy()
    hi = table["end"].to_numpy()
    strand = _bool_numpy(pc.equal(table["strand"], "-")).astype(np.uint8)
    strand += 2 * _bool_numpy(pc.equal(table["strand"], ".")).astype(np.uint8)
    order = np.lexsort((strand, hi, lo))
    same = (
        (lo[order[1:]] == lo[order[:-1]])
        & (hi[order[1:]] == hi[order[:-1]])
        & (strand[order[1:]] == strand[order[:-1]])
    )
    collision = np.zeros(len(table), dtype=bool)
    collision[order[1:][same]] = True
    collision[order[:-1][same]] = True
    rows = np.flatnonzero(~collision)
    ids = table["snaptron_id"].to_numpy()
    sorted_rows = rows[np.lexsort((ids[rows], hi[rows], lo[rows]))]
    return table.take(sorted_rows), collision


def _id_span(table):
    """Report the widest original-ID span in two offset grids of 100 kb."""
    lo = table["start"].to_numpy().astype(np.int64)
    ids = table["snaptron_id"].to_numpy()
    old = table["mm10_start"].to_numpy()
    widest = {"window_bp": 100000, "id_span": 0}
    if not len(lo):
        return widest
    for offset in (0, 50000):
        bins = (lo - offset - 1) // 100000
        changes = np.r_[0, np.flatnonzero(bins[1:] != bins[:-1]) + 1]
        spans = np.maximum.reduceat(ids, changes) - np.minimum.reduceat(ids, changes)
        index = int(spans.argmax())
        if spans[index] > widest["id_span"]:
            first = int(bins[changes[index]]) * 100000 + offset + 1
            stop = int(changes[index + 1]) if index + 1 < len(changes) else len(lo)
            old_range = old[changes[index] : stop]
            widest = {
                "window_bp": 100000,
                "window_start": max(first, 1),
                "window_end": first + 99999,
                "id_span": int(spans[index]),
                "junctions": len(old_range),
                "mm10_start_span": int(old_range.max() - old_range.min()),
            }
    return widest


def _sample(table):
    """Collect evenly spaced accepted junctions and examples of inverted paths."""
    indexes = np.linspace(0, len(table) - 1, min(32, len(table)), dtype=np.int64)
    flipped = _bool_numpy(table["chain_inverted"])
    inversions = np.flatnonzero(flipped)
    indexes = np.union1d(
        indexes,
        inversions[
            np.linspace(
                0, len(inversions) - 1, min(16, len(inversions)), dtype=np.int64
            )
        ],
    )
    return (
        table.select(
            [
                "chromosome",
                "start",
                "end",
                "strand",
                "mm10_start",
                "mm10_end",
                "mm10_strand",
                "chain_inverted",
            ]
        )
        .take(indexes)
        .to_pylist()
    )


def _check_ucsc(entries, chains, binary, directory):
    """Compare accepted left and right two-base splice windows in both directions."""
    original, target = {}, {}
    for index, entry in enumerate(entries):
        chrom = entry["chromosome"]
        old_strand, strand = entry["mm10_strand"], entry["strand"]
        if strand == ".":
            old_strand, strand = "+", "-" if entry["chain_inverted"] else "+"
        for side, (lo, hi) in enumerate(
            (
                (entry["mm10_start"] - 2, entry["mm10_start"]),
                (entry["mm10_end"] - 1, entry["mm10_end"] + 1),
            )
        ):
            original[f"{index}_{side}"] = (chrom, lo, hi, old_strand)
        target_bounds = [
            (entry["start"] - 2, entry["start"]),
            (entry["end"] - 1, entry["end"] + 1),
        ]
        if entry["chain_inverted"]:
            target_bounds.reverse()
        for side, (lo, hi) in enumerate(target_bounds):
            target[f"{index}_{side}"] = (chrom, lo, hi, strand)

    for chain, source, expected in zip(chains, (original, target), (target, original)):
        input_bed, output_bed, unmapped = (
            directory / "sample.bed",
            directory / "lifted.bed",
            directory / "unmapped.bed",
        )
        with input_bed.open("w") as stream:
            for name, (chrom, lo, hi, strand) in source.items():
                stream.write(f"{chrom}\t{lo}\t{hi}\t{name}\t0\t{strand}\n")
        subprocess.run(
            [
                str(binary),
                "-multiple",
                "-noSerial",
                "-minMatch=1",
                str(input_bed),
                str(chain),
                str(output_bed),
                str(unmapped),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        observed = {}
        with output_bed.open() as stream:
            for line in stream:
                chrom, lo, hi, name, _, strand = line.split()
                if name in observed:
                    raise ValueError(
                        f"UCSC liftOver found multiple mappings for sample window {name}"
                    )
                observed[name] = (chrom, int(lo), int(hi), strand)
        if observed != expected:
            disagreement = sorted(
                key
                for key in observed.keys() | expected.keys()
                if observed.get(key) != expected.get(key)
            )
            key = disagreement[0]
            raise ValueError(
                f"UCSC liftOver disagreement using {chain.name} for {key}: "
                f"expected {expected.get(key)}, observed {observed.get(key)}"
            )
    return {
        "junctions": len(entries),
        "windows_per_direction": len(original),
        "status": "PASS",
    }


def _sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _write_partition(table, path):
    pq.write_table(
        table,
        path,
        compression="zstd",
        compression_level=5,
        row_group_size=1048576,
        use_dictionary=[
            "chromosome",
            "strand",
            "left_motif",
            "right_motif",
            "left_annotated",
            "right_annotated",
            "mm10_strand",
        ],
        column_encoding={
            name: "DELTA_BINARY_PACKED"
            for name in (
                "snaptron_id",
                "start",
                "end",
                "length",
                "mm10_start",
                "mm10_end",
            )
        },
        sorting_columns=pq.SortingColumn.from_ordering(
            table.schema,
            [
                ("start", "ascending"),
                ("end", "ascending"),
                ("snaptron_id", "ascending"),
            ],
        ),
    )
    observed = pq.ParquetFile(path)
    if (
        observed.metadata.num_rows != len(table)
        or observed.schema_arrow != table.schema
    ):
        raise ValueError(f"Published Parquet does not match its input: {path.name}")


def _write_rejections(writer, partition, source_rows, ids, reasons):
    if len(source_rows):
        writer.write_table(
            pa.Table.from_arrays(
                [
                    pa.repeat(partition, len(source_rows)),
                    pa.array(source_rows),
                    ids,
                    pa.array(reasons),
                ],
                schema=REJECTION_SCHEMA,
            )
        )


def _lift_partition(
    parquet, chrom, source_partition, forward, reverse, unsupported, writer, source_ids
):
    parts, counts = [], Counter()
    offset = 0
    for batch in parquet.iter_batches(batch_size=524288):
        rows = np.arange(offset, offset + len(batch), dtype=np.uint32)
        offset += len(batch)
        ids = batch["snaptron_id"]
        np.add.at(source_ids, ids.to_numpy(), 1)
        match = pc.equal(batch["chromosome"], chrom)
        if source_partition == "other":
            for item in pc.value_counts(batch["chromosome"]).to_pylist():
                if item["values"] != chrom:
                    unsupported[item["values"] or "(missing)"] += item["counts"]
            on_chromosome = _bool_numpy(match)
            rejected = ~on_chromosome
            _write_rejections(
                writer,
                source_partition,
                rows[rejected],
                ids.filter(pa.array(rejected)),
                np.full(rejected.sum(), REASONS["unsupported_contig"], dtype=np.uint8),
            )
            rows = rows[on_chromosome]
            batch = batch.filter(match)
        elif not _bool_numpy(match).all():
            raise ValueError(f"Unexpected contig in {source_partition} partition")
        if len(batch):
            mapped, audit, status = _lift_batch(batch, chrom, forward, reverse)
            rejected = status != 0
            _write_rejections(
                writer,
                source_partition,
                rows[rejected],
                batch["snaptron_id"].filter(pa.array(rejected)),
                status[rejected],
            )
            parts.append(mapped.append_column("source_row", pa.array(rows[~rejected])))
            counts.update(audit)

    if parts:
        table = pa.concat_tables(parts)
    else:
        schema = parquet.schema_arrow
        for original in ("start", "end", "strand"):
            schema = schema.append(
                pa.field(f"mm10_{original}", schema.field(original).type)
            )
        schema = schema.append(pa.field("chain_inverted", pa.bool_()))
        schema = schema.append(pa.field("source_row", pa.uint32()))
        table = pa.Table.from_batches([], schema)
    selected, collision = _without_collisions(table)
    collision_count = int(collision.sum())
    _write_rejections(
        writer,
        source_partition,
        table["source_row"].to_numpy()[collision],
        table["snaptron_id"].filter(pa.array(collision)),
        np.full(collision_count, REASONS["target_collision"], dtype=np.uint8),
    )
    table = selected.drop(["source_row"])
    counts["target_collision"] += collision_count
    counts["mapped"] -= collision_count
    counts["input"] = sum(counts.values())
    counts["inverted"] = int(
        pc.sum(pc.cast(table["chain_inverted"], pa.uint64())).as_py() or 0
    )
    counts["unstranded"] = int(_bool_numpy(pc.equal(table["strand"], ".")).sum())
    return table, counts


def build_liftover(
    source: Path, forward_chain: Path, reverse_chain: Path, output: Path, binary: Path
):
    """Publish a checked mm10→mm39 junction-only sidecar as an atomic directory."""
    source, output = source.resolve(strict=True), output.resolve()
    if output.exists() or output.is_relative_to(source):
        raise ValueError(
            "The output must be a new directory outside the source snapshot"
        )
    source_bytes = (source / "_manifest.json").read_bytes()
    snapshot = json.loads(source_bytes)
    if snapshot.get("dataset") != "srav1m" or snapshot.get("status") != "PASS":
        raise ValueError("Expected a validated srav1m source compilation")
    chain_bytes = [path.read_bytes() for path in (forward_chain, reverse_chain)]
    forward, reverse = (ChainIndex(raw) for raw in chain_bytes)
    partitions, source_partitions, audit, unsupported, sample = (
        {},
        {},
        {},
        Counter(),
        [],
    )
    group_paths = {
        path.stem.removeprefix("junction_"): path
        for path in sorted((source / "junction").glob("junction_*.parquet"))
    }
    expected = set(snapshot["available_chromosome_groups"])
    if group_paths.keys() != expected or expected - {*CHROMOSOMES, "other"}:
        raise ValueError("Unexpected source junction partition set")

    with tempfile.TemporaryDirectory(
        prefix=".junctionatlas-mm39-", dir=output.parent
    ) as temporary:
        work = Path(temporary)
        staging = work / output.name
        staging.mkdir(mode=0o755)
        rejection_path = staging / "rejected.parquet"
        source_ids = np.zeros(snapshot["junction_rows"], dtype=np.uint8)
        with pq.ParquetWriter(
            rejection_path, REJECTION_SCHEMA, compression="zstd"
        ) as writer:
            for source_partition, path in group_paths.items():
                parquet = pq.ParquetFile(path)
                if (
                    tuple(parquet.schema_arrow.names) != SOURCE_COLUMNS
                    or [str(field) for field in parquet.schema_arrow]
                    != snapshot["junction_schema"]
                ):
                    raise ValueError(
                        f"Source Parquet schema differs from the manifest: {path.name}"
                    )
                chrom = "chrM" if source_partition == "other" else source_partition
                table, counts = _lift_partition(
                    parquet,
                    chrom,
                    source_partition,
                    forward,
                    reverse,
                    unsupported,
                    writer,
                    source_ids,
                )
                converted = counts["input"] + (
                    sum(unsupported.values()) if source_partition == "other" else 0
                )
                if converted != parquet.metadata.num_rows:
                    raise ValueError(
                        f"Lift audit does not account for every input row: {path.name}"
                    )
                source_partitions[source_partition] = {
                    "path": str(path.relative_to(source)),
                    "rows": converted,
                    "sha256": _sha256(path),
                }
                audit[chrom] = dict(counts)
                LOGGER.info(
                    "%s: %s input, %s mapped", chrom, counts["input"], len(table)
                )
                if not len(table):
                    continue
                target = staging / f"junction_{chrom}.parquet"
                _write_partition(table.drop(["chain_inverted"]), target)
                sample.extend(_sample(table))
                partitions[chrom] = {
                    "path": target.name,
                    "source_partition": source_partition,
                    "rows": len(table),
                    "bytes": target.stat().st_size,
                    "sha256": _sha256(target),
                    "max_source_id_span": _id_span(table),
                }

        for contig, count in sorted(unsupported.items()):
            audit[contig] = {"input": count, "unsupported_contig": count}
        totals = Counter()
        for counts in audit.values():
            totals.update(counts)
        rejection_count = pq.ParquetFile(rejection_path).metadata.num_rows
        if not (source_ids == 1).all():
            raise ValueError(
                "Source snaptron_id values do not form a unique dense range"
            )
        if (
            totals["input"] != snapshot["junction_rows"]
            or sum(item["rows"] for item in partitions.values()) != totals["mapped"]
            or rejection_count + totals["mapped"] != totals["input"]
        ):
            raise ValueError(
                "Lift audit differs from the source manifest or output counts"
            )
        if not sample:
            raise ValueError("No mapped junctions available for the UCSC cross-check")
        validation = _check_ucsc(sample, (forward_chain, reverse_chain), binary, work)
        if [_sha256(path) for path in (forward_chain, reverse_chain)] != [
            hashlib.sha256(raw).hexdigest() for raw in chain_bytes
        ] or (source / "_manifest.json").read_bytes() != source_bytes:
            raise ValueError("Source provenance changed during liftOver")
        manifest = {
            "status": "PASS",
            "version": 1,
            "dataset": "srav1m",
            "original_assembly": "GRCm38",
            "assembly": "GRCm39",
            "source_manifest_sha256": hashlib.sha256(source_bytes).hexdigest(),
            "chains": {
                direction: {
                    "path": str(path.resolve()),
                    "sha256": hashlib.sha256(raw).hexdigest(),
                }
                for direction, path, raw in zip(
                    ("mm10_to_mm39", "mm39_to_mm10"),
                    (forward_chain, reverse_chain),
                    chain_bytes,
                )
            },
            "source_partitions": source_partitions,
            "partitions": partitions,
            "audit": {"total": dict(totals), "chromosomes": audit},
            "rejected": {
                "path": rejection_path.name,
                "rows": rejection_count,
                "bytes": rejection_path.stat().st_size,
                "sha256": _sha256(rejection_path),
                "source_row": "Zero-based row ordinal in source_partition Parquet.",
                "reason_codes": {name: code for name, code in REASONS.items()},
            },
            "ucsc_liftover": {**validation, "binary_sha256": _sha256(binary)},
            "semantics": {
                "coordinates": "One-based inclusive junction boundaries.",
                "strand": "Unstranded source records are mapped as '.' with the original strand available in mm10_strand.",
                "mapping": "The intronic and exonic bases at both boundaries map uniquely and adjacently on an orientation-consistent same-chromosome chain in each direction. The reverse chain recovers all four original positions.",
                "contigs": "Canonical autosomes, chrX, chrY and chrM. Source aliases, alternative contigs and spike-ins are excluded.",
                "historical_fields": "annotated, left_motif, right_motif, left_annotated and right_annotated retain the mm10 Snaptron annotation and orientation.",
                "read_observations": "Use the original source partition and snaptron_id for the existing read observations.",
                "collisions": "All records sharing a target chromosome, start, end and strand are rejected.",
            },
        }
        (staging / "_manifest.json").write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n"
        )
        os.rename(staging, output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("forward_chain", type=Path)
    parser.add_argument("reverse_chain", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--ucsc-lift-over", type=Path, default=Path("/data/p/bin/liftOver")
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    LOGGER.info(
        "Published %s",
        build_liftover(
            args.source,
            args.forward_chain,
            args.reverse_chain,
            args.output,
            args.ucsc_lift_over,
        ),
    )


if __name__ == "__main__":
    main()
