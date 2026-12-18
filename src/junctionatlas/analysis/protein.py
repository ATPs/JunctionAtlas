"""Index conditional protein comparisons for novel GRCh38 splice paths."""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import lru_cache, partial
import hashlib
from itertools import accumulate
import json
import multiprocessing
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import duckdb

from ..build import _input_text
from ..locus import rows
from ..query import configuration
from . import require_staging
from .context import PARTITIONS
from .events import Chain, _gaps, _long_reads
from .functional import CODONS, COMPLEMENT, ReferenceSequence


MAX_PREVIEWS = 4
MAX_ALIGNMENT_AA = 96
FLANK_AA = 8
ATTR = re.compile(r'(\w+) "([^"]+)"')
COLUMNS = """
    chrom: 'VARCHAR', lo: 'UINTEGER', hi: 'UINTEGER', strand: 'VARCHAR',
    protein_label: 'VARCHAR', unresolved_reason: 'VARCHAR', prediction_count: 'UINTEGER',
    predictions: 'STRUCT(
        gene_name VARCHAR, transcript_id VARCHAR, transcript_name VARCHAR, protein_id VARCHAR,
        path_source VARCHAR, model_ids VARCHAR[], model_count UINTEGER, coding_path_distance UINTEGER,
        frame_status VARCHAR, terminal_frame_status VARCHAR, path_frame_status VARCHAR, stop_status VARCHAR,
        change_status VARCHAR, coding_delta_nt INTEGER, ref_protein_length UINTEGER,
        predicted_protein_length UINTEGER, stop_aa_position UINTEGER, stop_codon VARCHAR,
        reference_stop_codon VARCHAR, downstream_junction_distance_nt UINTEGER,
        stop_precedes_junction BOOLEAN,
        ref_aa_start UINTEGER, alt_aa_start UINTEGER, alignment_reference VARCHAR,
        alignment_match VARCHAR, alignment_predicted VARCHAR, alignment_partial BOOLEAN
    )[]'
"""


@dataclass(frozen=True, slots=True)
class SplicedPath:
    """Exons in transcript order with zero-based transcript offsets."""

    exons: Chain
    strand: str
    ends: tuple[int, ...]

    @classmethod
    def from_genomic(cls, exons: Chain, strand: str):
        ordered = exons if strand == "+" else exons[::-1]
        return cls(ordered, strand, tuple(accumulate(hi - lo + 1 for lo, hi in ordered)))

    def before(self, position: int) -> int:
        """Number of exonic bases before a genomic position in transcript order."""
        if self.strand == "+":
            return sum(max(0, min(hi + 1, position) - lo) for lo, hi in self.exons)
        return sum(max(0, hi - max(lo - 1, position)) for lo, hi in self.exons)

    def offset(self, position: int) -> int | None:
        count = 0
        for lo, hi in self.exons:
            if lo <= position <= hi:
                return count + (position - lo if self.strand == "+" else hi - position)
            count += hi - lo + 1
        return None

    def codon_offset(self, bases: tuple[int, ...]) -> int | None:
        first = self.offset(bases[0])
        if first is None or any(self.offset(base) != first + i for i, base in enumerate(bases[1:], 1)):
            return None
        return first

    def blocks(self, start: int, end: int) -> Chain:
        """Clip to a half-open transcript interval, retaining transcript order."""
        blocks = []
        previous = 0
        for (lo, hi), boundary in zip(self.exons, self.ends):
            left, right = max(start, previous) - previous, min(end, boundary) - previous
            if left < right:
                blocks.append((lo + left, lo + right - 1) if self.strand == "+" else
                              (hi - right + 1, hi - left))
            previous = boundary
            if previous >= end:
                break
        return tuple(blocks)


@dataclass(frozen=True, slots=True, eq=False)
class Reference:
    chrom: str
    strand: str
    transcript_id: str
    transcript_name: str
    protein_id: str
    gene_id: str
    gene_name: str
    priority: int
    exons: Chain
    path: SplicedPath
    start_bases: tuple[int, ...]
    stop_bases: tuple[int, ...]
    start: int
    stop: int


def _reference(chrom, strand, attrs, tags, features):
    def codon(kind):
        bases = [base for lo, hi, _ in features[kind] for base in range(lo, hi + 1)]
        return tuple(sorted(bases, reverse=strand == "-"))

    exons = tuple(sorted((lo, hi) for lo, hi, _ in features["exon"]))
    start_bases, stop_bases = codon("start_codon"), codon("stop_codon")
    if len(start_bases) != 3 or len(stop_bases) != 3 or not exons:
        return None
    path = SplicedPath.from_genomic(exons, strand)
    start, stop = path.codon_offset(start_bases), path.codon_offset(stop_bases)
    if start is None or stop is None or stop <= start or (stop - start) % 3:
        return None
    cds = sorted(features["CDS"], reverse=strand == "-")
    if path.blocks(start, stop) != tuple((lo, hi) for lo, hi, _ in cds):
        return None
    offset = 0
    for lo, hi, phase in cds:
        if phase != str(-offset % 3):
            return None
        offset += hi - lo + 1
    priorities = ("MANE_Select", "Ensembl_canonical", "Ensembl_canonical_extended",
                  "GENCODE_Primary", "appris_principal_1")
    priority = next((i for i, tag in enumerate(priorities) if tag in tags), len(priorities))
    transcript_id = attrs["transcript_id"]
    return Reference(chrom, strand, transcript_id, attrs.get("transcript_name", transcript_id),
                     attrs["protein_id"], attrs["gene_id"], attrs.get("gene_name", attrs["gene_id"]),
                     priority, exons, path, start_bases, stop_bases, start, stop)


def _references(gtf, chromosomes):
    """Read complete nuclear protein-coding transcripts from transcript-grouped GENCODE GTF."""
    current = None
    features = defaultdict(list)
    wanted = {"exon", "CDS", "start_codon", "stop_codon"}
    with _input_text(gtf) as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, kind, lo, hi, _, strand, phase, attributes = line.split("\t", 8)
            if kind in {"gene", "transcript"}:
                if current and (reference := _reference(*current, features)):
                    yield reference
                current = None
                features.clear()
                if kind == "transcript" and chrom in chromosomes and strand in {"+", "-"}:
                    entries = ATTR.findall(attributes)
                    attrs = dict(entries)
                    tags = {value for key, value in entries if key == "tag"}
                    if (attrs.get("transcript_type") == "protein_coding" and attrs.get("protein_id")
                            and not tags.intersection({"cds_start_NF", "cds_end_NF"})):
                        current = chrom, strand, attrs, tags
            elif current and kind in wanted:
                features[kind].append((int(lo), int(hi), phase))
    if current and (reference := _reference(*current, features)):
        yield reference


def _indices(references):
    left, right, genes = defaultdict(set), defaultdict(set), defaultdict(list)
    for reference in references:
        genes[reference.chrom, reference.strand, reference.gene_id.split(".")[0]].append(reference)
        for lo, hi in _gaps(reference.exons):
            for index, site, base in ((left, lo, lo - 1), (right, hi, hi + 1)):
                offset = reference.path.offset(base)
                if reference.start + 2 < offset < reference.stop:
                    index[reference.chrom, reference.strand, site].add(reference)
    return left, right, genes


def _single_path(reference, lo, hi):
    """Replace a segment with one gap between two coding splice edges of this transcript."""
    exons = tuple(exon for exon in reference.exons if exon[1] < lo or exon[0] > hi)
    return SplicedPath.from_genomic(exons, reference.strand)


def _flair_paths(entries, strand):
    models = defaultdict(list)
    for model, chain, _, first, last in entries:
        starts = [first[0], *(hi + 1 for _, hi in chain)]
        ends = [*(lo - 1 for lo, _ in chain), last[1]]
        gene = model.rsplit("_", 1)[-1].split(".")[0]
        models[gene, tuple(zip(starts, ends))].append(model)
    for (gene, exons), ids in models.items():
        yield gene, SplicedPath.from_genomic(exons, strand), sorted(set(ids))


def _transcribe(fetch, chrom, strand, blocks):
    bases = [fetch(chrom, lo, hi) for lo, hi in blocks]
    if strand == "-":
        return "".join(block.translate(COMPLEMENT)[::-1] for block in bases)
    return "".join(bases)


def _translate(dna):
    return "".join(CODONS.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def _translate_path(fetch, chrom, strand, blocks):
    dna = _transcribe(fetch, chrom, strand, blocks)
    residues = []
    for i in range(0, len(dna) - 2, 3):
        codon = dna[i:i + 3]
        amino_acid = CODONS.get(codon, "X")
        if amino_acid == "*":
            return "".join(residues), codon
        residues.append(amino_acid)
    return "".join(residues), None


@lru_cache(maxsize=8192)
def _global_alignment(reference, predicted):
    """Needleman-Wunsch with match +2, mismatch -1, gap -2 on bounded AA strings."""
    if not reference or not predicted:
        return reference or "-" * len(predicted), predicted or "-" * len(reference)
    width = len(predicted) + 1
    previous = [-2 * i for i in range(width)]
    directions = [bytes([2]) * width]
    for i, aa in enumerate(reference, 1):
        current = [-2 * i]
        trace = bytearray([1])
        for j, other in enumerate(predicted, 1):
            diagonal = previous[j - 1] + (2 if aa == other else -1)
            deletion = previous[j] - 2
            insertion = current[-1] - 2
            best = max(diagonal, deletion, insertion)
            current.append(best)
            trace.append(0 if best == diagonal else 1 if best == deletion else 2)
        previous = current
        directions.append(trace)
    ref, alt = [], []
    i, j = len(reference), len(predicted)
    while i or j:
        move = directions[i][j]
        ref.append(reference[i - 1] if move != 2 else "-")
        alt.append(predicted[j - 1] if move != 1 else "-")
        i -= move != 2
        j -= move != 1
    return "".join(reversed(ref)), "".join(reversed(alt))


def _localized_alignment(reference, predicted, ref_focal, alt_focal, same_stop):
    common = len(os.path.commonprefix([reference, predicted]))
    suffix = 0
    if same_stop:
        suffix = len(os.path.commonprefix([reference[common:][::-1], predicted[common:][::-1]]))
    ref_end = len(reference) - suffix
    alt_end = len(predicted) - suffix
    complete = max(ref_end, alt_end) - common <= MAX_ALIGNMENT_AA - 2 * FLANK_AA
    if common == len(reference) == len(predicted):
        ref_start = alt_start = max(0, min(ref_focal, len(reference) - 1) - FLANK_AA)
        ref_end = alt_end = min(len(reference), ref_start + 2 * FLANK_AA)
        ref, alt = reference[ref_start:ref_end], predicted[alt_start:alt_end]
    elif complete:
        ref_start = alt_start = max(0, common - FLANK_AA)
        ref, alt = _global_alignment(reference[common:ref_end], predicted[common:alt_end])
        left = reference[ref_start:common]
        right = reference[ref_end:ref_end + min(suffix, FLANK_AA)]
        ref, alt = left + ref + right, left + alt + right
    else:
        ref_start = max(0, min(ref_focal, len(reference) - 1) - FLANK_AA)
        alt_start = max(0, min(alt_focal, len(predicted) - 1) - FLANK_AA)
        ref, alt = _global_alignment(reference[ref_start:ref_start + MAX_ALIGNMENT_AA],
                                     predicted[alt_start:alt_start + MAX_ALIGNMENT_AA])
    return {
        "ref_aa_start": ref_start + 1,
        "alt_aa_start": alt_start + 1,
        "alignment_reference": ref,
        "alignment_match": "".join("|" if a == b else " " for a, b in zip(ref, alt)),
        "alignment_predicted": alt,
        "alignment_partial": not complete,
    }


def _coding_junctions(path, start, stop):
    return frozenset(_gaps(tuple(sorted(path.blocks(start, stop)))))


def _coding_phases(path, start, stop):
    """Return each coding block with the phase of its first genomic base."""
    phase = 0
    phases = []
    direction = 1 if path.strand == "+" else -1
    for lo, hi in path.blocks(start, stop):
        genomic_phase = phase if direction == 1 else phase + hi - lo
        phases.append((lo, hi, (genomic_phase - direction * lo) % 3))
        phase += hi - lo + 1
    return phases if direction == 1 else phases[::-1]


def _path_frame(reference, path, start, stop, coding_delta):
    if coding_delta % 3:
        return "shifted"
    known = _coding_phases(reference.path, reference.start, reference.stop)
    alternative = _coding_phases(path, start, stop)
    i = j = 0
    while i < len(known) and j < len(alternative):
        lo, hi, phase = known[i]
        alt_lo, alt_hi, alt_phase = alternative[j]
        if phase != alt_phase and lo <= alt_hi and alt_lo <= hi:
            return "shifted"
        i += hi <= alt_hi
        j += alt_hi <= hi
    return "preserved"


def _compare(reference, path, junction, ref_protein, ref_stop_codon, translate_path, model_ids):
    start = path.codon_offset(reference.start_bases)
    stop = path.codon_offset(reference.stop_bases)
    if start is None or stop is None or stop <= start:
        return None
    lo, hi = junction
    donor, acceptor = (lo - 1, hi + 1) if reference.strand == "+" else (hi + 1, lo - 1)
    donor_offset, acceptor_offset = path.offset(donor), path.offset(acceptor)
    if (donor_offset is None or acceptor_offset is None or donor_offset + 1 != acceptor_offset
            or not start + 2 < donor_offset < acceptor_offset < stop):
        return None
    protein, stop_codon = translate_path(reference.chrom, reference.strand, path.blocks(start, path.ends[-1]))
    if not protein.startswith("M") or "X" in protein:
        return None

    stop_start = 3 * len(protein)
    if stop_codon is None:
        stop_status = "no_stop_observed"
    elif start + stop_start == stop:
        stop_status = "reference_stop"
    elif start + stop_start + 3 <= stop:
        stop_status = "premature_stop"
    else:
        stop_status = "alternative_stop"
    delta = (stop - start) - (reference.stop - reference.start)
    reference_acceptor = reference.path.offset(acceptor)
    frame = "unresolved"
    if reference_acceptor is not None and reference.start < reference_acceptor < reference.stop:
        frame = "shifted" if (acceptor_offset - start - reference_acceptor + reference.start) % 3 else "preserved"
    altered = "unchanged" if protein == ref_protein and stop_status == "reference_stop" else "changed"
    distance = len(_coding_junctions(reference.path, reference.start, reference.stop)
                   ^ _coding_junctions(path, start, stop))
    ref_focal = max(0, reference.path.before(donor) + 1 - reference.start) // 3
    alt_focal = (acceptor_offset - start) // 3
    fields = {
        "gene_name": reference.gene_name,
        "transcript_id": reference.transcript_id,
        "transcript_name": reference.transcript_name,
        "protein_id": reference.protein_id,
        "path_source": "flair" if model_ids else "single_junction",
        "model_ids": model_ids[:MAX_PREVIEWS],
        "model_count": len(model_ids),
        "coding_path_distance": distance,
        "frame_status": frame,
        "terminal_frame_status": "shifted" if delta % 3 else "preserved",
        "path_frame_status": (_path_frame(reference, path, start, stop, delta) if model_ids else frame),
        "stop_status": stop_status,
        "change_status": altered,
        "coding_delta_nt": delta,
        "ref_protein_length": len(ref_protein),
        "predicted_protein_length": len(protein) if stop_codon else None,
        "stop_aa_position": len(protein) + 1 if stop_codon else None,
        "stop_codon": stop_codon,
        "reference_stop_codon": ref_stop_codon,
        "downstream_junction_distance_nt": (
            max(0, path.ends[-2] - start - stop_start - 3) if stop_codon else None
        ),
        "stop_precedes_junction": bool(stop_codon and start + stop_start + 3 <= acceptor_offset),
    }
    alignment = (ref_protein + "*", protein + ("*" if stop_codon else ""), ref_focal, alt_focal,
                 stop_status == "reference_stop")
    return fields, alignment


def _consequence(prediction):
    if prediction["stop_status"] == "premature_stop":
        return "Predicted premature stop"
    if "shifted" in (prediction["frame_status"], prediction["path_frame_status"]):
        return "Predicted frameshift"
    if prediction["stop_status"] == "alternative_stop":
        return "Predicted alternative stop"
    if prediction["stop_status"] == "no_stop_observed":
        return "Predicted stop unresolved"
    if prediction["change_status"] == "unchanged":
        return "Predicted protein sequence unchanged"
    if prediction["frame_status"] == "preserved":
        return "Predicted in-frame change"
    return "Predicted amino acid change"


def _summarize(comparisons):
    if not comparisons:
        return "Protein consequence unresolved", 0, []
    comparisons.sort(key=lambda row: row[0])
    strongest = comparisons[0][0][:2]
    leading = {_consequence(entry) for ranking, entry, _ in comparisons if ranking[:2] == strongest}
    label = next(iter(leading)) if len(leading) == 1 else "Predicted consequences vary"
    selected, remaining, seen = [], [], set()
    for _, entry, alignment in comparisons:
        category = (entry["path_source"], _consequence(entry))
        if category in seen:
            remaining.append((entry, alignment))
        else:
            selected.append((entry, alignment))
            seen.add(category)
    previews = [{**entry, **_localized_alignment(*alignment)}
                for entry, alignment in (selected + remaining)[:MAX_PREVIEWS]]
    return label, len(comparisons), previews


def _reference_protein(reference, fetch):
    dna = _transcribe(fetch, reference.chrom, reference.strand,
                      reference.path.blocks(reference.start, reference.stop + 3))
    translated = _translate(dna)
    if dna.startswith("ATG") and translated.endswith("*") and "*" not in translated[:-1] and "X" not in translated:
        return translated[:-1], dna[-3:]
    return None


def _build_partition(db, path, inputs, references, flair, fetch, work):
    left, right, genes = references
    translate_path = lru_cache(maxsize=8192)(partial(_translate_path, fetch))

    @lru_cache(maxsize=4096)
    def reference_protein(reference):
        return _reference_protein(reference, fetch)

    candidates = db.execute("""
        SELECT chrom, lo, hi, strand FROM read_parquet(?, hive_partitioning=false)
        WHERE NOT known AND (frame_status IS NOT NULL OR long_read_model_count > 0)
        ORDER BY lo, hi, strand, chrom
    """, [str(inputs)]).fetchall()
    source = work / "predictions.jsonl"
    with source.open("w", encoding="utf-8") as output:
        for chrom, lo, hi, strand in candidates:
            junction = lo, hi
            direct = left.get((chrom, strand, lo), set()) & right.get((chrom, strand, hi), set())
            models = flair.get((chrom, strand, junction), ())
            eligible = [(reference, _single_path(reference, lo, hi), ())
                        for reference in direct]
            phased = defaultdict(set)
            for gene, isoform, model_ids in _flair_paths(models, strand):
                related = genes.get((chrom, strand, gene), ()) if gene.startswith("ENSG") else direct
                for reference in related:
                    start = isoform.codon_offset(reference.start_bases)
                    if start is not None:
                        exons = tuple(sorted(isoform.blocks(start, isoform.ends[-1])))
                        phased[reference, exons].update(model_ids)
            eligible.extend((reference, SplicedPath.from_genomic(exons, strand), tuple(sorted(ids)))
                            for (reference, exons), ids in phased.items())
            comparisons = []
            for reference, isoform, model_ids in eligible:
                protein = reference_protein(reference)
                if protein and (result := _compare(reference, isoform, junction, *protein, translate_path, model_ids)):
                    fields, alignment = result
                    ranking = (not model_ids, fields["coding_path_distance"], reference.priority,
                               reference.transcript_id, model_ids)
                    comparisons.append((ranking, fields, alignment))
            label, prediction_count, predictions = _summarize(comparisons)
            reason = None
            if prediction_count == 0:
                reason = "No complete compatible coding path could be reconstructed"
            output.write(json.dumps({
                "chrom": chrom, "lo": lo, "hi": hi, "strand": strand, "protein_label": label,
                "unresolved_reason": reason, "prediction_count": prediction_count, "predictions": predictions,
            }, separators=(",", ":")) + "\n")
    return db.execute(f"""
        COPY (
            SELECT * FROM read_json(?, format='newline_delimited', columns={{{COLUMNS}}})
            ORDER BY lo, hi, strand, chrom
        ) TO ? (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 4096)
    """, [str(source), str(path)]).fetchone()[0]


def _partition_worker(partitions, functional, fai, references, flair, work, threads):
    sequence = ReferenceSequence(fai.with_suffix(""), fai)
    counts = {}
    try:
        settings = {"threads": threads, "memory_limit": "3GB", "temp_directory": str(work / "spill")}
        with duckdb.connect(config=settings) as db:
            fetch = lru_cache(maxsize=32768)(sequence.fetch)
            for partition in partitions:
                filename = f"{partition}.parquet"
                counts[partition] = _build_partition(
                    db, work / filename, functional / filename, references, flair, fetch, work,
                )
                print(partition, counts[partition], flush=True)
    finally:
        sequence.close()
    return counts


def _parallel_worker(partitions, functional, fai, work, threads):
    # Populated before fork so workers share the read-only in-memory source indexes.
    return _partition_worker(partitions, functional, fai, *_parallel_sources, work, threads)


_parallel_sources = ()


def build(config, root: Path, functional: Path, long_read_gtf: Path, *, threads=2, jobs=1) -> dict[str, int]:
    """Build all optional protein partitions in an unpublished release."""
    require_staging(root)
    if not 1 <= jobs <= len(PARTITIONS) or threads < 1:
        raise ValueError("Choose positive worker and thread counts within the available partitions")
    gtf = Path(config["gtf"])
    fai = Path(config["fai"])
    with duckdb.connect(str(config["catalog"]), read_only=True, config={"threads": 1}) as catalog:
        info = dict(catalog.execute("SELECT key, value FROM catalog_info").fetchall())
    with gtf.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if (info["assembly"] != "GRCh38" or info["gtf_sha256"] != digest
            or info["release"] != str(config["release"])):
        raise ValueError("Protein evidence requires the configured GRCh38 annotation catalog")
    with fai.open() as index:
        chromosomes = {line.split()[0] for line in index} - {"chrM"}
    references = _indices(_references(gtf, chromosomes))
    flair = _long_reads(long_read_gtf)
    output = root / "web" / "protein"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".protein-", dir=output) as directory:
        work = Path(directory)
        if jobs == 1:
            counts = _partition_worker(PARTITIONS, functional, fai, references, flair, work, threads)
            worker_dirs = [work]
        else:
            global _parallel_sources
            _parallel_sources = references, flair
            worker_dirs = [work / str(i) for i in range(jobs)]
            counts = {}
            try:
                with ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("fork")) as pool:
                    tasks = []
                    for i, worker_dir in enumerate(worker_dirs):
                        worker_dir.mkdir()
                        tasks.append(pool.submit(_parallel_worker, PARTITIONS[i::jobs], functional,
                                                 fai, worker_dir, threads))
                    for task in tasks:
                        counts.update(task.result())
            finally:
                _parallel_sources = ()
        for worker_dir in worker_dirs:
            for path in worker_dir.glob("*.parquet"):
                os.replace(path, output / path.name)
    return counts


def load(connection, web: Path, partition: str, coords) -> list[dict]:
    """Return the optional sequence comparison row for one exact, stranded junction."""
    if not partition.endswith(".parquet") or partition.removesuffix(".parquet") not in PARTITIONS:
        return []
    path = web / "protein" / partition
    if not path.is_file():
        return []
    try:
        return rows(connection, """
            SELECT * FROM read_parquet(?, hive_partitioning=false)
            WHERE chrom = ? AND lo = ? AND hi = ? AND strand = ? LIMIT 1
        """, [str(path), *coords])
    except (duckdb.Error, OSError):
        return []


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--functional", required=True, type=Path)
    parser.add_argument("--long-read-gtf", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--jobs", type=int, default=1, help="Concurrent partition workers on Linux")
    args = parser.parse_args()
    counts = build(configuration(args.config), args.root, args.functional, args.long_read_gtf,
                   threads=args.threads, jobs=args.jobs)
    print(f"{sum(counts.values()):,} candidate junctions", flush=True)


if __name__ == "__main__":
    main()
