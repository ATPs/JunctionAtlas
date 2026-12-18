"""Build coordinate-keyed functional evidence for human splice junctions."""

from __future__ import annotations

import argparse
from collections import defaultdict
import concurrent.futures
import hashlib
from itertools import groupby
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
from urllib.request import urlopen

import duckdb

from ..build import _input_text
from ..locus import rows
from ..query import configuration
from .context import PARTITIONS
from .events import _sql_string


KEY = "chrom, lo, hi, strand"
FLANK = 6
TRACK = "phastCons100way"
PEPTIDE_COLUMNS = """
    sequence VARCHAR, accession VARCHAR, observations UINTEGER,
    samples UINTEGER, protein_accessions VARCHAR[]
"""
FRAME_COLUMNS = """
    gene_id VARCHAR, gene_name VARCHAR, donor_phases UTINYINT[], acceptor_phases UTINYINT[]
"""
SCORE_COLUMNS = """
    chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR,
    donor_conservation FLOAT, acceptor_conservation FLOAT,
    donor_conservation_bases UTINYINT, acceptor_conservation_bases UTINYINT
"""
TRANSCRIPT_ATTRIBUTE = re.compile(r'transcript_id "([^"]+)"')


def _window_score(chrom: str, boundary: int, size: int, fetch):
    start, end = max(0, boundary - FLANK), min(size, boundary + FLANK)
    if end <= start:
        return None, 0
    score = fetch(chrom, start, end)
    return (sum(score) / len(score), len(score)) if score else (None, 0)


def _fetch_ucsc(chrom: str, start: int, end: int):
    parameters = urlencode({"genome": "hg38", "track": TRACK, "chrom": chrom, "start": start, "end": end})
    with urlopen("https://api.genome.ucsc.edu/getData/track?" + parameters, timeout=12) as response:
        data = json.load(response)
    if data.get("genome") != "hg38" or data.get("track") != TRACK:
        raise ValueError("Unexpected UCSC track response")
    return [
        row["value"]
        for row in data[TRACK]
        for _ in range(max(0, min(row["end"], end) - max(row["start"], start)))
    ]


def _write_cds_phases(gtf: Path, output: Path):
    with _input_text(gtf) as source, output.open("w") as target:
        for line in source:
            if "\tCDS\t" not in line:
                continue
            _, _, feature, lo, hi, _, _, phase, attributes = line.split("\t", 8)
            if feature != "CDS" or phase not in {"0", "1", "2"}:
                continue
            transcript = TRANSCRIPT_ATTRIBUTE.search(attributes)
            if transcript:
                target.write(f"{transcript[1]}\t{lo}\t{hi}\t{phase}\n")


def _coding_sites(db, config, work):
    gtf = Path(config["gtf"])
    assembly, release, expected = (
        db.execute("SELECT value FROM ref.catalog_info WHERE key = ?", [key]).fetchone()[0]
        for key in ("assembly", "release", "gtf_sha256")
    )
    if assembly != "GRCh38" or release != str(config["release"]):
        raise ValueError("Functional evidence requires the configured GRCh38 catalog release")
    with gtf.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError("GTF source differs from annotation catalog")
    phases = work / "cds-phases.tsv"
    _write_cds_phases(gtf, phases)
    db.execute("""
        CREATE TEMP TABLE cds_phase AS
        SELECT transcript, lo, hi, min(phase) AS phase
        FROM read_csv(?, delim='\t', header=false, columns={
            transcript: 'VARCHAR', lo: 'UINTEGER', hi: 'UINTEGER', phase: 'UTINYINT'
        })
        GROUP BY transcript, lo, hi HAVING count(DISTINCT phase) = 1
    """, [str(phases)])
    db.execute("""
        CREATE TEMP TABLE cds_intron AS
        WITH neighbors AS (
            SELECT *, lead(lo) OVER tx AS next_lo, lead(hi) OVER tx AS next_hi,
                      lead(phase) OVER tx AS next_phase
            FROM cds_phase
            WINDOW tx AS (PARTITION BY transcript ORDER BY lo, hi)
        )
        SELECT DISTINCT i.chrom, i.lo, i.hi, i.strand, i.gene_id,
               CASE WHEN i.strand = '+' THEN (3 - n.next_phase) % 3
                    ELSE (3 - n.phase) % 3 END::UTINYINT AS phase
        FROM neighbors n
        JOIN ref.introns i
          ON i.transcript_id = n.transcript AND i.lo = n.hi + 1 AND i.hi = n.next_lo - 1
        WHERE CASE WHEN i.strand = '+' THEN ((n.hi - n.lo + 1) + n.next_phase) % 3 = n.phase
                   ELSE ((n.next_hi - n.next_lo + 1) + n.phase) % 3 = n.next_phase END;

        CREATE TEMP TABLE cds_donors AS
        SELECT chrom, strand, gene_id, CASE WHEN strand = '+' THEN lo ELSE hi END AS site,
               list(DISTINCT phase ORDER BY phase) AS phases
        FROM cds_intron GROUP BY ALL;

        CREATE TEMP TABLE cds_acceptors AS
        SELECT chrom, strand, gene_id, CASE WHEN strand = '+' THEN hi ELSE lo END AS site,
               list(DISTINCT phase ORDER BY phase) AS phases
        FROM cds_intron GROUP BY ALL;
    """)


FRAME_SQL = f"""
SELECT {KEY}, CASE WHEN all_equal THEN 'compatible' WHEN any_equal THEN 'mixed'
                   ELSE 'incompatible' END AS frame_status,
       genes AS frame_genes
FROM (
    SELECT j.chrom,j.lo,j.hi,j.strand,
           bool_and(d.phases = a.phases AND len(d.phases) = 1) AS all_equal,
           bool_or(list_has_any(d.phases, a.phases)) AS any_equal,
           list(struct_pack(gene_id := d.gene_id, gene_name := g.symbol,
                            donor_phases := d.phases, acceptor_phases := a.phases)
                ORDER BY d.gene_id) AS genes
    FROM frame_candidates j
    JOIN cds_donors d ON d.chrom = j.chrom AND d.strand = j.strand
                     AND d.site = CASE WHEN j.strand = '+' THEN j.lo ELSE j.hi END
    JOIN cds_acceptors a ON a.chrom = j.chrom AND a.strand = j.strand AND a.gene_id = d.gene_id
                        AND a.site = CASE WHEN j.strand = '+' THEN j.hi ELSE j.lo END
    JOIN ref.genes g ON g.gene_id = d.gene_id
    WHERE NOT j.known
    GROUP BY j.chrom,j.lo,j.hi,j.strand
)
"""


def _read_support(db, numeric: Path, partition: str):
    db.execute("DROP TABLE IF EXISTS numeric_junctions")
    directory = numeric / partition
    db.execute("""
        CREATE TEMP TABLE numeric_junctions AS
        SELECT j.chrom, j.lo, j.hi, j.strand, j.known, coalesce(s.n4, 0) AS n4
        FROM read_parquet(?) j JOIN read_parquet(?) s USING (jid)
        WHERE j.strand IN ('+', '-') AND (j.known OR s.n4 >= 3)
    """, [str(directory / "junctions.parquet"), str(directory / "support.parquet")])


def _sparse_conservation(db, sizes, sample_per_partition, bigwig):
    features = db.execute(f"""
        WITH choice AS (
            SELECT {KEY}, n4, CASE WHEN known THEN 0
                  WHEN peptide_count > 0 THEN 1 WHEN frame_status IS NOT NULL THEN 2
                  ELSE 3 END AS category
            FROM functional_features
        )
        SELECT {KEY} FROM choice
        QUALIFY row_number() OVER (
            PARTITION BY category ORDER BY n4 DESC NULLS LAST, chrom, lo, hi, strand
        ) <= ?
        ORDER BY chrom, lo, hi, strand
    """, [sample_per_partition]).fetchall()
    if not features:
        return []
    windows = sorted({
        (chrom, boundary) for chrom, lo, hi, _ in features
        if chrom in sizes and chrom != "chrM"
        for boundary in (lo - 1, hi)
    })
    if bigwig is not None:
        import math

        def fetch(chrom, start, end):
            return [value for value in bigwig.values(chrom, start, end) if math.isfinite(value)]

        values = [_window_score(chrom, boundary, sizes[chrom], fetch) for chrom, boundary in windows]
    else:
        def score(window):
            chrom, boundary = window
            try:
                return _window_score(chrom, boundary, sizes[chrom], _fetch_ucsc)
            except (OSError, ValueError, KeyError):
                return None, None

        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
            values = list(executor.map(score, windows))
    conservation = dict(zip(windows, values))
    annotations = []
    for chrom, lo, hi, strand in features:
        left = conservation.get((chrom, lo - 1), (None, None))
        right = conservation.get((chrom, hi), (None, None))
        donor, acceptor = (left, right) if strand == "+" else (right, left)
        if donor[1] is not None or acceptor[1] is not None:
            annotations.append((chrom, lo, hi, strand, donor[0], acceptor[0], donor[1], acceptor[1]))
    return annotations


def _local_conservation(db, bigwig, sizes):
    import numpy as np
    import pyarrow as pa

    block_size = 65_536
    boundaries = db.execute("""
        SELECT chrom, lo - 1 AS boundary FROM functional_features
        UNION SELECT chrom, hi AS boundary FROM functional_features
        ORDER BY chrom, boundary
    """).fetchall()
    chromosomes = bigwig.chroms()
    samples = []
    for chrom, chromosome_positions in groupby(boundaries, key=lambda row: row[0]):
        if chrom not in chromosomes or chrom not in sizes or chromosomes[chrom] != sizes[chrom]:
            continue
        position_list = (boundary for _, boundary in chromosome_positions)
        for block, positions in groupby(position_list, key=lambda value: value // block_size):
            boundary_array = np.fromiter(positions, dtype=np.int64)
            start = max(0, block * block_size - FLANK)
            end = min(sizes[chrom], (block + 1) * block_size + FLANK)
            values = bigwig.values(chrom, start, end, numpy=True)
            if len(values) != end - start:
                continue
            valid = np.isfinite(values)
            score_sum = np.empty(len(values) + 1, dtype=np.float64)
            covered_bases = np.empty(len(values) + 1, dtype=np.int64)
            score_sum[0] = covered_bases[0] = 0
            np.cumsum(np.where(valid, values, 0), dtype=np.float64, out=score_sum[1:])
            np.cumsum(valid, dtype=np.int64, out=covered_bases[1:])
            left = np.maximum(0, boundary_array - FLANK - start)
            right = np.minimum(end - start, boundary_array + FLANK - start)
            count = covered_bases[right] - covered_bases[left]
            score = np.divide(score_sum[right] - score_sum[left], count, where=count > 0,
                              out=np.zeros(len(count)))
            chrom_indices = pa.array(np.zeros(len(count), dtype=np.int8))
            samples.append(pa.record_batch({
                "chrom": pa.DictionaryArray.from_arrays(chrom_indices, pa.array([chrom])),
                "boundary": pa.array(boundary_array, type=pa.uint32()),
                "score": pa.array(score, type=pa.float32(), mask=count == 0),
                "count": pa.array(count, type=pa.uint8()),
            }))
    if not samples:
        return
    db.register("scored_ends", pa.Table.from_batches(samples))
    db.execute("""
        INSERT INTO boundary_scores
        SELECT f.chrom, f.lo, f.hi, f.strand,
               CASE WHEN f.strand = '+' THEN d.score ELSE a.score END,
               CASE WHEN f.strand = '+' THEN a.score ELSE d.score END,
               CASE WHEN f.strand = '+' THEN d.count ELSE a.count END,
               CASE WHEN f.strand = '+' THEN a.count ELSE d.count END
        FROM functional_features f
        LEFT JOIN scored_ends d ON f.chrom = d.chrom AND f.lo - 1 = d.boundary
        LEFT JOIN scored_ends a ON f.chrom = a.chrom AND f.hi = a.boundary
        WHERE d.score IS NOT NULL OR a.score IS NOT NULL
    """)
    db.unregister("scored_ends")


def load(connection, web: Path, partition: str, coords) -> list[dict]:
    """Return the optional functional evidence for one exact junction."""
    if not partition.endswith(".parquet") or partition.removesuffix(".parquet") not in PARTITIONS:
        return []
    source = web / "functional" / partition
    if not source.is_file():
        return []
    try:
        return rows(connection, """
            SELECT * FROM read_parquet(?, hive_partitioning=false)
            WHERE chrom = ? AND lo = ? AND hi = ? AND strand = ?
            LIMIT 1
        """, [str(source), *coords])
    except (duckdb.Error, OSError):
        return []


ATLAS_TSV = r"read_csv(?, delim='\t', header=true, quote='', escape='', nullstr='\N', all_varchar=true, strict_mode=false)"


def _normalize_biosequences(table: Path, destination: Path):
    with table.open("rb") as source, destination.open("wb") as output:
        names = next(source).rstrip().split(b"\t")
        identity = names.index(b"biosequence_id")
        accession = names.index(b"biosequence_accession")
        sequence = names.index(b"biosequence_seq")
        for line in source:
            fields = line.split(b"\t", sequence + 2)
            # The local export has an extra null field before the ID in some rows.
            shift = int(not fields[identity].isdigit())
            if fields[identity + shift].isdigit():
                output.write(b"\t".join(
                    fields[index + shift] for index in (identity, accession, sequence)
                ) + b"\n")


def prepare_peptide_mappings(atlas: Path, cache: Path, threads: int = 4):
    """Stage build 607 peptide placements with observed spectra and their mapped protein sequence."""
    cache.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="peptide-mappings-", dir=cache.parent) as temporary:
        stage = Path(temporary)
        with duckdb.connect(config={
            "threads": threads, "memory_limit": "4GB", "temp_directory": str(stage / "spill"),
        }) as db:
            db.execute("SET enable_progress_bar=false")
            db.execute(f"""
                CREATE TEMP TABLE observed AS
                SELECT peptide_id, peptide_instance_id,
                       try_cast(n_observations AS UINTEGER) AS observations,
                       try_cast(n_samples AS UINTEGER) AS samples
                FROM {ATLAS_TSV}
                WHERE atlas_build_id = '607' AND is_exon_spanning = 'Y' AND n_genome_locations = '1'
                  AND try_cast(best_probability AS DOUBLE) >= 0.99
                  AND try_cast(n_samples AS UINTEGER) > 0
                  AND try_cast(n_observations AS UINTEGER) > 0
            """, [str(atlas / "peptide_instance.tsv")])
            print("Observed spanning peptide instances", db.execute("SELECT count(*) FROM observed").fetchone()[0], flush=True)
            db.execute(f"""
                CREATE TEMP TABLE sequences AS
                SELECT i.*, p.peptide_sequence AS sequence, p.peptide_accession AS accession
                FROM {ATLAS_TSV} p JOIN observed i USING (peptide_id)
                WHERE regexp_full_match(p.peptide_sequence, '[ACDEFGHIKLMNPQRSTVWY]{{7,40}}')
            """, [str(atlas / "peptide.tsv")])
            db.execute(f"""
                CREATE TEMP TABLE mappings AS
                SELECT DISTINCT m.peptide_instance_id, m.matched_biosequence_id,
                       CASE WHEN starts_with(m.chromosome, 'chr') THEN m.chromosome
                            ELSE 'chr' || m.chromosome END AS chrom,
                       m.strand,
                       least(try_cast(m.start_in_chromosome AS UINTEGER),
                             try_cast(m.end_in_chromosome AS UINTEGER)) AS start,
                       greatest(try_cast(m.start_in_chromosome AS UINTEGER),
                                try_cast(m.end_in_chromosome AS UINTEGER)) AS stop,
                       try_cast(m.start_in_biosequence AS UINTEGER) AS protein_start,
                       try_cast(m.end_in_biosequence AS UINTEGER) AS protein_stop
                FROM {ATLAS_TSV} m JOIN sequences s USING (peptide_instance_id)
                WHERE m.chromosome IS NOT NULL AND m.strand IN ('+', '-')
                  AND try_cast(m.start_in_chromosome AS UINTEGER) > 0
                  AND try_cast(m.end_in_chromosome AS UINTEGER) > 0
            """, [str(atlas / "peptide_mapping.tsv")])
            print("Mapped peptide records", db.execute("SELECT count(*) FROM mappings").fetchone()[0], flush=True)
            protein_rows = stage / "biosequences.tsv"
            _normalize_biosequences(atlas / "biosequence.tsv", protein_rows)
            db.execute(r"""
                CREATE TEMP TABLE protein AS
                SELECT p.biosequence_id, p.biosequence_accession, p.biosequence_seq
                FROM read_csv(?, delim='\t', header=false, nullstr='\N', quote='', columns={
                    biosequence_id: 'VARCHAR', biosequence_accession: 'VARCHAR', biosequence_seq: 'VARCHAR'
                }) p
                SEMI JOIN (SELECT DISTINCT matched_biosequence_id FROM mappings) AS m
                   ON m.matched_biosequence_id = p.biosequence_id
            """, [str(protein_rows)])
            result = stage / "mappings.parquet"
            count = db.execute("""
                COPY (
                    WITH placements AS (
                        SELECT m.peptide_instance_id, m.matched_biosequence_id, m.chrom,
                               m.strand, m.protein_start, m.protein_stop, count(*) AS blocks,
                               min(m.start) AS start, max(m.stop) AS stop,
                               min(m.stop) + 1 AS lo, max(m.start) - 1 AS hi,
                               sum(m.stop - m.start + 1) AS nucleotide_count
                        FROM mappings m
                        GROUP BY ALL
                    ), localized AS (
                        SELECT s.*, m.chrom, m.strand, m.start, m.stop, m.lo, m.hi,
                               m.blocks, p.biosequence_accession
                        FROM placements m JOIN sequences s USING (peptide_instance_id)
                        JOIN protein p ON p.biosequence_id = m.matched_biosequence_id
                        WHERE m.chrom <> 'chrM' AND m.nucleotide_count = 3 * len(s.sequence)
                          AND m.protein_stop - m.protein_start + 1 = len(s.sequence)
                          AND replace(substr(p.biosequence_seq, m.protein_start, len(s.sequence)), 'I', 'L') =
                                replace(s.sequence, 'I', 'L')
                        QUALIFY count(DISTINCT (m.chrom, m.strand, m.start, m.stop, m.lo, m.hi, m.blocks))
                            OVER (PARTITION BY replace(s.sequence, 'I', 'L')) = 1
                    )
                    SELECT chrom, strand, start, stop, sequence, accession, observations, samples,
                           lo, hi, list(DISTINCT biosequence_accession ORDER BY biosequence_accession)
                               FILTER (WHERE biosequence_accession IS NOT NULL) AS protein_accessions
                    FROM localized
                    WHERE blocks = 2 AND start < lo AND lo <= hi AND hi < stop
                    GROUP BY ALL
                ) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)
            """, [str(result)]).fetchone()[0]
        os.replace(result, cache)
    return count


CODONS = dict(zip(
    (a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
))
COMPLEMENT = str.maketrans("ACGT", "TGCA")


class ReferenceSequence:
    """Read indexed uncompressed reference FASTA intervals in 1-based inclusive coordinates."""

    def __init__(self, fasta: Path, fai: Path):
        self.entries = {}
        with fai.open() as stream:
            for line in stream:
                chrom, size, offset, bases, line_bytes = line.split()[:5]
                self.entries[chrom] = tuple(map(int, (size, offset, bases, line_bytes)))
        self.stream = fasta.open("rb")

    def fetch(self, chrom: str, lo: int, hi: int) -> str:
        size, offset, bases, line_bytes = self.entries[chrom]
        if lo < 1 or hi > size or hi < lo:
            raise ValueError("Reference fetch is outside the assembly")
        start = offset + (lo - 1) // bases * line_bytes + (lo - 1) % bases
        stop = offset + (hi - 1) // bases * line_bytes + (hi - 1) % bases
        self.stream.seek(start)
        return b"".join(self.stream.read(stop - start + 1).splitlines()).decode().upper()

    def close(self):
        self.stream.close()


def matches_peptide(fetch, chrom, start, stop, strand, lo, hi, sequence):
    if not start < lo <= hi < stop:
        return False
    coding = fetch(chrom, start, lo - 1) + fetch(chrom, hi + 1, stop)
    if len(coding) != 3 * len(sequence):
        return False
    if strand == "-":
        coding = coding.translate(COMPLEMENT)[::-1]
    protein = "".join(CODONS.get(coding[i:i + 3], "?") for i in range(0, len(coding), 3))
    return protein.replace("I", "L") == sequence.replace("I", "L")


def _add_peptides(db, sequence, partition, work):
    db.execute("DROP TABLE IF EXISTS peptide_support")
    db.execute(f"""
        CREATE TEMP TABLE peptide_support (
            chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR, {PEPTIDE_COLUMNS}
        )
    """)
    if sequence is None:
        return
    if partition == "other":
        chrom_filter = "chrom NOT IN (" + ", ".join(f"'{chrom}'" for chrom in PARTITIONS[:-1]) + ")"
    else:
        chrom_filter = f"chrom = '{partition}'"
    candidates = db.execute(f"""
        SELECT chrom, strand, start, stop, sequence, accession, observations, samples,
               protein_accessions, lo, hi
        FROM peptide_mappings WHERE {chrom_filter}
        ORDER BY chrom, start, stop, strand, accession
    """).fetchall()
    matches = defaultdict(list)
    for chrom, strand, start, stop, peptide, accession, observations, samples, proteins, lo, hi in candidates:
        if chrom in sequence.entries and matches_peptide(sequence.fetch, chrom, start, stop, strand, lo, hi, peptide):
            matches[peptide.replace("I", "L")].append((chrom, lo, hi, strand, peptide, accession, observations, samples, proteins))
    supported = [
        max(entries, key=lambda row: (row[6], row[7], row[5]))
        for entries in matches.values() if len({row[:4] for row in entries}) == 1
    ]
    if supported:
        temporary = work / "verified-peptides.jsonl"
        fields = (
            "chrom", "lo", "hi", "strand", "sequence", "accession",
            "observations", "samples", "protein_accessions",
        )
        with temporary.open("w") as output:
            for record in supported:
                output.write(json.dumps(dict(zip(fields, record)), separators=(",", ":")) + "\n")
        db.execute("""
            INSERT INTO peptide_support
            FROM read_json(?, format='newline_delimited', columns={
                chrom: 'VARCHAR', lo: 'UINTEGER', hi: 'UINTEGER', strand: 'VARCHAR',
                sequence: 'VARCHAR', accession: 'VARCHAR', observations: 'UINTEGER',
                samples: 'UINTEGER', protein_accessions: 'VARCHAR[]'
            })
        """, [str(temporary)])


def _build_partition(db, root, numeric, partition, sequence, sizes, sample_size, bigwig, output):
    for table in ("flank_models", "frame_candidates", "functional_features", "boundary_scores"):
        db.execute(f"DROP TABLE IF EXISTS {table}")
    _read_support(db, numeric, partition)
    context = root / "web" / "context" / f"{partition}.parquet"
    if context.is_file():
        db.execute(f"""
            CREATE TEMP TABLE flank_models AS
            SELECT {KEY}, long_read_model_count, long_read_model_ids
            FROM read_parquet(?) WHERE long_read_model_count > 0
        """, [str(context)])
    else:
        db.execute("""
            CREATE TEMP TABLE flank_models (
                chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR,
                long_read_model_count UINTEGER, long_read_model_ids VARCHAR[]
            )
        """)
    db.execute(f"""
        CREATE TEMP TABLE frame_candidates AS
        SELECT {KEY}, known FROM numeric_junctions
        UNION
        SELECT m.chrom, m.lo, m.hi, m.strand, i.chrom IS NOT NULL AS known
        FROM flank_models m
        LEFT JOIN (
            SELECT DISTINCT i.chrom, i.lo, i.hi, i.strand
            FROM ref.introns i SEMI JOIN flank_models m USING ({KEY})
        ) i USING ({KEY})
    """)
    _add_peptides(db, sequence, partition, output.parent)
    db.execute(f"""
        CREATE TEMP TABLE functional_features AS
        WITH frames AS ({FRAME_SQL}), peptide_groups AS (
            SELECT {KEY}, count(*)::UINTEGER AS peptide_count,
                   list_slice(list(
                       struct_pack(sequence := sequence, accession := accession,
                                   observations := observations, samples := samples,
                                   protein_accessions := list_slice(protein_accessions, 1, 8))
                       ORDER BY observations DESC, accession
                   ), 1, 8) AS peptides
            FROM peptide_support GROUP BY {KEY}
        ), keys AS (
            SELECT {KEY} FROM frames
            UNION SELECT {KEY} FROM peptide_groups
            UNION SELECT {KEY} FROM flank_models
            UNION SELECT {KEY} FROM numeric_junctions WHERE {sample_size} < 0 OR (known AND {sample_size} > 0)
        ), annotated AS (
            SELECT DISTINCT i.chrom, i.lo, i.hi, i.strand
            FROM ref.introns i SEMI JOIN keys k USING ({KEY})
        )
        SELECT k.*, a.chrom IS NOT NULL AS known, n.n4,
               f.frame_status, f.frame_genes,
               l.long_read_model_count, l.long_read_model_ids,
               coalesce(p.peptide_count, 0)::UINTEGER AS peptide_count,
               coalesce(p.peptides, []) AS peptides
        FROM keys k
        LEFT JOIN annotated a USING ({KEY})
        LEFT JOIN numeric_junctions n USING ({KEY})
        LEFT JOIN frames f USING ({KEY})
        LEFT JOIN flank_models l USING ({KEY})
        LEFT JOIN peptide_groups p USING ({KEY});

        CREATE TEMP TABLE boundary_scores ({SCORE_COLUMNS});
    """)
    if sample_size < 0:
        _local_conservation(db, bigwig, sizes)
    elif sample_size > 0:
        scores = _sparse_conservation(db, sizes, sample_size, bigwig)
        if scores:
            db.executemany("INSERT INTO boundary_scores VALUES (?, ?, ?, ?, ?, ?, ?, ?)", scores)
    return db.execute(f"""
        COPY (
            SELECT f.* EXCLUDE (n4),
                   CASE WHEN c.chrom IS NOT NULL THEN '{TRACK}' END::VARCHAR AS conservation_track,
                   c.donor_conservation, c.acceptor_conservation,
                   c.donor_conservation_bases, c.acceptor_conservation_bases
            FROM functional_features f LEFT JOIN boundary_scores c USING ({KEY})
            WHERE f.frame_status IS NOT NULL OR coalesce(f.long_read_model_count, 0) > 0
               OR f.peptide_count > 0 OR c.chrom IS NOT NULL
            ORDER BY lo, hi, strand, chrom
        ) TO ? (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 4096)
    """, [str(output)]).fetchone()[0]


def build_functional(
    config, root: Path, numeric: Path, *, parquet_mappings: Path | None = None,
    bigwig_path: Path | None = None, conservation_sample: int = 0,
    conservation_partitions=(), threads: int = 4,
):
    from . import require_staging
    require_staging(root)
    if conservation_sample < 0:
        raise ValueError("Conservation sample size must be nonnegative")
    output = root / "web" / "functional"
    output.mkdir(parents=True, exist_ok=True)
    fai = Path(config["fai"])
    with fai.open() as stream:
        sizes = {record[0]: int(record[1]) for row in stream if (record := row.split())}
    sequence = ReferenceSequence(fai.with_suffix(""), fai) if parquet_mappings is not None else None
    bigwig = None
    if bigwig_path is not None:
        import pyBigWig
        bigwig = pyBigWig.open(str(bigwig_path))
        if any(sizes[c] != bigwig.chroms(c) for c in ("chr1", "chr15", "chr21", "chrX")):
            bigwig.close()
            raise ValueError("Conservation bigWig chromosome sizes differ from GRCh38")
    try:
        with TemporaryDirectory(prefix=".functional-", dir=output) as directory:
            work = Path(directory)
            settings = {"threads": threads, "memory_limit": "4GB", "temp_directory": str(work / "spill")}
            with duckdb.connect(config=settings) as db:
                db.execute("SET enable_progress_bar=false")
                db.execute(f"ATTACH {_sql_string(Path(config['catalog']))} AS ref (READ_ONLY)")
                _coding_sites(db, config, work)
                if parquet_mappings is not None:
                    path = _sql_string(parquet_mappings.resolve(strict=True))
                    db.execute(f"CREATE TEMP VIEW peptide_mappings AS FROM read_parquet({path})")
                counts = {}
                for partition in PARTITIONS:
                    sample = 0
                    if not conservation_partitions or partition in conservation_partitions:
                        sample = -1 if bigwig is not None and conservation_sample == 0 else conservation_sample
                    counts[partition] = _build_partition(
                        db, root, numeric, partition, sequence, sizes, sample, bigwig, work / f"{partition}.parquet",
                    )
                    print(partition, counts[partition], flush=True)
            for partition in PARTITIONS:
                filename = f"{partition}.parquet"
                os.replace(work / filename, output / filename)
    finally:
        if sequence is not None:
            sequence.close()
        if bigwig is not None:
            bigwig.close()
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("peptide-mappings")
    prepare.add_argument("--atlas", type=Path, required=True)
    prepare.add_argument("--output", type=Path, required=True)
    build = commands.add_parser("build")
    build.add_argument("--config", type=Path, required=True)
    build.add_argument("--root", type=Path, required=True)
    build.add_argument("--numeric", type=Path, required=True)
    build.add_argument("--peptide-mappings", type=Path)
    build.add_argument("--bigwig", type=Path)
    build.add_argument("--conservation-sample", type=int, default=0)
    build.add_argument("--conservation-partitions", nargs="+", choices=PARTITIONS)
    args = parser.parse_args()
    if args.command == "peptide-mappings":
        print("Verified source peptide placements", prepare_peptide_mappings(args.atlas, args.output, args.threads))
    else:
        build_functional(
            configuration(args.config), args.root, args.numeric, parquet_mappings=args.peptide_mappings,
            bigwig_path=args.bigwig, conservation_sample=args.conservation_sample,
            conservation_partitions=args.conservation_partitions, threads=args.threads,
        )


if __name__ == "__main__":
    main()
