import gzip
import hashlib
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from junctionatlas.liftover import (
    REASONS,
    SOURCE_COLUMNS,
    ChainIndex,
    build_liftover,
    lift_boundaries,
)


FORWARD = """chain 500 chr1 1000 + 20 110 chr1 1000 + 40 135 1
30 10 15
50

chain 100 chrM 1000 + 0 1000 chrM 1000 + 0 1000 2
1000
"""
REVERSE = """chain 500 chr1 1000 + 40 135 chr1 1000 + 20 110 1
30 15 10
50

chain 100 chrM 1000 + 0 1000 chrM 1000 + 0 1000 2
1000
"""


def index(text):
    return ChainIndex(gzip.compress(text.encode()))


def mapped(starts, ends, forward=FORWARD, reverse=REVERSE):
    return tuple(
        column.tolist()
        for column in lift_boundaries(
            "chr1",
            np.asarray(starts),
            np.asarray(ends),
            np.ones(len(starts), dtype=bool),
            index(forward),
            index(reverse),
        )
    )


class LiftBoundariesTest(unittest.TestCase):
    def test_intron_can_cross_a_gap_between_valid_splice_windows(self):
        lo, hi, flipped, status = mapped([25, 25, 51, 1], [70, 25, 70, 31])
        self.assertEqual((lo[:2], hi[:2]), ([45, 45], [95, 45]))
        self.assertEqual(flipped, [False] * 4)
        self.assertEqual(
            status, [0, 0, REASONS["unmapped_forward"], REASONS["invalid_input"]]
        )

    def test_inversion_normalizes_target_boundaries_and_flips_orientation(self):
        forward = "chain 500 chr1 1000 + 10 80 chr1 1000 - 900 970 1\n70\n"
        reverse = "chain 500 chr1 1000 + 30 100 chr1 1000 - 920 990 1\n70\n"
        self.assertEqual(
            mapped([21], [41], forward, reverse), ([70], [90], [True], [0])
        )

    def test_ambiguity_cross_chromosome_and_mismatched_reverse(self):
        ambiguous = FORWARD + "\nchain 50 chr1 1000 + 23 24 chr2 1000 + 56 57 3\n1\n"
        self.assertEqual(
            mapped([25], [70], ambiguous)[-1], [REASONS["ambiguous_forward"]]
        )
        self.assertEqual(
            mapped([25], [70], FORWARD.replace("110 chr1", "110 chr2"))[-1],
            [REASONS["cross_chromosome"]],
        )
        nonreciprocal = REVERSE.replace("20 110", "21 111")
        self.assertEqual(
            mapped([25], [70], reverse=nonreciprocal)[-1], [REASONS["nonreciprocal"]]
        )
        reverse_ambiguous = (
            REVERSE + "\nchain 50 chr1 1000 + 43 44 chr2 1000 + 10 11 3\n1\n"
        )
        self.assertEqual(
            mapped([25], [70], reverse=reverse_ambiguous)[-1],
            [REASONS["ambiguous_reverse"]],
        )

    def test_flank_and_intron_base_must_be_adjacent_in_target(self):
        forward = FORWARD.replace("20 110", "20 100").replace("30 10 15", "30 0 15")
        self.assertEqual(
            mapped([51], [70], forward)[-1], [REASONS["incoherent_forward"]]
        )


@unittest.skipUnless(shutil.which("liftOver"), "Requires UCSC liftOver on PATH")
class LiftPublicationTest(unittest.TestCase):
    def test_published_partitions_and_ledger_account_for_every_source_id(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            source, output = directory / "source", directory / "output"
            (source / "junction").mkdir(parents=True)
            schema = pa.schema(
                list(
                    zip(
                        SOURCE_COLUMNS,
                        [
                            pa.uint32(),
                            pa.string(),
                            pa.uint32(),
                            pa.uint32(),
                            pa.uint32(),
                            pa.string(),
                            pa.uint8(),
                            pa.string(),
                            pa.string(),
                            pa.string(),
                            pa.string(),
                            pa.uint32(),
                            pa.uint32(),
                            pa.decimal128(18, 3),
                            pa.decimal128(18, 1),
                            pa.uint8(),
                        ],
                    )
                )
            )

            def write(chrom, rows):
                data = []
                for snaptron_id, chromosome, start, end, strand in rows:
                    data.append(
                        dict(
                            zip(
                                SOURCE_COLUMNS,
                                [
                                    snaptron_id,
                                    chromosome,
                                    start,
                                    end,
                                    end - start + 1,
                                    strand,
                                    1,
                                    "GT",
                                    "AG",
                                    "1",
                                    "0",
                                    3,
                                    35,
                                    12,
                                    13,
                                    4,
                                ],
                            )
                        )
                    )
                pq.write_table(
                    pa.Table.from_pylist(data, schema),
                    source / "junction" / f"junction_{chrom}.parquet",
                )

            write(
                "chr1",
                [
                    (0, "chr1", 25, 70, "+"),
                    (1, "chr1", 25, 70, "+"),
                    (2, "chr1", 25, 70, "-"),
                    (3, "chr1", 26, 70, "!"),
                    (6, "chr1", 25, 70, "?"),
                ],
            )
            write("other", [(4, "chrM", 24, 70, "+"), (5, "ERCC-00001", 24, 70, "+")])
            original = {
                "dataset": "srav1m",
                "status": "PASS",
                "junction_rows": 7,
                "junction_schema": [str(field) for field in schema],
                "available_chromosome_groups": ["chr1", "other"],
            }
            source_manifest = json.dumps(original).encode()
            (source / "_manifest.json").write_bytes(source_manifest)
            paths = [directory / f"{name}.chain.gz" for name in ("forward", "reverse")]
            for path, content in zip(paths, [FORWARD, REVERSE]):
                path.write_bytes(gzip.compress(content.encode()))
            self.assertEqual(
                build_liftover(source, *paths, output, Path(shutil.which("liftOver"))),
                output,
            )
            info = json.loads((output / "_manifest.json").read_text())
            self.assertEqual(info["partitions"]["chrM"]["source_partition"], "other")
            self.assertEqual(
                info["source_manifest_sha256"],
                hashlib.sha256(source_manifest).hexdigest(),
            )
            self.assertEqual(info["audit"]["total"]["mapped"], 3)
            self.assertEqual(info["audit"]["total"]["unstranded"], 1)
            self.assertEqual(info["audit"]["total"]["target_collision"], 2)
            self.assertEqual(info["ucsc_liftover"]["status"], "PASS")

            mapped = pq.read_table(output / "junction_chr1.parquet")
            self.assertEqual(pa.schema(list(mapped.schema)[:16]), schema)
            self.assertEqual(
                mapped.select(
                    [
                        "snaptron_id",
                        "start",
                        "end",
                        "length",
                        "strand",
                        "left_motif",
                        "right_motif",
                        "mm10_start",
                        "mm10_end",
                        "mm10_strand",
                    ]
                ).to_pylist(),
                [
                    {
                        "snaptron_id": 2,
                        "start": 45,
                        "end": 95,
                        "length": 51,
                        "strand": "-",
                        "left_motif": "GT",
                        "right_motif": "AG",
                        "mm10_start": 25,
                        "mm10_end": 70,
                        "mm10_strand": "-",
                    },
                    {
                        "snaptron_id": 6,
                        "start": 45,
                        "end": 95,
                        "length": 51,
                        "strand": ".",
                        "left_motif": "GT",
                        "right_motif": "AG",
                        "mm10_start": 25,
                        "mm10_end": 70,
                        "mm10_strand": "?",
                    },
                ],
            )
            rejected = pq.read_table(output / "rejected.parquet").to_pylist()
            self.assertEqual(
                {
                    row["snaptron_id"]: (
                        row["source_partition"],
                        row["source_row"],
                        row["reason_code"],
                    )
                    for row in rejected
                },
                {
                    0: ("chr1", 0, REASONS["target_collision"]),
                    1: ("chr1", 1, REASONS["target_collision"]),
                    3: ("chr1", 3, REASONS["invalid_input"]),
                    5: ("other", 1, REASONS["unsupported_contig"]),
                },
            )
            self.assertEqual(
                pq.read_table(output / "junction_chrM.parquet")[
                    "snaptron_id"
                ].to_pylist(),
                [4],
            )
