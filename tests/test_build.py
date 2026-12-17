import json
import tempfile
import unittest
from pathlib import Path

import duckdb

from junctionatlas.build import build


class CatalogBuildTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.raw = self.root / "raw"
        self.catalog = self.root / "processed" / "test" / "catalog.duckdb"
        gtf = self.root / "reference.gtf"
        gtf.write_text(
            'chr1\tGTF\tgene\t10\t50\t.\t-\t.\tgene_id "ENSG000001.3"; gene_name "ABC";\n'
            'chr1\tGTF\texon\t40\t50\t.\t-\t.\tgene_id "ENSG000001.3"; transcript_id "ENST000001.2";\n'
            'chr1\tGTF\texon\t10\t20\t.\t-\t.\tgene_id "ENSG000001.3"; transcript_id "ENST000001.2";\n',
            encoding="utf-8",
        )
        hgnc = self.root / "hgnc.tsv"
        hgnc.write_text(
            "symbol\tstatus\tensembl_gene_id\talias_symbol\tprev_symbol\n"
            'ABC\tApproved\tENSG000001\t"old1|old2"\tFORMER\n',
            encoding="utf-8",
        )
        self.config = {
            "raw": str(self.raw),
            "gtf": str(gtf),
            "hgnc": str(hgnc),
            "catalog": str(self.catalog),
            "release": "test",
            "threads": 2,
        }
        self.create_compilation(
            "gtexv2",
            "rail_id\trun_acc\tSAMPID\tSUBJID\tSMTSD\tjunction_count\n"
            "1\tSRR1\tGTEX-sample\tGTEX-donor\tBrain - Cortex\t5\n",
        )
        self.create_compilation(
            "srav3h",
            "rail_id\texternal_id\tsample_acc\tstudy\tseq_type\tstudy_title\tjunction_count\n"
            '1\tSRR2\tSRS2\tSRP2\tbulk\tAn RNA "study"\t5\n'
            "2\tSRR3\t\tSRP3\tSmart-seq\t\t0\n",
        )
        self.create_compilation(
            "ccle",
            "rail_id\trun_acc\tsample_acc\tstudy_acc\tsample_name\tstudy_title\tjunction_count\n"
            "1\tSRR2\tSRS2\tSRP2\tK562\tCell line survey\t5\n",
        )

    def create_compilation(self, dataset, tsv, observed=1):
        base = self.raw / dataset
        (base / "junction").mkdir(parents=True, exist_ok=True)
        (base / "junction_reads").mkdir(exist_ok=True)
        (base / "samples.tsv").write_text(tsv, encoding="utf-8")
        junction = base / "junction" / "junction_chr1.parquet"
        with duckdb.connect(config={"threads": 2}) as connection:
            connection.execute(
                """
                COPY (
                    SELECT 9::UINTEGER as snaptron_id, 'chr1' as chromosome,
                           21::UINTEGER as start, 39::UINTEGER as "end", 19::UINTEGER as length,
                           '-' as strand, 1::UTINYINT as annotated, 'GT' as left_motif,
                           'AG' as right_motif, '0' as left_annotated, '0' as right_annotated,
                           1::UINTEGER as samples_count, 4::UINTEGER as coverage_sum,
                           4::DECIMAL(18,3) as coverage_avg, 4::DECIMAL(18,1) as coverage_median,
                           1::UTINYINT as source_dataset_id
                ) TO ? (FORMAT PARQUET)
            """,
                [str(junction)],
            )
            for group in ("1", "2", "3"):
                partition = (
                    base / "junction_reads" / f"junction_reads_chr1_{group}.parquet"
                )
                connection.execute(
                    """
                    COPY (
                        SELECT 9::UINTEGER as snaptron_id, 1::UINTEGER as rail_id,
                               1::UTINYINT as reads WHERE FALSE
                    ) TO ? (FORMAT PARQUET)
                """,
                    [str(partition)],
                )
            partition = base / "junction_reads" / "junction_reads_chr1_gt3.parquet"
            connection.execute(
                f"""
                COPY (
                    SELECT 9::UINTEGER as snaptron_id, {observed:d}::UINTEGER as rail_id,
                           4::UINTEGER as reads
                ) TO ? (FORMAT PARQUET)
            """,
                [str(partition)],
            )
        manifest = {
            "dataset": dataset,
            "status": "PASS",
            "chromosome_groups": ["chr1"],
            "available_chromosome_groups": ["chr1"],
            "read_groups": ["1", "2", "3", ">3"],
            "junction_rows": 1,
            "sample_rows": 1,
            "junction_files": 1,
            "junction_reads_files": 4,
            "junction_bytes": junction.stat().st_size,
            "junction_reads_bytes": sum(
                path.stat().st_size for path in partition.parent.glob("*.parquet")
            ),
            "group_rows": {"1": 0, "2": 0, "3": 0, "gt3": 1},
        }
        (base / "_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    def test_catalog_reference_metadata_and_eligibility_fields(self):
        self.assertEqual(build(self.config), self.catalog)
        with duckdb.connect(str(self.catalog), read_only=True) as db:
            self.assertEqual(
                db.sql("SELECT * FROM introns").fetchall(),
                [("chr1", 21, 39, "-", "ENSG000001.3", "ENST000001.2")],
            )
            self.assertEqual(
                db.sql("SELECT alias FROM aliases ORDER BY alias").fetchall(),
                [("ABC",), ("FORMER",), ("OLD1",), ("OLD2",)],
            )
            self.assertEqual(
                db.sql(
                    "SELECT run, sample_id, donor, study, tissue, strategy FROM samples "
                    "WHERE dataset = 'gtexv2'"
                ).fetchall(),
                [
                    (
                        "SRR1",
                        "GTEX-sample",
                        "GTEX-donor",
                        "GTEx",
                        "Brain - Cortex",
                        "bulk",
                    )
                ],
            )
            self.assertEqual(
                db.sql(
                    "SELECT run, sample_id, cell_line, strategy, junction_count FROM samples "
                    "WHERE dataset = 'srav3h' ORDER BY rail_id"
                ).fetchall(),
                [
                    ("SRR2", "SRS2", "K562", "bulk", 5),
                    ("SRR3", None, None, "smartseq", 0),
                ],
            )
            self.assertEqual(
                db.sql(
                    "SELECT title FROM studies WHERE dataset = 'srav3h' "
                    "AND study = 'SRP2'"
                ).fetchall(),
                [('An RNA "study"',)],
            )
            self.assertEqual(
                db.execute("SELECT count(*) FROM junction_files").fetchone(), (15,)
            )

    def test_unmapped_read_preserves_existing_catalog(self):
        build(self.config)
        previous = self.catalog.read_bytes()
        path = self.raw / "srav3h" / "samples.tsv"
        self.create_compilation("srav3h", path.read_text(), observed=90)
        with self.assertRaisesRegex(ValueError, "rail ID 90 has no sample mapping"):
            build(self.config)
        self.assertEqual(self.catalog.read_bytes(), previous)

    def test_missing_partition_fails_before_publication(self):
        (
            self.raw / "srav3h" / "junction_reads" / "junction_reads_chr1_2.parquet"
        ).unlink()
        with self.assertRaisesRegex(ValueError, "1 missing"):
            build(self.config)
        self.assertFalse(self.catalog.exists())


if __name__ == "__main__":
    unittest.main()
