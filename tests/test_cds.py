import gzip
import hashlib
import tempfile
import unittest
from pathlib import Path

import duckdb

from junctionatlas.cds import build_cds, lookup


class CodingIntervalsTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.catalog = root / "mouse.duckdb"
        self.index = root / "mouse.cds.duckdb"
        self.gtf = root / "annotation.gtf.gz"
        attributes = 'gene_id "ENSMUSG00001.2"; transcript_id "ENSMUST00001.4";'
        other_transcript = attributes.replace("ENSMUST00001.4", "ENSMUST00002.1")
        with gzip.open(self.gtf, "wt", encoding="utf-8") as stream:
            stream.write(
                "##description: Test GENCODE annotation\n"
                f"chr1\ttest\tCDS\t40\t48\t.\t-\t0\t{attributes}\n"
                f"chr1\ttest\tCDS\t17\t21\t.\t-\t0\t{attributes}\n"
                f"chr1\ttest\tCDS\t17\t21\t.\t-\t0\t{attributes}\n"
                f"chr1\ttest\tstop_codon\t14\t16\t.\t-\t0\t{attributes}\n"
                f"chr1\ttest\tCDS\t11\t11\t.\t-\t0\t{other_transcript}\n"
            )
        self.config = {
            "catalog": str(self.catalog),
            "gtf": str(self.gtf),
            "release": "test",
            "threads": 1,
        }
        with duckdb.connect(str(self.catalog)) as db:
            db.execute("CREATE TABLE catalog_info (key VARCHAR, value VARCHAR)")
            db.executemany(
                "INSERT INTO catalog_info VALUES (?, ?)",
                [
                    ("release", "test"),
                    ("assembly", "GRCm38"),
                    ("gtf_sha256", hashlib.sha256(self.gtf.read_bytes()).hexdigest()),
                ],
            )

    def test_cds_uses_exact_versioned_ids_and_inclusive_intervals(self):
        self.assertEqual(build_cds(self.config), self.index)
        with duckdb.connect(str(self.catalog), read_only=True) as catalog:
            self.assertEqual(
                lookup(catalog, self.config, "ENSMUSG00001.2"),
                {"ENSMUST00001.4": [[17, 21], [40, 48]], "ENSMUST00002.1": [[11, 11]]},
            )
            self.assertEqual(
                lookup(catalog, self.config, "ENSMUSG00001.2", "ENSMUST00002.1"),
                {"ENSMUST00002.1": [[11, 11]]},
            )
            self.assertEqual(lookup(catalog, self.config, "ENSMUSG00001.1"), {})
            self.assertEqual(
                lookup(catalog, self.config, "ENSMUSG00001.2", "ENSMUST00003.1"), {}
            )

    def test_absent_legacy_or_stale_sidecar_returns_none(self):
        with duckdb.connect(str(self.catalog), read_only=True) as catalog:
            self.assertIsNone(lookup(catalog, self.config, "ENSMUSG00001.2"))
        build_cds(self.config)
        with duckdb.connect(str(self.index)) as index:
            index.execute(
                "UPDATE cds_info SET value = '0' WHERE key = 'schema_version'"
            )
        with duckdb.connect(str(self.catalog), read_only=True) as catalog:
            self.assertIsNone(lookup(catalog, self.config, "ENSMUSG00001.2"))

        build_cds(self.config)
        with duckdb.connect(str(self.catalog)) as catalog:
            catalog.execute(
                "UPDATE catalog_info SET value = 'changed' WHERE key = 'gtf_sha256'"
            )
            self.assertIsNone(lookup(catalog, self.config, "ENSMUSG00001.2"))

    def test_reference_or_release_mismatch_preserves_published_sidecar(self):
        build_cds(self.config)
        published_hash = hashlib.sha256(self.index.read_bytes()).hexdigest()
        with self.assertRaisesRegex(ValueError, "release differs"):
            build_cds({**self.config, "release": "different"})
        with gzip.open(self.gtf, "at", encoding="utf-8") as stream:
            stream.write("# A changed annotation source\n")
        with self.assertRaisesRegex(ValueError, "SHA-256 differs"):
            build_cds(self.config)
        self.assertEqual(
            hashlib.sha256(self.index.read_bytes()).hexdigest(), published_hash
        )
