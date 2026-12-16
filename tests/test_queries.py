import csv
from io import StringIO
import os
import unittest
import test_build

from junctionatlas import JunctionAtlas, Query, QueryError
from junctionatlas.query import parse_region, bed_interval
from junctionatlas.ranking import rank


class QueryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fixture = test_build.CatalogBuildTest()
        fixture.setUp()
        cls.addClassCleanup(fixture.doCleanups)
        test_build.build(fixture.config)
        cls.atlas = JunctionAtlas(fixture.config)

    def test_coordinate_contract(self):
        self.assertEqual(
            parse_region("1:21-39 (-)"), dict(chrom="chr1", lo=21, hi=39, strand="-")
        )
        self.assertEqual(bed_interval(21, 39), (20, 39))
        self.assertEqual(bed_interval(21, 21), (20, 21))
        for value in ("chr1:0-1", "chr1:20-10", "chr1:1,1-50", "chr1/../:1-5"):
            with self.assertRaises(QueryError):
                parse_region(value)
        self.assertEqual(self.atlas.region("chr1:25-29")["total"], 0)
        self.assertEqual(self.atlas.region("chr1:25-29", mode="overlap")["total"], 1)

    def test_alias_transcript_and_reference_strand(self):
        for term in ["old1", "ENSG000001", "ENST000001.2"]:
            data = self.atlas.gene(term)
            self.assertEqual(data["location"]["symbol"], "ABC")
            self.assertEqual(data["rows"][0]["reference"], "pair")
        self.assertEqual(
            self.atlas.junction("chr1:21-39:+")["junction"]["reference"], "neither"
        )
        hit = self.atlas.junction("chr1:22-39:-")["junction"]
        self.assertTrue(hit["donor_known"])
        self.assertFalse(hit["acceptor_known"])
        self.assertEqual(hit["tracks"][0]["fraction"], 0)

    def test_denominators_unknown_and_sparse_zero(self):
        self.assertEqual(
            self.atlas.junction("chr1:21-39:-", min_reads=5)["junction"]["tracks"][0][
                "fraction"
            ],
            0,
        )
        data = self.atlas.junction("chr1:21-39:-", cohort="smartseq")
        self.assertEqual(data["cohorts"][0]["excluded"], 1)
        self.assertIsNone(data["junction"]["tracks"][0]["fraction"])
        self.assertEqual(data["junction"]["tracks"][1]["donors"], 1)
        self.assertEqual(self.atlas.gene("ABC", study="absent")["total"], 0)
        self.assertEqual(
            self.atlas.gene("ABC", cohort="ccle", cell_line="K562")["total"], 1
        )
        self.assertEqual(
            self.atlas.gene(
                "ABC", cohort="bulk", study="SRP2", tissue2="Brain - Cortex"
            )["total"],
            1,
        )

    def test_run_scope_and_streamed_export(self):
        q = Query("chr1:21-39:-", mode="exact")
        self.assertEqual(self.atlas.runs(q, group="SRP2")["rows"][0]["run"], "SRR2")
        self.assertFalse(self.atlas.runs(q, group="other")["rows"])
        self.assertEqual(self.atlas.runs(q, track=1)["rows"][0]["run"], "SRR1")
        table = csv.DictReader(StringIO("".join(self.atlas.export(q, "runs", "csv"))))
        r = list(table)
        self.assertEqual(len(r), 1)
        self.assertEqual(r[0]["eligible"], "1")
        self.assertEqual(r[0]["reads"], "4")
        self.assertEqual(r[0]["release"], "test")

    def test_rank_categories_and_ties(self):
        def item(lo, repeated, ref="one site"):
            return dict(
                chrom="chr1",
                lo=lo,
                hi=90,
                strand="+",
                reference=ref,
                tracks=[dict(runs=5, repeated=repeated, samples=5, median=7)],
            )

        ordered, counts = rank(
            [item(5, 2), item(2, 3), item(3, 0), item(1, 2, "pair")],
            Query("ABC", rank="recurring"),
        )
        self.assertEqual([x["lo"] for x in ordered], [2, 5])
        self.assertEqual(counts, dict(prevalent=4, outside=3, recurring=2))
        ordered, _ = rank([item(5, 2), item(2, 2)], Query("ABC", rank="recurring"))
        self.assertEqual([x["lo"] for x in ordered], [2, 5])


@unittest.skipUnless(
    os.environ.get("JA_SNAPSHOT_TEST_CONFIG"), "requires the 20261215 release"
)
class SnapshotTests(unittest.TestCase):
    def test_stmn2_bulk(self):
        a = JunctionAtlas.from_config(os.environ["JA_SNAPSHOT_TEST_CONFIG"])
        self.assertEqual(a.suggest("SCG10")[0]["symbol"], "STMN2")
        for threshold, expected in [
            (1, (3097, 2773, 751, 412)),
            (2, (1299, 1203, 372, 184)),
            (3, (725, 679, 225, 97)),
            (4, (475, 451, 149, 74)),
            (10, (107, 106, 39, 15)),
        ]:
            d = a.junction("chr8:79613938-79615701:+", min_reads=threshold)
            self.assertEqual(d["cohorts"][0]["eligible"], 221989)
            track = d["junction"]["tracks"][0]
            self.assertEqual(
                tuple(track[k] for k in ["runs", "samples", "studies", "repeated"]),
                expected,
            )

    def test_gtex_counts_and_group(self):
        a = JunctionAtlas.from_config(os.environ["JA_SNAPSHOT_TEST_CONFIG"])
        r = a.junction(
            "chr11:5227040-5227200:-", cohort="gtex", compare="", min_reads=1
        )
        track = r["junction"]["tracks"][0]
        self.assertEqual((track["runs"], track["reads"]), (4632, 406208))
        r = a.junction(
            "chr11:5227040-5227200:-", cohort="gtex", compare="", tissue="Whole Blood"
        )
        self.assertEqual(
            (r["junction"]["tracks"][0]["runs"], r["cohorts"][0]["eligible"]),
            (851, 852),
        )
