import csv
from io import StringIO
import os
import unittest
import test_build

from junctionatlas import JunctionAtlas, Query, QueryError
from junctionatlas.discovery import search_options
from junctionatlas.query import NoMatch, bed_interval, normalize_coordinates, parse_region
from junctionatlas.ranking import rank
from junctionatlas.snaptron import query as compilation


class Parameters(dict):
    def getlist(self, name):
        return self.get(name, [])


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

    def test_pasted_coordinates(self):
        for value in (
            "chr8:100-200:+", "8:100-200 (+)", "chr8 100 200 +", "chr8\t100\t200\t+",
            "chr8_100_200_+", "chr8:100:200:+", "chr8:100..200(+)", "chr8:200-100 (+)",
        ):
            self.assertEqual(normalize_coordinates(value), "chr8:100-200:+", value)
        self.assertEqual(normalize_coordinates("MT 1,000 2,000"), "chrM:1000-2000")
        self.assertEqual(normalize_coordinates("chr8:100-200:−"), "chr8:100-200:-")
        for value in ("STMN2", "NM_007029", "HLA-A 1 2", "chr1:1,1-50", "TDP-43", "ENSG000001.2"):
            self.assertIsNone(normalize_coordinates(value), value)

    def test_resolve_finds_junctions_before_intervals(self):
        self.assertEqual(self.atlas.resolve("1 21 39 -"), dict(q="chr1:21-39:-", mode="exact"))
        self.assertEqual(self.atlas.resolve("chr1:21-39")["mode"], "exact")
        self.assertEqual(self.atlas.resolve("chr1:21-39:."), dict(q="chr1:21-39:.", mode="contained"))
        self.assertEqual(self.atlas.resolve("chr1:1-45")["mode"], "contained")
        self.assertEqual(self.atlas.resolve("ABC"), dict(q="ABC", mode="auto"))
        self.assertEqual(self.atlas.region("chr1 25 29", mode="overlap")["total"], 1)

    def test_resolve_unstranded_junction(self):
        import duckdb
        import test_build
        from junctionatlas import source

        fixture = test_build.CatalogBuildTest()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        test_build.build(fixture.config)
        atlas = JunctionAtlas(fixture.config)
        with atlas._connection() as (c, _):
            jpath = source.files(c, fixture.config, "srav3h", "chr1")["junction"]
        duckdb.execute(
            f"""CREATE TABLE j AS SELECT * FROM read_parquet('{jpath}');
                INSERT INTO j VALUES (999::UINTEGER, 'chr1', 11::UINTEGER, 19::UINTEGER, 9::UINTEGER, '?', 0::UTINYINT, 'NN', 'NN', '0', '0', 1::UINTEGER, 1::UINTEGER, 1::DECIMAL(18,3), 1::DECIMAL(18,1), 1::UTINYINT);
                COPY j TO '{jpath}' (FORMAT PARQUET);"""
        )
        # Update expected file size in junction_files so source.files validation passes.
        size = os.path.getsize(jpath)
        with duckdb.connect(fixture.config["catalog"]) as c:
            c.execute(
                "UPDATE junction_files SET bytes=? WHERE dataset='srav3h' AND chrom='chr1' AND read_group='junction'",
                [size],
            )
        self.assertEqual(atlas.resolve("chr1:11-19:."), dict(q="chr1:11-19:.", mode="exact"))
        self.assertEqual(atlas.resolve("chr1:11-19"), dict(q="chr1:11-19", mode="exact"))
        self.assertEqual(atlas.resolve("chr1:11-19:+"), dict(q="chr1:11-19:+", mode="contained"))

    def test_names_with_slips(self):
        self.assertEqual(self.atlas.gene("old-1")["location"]["symbol"], "ABC")
        self.assertEqual(self.atlas.suggest("oldd1")[0]["symbol"], "ABC")
        with self.assertRaises(NoMatch) as caught:
            self.atlas.gene("acb")
        self.assertEqual(caught.exception.choices[0]["symbol"], "ABC")
        with self.assertRaisesRegex(NoMatch, "ENSG000001.*without the version"):
            self.atlas.gene("ENSG000001.99")
        with self.assertRaisesRegex(NoMatch, "RefSeq"):
            self.atlas.gene("NM_007029.4")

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

    def test_isoform_and_junction_use_the_same_stranded_intron(self):
        model = self.atlas.transcripts("old1")
        self.assertEqual(model["transcripts"][0]["exons"], [[10, 20], [40, 50]])
        plus = self.atlas.junction("chr1:21-39:+")
        minus = self.atlas.junction("chr1:21-39:-")
        self.assertEqual(plus["matching_transcripts"], [])
        self.assertEqual(
            minus["matching_transcripts"][0]["transcript_id"], "ENST000001.2"
        )

    def test_metadata_search_with_optional_project_descriptions(self):
        entries = self.atlas.filter_catalog(Query("ABC"), "study")
        self.assertEqual(search_options(entries, "RNA study", {})["total"], 1)
        self.assertEqual(search_options(entries, "immune", {})["total"], 0)
        metadata = {
            "SRP2": [
                {
                    "accession": "PRJNA123",
                    "description": "Immune profiling",
                    "geo": "GSE456",
                }
            ]
        }
        for term in ("GSE456", "PRJNA123", "immune RNA"):
            result = search_options(entries, term, metadata)
            self.assertEqual(result["items"][0]["label"], "SRP2")
        self.assertEqual(search_options(entries, "immune", {})["total"], 0)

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

    def test_default_comparison_for_gtex_primary_uses_bulk(self):
        data = self.atlas.gene("ABC", cohort="gtex")
        self.assertEqual([c["cohort"] for c in data["cohorts"]], ["gtex", "bulk"])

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
        self.assertEqual(
            counts, dict(prevalent=4, outside=3, recurring=2, uncatalogued=3)
        )
        ordered, _ = rank([item(5, 2), item(2, 2)], Query("ABC", rank="recurring"))
        self.assertEqual([x["lo"] for x in ordered], [2, 5])

    def test_candidates_include_singletons_but_require_stranded_missing_pairs(self):
        rows = [
            dict(
                lo=i,
                hi=90,
                strand="+",
                reference=reference,
                donor_known=donor,
                acceptor_known=acceptor,
                tracks=[dict(runs=1, median=4, repeated=0, samples=1)],
            )
            for i, (reference, donor, acceptor) in enumerate(
                [
                    ("pair", True, True),
                    ("recombined", True, True),
                    ("one site", False, True),
                    ("one site", True, False),
                    ("neither", False, False),
                    ("unknown", None, None),
                ],
                1,
            )
        ]
        selected, counts = rank(
            rows, Query("ABC", rank="uncatalogued", site_class="acceptor")
        )
        self.assertEqual(
            counts["classes"], dict(pairing=1, donor=1, acceptor=1, both=1)
        )
        self.assertEqual(counts["outside"], 0)
        self.assertEqual(counts["uncatalogued"], 4)
        self.assertEqual([r["lo"] for r in selected], [4])
        self.assertFalse(rank(rows, Query("ABC", rank="uncatalogued", min_runs=2))[0])

    def test_snaptron_filters_fields_and_identifiers(self):
        params = Parameters(
            regions="chr1:21-39",
            exact="1",
            fields="snaptron_id,coverage_sum",
            rfilter=["coverage_avg>:4", "annotated:1"],
            sfilter=["study:SRP2"],
            sids="1",
        )

        def query(**changes):
            return compilation(
                self.atlas, "srav3h", "snaptron", Parameters(params, **changes), 9
            )

        self.assertEqual(query()["rows"], [{"snaptron_id": 9, "coverage_sum": 4}])
        self.assertFalse(query(sids="2")["rows"])
        self.assertFalse(query(rfilter=["coverage_avg>4"])["rows"])
        self.assertFalse(query(strand="+")["rows"])
        sample = compilation(
            self.atlas, "srav3h", "samples", Parameters(fields="run,study"), 1
        )
        self.assertEqual(sample["rows"], [{"run": "SRR2", "study": "SRP2"}])
        for invalid in (
            dict(fields="run"),
            dict(fields="start,start"),
            dict(contains="1"),
            dict(rfilter=["bad:2"]),
            dict(sids="1;x"),
            dict(limit="10001"),
        ):
            with self.assertRaises(QueryError):
                query(**invalid)
        with self.assertRaises(QueryError):
            compilation(self.atlas, "srav1m", "snaptron", Parameters(), 9)


@unittest.skipUnless(
    os.environ.get("JA_SNAPSHOT_TEST_CONFIG"), "requires the 20261215 release"
)
class SnapshotTests(unittest.TestCase):
    def test_mouse_projection_and_source_support(self):
        config = os.environ["JA_SNAPSHOT_TEST_CONFIG"]
        projected = JunctionAtlas.from_config(config, species="mouse")
        native = JunctionAtlas.from_config(config, assembly="mm10")
        self.assertEqual(projected.assembly, "GRCm39")
        self.assertEqual(native.assembly, "GRCm38")
        with self.assertRaises(QueryError):
            JunctionAtlas.from_config(config, species="human", assembly="mm39")
        with self.assertRaises(QueryError):
            projected.gene("Stmn2", cohort="gtex")
        self.assertEqual(len(native.transcripts("Stmn2")["transcripts"]), 4)
        self.assertEqual(
            len(projected.transcripts("ENSMUSG00000027500")["transcripts"]), 11
        )
        status = projected.mapping(82957947)
        self.assertEqual(status["status"], "mapped")
        for engine, build, lo, hi in (
            (native, "mm10", 8545746, 8554791),
            (projected, "mm39", 8610806, 8619851),
        ):
            self.assertEqual(
                status[build], dict(chromosome="chr3", start=lo, end=hi, strand="+")
            )
            primary = engine.junction(f"chr3:{lo}-{hi}:+", compare="")["junction"][
                "tracks"
            ][0]
            self.assertEqual((primary["id"], primary["runs"]), (82957947, 87453))
        failure = projected.mapping(2694437)
        self.assertEqual(failure["reason"], "incoherent_reverse")
        self.assertIsNone(failure["mm39"])
        self.assertIsNone(projected.mapping(4294967295))
        result = compilation(
            native, "srav1m", "snaptron", Parameters(strand="."), 2694437
        )
        self.assertEqual(result["rows"][0]["strand"], "?")

    def test_novel_export_matches_selected_mouse_class(self):
        mouse = JunctionAtlas.from_config(
            os.environ["JA_SNAPSHOT_TEST_CONFIG"], assembly="mm39"
        )
        q = Query("Stmn2", rank="uncatalogued", site_class="donor", compare="")
        rows = list(csv.DictReader(StringIO("".join(mouse.export(q))), delimiter="\t"))
        self.assertTrue(rows)
        for row in rows:
            self.assertEqual(row["site_class"], "donor")
            self.assertEqual(
                (row["donor_known"], row["acceptor_known"]), ("False", "True")
            )
            self.assertTrue(row["mm10_start"])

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
