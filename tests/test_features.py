"""Splice-site usage, sorting, novel filters, top study and the sample index."""

import csv
from importlib.util import find_spec
import json
from io import StringIO
import os
from pathlib import Path
import unittest
from unittest.mock import patch

import duckdb

import fixture_catalog as fx
from junctionatlas import JunctionAtlas, Query, QueryError, source
from junctionatlas.ranking import rank, sort_rows
from junctionatlas.samples import attached, build_samples, parse_attributes, render_attributes

EXACT = dict(mode="exact", compare="gtex")


class Fixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = fx.make_catalog(cls.addClassCleanup)
        cls.atlas = JunctionAtlas(cls.config)

    def key(self, name):
        _, start, end, strand, *_ = fx.SRA_JUNCTIONS[name]
        return f"chr1:{start}-{end}:{'.' if strand == '?' else strand}"


class UsageTests(Fixture):
    """Hand-computed totals. J is chr1:100-200:- in ALPHA (chr1:50-400, minus strand).

    Left set (start=100, minus): J, left250, left450. Right set (end=200, minus): r60, J.
    Gene set (inside 50-400, minus): r60, J, left250, g300. Plus-strand twins never count.
    """

    def test_minus_strand_swaps_donor_and_acceptor_and_applies_coverage_floor(self):
        data = self.atlas.junction("chr1:100-200:-")
        bulk, gtex = data["usage"]
        self.assertEqual(bulk["gene"], dict(gene_id="ENSG000001.1", symbol="ALPHA"))
        self.assertEqual(bulk["min_coverage"], 10)
        self.assertNotIn("note", bulk)
        # Donor is the right site on the minus strand. Covered: run 1 (22) and run 4 (20).
        self.assertEqual(bulk["donor"]["covered"], 2)
        self.assertAlmostEqual(bulk["donor"]["median"], (20 / 22 + 10 / 20) / 2)
        self.assertAlmostEqual(bulk["donor"]["pooled"], 30 / 42)
        # Acceptor is the left site (J, left250, left450). Covered: runs 1 (26), 2 (15),
        # 3 (30, no reads of J) and 4 (10).
        self.assertEqual(bulk["acceptor"]["covered"], 4)
        self.assertAlmostEqual(bulk["acceptor"]["median"], (4 / 15 + 20 / 26) / 2)
        self.assertAlmostEqual(bulk["acceptor"]["pooled"], 34 / 81)
        self.assertEqual(bulk["gene_share"]["covered"], 3)
        self.assertAlmostEqual(bulk["gene_share"]["median"], 0.5)
        self.assertAlmostEqual(bulk["gene_share"]["pooled"], 30 / 90)
        # GTEx: right set r60+J, left set J, gene r60+g300+J.
        self.assertEqual(gtex["donor"]["covered"], 2)
        self.assertAlmostEqual(gtex["donor"]["median"], (20 / 28 + 0) / 2)
        self.assertAlmostEqual(gtex["donor"]["pooled"], 20 / 43)
        self.assertEqual(
            (gtex["acceptor"]["covered"], gtex["acceptor"]["median"]), (1, 1.0)
        )
        self.assertAlmostEqual(gtex["gene_share"]["pooled"], 20 / 49)

    def test_plus_strand_uses_the_left_site_as_donor(self):
        bulk, gtex = self.atlas.junction("chr1:100-200:+")["usage"]
        self.assertEqual(bulk["gene"]["symbol"], "BETA")
        # Run 4: J+ 99 reads, plus300 shares the left site with 5 more.
        self.assertAlmostEqual(bulk["donor"]["median"], 99 / 104)
        self.assertAlmostEqual(bulk["acceptor"]["median"], 1.0)
        self.assertAlmostEqual(bulk["gene_share"]["pooled"], 99 / 104)
        self.assertEqual(bulk["donor"]["covered"], 1)
        # The junction is absent from GTEx. No run is covered there.
        self.assertEqual(gtex["donor"], dict(median=None, pooled=None, covered=0))

    def test_groups_and_runs_carry_per_run_ratios(self):
        data = self.atlas.junction("chr1:100-200:-")
        studies = {g["label"]: g for g in data["studies"]}
        self.assertAlmostEqual(studies["SRPA"]["donor_psi"], 20 / 22)
        self.assertAlmostEqual(studies["SRPA"]["acceptor_psi"], (20 / 26 + 4 / 15) / 2)
        self.assertAlmostEqual(studies["SRPA"]["gene_share"], 20 / 30)
        # Run 3 contributes to SRPB's medians although it has no read of J.
        self.assertAlmostEqual(studies["SRPB"]["donor_psi"], 0.5)
        self.assertAlmostEqual(studies["SRPB"]["acceptor_psi"], (0 + 1) / 2)
        self.assertAlmostEqual(studies["SRPB"]["gene_share"], (0 + 0.5) / 2)
        tissues = {g["label"]: g for g in data["groups"][1]}
        self.assertAlmostEqual(tissues["Brain - Cortex"]["donor_psi"], 20 / 28)
        self.assertEqual(tissues["Liver"]["donor_psi"], 0)
        self.assertIsNone(tissues["Liver"]["acceptor_psi"])

        rows = self.atlas.runs(Query("chr1:100-200:-", **EXACT))["rows"]
        by_run = {r["run"]: r for r in rows}
        self.assertEqual(list(by_run), ["SRR1", "SRR4", "SRR2"])
        self.assertEqual(
            [
                by_run["SRR1"][k]
                for k in ("donor_total", "acceptor_total", "gene_total")
            ],
            [22, 26, 30],
        )
        self.assertAlmostEqual(by_run["SRR1"]["donor_psi"], 20 / 22)
        # Run 2 has 5 and 9 reads at the donor and in the gene: below the floor of ten.
        low = by_run["SRR2"]
        self.assertEqual(
            [low[k] for k in ("donor_total", "acceptor_total", "gene_total")],
            [5, 15, 9],
        )
        self.assertEqual(
            [low[k] for k in ("donor_psi", "acceptor_psi", "gene_share")],
            [None, 4 / 15, None],
        )

    def test_unknown_strand_has_no_usage(self):
        data = self.atlas.junction("chr1:130-170:.")
        self.assertEqual(data["usage"], [None, None])
        self.assertNotIn("donor_psi", data["groups"][0][0])
        row = self.atlas.runs(Query("chr1:130-170:.", **EXACT))["rows"][0]
        self.assertIsNone(row["donor_psi"])
        self.assertIsNone(row["gene_total"])

    def test_gene_choice_and_gene_too_large(self):
        # No reference transcript: the tightest same-strand gene containing the junction.
        data = self.atlas.junction("chr1:100-250:-")
        self.assertEqual(data["matching_transcripts"], [])
        self.assertEqual(data["usage"][0]["gene"]["symbol"], "GAMMA")
        outside = self.atlas.junction("chr1:600-700:+")["usage"][0]
        self.assertIsNone(outside["gene"])
        self.assertIsNone(outside["gene_share"]["median"])
        self.assertIn("gene", outside["note"])
        with patch.object(source, "GENE_MAX_JUNCTIONS", 2):
            large = self.atlas.junction("chr1:100-200:-")
        usage = large["usage"][0]
        self.assertEqual(usage["gene"]["symbol"], "ALPHA")
        self.assertEqual(usage["gene_share"], dict(median=None, pooled=None, covered=0))
        self.assertIn("gene too large", usage["note"])
        self.assertEqual(usage["donor"]["covered"], 2)
        self.assertIsNone(large["studies"][0]["gene_share"])
        with patch.object(source, "GENE_MAX_OBSERVATIONS", 1):
            self.assertIn(
                "gene too large",
                self.atlas.junction("chr1:100-200:-")["usage"][0]["note"],
            )

    def test_run_sort_is_validated_and_nulls_trail(self):
        q = Query("chr1:100-200:-", **EXACT)

        def order(sort):
            return [r["run"] for r in self.atlas.runs(q, sort=sort)["rows"]]

        self.assertEqual(order(""), ["SRR1", "SRR4", "SRR2"])
        self.assertEqual(order("reads"), ["SRR2", "SRR4", "SRR1"])
        self.assertEqual(order("-donor_psi"), ["SRR1", "SRR4", "SRR2"])
        self.assertEqual(order("donor_psi"), ["SRR4", "SRR1", "SRR2"])
        self.assertEqual(order("run"), ["SRR1", "SRR2", "SRR4"])
        self.assertEqual(order("-study"), ["SRR4", "SRR1", "SRR2"])
        for bad in ("-", "--reads", "reads;DROP", "length", "Reads", "reads "):
            with self.subTest(bad), self.assertRaises(QueryError):
                self.atlas.runs(q, sort=bad)

    def test_usage_columns_in_run_export(self):
        q = Query("chr1:100-200:-", **EXACT)
        table = list(
            csv.DictReader(
                StringIO("".join(self.atlas.export(q, "runs", "tsv"))), delimiter="\t"
            )
        )
        self.assertEqual(len(table), 3)
        self.assertEqual(table[0]["run"], "SRR1")
        self.assertAlmostEqual(float(table[0]["donor_psi"]), 20 / 22)
        self.assertEqual(table[2]["donor_psi"], "")
        self.assertEqual(table[0]["title"], "")
        self.assertIn("attributes", table[0])
        ordered = list(
            csv.DictReader(
                StringIO("".join(self.atlas.export(q, "runs", "tsv", sort="run"))),
                delimiter="\t",
            )
        )
        self.assertEqual([r["run"] for r in ordered], ["SRR1", "SRR2", "SRR4"])

    def test_run_export_works_regardless_of_rank_or_primary_runs(self):
        # Exporting runs for a reference junction while rank=uncatalogued and min_runs>primary must succeed.
        q = Query(
            "chr1:100-200:-",
            mode="exact",
            cohort="bulk",
            compare="gtex",
            rank="uncatalogued",
            min_reads=1,
            min_runs=100,
        )
        rows = list(self.atlas.export(q, kind="runs", fmt="tsv", track=1))
        self.assertGreaterEqual(len(rows), 2)
        self.assertIn("chr1:100-200:-", rows[1])

    def test_project_samples_lists_and_filters_runs_for_study_and_tissue(self):
        study_res = self.atlas.project_samples("bulk", "study", "SRPA", page=1, size=10)
        self.assertEqual(study_res["total"], 2)
        self.assertEqual({r["run"] for r in study_res["rows"]}, {"SRR1", "SRR2"})
        filtered = self.atlas.project_samples("bulk", "study", "SRPA", text="SRR2")
        self.assertEqual(filtered["total"], 1)
        self.assertEqual(filtered["rows"][0]["run"], "SRR2")
        gtex_res = self.atlas.project_samples("gtex", "tissue", "Brain - Cortex")
        self.assertEqual(gtex_res["total"], 2)
        ccle_res = self.atlas.project_samples("ccle", "cell_line", "K562_BLOOD")
        self.assertEqual(ccle_res["total"], 1)
        with self.assertRaises(QueryError):
            self.atlas.project_samples("bulk", "tissue", "Brain - Cortex")
        with self.assertRaises(QueryError):
            self.atlas.project_samples("bulk", "study", "")


class SortTests(Fixture):
    REGION = dict(mode="contained", rank="all", compare="gtex", size=50)

    def keys(self, data):
        return [r["key"] for r in data["rows"]]

    def test_sort_orders_full_list_before_paging_without_touching_selection(self):
        plain = self.atlas.search(Query("chr1:1-1000", **self.REGION))
        longest = self.atlas.search(Query("chr1:1-1000", sort="-length", **self.REGION))
        lengths = [r["hi"] - r["lo"] + 1 for r in longest["rows"]]
        self.assertEqual(lengths, sorted(lengths, reverse=True))
        # Equal lengths fall back to (lo, hi, strand): plus300 before out500, Jplus before J.
        self.assertEqual(
            self.keys(longest),
            [
                self.key(n)
                for n in (
                    "left450",
                    "plus300",
                    "out500",
                    "g300",
                    "left250",
                    "r60",
                    "Jplus",
                    "J",
                    "unknown",
                )
            ],
        )
        ascending = self.atlas.search(
            Query("chr1:1-1000", sort="length", **self.REGION)
        )
        self.assertEqual(
            self.keys(ascending),
            [
                self.key(n)
                for n in (
                    "unknown",
                    "Jplus",
                    "J",
                    "r60",
                    "left250",
                    "g300",
                    "plus300",
                    "out500",
                    "left450",
                )
            ],
        )
        for other in (longest, ascending):
            self.assertEqual(other["counts"], plain["counts"])
            self.assertEqual(other["total"], plain["total"])
            self.assertEqual(
                [r["key"] for r in other["shown"]], [r["key"] for r in plain["shown"]]
            )
        paged = self.atlas.search(
            Query(
                "chr1:1-1000", sort="-length", **{**self.REGION, "size": 2, "page": 2}
            )
        )
        self.assertEqual(self.keys(paged), self.keys(longest)[2:4])

    def test_empty_sort_keeps_the_ranking(self):
        plain = self.atlas.search(Query("chr1:1-1000", **self.REGION))
        self.assertEqual(
            self.keys(plain),
            self.keys(self.atlas.search(Query("chr1:1-1000", sort="", **self.REGION))),
        )

    def test_every_sort_name_runs_and_bad_names_are_rejected(self):
        for name in (
            "position length reference site_class runs runs2 reads median samples "
            "studies donors repeated"
        ).split():
            for prefix in ("", "-"):
                data = self.atlas.search(
                    Query("chr1:1-1000", sort=prefix + name, **self.REGION)
                )
                self.assertEqual(data["total"], 9)
        for bad in ("-", "--length", "position;", "Length", "runs3", "-1", " runs"):
            with self.subTest(bad), self.assertRaises(QueryError):
                Query("chr1:1-1000", sort=bad)

    def test_missing_values_trail_in_both_directions_with_coordinate_ties(self):
        def row(lo, median):
            return dict(
                lo=lo, hi=lo + 5, strand="+", tracks=[dict(median=median, runs=1)]
            )

        rows = [row(5, None), row(4, 2), row(3, 1), row(2, None), row(1, 2)]
        for spec, expected in (
            ("median", [3, 1, 4, 2, 5]),
            ("-median", [1, 4, 3, 2, 5]),
        ):
            self.assertEqual([r["lo"] for r in sort_rows(rows, spec)], expected)
        self.assertEqual([r["lo"] for r in sort_rows(rows, "")], [5, 4, 3, 2, 1])
        # The comparison track is optional.
        self.assertEqual([r["lo"] for r in sort_rows(rows, "-runs2")], [1, 2, 3, 4, 5])


class NovelFilterTests(Fixture):
    BASE = dict(
        mode="contained", rank="uncatalogued", compare="gtex", size=50, min_runs=1
    )

    def search(self, **changes):
        return self.atlas.search(Query("chr1:1-1000", **{**self.BASE, **changes}))

    def keyset(self, data):
        return {r["key"] for r in data["rows"]}

    def named(self, *names):
        return {self.key(n) for n in names}

    def test_unfiltered_candidates_and_row_fields(self):
        data = self.search()
        self.assertEqual(data["counts"]["uncatalogued"], 6)
        self.assertEqual(data["counts"]["novel_filtered"], 6)
        self.assertEqual(
            self.keyset(data),
            self.named("r60", "left250", "plus300", "left450", "g300", "out500"),
        )
        row = next(r for r in data["rows"] if r["key"] == self.key("left250"))
        self.assertEqual(
            (row["left_motif"], row["right_motif"], row["snaptron_annotated"]),
            ("CT", "GC", 0),
        )
        # The fixture stores lower case for r60 and Snaptron's mixed spellings are folded.
        row = next(r for r in data["rows"] if r["key"] == self.key("r60"))
        self.assertEqual((row["left_motif"], row["right_motif"]), ("CT", "AC"))

    def test_each_filter(self):
        cases = [
            (dict(motif="canonical"), ("r60", "plus300", "g300", "out500")),
            (dict(motif="noncanonical"), ("left250", "left450")),
            (dict(snaptron="annotated"), ("r60", "out500")),
            (dict(snaptron="unannotated"), ("left250", "plus300", "left450", "g300")),
            (dict(compare_detected="yes"), ("r60", "g300")),
            (dict(compare_detected="no"), ("left250", "plus300", "left450", "out500")),
            (dict(min_studies=2), ("r60", "left250", "out500")),
            (dict(min_length=200), ("plus300", "left450", "out500")),
            (dict(max_length=150), ("r60",)),
            (dict(min_length=150, max_length=200), ("left250", "g300")),
            (dict(motif="canonical", snaptron="unannotated"), ("plus300", "g300")),
        ]
        for changes, names in cases:
            with self.subTest(**changes):
                data = self.search(**changes)
                self.assertEqual(self.keyset(data), self.named(*names))
                self.assertEqual(data["total"], len(names))
                self.assertEqual(data["counts"]["novel_filtered"], len(names))
                # The unfiltered candidate count stays available.
                self.assertEqual(data["counts"]["uncatalogued"], 6)
                classes = {r["key"]: r["site_class"] for r in data["rows"]}
                self.assertEqual(
                    data["counts"]["classes"],
                    {c: list(classes.values()).count(c) for c in set(classes.values())},
                )

    def test_site_class_applies_after_novel_filtered_and_comparison_is_optional(self):
        unfiltered = self.search()
        by_class = {r["key"]: r["site_class"] for r in unfiltered["rows"]}
        wanted = by_class[self.key("left250")]
        data = self.search(motif="noncanonical", site_class=wanted)
        self.assertEqual(data["counts"]["novel_filtered"], 2)
        self.assertEqual(
            self.keyset(data),
            {k for k in self.named("left250", "left450") if by_class[k] == wanted},
        )
        # Without a comparison cohort the detected filter is ignored.
        alone = self.search(compare="", compare_detected="yes")
        self.assertEqual(alone["counts"]["novel_filtered"], 6)

    def test_filters_do_nothing_for_other_ranks(self):
        data = self.atlas.search(
            Query(
                "chr1:1-1000", mode="contained", rank="all", motif="canonical", size=50
            )
        )
        self.assertEqual(data["total"], 9)
        self.assertNotIn("novel_filtered", data["counts"])

    def test_parameter_validation(self):
        for bad in (
            dict(motif="gt-ag"),
            dict(snaptron="yes"),
            dict(compare_detected="maybe"),
            dict(min_studies=0),
            dict(min_length=0),
            dict(max_length=0),
            dict(min_length=10, max_length=5),
            dict(min_studies="2"),
        ):
            with self.subTest(**bad), self.assertRaises(QueryError):
                Query("ABC", **bad)
        parsed = Query.from_params(
            dict(
                q="ABC",
                motif="canonical",
                snaptron="annotated",
                compare_detected="no",
                min_studies="3",
                min_length="20",
                max_length="500",
                sort="-runs",
            )
        )
        self.assertEqual(
            (parsed.min_studies, parsed.min_length, parsed.max_length, parsed.sort),
            (3, 20, 500, "-runs"),
        )
        blank = Query.from_params(
            dict(q="ABC", motif="", snaptron=" ", min_studies="", max_length="")
        )
        self.assertEqual(
            (blank.motif, blank.snaptron, blank.min_studies, blank.max_length),
            ("any", "any", 1, 4294967295),
        )
        with self.assertRaises(QueryError):
            Query.from_params(dict(q="ABC", min_length="x"))

    def test_canonical_orientation_is_genomic(self):
        def item(strand, left, right):
            return dict(
                chrom="chr1",
                lo=1,
                hi=300,
                strand=strand,
                reference="neither",
                donor_known=False,
                acceptor_known=False,
                left_motif=left,
                right_motif=right,
                snaptron_annotated=0,
                tracks=[dict(runs=2, median=4, repeated=0, samples=2, studies=1)],
            )

        rows = [
            item("+", "GT", "AG"),
            item("+", "ct", "ac"),
            item("-", "CT", "AC"),
            item("-", "gt", "ag"),
            item("+", None, None),
        ]
        ordered, counts = rank(
            rows, Query("ABC", rank="uncatalogued", motif="canonical")
        )
        self.assertEqual(counts["novel_filtered"], 2)
        self.assertEqual(
            {(r["strand"], r["left_motif"]) for r in ordered},
            {("+", "GT"), ("-", "CT")},
        )
        ordered, counts = rank(
            rows, Query("ABC", rank="uncatalogued", motif="noncanonical")
        )
        self.assertEqual(counts["novel_filtered"], 3)


class TopStudyTests(Fixture):
    def top(self, **changes):
        query = Query("chr1:1-1000", mode="contained", rank="all", size=50, **changes)
        return {r["key"]: r["top_study"] for r in self.atlas.search(query)["rows"]}

    def test_most_runs_then_fraction_then_label(self):
        top = self.top(compare="gtex")
        self.assertEqual(
            top[self.key("left250")],
            dict(label="SRPA", title="Study A", runs=2, eligible=2),
        )
        # SRPB and SRPC each have one run. SRPC has one eligible run, SRPB two.
        self.assertEqual(
            top[self.key("r60")],
            dict(label="SRPC", title="Study C", runs=1, eligible=1),
        )
        # Equal runs and fraction: the label decides.
        self.assertEqual(
            top[self.key("out500")],
            dict(label="SRPB", title="Study B", runs=1, eligible=2),
        )

    def test_tissue_primary_has_no_title_and_rows_without_runs_are_null(self):
        top = self.top(cohort="gtex", compare="bulk")
        self.assertEqual(
            top[self.key("r60")], dict(label="Liver", title=None, runs=1, eligible=1)
        )
        self.assertEqual(top[self.key("J")]["label"], "Brain - Cortex")
        self.assertIsNone(top[self.key("left250")])

    def test_only_the_current_page_gets_a_top_study(self):
        data = self.atlas.search(
            Query("chr1:1-1000", mode="contained", rank="all", size=2, page=1)
        )
        self.assertTrue(all("top_study" in r for r in data["rows"]))
        self.assertEqual(len(data["rows"]), 2)


class SampleIndexTests(Fixture):
    def test_overlapping_catalog_connections_keep_their_sample_attachments(self):
        index = build_samples(self.config)
        self.addCleanup(index.unlink, missing_ok=True)
        with (
            self.atlas._connection() as (first, _),
            attached(first, self.config) as first_alias,
        ):
            with (
                self.atlas._connection() as (second, _),
                attached(second, self.config) as second_alias,
            ):
                self.assertNotEqual(first_alias, second_alias)
                self.assertEqual(
                    second.execute(f"SELECT count(*) FROM {second_alias}.sample_info").fetchone(),
                    (12,),
                )
            self.assertEqual(
                first.execute(f"SELECT count(*) FROM {first_alias}.sample_info").fetchone(),
                (12,),
            )

    def test_runs_work_without_the_index_and_fields_are_null(self):
        data = self.atlas.runs(Query("chr1:100-200:-", mode="exact", compare=""))
        self.assertIs(data["sample_index"], False)
        for row in data["rows"]:
            self.assertEqual(
                [
                    row[k]
                    for k in ("title", "attributes", "sex", "age", "cell_line_info")
                ],
                [None] * 5,
            )
        self.assertEqual(
            [
                r["run"]
                for r in self.atlas.runs(
                    Query("chr1:100-200:-", mode="exact", compare=""), sort="title"
                )["rows"]
            ],
            ["SRR1", "SRR4", "SRR2"],
        )

    def test_build_lookup_sort_and_stale_index(self):
        index = build_samples(self.config)
        self.addCleanup(lambda: index.unlink(missing_ok=True))
        self.assertEqual(index.name, "catalog.samples.duckdb")
        with duckdb.connect(str(index), read_only=True) as db:
            counts = dict(
                db.execute(
                    "SELECT dataset, count(*) FROM sample_info GROUP BY 1"
                ).fetchall()
            )
            self.assertEqual(counts, {"srav3h": 8, "ccle": 1, "gtexv2": 3})
            sra = {
                r[0]: r[1:]
                for r in db.execute(
                    "SELECT rail_id, title, attributes, sex, age FROM sample_info WHERE dataset='srav3h'"
                ).fetchall()
            }
            gtex = {
                r[0]: r[1:]
                for r in db.execute(
                    "SELECT rail_id, title, attributes, sex, age FROM sample_info WHERE dataset='gtexv2'"
                ).fetchall()
            }
            lines = db.execute("SELECT * FROM cell_lines").fetchall()
        self.assertEqual(
            sra[1],
            (
                "Liver biopsy 1",
                "sex: female; age: 45; tissue: liver; description: Protocol text",
                "female",
                "45",
            ),
        )
        self.assertEqual(sra[2], ("S2", "Gender: male", "male", None))
        self.assertEqual(
            sra[3], ("Experiment three", "biomaterial_provider: ATCC", None, None)
        )
        self.assertEqual(
            sra[4], ("K562 cells", "cell_line: K562; sex: female", "female", None)
        )
        self.assertEqual(sra[6][1], None)
        self.assertEqual(sra[7][3], "12")
        self.assertEqual(
            gtex[1],
            (
                "Brain - Cortex",
                "Hardy scale: Ventilator case; RIN: 6.8; Center: B1",
                "male",
                "60-69",
            ),
        )
        self.assertEqual(
            gtex[2], ("Brain - Cortex", "Hardy scale: Slow death", "female", "30-39")
        )
        self.assertEqual(gtex[3], ("Liver", "RIN: 7.1; Center: C1, A1", None, None))
        self.assertEqual(
            lines,
            [
                (
                    "K562_BLOOD",
                    "leukemia (chronic myeloid leukemia)",
                    "haematopoietic and lymphoid tissue",
                    "metastasis",
                    "female",
                    "53",
                    "Caucasian",
                    "ATCC:CCL-243",
                )
            ],
        )

        q = Query("chr1:100-200:-", mode="exact", compare="")
        data = self.atlas.runs(q)
        self.assertIs(data["sample_index"], True)
        by_run = {r["run"]: r for r in data["rows"]}
        self.assertEqual(by_run["SRR1"]["title"], "Liver biopsy 1")
        self.assertEqual(by_run["SRR1"]["sex"], "female")
        self.assertEqual(by_run["SRR4"]["cell_line"], "K562_BLOOD")
        self.assertEqual(
            by_run["SRR4"]["cell_line_info"],
            dict(
                disease="leukemia (chronic myeloid leukemia)",
                site="haematopoietic and lymphoid tissue",
                stage="metastasis",
                sex="female",
                age="53",
                ethnicity="Caucasian",
                provider="ATCC:CCL-243",
            ),
        )
        self.assertIsNone(by_run["SRR1"]["cell_line_info"])
        self.assertEqual(
            [r["run"] for r in self.atlas.runs(q, sort="title")["rows"]],
            ["SRR4", "SRR1", "SRR2"],
        )
        self.assertEqual(
            [r["run"] for r in self.atlas.runs(q, sort="-title")["rows"]],
            ["SRR2", "SRR1", "SRR4"],
        )
        gtex_rows = self.atlas.runs(
            Query("chr1:100-200:-", mode="exact", cohort="gtex", compare="")
        )["rows"]
        self.assertEqual(
            {(r["run"], r["title"], r["sex"], r["age"]) for r in gtex_rows},
            {("G1", "Brain - Cortex", "male", "60-69")},
        )
        ccle = self.atlas.runs(
            Query("chr1:100-200:-", mode="exact", cohort="ccle", compare="")
        )
        self.assertEqual(
            [r["cell_line_info"]["site"] for r in ccle["rows"]],
            ["haematopoietic and lymphoid tissue"],
        )
        exported = list(
            csv.DictReader(
                StringIO("".join(self.atlas.export(q, "runs", "tsv"))), delimiter="\t"
            )
        )
        self.assertEqual(exported[0]["title"], "Liver biopsy 1")

        # A sidecar built for different source data is ignored rather than trusted.
        with duckdb.connect(str(index)) as db:
            db.execute("UPDATE index_info SET value='0' WHERE key='sha256:srav3h'")
        stale = self.atlas.runs(q)
        self.assertIs(stale["sample_index"], False)
        self.assertIsNone(stale["rows"][0]["title"])

    def test_changed_source_fails_without_replacing_the_published_index(self):
        config = fx.make_catalog(self.addCleanup)
        index = build_samples(config)
        before = index.read_bytes()
        tsv = Path(config["raw"]) / "srav3h" / "samples.tsv"
        tsv.write_text(tsv.read_text().replace("Liver biopsy 1", "Changed"))
        with self.assertRaisesRegex(ValueError, "differs from the catalog"):
            build_samples(config)
        self.assertEqual(index.read_bytes(), before)
        self.assertEqual(
            [p.name for p in index.parent.iterdir() if p.name.startswith(".")], []
        )
        # A catalog from another release never accepts the index.
        with self.assertRaisesRegex(ValueError, "release"):
            build_samples({**config, "release": "other"})

    def test_attribute_parsing_drops_bookkeeping_and_placeholders(self):
        pairs = parse_attributes(
            "Alias;;x|INSDC center name;;lab|ENA checklist;;ERC1|Broker name;;AE"
            "|BioSampleModel;;Human|SRA accession;;ERS1|disease;;NA|stage;;N/A"
            "|treatment;;Missing: not collected|dose;;not applicable|note;;unknown"
            "|strain;;C57BL/6|bad segment|age;;  8   weeks "
        )
        self.assertEqual(render_attributes(pairs), "strain: C57BL/6; age: 8 weeks")
        long = "|".join(f"key{i};;{'v' * 50}" for i in range(40))
        self.assertLessEqual(len(render_attributes(parse_attributes(long))), 600)


@unittest.skipUnless(find_spec("django"), "requires JunctionAtlas[web]")
class ViewTests(Fixture):
    """The endpoints pass the new parameters through and keep the two sorts apart."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        import tempfile
        from pathlib import Path

        import django
        from django.conf import settings

        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.toml = Path(directory.name) / "ja.toml"
        cls.toml.write_text(
            "\n".join(f"{k} = {json.dumps(v)}" for k, v in cls.config.items()) + "\n"
        )
        if not settings.configured:
            settings.configure(DEBUG=False)
            django.setup()
        from django.test import override_settings

        override = override_settings(JUNCTIONATLAS_CONFIG=str(cls.toml))
        override.enable()
        cls.addClassCleanup(override.disable)

    def get(self, name, **params):
        from django.test import RequestFactory
        from junctionatlas.web import views

        request = RequestFactory().get("/", params)
        return getattr(views, name)(request)

    def test_search_and_detail_parameters(self):
        response = self.get(
            "search",
            q="chr1:1-1000",
            mode="contained",
            rank="uncatalogued",
            min_runs="1",
            size="50",
            motif="canonical",
            min_length="150",
            max_length="250",
            sort="-length",
            compare_detected="no",
        )
        data = json.loads(response.content)
        self.assertEqual(response.status_code, 200)
        self.assertEqual(data["counts"]["novel_filtered"], 2)
        self.assertEqual([r["hi"] - r["lo"] + 1 for r in data["rows"]], [201, 201])
        self.assertEqual(data["query"]["sort"], "-length")
        for bad in (dict(sort="runs3"), dict(motif="x"), dict(min_studies="a")):
            self.assertEqual(
                self.get(
                    "search", q="chr1:1-1000", mode="contained", **bad
                ).status_code,
                400,
            )
        detail = json.loads(
            self.get("detail", q="chr1:100-200:-", mode="exact").content
        )
        self.assertEqual(detail["usage"][0]["gene"]["symbol"], "ALPHA")

    def test_runs_sort_is_not_the_search_sort(self):
        params = dict(q="chr1:100-200:-", mode="exact", compare="gtex", track="0")
        order = lambda name, **extra: [  # noqa: E731
            r["run"]
            for r in json.loads(self.get(name, **params, **extra).content)["rows"]
        ]
        self.assertEqual(order("runs", sort="-donor_psi"), ["SRR1", "SRR4", "SRR2"])
        self.assertEqual(order("runs"), ["SRR1", "SRR4", "SRR2"])
        self.assertEqual(self.get("runs", **params, sort="length").status_code, 400)
        body = b"".join(
            self.get("export", **params, kind="runs", sort="run").streaming_content
        )
        table = list(csv.DictReader(StringIO(body.decode()), delimiter="\t"))
        self.assertEqual([r["run"] for r in table], ["SRR1", "SRR2", "SRR4"])
        body = b"".join(
            self.get(
                "export", q="chr1:1-1000", mode="contained", rank="all", sort="-length"
            ).streaming_content
        )
        table = list(csv.DictReader(StringIO(body.decode()), delimiter="\t"))
        lengths = [
            int(r["key"].split(":")[1].split("-")[1])
            - int(r["key"].split(":")[1].split("-")[0])
            for r in table
            if r["track"] == "0"
        ]
        self.assertEqual(lengths, sorted(lengths, reverse=True))

    def test_search_profiles_and_project_sample_union_parameters(self):
        params = dict(q="chr1:100-200:-", mode="exact", compare="", study="SRPA")
        response = self.get("search", **params, profile="auto")
        self.assertEqual(response.status_code, 200)
        profile = json.loads(response.content)["profiles"][0]
        self.assertEqual((profile["field"], profile["total"]), ("run", 2))
        self.assertEqual(self.get("search", **params, profile="bad").status_code, 400)
        response = self.get("project_samples", values="SRPA|SRPB", rail_ids="2,4")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(
            {(r["rail_id"], r["study"]) for r in json.loads(response.content)["rows"]},
            {(2, "SRPA"), (4, "SRPB")},
        )


@unittest.skipUnless(
    os.environ.get("JA_SNAPSHOT_TEST_CONFIG"), "requires the 20261215 release"
)
class SnapshotFeatureTests(unittest.TestCase):
    def test_tp53_usage_and_run_metadata(self):
        atlas = JunctionAtlas.from_config(os.environ["JA_SNAPSHOT_TEST_CONFIG"])
        data = atlas.junction("chr17:7673609-7673700:-", compare="gtex")
        for entry in data["usage"]:
            self.assertEqual(entry["gene"]["symbol"], "TP53")
            for name in ("donor", "acceptor", "gene_share"):
                self.assertGreater(entry[name]["covered"], 1000)
                self.assertTrue(0 <= entry[name]["median"] <= 1)
                self.assertTrue(0 <= entry[name]["pooled"] <= 1)
        # A canonical splice site is used almost exclusively. The gene share is lower.
        self.assertGreater(data["usage"][0]["donor"]["median"], 0.9)
        self.assertLess(
            data["usage"][0]["gene_share"]["median"],
            data["usage"][0]["donor"]["median"],
        )
        q = Query("chr17:7673609-7673700:-", mode="exact", compare="")
        rows = atlas.runs(q, sort="-donor_psi")
        ratios = [r["donor_psi"] for r in rows["rows"]]
        self.assertEqual(ratios, sorted(ratios, reverse=True))
        if rows["sample_index"]:
            self.assertTrue(any(r["title"] for r in rows["rows"]))

    def test_novel_filters_and_top_study_on_stmn2(self):
        atlas = JunctionAtlas.from_config(os.environ["JA_SNAPSHOT_TEST_CONFIG"])
        base = atlas.search(Query("STMN2", rank="uncatalogued", size=200))
        canonical = atlas.search(
            Query("STMN2", rank="uncatalogued", size=200, motif="canonical")
        )
        other = atlas.search(
            Query("STMN2", rank="uncatalogued", size=200, motif="noncanonical")
        )
        self.assertEqual(
            canonical["counts"]["novel_filtered"] + other["counts"]["novel_filtered"],
            base["counts"]["uncatalogued"],
        )
        self.assertEqual(
            base["counts"]["novel_filtered"], base["counts"]["uncatalogued"]
        )
        first = atlas.search(Query("STMN2"))["rows"][0]
        self.assertGreater(first["top_study"]["runs"], 0)
        self.assertLessEqual(first["top_study"]["runs"], first["top_study"]["eligible"])


class CommandLineTests(unittest.TestCase):
    def test_index_samples_command_and_new_query_options(self):
        from contextlib import redirect_stderr, redirect_stdout
        from junctionatlas import cli

        out = StringIO()
        with (
            patch(
                "junctionatlas.samples.build_samples", return_value="x.samples.duckdb"
            ) as build,
            patch("junctionatlas.cli.configuration", return_value={"release": "t"}),
            redirect_stdout(out),
            redirect_stderr(StringIO()),
        ):
            self.assertEqual(cli.main(["--config", "c.toml", "index-samples"]), 0)
        build.assert_called_once_with({"release": "t"})
        with (
            patch("junctionatlas.cli.JunctionAtlas.from_config") as load,
            redirect_stdout(StringIO()),
        ):
            load.return_value.search.return_value = {}
            cli.main(
                [
                    "--config",
                    "c.toml",
                    "gene",
                    "ABC",
                    "--rank",
                    "uncatalogued",
                    "--sort=-runs",
                    "--motif",
                    "canonical",
                    "--snaptron",
                    "unannotated",
                    "--compare-detected",
                    "yes",
                    "--min-studies",
                    "2",
                    "--min-length",
                    "20",
                    "--max-length",
                    "900",
                ]
            )
        self.assertEqual(
            load.return_value.search.call_args.args[0],
            Query(
                "ABC",
                rank="uncatalogued",
                sort="-runs",
                motif="canonical",
                snaptron="unannotated",
                compare_detected="yes",
                min_studies=2,
                min_length=20,
                max_length=900,
            ),
        )


if __name__ == "__main__":
    unittest.main()
