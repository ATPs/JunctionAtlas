"""Manual cohort selection and cancer-type groups use the release's indexed runs."""

import csv
from dataclasses import replace
from io import StringIO
import unittest
from unittest.mock import patch

import fixture_catalog as fx
from junctionatlas import JunctionAtlas, Query, QueryError, Unavailable
from junctionatlas.query import parse_rail_ids
from junctionatlas.samples import build_samples


class RunGroupTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sra = fx.SRA_TSV + "0\tSRR0\tSRS0\tSRPA\tbulk\tStudy A\t1\tZero\tS0\tExp0\t\n"
        ccle = (
            fx.CCLE_TSV + "2\tSRR2\tSRS2\tSRPA\tKNOWN\tCell line survey\t7\tKnown\tExp2"
            "\tdisease;;leukemia (chronic_myeloid_leukemia)|tissue;;haematopoietic_and_lymphoid_tissue\n"
            + "3\tSRR3\tSRS3\tSRPB\tUNCLASSIFIED\tCell line survey\t8\tOther\tExp3\t\n"
        )
        with patch.multiple(fx, SRA_TSV=sra, CCLE_TSV=ccle):
            cls.config = fx.make_catalog(cls.addClassCleanup)
        cls.atlas = JunctionAtlas(cls.config)

    @staticmethod
    def exact(**kwargs):
        return Query("chr1:100-200:-", mode="exact", **{"compare": "", **kwargs})

    def test_run_ids_are_bounded_unique_and_unsigned(self):
        self.assertEqual(parse_rail_ids("0,4294967295"), [0, 4294967295])
        self.assertEqual(len(parse_rail_ids(",".join(map(str, range(150))))), 150)
        for bad in (
            "0,00",
            "-1",
            "+1",
            "٢",
            "1,",
            "4294967296",
            ",".join(map(str, range(151))),
        ):
            with self.subTest(bad=bad), self.assertRaises(QueryError):
                self.exact(rail_ids=bad)
        with self.assertRaisesRegex(QueryError, "comparison cohort"):
            self.exact(rail_ids2="1")

    def test_explicit_cohorts_intersect_scope_and_reject_stale_ids(self):
        q = self.exact(
            compare="bulk", study="SRPA", study2="SRPA", rail_ids="0,1", rail_ids2="2"
        )
        data = self.atlas.detail(q)
        self.assertEqual([c["eligible"] for c in data["cohorts"]], [2, 1])
        self.assertEqual([t["runs"] for t in data["junction"]["tracks"]], [1, 1])
        self.assertEqual([t["fraction"] for t in data["junction"]["tracks"]], [0.5, 1])
        self.assertEqual(data["cohorts"][0]["filters"]["rail_ids"], [0, 1])
        self.assertEqual(
            [r["rail_id"] for r in self.atlas.runs(q, track=1)["rows"]], [2]
        )
        for stale in ("2,4", "2,5", "2,40000"):
            with (
                self.subTest(stale=stale),
                self.assertRaisesRegex(QueryError, "unavailable"),
            ):
                self.atlas.search(replace(q, rail_ids2=stale))
        with self.assertRaisesRegex(QueryError, "overlap"):
            self.atlas.search(replace(q, rail_ids2="1"))
        with self.assertRaisesRegex(QueryError, "overlap"):
            self.atlas.isoform("fsm chr1:50-99,201-400 (-)", replace(q, rail_ids2="1"))
        different_dataset = replace(
            q, compare="gtex", study2="", tissue2="Brain - Cortex", rail_ids2="1"
        )
        self.assertEqual(
            [c["group_field"] for c in self.atlas.search(different_dataset)["cohorts"]],
            ["study", "tissue"],
        )

    def test_project_samples_validates_scope_before_search_and_paginates(self):
        by_run = self.atlas.project_samples(
            "bulk", "study", "SRPA", sort="-run", rail_ids="0,1,2"
        )
        self.assertEqual([r["rail_id"] for r in by_run["rows"]], [2, 1, 0])
        beyond = self.atlas.project_samples(
            "bulk", "study", "SRPA", page=4, size=1, rail_ids="0,1,2"
        )
        self.assertEqual((beyond["total"], beyond["rows"]), (3, []))
        by_text = self.atlas.project_samples(
            "bulk", "study", "SRPA", text="srpa SRS0", rail_ids="0,1"
        )
        self.assertEqual([r["rail_id"] for r in by_text["rows"]], [0])
        with self.assertRaisesRegex(QueryError, "unavailable"):
            self.atlas.project_samples(
                "bulk", "study", "SRPA", rail_ids="0,4", text="missing"
            )
        with self.assertRaisesRegex(QueryError, "Invalid sort"):
            self.atlas.project_samples("bulk", "study", "SRPA", sort="reads")

    def test_project_samples_restores_runs_from_the_selected_study_union(self):
        settings = dict(values="SRPA|SRPB", rail_ids="0,4", size=1, sort="run")
        first = self.atlas.project_samples("bulk", "study", **settings)
        second = self.atlas.project_samples("bulk", "study", page=2, **settings)
        self.assertEqual(first["values"], ["SRPA", "SRPB"])
        self.assertEqual(first["total"], 2)
        self.assertEqual(second["total"], 2)
        self.assertEqual(
            [
                (r["rail_id"], r["study"])
                for page in (first, second)
                for r in page["rows"]
            ],
            [(0, "SRPA"), (4, "SRPB")],
        )
        self.assertEqual(
            self.atlas.project_samples("bulk", "study", "SRPA|SRPB")["total"], 0
        )
        for bad_values in ("SRPA|", "x" * 513):
            with self.subTest(values=bad_values), self.assertRaises(QueryError):
                self.atlas.project_samples(
                    "bulk", "study", **(settings | {"values": bad_values})
                )
        with self.assertRaises(QueryError):
            self.atlas.project_samples("bulk", "study", values="SRPA|SRPB")
        with self.assertRaises(QueryError):
            self.atlas.project_samples("bulk", "study", "SRPA", **settings)
        with self.assertRaisesRegex(QueryError, "unavailable"):
            self.atlas.project_samples(
                "bulk", "study", **(settings | {"rail_ids": "0,5,6"})
            )

    def test_profiles_keep_denominators_below_threshold_and_without_hits(self):
        query = self.exact(compare="gtex", min_reads=5)
        self.assertNotIn("profiles", self.atlas.search(query))
        study, tissue = self.atlas.search(query, profile="auto")["profiles"]
        self.assertEqual((study["field"], study["total"]), ("study", 4))
        self.assertEqual(study["rows"][0]["title"], "Study A")
        self.assertNotIn("sample_titles", tissue["rows"][0])
        self.assertEqual(
            [(r["label"], r["eligible"], r["hits"], r["reads"]) for r in study["rows"]],
            [
                ("SRPA", 3, [1], [20]),
                ("SRPB", 2, [1], [10]),
                ("SRPD", 2, [0], [0]),
                ("SRPC", 1, [0], [0]),
            ],
        )
        self.assertEqual((tissue["field"], tissue["total"]), ("tissue", 2))
        self.assertEqual(
            [(r["label"], r["eligible"], r["hits"], r["reads"]) for r in tissue["rows"]],
            [("Brain - Cortex", 2, [1], [20]), ("Liver", 1, [0], [0])],
        )
        lower = self.atlas.search(replace(query, min_reads=4), profile="study")[
            "profiles"
        ][0]["rows"][0]
        self.assertEqual((lower["label"], lower["hits"], lower["reads"]), ("SRPA", [2], [24]))
        unsupported, _ = self.atlas.search(query, profile="run")["profiles"]
        self.assertIn("error", unsupported)
        self.assertEqual(unsupported["rows"], [])
        with self.assertRaises(QueryError):
            self.atlas.search(query, profile="study,run")

    def test_study_examples_come_from_eligible_selected_runs(self):
        index = build_samples(self.config)
        self.addCleanup(index.unlink, missing_ok=True)
        query = self.exact(rail_ids="1,3,4")
        (profile,) = self.atlas.search(query, profile="study")["profiles"]
        examples = {r["label"]: r["sample_titles"] for r in profile["rows"]}
        self.assertEqual(examples["SRPA"], ["Liver biopsy 1"])
        self.assertIn("K562 cells", examples["SRPB"])
        self.assertNotIn("Ineligible", examples["SRPB"])

    def test_profiles_rank_by_unique_runs_and_report_total_after_truncating(self):
        # SRPA has two junction observations in one run. SRPB has them in two runs.
        query = Query(
            "chr1:100-250:-", mode="contained", compare="", rank="either", min_reads=5
        )
        with patch("junctionatlas.source.PROFILE_MAX_GROUPS", 1):
            result = self.atlas.search(query, profile="study")
        self.assertEqual({r["hi"] for r in result["shown"]}, {200, 250})
        profile = result["profiles"][0]
        self.assertEqual(profile["total"], 4)
        self.assertEqual([r["label"] for r in profile["rows"]], ["SRPB"])

    def test_run_profiles_include_comparison_only_junctions_in_shown_order(self):
        query = Query(
            "chr1:100-300",
            mode="contained",
            compare="bulk",
            rank="either",
            min_reads=5,
            study="SRPA",
            rail_ids="0,1,2",
            study2="SRPB",
            rail_ids2="3,4",
        )
        result = self.atlas.search(query, profile="auto")
        expected_reads = {
            0: {},
            1: {fx.J["J"]: 20, fx.J["left250"]: 5},
            2: {},
            3: {fx.J["left250"]: 30, fx.J["g300"]: 10},
            4: {fx.J["J"]: 10, fx.J["Jplus"]: 99, fx.J["plus300"]: 5},
        }
        for i, profile in enumerate(result["profiles"]):
            self.assertEqual((profile["field"], profile["total"]), ("run", (3, 2)[i]))
            self.assertEqual(
                {r["rail_id"] for r in profile["rows"]}, ({0, 1, 2}, {3, 4})[i]
            )
            ids = [r["tracks"][i]["id"] for r in result["shown"]]
            for row in profile["rows"]:
                rail_id = row["rail_id"]
                reads = [expected_reads[rail_id].get(j, 0) for j in ids]
                self.assertEqual(row["hits"], [int(n > 0) for n in reads])
                self.assertEqual(row["reads"], reads)
                self.assertEqual(
                    (row["label"], row["sample_id"]), (f"SRR{rail_id}", f"SRS{rail_id}")
                )
                self.assertEqual((row["eligible"], row["study"]), (1, ("SRPA", "SRPB")[i]))
        plus = next(
            i for i, r in enumerate(result["shown"]) if r["hi"] == 300 and r["strand"] == "+"
        )
        self.assertTrue(all(row["hits"][plus] == 0 for row in result["profiles"][0]["rows"]))
        self.assertEqual(sum(row["hits"][plus] for row in result["profiles"][1]["rows"]), 1)

    def test_cancer_type_uses_site_disease_and_preserves_study_provenance(self):
        index = build_samples(self.config)
        self.addCleanup(index.unlink, missing_ok=True)
        label = (
            "haematopoietic and lymphoid tissue · leukemia (chronic myeloid leukemia)"
        )
        query = self.exact(cohort="ccle", cancer_type=label)
        search = self.atlas.search(query)
        self.assertEqual(search["cohorts"][0]["group_field"], "cancer_type")
        self.assertEqual(search["rows"][0]["top_study"]["label"], label)
        self.assertEqual(search["rows"][0]["tracks"][0]["studies"], 2)
        self.assertEqual(search["rows"][0]["tracks"][0]["group_count"], 1)
        self.assertEqual(search["cohorts"][0]["group_count"], 1)
        profile = self.atlas.search(query, profile="auto")["profiles"][0]
        self.assertEqual(profile["field"], "cell_line")
        self.assertEqual(
            [(r["label"], r["hits"]) for r in profile["rows"]],
            [("K562_BLOOD", [1]), ("KNOWN", [1])],
        )
        run = self.atlas.search(replace(query, cell_line="K562_BLOOD"), profile="auto")[
            "profiles"
        ][0]
        self.assertEqual(run["field"], "run")
        self.assertEqual(
            [
                (r["run"], r["title"], r["cell_line"], r["cancer_type"])
                for r in run["rows"]
            ],
            [("SRR4", "K562 cells", "K562_BLOOD", label)],
        )
        self.assertEqual(search["rows"][0]["tracks"][0]["repeated"], 0)
        detail = self.atlas.detail(query)
        self.assertEqual(
            [(g["label"], g["eligible"]) for g in detail["groups"][0]], [(label, 2)]
        )
        self.assertEqual(detail["groups"][0][0]["multiple"], 0)
        runs = self.atlas.runs(query, group=label)["rows"]
        self.assertEqual(
            {(r["study"], r["cancer_type"]) for r in runs},
            {("SRPA", label), ("SRPB", label)},
        )
        tsv = "".join(self.atlas.export(query, kind="runs", group=label))
        exported = list(csv.DictReader(StringIO(tsv), delimiter="\t"))
        self.assertEqual(
            {(r["study"], r["cancer_type"], r["eligible"]) for r in exported},
            {("SRPA", label, "2"), ("SRPB", label, "2")},
        )
        options = self.atlas.filter_catalog(self.exact(cohort="ccle"), "cancer_type")
        self.assertEqual(
            [(g["label"], g["n"]) for g in options],
            [(label, 2), ("Unknown site · Unknown disease", 1)],
        )
        self.assertEqual(
            self.atlas.options(query, "cancer_type", "leukemia"),
            [{"label": label, "n": 2}],
        )
        self.assertEqual(
            self.atlas.detail(replace(query, study="SRPA", cell_line="KNOWN"))[
                "cohorts"
            ][0]["eligible"],
            1,
        )
        samples = self.atlas.project_samples(
            "ccle", "cancer_type", label, text="K562 female 53 4", sort="title"
        )
        self.assertEqual([r["rail_id"] for r in samples["rows"]], [4])
        gtex = self.atlas.project_samples(
            "gtex", "tissue", "Brain - Cortex", text="G2 female 30-39", sort="sample_id"
        )
        self.assertEqual([r["rail_id"] for r in gtex["rows"]], [2])
        for term in ("G2 male", 'G2 "ale"', 'G2 "f.*"'):
            self.assertEqual(
                self.atlas.project_samples(
                    "gtex", "tissue", "Brain - Cortex", text=term
                )["total"],
                0,
            )
        self.assertEqual(
            self.atlas.project_samples(
                "gtex", "tissue", "Brain - Cortex", text='"brain - cortex" G2'
            )["total"],
            1,
        )
        isoform = self.atlas.isoform("fsm chr1:50-99,201-400 (-)", query)
        track = isoform["transcripts"][0]["support"][0]
        self.assertEqual(track["groups"][0]["label"], label)
        self.assertEqual(
            isoform["transcripts"][0]["introns"][0]["tracks"][0]["studies"], 2
        )

    def test_cancer_type_unavailability_preserves_legacy_ccle_filters(self):
        legacy = self.exact(cohort="ccle", study="SRPB", cell_line="K562_BLOOD")
        self.assertEqual(
            self.atlas.detail(legacy)["cohorts"][0]["group_field"], "study"
        )
        self.assertEqual(self.atlas.runs(legacy, group="SRPB")["rows"][0]["rail_id"], 4)
        with self.assertRaisesRegex(Unavailable, "sample metadata index"):
            self.atlas.filter_catalog(legacy, "cancer_type")
        with self.assertRaisesRegex(Unavailable, "sample metadata index"):
            self.atlas.search(replace(legacy, cancer_type="lung · carcinoma"))
        with self.assertRaises(QueryError):
            self.atlas.options(self.exact(cohort="bulk"), "cancer_type")
