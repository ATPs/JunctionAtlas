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
