"""The optional run grouping catalog must match the source and stay study scoped."""

import csv
from io import StringIO
from pathlib import Path
import unittest

import duckdb

import fixture_catalog as fx
from junctionatlas import JunctionAtlas, Query
from junctionatlas.samples import build_samples, _identity


class GroupingIndexTests(unittest.TestCase):
    def setUp(self):
        cfg = fx.make_catalog(self.addCleanup)
        build_samples(cfg)
        self.atlas = JunctionAtlas(cfg)
        self.path = Path(cfg["catalog"]).with_suffix(".groups.duckdb")
        with duckdb.connect(str(cfg["catalog"]), read_only=True) as c:
            identity = _identity(c, ["srav3h"])
        self.checksum = identity["sha256:srav3h"]
        with duckdb.connect(str(self.path)) as c:
            c.execute("CREATE TABLE index_info(key VARCHAR, value VARCHAR)")
            c.executemany("INSERT INTO index_info VALUES (?,?)", list(identity.items()))
            c.execute("""
                CREATE TABLE run_metadata AS
                    SELECT 'srav3h' AS dataset, 1 AS rail_id, 'condition: rescue' AS labels,
                           'person42' AS donor_id;
                CREATE TABLE study_metadata AS
                    SELECT 'SRPA' AS study, 'bulk' AS strategy, 'candidate_groups' AS assessment,
                           'condition' AS fields;
                CREATE TABLE comparison_presets AS
                    SELECT 'SRPA' AS study, 'bulk' AS strategy, 'contrast' AS comparison_id,
                           'rescue' AS group_a, 'control' AS group_b, 'condition' AS grouping_field,
                           [1] AS a_ids, [2] AS b_ids, 1 AS a_samples, 1 AS b_samples;
            """)

    def test_project_search_and_junction_export(self):
        project = self.atlas.project_samples("bulk", "study", "SRPA", text="rescue")
        self.assertEqual(project["total"], 1)
        self.assertEqual(project["rows"][0]["study_donor"], "person42")
        self.assertEqual(project["study_design"]["fields"], "condition")
        self.assertEqual(project["study_design"]["comparisons"], [])
        self.assertNotIn(
            "study_design", self.atlas.project_samples("bulk", "study", "SRPB")
        )
        q = Query("chr1:100-200:-", mode="exact", compare="")
        by_id = {r["rail_id"]: r for r in self.atlas.runs(q)["rows"]}
        self.assertEqual(by_id[1]["group_labels"], "condition: rescue")
        self.assertIsNone(by_id[2]["group_labels"])
        rows = csv.DictReader(
            StringIO("".join(self.atlas.export(q, kind="runs"))), delimiter="\t"
        )
        self.assertEqual([r["run"] for r in rows if r["group_labels"]], ["SRR1"])
        other = self.atlas.project_samples(
            "gtex", "tissue", "Brain - Cortex", text="rescue"
        )
        self.assertEqual(other["total"], 0)

    def test_optional_recovery_fields_are_separate_from_screened_fields(self):
        with duckdb.connect(str(self.path)) as c:
            c.execute("ALTER TABLE study_metadata ADD COLUMN recovery_fields VARCHAR")
            c.execute("UPDATE study_metadata SET recovery_fields='cell_state'")
            c.execute("ALTER TABLE study_metadata ADD COLUMN private_notes VARCHAR")
        result = self.atlas.project_samples("bulk", "study", "SRPA")
        design = result["study_design"]
        self.assertEqual(design["fields"], "condition")
        self.assertEqual(design["recovery_fields"], "cell_state")
        self.assertNotIn("private_notes", design)

    def test_stale_or_incomplete_sidecar_leaves_sample_details_usable(self):
        for change in (
            "UPDATE index_info SET value='old' WHERE key='sha256:srav3h'",
            "DROP TABLE comparison_presets",
        ):
            with duckdb.connect(str(self.path)) as c:
                if "DROP" in change:
                    c.execute(
                        "UPDATE index_info SET value=? WHERE key='sha256:srav3h'",
                        [self.checksum],
                    )
                c.execute(change)
            result = self.atlas.project_samples("bulk", "study", "SRPA")
            self.assertNotIn("study_design", result)
            self.assertEqual(result["rows"][0]["title"], "Liver biopsy 1")
            self.assertNotIn("group_labels", result["rows"][0])
