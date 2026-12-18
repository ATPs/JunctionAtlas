"""Guard comparison eligibility and the run universe of the offline registry."""

import os
from pathlib import Path

import duckdb
import pytest

from junctionatlas.analysis.registry import _final_comparisons, _group_tables, _run_table


def test_run_universe_keeps_zero_junctions_and_maps_ccle_once(tmp_path):
    catalog = tmp_path / "catalog.duckdb"
    grouping = tmp_path / "grouping.duckdb"
    sample_index = tmp_path / "sample_index.duckdb"
    with duckdb.connect(str(catalog)) as db:
        db.execute("""
            CREATE TABLE samples (
                dataset VARCHAR, rail_id UINTEGER, run VARCHAR, sample_id VARCHAR,
                donor VARCHAR, study VARCHAR, tissue VARCHAR, cell_line VARCHAR,
                strategy VARCHAR, junction_count BIGINT
            );
            INSERT INTO samples VALUES
                ('ccle',2,'CCLE2','S2',NULL,'SRPA',NULL,'line','bulk',30),
                ('srav3h',2,'CCLE2','S2',NULL,'SRPA',NULL,NULL,'bulk',30),
                ('srav3h',3,'SRA3','S3',NULL,'SRPB',NULL,NULL,'smartseq',0),
                ('gtexv2',2,'GTEX2','G2','G','GTEx','Brain',NULL,'bulk',30);
        """)
    with duckdb.connect(str(grouping)) as db:
        db.execute("""
            CREATE TABLE catalog_runs (
                dataset VARCHAR,rail_id UINTEGER,run VARCHAR,sample_id VARCHAR,
                study VARCHAR,strategy VARCHAR,junction_count BIGINT
            );
            INSERT INTO catalog_runs VALUES
                ('srav3h',2,'CCLE2','S2','SRPA','bulk',30),
                ('srav3h',3,'SRA3','S3','SRPB','smartseq',0);
            CREATE TABLE run_metadata (dataset VARCHAR,rail_id UINTEGER,donor_id VARCHAR);
            INSERT INTO run_metadata VALUES ('srav3h',3,'Donor pool 1');
            CREATE TABLE run_flags (study VARCHAR,strategy VARCHAR,run VARCHAR);
            INSERT INTO run_flags VALUES ('SRPB','smartseq','SRA3');
        """)
    with duckdb.connect(str(sample_index)) as db:
        db.execute("""
            CREATE TABLE cell_lines(cell_line VARCHAR,disease VARCHAR,site VARCHAR,provider VARCHAR);
            INSERT INTO cell_lines VALUES ('line','cancer','lung','facility');
        """)
    with duckdb.connect() as db:
        for alias, path in (("main_catalog", catalog), ("grouping", grouping), ("sample_index", sample_index)):
            db.execute(f"ATTACH '{path}' AS {alias} (READ_ONLY)")
        _run_table(db)
        assert db.execute("""
            SELECT rid,dataset,rail_id,junction_count,donor,analysis_donor,ccle,ccle_disease,scope_flag
            FROM runs ORDER BY rid
        """).fetchall() == [
            (0, "gtexv2", 2, 30, "G", "g", False, None, False),
            (1, "srav3h", 2, 30, None, None, True, "cancer", False),
            (2, "srav3h", 3, 0, "Donor pool 1", None, False, None, True),
        ]


def test_analysis_eligibility_uses_unique_donors_and_disjoint_samples():
    with duckdb.connect() as db:
        db.execute("""
            CREATE TABLE runs AS
            SELECT i::INTEGER AS rid, concat('sample', i) AS sample_id,
                CASE WHEN i=14 THEN NULL ELSE (i%3)::VARCHAR END AS analysis_donor,
                NULL::VARCHAR AS cell_line, NULL::VARCHAR AS ccle_provider, false AS scope_flag
            FROM range(15) n(i);
            UPDATE runs SET sample_id='sample0' WHERE rid=8;
            CREATE TABLE assignments AS
            SELECT 'srav3h' AS dataset, 'SRPA' AS study, 'bulk' AS strategy,
                'condition' AS field, CASE WHEN rid<3 THEN 'A' WHEN rid<6 THEN 'B'
                WHEN rid<9 THEN 'C' WHEN rid<12 THEN 'D' ELSE 'E' END AS label,
                'reviewed' AS mode, '' AS scope, rid, 'fixture' AS source
            FROM runs;
            INSERT INTO assignments SELECT * FROM assignments WHERE rid=0;
            UPDATE runs SET analysis_donor='same' WHERE rid>=9 AND rid<12;
            CREATE TABLE presets (
                study VARCHAR,strategy VARCHAR,grouping_field VARCHAR,group_a VARCHAR,
                group_b VARCHAR,scope_a VARCHAR,scope_b VARCHAR,comparison_id VARCHAR,
                a_ids UINTEGER[],b_ids UINTEGER[],a_samples BIGINT,b_samples BIGINT
            );
        """)
        _group_tables(db)
        assert db.execute("SELECT count(*) FROM members").fetchone() == (15,)
        db.execute("""
            INSERT INTO pairs
            SELECT 0,gid,'paired','donor','test',NULL,NULL,'test',1 FROM groups WHERE gid>0
        """)
        _final_comparisons(db)
        assert db.execute("""
            SELECT label_b,method,n_a_units,n_b_units,n_matched,eligibility_note
            FROM comparisons ORDER BY label_b
        """).fetchall() == [
            ("B", "paired", 3, 3, 3, None),
            ("C", "descriptive", 3, 3, 3, "arms share runs or sample accessions"),
            ("D", "descriptive", 3, 1, 0, "insufficient matched units"),
            ("E", "descriptive", 3, 2, 2, "missing or pooled SRA donor label"),
        ]


@pytest.mark.skipif(not os.environ.get("JA_REGISTRY_TEST_ROOT"), reason="build the release registry to verify it")
def test_live_registry_counts_and_preset_arm_membership():
    root = Path(os.environ["JA_REGISTRY_TEST_ROOT"])
    catalog = Path(os.environ["JA_REGISTRY_TEST_CATALOG"])
    grouping = catalog.with_suffix(".groups.duckdb")
    with duckdb.connect() as db:
        db.execute(f"ATTACH '{catalog}' AS catalog (READ_ONLY)")
        db.execute(f"ATTACH '{grouping}' AS grouping (READ_ONLY)")
        for table in ("runs", "groups", "members", "comparisons"):
            db.read_parquet(str(root / f"{table}.parquet")).create_view(table)
        assert db.execute("""
            SELECT count(*) FROM runs FULL JOIN (
                SELECT dataset,rail_id FROM catalog.samples WHERE dataset<>'ccle'
            ) c USING(dataset,rail_id) WHERE rid IS NULL OR c.rail_id IS NULL
        """).fetchone() == (0,)
        for table, key in (("runs", "rid"), ("groups", "gid"), ("comparisons", "cid")):
            assert db.execute(f"""
                SELECT count(*)=count(DISTINCT {key}) AND min({key})=0 AND max({key})=count(*)-1
                FROM {table}
            """).fetchone() == (True,)
        assert db.execute("""
            WITH ids AS (
                SELECT gid,list(rail_id ORDER BY rail_id) AS rails
                FROM members JOIN runs USING(rid) GROUP BY gid
            ), exported AS (
                SELECT study,strategy,source_id AS comparison_id,a.rails AS ra,b.rails AS rb
                FROM comparisons c JOIN ids a ON c.ga=a.gid JOIN ids b ON c.gb=b.gid
                WHERE c.source='preset'
            )
            SELECT count(*)
            FROM grouping.comparison_presets p FULL JOIN exported e USING(study,strategy,comparison_id)
            WHERE list_sort(p.a_ids) IS DISTINCT FROM e.ra OR list_sort(p.b_ids) IS DISTINCT FROM e.rb
        """).fetchone() == (0,)
        assert db.execute("""
            SELECT n_matched,method FROM comparisons
            WHERE study='GTEx' AND label_a='Muscle - Skeletal' AND label_b='Whole Blood'
        """).fetchone() == (695, "paired")
        assert db.execute("""
            SELECT count(*) FROM members m JOIN groups g USING(gid) JOIN runs r USING(rid)
            WHERE g.mode='ccle' AND (r.dataset<>'srav3h' OR NOT r.ccle)
        """).fetchone() == (0,)
