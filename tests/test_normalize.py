"""Verify scope-aware apostrophe correction and historical comparison aliases."""

import duckdb

from junctionatlas.analysis.normalize import (
    _add_missing_pairs,
    _normalize_comparisons,
    _normalize_groups,
)


def test_normalize_registry_merges_only_scoped_equivalent_arms():
    with duckdb.connect() as db:
        db.execute("""
            CREATE TABLE prior_runs AS
            SELECT i::INTEGER AS rid, 'sample-' || i::VARCHAR AS sample_id,
                   'donor-' || i::VARCHAR AS analysis_donor,
                   NULL::VARCHAR AS cell_line, 10::BIGINT AS junction_count,
                   false AS scope_flag
            FROM range(9) t(i);
            CREATE TABLE prior_groups AS
            SELECT gid, 'srav3h' AS dataset,'SRPT' AS study,'bulk' AS strategy,
                   'disease' AS field,label,mode,scope,
                   'archive labels' AS source,false AS profile,
                   n AS n_runs,n AS n_samples,n AS n_donors,0 AS n_cell_lines
            FROM (VALUES
               (0, concat('crohn',repeat(chr(39),2),'s disease'),'all_sources','',2),
               (1, concat('crohn',chr(39),'s disease'),'all_sources','',2),
               (2, 'control','all_sources','',3),
               (3, concat('crohn',repeat(chr(39),2),'s disease'),'all_sources','/unit=donor',2),
               (4, concat('crohn',chr(39),'s disease'),'run_recovery','',1),
               (5, concat('crohn',repeat(chr(39),2),'s disease'),'run_recovery','',2),
               (6, 'control','run_recovery','',3),
               (7, 'other','all_sources','/unit=donor',3)
            ) g(gid,label,mode,scope,n);
            CREATE TABLE prior_members AS
            SELECT i::INTEGER AS rid,gid
            FROM (VALUES (0,0,2),(1,2,4),(2,6,9),(3,0,2),
                         (4,4,5),(5,2,4),(6,6,9),(7,6,9)) g(gid,lo,hi),
                 range(lo,hi) t(i);
            CREATE TABLE prior_comparisons AS
            SELECT cid,ga,gb,a.dataset,a.study,a.strategy,a.field,
                   a.label AS label_a,b.label AS label_b,
                   if(unit='donor','reviewed_sra','grouping_candidate') AS source,
                   NULL::VARCHAR AS source_id,'evidence' AS evidence,'study design' AS design,
                   unit,method,a.n_samples AS n_a_units,b.n_samples AS n_b_units,
                   0 AS n_matched,0::BIGINT AS shared_runs,0::BIGINT AS shared_samples,
                   0 AS runs_without_donor,NULL::VARCHAR AS eligibility_note,
                   3 AS priority,false AS profile,NULL::VARCHAR AS field_family,
                   NULL::VARCHAR AS confidence,NULL::VARCHAR AS category
            FROM (VALUES (40,0,2,'sample','descriptive'),
                         (41,2,1,'sample','descriptive'),
                         (42,0,1,'sample','descriptive'),
                         (43,3,7,'donor','descriptive')) c(cid,ga,gb,unit,method)
            JOIN prior_groups a ON a.gid=ga JOIN prior_groups b ON b.gid=gb
        """)
        _normalize_groups(db)
        _normalize_comparisons(db)
        _add_missing_pairs(db)
        assert db.execute("""
            SELECT gid,label,n_runs,scope FROM groups ORDER BY gid
        """).fetchall() == [
            (1, "crohn's disease", 4, ""),
            (2, "control", 3, ""),
            (3, "crohn's disease", 2, "/unit=donor"),
            (4, "crohn's disease", 3, ""),
            (6, "control", 3, ""),
            (7, "other", 3, "/unit=donor"),
        ]
        assert db.execute("""
            SELECT cid,ga,gb,unit,n_a_units,n_b_units FROM comparisons ORDER BY cid
        """).fetchall() == [
            (41, 2, 1, "sample", 3, 4),
            (43, 3, 7, "donor", 2, 3),
            (44, 4, 6, "sample", 3, 3),
        ]
        assert db.execute("""
            SELECT old_cid,new_cid,reverse,action
            FROM comparison_audit ORDER BY old_cid NULLS LAST
        """).fetchall() == [
            (40, 41, True, "duplicate"),
            (41, 41, False, "membership"),
            (42, None, None, "self"),
            (43, 43, False, "label"),
            (None, 44, None, "new"),
        ]
