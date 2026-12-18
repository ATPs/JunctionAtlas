"""Guard the expanded registry's preservation and unit constraints."""

import duckdb

from junctionatlas.analysis.expand import _choose_pairs, _group_statistics, _tables


def test_expansion_deduplicates_memberships_and_appends_compatible_donor_arms():
    with duckdb.connect() as db:
        db.execute("""
            CREATE TABLE old_runs AS
            SELECT i::INTEGER AS rid,
                   'S' || i::VARCHAR AS sample_id,
                   'D' || (i%3)::VARCHAR AS analysis_donor,
                   10::BIGINT AS junction_count,
                   false AS scope_flag
            FROM range(9) t(i);
            CREATE TABLE old_groups AS
            SELECT gid, 'srav3h' AS dataset,'ERP007185' AS study,'bulk' AS strategy,
                   field,label,mode,'' AS scope
            FROM (VALUES
                (0,'disease','dysplasia','all_sources'),
                (1,'disease','tumour (squamous cell carcinoma)','all_sources'),
                (2,'disease','normal mucosa','all_sources'),
                (3,'disease','dysplasia','partial'),
                (4,'disease','tumour (squamous cell carcinoma)','partial'),
                (5,'batch','lab1','partial'),
                (6,'batch','lab2','partial')
            ) g(gid,field,label,mode);
            CREATE TABLE old_members AS
            SELECT i::INTEGER AS rid, gid
            FROM (VALUES (0,0),(1,3),(2,6),(3,0),(4,3),(5,0),(6,3)) m(gid,start),
                 range(start,start+3) t(i);
            CREATE TABLE old_comparisons AS
            SELECT 0::INTEGER AS cid,0::INTEGER AS ga,2::INTEGER AS gb,'sample' AS unit,
                   'ERP007185' AS study,'preset' AS source,'Dysplasia' AS label_a,
                   'Normal Mucosa' AS label_b
        """)
        _group_statistics(db)
        _choose_pairs(db, 100)
        _tables(db)
        assert db.execute("SELECT count(*) FROM candidate_groups WHERE field='batch'").fetchone() == (0,)
        assert db.execute("""
            SELECT cid,ga,gb,unit,method,n_matched FROM comparisons ORDER BY cid
        """).fetchall() == [
            (0, 0, 2, "sample", None, None),
            (1, 1, 7, "donor", "paired", 3),
            (2, 2, 8, "sample", "descriptive", 0),
        ]
        assert db.execute("SELECT rid FROM members WHERE gid=7 ORDER BY rid").fetchall() == [
            (0,), (1,), (2,),
        ]
        assert db.execute("SELECT scope FROM groups WHERE gid=7").fetchone() == ("/unit=donor",)


def test_exploratory_arms_require_disjoint_sample_accessions():
    with duckdb.connect() as db:
        db.execute("""
            CREATE TABLE old_runs AS
            SELECT i::INTEGER AS rid,'S' || (i%3)::VARCHAR AS sample_id,
                   NULL::VARCHAR AS analysis_donor,
                   10::BIGINT AS junction_count,false AS scope_flag
            FROM range(6) t(i);
            CREATE TABLE old_groups AS
            SELECT i::INTEGER AS gid,'srav3h' AS dataset,'SRPA' AS study,'bulk' AS strategy,
                   'dose' AS field,i::VARCHAR AS label,'partial' AS mode,'' AS scope
            FROM range(2) t(i);
            CREATE TABLE old_members AS
            SELECT rid,(rid//3)::INTEGER AS gid FROM old_runs;
            CREATE TABLE old_comparisons (ga INTEGER,gb INTEGER)
        """)
        _group_statistics(db)
        _choose_pairs(db, 100)
        assert db.execute("SELECT count(*) FROM new_pairs").fetchone() == (0,)
