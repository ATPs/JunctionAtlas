"""Verify repeated-direction eligibility, evidence and the shard boundary."""

import json

import duckdb
import pytest

from junctionatlas.analysis.replication import EFFECT_FILES, SRA_COHORTS, build


def _fixture(root, db, *, overlap=None):
    registry = root / "registry"
    numeric = root / "numeric" / "chr15"
    registry.mkdir(parents=True)
    numeric.mkdir(parents=True)
    db.execute("""
        CREATE TABLE comparisons (
            cid INTEGER,ga INTEGER,gb INTEGER,study VARCHAR,method VARCHAR,unit VARCHAR,
            dataset VARCHAR,strategy VARCHAR,source VARCHAR,field VARCHAR,label_a VARCHAR,label_b VARCHAR,
            n_a_units INTEGER,n_b_units INTEGER,shared_runs INTEGER,shared_samples INTEGER
        );
        CREATE TABLE fixture_runs (
            rid INTEGER,dataset VARCHAR,study VARCHAR,run VARCHAR,sample_id VARCHAR,analysis_donor VARCHAR
        );
        CREATE TABLE members (rid INTEGER,gid INTEGER);
        CREATE TABLE effects (
            jid UINTEGER,site UINTEGER,cid UINTEGER,n_a UINTEGER,n_b UINTEGER,positive UINTEGER,
            usage_a DOUBLE,usage_b DOUBLE,ci_low DOUBLE,ci_high DOUBLE,p DOUBLE
        )
    """)
    rows = [(k, spec.study, "descriptive", "sample", "srav3h", spec.source, spec.field,
             spec.label_a, spec.label_b) for k, spec in enumerate(SRA_COHORTS[:2])]
    rows[1] = (*rows[1][:-2], rows[1][-1], rows[1][-2])
    rows += [(k, f"TCGA-{k}", "paired", "donor", "tcgav2", "tcga", "specimen",
              "Primary Tumor", "Solid Tissue Normal") for k in range(2, 5)]
    for cid, study, method, unit, dataset, source, field, a, b in rows:
        db.execute("""
            INSERT INTO comparisons VALUES (?,?,?,?,?,?,?,'bulk',?,?,?,?,3,3,0,0)
        """, [cid, cid * 2, cid * 2 + 1, study, method, unit, dataset, source, field, a, b])
        for side in range(2):
            for i in range(3):
                rid = 6 * cid + 3 * side + i
                sample = "overlap" if overlap == "sample" and cid in (0, 1) and side == i == 0 else f"S{rid}"
                donor = f"D{cid}_{i}"
                if overlap == "donor" and cid in (2, 3) and i == 0:
                    donor = "shared"
                db.execute("INSERT INTO fixture_runs VALUES (?,?,?,?,?,?)",
                           [rid, dataset, study, f"R{rid}", sample, donor])
                db.execute("INSERT INTO members VALUES (?,?)", [rid, 2 * cid + side])
    db.execute("""
        INSERT INTO effects VALUES
            (1,0,0,3,3,0,.75,.25,NULL,NULL,NULL),
            (1,0,1,4,4,0,.15,.6,0,1,-1),
            (2,0,0,3,3,0,.7,.2,NULL,NULL,NULL),
            (2,0,1,3,3,0,.8,.2,NULL,NULL,NULL),
            (3,0,0,2,3,0,.5,.2,NULL,NULL,NULL),
            (3,0,1,3,3,0,.1,.6,NULL,NULL,NULL),
            (4,0,0,3,3,0,.2,.1,NULL,NULL,NULL),
            (4,0,1,3,3,0,.55,.5,NULL,NULL,NULL),
            (6,2,2,8,8,6,.85,.25,.1,.9,.02),
            (6,2,3,9,9,7,.8,.3,.1,.8,.03),
            (6,2,4,8,8,6,.9,.45,.1,.8,.025)
    """)
    for name, source in (("comparisons", "comparisons"), ("runs", "fixture_runs"), ("members", "members")):
        db.execute(f"COPY {source} TO ? (FORMAT PARQUET)", [str(registry / f"{name}.parquet")])
    for name in EFFECT_FILES:
        filter_sql = {"acceptor_effects.parquet": "site=1", "cassette_effects.parquet": "site=2",
                      "donor_effects.parquet": "site=0"}[name]
        db.execute(f"COPY (FROM effects WHERE {filter_sql}) TO ? (FORMAT PARQUET)",
                   [str(numeric / name)])
    (numeric / "summary.json").write_text(json.dumps({
        "files": {name: (numeric / name).stat().st_size for name in EFFECT_FILES},
    }))


def test_repeated_direction_requires_two_eligible_agreeing_studies(tmp_path):
    with duckdb.connect() as db:
        _fixture(tmp_path, db)
        output = build(db, tmp_path, "chr15")
        assert output == tmp_path / "replication" / "chr15.parquet"
        profiles = db.execute("""
            SELECT jid,direction,studies,supporting_studies,opposed_material_studies,
                   qualifying,consistency_across_indications,mean_delta,list_count(effects)
            FROM read_parquet(?) ORDER BY jid
        """, [str(output)]).fetchall()
        assert [row[:7] for row in profiles] == [
            (1, 1, 2, 2, 0, True, False),
            (2, -1, 2, 1, 1, False, False),
            (3, 1, 2, 1, 0, False, False),
            (4, 1, 2, 1, 0, False, False),
            (6, 1, 3, 3, 0, False, True),
        ]
        assert profiles[0][7] == pytest.approx(.475)
        assert all(row[8] == row[2] for row in profiles)
        effect = db.execute("""
            SELECT e.delta,e.n_a,e.n_b,e.p,e.ci_low,e.bioproject
            FROM read_parquet(?),unnest(effects) AS e(e) WHERE jid=1 AND e.cid=1
        """, [str(output)]).fetchone()
        assert effect[0] == pytest.approx(.45)
        assert effect[1:] == (4, 4, None, None, SRA_COHORTS[1].bioproject)


@pytest.mark.parametrize("overlap", ["sample", "donor"])
def test_reject_shared_identities_across_studies(tmp_path, overlap):
    with duckdb.connect() as db:
        _fixture(tmp_path, db, overlap=overlap)
        with pytest.raises(ValueError, match=overlap):
            build(db, tmp_path, "chr15")
        assert not (tmp_path / "replication" / "chr15.parquet").exists()


def test_requires_complete_numerical_partition(tmp_path):
    with duckdb.connect() as db:
        with pytest.raises(ValueError, match="completion summary"):
            build(db, tmp_path, "chr15")
        _fixture(tmp_path, db)
        with (tmp_path / "numeric" / "chr15" / EFFECT_FILES[0]).open("ab") as stream:
            stream.write(b"incomplete")
        with pytest.raises(ValueError, match="differ from the completion summary"):
            build(db, tmp_path, "chr15")
