"""Check sparse extraction and donor-level trend and HCC estimates."""

import json

import duckdb
import numpy as np
import pyarrow as pa
import pytest

from junctionatlas.analysis import longitudinal as trends


def test_sparse_extraction_maps_selected_edges_past_empty_junctions(tmp_path, monkeypatch):
    monkeypatch.setattr(trends, "EDGE_CHUNK", 2)
    np.save(tmp_path / "offsets.npy", np.array([0, 1, 1, 4], dtype="u8"))
    edges = np.array([[0, 12], [1, 1], [2, 9], [0, 7]], dtype="u4")
    edges.tofile(tmp_path / "edges.bin")
    (tmp_path / "ingest.json").write_text(json.dumps({"junctions": 3, "temp_bytes": 32}))
    counts = trends._collect(tmp_path, np.array([0, -1, 1], dtype="i2"))
    assert counts.to_pydict() == {"jid": [0, 2, 2], "uid": [0, 1, 0], "reads": [12, 9, 7]}


def test_serial_fits_equal_weight_within_donor_slopes(tmp_path):
    with duckdb.connect() as db:
        db.execute("""
            CREATE TABLE units AS
            SELECT 'SRP130901' AS study,'D' || d::VARCHAR AS donor,v AS day,
                   NULL::INTEGER AS arm,(d*4 + n)::INTEGER AS uid
            FROM range(3) donors(d), unnest([0,7,14,21]) WITH ORDINALITY visit(v,k),
                 LATERAL (SELECT k-1 AS n);
            CREATE TABLE map AS
            SELECT k AS jid,'chr1' AS chrom,100 AS lo,200 + 50*k AS hi,'+' AS strand,4 AS src
            FROM range(2) t(k);
        """)
        mapping = tmp_path / "map.parquet"
        db.execute("COPY map TO ? (FORMAT PARQUET)", [str(mapping)])
        counts = db.execute("""
            WITH focal AS (
                SELECT uid,10 + (1+uid//4)*day AS reads
                FROM units
            )
            SELECT 0::UINTEGER AS jid,uid,reads FROM focal
            UNION ALL SELECT 1::UINTEGER,uid,100-reads FROM focal
        """).to_arrow_table()
        assert isinstance(counts, pa.Table)
        trends._site_counts(db, mapping, counts)
        results = db.execute(trends.SERIAL_SQL, [
            trends.SERIAL_STUDY, trends.MIN_SERIAL_SPAN, trends.T_95_DF2, trends.T_95_DF2
        ]).to_arrow_table().to_pylist()
    assert len(results) == 2
    target = results[0]
    assert (target["site"], target["n_donors"], target["min_timepoints"]) == ("donor", 3, 4)
    assert target["slope_per_day"] == pytest.approx(.02)
    assert target["se"] == pytest.approx(.01 / np.sqrt(3))
    assert target["ci_low"] == pytest.approx(.02 - trends.T_95_DF2 * target["se"])
    assert [d["slope"] for d in target["donors"]] == pytest.approx([.01, .02, .03])
    assert [v["day"] for v in target["donors"][0]["visits"]] == [0, 7, 14, 21]


def test_meta_combines_matched_effects_and_keeps_sparse_status():
    with duckdb.connect() as db:
        db.execute("""
            CREATE TABLE junctions AS
            SELECT jid,'chr4' AS chrom,5+ jid AS lo,20+ jid AS hi,'+' AS strand,true AS known
            FROM range(3) t(jid);
            CREATE TABLE informative AS
            SELECT jid,'donor' AS site,jid+5 AS position,study,donor,arm,
                   30::UBIGINT AS depth,15::UBIGINT AS reads,
                   if(arm=1,
                      CASE WHEN jid=2 THEN .5 WHEN study='A' THEN .2+.10*person
                           ELSE .5+.10*person END, .1) AS usage
            FROM range(3) j(jid), (VALUES ('A'),('B')) s(study), range(1,4) p(person),
                 range(2) a(arm), LATERAL (SELECT person::VARCHAR AS donor)
            WHERE jid<>1 OR study='A';
        """)
        result = db.execute(trends.HCC_SQL, [
            trends.MIN_UNITS, trends.T_95_DF1, trends.T_95_DF1
        ]).to_arrow_table().to_pylist()
    assert len(result) == 3
    first = result[0]
    assert ([s["n_pairs"] for s in first["studies"]], first["n_studies"]) == ([3, 3], 2)
    assert [s["delta"] for s in first["studies"]] == pytest.approx([.3, .6])
    assert first["pooled_delta"] == pytest.approx(.45)
    assert first["q"] == pytest.approx(13.5)
    assert first["tau_squared"] == pytest.approx(1 / 24)
    assert first["pooled_se"] == pytest.approx(.15)
    assert first["ci_low"] == pytest.approx(.45 - trends.T_95_DF1 * .15)
    assert first["status"] is None
    assert result[1]["status"] == "one_study_with_covered_pairs"
    assert result[1]["pooled_delta"] is None
    assert result[2]["status"] == "sampling_variance_zero"
    assert result[2]["pooled_delta"] is None
