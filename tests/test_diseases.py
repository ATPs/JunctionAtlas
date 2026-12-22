"""The disease study list, study counts and pooling, on values that can be worked out by hand."""

import re

import duckdb
import numpy as np
import pytest

from junctionatlas.analysis import diseases


def test_every_study_has_a_place_or_a_reason():
    table = diseases.studies()
    seen = set()
    for row in table:
        key = (row["disease"], row["group"], row["study"])
        assert key not in seen, key
        seen.add(key)
        assert re.fullmatch(r"[a-z0-9_]+", row["disease"])
        assert row["material"] in ("tissue", "cells", "ipsc")
        if row["group"]:
            assert row["field"] and row["case_label"] and row["control_label"], key
            assert row["case_label"].lower() != row["control_label"].lower()
        else:
            assert row["note"], key
    # A study is used or left out for a disease, never both.
    used = {(d, s) for d, g, s in seen if g}
    assert not used & {(d, s) for d, g, s in seen if not g}
    # One label and one material per group.
    for field, size in (("label", 1), ("material", 2)):
        values = {}
        for row in table:
            if row["group"]:
                values.setdefault((row["disease"], row["group"])[:size], set()).add(row[field])
        assert all(len(v) == 1 for v in values.values()), field


def test_at_least_thirty_diseases_have_three_studies_of_one_tissue():
    sizes = {}
    for row in diseases.studies():
        if row["group"]:
            sizes[row["disease"], row["group"]] = sizes.get((row["disease"], row["group"]), 0) + 1
    assert len({disease for (disease, _), n in sizes.items() if n >= 3}) >= 30


def matrix(*rows):
    return np.array(rows, float)


def test_pool_averages_equal_studies_and_ignores_uncovered_ones():
    nan = np.nan
    mean, error, k = diseases.pool(
        matrix([0.1, 0.2, 0.3], [0.1, nan, 0.3]), matrix([0.05] * 3, [0.05, nan, 0.05])
    )
    assert mean == pytest.approx([0.2, 0.2])
    assert k.tolist() == [3, 2]
    # The spread between studies sets the error: sqrt(0.02 / (2 * 3)).
    assert error[0] == pytest.approx((0.02 / 6) ** 0.5)


def test_identical_samples_cannot_dominate():
    mean, _, _ = diseases.pool(matrix([0.0, 0.2]), matrix([0.0, 0.02]))
    assert mean[0] == pytest.approx(0.1)


def test_a_listed_junction_needs_size_agreement_and_coverage():
    nan = np.nan
    errors = np.full((4, 4), 0.02)
    deltas = matrix(
        [0.1, 0.1, 0.1, 0.1],
        [0.04, 0.04, 0.04, 0.04],
        [0.3, 0.3, -0.1, -0.1],
        [0.1, nan, nan, nan],
    )
    errors[np.isnan(deltas)] = nan
    assert (diseases.strength(deltas, errors, diseases.needed(4)) > 0).tolist() == [True, False, False, False]
    assert [diseases.needed(n) for n in (2, 3, 4, 5, 20)] == [2, 2, 2, 3, 10]


def test_lists_favor_large_consistent_changes_in_many_studies():
    order = diseases.weight(np.array([0.3, -0.3, 0.3, 0.6]), np.array([2, 6, 3, 2]), np.array([2, 6, 6, 2]))
    assert order == pytest.approx([0.6, 1.8, 0.9, 1.2])


def test_flips_leave_out_the_real_pattern():
    assert [p.tolist() for p in diseases.flips(2)] == [[1, -1]]
    assert len(diseases.flips(4)) == 7
    many = diseases.flips(12)
    assert len(many) == diseases.FLIPS and all((p < 0).any() and p[0] == 1 for p in many)


def test_flipping_an_uncovered_study_is_not_evidence_of_luck():
    nan = np.nan
    deltas = np.tile(matrix([0.2, 0.2, 0.2, nan]), (5, 1))
    errors = np.where(np.isnan(deltas), nan, 0.02)
    values, weights = diseases.lucky_strengths(deltas, errors, 3)
    # Six of seven patterns change these junctions, and none of them keeps all three agreeing.
    assert weights == pytest.approx(np.full(5, 1 / 6))
    assert not values.any()


def test_chance_is_low_for_shared_changes_and_high_for_noise():
    rng = np.random.default_rng(0)
    errors = np.full((3000, 6), 0.05)
    noise = rng.normal(0, 0.15, (3000, 6))
    noise[:200] = rng.normal(0.2, 0.05, (200, 6))
    observed = diseases.strength(noise, errors, 3)
    rate = diseases.chance(observed, *diseases.lucky_strengths(noise, errors, 3))
    listed = rate <= diseases.MAX_CHANCE
    assert listed[:200].mean() > 0.9
    # At most about a tenth of the list may be noise.
    assert listed[200:].sum() <= 0.15 * listed.sum()


def fixture(root):
    """Two studies of one group: usage 0.5 against 0.25 in one, and no change in the other."""
    c = duckdb.connect()
    (root / "numeric/chr1").mkdir(parents=True)
    (root / "base/chr1").mkdir(parents=True)
    (root / "registry").mkdir()
    reads = root / "raw/srav3h/junction_reads"
    reads.mkdir(parents=True)
    c.execute(
        f"""COPY (SELECT * FROM (VALUES (0::UINTEGER,'chr1',100::UINTEGER,200::UINTEGER,'+',true),
              (1::UINTEGER,'chr1',100::UINTEGER,300::UINTEGER,'+',false)) t(jid,chrom,lo,hi,strand,known))
            TO '{root}/numeric/chr1/junctions.parquet'"""
    )
    c.execute(
        f"COPY (SELECT i::UINTEGER AS jid, 0 AS src, (10+i)::UINTEGER AS sid FROM range(2) t(i)) TO '{root}/base/chr1/map.parquet'"
    )
    c.execute(
        f"""COPY (SELECT i AS rid, 'srav3h' AS dataset, (500+i)::UINTEGER AS rail_id FROM range(12) t(i))
            TO '{root}/registry/runs.parquet'"""
    )
    values = []
    for rid in range(12):
        focal = 10 if rid < 3 else 5
        values += [(11, 500 + rid, focal), (10, 500 + rid, 20 - focal)]
    c.execute("CREATE TABLE reads(snaptron_id UINTEGER, rail_id UINTEGER, reads UINTEGER)")
    c.executemany("INSERT INTO reads VALUES (?,?,?)", values)
    c.execute(f"COPY reads TO '{reads}/junction_reads_chr1_gt3.parquet'")
    c.execute(f"COPY (SELECT i AS uid, i AS rid FROM range(12) t(i)) TO '{root}/units.parquet'")
    c.execute(
        f"""COPY (SELECT 0 AS grp, (i//6)::INTEGER AS row, (i//6)::INTEGER AS position, i%6<3 AS is_case, i AS uid
            FROM range(12) t(i)) TO '{root}/sets.parquet'"""
    )


def test_recount_keeps_studies_without_a_change(tmp_path):
    fixture(tmp_path)
    out = tmp_path / "out.parquet"
    diseases.recount(
        tmp_path / "raw", tmp_path, "chr1", tmp_path / "units.parquet", tmp_path / "sets.parquet",
        out, 2, "1GB",
    )
    rows = duckdb.sql(
        f"SELECT jid, site, positions, deltas, usage_case, usage_control, n_case, n_control FROM '{out}' ORDER BY jid"
    ).fetchall()
    assert rows == [
        (0, "donor", [0, 1], [-0.25, 0.0], [0.5, 0.75], [0.75, 0.75], [3, 3], [3, 3]),
        (1, "donor", [0, 1], [0.25, 0.0], [0.5, 0.25], [0.25, 0.25], [3, 3], [3, 3]),
    ]


def test_rank_counts_every_covered_study():
    base = dict(chrom="chr1", hi=300, strand="+", known=True, site="donor")
    shared = dict(positions=[0, 1, 2, 3], deltas=[0.3, 0.3, 0.3, 0.01], errors=[0.02] * 4)
    rows = [dict(base, lo=i, **shared) for i in range(40)]
    kept, stats = diseases.rank(rows, 5)
    assert len(kept) == 40 and stats["tested"] == 40
    first = kept[0]
    assert (first["covered"], first["agree"], first["opposite"]) == (4, 3, 0)
    # Without the strongest study the average falls, and that smaller value is reported.
    assert 0 < first["without_one"] < first["mean"]
