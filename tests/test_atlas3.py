import ctypes
import duckdb
import numpy as np
import pyarrow as pa
import pytest

from junctionatlas.analysis import abundance, concordance, findings, serving
from junctionatlas.analysis.ingest import ptr, library
from junctionatlas.query import QueryError


def test_pooled_depth_and_zeros(tmp_path):
    # Four units, two per arm, two technical libraries in unit 1.
    data = [
        np.array(x, dtype=t)
        for x, t in [
            ([0, 3], "u8"),
            ([[0, 5], [1, 5], [2, 10]], "u4"),
            ([[1, 0, 0]] * 5, "u4"),
            ([1], "u4"),
            ([50000, 50000, 200000, 100000, 100000], "u8"),
            ([[1, 0, 2, 0], [2, 2, 4, 0]], "u4"),
            ([[0, 2], [2, 3], [3, 4], [4, 5]], "u4"),
            (list(range(5)), "u4"),
            ([[0, 0, 1, 0, 0, 0]], "u4"),
            ([1, 1], "u4"),
            ([1], "u4"),
        ]
    ]
    (
        off,
        edges,
        records,
        flags,
        depth,
        groups,
        units,
        members,
        comparisons,
        buckets,
        category,
    ) = map(ptr, data)
    native = library("abundance", tmp_path)
    native.abundance.restype = None
    native.abundance(
        1,
        1,
        5,
        off,
        edges,
        records,
        flags,
        depth,
        2,
        groups,
        4,
        units,
        members,
        1,
        comparisons,
        buckets,
        category,
        ctypes.c_char_p(str(tmp_path).encode()),
    )

    def read(name):
        return np.fromfile(tmp_path / (name + "0.bin"), abundance.SCHEMAS[name])[0]

    p = read("abundance")
    assert p["mean_jpm"] == p["median_jpm"] == 75 and p["detected"] == 2
    x = read("abundance_changes")
    assert x["jpm_a"] == 75 and x["jpm_b"] == 0 and x["n_b"] == 2
    b = read("abundance_breadth")
    assert b["eligible_runs"] == 1 and b["peak_jpm"] == 50 and b["strong_groups"] == 1


def test_unselected_family_estimates(tmp_path):
    c = duckdb.connect()
    path = tmp_path / "map.parquet"
    c.execute(f"""copy (select * from (values (0,'chr1',10,100,'-'),(1,'chr1',20,100,'-'),(2,'chr1',30,100,'-'))
        as tmp(jid,chrom,lo,hi,strand)) to '{path}'""")
    cohort = pa.table(
        dict(
            family=["a"] * 8,
            cid=[1] * 4 + [2] * 4,
            uid=list(range(8)),
            arm=[1, 1, 0, 0] * 2,
            paired=[False] * 8,
            unit=["sample"] * 8,
            identity_key=list(range(8)),
        )
    )
    counts = pa.table(
        dict(
            uid=[0, 0, 0, 1, 2, 3, 4, 5],
            jid=[0, 1, 2, 0, 1, 1, 1, 1],
            reads=[5, 4, 1, 10, 10, 10, 10, 10],
        )
    )
    concordance.estimate(c, path, counts, cohort)
    assert c.sql("from acceptor_result").fetchall() == []
    q = c.sql(
        "select n_a,n_b,zero_b,delta from donor_result where jid=0 order by cid"
    ).fetchall()
    assert q == [(2, 2, 2, 0.75), (2, 0, 0, None)]


def test_direction_threshold_and_missing():
    effects = [
        dict(
            site="donor",
            label="disease",
            family="d",
            delta=x,
            review="related",
            detected=2,
            competing=2,
        )
        for x in (None, -0.05, 0, 0.049, 0.05)
    ]
    (family,) = findings.group_effects(effects)
    assert [family[k] for k in ("missing", "positive", "negative", "neutral")] == [
        1,
        1,
        1,
        2,
    ]


@pytest.mark.parametrize(
    "keys",
    [
        "chr1:1-2:+|chr2:3-4:-",
        "chr1:1-2000001:+",
        "chr1:1-2",
        "|".join(["chr1:1-2:+"] * 101),
    ],
)
def test_key_limits(keys):
    with pytest.raises(QueryError):
        serving.HighlightQuery(view="keys", keys=keys)


def test_intervals_only_for_matching_pairs():
    e = dict(n_a=9, n_b=9, delta=0.6, study="H")
    output = dict(
        families=[dict(family="hcc_tumor_normal", site="donor", effects=[e])],
        hcc_meta=[
            dict(site="donor", studies=[dict(n_pairs=8, study="H", delta=0.6, se=0.1)])
        ],
    )
    findings.paired_intervals(output)
    assert "ci_low" not in e
    output["hcc_meta"][0]["studies"][0]["n_pairs"] = 9
    findings.paired_intervals(output)
    assert e["ci_low"] == pytest.approx(0.3693996)
    assert e["ci_high"] == pytest.approx(0.8306004)


def test_weak_and_uncertain_counts():
    common = dict(site="acceptor", family="a", label="test", delta=0.6, competing=2)
    (f,) = findings.group_effects(
        [
            dict(common, review="related", detected=1),
            dict(common, review="uncertain", detected=4),
        ]
    )
    assert f["positive"] == 0 and f["uncertain"] == 1 and f["weak"] == 1
