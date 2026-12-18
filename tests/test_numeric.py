"""Synthetic read and usage checks against the compiled analysis kernels."""

import ctypes as ct
import math
import shutil

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("pyarrow")

from junctionatlas.analysis.ingest import library, ptr  # noqa: E402
from junctionatlas.analysis.reduce import SCHEMA, SUPPORT, array, pack  # noqa: E402


@pytest.fixture(scope="module")
def kernels(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("native numerical tests require an OpenMP-enabled g++")
    scratch = tmp_path_factory.mktemp("native")
    scatter = library("scatter", scratch)
    reduce = library("reduce", scratch)
    reduce.support.restype = None
    reduce.reduce_sites.restype = None
    return scatter, reduce


def test_scatter_checks_edges_and_source_slice_bounds(kernels):
    scatter, _ = kernels
    index = array([2, 0, 1])
    runs = array([4, 0, 8])
    cursors = np.array([0, 1], dtype=np.uint64)
    limits = np.array([1, 3], dtype=np.uint64)
    output = np.full((3, 2), 999, dtype=np.uint32)

    def scatter_batch(ids, rail_ids, reads):
        ids, rail_ids, reads = map(array, (ids, rail_ids, reads))
        return scatter.scatter(
            len(ids),
            ptr(ids),
            ptr(rail_ids),
            ptr(reads),
            100,
            len(index),
            ptr(index),
            len(runs),
            ptr(runs),
            ptr(cursors),
            ptr(limits),
            ptr(output),
        )

    assert scatter_batch([100, 102, 100], [2, 0, 0], [13, 1, 20]) == 0
    assert output.tolist() == [[3, 1], [7, 13], [3, 20]]
    assert cursors.tolist() == limits.tolist()
    assert scatter_batch([102], [0], [1]) == 2
    for sid, rid, reads in [
        (99, 0, 1),
        (101, 0, 1),
        (103, 0, 1),
        (100, 1, 1),
        (100, 3, 1),
        (100, 0, 0),
    ]:
        assert scatter_batch([sid], [rid], [reads]) == 1
    assert output.tolist() == [[3, 1], [7, 13], [3, 20]]


def edge_list(junctions):
    edges = []
    offsets = [0]
    for junction in junctions:
        edges.extend((run, count) for run, count in enumerate(junction) if count)
        offsets.append(len(edges))
    return np.array(offsets, dtype=np.uint64), array(edges)


def compute_support(reduce, junctions, records):
    offsets, edges = edge_list(junctions)
    record_array = array(records)
    support = np.empty(len(junctions), dtype=SUPPORT)
    reduce.support(
        2,
        len(junctions),
        len(records),
        ptr(offsets),
        ptr(edges),
        ptr(record_array),
        ptr(support),
    )
    return offsets, edges, support


def test_support_thresholds_and_identity_counts(kernels):
    _, reduce = kernels
    records = [(1, 1, 1), (1, 1, 1), (1, 2, 1), (2, 3, 2), (2, 0, 0), (3, 4, 3)]
    counts = [[20, 10, 4, 4, 2, 1], [0, 0, 0, 20, 4, 0], [0] * 6]
    _, _, support = compute_support(reduce, counts, records)
    assert support.tolist() == [
        (41, 5, 4, 2, 1, 3, 2, 2, 1),
        (24, 2, 2, 1, 1, 1, 1, 1, 0),
        (0,) * 9,
    ]


def reduce_sites(
    tmp_path, reduce, counts, groups, units, members, contrasts, pairs, sites, role=0
):
    nr = len(counts[0])
    offsets, edges, support = compute_support(reduce, counts, [(0, 0, 0)] * nr)
    known = array([1] * len(counts))
    starts = array([0, *np.cumsum([len(site) for site in sites])])
    ids = array([jid for site in sites for jid in site])
    groups, units, members, contrasts, pairs = map(
        array, (groups, units, members, contrasts, pairs)
    )
    reduce.reduce_sites(
        2,
        nr,
        ptr(offsets),
        ptr(edges),
        ptr(support),
        ptr(known),
        len(groups),
        ptr(groups),
        len(units),
        ptr(units),
        ptr(members),
        len(contrasts),
        ptr(contrasts),
        ptr(pairs),
        len(sites),
        ptr(starts),
        ptr(ids),
        role,
        ct.c_char_p(bytes(tmp_path)),
    )
    results = {}
    for name, dtype in SCHEMA.items():
        results[name] = np.concatenate(
            [
                np.fromfile(tmp_path / f"{name}{thread}.bin", dtype=dtype)
                for thread in range(2)
            ]
        )
    return results


def test_usage_pools_technical_reads_and_excludes_uncovered_donors(tmp_path, kernels):
    _, reduce = kernels
    focal = [8, 0, 0, 8, 4, 0, 1, 2, 10]
    alternative = [2, 10, 10, 2, 0, 10, 9, 8, 0]
    second_site = [0, 0, 3, 0, 0, 0, 0, 0, 0]
    groups = [(10, 0, 4, 1), (20, 4, 8, 1)]
    units = [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9)]
    members = list(range(len(focal)))
    contrasts = [(30, 0, 1, 1, 0, 4), (31, 0, 1, 2, 4, 4)]
    pairs = [(0, 4), (1, 5), (2, 6), (3, 7)]
    counts = [focal, alternative, focal, second_site]
    table = reduce_sites(
        tmp_path,
        reduce,
        counts,
        groups,
        units,
        members,
        contrasts,
        pairs,
        [[0, 1], [2, 3]],
    )
    site = table["sites"][table["sites"]["jid"] == 0][0]
    assert (site["degree"], site["supported"], site["covered"], site["profiled"]) == (
        2,
        2,
        8,
        1,
    )
    no_competition = table["sites"][table["sites"]["jid"] == 2][0]
    assert no_competition["supported"] == 1 and no_competition["profiled"] == 0

    (profile,) = table["profiles"][
        (table["profiles"]["jid"] == 0) & (table["profiles"]["gid"] == 10)
    ]
    assert tuple(
        profile[n] for n in ("eligible", "covered", "detected", "conditional")
    ) == (4, 3, 3, 2)
    assert (profile["reads"], profile["depth"]) == (16, 40)
    assert [profile[n] for n in ("mean", "median", "q1", "q3")] == pytest.approx(
        [0.4, 0.4, 0.2, 0.6]
    )
    (alt,) = table["profiles"][
        (table["profiles"]["jid"] == 1) & (table["profiles"]["gid"] == 10)
    ]
    assert alt["mean"] == pytest.approx(0.6)
    assert alt["reads"] == 24

    effects = table["effects"][table["effects"]["jid"] == 0]
    by_comparison = {row["cid"]: row for row in effects}
    paired, independent = by_comparison[30], by_comparison[31]
    assert (paired["n_a"], paired["n_b"], paired["positive"]) == (3, 3, 2)
    assert [paired["usage_a"], paired["usage_b"]] == pytest.approx([0.4, 0.1])
    assert (independent["n_a"], independent["n_b"]) == (3, 4)
    assert [independent["usage_a"], independent["usage_b"]] == pytest.approx(
        [0.4, 0.325]
    )


def test_paired_and_independent_test_scales(tmp_path, kernels):
    _, reduce = kernels
    size = 40
    total = 2 * size
    groups = [(10, 0, size, 1), (20, size, total, 1)]
    units = [(i, i + 1) for i in range(total)]
    pairs = [(i, i + size) for i in range(size)]
    contrasts = [(30, 0, 1, 1, 0, size), (31, 0, 1, 2, size, size)]
    focal = [8] * size + [2] * size
    alternative = [2] * size + [8] * size
    result = reduce_sites(
        tmp_path,
        reduce,
        [focal, alternative],
        groups,
        units,
        list(range(total)),
        contrasts,
        pairs,
        [[0, 1]],
    )
    scales = {30: 4 / size, 31: 2 / size}
    for row in result["effects"][result["effects"]["jid"] == 0]:
        scale = scales.pop(row["cid"])
        p = 2 * math.exp(-2 * 0.6**2 / scale)
        half_width = math.sqrt(scale * math.log(40) / 2)
        assert row["p"] == pytest.approx(p)
        assert [row["ci_low"], row["ci_high"]] == pytest.approx(
            [0.6 - half_width, min(1, 0.6 + half_width)]
        )
    assert not scales


def test_cassette_uses_two_inclusion_arms_and_scaled_depth(tmp_path, kernels):
    _, reduce = kernels
    skip = [10, 0, 3, 3]
    left = [0, 10, 7, 8]
    right = [0, 10, 7, 0]
    result = reduce_sites(
        tmp_path,
        reduce,
        [skip, left, right],
        [(10, 0, 4, 1)],
        [(i, i + 1) for i in range(4)],
        list(range(4)),
        [],
        [],
        [[0, 1, 2]],
        role=2,
    )
    (row,) = result["profiles"]
    assert row["jid"] == 0 and row["site"] == 2
    assert tuple(
        row[n] for n in ("eligible", "covered", "detected", "conditional")
    ) == (4, 3, 3, 2)
    assert (row["reads"], row["depth"]) == (34, 60)
    assert [row[n] for n in ("mean", "median", "q1", "q3")] == pytest.approx(
        [1.7 / 3, 0.7, 0.35, 0.85]
    )


def test_pack_preserves_native_rows_in_parquet(tmp_path, kernels):
    import pyarrow.parquet as pq

    _, reduce = kernels
    counts = [[10, 10, 10], [10, 10, 10]]
    result = reduce_sites(
        tmp_path,
        reduce,
        counts,
        [(10, 0, 3, 1)],
        [(0, 1), (1, 2), (2, 3)],
        [0, 1, 2],
        [],
        [],
        [[0, 1]],
    )
    for name, dtype in SCHEMA.items():
        dest = tmp_path / f"{name}.parquet"
        assert pack(tmp_path, name, dtype, 2, dest) == len(result[name])
        records = pq.read_table(dest).to_pylist()
        assert records == [dict(zip(dtype.names, row)) for row in result[name].tolist()]


def test_duplicate_observation_rejected(kernels):
    _, native = kernels
    native.support.restype = ct.c_int
    offsets = np.array([0, 2], dtype=np.uint64)
    edges = array([(0, 11), (0, 2)])
    records = array([(1, 1, 1)])
    support = np.empty(1, SUPPORT)
    assert native.support(1, 1, 1, ptr(offsets), ptr(edges), ptr(records), ptr(support)) == 1
