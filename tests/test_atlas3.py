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
    assert (
        p["specificity"] == 0.25
        and p["other_eligible"] == 2
        and p["other_detected"] == 0
        and p["contrast_cid"] == 0
    )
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


def test_family_scores_follow_documented_rules(tmp_path):
    from junctionatlas.analysis import ranking3

    (tmp_path / "web/families").mkdir(parents=True)
    c = duckdb.connect()
    c.execute(f"""copy (select * from (values
        (1, 'related', 'f', 'Related'), (2, 'related', 'f', 'Related'), (3, 'related', 'f', 'Related'),
        (4, 'uncertain', 'f', 'Related'), (5, 'uncertain', 'f', 'Related'),
        (6, 'exact', 'g', 'Matched'), (7, 'exact', 'g', 'Matched'))
        t(cid, review, family, label)) to '{tmp_path}/families.parquet'""")
    good = "8, 8, 4, 4"
    c.execute(f"""copy (select * from (values
        -- two qualifying studies, one missing estimate, an opposing uncertain design
        (1, 'donor', 1, {good}, 0.3), (1, 'donor', 2, {good}, 0.3), (1, 'donor', 3, 0, 0, 0, 0, null),
        (1, 'donor', 4, {good}, -0.5),
        -- a weak opposite change still penalizes the score
        (2, 'donor', 1, {good}, 0.3), (2, 'donor', 2, {good}, 0.3), (2, 'donor', 3, 8, 8, 1, 4, -0.06),
        -- opposing studies tie; uncertain designs cannot break the tie
        (3, 'donor', 1, {good}, 0.3), (3, 'donor', 2, {good}, -0.3), (3, 'donor', 3, 0, 0, 0, 0, null),
        (3, 'donor', 4, {good}, 0.3), (3, 'donor', 5, {good}, 0.3),
        -- uncertain designs alone earn no credit
        (4, 'acceptor', 4, {good}, 0.5), (4, 'acceptor', 5, {good}, 0.5),
        (4, 'acceptor', 1, 0, 0, 0, 0, null), (4, 'acceptor', 2, 0, 0, 0, 0, null),
        (4, 'acceptor', 3, 0, 0, 0, 0, null),
        -- a small matched change ranks above every related score
        (5, 'donor', 6, 2, 2, 2, 2, 0.1), (5, 'donor', 7, 2, 2, 2, 2, 0.1))
        t(jid, site, cid, n_a, n_b, detected, competing, delta))
        to '{tmp_path}/web/families/chrT.parquet'""")
    ranking3.family_scores(c, tmp_path, "chrT")
    scores = dict(c.execute("select jid, score from scores").fetchall())
    assert set(scores) == {1, 2, 5}
    assert scores[1] == pytest.approx(50 * 2 / 3)
    assert scores[2] == pytest.approx(50 * 2 / 3 * (1 - 1 / 3))
    assert scores[5] == pytest.approx(50 + 50 * 2 * (2 / 8) * (0.1 / 0.3) / 2)
    assert scores[5] > 50 >= max(scores[1], scores[2])


def test_stage_checkpoints_track_partition_inputs(tmp_path):
    # Reusing abundance or family outputs after a re-ingest or a renumbered
    # junction index would silently attach counts to the wrong junction IDs.
    (tmp_path / "base/chrT").mkdir(parents=True)
    (tmp_path / "numeric/chrT").mkdir(parents=True)
    ingest = tmp_path / "base/chrT/ingest.json"
    junctions = tmp_path / "numeric/chrT/junctions.parquet"
    ingest.write_text('{"junctions": 2}')
    junctions.write_bytes(b"jid order 0 1")
    first = abundance.partition_inputs(tmp_path, "chrT")
    ingest.write_text('{"junctions": 3}')
    second = abundance.partition_inputs(tmp_path, "chrT")
    junctions.write_bytes(b"jid order 1 0")
    third = abundance.partition_inputs(tmp_path, "chrT")
    assert len({tuple(first), tuple(second), tuple(third)}) == 3


def test_discovery_index_is_exact_for_every_order(tmp_path):
    # Heavily tied metrics, null effects and spike-in controls across two partitions.
    from junctionatlas.analysis import ranking3

    parent = tmp_path / "parent"
    (parent / "web").mkdir(parents=True)
    c = duckdb.connect()
    region = """select i::uinteger jid, {chrom} chrom, (1000 + i)::uinteger lo, (2000 + i)::uinteger hi,
        if(i % 2 = 0, '+', '-') strand, 'donor' site, (i % 7)::integer cid,
        i % 3 = 0 known, ['Trace', 'Supported', 'Exploratory', 'Adjusted'][1 + i % 4] tier,
        (i % 5)::float rank_score, (i % 4 * 25)::float rare_score, (i % 6 * 10)::float repeat_score,
        (i % 3)::uinteger n4, (i % 11)::bigint reads,
        if(i % 4 < 2, null, (i % 2) * 1.0) delta, if(i % 4 = 3, 0.01, null) adjusted,
        if(i % 5 = 0, null, 1.0) peak_usage, (i % 2)::integer replicated_studies,
        (i % 4)::integer studies from range(4000) t(i)"""
    (tmp_path / "web/region").mkdir(parents=True)
    # A genomic unplaced contig shares the other partition with spike-in controls.
    other = "['SIRV1', 'ERCC-00002', 'chrUn_KI270742v1'][1 + i % 3]"
    for part, chrom in [("chrT", "'chrT'"), ("other", other)]:
        c.execute(
            f"copy ({region.format(chrom=chrom)}) to '{tmp_path}/web/region/{part}.parquet'"
        )
    c.execute(f"""copy (from '{tmp_path}/web/region/other.parquet' limit 5)
        to '{parent}/web/discover.parquet'""")
    for part in ("chrT", "other"):
        ranking3.picks(c, tmp_path, parent, part)
    ranking3.discovery(c, tmp_path, parent)
    index = f"'{tmp_path}/web/discover.parquet'"
    everything = f"'{tmp_path}/web/region/*.parquet'"
    assert not c.execute(
        f"select count(*) from {index} where {serving.CONTROL_FILTER}"
    ).fetchone()[0]
    for order in serving.orders(()).values():
        for known in (True, False):
            for tier in ("", *serving.TIERS):
                where = f"known={known} and ('{tier}'='' or tier='{tier}')"
                q = f"select chrom,lo,hi,strand from {{}} where {where} and not {serving.CONTROL_FILTER} order by {order} limit 250"
                assert (
                    c.execute(q.format(index)).fetchall()
                    == c.execute(q.format(everything)).fetchall()
                ), (order, known, tier)


def test_calibrated_rare_evidence(tmp_path, monkeypatch):
    from junctionatlas.analysis import rare

    db = duckdb.connect(config={"threads": 2})
    monkeypatch.setattr(rare, "PARTS", ["chrT"])
    for folder in ["web/region", "web/abundance", "registry"]:
        (tmp_path / folder).mkdir(parents=True)
    db.execute(f"""copy (select gid,'SRA' dataset,if(gid=2,'B','A') study from range(1,4) t(gid))
        to '{tmp_path}/registry/groups.parquet'""")
    db.execute(f"""copy (select 3 gid, 'CLIP' assay) to '{tmp_path}/assays.parquet'""")
    db.execute(f"""copy (select jid,if(jid=5,'chrM','chrT') chrom,false known,12 n4,2 studies,
         15 structure_score,'X' symbol,2 replicated_studies from range(1,6) t(jid))
         to '{tmp_path}/web/region/chrT.parquet'""")
    db.execute(f"""copy (select * from (values (1,1,10,10,1.),(2,1,10,10,1.),(3,2,10,10,1.),
           (4,3,10,10,1.),(5,1,10,10,1.),(1,3,10,10,1.)) x(jid,gid,detected,eligible,specificity))
           to '{tmp_path}/web/abundance/chrT.parquet'""")
    assert rare.candidates(db, tmp_path, tmp_path, "chrT") == 4
    rare.calibrate(db, tmp_path)
    rows = db.sql(
        f"select gid,rare_score,raw_score from '{tmp_path}/rare_rank/chrT.parquet' order by jid"
    ).fetchall()
    assert rows[0][0] == 1
    assert rows[0][1] == rows[2][1] > rows[1][1]
    assert rows[3][1] < rows[3][2]
    assert rows[3][2] == pytest.approx(rows[0][2] * 0.35, abs=0.0001)


def test_mitochondrial_detail_and_snapshot(tmp_path):
    c = duckdb.connect()
    folder = tmp_path / "web/region"
    folder.mkdir(parents=True)
    data = dict(
        chrom="chrM",
        lo=49,
        hi=639,
        strand="+",
        tier="Split read",
        badges="Mitochondrial",
        reads=100,
        rank_score=0,
        rare_score=0,
        repeat_score=0,
    )
    item = pa.table({k: [data.get(k)] for k in serving.UPDATED_COLUMNS["detail"]})
    c.register("split", item)
    c.execute(f"copy split to '{folder}/other.parquet'")
    manifest = dict(
        analysis="atlas3",
        reference="GRCh38",
        snapshot="atlas3.4",
        rare_model="concentration-v2",
    )
    for view in ["detail", "effects", "profiles"]:
        q = serving.HighlightQuery(view=view, key="chrM:49-639:+")
        out = serving.response(q, serving.load(c, tmp_path, q, manifest), manifest)
        if view == "detail":
            assert out["rows"][0]["reads"] == 100 and out["rows"][0]["known"] is None
            assert out["competitors"] == out["profiles"] == out["effects"] == []
            assert "atlas3.4" in serving.to_tsv(out)
        else:
            assert out["rows"] == []
    q = serving.HighlightQuery(
        view="region", chrom="chrM", lo=1, hi=16569, kind="novel"
    )
    assert serving.load(c, tmp_path, q, manifest)["rows"] == []


@pytest.mark.parametrize("known", [True, False])
def test_detail_retains_strongest_adjusted_comparison(tmp_path, monkeypatch, known):
    c = duckdb.connect(config={"threads": 2})

    def write(name, fields, data):
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        c.register("fixture", pa.table({k: [r.get(k) for r in data] for k in fields}))
        c.execute("COPY fixture TO ? (FORMAT PARQUET)", [str(path)])
        c.unregister("fixture")

    coords = dict(chrom="chr1", lo=100, hi=200, strand="+")
    row = dict(coords, jid=1, known=known, n1=10, n4=8, studies=1)
    write("web/region/chr1.parquet", serving.ATLAS3_SUMMARY + ("jid",), [row])
    base = dict(
        coords,
        method="paired",
        site="cassette",
        n_a=20,
        n_b=20,
        study="STUDY",
        arm_a="Treated",
        arm_b="Control",
        p=1e-4,
    )
    write(
        "web/effects/chr1.parquet",
        serving.ATLAS3_COLUMNS["effects"],
        [
            dict(base, cid=1, method="descriptive", delta=0.8, p=None, adjusted=None),
            dict(base, cid=2, delta=0.6, adjusted=0.02),
            dict(base, cid=3, delta=-0.2, adjusted=0.002),
        ],
    )
    write("comparisons.parquet", ("cid", "unit"), [dict(cid=3, unit="donor")])
    monkeypatch.setattr(
        findings,
        "load",
        lambda *_: dict(
            abundance=[],
            abundance_changes=[],
            families=[],
            protein=[],
        ),
    )

    key = "chr1:100-200:+"
    manifest = dict(analysis="atlas3")
    detail = serving.load(
        c, tmp_path, serving.HighlightQuery(view="detail", key=key, limit=1), manifest
    )
    (lead,) = detail["effects"]
    assert lead["cid"] == "3" and lead["unit"] == "donor"
    first = detail["findings"][0]
    assert (first["kind"], first["cid"], first["site"]) == (
        "differential",
        "3",
        "cassette",
    )
    assert "-20.0 percentage points in cassette inclusion" in first["text"]
    assert "20 covered donor pairs, BH-adjusted P = 0.002" in first["text"]
    assert "Small covered cohort" in first["text"]

    all_detail = serving.load(
        c, tmp_path, serving.HighlightQuery(view="detail", key=key), manifest
    )
    assert [row["cid"] for row in all_detail["effects"]] == ["3", "2", "1"]
    effect_query = serving.HighlightQuery(view="effects", key=key, limit=1)
    assert serving.load(c, tmp_path, effect_query, manifest)["rows"][0]["cid"] == "1"


def test_novel_findings_prefer_exact_observations_and_group_detection():
    summary = dict(
        known=False,
        n1=5,
        n4=3,
        studies=1,
        repeat_score=12,
        finding="Related · Drug response · 2/3 acceptor decreases",
    )
    group = dict(
        study="SRP1",
        label="treated",
        detected=3,
        eligible=4,
        other_label="untreated",
        other_detected=0,
        other_eligible=5,
        mean_jpm=1.2,
    )
    detail = dict(
        context=[dict(long_read_model_count=1)],
        functional=[],
        abundance=[group],
        abundance_changes=[],
        profiles=[],
        protein=[dict(prediction_count=1, protein_label="Predicted stop")],
        families=[
            dict(
                label="Drug response", site="acceptor", review="related", family="drug"
            )
        ],
    )
    results = findings.prioritize(summary, detail, None)
    assert [f["kind"] for f in results] == ["long_read", "related", "rare"]
    assert "model contains this exact stranded junction" in results[0]["text"]
    assert (
        results[1]["family"] == "drug"
        and "decreased in 2/3 studies" in results[1]["text"]
    )
    assert "3/4 eligible units detected versus 0/5" in results[2]["text"]

    detail["abundance"] = []
    detail["context"] = []
    summary.update(repeat_score=0, n4=1)
    results = findings.prioritize(summary, detail, None)
    assert [f["kind"] for f in results] == ["support", "protein"]
    assert "Sparse support" in results[0]["text"]


def test_refresh_sparse_ids_and_orientation():
    from junctionatlas.analysis.refresh import select

    groups = np.array([[100], [4], [7], [901]], dtype="u4")
    contrasts = np.array([[2, 1, 3], [900, 3, 2]], dtype="u4")
    selected, tests = select(groups, contrasts, dict(cid=[900], gid=[7, 901]))
    assert selected.tolist() == [[7], [901]]
    assert tests.tolist() == [[900, 1, 0]]
    with pytest.raises(ValueError):
        select(groups, contrasts, dict(cid=[900], gid=[901]))
