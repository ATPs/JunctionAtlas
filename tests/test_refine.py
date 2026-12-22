"""Headline differences need three samples per group, and filters search every junction."""

import duckdb
import pytest

from junctionatlas import QueryError
from junctionatlas.analysis import refine, serving

COLUMNS = serving.UPDATED_COLUMNS["region"]
TYPES = {
    **dict.fromkeys(("chrom", "strand", "symbol", "badges", "method", "study", "site"), "varchar"),
    **dict.fromkeys(("arm_a", "arm_b", "finding", "tier", "peak_label", "motif"), "varchar"),
    **dict.fromkeys(("rare_study", "rare_group", "rare_assay", "site_class"), "varchar"),
    "known": "boolean",
    **dict.fromkeys(("lo", "hi", "n_a", "n_b", "cid", "n4", "rare_units"), "integer"),
}
BASE = dict(
    chrom="chr1", hi=900, strand="+", known=False, badges="Exploratory,Unannotated", n4=9,
    symbol="GENE", tier="Exploratory", usage_score=5, structure_score=5, replication_score=5,
    support_score=5, effect_score=15, rank_score=35, rare_score=0, repeat_score=0, reads=9,
    peak_label="S9 · brain · donor", peak_usage=1, site="acceptor", cid=1, arm_a="x", arm_b="y",
    delta=1.0, n_a=1, n_b=1, method="descriptive", study="S1", finding="",
)


def write_region(c, path, records):
    c.execute("create or replace table t (jid uinteger," + ",".join(
        f'"{n}" {TYPES.get(n, "double")}' for n in COLUMNS) + ")")
    for i, record in enumerate(records):
        row = {**BASE, "lo": 100 + i, **record}
        c.execute(f"insert into t values ({','.join('?' * (len(COLUMNS) + 1))})",
                  [i, *(row.get(n) for n in COLUMNS)])
    path.parent.mkdir(parents=True, exist_ok=True)
    c.execute(f"copy t to '{path}' (format parquet)")


@pytest.fixture
def refined(tmp_path):
    root, parent = tmp_path / "new", tmp_path / "old"
    c = duckdb.connect()
    write_region(c, parent / "web/region/chr1.parquet", [
        {},                                                         # 0: a supported one exists
        {},                                                         # 1: only thin differences
        dict(n4=1, badges="Exploratory,Trace,Unannotated"),         # 2: thin and barely seen
        dict(delta=0.4, n_a=3, n_b=8, cid=2),                       # 3: already supported
        dict(tier="Adjusted", badges="Differential", adjusted=0.01, n_a=2, n_b=2),  # 4: tested
        dict(delta=None, cid=None, arm_a=None, tier="Supported", badges="", n_a=None, n_b=None),
        dict(delta=None, cid=None, arm_a=None, tier="Trace", badges="Trace", n_a=None, n_b=None),
    ])
    for folder in ("numeric/chr1", "registry", "web/profiles"):
        (root / folder).mkdir(parents=True)
    c.execute(f"""copy (select * from (values
        (0,0,1,1,1,1.0,0.0),(0,0,2,3,3,0.7,0.1),(0,1,3,20,20,0.1,0.6),(0,1,2,3,3,0.02,0.0),
        (1,0,1,1,1,1.0,0.0),(1,0,2,3,3,0.04,0.0),(2,0,1,2,9,1.0,0.0),(3,0,3,9,9,0.9,0.0),
        (4,0,3,9,9,0.9,0.0)) t(jid,site,cid,n_a,n_b,usage_a,usage_b)
        cross join (select null::double p,null::double se))
        to '{root}/numeric/chr1/donor_effects.parquet'""")
    c.execute(f"""copy (select cid,'S'||cid study,'case'||cid label_a,'control' label_b,'independent' "method"
        from range(1,4) t(cid)) to '{root}/registry/comparisons.parquet'""")
    c.execute(f"copy (select 1::int cid,0::usmallint bin,1.0 adjusted) to '{root}/adjustment.parquet'")
    c.execute(f"""copy (select 'chr1' chrom,100+i lo,900 hi,'+' strand,'S9' study,'brain' label,
        'donor' site,7+i covered from range(7) t(i)) to '{root}/web/profiles/chr1.parquet'""")
    with refine._connect(tmp_path / "scratch", 2, "1GB") as r:
        assert refine.headlines(r, root, parent, "chr1") == 7
        refine.search_index(r, root)
    rows = serving.rows(c, f"select * from '{root}/web/region/chr1.parquet' order by jid")
    return root, rows


def test_supported_differences_replace_thin_ones(refined):
    _, rows = refined
    first = rows[0]
    # 60 points with 3 samples per group score below 50 points with 20 per group.
    assert (first["cid"], first["site"], first["n_a"], first["study"]) == (3, "acceptor", 20, "S3")
    assert first["delta"] == pytest.approx(-0.5) and first["tier"] == "Exploratory"
    assert first["effect_score"] == pytest.approx(25 * 0.68 * 0.5 * (20 / 25) ** 0.5, abs=0.001)
    assert first["rank_score"] == pytest.approx(20 + first["effect_score"], abs=0.001)


def test_junctions_without_a_supported_difference_say_so(refined):
    _, rows = refined
    for row, tier in ((rows[1], "Supported"), (rows[2], "Trace")):
        assert row["delta"] is row["cid"] is row["arm_a"] is row["method"] is None
        assert (row["tier"], row["effect_score"], row["rank_score"]) == (tier, 0, 20)
        assert "Few samples" in row["badges"] and "Exploratory" not in row["badges"]
        assert row["site"] == "donor"  # The site of the peak.


def test_other_junctions_keep_their_evidence(refined):
    _, rows = refined
    assert (rows[3]["cid"], rows[3]["delta"], rows[3]["rank_score"]) == (2, 0.4, 35)
    assert (rows[4]["tier"], rows[4]["n_a"], rows[4]["badges"]) == ("Adjusted", 2, "Differential")
    assert rows[5]["badges"] == "" and rows[5]["rank_score"] == 35
    assert [r["peak_units"] for r in rows] == [7, 8, 9, 10, 11, 12, 13]


MANIFEST = dict(analysis="atlas3", rare_model="m", headline_model="h")


def discover(root, **filters):
    q = serving.HighlightQuery(view="discover", limit=250, **filters)
    return serving.load(duckdb.connect(), root, q, MANIFEST)


def test_filters_search_all_junctions_with_evidence(refined):
    root, _ = refined
    # Junction 106 has very few reads and no other evidence, so the index leaves it out.
    found = lambda **f: sorted(r["lo"] for r in discover(root, **f)["rows"])
    assert found(genes="gene, OTHER") == [100, 101, 102, 103, 104, 105]
    assert found(genes="other") == []
    assert found(group="CASE3 control") == [100]
    assert found(group="brain", min_group="9") == [100]
    assert found(badge="Few samples", kind="novel") == [101, 102]
    assert discover(root, genes="gene")["complete"] is True


def test_usage_ties_go_to_the_better_covered_peak(refined):
    root, _ = refined
    assert [r["lo"] for r in discover(root, genes="gene", order="usage")["rows"]] == [105, 104, 103, 102, 101, 100]


@pytest.mark.parametrize(
    "bad",
    [dict(genes="A'; drop"), dict(genes=" ".join(f"G{i}" for i in range(201))), dict(group="x" * 97),
     dict(min_group="0"), dict(min_group="-1"), dict(min_group="many")],
)
def test_filter_bounds(bad):
    with pytest.raises(QueryError):
        serving.HighlightQuery(view="discover", **bad)


def test_older_release_refuses_whole_genome_filters(refined):
    root, _ = refined
    (root / "web/search.parquet").unlink()
    with pytest.raises(QueryError, match="cannot filter"):
        discover(root, genes="gene")
