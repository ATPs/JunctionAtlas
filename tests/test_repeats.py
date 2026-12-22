"""Serve topics: every study stays visible and each junction names its topics."""

import os

import duckdb
import pytest

from junctionatlas import JunctionAtlas, QueryError
from junctionatlas.analysis import repeats, serving


@pytest.fixture
def web(tmp_path):
    c = duckdb.connect()
    c.execute(f"""COPY (SELECT * FROM (VALUES
        ('loss_A','gene','A loss','A1 ALPHA',3,2,4,1,['X'],['X']),
        ('broad','treatment','Broad drug','',2,9,99,1,['X'],[]),
        ('quiet','disease','Quiet','',2,0,0,0,NULL,NULL))
        t(topic,kind,label,aliases,studies,genes,junctions,novel,top_genes,top_novel))
        TO '{tmp_path}/topics.parquet'""")
    c.execute(f"""COPY (SELECT 'loss_A' topic, i::INT AS position, 'S'||i study, (i+7)::INT cid, 1 sign,
        'case' case_label, 'control' control_label, 3 n_case, 4 n_control, '' review
        FROM range(3) r(i)) TO '{tmp_path}/topic_members.parquet'""")
    row = "('{}','chr1',{},900,'+',{},'donor',{},true,2,0,{},{},[0,2],[0.5,0.41234]::FLOAT[],'{}',{})"
    records = [
        row.format("loss_A", 100, "true", 1, 0.46, 0.01, "NPIPA1", "true"),
        row.format("loss_A", 200, "true", 2, 0.46, 0.01, "X", "false"),
        row.format("loss_A", 300, "false", 3, 0.40, 0.04, "X", "false"),
        row.format("loss_A", 400, "true", 4, 0.30, 0.15, "Y", "false"),
        row.format("broad", 200, "true", 1, 0.90, 0.001, "X", "false"),
    ]
    c.execute(f"""COPY (SELECT * FROM (VALUES {",".join(records)}) t(topic,chrom,lo,hi,strand,known,
        site,place,rising,agree,opposite,size,chance,positions,deltas,symbol,copies))
        TO '{tmp_path}/topic_junctions.parquet'""")
    return tmp_path


def topic(web, kind="", gene="", limit=50):
    return repeats.topic(duckdb.connect(), web, "loss_A", kind, gene, limit, serving._rows)


def test_one_row_per_gene_with_similar_copies_last(web):
    data = topic(web)
    assert [(r["symbol"], r["lo"], r["others"]) for r in data["rows"]] == [
        ("X", 200, 1), ("Y", 400, 0), ("NPIPA1", 100, 0)
    ]
    # The second study has no stored change. It stays in the row as a gap.
    assert data["rows"][0]["changes"] == [0.5, None, 0.412]
    assert [s["cid"] for s in data["studies"]] == ["7", "8", "9"]


def test_topic_filters(web):
    assert [r["lo"] for r in topic(web, gene="x")["rows"]] == [200, 300]
    assert [r["lo"] for r in topic(web, kind="novel")["rows"]] == [300]
    assert len(topic(web, limit=1)["rows"]) == 1


def test_unknown_topic_and_older_release(web, tmp_path_factory):
    empty = tmp_path_factory.mktemp("old")
    c = duckdb.connect()
    nothing = dict(definition=None, studies=[], rows=[])
    assert repeats.topic(c, web, "nope", "", "", 5, serving._rows) == nothing
    assert repeats.topic(c, empty, "loss_A", "", "", 5, serving._rows) == nothing
    assert repeats.index(c, empty, serving._rows) == dict(rows=[])
    assert repeats.junction(c, empty, ("chr1", 200, 900, "+"), serving._rows) == []
    assert repeats.best_topic(empty, "true") is None


def test_junction_lists_the_most_specific_topic_first(web):
    rows = repeats.junction(duckdb.connect(), web, ("chr1", 200, 900, "+"), serving._rows)
    assert [r["topic"] for r in rows] == ["loss_A", "broad"]
    assert rows[0]["text"] == (
        "A loss: used more in 2 of the topic's 3 studies, by 46 points on average. "
        "Chance alone explains about 1% of such findings."
    )


def test_start_here_uses_strict_topics_only(web):
    sql, paths = repeats.best_topic(web, "chrom=?")
    found = duckdb.connect().execute(f"SELECT lo, topic_hit.topic FROM ({sql}) ORDER BY lo", [*paths, "chr1"])
    # The gene with similar copies and the 15% chance rate are left out.
    assert found.fetchall() == [(200, "loss_A"), (300, "loss_A")]


def test_other_names_of_a_gene():
    c = duckdb.connect()
    c.execute("CREATE TABLE genes AS SELECT * FROM (VALUES ('g1','TARDBP'),('g2','MAX')) t(gene_id,symbol)")
    c.execute("CREATE TABLE aliases AS SELECT * FROM (VALUES ('g1','TDP-43'),('g1','CELL'),('g2','BHLHD4')) t(gene_id,alias)")
    for word in ("TDP43", "tdp-43", "TARDBP"):
        assert dict(repeats.spellings(c, word)) == {"tardbp": "TARDBP", "tdp43": "TDP-43"}
    assert repeats.spellings(c, "liver") == [] == repeats.spellings(c, "a")


@pytest.mark.parametrize("name", ["", "../secret", "a b", "x" * 65, None])
def test_topic_name_bounds(name):
    with pytest.raises(QueryError):
        serving.HighlightQuery(view="topic", topic=name)


def test_topic_tsv_names_each_study(web):
    payload = dict(
        view="topic", scope="global", analysis="atlas3", reference="r", snapshot="s",
        rare_model="m", **topic(web),
    )
    text = serving.to_tsv(payload)
    assert serving.to_tsv(payload) == text
    assert isinstance(payload["rows"][0]["changes"], list)
    header, first = text.splitlines()[:2]
    row = dict(zip(header.split("\t"), first.split("\t")))
    assert row["changes"] == "S0=+0.500;S1=NA;S2=+0.412" and row["symbol"] == "X"

    index_payload = dict(
        view="topics", scope="global", analysis="atlas3", reference="r", snapshot="s",
        rare_model="m", **repeats.index(duckdb.connect(), web, serving._rows),
    )
    index_text = serving.to_tsv(index_payload)
    assert serving.to_tsv(index_payload) == index_text
    assert [row["top_genes"] for row in index_payload["rows"]] == [None, ["X"], ["X"]]


@pytest.mark.skipif(
    not os.environ.get("JA_SNAPSHOT_TEST_CONFIG"), reason="requires a release catalog"
)
@pytest.mark.parametrize(
    "name,genes",
    [
        # Targets reported before this analysis. Only TDP-43 was seen while choosing the rules.
        ("loss_TARDBP", {"STMN2", "UNC13A", "POLDIP3", "KCNQ2", "HDGFL2"}),
        ("loss_PTBP1", {"TPM1", "TPM2", "PDLIM5", "RTN4", "PKM"}),
        ("splicing_factor_mutant", {"MAP3K7", "TMEM14C"}),
        ("dm1", {"NUMA1", "SPAG9"}),
    ],
)
def test_topics_recover_published_targets(name, genes):
    atlas = JunctionAtlas.from_config(os.environ["JA_SNAPSHOT_TEST_CONFIG"])
    data = atlas.highlights("topic", topic=name, limit=250)
    if not data["definition"]:
        pytest.skip("this release has no topics")
    missing = {g for g in genes if not atlas.highlights("topic", topic=name, q=g)["rows"]}
    assert not missing
    assert all(len(r["changes"]) == len(data["studies"]) for r in data["rows"])
