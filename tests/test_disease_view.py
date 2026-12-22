"""Serve disease pages: tissues stay apart and little change is told from too few reads."""

import duckdb
import pytest

from junctionatlas import QueryError
from junctionatlas.analysis import disease_view, serving, start


@pytest.fixture
def web(tmp_path):
    c = duckdb.connect()
    c.execute(f"""COPY (SELECT * FROM (VALUES
        ('pso','Psoriasis','Skin','tissue',3,30,20,100,3,4,1),
        ('pso','Psoriasis','Blood','tissue',2,9,8,50,0,0,0),
        ('als','ALS','Brain','tissue',2,9,8,50,0,0,0))
        t(disease,label,"group",material,studies,n_case,n_control,tested,genes,junctions,novel))
        TO '{tmp_path}/disease_groups.parquet'""")
    c.execute(f"""COPY (SELECT 'pso' disease, 'Skin' "group", i::INT AS position, 'S'||i study, (i+7)::INT cid,
        1 sign, 'lesion' case_label, 'normal' control_label, NULL::VARCHAR "only", 10 n_case, 7 n_control,
        'people' counted, NULL::VARCHAR note, 'Title '||i title FROM range(3) r(i)
        UNION ALL SELECT 'pso',NULL,NULL,'S9',NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,'Treated patients','T')
        TO '{tmp_path}/disease_studies.parquet'""")
    row = """('pso','Skin','chr1',{lo},900,'+',{known},'donor',{place},{mean},0.01,0.02,2,2,0,{mean},[0,2],
        [0.5,0.012]::FLOAT[],[10,9],[7,6],'{symbol}',{copies},{rearranged},{gtex},'5-900')"""
    base = dict(known="true", mean=0.25, copies="false", rearranged="false", gtex=0.9)
    records = [
        row.format(**{**base, **r})
        for r in (
            dict(lo=100, place=1, symbol="IGHG1", rearranged="true"),
            dict(lo=200, place=2, symbol="X"),
            dict(lo=300, place=3, symbol="X", known="false", gtex=0.001),
            dict(lo=400, place=4, symbol="Y", mean=-0.25),
        )
    ]
    c.execute(f"""COPY (SELECT * FROM (VALUES {",".join(records)}) t(disease,"group",chrom,lo,hi,strand,known,
        site,place,mean,error,chance,covered,agree,opposite,without_one,positions,deltas,n_case,n_control,
        symbol,copies,rearranged,gtex,partner)) TO '{tmp_path}/disease_junctions.parquet'""")
    c.execute(f"""COPY (SELECT * FROM (VALUES
        ('chr1',200,900,'+','als','ALS','Brain','tissue',2,'donor',0.9,2,2,0,false),
        ('chr1',200,900,'+','pso','Psoriasis','Skin','tissue',3,'donor',0.25,2,2,0,true),
        ('chr1',200,900,'+','pso','Psoriasis','Blood','tissue',2,'donor',0.001,2,0,0,false))
        t(chrom,lo,hi,strand,disease,label,"group",material,studies,site,mean,covered,agree,opposite,listed))
        TO '{tmp_path}/disease_elsewhere.parquet'""")
    return tmp_path


def page(web, group="", kind="", gene="", rare=False, limit=50):
    return disease_view.page(duckdb.connect(), web, "pso", group, kind, gene, rare, limit, serving._rows)


def test_little_change_and_too_few_reads_stay_apart(web):
    data = page(web)
    changes = data["rows"][0]["changes"]
    assert changes[1] is None
    assert changes[2] == dict(change=0.012, n_case=9, n_control=6)
    assert [s["cid"] for s in data["studies"]] == ["7", "8", "9"]
    assert [(s["study"], s["note"]) for s in data["left_out"]] == [("S9", "Treated patients")]


def test_one_row_per_gene_with_rearranged_genes_last(web):
    assert [(r["symbol"], r["lo"], r["others"]) for r in page(web)["rows"]] == [
        ("X", 200, 1), ("Y", 400, 0), ("IGHG1", 100, 0)
    ]


def test_filters_and_tissues(web):
    assert [r["lo"] for r in page(web, gene="x")["rows"]] == [200, 300]
    assert [r["lo"] for r in page(web, kind="novel")["rows"]] == [300]
    assert [r["lo"] for r in page(web, rare=True)["rows"]] == [300]
    assert len(page(web, limit=1)["rows"]) == 1
    assert page(web)["definition"]["group"] == "Skin"
    blood = page(web, group="Blood")
    assert (blood["definition"]["group"], blood["rows"]) == ("Blood", [])
    assert [g["group"] for g in blood["definition"]["groups"]] == ["Skin", "Blood"]


def test_index_names_leading_genes(web):
    rows = disease_view.index(duckdb.connect(), web, serving._rows)["rows"]
    assert [(r["label"], r["group"], r["top_genes"]) for r in rows] == [
        ("ALS", "Brain", None), ("Psoriasis", "Skin", ["X", "Y"]), ("Psoriasis", "Blood", None)
    ]


def test_junction_shows_every_disease_with_listed_ones_first(web):
    rows = disease_view.junction(duckdb.connect(), web, ("chr1", 200, 900, "+"), serving._rows)
    assert [(r["label"], r["group"], r["listed"]) for r in rows] == [
        ("Psoriasis", "Skin", True), ("ALS", "Brain", False), ("Psoriasis", "Blood", False)
    ]


def test_older_release_and_unknown_disease(web, tmp_path_factory):
    empty = tmp_path_factory.mktemp("old")
    c = duckdb.connect()
    assert disease_view.index(c, empty, serving._rows) == dict(rows=[])
    assert disease_view.junction(c, empty, ("chr1", 1, 2, "+"), serving._rows) == []
    assert disease_view.best_disease(empty, "true") is None
    assert page(empty)["definition"] is None
    assert disease_view.page(c, web, "none", "", "", "", False, 9, serving._rows)["definition"] is None


def test_start_here_names_the_best_disease(web):
    sql, values = start._with_studies(web, "chrom=? AND lo BETWEEN ? AND ?", ["chr1", 1, 1000])
    c = duckdb.connect()
    c.execute(f"COPY (SELECT chrom,lo,hi,strand FROM '{web}/disease_junctions.parquet') TO '{web}/region.parquet'")
    rows = c.execute(f"SELECT lo, disease_hit, topic_hit FROM ({sql}) ORDER BY lo", [f"{web}/region.parquet", *values]).fetchall()
    assert [r[0] for r in rows if r[1]] == [200, 300, 400] and all(r[2] is None for r in rows)
    assert disease_view.describe(rows[-1][1]) == (
        "Psoriasis (skin): used less in 2 of 2 studies with enough reads, by 25 points on average."
    )


def test_query_limits():
    assert serving.HighlightQuery(view="disease", topic="pso", group="Skin", rare="yes").rare == "yes"
    for wrong in (dict(topic=""), dict(topic="a/b"), dict(topic="pso", group="x" * 97), dict(topic="pso", rare="maybe")):
        with pytest.raises(QueryError):
            serving.HighlightQuery(view="disease", **wrong)


def test_export_names_each_study(web):
    query = serving.HighlightQuery(view="disease", topic="pso")
    manifest = dict(analysis="atlas3", reference="R", rare_model="m", snapshot="s", headline_model="h")
    payload = serving.response(query, page(web), manifest)
    text = serving.to_tsv(payload)
    assert serving.to_tsv(payload) == text
    assert isinstance(payload["rows"][0]["changes"], list)
    header, first = (line.split("\t") for line in text.splitlines()[:2])
    assert dict(zip(header, first))["changes"] == "S0=+0.500;S1=NA;S2=+0.012"

    index_query = serving.HighlightQuery(view="diseases")
    index_payload = serving.response(index_query, disease_view.index(duckdb.connect(), web, serving._rows), manifest)
    index_text = serving.to_tsv(index_payload)
    assert serving.to_tsv(index_payload) == index_text
    assert isinstance(index_payload["rows"][1]["top_genes"], list)
