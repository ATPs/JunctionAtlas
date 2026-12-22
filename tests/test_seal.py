"""Sealing refuses changed parent files and inconsistent tables, and never touches the parent."""

import json

import duckdb
import pytest

from junctionatlas.analysis import seal

GROUPS = """select * from (values ('pso','Skin',2,1),('als','Brain',0,0)) t(disease,"group",junctions,novel)"""
STUDIES = """select * from (values ('pso','Skin',0,'S1'),('pso','Skin',1,'S2'),('als','Brain',0,'S3'),
    ('pso',null,null,'S9')) t(disease,"group",position,study)"""
JUNCTIONS = """select * from (values
    ('pso','Skin','chr1',100,900,'+',true,0.2,0.01,2,0,2,[0,1],[0.2,0.2],0.5),
    ('pso','Skin','chr1',200,900,'+',false,-0.2,0.05,1,1,2,[0,1],[-0.5,0.1],0.0))
    t(disease,"group",chrom,lo,hi,strand,known,mean,chance,agree,opposite,covered,positions,deltas,gtex)"""
ELSEWHERE = """select * from (values ('pso','Skin','chr1',100,900,'+',true),('pso','Skin','chr1',200,900,'+',true),
    ('als','Brain','chr1',100,900,'+',false)) t(disease,"group",chrom,lo,hi,strand,listed)"""
TOPIC_ROWS = """select * from (values ('hypoxia',2,0,3,[0,1,2],[0.2,0.2,0.0]))
    t(topic,agree,opposite,covered,positions,deltas)"""


@pytest.fixture
def staged(tmp_path):
    root, parent = tmp_path / "analyses/new", tmp_path / "analyses/old"
    c = duckdb.connect()
    for folder in (root, parent):
        (folder / "web").mkdir(parents=True)
        (folder / "same.txt").write_text("same")
        (folder / "web/search.parquet").write_bytes(b"")
        c.execute(f"copy (select 1 jid) to '{folder}/web/search.parquet' (format parquet)")
        c.execute(f"copy (select 1 cid) to '{folder}/comparisons.parquet' (format parquet)")
    tables = dict(
        disease_groups=GROUPS, disease_studies=STUDIES, disease_junctions=JUNCTIONS,
        disease_elsewhere=ELSEWHERE, topic_junctions=TOPIC_ROWS,
        topics="select 'hypoxia' topic", topic_members="select 'hypoxia' topic,'S1' study",
    )
    for name, sql in tables.items():
        c.execute(f"copy ({sql}) to '{root}/web/{name}.parquet' (format parquet)")
    for name in ("topics", "diseases"):
        (root / f"{name}.json").write_text("{}")
    for folder in (root, parent):
        with duckdb.connect(str(folder / "catalog.duckdb")) as db:
            db.execute(f"create view comparisons as from '{parent}/comparisons.parquet'")
    (parent / "validation.json").write_text(json.dumps(dict(totals={}, partitions=["chr1"])))
    (parent / "manifest.json").write_text(json.dumps(dict(
        status="PASS", schema=1, snapshot="old", totals=dict(topics=9, tested=5), inputs=dict(a="1"))))
    return root, parent


def replace(root, name, sql):
    duckdb.connect().execute(f"copy ({sql}) to '{root}/web/{name}.parquet' (format parquet)")


def test_sealed_release_names_its_parent_and_reads_only_itself(staged):
    root, parent = staged
    before = {p: p.read_bytes() for p in parent.rglob("*") if p.is_file()}
    seal.seal(root, parent)
    info = json.loads((root / "manifest.json").read_text())
    assert (info["snapshot"], info["parent"], info["status"]) == ("new", "old", "PASS")
    assert info["catalog_sha256"] == seal.sha(root / "catalog.duckdb")
    assert info["totals"] == dict(
        topics=1, tested=5, diseases=2, disease_tissue_groups=2, disease_studies=3, disease_listings=2)
    assert info["inputs"]["parent:a"] == "1"
    with duckdb.connect(str(root / "catalog.duckdb"), read_only=True) as db:
        assert db.execute("select count(*) from disease_junctions").fetchone() == (2,)
        views = db.execute("select sql from duckdb_views() where not internal").fetchall()
        assert views and not any(f"{parent}/" in sql for (sql,) in views)
    assert before == {p: p.read_bytes() for p in parent.rglob("*") if p.is_file()}
    with pytest.raises(ValueError):
        seal.seal(root, parent)


@pytest.mark.parametrize("path", ["same.txt", "scratch_disease/part.parquet"])
def test_changed_or_left_over_files_stop_the_seal(staged, path):
    root, parent = staged
    (root / path).parent.mkdir(exist_ok=True)
    (root / path).write_text("changed")
    with pytest.raises(ValueError, match=path):
        seal.seal(root, parent)
    assert not (root / "manifest.json").exists()


@pytest.mark.parametrize("table, sql, rule", [
    ("disease_junctions", JUNCTIONS.replace("0.05,1,1,2", "0.5,1,1,2"), "disease_rows_invalid"),
    ("disease_junctions", JUNCTIONS.replace("[0,1],[0.2,0.2]", "[0,7],[0.2,0.2]"), "disease_studies_missing"),
    ("disease_groups", GROUPS.replace("'Skin',2,1", "'Skin',3,1"), "disease_counts_wrong"),
    ("disease_elsewhere", ELSEWHERE.replace("200,900,'+',true", "200,900,'+',false"), "disease_lists_disagree"),
    ("topic_junctions", TOPIC_ROWS.replace("2,0,3", "3,1,3"), "topic_rows_invalid"),
    ("topics", "select 'other' topic", "topic_rows_orphaned"),
])
def test_inconsistent_tables_stop_the_seal(staged, table, sql, rule):
    root, parent = staged
    replace(root, table, sql)
    with pytest.raises(ValueError, match=rule):
        seal.seal(root, parent)
