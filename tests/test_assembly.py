import gzip
import hashlib

import duckdb
import pytest

from junctionatlas.assembly import build_reference
from junctionatlas.build import SCHEMA, SCHEMA_VERSION


@pytest.fixture
def config(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    source = tmp_path / "mouse'38.duckdb"
    with duckdb.connect(str(source)) as db:
        db.execute(SCHEMA)
        db.executemany(
            "INSERT INTO catalog_info VALUES (?, ?)",
            [
                ("release", "test"),
                ("assembly", "GRCm38"),
                ("schema_version", SCHEMA_VERSION),
            ],
        )
        db.execute("""
            CREATE TABLE studies (dataset VARCHAR, study VARCHAR, title VARCHAR);
            INSERT INTO studies VALUES ('srav1m', 'SRP1', 'Study');
            INSERT INTO sources VALUES ('srav1m', 'manifest_digest', 'samples_digest');
            INSERT INTO samples VALUES (
                'srav1m', 123, 'SRR1', NULL, NULL, 'SRP1', NULL, NULL, 'RNA-Seq', 9
            );
            INSERT INTO junction_files VALUES ('srav1m','chr1','uint8',6,123,'input.parquet');
            INSERT INTO genes VALUES ('old_gene','OldGene','chr1',1,100,'+');
        """)
    annotation = tmp_path / "annotation.gtf.gz"
    with gzip.open(annotation, "wt", encoding="utf-8") as stream:
        stream.write(
            "##description: GENCODE M39 on GRCm39\n"
            'chr1\tGENCODE\tgene\t500\t600\t.\t-\t.\tgene_id "new_gene"; gene_name "NewGene";\n'
            'chr1\tGENCODE\texon\t500\t525\t.\t-\t.\tgene_id "new_gene"; transcript_id "tx";\n'
            'chr1\tGENCODE\texon\t590\t600\t.\t-\t.\tgene_id "new_gene"; transcript_id "tx";\n'
        )
    return {
        "species": "mouse",
        "assembly": "GRCm39",
        "release": "test",
        "reference": "GENCODE M39",
        "catalog": tmp_path / "mouse39.duckdb",
        "source_catalog": source,
        "raw": raw,
        "gtf": annotation,
    }


def test_new_reference_and_identical_observation_metadata(config):
    source_digest = hashlib.sha256(config["source_catalog"].read_bytes()).hexdigest()
    catalog = build_reference(config)
    assert catalog == config["catalog"]
    with (
        duckdb.connect(str(catalog), read_only=True) as db,
        duckdb.connect(str(config["source_catalog"]), read_only=True) as source,
    ):
        for table in ("samples", "studies", "sources", "junction_files"):
            assert (
                db.execute(f"SELECT * FROM {table}").fetchall()
                == source.execute(f"SELECT * FROM {table}").fetchall()
            )
            assert (
                db.execute(f"DESCRIBE {table}").fetchall()
                == source.execute(f"DESCRIBE {table}").fetchall()
            )
        assert db.execute("SELECT gene_id, lo, hi FROM genes").fetchall() == [
            ("new_gene", 500, 600)
        ]
        assert db.execute("SELECT * FROM aliases").fetchall() == [
            ("NEWGENE", "new_gene")
        ]
        assert db.execute("SELECT lo, hi, strand FROM introns").fetchall() == [
            (526, 589, "-")
        ]
        info = dict(db.execute("SELECT key, value FROM catalog_info").fetchall())
        assert info["assembly"] == "GRCm39"
        assert info["observation_assembly"] == "GRCm38"
        assert info["reference"] == "GENCODE M39"
        assert (
            info["gtf_sha256"] == hashlib.sha256(config["gtf"].read_bytes()).hexdigest()
        )
    assert (
        hashlib.sha256(config["source_catalog"].read_bytes()).hexdigest()
        == source_digest
    )


def test_invalid_rebuild_preserves_published_catalog(config):
    catalog = build_reference(config)
    previous = catalog.read_bytes()
    with pytest.raises(ValueError, match="same release"):
        build_reference({**config, "release": "other"})
    assert catalog.read_bytes() == previous


def test_cannot_overwrite_the_observation_catalog(config):
    with pytest.raises(ValueError, match="separate from its source"):
        build_reference({**config, "catalog": config["source_catalog"]})
