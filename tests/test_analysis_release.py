"""Recovery, publication and scoring invariants without a live snapshot."""

import json

import duckdb
import pytest

pytest.importorskip("numpy")
pytest.importorskip("pyarrow")

from junctionatlas.analysis import require_staging
from junctionatlas.analysis.index import weights
from junctionatlas.analysis.ingest import resumable, sha
from junctionatlas.analysis.release import publish


def test_resume_needs_matching_checkpoints_and_complete_buffers(tmp_path):
    output = tmp_path / "base"
    output.mkdir()
    record = dict(inputs={"snapshot": 1}, map_bytes=3, temp_bytes=3, offset_bytes=3)
    checkpoint = json.dumps(record)
    (tmp_path / "ingest.json").write_text(checkpoint)
    for file in [
        tmp_path / "edges.bin",
        tmp_path / "offsets.npy",
        output / "map.parquet",
    ]:
        file.write_bytes(b"abc")
    assert not resumable(tmp_path, output, record["inputs"])
    (output / "ingest.json").write_text(checkpoint)
    assert resumable(tmp_path, output, record["inputs"])
    assert not resumable(tmp_path, output, {"snapshot": 2})
    (tmp_path / "offsets.npy").write_bytes(b"")
    assert not resumable(tmp_path, output, record["inputs"])


def test_weight_overrides_are_bounded_integers(tmp_path):
    config = tmp_path / "config.toml"
    config.write_text("[highlight_weights]\nswitch=12\n")
    assert weights(config)["switch"] == 12
    for option in ("typo=3", "switch=-1", "switch=true", 'switch="sql"'):
        config.write_text("[highlight_weights]\n" + option)
        with pytest.raises(ValueError):
            weights(config)


def test_pointer_preserves_old_snapshot_on_failed_validation_and_rollback(tmp_path):
    data = dict(
        release="release", assembly="GRCh38", reference="test", gtf_sha256="abcdef"
    )
    with duckdb.connect(str(tmp_path / "catalog.duckdb")) as c:
        c.execute("create table catalog_info(k varchar,v varchar)")
        c.executemany("insert into catalog_info values (?,?)", list(data.items()))
        c.execute("create table sources as select 'd' dataset,'hash' manifest_sha256")
    root = tmp_path / "analyses"
    for version in ["a", "b"]:
        directory = root / version
        directory.mkdir(parents=True)
        (directory / "catalog.duckdb").write_bytes(version.encode())
        m = dict(
            data,
            schema=1,
            status="PASS",
            sources={"d": "hash"},
            catalog_sha256=sha(directory / "catalog.duckdb"),
        )
        (directory / "manifest.json").write_text(json.dumps(m))
        publish(directory)
        assert (root / "current").resolve() == directory
        with pytest.raises(ValueError):
            require_staging(directory)
    publish(root / "a")
    (root / "b" / "catalog.duckdb").write_bytes(b"changed")
    with pytest.raises(ValueError):
        publish(root / "b")
    assert (root / "current").resolve() == root / "a"
