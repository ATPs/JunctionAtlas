from pathlib import Path

import duckdb
import pytest

from junctionatlas.analysis.assays import build


def registry_fixture(root: Path) -> Path:
    registry = root / "registry"
    registry.mkdir(parents=True)
    with duckdb.connect() as c:
        rows = {
            "groups": "select * from (values (10,2),(11,2),(12,1),(13,2)) t(gid,n_runs)",
            "members": "select * from (values (10,1),(10,2),(11,1),(11,3),(12,3),(13,1),(13,4)) t(gid,rid)",
            "runs": """select * from (values
                (1,'srav3h',1,'SRR1','SRP1'),
                (2,'srav3h',2,'SRR2','SRP1'),
                (3,'srav3h',3,'SRR3','SRP1'),
                (4,'encode1159',1,'ENC4','ENCODE')
                ) t(rid,dataset,rail_id,run,study)""",
        }
        for table, query in rows.items():
            c.sql(query).write_parquet(str(registry / f"{table}.parquet"))
    return registry


def test_only_fully_annotated_groups(tmp_path):
    root = tmp_path / "staged"
    registry_fixture(root)
    decisions = tmp_path / "assays.tsv"
    decisions.write_text(
        "dataset\trail_id\trun\tstudy\tassay\treason\n"
        "srav3h\t1\tSRR1\tSRP1\tPAR-CLIP\tCLIP RNA\n"
        "srav3h\t2\tSRR2\tSRP1\tPAR-CLIP\tCLIP RNA\n"
        "encode1159\t1\tENC4\tENCODE\tCAGE\tCAGE tags\n"
    )
    assert build(root, decisions) == 2
    with duckdb.connect() as c:
        rows = c.from_parquet(str(root / "assays.parquet")).fetchall()
    assert rows == [
        (10, "PAR-CLIP", "CLIP RNA"),
        (13, "Multiple specialized assays", "CAGE tags | CLIP RNA"),
    ]


@pytest.mark.parametrize(
    "records,error",
    [
        ("srav3h\t1\tSRR1\tSRP1\tCLIP\tEvidence\n" * 2, "duplicate assay decisions"),
        ("srav3h\t1\tSRR1\tSRP1\tCLIP\t\n", "invalid assay decision"),
        ("srav3h\t1\twrong\tSRP1\tCLIP\tEvidence\n", "unknown run"),
    ],
)
def test_invalid_decisions(tmp_path, records, error):
    root = tmp_path / "staged"
    registry_fixture(root)
    decisions = tmp_path / "assays.tsv"
    decisions.write_text("dataset\trail_id\trun\tstudy\tassay\treason\n" + records)
    with pytest.raises(ValueError, match=error):
        build(root, decisions)
