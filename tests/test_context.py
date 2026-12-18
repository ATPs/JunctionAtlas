import json

import duckdb

from junctionatlas.analysis import context
from junctionatlas.analysis.events import CODING_COLUMNS, STRUCTURE_COLUMNS


def _write_parquet(path, source_rows, columns):
    source = path.with_suffix(".jsonl")
    source.write_text("".join(json.dumps(row) + "\n" for row in source_rows))
    with duckdb.connect(config={"threads": 1}) as connection:
        connection.execute(
            f"COPY (FROM read_json(?, columns={columns!s})) TO ? (FORMAT PARQUET)",
            [str(source), str(path)],
        )


def _path(event, path, ranges, names, flair_ids, *, eligible=False, kind="cassette"):
    return dict(
        event_id=event, event_type=kind, gene_id="g.1", gene_name="GENE",
        chrom="chr15", strand="-", lo=11, hi=40, path_id=path,
        junctions=[dict(lo=lo, hi=hi) for lo, hi in ranges], transcript_ids=names,
        long_read_model_ids=flair_ids, cassette_psi_eligible=eligible,
    )


def test_exact_context_and_novel_long_read_match(tmp_path):
    event_dir = tmp_path / "events"
    event_dir.mkdir()
    paths = [
        _path("event-a", "skip", [(11, 40)], ["tx-skip"], ["flair-skip"], eligible=True),
        _path("event-a", "include", [(11, 20), (26, 40)], ["tx-a", "tx-b"], ["flair-inc"], eligible=True),
    ]
    for index in range(8):
        paths.extend((
            _path(f"complex-{index}", "skip", [(11, 40)], [f"tx-alt-{index}"], None, kind="complex_local"),
            _path(f"complex-{index}", "other", [(11, 28), (30, 40)], ["tx-c"], None, kind="complex_local"),
        ))
    _write_parquet(event_dir / "structures.parquet", paths, STRUCTURE_COLUMNS)
    coding = [
        dict(event_id="event-a", path_id=path, transcript_id=tx, cds_transcript_bases=cds,
             coding_signals=["local_cds_difference_without_shared_coding_anchors"],
             openprot_peptide_supported_orfs=orfs)
        for path, tx, cds, orfs in (
            ("skip", "tx-skip", 0, []),
            ("include", "tx-a", 20, ["IP_1", "II_1"]),
            ("include", "tx-b", 30, ["IP_1"]),
        )
    ]
    _write_parquet(event_dir / "coding.parquet", coding, CODING_COLUMNS)
    flair = tmp_path / "long-read.gtf"
    with flair.open("w") as stream:
        for chrom, name, strand, exons in (
            ("chr15", "flair-inc", "-", [(1, 10), (21, 25), (41, 50)]),
            ("chr15", "flair-skip", "-", [(1, 10), (41, 50)]),
            ("chr15", "flair-novel", "-", [(1, 10), (61, 70)]),
            ("chr15", "flair-novel-antisense", "+", [(1, 10), (61, 70)]),
            ("chrM", "flair-mt", "+", [(1, 10), (31, 40)]),
        ):
            for lo, hi in exons:
                stream.write(f'{chrom}\tFLAIR\texon\t{lo}\t{hi}\t.\t{strand}\t.\ttranscript_id "{name}";\n')
    counts = context.build_context(tmp_path, long_read_gtf=flair, threads=1)
    assert len(counts) == 25
    assert counts["other"] == 1
    web = tmp_path / "web"
    with duckdb.connect() as connection:
        [skip] = context.load(connection, web, "chr15.parquet", ["chr15", 11, 40, "-"])
        assert skip["event_count"] == 9
        assert len(skip["events"]) == context.MAX_EVENTS
        assert skip["long_read_model_ids"] == ["flair-skip"]
        assert skip["events"][0]["event_id"] == "event-a"
        assert skip["events"][0]["role"] == "skip"
        assert skip["events"][0]["member_cds_transcript_count"] == 0
        assert skip["events"][0]["openprot_orf_count"] == 0
        [inclusion] = context.load(connection, web, "chr15.parquet", ["chr15", 11, 20, "-"])
        assert inclusion["events"][0]["role"] == "inclusion"
        assert inclusion["events"][0]["event_junction_count"] == 3
        assert inclusion["events"][0]["member_cds_transcript_count"] == 2
        assert inclusion["events"][0]["openprot_orf_ids"] == ["II_1", "IP_1"]
        assert inclusion["events"][0]["member_path_long_read_model_count"] == 1
        [novel] = context.load(connection, web, "chr15.parquet", ["chr15", 11, 60, "-"])
        assert novel["event_count"] == 0
        assert novel["events"] == []
        assert novel["long_read_model_ids"] == ["flair-novel"]
        [mito] = context.load(connection, web, "other.parquet", ["chrM", 11, 30, "+"])
        assert mito["long_read_model_count"] == 1
        assert context.load(connection, web, "chr15.parquet", ["chr15", 11, 20, "+"]) == []
        assert context.load(connection, web, "../chr15.parquet", ["chr15", 11, 20, "-"]) == []


def test_missing_optional_files(tmp_path):
    web = tmp_path / "web"
    with duckdb.connect() as connection:
        assert context.load(connection, web, "chr15.parquet", ["chr15", 11, 40, "-"]) == []
    event_dir = tmp_path / "events"
    event_dir.mkdir()
    paths = [_path("event-a", "path-a", [(11, 40)], ["tx"], None, kind="complex_local")]
    _write_parquet(event_dir / "structures.parquet", paths, STRUCTURE_COLUMNS)
    context.build_context(tmp_path, threads=1)
    with duckdb.connect() as connection:
        [row] = context.load(connection, web, "chr15.parquet", ["chr15", 11, 40, "-"])
        assert row["long_read_model_count"] is None
        assert row["long_read_model_ids"] is None
        assert row["events"][0]["member_cds_transcript_count"] is None
        assert row["events"][0]["openprot_orf_count"] is None
        assert row["events"][0]["coding_signals"] is None
