import duckdb
import pytest

from junctionatlas.analysis.events import build_events
from junctionatlas.build import SCHEMA


def _make_catalog(tmp_path, genes):
    catalog = tmp_path / "catalog.duckdb"
    identity = [("assembly", "GRCh38"), ("release", "test"), ("gtf_sha256", "source")]
    with duckdb.connect(str(catalog)) as db:
        db.execute(SCHEMA)
        db.executemany("INSERT INTO catalog_info VALUES (?, ?)", identity)
        db.execute("CREATE TABLE introns AS SELECT * FROM exons WHERE false")
        cds = []
        for gene_id, strand, models in genes:
            db.execute("INSERT INTO genes VALUES (?, ?, 'chr1', 1, 1000, ?)", [gene_id, gene_id, strand])
            for transcript_id, exons, is_coding in models:
                exon_rows = [(gene_id, transcript_id, "chr1", lo, hi, strand) for lo, hi in exons]
                intron_rows = [
                    (gene_id, transcript_id, "chr1", left[1] + 1, right[0] - 1, strand)
                    for left, right in zip(exons, exons[1:])
                ]
                db.executemany("INSERT INTO exons VALUES (?, ?, ?, ?, ?, ?)", exon_rows)
                if intron_rows:
                    db.executemany("INSERT INTO introns VALUES (?, ?, ?, ?, ?, ?)", intron_rows)
                if is_coding:
                    cds.extend((gene_id, transcript_id, lo, hi) for lo, hi in exons)
    with duckdb.connect(str(catalog.with_suffix(".cds.duckdb"))) as db:
        db.execute("CREATE TABLE cds_info (key VARCHAR, value VARCHAR)")
        db.executemany("INSERT INTO cds_info VALUES (?, ?)", [*identity, ("schema_version", "1")])
        db.execute("CREATE TABLE cds (gene_id VARCHAR, transcript_id VARCHAR, lo UINTEGER, hi UINTEGER)")
        if cds:
            db.executemany("INSERT INTO cds VALUES (?, ?, ?, ?)", cds)
    return {"catalog": catalog, "release": "test", "threads": 1}


def _rows(output, table, select):
    with duckdb.connect() as db:
        db.execute(f"SELECT {select} FROM read_parquet(?)", [str(output / f"{table}.parquet")])
        return db.fetchall()


def test_phased_cassette_and_coding_evidence(tmp_path):
    skip = [(4, 10), (41, 50)]
    include = [(4, 10), (21, 25), (41, 50)]
    config = _make_catalog(tmp_path, [("g.1", "-", [("skip", skip, True), ("include", include, True)])])
    output = tmp_path / "events"
    long_read_gtf = tmp_path / "longreads.gtf"
    with long_read_gtf.open("w") as gtf:
        for name, exons in (("lr_include", include), ("lr_wrong_edge", [(1, 10), (21, 26), (41, 50)])):
            for lo, hi in exons:
                gtf.write(f'chr1\tFLAIR\texon\t{lo}\t{hi}\t.\t-\t.\ttranscript_id "{name}";\n')
    openprot = tmp_path / "openprot.bed"
    openprot.write_text(
        "chr1\t0\t50\tII_123\t0\t-\t0\t50\t0\t3\t10,5,10\t0,20,40\n"
        "chr1\t0\t50\tENSP123\t0\t-\t0\t50\t0\t3\t10,5,10\t0,20,40\n"
        "chr1\t0\t50\tII_123\t0\t+\t0\t50\t0\t3\t10,5,10\t0,20,40\n"
    )
    conservation = tmp_path / "conservation.parquet"
    with duckdb.connect() as db:
        db.execute("""
            COPY (
                SELECT 'GRCh38' AS assembly, 'phyloP100way' AS track, 'chr1' AS chrom,
                       21 AS lo, 25 AS hi, 4 AS covered_bases, -0.75 AS mean_score
            ) TO ? (FORMAT PARQUET)
        """, [str(conservation)])
    counts = build_events(
        config, output, long_read_gtf=long_read_gtf, openprot_bed=openprot,
        conservation_parquet=conservation,
    )
    assert counts == {"cassette": 1, "structures": 2, "coding": 2}
    assert _rows(output, "cassette", "*") == [("chr1", "-", 11, 40, 20, 26)]
    assert set(
        (event, tuple(names), tuple(reads), eligible)
        for event, names, reads, eligible in _rows(
            output, "structures", "event_type, transcript_ids, long_read_model_ids, cassette_psi_eligible"
        )
    ) == {("cassette", ("skip",), (), True), ("cassette", ("include",), ("lr_include",), True)}
    assert sorted(_rows(output, "structures", "transcript_ids[1], conservation_track, conservation_exons")) == [
        ("include", "phyloP100way", [{"lo": 21, "hi": 25, "covered_bases": 4, "mean_score": -0.75}]),
        ("skip", "phyloP100way", []),
    ]
    assert sorted(_rows(
        output,
        "coding",
        "transcript_id, cds_local_bases, cds_spans_both_anchors, coding_signals, openprot_peptide_supported_orfs",
    )) == [
        ("include", 5, True, ["anchored_cds_length_delta_modulo_3"], ["II_123"]),
        ("skip", 0, True, ["anchored_cds_length_delta_modulo_3"], []),
    ]


@pytest.mark.parametrize(
    "gene_id,exons",
    [
        ("g.1", [(1, 10), (21, 25)]),
        ("g.1", [(1, 25), (41, 50)]),
        ("g.1", [(1, 10), (29, 35), (41, 50)]),
        ("other.1", [(1, 10), (21, 30)]),
        ("other.1", [(1, 10), (41, 50)]),
    ],
)
def test_cassette_excludes_ambiguous_junction_counts(tmp_path, gene_id, exons):
    cassette = [("skip", [(1, 10), (41, 50)], False), ("include", [(1, 10), (21, 25), (41, 50)], False)]
    additional = [("additional", exons, False)]
    genes = (
        [("g.1", "+", cassette + additional)]
        if gene_id == "g.1" else [("g.1", "+", cassette), (gene_id, "+", additional)]
    )
    counts = build_events(_make_catalog(tmp_path, genes), tmp_path / "events", cassette_only=True)
    assert counts == {"cassette": 0}


def test_disjoint_exon_models_and_minus_strand_terminal_event(tmp_path):
    x = (21, 25)
    y = (30, 34)
    outer_left = (1, 10)
    outer_right = (41, 50)
    genes = [
        ("candidate.1", "+", [
            ("cx", [outer_left, x, outer_right], False),
            ("cy", [outer_left, y, outer_right], False),
        ]),
        ("complex.1", "-", [
            ("px", [outer_left, x, outer_right], False),
            ("py", [outer_left, y, outer_right], False),
            ("p_both", [outer_left, x, y, outer_right], False),
        ]),
        ("terminal.1", "-", [
            ("tip_a", [(111, 116), (181, 186), (201, 206)], False),
            ("tip_b", [(111, 116), (181, 186), (221, 226)], False),
            ("tail_a", [(120, 126), (181, 186), (221, 226)], False),
        ]),
    ]
    output = tmp_path / "events"
    build_events(_make_catalog(tmp_path, genes), output)
    assert set(_rows(output, "structures", "DISTINCT gene_id, event_type, lo, hi")) >= {
        ("candidate.1", "mutually_exclusive_candidate", 11, 40),
        ("complex.1", "complex_local", 11, 40),
        ("terminal.1", "alternative_first", 187, 226),
        ("terminal.1", "alternative_last", 111, 180),
    }
    assert ("complex.1", "mutually_exclusive_candidate", 11, 40) not in _rows(
        output, "structures", "DISTINCT gene_id, event_type, lo, hi"
    )
    assert set(_rows(output, "coding", "DISTINCT coding_signals[1]")) == {("no_annotated_cds",)}
