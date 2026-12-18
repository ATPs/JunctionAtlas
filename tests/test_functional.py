import hashlib

import duckdb

from junctionatlas.analysis import functional


def test_matches_peptide_on_each_strand_and_accepts_isobaric_residues():
    bases = {"chr1": "ATGATTAAG" + "NNNNNNNNNN" + "CCTGAA", "chr2": "TTCAGG" + "NNNNNNNNNN" + "CTTAATCAT"}

    def fetch(chrom, lo, hi):
        return bases[chrom][lo - 1:hi]

    assert functional.matches_peptide(fetch, "chr1", 1, 25, "+", 10, 19, "MLKPE")
    assert functional.matches_peptide(fetch, "chr2", 1, 25, "-", 7, 16, "MIKPE")
    assert not functional.matches_peptide(fetch, "chr1", 1, 25, "+", 10, 19, "MVKPE")
    assert not functional.matches_peptide(fetch, "chr1", 1, 25, "+", 10, 20, "MIKPE")
    assert not functional.matches_peptide(fetch, "chr1", 1, 25, "-", 10, 19, "MIKPE")


def test_exact_frame_assessment_with_annotated_gtf_phases(tmp_path):
    gtf = tmp_path / "ref.gtf"
    annotated = [
        ("t1", "+", ((1, 10, 0), (21, 35, 2))),
        ("t2", "+", ((22, 31, 0), (41, 55, 2))),
        ("t3", "+", ((30, 38, 0), (51, 60, 0))),
        ("t4", "-", ((71, 80, 2), (91, 100, 0))),
        ("t5", "-", ((60, 64, 2), (70, 79, 0))),
    ]
    with gtf.open("w") as output:
        for name, strand, parts in annotated:
            for lo, hi, phase in parts:
                output.write(f'chr1\ttest\tCDS\t{lo}\t{hi}\t.\t{strand}\t{phase}\ttranscript_id "{name}";\n')
    with duckdb.connect(config={"threads": 1}) as connection:
        connection.execute("""
            ATTACH ':memory:' AS ref;
            CREATE TABLE ref.catalog_info (key VARCHAR, value VARCHAR);
            CREATE TABLE ref.introns (
                chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR, gene_id VARCHAR, transcript_id VARCHAR
            );
            CREATE TABLE ref.genes (gene_id VARCHAR, symbol VARCHAR);
            INSERT INTO ref.genes VALUES ('g', 'GENE');
            CREATE TEMP TABLE frame_candidates (
                chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR, known BOOLEAN
            );
            INSERT INTO frame_candidates VALUES
                ('chr1', 11, 40, '+', false), ('chr1', 11, 50, '+', false),
                ('chr1', 65, 90, '-', false), ('chr1', 11, 20, '+', true);
        """)
        connection.executemany(
            "INSERT INTO ref.catalog_info VALUES (?, ?)",
            [("assembly", "GRCh38"), ("release", "test"), ("gtf_sha256", hashlib.sha256(gtf.read_bytes()).hexdigest())],
        )
        connection.executemany(
            "INSERT INTO ref.introns VALUES ('chr1', ?, ?, ?, 'g', ?)",
            [(parts[0][1] + 1, parts[1][0] - 1, strand, name) for name, strand, parts in annotated],
        )
        functional._coding_sites(connection, {"gtf": str(gtf), "release": "test"}, tmp_path)
        rows = connection.execute(functional.FRAME_SQL + " ORDER BY lo, hi").fetchall()
    assert [(lo, hi, strand, status) for _, lo, hi, strand, status, _ in rows] == [
        (11, 40, "+", "compatible"), (11, 50, "+", "incompatible"), (65, 90, "-", "compatible"),
    ]
    assert rows[0][-1][0]["donor_phases"] == [1]
    assert rows[1][-1][0]["acceptor_phases"] == [0]


def test_optional_exact_context_and_boundary_coordinates(tmp_path):
    def fetch(chrom, lo, hi):
        assert (chrom, lo, hi) == ("chr1", 2, 14)
        return [0.5, 1.0]

    assert functional._window_score("chr1", 8, 100, fetch) == (0.75, 2)
    with duckdb.connect() as db:
        assert functional.load(db, tmp_path, "chr1.parquet", ["chr1", 10, 20, "+"]) == []
        output = tmp_path / "functional"
        output.mkdir()
        db.execute("""
            COPY (SELECT 'chr1' AS chrom, 10 AS lo, 20 AS hi, '+' AS strand)
            TO ? (FORMAT PARQUET)
        """, [str(output / "chr1.parquet")])
        assert functional.load(db, tmp_path, "chr1.parquet", ["chr1", 10, 20, "+"]) == [
            {"chrom": "chr1", "lo": 10, "hi": 20, "strand": "+"}
        ]
        assert functional.load(db, tmp_path, "chr1.parquet", ["chr1", 10, 20, "-"]) == []


def test_normalizes_actual_peptideatlas_biosequence_export_variants(tmp_path):
    source = tmp_path / "biosequence.tsv"
    source.write_text(
        "biosequence_name\trecord_status\tcreated_by_id\tdate_created\tbiosequence_id\t"
        "polymer_type_id\towner_group_id\tbiosequence_accession\torganism_id\t"
        "biosequence_set_id\tbiosequence_seq\tcomment\n"
        "p1\tN\t1\t2000-01-01\t41\t\\N\t1\tACC1\t\\N\t248\tMPQL\tfirst\n"
        "p2\tN\t\\N\t1\t2000-01-01\t42\t\\N\t1\tACC2\t\\N\t248\tMAGL\tsecond\n"
    )
    normalized = tmp_path / "normalized.tsv"
    functional._normalize_biosequences(source, normalized)
    assert normalized.read_text() == "41\tACC1\tMPQL\n42\tACC2\tMAGL\n"


def test_batched_bigwig_scoring_uses_transcription_order():
    import pytest
    np = pytest.importorskip("numpy")
    pytest.importorskip("pyarrow")

    class FakeBigWig:
        def chroms(self):
            return {"chr1": 100}

        def values(self, chrom, start, end, *, numpy):
            assert chrom == "chr1" and numpy
            values = np.full(end - start, np.nan)
            values[7 - start:13 - start] = 0.25
            values[25 - start:37 - start] = 0.75
            return values

    with duckdb.connect(config={"threads": 1}) as db:
        db.execute(f"CREATE TABLE boundary_scores ({functional.SCORE_COLUMNS})")
        db.execute("""
            CREATE TABLE functional_features AS
            SELECT 'chr1' AS chrom, 11::UINTEGER AS lo, 31::UINTEGER AS hi, '+' AS strand
            UNION ALL SELECT 'chr1', 11, 31, '-'
        """)
        functional._local_conservation(db, FakeBigWig(), {"chr1": 100})
        assert db.execute("""
            SELECT strand, donor_conservation, acceptor_conservation,
                   donor_conservation_bases, acceptor_conservation_bases
            FROM boundary_scores ORDER BY strand
        """).fetchall() == [("+", 0.25, 0.75, 6, 12), ("-", 0.75, 0.25, 12, 6)]
