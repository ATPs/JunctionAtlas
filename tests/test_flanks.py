"""Flanks follow the transcript direction and stop at annotated exon ends."""

import duckdb
import pytest

from junctionatlas import QueryError, Unavailable
from junctionatlas.flanks import flanks, read_sequence

# 100 bases in lines of 10, so every interval below crosses line ends.
GENOME = "".join("ACGT"[(i * i + i // 3) % 4] for i in range(100))
PAIRS = {"A": "T", "C": "G", "G": "C", "T": "A"}


def reverse(text):
    return "".join(PAIRS[base] for base in reversed(text))


@pytest.fixture
def config(tmp_path):
    lines = [GENOME[i : i + 10] for i in range(0, 100, 10)]
    # The second chromosome is soft-masked. The result is upper case.
    (tmp_path / "g.fa").write_text(">chr1\n" + "\n".join(lines) + "\n>chr2\nacgtn\n")
    (tmp_path / "g.fa.fai").write_text("chr1\t100\t6\t10\t11\nchr2\t5\t122\t5\t6\n")
    return {"fai": tmp_path / "g.fa.fai"}


@pytest.fixture
def exons():
    c = duckdb.connect()
    c.execute("CREATE TABLE exons(chrom VARCHAR, strand VARCHAR, lo INT, hi INT)")
    c.executemany(
        "INSERT INTO exons VALUES (?,?,?,?)",
        [("chr1", "+", 5, 30), ("chr1", "+", 1, 40), ("chr1", "+", 61, 95), ("chr1", "-", 21, 30)],
    )
    return c


def test_read_sequence_matches_the_genome(config):
    for lo, hi in ((1, 100), (1, 1), (10, 11), (9, 32), (91, 100)):
        assert read_sequence(config["fai"], "chr1", lo, hi) == GENOME[lo - 1 : hi]
    assert read_sequence(config["fai"], "chr1", -5, 3) == GENOME[:3]
    assert read_sequence(config["fai"], "chr1", 98, 200) == GENOME[97:]
    assert read_sequence(config["fai"], "chr2", 1, 5) == "ACGTN"


def test_plus_strand_stops_at_the_exon_that_ends_at_the_junction(config, exons):
    data = flanks(exons, config, "chr1:31-60:+", 30)
    # The exon 5-30 ends at the junction. The longer exon 1-40 does not decide the length.
    assert data["upstream"]["sequence"] == GENOME[4:30]
    assert (data["upstream"]["exon"], data["upstream"]["whole_exon"]) == ("annotated", True)
    assert data["downstream"]["sequence"] == GENOME[60:90]
    assert (data["downstream"]["exon"], data["downstream"]["whole_exon"]) == ("annotated", False)
    assert data["join"] == 26
    assert data["fasta"].splitlines()[1] == GENOME[4:30] + GENOME[60:90]
    # Primer3 counts from 0 unless told otherwise, which would move the join by one base.
    assert "PRIMER_FIRST_BASE_INDEX=1\nSEQUENCE_OVERLAP_JUNCTION_LIST=26\n=" in data["primer3"]


def test_minus_strand_reads_from_the_high_coordinate(config, exons):
    data = flanks(exons, config, "chr1:31-60:-", "20")
    assert data["upstream"]["sequence"] == reverse(GENOME[60:80])
    assert data["upstream"]["exon"] == "not annotated"
    assert data["downstream"]["sequence"] == reverse(GENOME[20:30])
    assert (data["downstream"]["exon"], data["downstream"]["whole_exon"]) == ("annotated", True)


def test_new_splice_site_inside_an_exon(config, exons):
    data = flanks(exons, config, "chr1:36-65:+", 40)
    assert data["upstream"]["exon"] == data["downstream"]["exon"] == "inside an exon"
    assert data["upstream"]["sequence"] == GENOME[0:35]
    assert data["upstream"]["whole_exon"] is False


def test_exact_length_annotated_exon_is_whole(config, exons):
    data = flanks(exons, config, "chr1:31-60:+", 26)
    assert data["upstream"]["lo"] == 5 and data["upstream"]["hi"] == 30
    assert data["upstream"]["whole_exon"] is True


def test_near_end_flank_clamps_to_chromosome_bounds(config, exons):
    data = flanks(exons, config, "chr1:70-95:+", 20)
    assert data["downstream"]["lo"] == 96 and data["downstream"]["hi"] == 100
    assert len(data["downstream"]["sequence"]) == 5
    assert data["downstream"]["sequence"] == GENOME[95:100]


def test_minus_strand_reverse_complements_iupac_bases(tmp_path, exons):
    seq = "ACGTNRYSWKMBDHV" + "A" * 40
    (tmp_path / "g.fa").write_text(f">chr1\n{seq}\n")
    (tmp_path / "g.fa.fai").write_text(f"chr1\t{len(seq)}\t6\t{len(seq)}\t{len(seq)+1}\n")
    data = flanks(exons, {"fai": tmp_path / "g.fa.fai"}, "chr1:16-35:-", 20)
    assert data["downstream"]["sequence"] == "BDHVKMWSRYNACGT"


def test_bounds_and_missing_reference(config, exons, tmp_path):
    for key, length in (
        ("chr1:31-60:+", 19), ("chr1:31-60:+", 501), ("chr1:31-60:+", "x"),
        ("chr1:31-60:+", True), ("chr1:31-60", 50), ("STMN2", 50), ("chr9:31-60:+", 50),
        ("chr1:101-120:+", 20), ("chr1:1-30:+", 20), ("chr1:70-100:+", 20),
    ):
        with pytest.raises(QueryError):
            flanks(exons, config, key, length)
    for broken in ({}, {"fai": tmp_path / "absent.fa.fai"}):
        with pytest.raises(Unavailable) as error:
            flanks(exons, broken, "chr1:31-60:+", 50)
        assert str(tmp_path) not in str(error.value)
