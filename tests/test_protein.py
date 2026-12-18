from collections import defaultdict
from dataclasses import replace
from functools import partial
import hashlib

import duckdb
import pytest

from junctionatlas.analysis import protein
from junctionatlas.analysis.functional import COMPLEMENT


def _example(strand, middle, downstream):
    genes = ("ATGAAACCT", middle, downstream, "CAAGAATGA")
    exons = tuple((lo, lo + len(dna) - 1) for lo, dna in zip((1, 20, 40, 80), genes))
    features = defaultdict(list)
    sequence = {}
    attrs = {"gene_id": "ENSG00000000001.1", "gene_name": "DEMO",
             "transcript_id": "ENST00000000001.2", "protein_id": "ENSP00000000001.1"}

    def coord(lo, hi):
        return (lo, hi) if strand == "+" else (200 - hi, 200 - lo)

    offset = 0
    for (lo, hi), dna in zip(exons, genes):
        start, end = coord(lo, hi)
        sequence[start, end] = dna if strand == "+" else dna.translate(COMPLEMENT)[::-1]
        features["exon"].append((start, end, "."))
        features["CDS"].append((*coord(lo, hi if lo < 80 else hi - 3), str(-offset % 3)))
        offset += len(dna)
    features["start_codon"].append((*coord(1, 3), "."))
    features["stop_codon"].append((*coord(86, 88), "."))

    def fetch(_, lo, hi):
        for (start, end), seq in sequence.items():
            if start <= lo <= hi <= end:
                return seq[lo - start:hi - start + 1]
        raise AssertionError(f"Unexpected fetch for {lo}-{hi}")

    reference = protein._reference("chr1", strand, attrs, set(), features)
    return reference, coord(10, 39), fetch


@pytest.mark.parametrize("strand", ("+", "-"))
def test_conditional_in_frame_loss_on_both_strands(strand):
    reference, junction, fetch = _example(strand, "ACCGGA", "TATGGAGCT")
    assert protein._reference_protein(reference, fetch) == ("MKPTGYGAQE", "TGA")
    path = protein._single_path(reference, *junction)
    result, alignment_inputs = protein._compare(
        reference, path, junction, "MKPTGYGAQE", "TGA", partial(protein._translate_path, fetch), (),
    )
    assert result["path_source"] == "single_junction"
    assert result["frame_status"] == "preserved"
    assert result["terminal_frame_status"] == "preserved"
    assert result["path_frame_status"] == "preserved"
    assert result["stop_status"] == "reference_stop"
    assert result["coding_delta_nt"] == -6
    alignment = protein._localized_alignment(*alignment_inputs)
    assert alignment["alignment_reference"] == "MKPTGYGAQE*"
    assert alignment["alignment_predicted"] == "MKP--YGAQE*"
    assert alignment["alignment_match"] == "|||  ||||||"


@pytest.mark.parametrize("strand", ("+", "-"))
def test_conditional_premature_stop_and_downstream_junction_distance(strand):
    reference, junction, fetch = _example(strand, "CCTA", "TAACCAGGCTG")
    ref, stop = protein._reference_protein(reference, fetch)
    assert ref == "MKPPITRLQE"
    path = protein._single_path(reference, *junction)
    result, _ = protein._compare(reference, path, junction, ref, stop,
                                 partial(protein._translate_path, fetch), ("collapsed-model",))
    assert result["frame_status"] == "shifted"
    assert result["path_frame_status"] == "shifted"
    assert result["stop_status"] == "premature_stop"
    assert result["stop_codon"] == "TAA"
    assert result["stop_aa_position"] == 4
    assert result["predicted_protein_length"] == 3
    assert result["downstream_junction_distance_nt"] == 8
    assert result["path_source"] == "flair"
    assert result["model_ids"] == ("collapsed-model",)
    assert not result["stop_precedes_junction"]


@pytest.mark.parametrize("strand", ("+", "-"))
def test_compensating_shifts_on_one_flair_path(strand):
    reference, _, _ = _example(strand, "ACCGGATTT", "TATGGAGCT")

    def path(exons):
        if strand == "-":
            exons = tuple(sorted((200 - hi, 200 - lo) for lo, hi in exons))
        return protein.SplicedPath.from_genomic(exons, strand)

    known = path(((1, 9), (20, 28), (40, 48), (60, 68), (80, 88)))
    alternative = path(((1, 9), (21, 28), (40, 48), (59, 68), (80, 88)))
    reference = replace(reference, path=known, start=0, stop=42)
    assert protein._path_frame(reference, alternative, 0, 42, 0) == "shifted"
    assert protein._path_frame(reference, known, 0, 42, 0) == "preserved"


@pytest.mark.parametrize("jobs", (1, 2))
def test_build_and_load_exact_predictions(tmp_path, jobs):
    gtf, flair, fai = (tmp_path / name for name in ("reference.gtf", "flair.gtf", "ref.fa.fai"))
    reference, _, fetch = _example("+", "ACCGGA", "TATGGAGCT")
    attributes = ('gene_id "ENSG00000000001.1"; transcript_id "ENST00000000001.2"; '
                  'transcript_type "protein_coding"; protein_id "ENSP00000000001.1"; tag "MANE_Select";')

    def feature(kind, lo, hi, phase="."):
        return f"chr1\tfixture\t{kind}\t{lo}\t{hi}\t.\t+\t{phase}\t{attributes}\n"

    annotation = [feature("transcript", 1, 88)]
    genome = ["N"] * 100
    for lo, hi in reference.exons:
        annotation.append(feature("exon", lo, hi))
        genome[lo - 1:hi] = fetch("chr1", lo, hi)
    for lo, hi in reference.path.blocks(reference.start, reference.stop):
        annotation.append(feature("CDS", lo, hi, "0"))
    annotation += [feature("start_codon", 1, 3), feature("stop_codon", 86, 88)]
    gtf.write_text("".join(annotation))
    flair.write_text("".join(
        f'chr1\tFLAIR\texon\t{lo}\t{hi}\t.\t+\t.\ttranscript_id "model_ENSG00000000001.1";\n'
        for lo, hi in reference.exons if lo != 20
    ))
    fai.write_text("chr1\t100\t6\t100\t101\n")
    fai.with_suffix("").write_text(">chr1\n" + "".join(genome) + "\n")
    functional = tmp_path / "functional"
    functional.mkdir()
    catalog = tmp_path / "catalog.duckdb"
    with duckdb.connect(str(catalog)) as db:
        db.execute("CREATE TABLE catalog_info (key VARCHAR, value VARCHAR)")
        db.executemany("INSERT INTO catalog_info VALUES (?, ?)", [
            ("assembly", "GRCh38"), ("release", "fixture"),
            ("gtf_sha256", hashlib.sha256(gtf.read_bytes()).hexdigest()),
        ])
        db.execute("""
            CREATE TABLE candidates (
                chrom VARCHAR, lo UINTEGER, hi UINTEGER, strand VARCHAR,
                known BOOLEAN, frame_status VARCHAR, long_read_model_count UINTEGER
            )
        """)
        db.executemany("INSERT INTO candidates VALUES (?, ?, ?, ?, ?, ?, ?)", [
            ("chr1", 10, 39, "+", False, "compatible", 1),
            ("chr1", 11, 39, "+", False, "compatible", 0),
            ("chr1", 10, 19, "+", True, "compatible", 0),
        ])
        for partition in protein.PARTITIONS:
            db.execute("COPY (SELECT * FROM candidates WHERE chrom = ?) TO ? (FORMAT PARQUET)",
                       [partition, str(functional / f"{partition}.parquet")])

    config = {"gtf": gtf, "fai": fai, "release": "fixture", "catalog": catalog}
    root = tmp_path / "release"
    counts = protein.build(config, root, functional, flair, threads=1, jobs=jobs)
    assert counts["chr1"] == sum(counts.values()) == 2
    with duckdb.connect() as db:
        web = root / "web"
        result, = protein.load(db, web, "chr1.parquet", ("chr1", 10, 39, "+"))
        assert result["protein_label"] == "Predicted in-frame change"
        assert result["predictions"][0]["path_source"] == "flair"
        assert result["predictions"][0]["model_ids"] == ["model_ENSG00000000001.1"]
        result, = protein.load(db, web, "chr1.parquet", ("chr1", 11, 39, "+"))
        assert result["predictions"] == []
        assert result["unresolved_reason"]
        assert protein.load(db, web, "chr1.parquet", ("chr1", 10, 39, "-")) == []
        assert protein.load(db, web, "chr1.parquet", ("chr1", 10, 19, "+")) == []
        assert protein.load(db, web, "../../chr1.parquet", ("chr1", 10, 39, "+")) == []
