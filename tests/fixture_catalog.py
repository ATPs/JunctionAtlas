"""A small multi-junction catalog with hand-computable read totals (see test_features)."""

import json
from pathlib import Path
import tempfile

import duckdb

from junctionatlas.build import build

GTF = (
    'chr1\tGTF\tgene\t50\t400\t.\t-\t.\tgene_id "ENSG000001.1"; gene_name "ALPHA";\n'
    'chr1\tGTF\texon\t50\t99\t.\t-\t.\tgene_id "ENSG000001.1"; transcript_id "ENST000001.1";\n'
    'chr1\tGTF\texon\t201\t400\t.\t-\t.\tgene_id "ENSG000001.1"; transcript_id "ENST000001.1";\n'
    'chr1\tGTF\tgene\t60\t480\t.\t+\t.\tgene_id "ENSG000002.1"; gene_name "BETA";\n'
    'chr1\tGTF\texon\t60\t99\t.\t+\t.\tgene_id "ENSG000002.1"; transcript_id "ENST000002.1";\n'
    'chr1\tGTF\texon\t201\t480\t.\t+\t.\tgene_id "ENSG000002.1"; transcript_id "ENST000002.1";\n'
    # A small gene without exons nested in ALPHA: the tightest containing gene wins.
    'chr1\tGTF\tgene\t90\t260\t.\t-\t.\tgene_id "ENSG000003.1"; gene_name "GAMMA";\n'
)
HGNC = (
    "symbol\tstatus\tensembl_gene_id\talias_symbol\tprev_symbol\n"
    "ALPHA\tApproved\tENSG000001\t\t\n"
    "BETA\tApproved\tENSG000002\t\t\n"
    "GAMMA\tApproved\tENSG000003\t\t\n"
)

# name: (id, start, end, strand, annotated, left_motif, right_motif)
SRA_JUNCTIONS = {
    "r60": (1, 60, 200, "-", 1, "ct", "ac"),
    "J": (2, 100, 200, "-", 1, "CT", "AC"),
    "Jplus": (3, 100, 200, "+", 1, "GT", "AG"),
    "left250": (4, 100, 250, "-", 0, "CT", "GC"),
    "plus300": (5, 100, 300, "+", 0, "gt", "ag"),
    "left450": (6, 100, 450, "-", 0, "GT", "AG"),
    "g300": (7, 120, 300, "-", 0, "ct", "ac"),
    "out500": (8, 300, 500, "-", 1, "CT", "AC"),
    "unknown": (9, 130, 170, "?", 0, "AA", "TT"),
}
J = {name: row[0] for name, row in SRA_JUNCTIONS.items()}
# rail_id -> {junction name: reads}
SRA_READS = {
    1: {"J": 20, "left250": 5, "r60": 2, "g300": 3, "left450": 1},
    2: {"J": 4, "left250": 4, "r60": 1, "left450": 7},
    3: {"left250": 30, "g300": 10, "out500": 5},
    4: {"J": 10, "r60": 10, "Jplus": 99, "plus300": 5},
    5: {"J": 50},
    6: {"r60": 8},
    7: {"unknown": 6},
    8: {"out500": 5},
}
GTEX_JUNCTIONS = {
    "r60": (101, 60, 200, "-", 1, "ct", "ac"),
    "g300": (102, 120, 300, "-", 0, "ct", "ac"),
    "J": (103, 100, 200, "-", 1, "CT", "AC"),
}
GTEX_READS = {
    1: {"J": 20, "r60": 8, "g300": 6},
    2: {"J": 3},
    3: {"r60": 15},
}

SRA_TSV = (
    "rail_id\texternal_id\tsample_acc\tstudy\tseq_type\tstudy_title\tjunction_count"
    "\tsample_title\tsample_name\texperiment_title\tsample_attributes\n"
    "1\tSRR1\tSRS1\tSRPA\tbulk\tStudy A\t9\tLiver biopsy 1\tS1\tExp1"
    "\tAlias;;a1|sex;;female|age;;45|tissue;;liver|INSDC status;;public|organism;;Homo sapiens"
    "|disease;;NA|ENA-FIRST-PUBLIC;;2015|description;;Protocol text\n"
    "2\tSRR2\tSRS2\tSRPA\tbulk\tStudy A\t7\t\tS2\tExp2\tGender;;male|treatment;;Missing: not collected\n"
    "3\tSRR3\tSRS3\tSRPB\tbulk\tStudy B\t8\t\t\tExperiment three\tbiomaterial_provider;;ATCC\n"
    "4\tSRR4\tSRS4\tSRPB\tbulk\tStudy B\t12\tK562 cells\tK562_BLOOD\tExp4\tcell_line;;K562|sex;;female\n"
    "5\tSRR5\tSRS5\tSRPB\tbulk\tStudy B\t0\tIneligible\tS5\tExp5\ttissue;;skin\n"
    "6\tSRR6\tSRS6\tSRPC\tbulk\tStudy C\t3\tSix\tS6\tExp6\t\n"
    "7\tSRR7\tSRS7\tSRPD\tbulk\tStudy D\t2\tSeven\tS7\tExp7\tage;;12\n"
    "8\tSRR8\tSRS8\tSRPD\tbulk\tStudy D\t1\tEight\tS8\tExp8\t\n"
)
CCLE_TSV = (
    "rail_id\trun_acc\tsample_acc\tstudy_acc\tsample_name\tstudy_title\tjunction_count"
    "\tsample_title\texperiment_title\tsample_attributes\n"
    "4\tSRR4\tSRS4\tSRPB\tK562_BLOOD\tCell line survey\t12\tK562_BLOOD\tRNAseq of K562"
    "\tage;;53|biomaterial_provider;;ATCC:CCL-243|cell_line;;K562"
    "|disease;;leukemia (chronic_myeloid_leukemia)|disease_stage;;metastasis"
    "|ethnicity;;Caucasian|sex;;female|tissue;;haematopoietic_and_lymphoid_tissue\n"
)
GTEX_TSV = (
    "rail_id\trun_acc\tSAMPID\tSUBJID\tSMTSD\tjunction_count\tSEX\tAGE\tDTHHRDY\tSMRIN\tSMCENTER\n"
    "1\tG1\tGTEX-A-1\tGTEX-A\tBrain - Cortex\t5\t1\t60-69\t0\t6.8\tB1\n"
    "2\tG2\tGTEX-B-1\tGTEX-B\tBrain - Cortex\t4\t2\t30-39\t4\t\t\n"
    "3\tG3\tGTEX-C-1\tGTEX-C\tLiver\t6\t\t\t\t7.1\tC1, A1\n"
)


def write_compilation(base, dataset, sample_tsv, junctions, reads):
    """Write one chr1 compilation. Reads are {rail_id: {junction name: count}}."""
    base = Path(base)
    (base / "junction").mkdir(parents=True, exist_ok=True)
    (base / "junction_reads").mkdir(exist_ok=True)
    (base / "samples.tsv").write_text(sample_tsv, encoding="utf-8")
    observations = [
        (junctions[name][0], rail, count)
        for rail, items in reads.items()
        for name, count in items.items()
    ]
    with duckdb.connect(config={"threads": 2}) as db:
        db.execute(
            """CREATE TABLE j (snaptron_id UINTEGER, chromosome VARCHAR, start UINTEGER,
               "end" UINTEGER, length UINTEGER, strand VARCHAR, annotated UTINYINT,
               left_motif VARCHAR, right_motif VARCHAR, left_annotated VARCHAR,
               right_annotated VARCHAR, samples_count UINTEGER, coverage_sum UINTEGER,
               coverage_avg DECIMAL(18,3), coverage_median DECIMAL(18,1),
               source_dataset_id UTINYINT)"""
        )
        for sid, start, end, strand, annotated, left, right in junctions.values():
            seen = [(r, n) for i, r, n in observations if i == sid]
            total = sum(n for _, n in seen)
            db.execute(
                "INSERT INTO j VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                [
                    sid,
                    "chr1",
                    start,
                    end,
                    end - start + 1,
                    strand,
                    annotated,
                    left,
                    right,
                    "0",
                    "0",
                    len(seen),
                    total,
                    total / max(len(seen), 1),
                    total / max(len(seen), 1),
                    1,
                ],
            )
        junction = base / "junction" / "junction_chr1.parquet"
        db.execute(
            "COPY (SELECT * FROM j ORDER BY snaptron_id) TO ? (FORMAT PARQUET)",
            [str(junction)],
        )
        group_rows = {}
        for group, kind in (
            ("1", "UTINYINT"),
            ("2", "UTINYINT"),
            ("3", "UTINYINT"),
            ("gt3", "UINTEGER"),
        ):
            part = [
                o
                for o in observations
                if (str(o[2]) == group if group != "gt3" else o[2] > 3)
            ]
            group_rows[group] = len(part)
            db.execute(
                f"CREATE OR REPLACE TABLE r (snaptron_id UINTEGER, rail_id UINTEGER, reads {kind})"
            )
            for o in part:
                db.execute("INSERT INTO r VALUES (?,?,?)", list(o))
            path = base / "junction_reads" / f"junction_reads_chr1_{group}.parquet"
            db.execute(
                "COPY (SELECT * FROM r ORDER BY snaptron_id, rail_id) TO ? (FORMAT PARQUET)",
                [str(path)],
            )
    reads_dir = base / "junction_reads"
    manifest = {
        "dataset": dataset,
        "status": "PASS",
        "chromosome_groups": ["chr1"],
        "available_chromosome_groups": ["chr1"],
        "read_groups": ["1", "2", "3", ">3"],
        "junction_rows": len(junctions),
        "sample_rows": len(observations),
        "junction_files": 1,
        "junction_reads_files": 4,
        "junction_bytes": junction.stat().st_size,
        "junction_reads_bytes": sum(
            p.stat().st_size for p in reads_dir.glob("*.parquet")
        ),
        "group_rows": group_rows,
    }
    (base / "_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")


def make_catalog(cleanup, extra=None):
    """Create and build the fixture. ``cleanup`` is addCleanup or addClassCleanup."""
    directory = tempfile.TemporaryDirectory()
    cleanup(directory.cleanup)
    root = Path(directory.name)
    (root / "reference.gtf").write_text(GTF, encoding="utf-8")
    (root / "hgnc.tsv").write_text(HGNC, encoding="utf-8")
    raw = root / "raw"
    write_compilation(raw / "srav3h", "srav3h", SRA_TSV, SRA_JUNCTIONS, SRA_READS)
    write_compilation(raw / "gtexv2", "gtexv2", GTEX_TSV, GTEX_JUNCTIONS, GTEX_READS)
    # CCLE has no junctions of its own here, but the build needs a valid partition.
    write_compilation(
        raw / "ccle", "ccle", CCLE_TSV, {"J": GTEX_JUNCTIONS["J"]}, {4: {"J": 4}}
    )
    config = {
        "raw": str(raw),
        "gtf": str(root / "reference.gtf"),
        "hgnc": str(root / "hgnc.tsv"),
        "catalog": str(root / "processed" / "test" / "catalog.duckdb"),
        "release": "test",
        "threads": 2,
        **(extra or {}),
    }
    build(config)
    return config
