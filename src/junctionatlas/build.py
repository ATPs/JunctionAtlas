"""Build the local reference and observation metadata catalog."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import logging
import os
import re
import tempfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import duckdb

LOGGER = logging.getLogger(__name__)
SCHEMA_VERSION = "1"
REQUIRED_DATASETS = ("gtexv2", "srav3h", "ccle")
OPTIONAL_DATASETS = ("tcgav2", "encode1159")
READ_GROUPS = ("1", "2", "3", "gt3")
ATTRIBUTES = re.compile(r'(?:^|;\s*)(gene_id|gene_name|transcript_id) "([^"]+)"')
IS_CONTIG = re.compile(r"chr[A-Za-z0-9_.-]+|other")

SCHEMA = """
CREATE TABLE catalog_info (key VARCHAR PRIMARY KEY, value VARCHAR NOT NULL);
CREATE TABLE genes (
    gene_id VARCHAR PRIMARY KEY, symbol VARCHAR NOT NULL, chrom VARCHAR NOT NULL,
    lo UINTEGER NOT NULL, hi UINTEGER NOT NULL, strand VARCHAR NOT NULL
);
CREATE TABLE aliases (alias VARCHAR NOT NULL, gene_id VARCHAR NOT NULL);
CREATE TABLE exons (
    gene_id VARCHAR NOT NULL, transcript_id VARCHAR NOT NULL, chrom VARCHAR NOT NULL,
    lo UINTEGER NOT NULL, hi UINTEGER NOT NULL, strand VARCHAR NOT NULL
);
CREATE TABLE samples (
    dataset VARCHAR NOT NULL, rail_id UINTEGER NOT NULL, run VARCHAR, sample_id VARCHAR,
    donor VARCHAR, study VARCHAR, tissue VARCHAR, cell_line VARCHAR, strategy VARCHAR,
    junction_count BIGINT,
    PRIMARY KEY (dataset, rail_id)
);
CREATE TABLE sources (
    dataset VARCHAR PRIMARY KEY, manifest_sha256 VARCHAR NOT NULL, samples_sha256 VARCHAR NOT NULL
);
CREATE TABLE junction_files (
    dataset VARCHAR NOT NULL, chrom VARCHAR NOT NULL, read_group VARCHAR NOT NULL,
    rows BIGINT NOT NULL, bytes BIGINT NOT NULL, relative_path VARCHAR NOT NULL,
    PRIMARY KEY (dataset, chrom, read_group)
);
"""

JUNCTION_FIELDS = (
    ("snaptron_id", "UINTEGER"),
    ("chromosome", "VARCHAR"),
    ("start", "UINTEGER"),
    ("end", "UINTEGER"),
    ("length", "UINTEGER"),
    ("strand", "VARCHAR"),
    ("annotated", "UTINYINT"),
    ("left_motif", "VARCHAR"),
    ("right_motif", "VARCHAR"),
    ("left_annotated", "VARCHAR"),
    ("right_annotated", "VARCHAR"),
    ("samples_count", "UINTEGER"),
    ("coverage_sum", "UINTEGER"),
    ("coverage_avg", "DECIMAL(18,3)"),
    ("coverage_median", "DECIMAL(18,1)"),
    ("source_dataset_id", "UTINYINT"),
)

# Source columns in sample-table order after the dataset and rail_id.
SAMPLE_FIELDS = {
    "gtexv2": ("run_acc", "SAMPID", "SUBJID", None, "SMTSD", None, None),
    "srav1m": ("external_id", "sample_acc", None, "study", None, None, "seq_type"),
    "srav3h": ("external_id", "sample_acc", None, "study", None, None, "seq_type"),
    "ccle": ("run_acc", "sample_acc", None, "study_acc", None, "sample_name", None),
    "tcgav2": (
        "external_id",
        "gdc_cases.samples.submitter_id",
        "gdc_cases.submitter_id",
        "gdc_cases.project.project_id",
        "gdc_cases.project.primary_site",
        None,
        None,
    ),
    "encode1159": (
        "sample accession",
        None,
        None,
        "Experiment accession",
        "Biosample term name",
        None,
        None,
    ),
}
STUDY_TITLES = {
    "srav3h": "study_title",
    "srav1m": "study_title",
    "ccle": "study_title",
    "tcgav2": "gdc_cases.project.name",
}


def _input_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open(encoding="utf-8", newline="")


def _tsv(path: Path):
    return path.open("w", encoding="utf-8", newline="")


def _copy_db(connection, table: str, path: Path) -> None:
    connection.execute(
        f"COPY {table} FROM ? (FORMAT CSV, HEADER FALSE, DELIMITER '\t', NULL '')",
        [str(path)],
    )


def _copy_gtf(connection, gtf: Path, staging: Path) -> None:
    genes = staging / "genes.tsv"
    exons = staging / "exons.tsv"
    with (
        _input_text(gtf) as source,
        _tsv(genes) as gene_stream,
        _tsv(exons) as exon_stream,
    ):
        gene_writer = csv.writer(gene_stream, delimiter="\t", lineterminator="\n")
        exon_writer = csv.writer(exon_stream, delimiter="\t", lineterminator="\n")
        for line_number, line in enumerate(source, start=1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{gtf}:{line_number}: invalid GTF row width")
            chrom, _, feature, start, end, _, strand, _, text = fields
            if feature not in {"gene", "exon"}:
                continue
            attrs = dict(ATTRIBUTES.findall(text))
            lo, hi = int(start), int(end)
            id_field = "gene_name" if feature == "gene" else "transcript_id"
            if not (
                attrs.get("gene_id")
                and attrs.get(id_field)
                and chrom
                and 1 <= lo <= hi
                and strand in {"+", "-"}
            ):
                raise ValueError(f"{gtf}:{line_number}: invalid GTF {feature}")
            row = (attrs["gene_id"], attrs[id_field], chrom, lo, hi, strand)
            (gene_writer if feature == "gene" else exon_writer).writerow(row)
    _copy_db(connection, "genes", genes)
    _copy_db(connection, "exons", exons)
    invalid_exon = connection.execute("""
        SELECT e.transcript_id FROM exons e LEFT JOIN genes g USING (gene_id)
        WHERE g.gene_id IS NULL OR e.chrom <> g.chrom OR e.strand <> g.strand
           OR e.lo < g.lo OR e.hi > g.hi
        LIMIT 1
    """).fetchone()
    if invalid_exon:
        raise ValueError(f"GTF exon does not agree with its gene: {invalid_exon[0]}")
    connection.execute("""
        CREATE TABLE introns AS
        WITH ordered AS (
            SELECT *, max(hi) OVER (
                PARTITION BY gene_id, transcript_id, chrom, strand
                ORDER BY lo, hi ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
            ) AS previous_hi
            FROM exons
        )
        SELECT chrom, (previous_hi + 1)::UINTEGER AS lo, (ordered.lo - 1)::UINTEGER AS hi,
               strand, gene_id, transcript_id
        FROM ordered WHERE ordered.lo > previous_hi + 1
        ORDER BY chrom, lo, hi, strand, gene_id, transcript_id
    """)
    if not all(
        connection.execute(f"SELECT EXISTS (FROM {table})").fetchone()[0]
        for table in ("genes", "exons", "introns")
    ):
        raise ValueError("GTF must supply genes, exons and introns")


def _copy_aliases(connection, hgnc: Path, staging: Path) -> None:
    alias_file = staging / "hgnc.tsv"
    columns = {"symbol", "status", "ensembl_gene_id", "alias_symbol", "prev_symbol"}
    with _input_text(hgnc) as stream, _tsv(alias_file) as out:
        reader = csv.DictReader(stream, delimiter="\t")
        if not columns.issubset(reader.fieldnames or []):
            raise ValueError(f"{hgnc}: missing HGNC columns")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        entries = 0
        for row in reader:
            if None in row or any(row[key] is None for key in columns):
                raise ValueError(f"{hgnc}:{reader.line_num}: invalid HGNC row width")
            if row["status"] != "Approved":
                continue
            symbol = row["symbol"]
            if not symbol:
                raise ValueError(f"{hgnc}:{reader.line_num}: missing approved symbol")
            alternatives = [
                symbol,
                *row["alias_symbol"].split("|"),
                *row["prev_symbol"].split("|"),
            ]
            for alias in filter(None, alternatives):
                writer.writerow((row["ensembl_gene_id"], symbol, alias.upper()))
                entries += 1
        if not entries:
            raise ValueError(f"{hgnc}: no approved symbols")
    connection.execute(
        "CREATE TEMP TABLE hgnc (base_gene_id VARCHAR, symbol VARCHAR, alias VARCHAR)"
    )
    _copy_db(connection, "hgnc", alias_file)
    linked = connection.execute("""
        INSERT INTO aliases
        SELECT DISTINCT h.alias, g.gene_id
        FROM hgnc h JOIN genes g ON split_part(g.gene_id, '.', 1) = h.base_gene_id
        UNION
        SELECT DISTINCT h.alias, g.gene_id
        FROM hgnc h JOIN genes g ON upper(h.symbol) = upper(g.symbol)
        WHERE h.base_gene_id IS NULL
    """).fetchone()[0]
    if not linked:
        raise ValueError("HGNC annotations could not be mapped to GENCODE")
    connection.execute("""
        INSERT INTO aliases
        SELECT upper(symbol), gene_id FROM genes g
        WHERE NOT EXISTS (
            SELECT 1 FROM aliases a WHERE a.gene_id = g.gene_id AND a.alias = upper(g.symbol)
        )
    """)


def _study_fields(dataset: str) -> set[str]:
    fields = {name for name in SAMPLE_FIELDS[dataset] if name is not None}
    fields.update(("rail_id", "junction_count"))
    if dataset in STUDY_TITLES:
        fields.add(STUDY_TITLES[dataset])
    if dataset == "encode1159":
        fields.add("Biosample type")
    return fields


def _value(row: list[str], index: dict[str, int], field: str | None) -> str | None:
    if field is None:
        return None
    value = row[index[field]].strip()
    return value if value.casefold() not in {"", "na", "n/a", "null", "none"} else None


def _copy_samples(connection, base: Path, dataset: str, staging: Path) -> str:
    path = base / "samples.tsv"
    samples = staging / "samples.tsv"
    titles = staging / "titles.tsv"
    digest = hashlib.sha256()
    with path.open("rb") as stream, _tsv(samples) as out, _tsv(titles) as title_out:
        heading = stream.readline()
        digest.update(heading)
        names = heading.decode("utf-8-sig").rstrip("\r\n").split("\t")
        index = {name: column for column, name in enumerate(names)}
        absent = _study_fields(dataset) - index.keys()
        if absent:
            raise ValueError(f"{path}: missing fields {sorted(absent)}")
        selected = _study_fields(dataset)
        if any(names.count(name) != 1 for name in selected):
            raise ValueError(f"{path}: duplicate required fields")

        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        title_writer = csv.writer(title_out, delimiter="\t", lineterminator="\n")
        rail_ids = set()
        for lineno, line in enumerate(stream, start=2):
            digest.update(line)
            # The Snaptron TSV uses literal quotes, including within study titles.
            row = line.decode("utf-8").rstrip("\r\n").split("\t")
            if len(row) != len(names):
                raise ValueError(
                    f"{path}:{lineno}: expected {len(names)} tab fields, got {len(row)}"
                )
            rail_id = int(row[index["rail_id"]])
            if not 0 <= rail_id <= 2**32 - 1 or rail_id in rail_ids:
                raise ValueError(
                    f"{path}:{lineno}: invalid or duplicate rail ID {rail_id}"
                )
            rail_ids.add(rail_id)
            count = _value(row, index, "junction_count")
            if count is not None and not 0 <= int(count) < 2**63:
                raise ValueError(f"{path}:{lineno}: invalid junction count")
            run, sample_id, donor, study, tissue, cell_line, strategy = (
                _value(row, index, field) for field in SAMPLE_FIELDS[dataset]
            )
            if dataset in {"gtexv2", "ccle", "tcgav2", "encode1159"}:
                strategy = "bulk"
            if dataset == "gtexv2":
                study = "GTEx"
            if dataset in ("srav3h", "srav1m") and strategy:
                strategy = strategy.casefold().replace("-", "").replace("_", "")
                if strategy not in {"bulk", "smartseq"}:
                    strategy = None
            if dataset == "encode1159":
                biosample_type = _value(row, index, "Biosample type")
                if biosample_type in {"cell line", "immortalized cell line"}:
                    tissue, cell_line = None, tissue
                elif biosample_type != "tissue":
                    tissue = None
            writer.writerow(
                (
                    dataset,
                    rail_id,
                    run,
                    sample_id,
                    donor,
                    study,
                    tissue,
                    cell_line,
                    strategy,
                    count,
                )
            )
            title = _value(row, index, STUDY_TITLES.get(dataset))
            if dataset == "gtexv2":
                title = "Genotype-Tissue Expression (GTEx) Project"
            if study and title:
                title_writer.writerow((dataset, study, title))
        if not rail_ids:
            raise ValueError(f"{path}: empty sample table")
    _copy_db(connection, "samples", samples)
    if titles.stat().st_size:
        _copy_db(connection, "study_titles", titles)
    return digest.hexdigest()


def _partition_index(connection, raw: Path, dataset: str, manifest: dict) -> list[str]:
    groups = manifest["chromosome_groups"]
    if not (
        groups
        and len(groups) == len(set(groups))
        and all(IS_CONTIG.fullmatch(c) for c in groups)
    ):
        raise ValueError(f"{dataset}: invalid chromosome groups in manifest")
    if sorted(groups) != sorted(manifest["available_chromosome_groups"]):
        raise ValueError(f"{dataset}: chromosome files are incomplete")
    if manifest["read_groups"] != ["1", "2", "3", ">3"]:
        raise ValueError(f"{dataset}: unexpected read groups")
    expected = {}
    for chrom in groups:
        expected[str(raw / dataset / "junction" / f"junction_{chrom}.parquet")] = (
            chrom,
            "junction",
        )
        for group in READ_GROUPS:
            path = (
                raw
                / dataset
                / "junction_reads"
                / f"junction_reads_{chrom}_{group}.parquet"
            )
            expected[str(path)] = (chrom, group)
    for part in ("junction", "junction_reads"):
        directory = raw / dataset / part
        actual = {str(path) for path in directory.glob("*.parquet") if path.is_file()}
        matches = {name for name in expected if Path(name).parent == directory}
        if actual != matches:
            raise ValueError(
                f"{dataset}/{part}: {len(matches - actual)} missing and "
                f"{len(actual - matches)} unexpected Parquet partitions"
            )
    paths = list(expected)
    schema_by_file = defaultdict(list)
    for name, field, dtype in connection.execute(
        """
        SELECT file_name, name, duckdb_type FROM parquet_schema(?) WHERE num_children IS NULL
    """,
        [paths],
    ).fetchall():
        schema_by_file[name].append((field, dtype))

    expected_junction = list(JUNCTION_FIELDS)
    if dataset == "encode1159":
        expected_junction[-2] = ("coverage_median", "DECIMAL(18,3)")
    for name, (_, group) in expected.items():
        if group == "junction":
            schema = expected_junction
        else:
            read_type = "UINTEGER" if group == "gt3" else "UTINYINT"
            schema = [
                ("snaptron_id", "UINTEGER"),
                ("rail_id", "UINTEGER"),
                ("reads", read_type),
            ]
        if schema_by_file[name] != schema:
            raise ValueError(f"{name}: Parquet schema mismatch")

    totals = defaultdict(int)
    byte_totals = defaultdict(int)
    file_totals = defaultdict(int)
    records = []
    for name, rows, nbytes in connection.execute(
        """
        SELECT file_name, num_rows, file_size_bytes FROM parquet_file_metadata(?)
    """,
        [paths],
    ).fetchall():
        chrom, group = expected[name]
        family = "junction" if group == "junction" else "junction_reads"
        totals[group] += rows
        byte_totals[family] += nbytes
        file_totals[family] += 1
        records.append(
            (dataset, chrom, group, rows, nbytes, str(Path(name).relative_to(raw)))
        )

    checks = {
        "junction_rows": totals["junction"],
        "sample_rows": sum(totals[group] for group in READ_GROUPS),
        "junction_files": file_totals["junction"],
        "junction_reads_files": file_totals["junction_reads"],
        "junction_bytes": byte_totals["junction"],
        "junction_reads_bytes": byte_totals["junction_reads"],
        "group_rows": {group: totals[group] for group in READ_GROUPS},
    }
    for key, observed in checks.items():
        if observed != manifest[key]:
            raise ValueError(f"{dataset}: Parquet metadata differs from manifest {key}")
    connection.executemany(
        "INSERT INTO junction_files VALUES (?, ?, ?, ?, ?, ?)", records
    )
    return [name for name, (_, group) in expected.items() if group != "junction"]


def _validate_mappings(connection, dataset: str, paths: list[str]) -> None:
    missing = connection.execute(
        """
        SELECT observed.rail_id
        FROM (SELECT DISTINCT rail_id FROM read_parquet(?, union_by_name=true)) AS observed
        ANTI JOIN (SELECT rail_id FROM samples WHERE dataset = ?) AS catalog USING (rail_id)
        LIMIT 1
    """,
        [paths, dataset],
    ).fetchone()
    if missing:
        raise ValueError(
            f"{dataset}: observation rail ID {missing[0]} has no sample mapping"
        )


def _link_studies(connection) -> None:
    unmatched_run = connection.execute("""
        SELECT c.run, c.rail_id, count(s.rail_id)
        FROM (SELECT run, rail_id FROM samples WHERE dataset = 'ccle') c
        LEFT JOIN (SELECT run, rail_id FROM samples WHERE dataset = 'srav3h') s ON c.run = s.run
        GROUP BY c.run, c.rail_id
        HAVING count(s.rail_id) <> 1 OR min(s.rail_id) <> c.rail_id
        LIMIT 1
    """).fetchone()
    if unmatched_run:
        raise ValueError(
            f"CCLE public run mapping is missing or ambiguous: {unmatched_run}"
        )
    connection.execute("""
        UPDATE samples AS s SET cell_line = c.cell_line
        FROM samples AS c
        WHERE c.dataset = 'ccle' AND s.dataset = 'srav3h' AND s.rail_id = c.rail_id
    """)
    connection.execute("""
        CREATE TABLE studies AS
        WITH titles AS (
            SELECT dataset, study, title FROM study_titles
            GROUP BY dataset, study, title
            QUALIFY row_number() OVER (PARTITION BY dataset, study ORDER BY count(*) DESC, title) = 1
        )
        SELECT DISTINCT s.dataset, s.study, t.title
        FROM samples AS s LEFT JOIN titles AS t USING (dataset, study)
        WHERE s.study IS NOT NULL
    """)


def build(config: dict) -> Path:
    """Validate source data and atomically publish the configured DuckDB catalog."""
    raw = Path(config["raw"]).resolve(strict=True)
    gtf = Path(config["gtf"]).resolve(strict=True)
    mouse = config.get("species") == "mouse"
    hgnc = None if mouse else Path(config["hgnc"]).resolve(strict=True)
    assembly = "GRCm38" if mouse else "GRCh38"
    with _input_text(gtf) as stream:
        description = stream.readline()
        if description.startswith("##description:") and assembly not in description:
            raise ValueError(f"GTF description does not match {assembly}")
    configured = Path(config["catalog"])
    catalog = configured.parent.resolve() / configured.name
    if catalog.is_relative_to(raw) or catalog in {gtf, hgnc}:
        raise ValueError("catalog output must be outside the raw and annotation inputs")
    catalog.parent.mkdir(parents=True, exist_ok=True)
    datasets = (
        ("srav1m",)
        if mouse
        else (
            *REQUIRED_DATASETS,
            *(ds for ds in OPTIONAL_DATASETS if (raw / ds).exists()),
        )
    )

    with tempfile.TemporaryDirectory(
        prefix=".junctionatlas-", dir=catalog.parent
    ) as directory:
        staging = Path(directory)
        database = staging / "catalog.duckdb"
        with duckdb.connect(
            str(database),
            config={
                "threads": int(config.get("threads", 4)),
                "memory_limit": f"{int(config.get('memory_mb', 3072))} MiB",
            },
        ) as connection:
            connection.execute("SET enable_progress_bar = false")
            connection.execute(SCHEMA)
            connection.execute("""
                CREATE TEMP TABLE study_titles (dataset VARCHAR, study VARCHAR, title VARCHAR)
            """)
            observation_paths = {}
            for dataset in datasets:
                LOGGER.info("Indexing %s metadata and Parquet manifests", dataset)
                base = raw / dataset
                manifest_bytes = (base / "_manifest.json").read_bytes()
                manifest = json.loads(manifest_bytes)
                if (
                    manifest.get("dataset") != dataset
                    or manifest.get("status") != "PASS"
                ):
                    raise ValueError(
                        f"{dataset}: manifest dataset or validation status mismatch"
                    )
                observation_paths[dataset] = _partition_index(
                    connection, raw, dataset, manifest
                )
                samples_sha = _copy_samples(connection, base, dataset, staging)
                connection.execute(
                    "INSERT INTO sources VALUES (?, ?, ?)",
                    [
                        dataset,
                        hashlib.sha256(manifest_bytes).hexdigest(),
                        samples_sha,
                    ],
                )
            _link_studies(connection)
            LOGGER.info("Indexing %s gene models", assembly)
            _copy_gtf(connection, gtf, staging)
            if hgnc:
                _copy_aliases(connection, hgnc, staging)
            else:
                connection.execute(
                    "INSERT INTO aliases SELECT upper(symbol),gene_id FROM genes"
                )
            for dataset, paths in observation_paths.items():
                LOGGER.info("Checking all %s observation rail ID mappings", dataset)
                _validate_mappings(connection, dataset, paths)
            with gtf.open("rb") as stream:
                gtf_hash = hashlib.file_digest(stream, "sha256").hexdigest()
            hgnc_hash = ""
            if hgnc:
                with hgnc.open("rb") as stream:
                    hgnc_hash = hashlib.file_digest(stream, "sha256").hexdigest()
            info = {
                "schema_version": SCHEMA_VERSION,
                "release": str(config["release"]),
                "assembly": assembly,
                "reference": str(config.get("reference", gtf.name)),
                "gtf_sha256": gtf_hash,
                "hgnc_sha256": hgnc_hash,
                "built_utc": datetime.now(timezone.utc).isoformat(),
            }
            connection.executemany(
                "INSERT INTO catalog_info VALUES (?, ?)", list(info.items())
            )
            connection.execute("""
                CREATE INDEX aliases_lookup ON aliases (alias);
                CREATE INDEX exon_gene ON exons (gene_id);
                CREATE INDEX exon_transcript ON exons (transcript_id);
                CHECKPOINT;
            """)
        os.replace(database, catalog)
    LOGGER.info("Published %s", catalog)
    return catalog
