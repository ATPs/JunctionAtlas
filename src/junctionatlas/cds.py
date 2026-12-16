"""Build and read coding intervals from the GENCODE source used by the catalog."""

from __future__ import annotations

import csv
import hashlib
import os
import tempfile
from pathlib import Path

import duckdb

from .build import ATTRIBUTES, _copy_db, _input_text


SCHEMA_VERSION = "1"


def _catalog_identity(connection) -> dict:
    return dict(
        connection.execute(
            "SELECT key, value FROM catalog_info WHERE key IN ('release', 'assembly', 'gtf_sha256')"
        ).fetchall()
    )


def _write_intervals(gtf: Path, intervals: Path) -> None:
    with (
        _input_text(gtf) as source,
        intervals.open("w", encoding="utf-8", newline="") as out,
    ):
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for line_number, line in enumerate(source, start=1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t", 8)
            if len(fields) < 3 or fields[2] != "CDS":
                continue
            if len(fields) != 9:
                raise ValueError(f"{gtf.name}:{line_number}: invalid GTF CDS row width")
            chrom, _, _, start, end, _, strand, _, text = fields
            attrs = dict(ATTRIBUTES.findall(text))
            lo, hi = int(start), int(end)
            if not (
                attrs.get("gene_id")
                and attrs.get("transcript_id")
                and chrom
                and strand in {"+", "-"}
                and 1 <= lo <= hi <= 4294967295
            ):
                raise ValueError(f"{gtf.name}:{line_number}: invalid GTF CDS record")
            writer.writerow((attrs["gene_id"], attrs["transcript_id"], lo, hi))


def build_cds(config: dict) -> Path:
    """Validate the source against the read-only catalog and publish its CDS index."""
    catalog = Path(config["catalog"]).resolve(strict=True)
    gtf = Path(config["gtf"]).resolve(strict=True)
    index = catalog.with_suffix(".cds.duckdb")
    if index == gtf:
        raise ValueError("The CDS index output overlaps the GTF input.")
    with duckdb.connect(str(catalog), read_only=True, config={"threads": 1}) as db:
        identity = _catalog_identity(db)
    if identity.get("release") != str(config["release"]):
        raise ValueError("The CDS index release differs from the catalog release.")

    with tempfile.TemporaryDirectory(
        prefix=".junctionatlas-cds-", dir=index.parent
    ) as directory:
        staging = Path(directory)
        source_copy = staging / gtf.name
        digest = hashlib.sha256()
        with gtf.open("rb") as source, source_copy.open("wb") as destination:
            while chunk := source.read(1024 * 1024):
                digest.update(chunk)
                destination.write(chunk)
        if digest.hexdigest() != identity.get("gtf_sha256"):
            raise ValueError("The GTF SHA-256 differs from the catalog source.")

        intervals = staging / "intervals.tsv"
        _write_intervals(source_copy, intervals)
        database = staging / "cds.duckdb"
        with duckdb.connect(
            str(database),
            config={
                "threads": int(config.get("threads", 4)),
                "memory_limit": f"{int(config.get('memory_mb', 3072))} MiB",
            },
        ) as db:
            db.execute("""
                CREATE TABLE cds_info (key VARCHAR PRIMARY KEY, value VARCHAR NOT NULL);
                CREATE TEMP TABLE intervals (
                    gene_id VARCHAR NOT NULL, transcript_id VARCHAR NOT NULL,
                    lo UINTEGER NOT NULL, hi UINTEGER NOT NULL
                );
            """)
            _copy_db(db, "intervals", intervals)
            db.executemany(
                "INSERT INTO cds_info VALUES (?, ?)",
                [*identity.items(), ("schema_version", SCHEMA_VERSION)],
            )
            db.execute("""
                CREATE TABLE cds AS
                SELECT DISTINCT gene_id, transcript_id, lo, hi FROM intervals
                ORDER BY gene_id, transcript_id, lo, hi;
                CREATE INDEX cds_gene ON cds (gene_id);
                CHECKPOINT;
            """)
        os.replace(database, index)
    return index


def lookup(connection, config, gene_id, transcript_id=None) -> dict | None:
    """Return genomic CDS intervals by transcript, or None when the index is unavailable."""
    index = Path(config["catalog"]).resolve().with_suffix(".cds.duckdb")
    if not index.is_file():
        return None

    try:
        identity = _catalog_identity(connection)
        if identity.get("release") != str(config["release"]) or not identity.get(
            "gtf_sha256"
        ):
            return None
        with duckdb.connect(str(index), read_only=True, config={"threads": 1}) as db:
            if dict(db.execute("SELECT key, value FROM cds_info").fetchall()) != {
                **identity,
                "schema_version": SCHEMA_VERSION,
            }:
                return None
            where = "gene_id = ?"
            params = [gene_id]
            if transcript_id is not None:
                where += " AND transcript_id = ?"
                params.append(transcript_id)
            rows = db.execute(
                f"SELECT transcript_id, lo, hi FROM cds WHERE {where} ORDER BY transcript_id, lo, hi",
                params,
            ).fetchall()
    except (duckdb.Error, OSError):
        return None

    intervals = {}
    for transcript, lo, hi in rows:
        intervals.setdefault(transcript, []).append([lo, hi])
    return intervals
