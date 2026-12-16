"""Build GRCm39 annotations alongside the existing GRCm38 observation catalog."""

from datetime import datetime, timezone
import hashlib
import logging
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from .build import SCHEMA, SCHEMA_VERSION, _copy_gtf, _input_text


LOGGER = logging.getLogger(__name__)
OBSERVATION_ASSEMBLY = "GRCm38"
REFERENCE_ASSEMBLY = "GRCm39"


def _copy_observation_metadata(connection, source, release):
    # ATTACH requires a SQL path literal. The source is a local read-only database.
    path = str(source).replace("'", "''")
    connection.execute(f"ATTACH '{path}' AS observations (READ_ONLY)")
    identity = dict(
        connection.execute(
            "SELECT key, value FROM observations.catalog_info"
        ).fetchall()
    )
    if (
        identity.get("assembly") != OBSERVATION_ASSEMBLY
        or identity.get("release") != release
        or identity.get("schema_version") != SCHEMA_VERSION
    ):
        raise ValueError(
            "The observation catalog must be GRCm38 from the same release and schema."
        )
    if connection.execute("SELECT dataset FROM observations.sources").fetchall() != [
        ("srav1m",)
    ]:
        raise ValueError(
            "The GRCm38 catalog must supply the mouse SRA observation source."
        )
    for table in ("samples", "sources", "junction_files"):
        connection.execute(
            f"INSERT INTO {table} BY NAME SELECT * FROM observations.{table}"
        )
    connection.execute("CREATE TABLE studies AS SELECT * FROM observations.studies")
    connection.execute("DETACH observations")


def build_reference(config: dict) -> Path:
    """Publish a new GRCm39 reference catalog using validated GRCm38 source metadata."""
    if config.get("species") != "mouse" or config.get("assembly") != REFERENCE_ASSEMBLY:
        raise ValueError("The new reference catalog must use mouse GRCm39.")
    gtf = Path(config["gtf"]).resolve(strict=True)
    source = Path(config["source_catalog"]).resolve(strict=True)
    raw = Path(config["raw"]).resolve(strict=True)
    release = str(config["release"])
    configured = Path(config["catalog"])
    catalog = configured.parent.resolve() / configured.name
    if catalog.resolve() in (source, gtf) or catalog.resolve().is_relative_to(raw):
        raise ValueError(
            "The reference catalog output must be separate from its source files."
        )
    catalog.parent.mkdir(parents=True, exist_ok=True)

    with TemporaryDirectory(
        prefix=".junctionatlas-reference-", dir=catalog.parent
    ) as directory:
        staging = Path(directory)
        local_gtf = staging / gtf.name
        digest = hashlib.sha256()
        with gtf.open("rb") as annotation, local_gtf.open("wb") as copied:
            while data := annotation.read(1024 * 1024):
                digest.update(data)
                copied.write(data)
        with _input_text(local_gtf) as stream:
            description = stream.readline()
            if (
                description.startswith("##description:")
                and REFERENCE_ASSEMBLY not in description
            ):
                raise ValueError("The GTF description does not match GRCm39.")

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
            _copy_observation_metadata(connection, source, release)
            LOGGER.info("Indexing %s gene models", REFERENCE_ASSEMBLY)
            _copy_gtf(connection, local_gtf, staging)
            connection.execute(
                "INSERT INTO aliases SELECT upper(symbol), gene_id FROM genes"
            )
            info = {
                "schema_version": SCHEMA_VERSION,
                "release": release,
                "assembly": REFERENCE_ASSEMBLY,
                "observation_assembly": OBSERVATION_ASSEMBLY,
                "reference": str(config.get("reference", gtf.name)),
                "gtf_sha256": digest.hexdigest(),
                "hgnc_sha256": "",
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
