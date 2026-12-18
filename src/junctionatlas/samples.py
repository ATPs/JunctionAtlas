"""Build and attach the optional sample metadata sidecar next to the catalog.

The sidecar holds display metadata for runs (title, curated attributes, sex, age and
cell-line facts). It is derived from the same ``samples.tsv`` files as the catalog and is
valid only for that exact catalog. Every feature that reads it must work without it.
"""

from __future__ import annotations

import csv
from contextlib import contextmanager
import hashlib
import os
from pathlib import Path
import re
import tempfile
from uuid import uuid4

import duckdb

from .build import _copy_db

SCHEMA_VERSION = "1"
DATASETS = ("srav3h", "srav1m", "ccle", "gtexv2")
CELL_LINE_FIELDS = (
    "disease",
    "site",
    "stage",
    "sex",
    "age",
    "ethnicity",
    "provider",
)
CANCER_TYPE_SQL = "coalesce(cl.site, 'Unknown site') || ' · ' || coalesce(cl.disease, 'Unknown disease')"
MAX_ATTRIBUTES = 600
MAX_VALUE = 200
MAX_TITLE = 300

# Sequence archive bookkeeping that never helps to identify a sample.
NOISE_KEYS = {
    "alias",
    "sample alias",
    "sample name",
    "title",
    "ena checklist",
    "broker name",
    "biosamplemodel",
    "sra accession",
    "submitter id",
    "submitter",
    "submitter handle",
    "external id",
    "bioproject_id",
    "alternate bioproject id",
    "gap_accession",
    "ncbi taxon id",
    "organism",
    "sop url",
}
NOISE_PREFIXES = ("insdc", "ena-", "ena ")
MISSING = re.compile(
    r"(?:na|n/a|n\.a\.|nan|null|not applicable|not available|not collected"
    r"|not determined|not provided|not known|not specified|missing(?::.*)?"
    r"|unknown|unspecified|-+|\?)",
    re.IGNORECASE,
)
HARDY = {
    "0": "Ventilator case",
    "1": "Violent and fast death",
    "2": "Fast death of natural causes",
    "3": "Intermediate death",
    "4": "Slow death",
}
SEX = {"1": "male", "2": "female"}


def index_path(config) -> Path:
    return Path(config["catalog"]).resolve().with_suffix(".samples.duckdb")


def is_missing(value) -> bool:
    return (
        value is None
        or not str(value).strip()
        or bool(MISSING.fullmatch(str(value).strip()))
    )


def tidy(value, limit):
    """Collapse whitespace and cut at the limit; None for empty or placeholder text."""
    if is_missing(value):
        return None
    text = " ".join(str(value).split())
    return text if len(text) <= limit else text[: limit - 1].rstrip() + "…"


def humanize(value):
    text = tidy(value, MAX_VALUE)
    return None if text is None else " ".join(text.replace("_", " ").split())


def parse_attributes(text) -> list[tuple[str, str]]:
    """Split "key;;value|key;;value" into pairs, dropping empty and placeholder values."""
    pairs = []
    for segment in (text or "").split("|"):
        key, separator, value = segment.partition(";;")
        key = " ".join(key.split())
        value = tidy(value, MAX_VALUE) if separator else None
        if key and value:
            pairs.append((key, value))
    return pairs


def render_attributes(pairs) -> str | None:
    """Join informative pairs as "key: value; key: value" within the length budget."""
    seen = set()
    kept = []
    for key, value in pairs:
        lowered = key.lower()
        if lowered in NOISE_KEYS or lowered.startswith(NOISE_PREFIXES):
            continue
        identity = (lowered, value.lower())
        if identity in seen:
            continue
        seen.add(identity)
        kept.append((key, value))
    # Free-text descriptions are long and rarely discriminate, so they go last.
    kept.sort(key=lambda pair: pair[0].lower() == "description")
    parts = []
    size = 0
    for key, value in kept:
        part = f"{key}: {value}"
        extra = len(part) + (2 if parts else 0)
        if size + extra > MAX_ATTRIBUTES:
            break
        parts.append(part)
        size += extra
    return "; ".join(parts) or None


def lookup_value(pairs, *names):
    for name in names:
        for key, value in pairs:
            if key.lower() == name:
                return tidy(value, 80)
    return None


def sra_row(rail_id, title, name, experiment, attributes):
    pairs = parse_attributes(attributes)
    first = next(
        (tidy(v, MAX_TITLE) for v in (title, name, experiment) if tidy(v, MAX_TITLE)),
        None,
    )
    return (
        (
            rail_id,
            first,
            render_attributes(pairs),
            lookup_value(pairs, "sex", "gender"),
            lookup_value(pairs, "age"),
        ),
        pairs,
    )


def gtex_row(rail_id, tissue, sex, age, hardy, rin, center):
    parts = []
    if hardy in HARDY:
        parts.append(f"Hardy scale: {HARDY[hardy]}")
    if tidy(rin, 20):
        parts.append(f"RIN: {tidy(rin, 20)}")
    if tidy(center, 40):
        parts.append(f"Center: {tidy(center, 40)}")
    return (
        rail_id,
        tidy(tissue, MAX_TITLE),
        "; ".join(parts) or None,
        SEX.get(sex),
        tidy(age, 20),
    )


def cell_line_row(label, name, pairs):
    """Facts about one CCLE line, keyed by the catalog's samples.cell_line label."""
    site = humanize(lookup_value(pairs, "tissue", "primary site", "primary_site"))
    if site is None and "_" in name:
        site = humanize(name.split("_", 1)[1].lower())
    return (
        label,
        humanize(lookup_value(pairs, "disease")),
        site,
        humanize(lookup_value(pairs, "disease_stage", "stage")),
        lookup_value(pairs, "sex", "gender"),
        lookup_value(pairs, "age"),
        lookup_value(pairs, "ethnicity"),
        lookup_value(pairs, "biomaterial_provider", "provider"),
    )


def _catalog_label(value):
    """Mirror build._value so ccle labels equal samples.cell_line."""
    if value is None:
        return None
    value = value.strip()
    return None if value.casefold() in {"", "na", "n/a", "null", "none"} else value


def _identity(connection, datasets=None) -> dict:
    info = dict(
        connection.execute(
            "SELECT key, value FROM catalog_info WHERE key IN ('release','assembly')"
        ).fetchall()
    )
    sources = dict(
        connection.execute("SELECT dataset, samples_sha256 FROM sources").fetchall()
    )
    names = DATASETS if datasets is None else datasets
    return {
        **info,
        "schema_version": SCHEMA_VERSION,
        **{f"sha256:{d}": sources[d] for d in names if d in sources},
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _read(db, path: Path, wanted):
    """Stream selected columns of a Snaptron TSV. Absent optional columns read as NULL."""
    present = {
        r[0]
        for r in db.execute(
            "DESCRIBE SELECT * FROM read_csv(?, delim='\\t', header=true, all_varchar=true, quote='')",
            [str(path)],
        ).fetchall()
    }
    if "rail_id" not in present:
        raise ValueError(f"{path}: missing rail_id")
    select = ", ".join(
        f'"{name}"' if name in present else f'NULL::VARCHAR AS "{name}"'
        for name in wanted
    )
    return db.execute(
        f"SELECT {select} FROM read_csv(?, delim='\\t', header=true, all_varchar=true, quote='')",
        [str(path)],
    )


def _write(cursor, handle, convert):
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    count = 0
    while batch := cursor.fetchmany(20000):
        for record in batch:
            for out in convert(record):
                writer.writerow(out)
                count += 1
    return count


def build_samples(config: dict) -> Path:
    """Validate sources against the catalog and atomically publish the sample index."""
    catalog = Path(config["catalog"]).resolve(strict=True)
    raw = Path(config["raw"]).resolve(strict=True)
    index = catalog.with_suffix(".samples.duckdb")
    if index.is_relative_to(raw):
        raise ValueError("The sample index output must be outside the raw inputs.")
    with duckdb.connect(str(catalog), read_only=True, config={"threads": 1}) as db:
        info = dict(db.execute("SELECT key, value FROM catalog_info").fetchall())
        if info.get("release") != str(config["release"]):
            raise ValueError(
                "The sample index release differs from the catalog release."
            )
        present = [
            d
            for d in DATASETS
            if db.execute(
                "SELECT 1 FROM samples WHERE dataset=? LIMIT 1", [d]
            ).fetchone()
        ]
        identity = _identity(db, present)
        ccle_labels = {
            r[0]
            for r in db.execute(
                "SELECT DISTINCT cell_line FROM samples WHERE dataset='ccle' AND cell_line IS NOT NULL"
            ).fetchall()
        }
    if not present:
        raise ValueError("The catalog has no dataset with a sample index.")

    with tempfile.TemporaryDirectory(
        prefix=".junctionatlas-samples-", dir=index.parent
    ) as directory:
        staging = Path(directory)
        database = staging / "samples.duckdb"
        counts = {}
        cell_lines = {}
        with duckdb.connect(
            str(database),
            config={
                "threads": int(config.get("threads", 4)),
                "memory_limit": f"{int(config.get('memory_mb', 3072))} MiB",
            },
        ) as db:
            db.execute("""
                CREATE TABLE index_info (key VARCHAR PRIMARY KEY, value VARCHAR NOT NULL);
                CREATE TABLE sample_info (
                    dataset VARCHAR NOT NULL, rail_id UINTEGER NOT NULL, title VARCHAR,
                    attributes VARCHAR, sex VARCHAR, age VARCHAR
                );
                CREATE TABLE cell_lines (
                    cell_line VARCHAR PRIMARY KEY, disease VARCHAR, site VARCHAR, stage VARCHAR,
                    sex VARCHAR, age VARCHAR, ethnicity VARCHAR, provider VARCHAR
                );
            """)
            for dataset in present:
                path = raw / dataset / "samples.tsv"
                if _sha256(path) != identity[f"sha256:{dataset}"]:
                    raise ValueError(
                        f"{dataset}: samples.tsv differs from the catalog source."
                    )
                out = staging / f"{dataset}.tsv"
                if dataset == "gtexv2":
                    cursor = _read(
                        db,
                        path,
                        (
                            "rail_id",
                            "SMTSD",
                            "SEX",
                            "AGE",
                            "DTHHRDY",
                            "SMRIN",
                            "SMCENTER",
                        ),
                    )

                    def convert(r, dataset=dataset):
                        yield (dataset, *gtex_row(int(r[0]), *r[1:]))

                else:
                    cursor = _read(
                        db,
                        path,
                        (
                            "rail_id",
                            "sample_title",
                            "sample_name",
                            "experiment_title",
                            "sample_attributes",
                        ),
                    )

                    def convert(r, dataset=dataset):
                        row, pairs = sra_row(int(r[0]), r[1], r[2], r[3], r[4])
                        if dataset == "ccle":
                            label = _catalog_label(r[2])
                            if label and label not in cell_lines:
                                cell_lines[label] = cell_line_row(label, label, pairs)
                        yield (dataset, *row)

                with out.open("w", encoding="utf-8", newline="") as handle:
                    counts[dataset] = _write(cursor, handle, convert)
                _copy_db(db, "sample_info", out)
                out.unlink()
            missing = sorted(ccle_labels - cell_lines.keys())
            if missing:
                raise ValueError(
                    f"{len(missing)} catalog cell lines have no CCLE metadata: {missing[:3]}"
                )
            if cell_lines:
                table = staging / "cell_lines.tsv"
                with table.open("w", encoding="utf-8", newline="") as handle:
                    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                    writer.writerows(cell_lines.values())
                _copy_db(db, "cell_lines", table)
            db.executemany(
                "INSERT INTO index_info VALUES (?, ?)", list(identity.items())
            )
            db.execute("CHECKPOINT")
        os.replace(database, index)
    return index


def attached(connection, config, *, enabled=True):
    return _attached(connection, index_path(config), enabled)


def grouping_index(connection, config, dataset):
    """Only human SRA has a run grouping release."""
    index = Path(config["catalog"]).resolve().with_suffix(".groups.duckdb")
    return _attached(connection, index, dataset == "srav3h", grouping=True)


@contextmanager
def _attached(connection, index, enabled, *, grouping=False):
    """Yield the alias of the read-only sample index when it is usable.

    DuckDB shares attachments across connections to the same catalog. Each
    attachment gets its own alias so concurrent requests can close independently.
    """
    if not enabled:
        yield None
        return
    if not index.is_file():
        yield None
        return
    alias = f"ja_samples_{uuid4().hex}"
    try:
        try:
            literal = str(index).replace("'", "''")
            connection.execute(f"ATTACH '{literal}' AS {alias} (READ_ONLY)")
            stored = dict(
                connection.execute(
                    f"SELECT key, value FROM {alias}.index_info"
                ).fetchall()
            )
            datasets = (
                ["srav3h"]
                if grouping
                else [k[7:] for k in stored if k.startswith("sha256:")]
            )
            ready = stored == _identity(connection, datasets)
            if grouping and ready:
                # Reject incomplete copies before joining the otherwise optional index.
                connection.execute(
                    f"SELECT dataset,rail_id,labels,donor_id FROM {alias}.run_metadata LIMIT 0"
                )
                connection.execute(
                    f"SELECT study,strategy,assessment,fields FROM {alias}.study_metadata LIMIT 0"
                )
                connection.execute(f"""SELECT study,strategy,comparison_id,group_a,group_b,
                    grouping_field,a_ids,b_ids,a_samples,b_samples FROM {alias}.comparison_presets LIMIT 0""")
        except (duckdb.Error, OSError, KeyError):
            ready = False
        yield alias if ready else None
    finally:
        try:
            connection.execute(f"DETACH DATABASE IF EXISTS {alias}")
        except duckdb.Error:
            pass


def has_cancer_types(connection, sample_db):
    return bool(
        sample_db
        and connection.execute(
            f"SELECT 1 FROM {sample_db}.index_info WHERE key='sha256:ccle'"
        ).fetchone()
    )
