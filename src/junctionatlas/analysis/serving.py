"""Bounded queries over a compatible, precomputed human evidence release."""

import csv
from dataclasses import dataclass
from decimal import Decimal
from io import StringIO
import json
import math
from pathlib import Path
import re

from duckdb import Error as DuckDBError

from ..locus import rows
from ..query import QueryError, RegionTooLarge, Unavailable, parse_region


MAX_SPAN = 2_000_000
MAX_COORD = 2**32 - 1
MAX_LIMIT = 250
PARTITIONS = frozenset(f"chr{i}" for i in range(1, 23)) | {"chrX", "chrY"}
BADGES = (
    "Differential",
    "Switch",
    "Recurrent",
    "High usage",
    "Tissue enriched",
    "Hotspot",
    "Repeated direction",
    "Unannotated",
)
COORDS = ("chrom", "lo", "hi", "strand")
SUMMARY = COORDS + (
    "symbol",
    "known",
    "motif",
    "site_class",
    "n1",
    "n2",
    "n4",
    "n10",
    "n20",
    "reads",
    "samples",
    "donors",
    "studies",
    "replicated_studies",
    "rank_score",
    "badges",
    "site",
    "cid",
    "arm_a",
    "arm_b",
    "delta",
    "adjusted",
    "peak_label",
    "peak_usage",
    "competitors",
)
EFFECT_DETAILS = (
    "n_a",
    "n_b",
    "usage_a",
    "usage_b",
    "ci_low",
    "ci_high",
    "p",
    "method",
    "study",
)
PROFILES = COORDS + (
    "site",
    "gid",
    "study",
    "field",
    "label",
    "eligible",
    "covered",
    "detected",
    "conditional",
    "reads",
    "depth",
    "mean",
    "median",
    "q1",
    "q3",
)
EFFECTS = (
    COORDS + ("site", "cid", "arm_a", "arm_b", "delta", "adjusted") + EFFECT_DETAILS
)
REGISTRY = (
    "cid",
    "study",
    "field",
    "method",
    "arm_a",
    "arm_b",
    "unit",
    "design",
    "source",
    "results",
)
COLUMNS = {
    "region": SUMMARY,
    "discover": SUMMARY,
    "detail": SUMMARY,
    "comparison": SUMMARY + EFFECT_DETAILS,
    "profiles": PROFILES,
    "effects": EFFECTS,
    "registry": REGISTRY,
}
POSITION = "chrom, lo, hi, strand, site, cid"
SUPPORT = "n4 DESC NULLS LAST, reads DESC NULLS LAST"
EFFECT = "abs(delta) DESC NULLS LAST, adjusted ASC NULLS LAST"
ORDERS = {
    "rank": f"rank_score DESC NULLS LAST, {POSITION}",
    "support": f"{SUPPORT}, {POSITION}",
    "effect": f"{EFFECT}, {POSITION}",
    "position": POSITION,
}
EXACT = "chrom=? AND lo=? AND hi=? AND strand=?"
CID_MATCH = "CAST(cid AS VARCHAR)=?"


def _integer(value, greatest, label):
    if isinstance(value, str) and re.fullmatch(r"[0-9]{1,10}", value):
        value = int(value)
    if type(value) is not int or not 1 <= value <= greatest:
        raise QueryError(f"{label} must be an integer from 1 to {greatest:,}.")
    return value


@dataclass(frozen=True)
class HighlightQuery:
    view: str = "discover"
    chrom: str = ""
    lo: int | str | None = None
    hi: int | str | None = None
    strand: str = ""
    key: str = ""
    cid: str = ""
    q: str = ""
    kind: str = ""
    badge: str = ""
    order: str = "rank"
    limit: int | str = 50

    def __post_init__(self):
        if not isinstance(self.view, str) or self.view not in COLUMNS:
            raise QueryError(
                "Choose region, discover, registry, comparison, detail, profiles or effects."
            )
        if self.kind not in ("", "known", "novel"):
            raise QueryError("Choose known or novel junctions.")
        if not isinstance(self.order, str) or self.order not in ORDERS:
            raise QueryError("Choose rank, support, effect or position order.")
        if self.badge and self.badge not in BADGES:
            raise QueryError("Choose an evidence badge from the available filters.")
        object.__setattr__(self, "limit", _integer(self.limit, MAX_LIMIT, "Limit"))

        if self.view == "region":
            if not isinstance(self.chrom, str) or not re.fullmatch(
                r"[a-zA-Z0-9_.-]{1,100}", self.chrom
            ):
                raise QueryError("Enter a valid chromosome name.")
            lo = _integer(self.lo, MAX_COORD, "Start")
            hi = _integer(self.hi, MAX_COORD, "End")
            if self.strand not in ("", "+", "-"):
                raise QueryError("Choose + or - strand.")
            self._coordinates(f"{self.chrom}:{lo}-{hi}:{self.strand}".rstrip(":"))
            if self.hi - self.lo + 1 > MAX_SPAN:
                raise RegionTooLarge(
                    "Choose a region up to 2 Mb for precomputed evidence."
                )
        elif self.view in ("detail", "profiles", "effects"):
            if not isinstance(self.key, str) or not 1 <= len(self.key) <= 128:
                raise QueryError(
                    "Enter a stranded junction such as chr15:72202621-72206727:-."
                )
            self._coordinates(self.key)
            if self.strand not in ("+", "-"):
                raise QueryError("Choose + or - strand for the junction.")
        elif self.view == "comparison":
            if not isinstance(self.cid, str) or not re.fullmatch(
                r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}", self.cid
            ):
                raise QueryError("Enter a valid comparison ID.")
        elif self.view == "registry":
            if not isinstance(self.q, str) or len(self.q) > 128:
                raise QueryError(
                    "Use no more than 128 characters to search comparisons."
                )

    def _coordinates(self, text):
        for field, value in parse_region(text).items():
            object.__setattr__(self, field, value)


def release_manifest(path):
    """Resolve the published pointer once so each request uses one release directory."""
    root = Path(path).parent / "analyses"
    try:
        current = (root / "current").resolve(strict=True)
        if not current.is_relative_to(root.resolve()):
            return None
        with (current / "manifest.json").open("rb") as file:
            encoded = file.read(1024 * 1024 + 1)
        if len(encoded) > 1024 * 1024:
            return None
        manifest = json.loads(encoded)
    except (OSError, RuntimeError, ValueError):
        return None
    if not isinstance(manifest, dict) or (
        manifest.get("status") != "PASS"
        or type(manifest.get("schema")) is not int
        or manifest["schema"] != 1
        or manifest.get("analysis") != "atlas1"
        or not isinstance(manifest.get("sources"), dict)
        or not manifest["sources"]
    ):
        return None
    return current, manifest


def compatible(connection, info, manifest):
    if any(
        not info.get(field) or manifest.get(field) != info[field]
        for field in ("release", "assembly", "reference", "gtf_sha256")
    ):
        return False
    published = dict(
        connection.execute("SELECT dataset, manifest_sha256 FROM sources").fetchall()
    )
    return all(
        digest and published.get(name) == digest
        for name, digest in manifest["sources"].items()
    )


def _read(connection, path, columns, where, values, order, limit, *, sparse=False):
    if sparse and not path.is_file():
        return []
    # Comparison IDs are opaque URL keys even when stored as dense integers.
    projection = ", ".join(
        "CAST(cid AS VARCHAR) AS cid" if name == "cid" else name for name in columns
    )
    try:
        data = rows(
            connection,
            f"SELECT {projection} FROM read_parquet(?, hive_partitioning=false) "
            f"WHERE {where} ORDER BY {order} LIMIT ?",
            [str(path), *values, limit],
        )
    except (DuckDBError, OSError):
        raise Unavailable("The precomputed evidence files could not be read.") from None
    for row in data:
        for name, value in row.items():
            if isinstance(value, (float, Decimal)):
                value = float(value)
                row[name] = value if math.isfinite(value) else None
    return data


def _ranked(connection, path, query, where="true", values=(), *, sparse=False):
    clauses = [where]
    values = list(values)
    if query.kind:
        clauses.append("known=?")
        values.append(query.kind == "known")
    if query.badge:
        clauses.append("regexp_matches(badges, ?)")
        values.append(rf"(^|,)\s*{re.escape(query.badge)}\s*(,|$)")
    return _read(
        connection,
        path,
        COLUMNS[query.view],
        " AND ".join(clauses),
        values,
        ORDERS[query.order],
        query.limit,
        sparse=sparse,
    )


def _competitors(connection, path, query, coords):
    chrom, lo, hi, strand = coords
    order = f"{SUPPORT}, lo, hi"
    left = _read(
        connection,
        path,
        SUMMARY,
        "chrom=? AND strand=? AND lo=? AND hi BETWEEN ? AND ? AND hi<>?",
        (chrom, strand, lo, lo, min(MAX_COORD, lo + MAX_SPAN - 1), hi),
        order,
        query.limit,
        sparse=True,
    )
    right = _read(
        connection,
        path,
        SUMMARY,
        "chrom=? AND strand=? AND hi=? AND lo BETWEEN ? AND ? AND lo<>?",
        (chrom, strand, hi, max(1, hi - MAX_SPAN + 1), hi, lo),
        order,
        query.limit,
        sparse=True,
    )
    return sorted(
        left + right,
        key=lambda row: (
            -(row["n4"] if row["n4"] is not None else -1),
            -(row["reads"] if row["reads"] is not None else -1),
            row["lo"],
            row["hi"],
        ),
    )[: query.limit]


def _exact(connection, web, partition, query):
    coords = (query.chrom, query.lo, query.hi, query.strand)
    profiles, effects = [], []
    if query.view in ("detail", "profiles"):
        profiles = _read(
            connection,
            web / "profiles" / partition,
            PROFILES,
            EXACT,
            coords,
            "covered DESC NULLS LAST, site, gid",
            query.limit,
            sparse=True,
        )
    if query.view in ("detail", "effects"):
        effects = _read(
            connection,
            web / "effects" / partition,
            EFFECTS,
            EXACT,
            coords,
            f"{EFFECT}, cid, site",
            query.limit,
            sparse=True,
        )
    if query.view == "profiles":
        return dict(rows=profiles)
    if query.view == "effects":
        return dict(rows=effects)
    region = web / "region" / partition
    summary = _read(
        connection, region, SUMMARY, EXACT, coords, ORDERS["rank"], 1, sparse=True
    )
    from . import context

    replication = _read(
        connection,
        web / "replication" / partition,
        ("site", "contrast", "scope", "studies", "mean_delta", "effects"),
        EXACT,
        coords,
        "site,contrast",
        12,
        sparse=True,
    )
    return dict(
        context=context.load(connection, web, partition, coords),
        replication=replication,
        rows=summary,
        profiles=profiles,
        effects=effects,
        competitors=_competitors(connection, region, query, coords),
    )


def load(connection, root, query):
    """The caller holds the public API's bounded read-only connection slot."""
    web = root / "web"
    if query.view in ("registry", "comparison"):
        registry = root / "comparisons.parquet"
        if query.view == "registry":
            fields = "concat_ws(' ', cid, study, field, method, arm_a, arm_b, unit, design, source)"
            return dict(
                rows=_read(
                    connection,
                    registry,
                    REGISTRY,
                    f"contains(lower({fields}), lower(?))",
                    [query.q.strip()],
                    "results DESC NULLS LAST, cid",
                    query.limit,
                )
            )
        definition = _read(
            connection, registry, REGISTRY, CID_MATCH, [query.cid], "cid", 1
        )
        return dict(
            definition=definition[0] if definition else None,
            rows=_ranked(
                connection,
                web / "comparison" / f"{query.cid}.parquet",
                query,
                CID_MATCH,
                [query.cid],
                sparse=True,
            )
            if definition
            else [],
        )
    if query.view == "discover":
        return dict(rows=_ranked(connection, web / "discover.parquet", query))
    partition = f"{query.chrom if query.chrom in PARTITIONS else 'other'}.parquet"
    if query.view == "region":
        where = "chrom=? AND lo BETWEEN ? AND ? AND hi<=?"
        values = [query.chrom, query.lo, query.hi, query.hi]
        if query.strand:
            where += " AND strand=?"
            values.append(query.strand)
        return dict(
            rows=_ranked(
                connection,
                web / "region" / partition,
                query,
                where,
                values,
                sparse=True,
            )
        )
    return _exact(connection, web, partition, query)


def response(query, data=None, manifest=None):
    """Common response shape for available and unavailable analysis releases."""
    payload = dict(
        view=query.view,
        scope="global",
        available=manifest is not None,
        analysis=None,
        reference=None,
        rows=[],
    )
    if query.view == "detail":
        payload.update(profiles=[], effects=[], competitors=[])
    if query.view == "comparison":
        payload["definition"] = None
    if manifest is not None:
        payload.update(analysis=manifest["analysis"], reference=manifest["reference"])
        payload.update(data)
    return payload


def to_tsv(payload):
    """Serialize a bounded highlights result with a stable header and provenance."""
    output = StringIO(newline="")
    columns = COLUMNS[payload["view"]]
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow((*columns, "analysis", "reference", "scope"))
    context = (payload["analysis"], payload["reference"], payload["scope"])
    for row in payload["rows"]:
        writer.writerow([*(row[name] for name in columns), *context])
    return output.getvalue()
