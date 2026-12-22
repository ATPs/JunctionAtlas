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
from . import disease_view, organs, repeats


MAX_SPAN = 2_000_000
REGION_SPAN = 3_000_000  # Covers every annotated human gene, including DMD and RBFOX1.
MAX_COORD = 2**32 - 1
MAX_LIMIT = 250
MAX_PAGE = 100_000
MIN_GROUP = 3  # Units per group before a difference can be a headline.
MAX_GENES = 200
FEW_SAMPLES = "Few samples"
DETAIL_EFFECTS_RETAINED = 120  # Atlas 2/3 offline per-junction index cap.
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
    "Trace",
    "Exploratory",
    "Long read",
    FEW_SAMPLES,
)
TIERS = ("Trace", "Supported", "Exploratory", "Adjusted")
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
SCORES = (
    "tier",
    "support_score",
    "usage_score",
    "effect_score",
    "structure_score",
    "replication_score",
)
ATLAS2_SUMMARY = SUMMARY + SCORES + ("n_a", "n_b", "method", "study", "p", "se")
ATLAS2_COLUMNS = {
    **COLUMNS,
    "region": ATLAS2_SUMMARY,
    "discover": ATLAS2_SUMMARY,
    "detail": ATLAS2_SUMMARY,
    "comparison": ATLAS2_SUMMARY + ("usage_a", "usage_b", "ci_low", "ci_high"),
    "effects": EFFECTS + ("se",),
    "registry": REGISTRY
    + (
        "strategy",
        "eligibility_note",
        "n_a_units",
        "n_b_units",
        "n_matched",
        "tested",
        "large_effects",
    ),
}
ATLAS3_SUMMARY = ATLAS2_SUMMARY + ("rare_score", "repeat_score", "finding")
ATLAS3_COLUMNS = {
    **ATLAS2_COLUMNS,
    **dict.fromkeys(
        ("region", "discover", "detail", "keys", "start", "shortlist"), ATLAS3_SUMMARY
    ),
}
RARE_FIELDS = (
    "rare_study",
    "rare_group",
    "rare_assay",
    "rare_detection",
    "rare_units",
    "rare_gid",
    "rare_contrast",
    "rare_specificity",
    "rare_study_rank",
    "rare_base",
)
UPDATED_COLUMNS = {
    **ATLAS3_COLUMNS,
    **dict.fromkeys(
        ("region", "discover", "detail", "keys", "start", "shortlist"),
        ATLAS3_SUMMARY + RARE_FIELDS,
    ),
    **repeats.COLUMNS,
    **disease_view.COLUMNS,
}
# Releases with a headline model also store how many samples cover the peak.
CURRENT_COLUMNS = {
    **UPDATED_COLUMNS,
    **dict.fromkeys(
        ("region", "discover", "detail", "keys", "start", "shortlist"),
        ATLAS3_SUMMARY + RARE_FIELDS + ("peak_units",),
    ),
}
ADVANCED_COLUMNS = {
    "longitudinal": (
        "site",
        "study",
        "n_donors",
        "min_timepoints",
        "max_timepoints",
        "latest_first_day",
        "earliest_last_day",
        "slope_per_day",
        "se",
        "ci_low",
        "ci_high",
        "incomplete_timepoints",
        "donors",
    ),
    "hcc_meta": (
        "site",
        "n_studies",
        "expected_studies",
        "n_estimable_studies",
        "min_pairs",
        "min_pairs_depth20",
        "pooled_delta",
        "pooled_se",
        "ci_low",
        "ci_high",
        "tau_squared",
        "q",
        "i_squared",
        "sparse_coverage",
        "status",
        "studies",
    ),
}
POSITION = "chrom, lo, hi, strand, site, cid"
SUPPORT = "n4 DESC NULLS LAST, reads DESC NULLS LAST"
EFFECT = "abs(delta) DESC NULLS LAST, adjusted ASC NULLS LAST"
ORDERS = {
    "rare": f"rare_score DESC,rank_score DESC,{POSITION}",
    "replicated": f"repeat_score DESC,rank_score DESC,{POSITION}",
    "rank": f"rank_score DESC NULLS LAST, {POSITION}",
    "support": f"{SUPPORT}, {POSITION}",
    "effect": f"{EFFECT}, {POSITION}",
    "position": POSITION,
    "usage": f"peak_usage DESC NULLS LAST, peak_units DESC NULLS LAST, rank_score DESC NULLS LAST, {POSITION}",
    "adjusted": f"adjusted ASC NULLS LAST, {EFFECT}, {POSITION}",
    "replication": f"replicated_studies DESC NULLS LAST, studies DESC NULLS LAST, {POSITION}",
}


def orders(columns):
    """The available orders. Releases without peak coverage break usage ties by importance."""
    if "peak_units" in columns:
        return ORDERS
    return {**ORDERS, "usage": ORDERS["usage"].replace("peak_units DESC NULLS LAST, ", "")}


REGISTRY_FACETS = ("source", "method", "strategy")
REGISTRY_ORDERS = {
    "contrast": "lower(concat_ws(' ', arm_a, arm_b))",
    **{
        col: col
        for col in (
            "study",
            "method",
            "design",
            "source",
            "results",
            "tested",
            "large_effects",
        )
    },
}
# Spike-in controls (ERCC, SIRV) are excluded from genome-wide discovery lists.
CONTROL_SEQUENCES = r"^(ERCC-[0-9]+|SIRV[0-9]+)$"
CONTROL_FILTER = f"(chrom='chrM' or regexp_matches(chrom, '{CONTROL_SEQUENCES}'))"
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
    keys: str = ""
    cid: str = ""
    q: str = ""
    kind: str = ""
    badge: str = ""
    order: str = "rank"
    limit: int | str = 50
    tier: str = ""
    page: int | str = 1
    source: str = ""
    method: str = ""
    strategy: str = ""
    with_results: str = ""
    registry_sort: str = "-results"
    topic: str = ""
    genes: str = ""
    group: str = ""
    min_group: int | str = ""
    rare: str = ""

    def __post_init__(self):
        if not isinstance(self.view, str) or self.view not in UPDATED_COLUMNS:
            raise QueryError(
                "Choose start, shortlist, diseases, disease, topics, topic, region, keys, discover, registry, comparison, detail, profiles or effects."
            )
        if self.kind not in ("", "known", "novel"):
            raise QueryError("Choose known or novel junctions.")
        if not isinstance(self.order, str) or self.order not in ORDERS:
            raise QueryError("Choose an available junction order.")
        if self.badge and self.badge not in BADGES:
            raise QueryError("Choose an evidence badge from the available filters.")
        object.__setattr__(self, "limit", _integer(self.limit, MAX_LIMIT, "Limit"))
        if self.tier not in ("", *TIERS):
            raise QueryError("Choose an available evidence tier.")

        if self.view in ("keys", "shortlist"):
            if (
                not isinstance(self.keys, str)
                or len(self.keys) > 12899
                or not 1 <= len(self.keys.split("|")) <= 100
            ):
                raise QueryError("Choose up to 100 junctions.")
            items = [parse_region(x) for x in self.keys.split("|")]
            if any(k["strand"] not in ("+", "-") for k in items):
                raise QueryError("Choose + or - strand for every junction.")
            if self.view == "shortlist":
                return
            if any(k["chrom"] != items[0]["chrom"] for k in items):
                raise QueryError("Choose stranded junctions on one chromosome.")
            object.__setattr__(self, "chrom", items[0]["chrom"])
            object.__setattr__(self, "lo", min(k["lo"] for k in items))
            object.__setattr__(self, "hi", max(k["hi"] for k in items))
            if self.hi - self.lo + 1 > MAX_SPAN:
                raise RegionTooLarge("Choose junctions within 2 Mb.")
        elif self.view in ("region", "start"):
            if not isinstance(self.chrom, str) or not re.fullmatch(
                r"[a-zA-Z0-9_.-]{1,100}", self.chrom
            ):
                raise QueryError("Enter a valid chromosome name.")
            lo = _integer(self.lo, MAX_COORD, "Start")
            hi = _integer(self.hi, MAX_COORD, "End")
            if self.strand not in ("", "+", "-"):
                raise QueryError("Choose + or - strand.")
            self._coordinates(f"{self.chrom}:{lo}-{hi}:{self.strand}".rstrip(":"))
            if self.hi - self.lo + 1 > REGION_SPAN:
                raise RegionTooLarge(
                    "Choose a region up to 3 Mb for precomputed evidence."
                )
        elif self.view in ("detail", "profiles", "effects"):
            if not isinstance(self.key, str) or not 1 <= len(self.key) <= 128:
                raise QueryError(
                    "Enter a stranded junction such as chr15:72202621-72206727:-."
                )
            self._coordinates(self.key)
            if self.strand not in ("+", "-"):
                raise QueryError("Choose + or - strand for the junction.")
        elif self.view == "discover":
            if not isinstance(self.group, str) or len(self.group) > 96:
                raise QueryError("Use no more than 96 characters for a tissue or disease.")
            if not isinstance(self.genes, str) or len(self.genes) > 4000:
                raise QueryError(f"Enter up to {MAX_GENES} gene symbols.")
            names = [g for g in re.split(r"[\s,;|]+", self.genes.upper()) if g]
            if len(names) > MAX_GENES or any(
                not re.fullmatch(r"[A-Z0-9][A-Z0-9_.@-]{0,39}", g) for g in names
            ):
                raise QueryError(f"Enter up to {MAX_GENES} gene symbols.")
            object.__setattr__(self, "genes", ",".join(dict.fromkeys(names)))
            if self.min_group != "":
                object.__setattr__(
                    self, "min_group", _integer(self.min_group, 10_000, "Smallest group")
                )
        elif self.view in ("topic", "disease"):
            if not isinstance(self.topic, str) or not re.fullmatch(
                r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", self.topic
            ):
                raise QueryError(f"Choose a {self.view} from the list.")
            if not isinstance(self.q, str) or len(self.q) > 64:
                raise QueryError(f"Enter one gene symbol to filter a {self.view}.")
            if not isinstance(self.group, str) or len(self.group) > 96:
                raise QueryError("Choose a tissue from the list.")
            if self.rare not in ("", "yes"):
                raise QueryError("Choose whether to show only junctions that are rare in GTEx.")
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
            object.__setattr__(self, "page", _integer(self.page, MAX_PAGE, "Page"))
            for field in REGISTRY_FACETS:
                value = getattr(self, field)
                if not isinstance(value, str) or len(value) > 96:
                    raise QueryError("Choose an available comparison filter.")
            if self.with_results not in ("", "yes"):
                raise QueryError(
                    "Choose whether to require indexed comparison results."
                )
            if (
                not isinstance(self.registry_sort, str)
                or self.registry_sort.removeprefix("-") not in REGISTRY_ORDERS
            ):
                raise QueryError("Choose an available comparison order.")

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
        or manifest.get("analysis") not in ("atlas1", "atlas2", "atlas3")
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


def _partition(chrom):
    return f"{chrom if chrom in PARTITIONS else 'other'}.parquet"


def _read(
    connection, path, columns, where, values, order, limit, *, sparse=False, offset=0
):
    if sparse and not path.is_file():
        return []
    # Comparison IDs are opaque URL keys even when stored as dense integers.
    projection = ", ".join(
        "CAST(cid AS VARCHAR) AS cid" if name == "cid" else name for name in columns
    )
    return _rows(
        connection,
        f"SELECT {projection} FROM read_parquet(?, hive_partitioning=false) "
        f"WHERE {where} ORDER BY {order} LIMIT ? OFFSET ?",
        [str(path), *values, limit, offset],
    )


def _rows(connection, sql, values):
    """Run one evidence query. Non-finite numbers become null."""
    try:
        data = rows(connection, sql, values)
    except (DuckDBError, OSError):
        raise Unavailable("The precomputed evidence files could not be read.") from None
    for row in data:
        for name, value in row.items():
            if isinstance(value, (float, Decimal)):
                value = float(value)
                row[name] = value if math.isfinite(value) else None
    return data


def _ranked(connection, path, query, columns, where="true", values=(), *, sparse=False):
    clauses = [where]
    values = list(values)
    order = orders(columns)[query.order]
    if query.kind:
        clauses.append("known=?")
        values.append(query.kind == "known")
    if query.badge:
        clauses.append("regexp_matches(badges, ?)")
        values.append(rf"(^|,)\s*{re.escape(query.badge)}\s*(,|$)")
    if query.tier:
        if "tier" not in columns:
            return []
        clauses.append("tier=?")
        values.append(query.tier)
    return _read(
        connection,
        path,
        columns,
        " AND ".join(clauses),
        values,
        order,
        query.limit,
        sparse=sparse,
    )


def _discover(connection, web, query, columns):
    """Search the whole genome when a filter is set, and the stored top lists otherwise."""
    index = web / "search.parquet"
    clauses, values = ["true"], []
    if query.genes:
        names = query.genes.split(",")
        clauses.append(f"upper(symbol) IN ({','.join('?' * len(names))})")
        values += names
    if query.group.strip():
        for word in query.group.split():
            fields = "concat_ws(' ', arm_a, arm_b, peak_label, rare_group)"
            clauses.append(f"contains(lower({fields}), lower(?))")
            values.append(word)
    if query.min_group:
        clauses.append("least(n_a, n_b)>=?")
        values.append(query.min_group)
    filtered = len(clauses) > 1
    if filtered and not index.is_file():
        raise QueryError("This release cannot filter genome-wide lists.")
    # Trace, Recurrent and Unannotated describe junctions that the index leaves out.
    whole = index.is_file() and (
        filtered or query.badge not in ("", "Trace", "Recurrent", "Unannotated")
    )
    return dict(
        rows=_ranked(
            connection, index if whole else web / "discover.parquet", query, columns,
            " AND ".join(clauses), values,
        ),
        complete=whole or (query.badge == "" and index.is_file()),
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


def _exact(connection, web, partition, query, columns):
    coords = (query.chrom, query.lo, query.hi, query.strand)
    atlas3_detail = query.view == "detail" and columns in (
        ATLAS3_COLUMNS,
        UPDATED_COLUMNS,
        CURRENT_COLUMNS,
    )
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
            columns["effects"],
            EXACT,
            coords,
            f"{EFFECT}, cid, site",
            max(query.limit, DETAIL_EFFECTS_RETAINED) if atlas3_detail else query.limit,
            sparse=True,
        )
    if query.view == "profiles":
        return dict(rows=profiles)
    if query.view == "effects":
        return dict(rows=effects)
    region = web / "region" / partition
    summary = _read(
        connection,
        region,
        columns["detail"]
        + (("jid",) if columns in (ATLAS3_COLUMNS, UPDATED_COLUMNS, CURRENT_COLUMNS) else ()),
        EXACT,
        coords,
        ORDERS["rank"],
        1,
        sparse=True,
    )
    from . import context

    adjusted = None
    if atlas3_detail and summary:
        from . import findings

        adjusted = findings.rank_effects(effects)
        if adjusted is not None:
            definition = _read(
                connection,
                web.parent / "comparisons.parquet",
                ("unit",),
                CID_MATCH,
                [adjusted["cid"]],
                "cid",
                1,
                sparse=True,
            )
            if definition:
                adjusted["unit"] = definition[0]["unit"]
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
    topics, diseases, healthy = [], [], None
    if atlas3_detail:
        topics = repeats.junction(connection, web, coords, _rows)
        diseases = disease_view.junction(connection, web, coords, _rows)
        healthy = organs.junction(connection, web, partition, coords, _rows)
    output = dict(
        topics=topics,
        diseases=diseases,
        organs=healthy,
        context=context.load(connection, web, partition, coords),
        replication=replication,
        rows=summary,
        profiles=profiles,
        effects=effects[: query.limit],
        competitors=_competitors(connection, region, query, coords),
    )
    if columns is not COLUMNS:
        output["functional"] = []
        if (web / "functional" / partition).is_file():
            from . import functional

            output["functional"] = functional.load(connection, web, partition, coords)
        for name, fields in ADVANCED_COLUMNS.items():
            try:
                output[name] = _read(
                    connection,
                    web.parent / "advanced" / f"{name}.parquet",
                    fields,
                    f"{EXACT} AND site IN ('donor', 'acceptor')",
                    coords,
                    "site",
                    2,
                    sparse=True,
                )
            except Unavailable:
                output[name] = []
    if atlas3_detail and summary:
        row = summary[0]
        output.update(
            findings.load(connection, web, partition, coords, row.pop("jid"), row)
        )
        output["findings"] = findings.prioritize(summary[0], output, adjusted)
        findings.paired_intervals(output)
    return output


def _registry(connection, path, query, atlas2):
    fields = (
        "concat_ws(' ', cid, study, field, method, arm_a, arm_b, unit, design, source"
    )
    if atlas2:
        fields += ", strategy, eligibility_note"
    fields += ")"
    terms = query.q.split() if atlas2 else [query.q.strip()]
    clauses, values, seen_linked = [], [], {}
    plain = f"regexp_replace(lower({fields}),'[-_.]','','g')"
    for term in terms:
        names = repeats.spellings(connection, term) if atlas2 else []
        options = [f"contains(lower({fields}), lower(?))"]
        options += [f"contains({plain}, ?)"] * len(names)
        clauses.append(f"({' OR '.join(options)})")
        values += [term, *(key for key, _ in names)]
        for key, name in names:
            if name.lower() != term.lower():
                seen_linked.setdefault(key, name)
    linked = list(seen_linked.items())
    for field in REGISTRY_FACETS:
        value = getattr(query, field)
        if value and (field != "strategy" or atlas2):
            clauses.append(f"{field}=?")
            values.append(value)
    if query.with_results:
        clauses.append("results>0")
    where = " AND ".join(clauses) if clauses else "true"
    sort = query.registry_sort.removeprefix("-")
    if not atlas2 and sort in ("tested", "large_effects"):
        sort = "results"
    order = REGISTRY_ORDERS[sort] + (
        " DESC" if query.registry_sort.startswith("-") else " ASC"
    )
    order += " NULLS LAST, cid"
    columns = ATLAS2_COLUMNS["registry"] if atlas2 else REGISTRY
    if not atlas2:
        return dict(
            rows=_read(connection, path, columns, where, values, order, query.limit)
        )

    facets_sql = ", ".join(
        f"list(DISTINCT {field} ORDER BY {field}) FILTER (WHERE {field} IS NOT NULL AND {field}<>'') AS {field}"
        for field in REGISTRY_FACETS
    )
    # Report only the names that match within the filtered rows.
    used = f"[{', '.join([f'count(*) FILTER (WHERE matched AND contains({plain}, ?))'] * len(linked))}]"
    try:
        (metadata,) = rows(
            connection,
            f"WITH base AS (SELECT *, ({where}) AS matched FROM read_parquet(?, hive_partitioning=false)) "
            f"SELECT count(*) FILTER (WHERE matched) AS total, {used} AS used, {facets_sql} FROM base",
            [*values, str(path), *(key for key, _ in linked)],
        )
    except (DuckDBError, OSError):
        raise Unavailable(
            "The precomputed comparison registry could not be read."
        ) from None
    count = metadata.pop("total")
    used = metadata.pop("used")
    offset = (query.page - 1) * query.limit
    selected = (
        _read(
            connection, path, columns, where, values, order, query.limit, offset=offset
        )
        if offset < count
        else []
    )
    return dict(
        rows=selected,
        total=count,
        linked_names=[name for (_, name), hits in zip(linked, used) if hits],
        page=query.page,
        page_size=query.limit,
        facets={field: metadata[field] or [] for field in REGISTRY_FACETS},
    )


def load(connection, root, query, manifest=None):
    """The caller holds the public API's bounded read-only connection slot."""
    web = root / "web"
    atlas3 = bool(manifest and manifest["analysis"] == "atlas3")
    atlas2 = atlas3 or bool(manifest and manifest["analysis"] == "atlas2")
    columns = ATLAS3_COLUMNS if atlas3 else ATLAS2_COLUMNS if atlas2 else COLUMNS
    if atlas3 and manifest.get("rare_model"):
        columns = CURRENT_COLUMNS if manifest.get("headline_model") else UPDATED_COLUMNS
    updated = "topic" in columns
    if query.order in ("rare", "replicated") and (
        not atlas3 or query.view not in ("region", "discover")
    ):
        raise QueryError(
            "This ranking requires Atlas 3 regional or genome-wide results."
        )
    if query.view in ("registry", "comparison"):
        registry = root / "comparisons.parquet"
        if query.view == "registry":
            return _registry(connection, registry, query, atlas2)
        alias = None
        audit = root / "registry/audit/comparisons.parquet"
        if updated and audit.is_file() and query.cid.isdecimal():
            old = _read(
                connection,
                audit,
                ("new_cid", "action"),
                "old_cid=?",
                [int(query.cid)],
                "old_cid",
                1,
            )
            if old and old[0]["action"] == "self":
                raise QueryError(
                    "This comparison was retired because both labels describe the same group."
                )
            if old and old[0]["action"] == "duplicate":
                from dataclasses import replace

                alias = query.cid
                query = replace(query, cid=str(old[0]["new_cid"]))
        definition = _read(
            connection, registry, columns["registry"], CID_MATCH, [query.cid], "cid", 1
        )
        if definition and alias:
            definition[0]["merged_from"] = alias
            definition[0]["design"] = (
                f"Comparison {alias} merged into {query.cid} after label correction. "
                + (definition[0].get("design") or "")
            )
        selected_path = web / "comparison" / f"{query.cid}.parquet"
        cid_filter, cid = CID_MATCH, query.cid
        if atlas2 and definition and query.cid.isdecimal():
            bucket = web / "comparison" / f"b{int(query.cid) // 256}.parquet"
            if bucket.is_file():
                selected_path = bucket
                cid_filter, cid = "cid=?", int(query.cid)
        return dict(
            definition=definition[0] if definition else None,
            rows=_ranked(
                connection,
                selected_path,
                query,
                columns[query.view],
                cid_filter,
                [cid],
                sparse=True,
            )
            if definition
            else [],
        )
    if query.view == "discover":
        return _discover(connection, web, query, columns[query.view])
    if query.view in disease_view.COLUMNS:
        if not updated:
            return dict(rows=[])
        if query.view == "diseases":
            return disease_view.index(connection, web, _rows)
        return disease_view.page(
            connection, web, query.topic, query.group, query.kind, query.q.strip(),
            bool(query.rare), query.limit, _rows,
        )
    if query.view in repeats.COLUMNS:
        if not updated:
            return dict(rows=[])
        if query.view == "topics":
            return repeats.index(connection, web, _rows)
        return repeats.topic(
            connection, web, query.topic, query.kind, query.q.strip(), query.limit, _rows
        )
    if query.view == "shortlist":
        if not updated:
            return dict(rows=[])
        from . import start

        return dict(
            rows=start.load_keys(
                connection,
                web / "region",
                _partition,
                columns["shortlist"],
                [parse_region(k) for k in query.keys.split("|")],
                _rows,
            )
        )
    partition = _partition(query.chrom)
    if updated and query.chrom == "chrM":
        if query.kind or query.view in ("effects", "profiles"):
            return dict(rows=[])
        if query.view == "detail":
            return dict(
                rows=_read(
                    connection,
                    web / "region" / partition,
                    columns["detail"],
                    EXACT,
                    (query.chrom, query.lo, query.hi, query.strand),
                    ORDERS["position"],
                    1,
                ),
                profiles=[],
                effects=[],
                competitors=[],
                evidence_type="mitochondrial_split_read",
            )
    if query.view == "keys":
        if not atlas3:
            return dict(rows=[])
        items = [parse_region(k) for k in query.keys.split("|")]
        placeholders = ",".join(["(?,?,?)"] * len(items))
        args = [
            query.chrom,
            query.lo,
            query.hi,
            *[k[col] for k in items for col in ("lo", "hi", "strand")],
        ]
        return dict(
            rows=_read(
                connection,
                web / "region" / partition,
                columns["keys"],
                f"chrom=? and lo between ? and ? and (lo,hi,strand) in ({placeholders})",
                args,
                ORDERS["position"],
                len(items),
                sparse=True,
            )
        )
    if query.view in ("region", "start"):
        where = "chrom=? AND lo BETWEEN ? AND ? AND hi<=?"
        values = [query.chrom, query.lo, query.hi, query.hi]
        if query.strand:
            where += " AND strand=?"
            values.append(query.strand)
    if query.view == "start":
        path = web / "region" / partition
        # The reasons need the group fields that this release model introduced.
        if not updated or query.chrom == "chrM" or not path.is_file():
            return dict(rows=[])
        from . import start

        return dict(
            rows=start.load(connection, path, columns["start"], where, values, _rows, web)
        )
    if query.view == "region":
        return dict(
            rows=_ranked(
                connection,
                web / "region" / partition,
                query,
                columns[query.view],
                where,
                values,
                sparse=True,
            )
        )
    return _exact(connection, web, partition, query, columns)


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
    if query.view in ("comparison", "topic", "disease"):
        payload["definition"] = None
    if query.view in ("topic", "disease"):
        payload["studies"] = []
    if query.view == "disease":
        payload["left_out"] = []
    if manifest is not None:
        payload.update(analysis=manifest["analysis"], reference=manifest["reference"])
        if manifest.get("rare_model"):
            payload.update(
                rare_model=manifest["rare_model"], snapshot=manifest["snapshot"]
            )
        if manifest.get("headline_model"):
            payload["headline_model"] = manifest["headline_model"]
        payload.update(data)
    return payload


def to_tsv(payload):
    """Serialize a bounded highlights result with a stable header and provenance."""
    output = StringIO(newline="")
    schema = (
        ATLAS3_COLUMNS
        if payload["analysis"] == "atlas3" or payload["view"] == "keys"
        else ATLAS2_COLUMNS
        if payload["analysis"] == "atlas2"
        else COLUMNS
    )
    if payload.get("rare_model"):
        schema = CURRENT_COLUMNS if payload.get("headline_model") else UPDATED_COLUMNS
    # A catalog without this release still exports the header of the newer views.
    columns = schema.get(payload["view"]) or UPDATED_COLUMNS[payload["view"]]
    export_rows = [dict(row) for row in payload["rows"]]
    if payload["view"] in ("start", "shortlist"):
        columns = ("reasons", *columns)
        for row in export_rows:
            row["reasons"] = " ".join(reason["text"] for reason in row["reasons"])
    if payload["view"] in disease_view.COLUMNS:
        export_rows = disease_view.flatten(payload)
    if payload["view"] == "topics":
        for row in export_rows:
            for name in ("top_genes", "top_novel"):
                row[name] = ",".join(row[name] or [])
    if payload["view"] == "topic":
        names = [study["study"] for study in payload["studies"]]
        for row in export_rows:
            row["changes"] = ";".join(
                f"{name}={'NA' if change is None else format(change, '+.3f')}"
                for name, change in zip(names, row["changes"])
            )
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    fields = ("analysis", "reference", "scope") + (
        ("snapshot", "rare_model") if payload.get("rare_model") else ()
    )
    writer.writerow((*columns, *fields))
    context = tuple(payload[k] for k in fields)
    for row in export_rows:
        writer.writerow([*(row[name] for name in columns), *context])
    return output.getvalue()
