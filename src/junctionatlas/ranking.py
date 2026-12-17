"""Reproducible sort orders. Only observed study accessions count towards recurrence."""

from itertools import zip_longest
from .query import junction_key, parse_sort, SORTS
from collections import Counter

RULE = "breadth-v1"
CANONICAL = {"+": ("GT", "AG"), "-": ("CT", "AC")}
REFERENCE_ORDER = ("pair", "recombined", "one site", "neither", "unknown")
SITE_CLASS_ORDER = ("pairing", "donor", "acceptor", "both")


def outside(row):
    return row["reference"] in {"recombined", "one site", "neither"}


def site_class(row):
    if row["donor_known"]:
        return "pairing" if row["acceptor_known"] else "acceptor"
    return "donor" if row["acceptor_known"] else "both"


def canonical(row):
    """GT-AG in genomic orientation: GT...AG on plus, CT...AC on minus."""
    left, right = row.get("left_motif"), row.get("right_motif")
    return (
        isinstance(left, str)
        and isinstance(right, str)
        and (left.upper(), right.upper()) == CANONICAL.get(row["strand"])
    )


def novel_filter(row, q):
    """Apply the novel candidate controls to one outside-reference junction."""
    if q.min_length > 1 or q.max_length < 4294967295:
        if not q.min_length <= row["hi"] - row["lo"] + 1 <= q.max_length:
            return False
    tracks = row["tracks"]
    if q.min_studies > 1 and tracks[0]["studies"] < q.min_studies:
        return False
    if q.motif != "any" and canonical(row) != (q.motif == "canonical"):
        return False
    if q.snaptron != "any" and bool(row.get("snaptron_annotated")) != (
        q.snaptron == "annotated"
    ):
        return False
    if q.compare_detected != "any" and len(tracks) > 1:
        if (tracks[1]["runs"] > 0) != (q.compare_detected == "yes"):
            return False
    return True


def detection_delta(row):
    """Primary minus comparison detection fraction, undefined for empty groups."""
    tracks = row["tracks"]
    if len(tracks) < 2 or any(t["fraction"] is None for t in tracks):
        return None
    return round(tracks[0]["fraction"] - tracks[1]["fraction"], 12)


def sort_rows(rows, spec):
    """Order the complete list. Missing values trail in either direction.

    Ties fall back to the genomic coordinate so that pages are reproducible.
    """
    name, desc = parse_sort(spec, SORTS)
    if not name:
        return rows

    def track(index, field):
        def get(row):
            tracks = row["tracks"]
            return tracks[index][field] if index < len(tracks) else None

        return get

    def ordinal(field, order):
        def get(row):
            value = row.get(field)
            return order.index(value) if value in order else None

        return get

    getters = {
        "position": lambda r: (r["lo"], r["hi"]),
        "length": lambda r: r["hi"] - r["lo"] + 1,
        "reference": ordinal("reference", REFERENCE_ORDER),
        "site_class": ordinal("site_class", SITE_CLASS_ORDER),
        "runs": track(0, "runs"),
        "runs2": track(1, "runs"),
        "delta": detection_delta,
        "group_count": track(0, "group_count"),
        "reads": track(0, "reads"),
        "median": track(0, "median"),
        "samples": track(0, "samples"),
        "studies": track(0, "studies"),
        "donors": track(0, "donors"),
        "repeated": track(0, "repeated"),
    }
    get = getters[name]
    tie = lambda r: (r["lo"], r["hi"], r["strand"])  # noqa: E731
    present = sorted((r for r in rows if get(r) is not None), key=tie)
    absent = sorted((r for r in rows if get(r) is None), key=tie)
    # reverse=True keeps equal keys in their input (coordinate) order.
    present.sort(key=get, reverse=desc)
    return present + absent


def rank(records, q):
    def prevalence(row):
        a = row["tracks"][0]
        return (-a["runs"], -(a["median"] or 0), row["lo"], row["hi"], row["strand"])

    def recurrence(row):
        a = row["tracks"][0]
        return (
            -a["repeated"],
            -a["samples"],
            -(a["median"] or 0),
            row["lo"],
            row["hi"],
            row["strand"],
        )

    popular = sorted(
        (r for r in records if r["tracks"][0]["runs"] >= q.min_runs), key=prevalence
    )
    candidates = [r for r in popular if outside(r)]
    novel = [r for r in candidates if r["tracks"][0]["runs"] >= 2]
    repeated = sorted(
        (r for r in novel if r["tracks"][0]["repeated"] >= 2), key=recurrence
    )
    counts = dict(
        prevalent=len(popular),
        outside=len(novel),
        recurring=len(repeated),
        uncatalogued=len(candidates),
    )
    if q.rank == "uncatalogued":
        for row in candidates:
            row["site_class"] = site_class(row)
        novel_set = [r for r in candidates if novel_filter(r, q)]
        counts["novel_filtered"] = len(novel_set)
        counts["classes"] = dict(Counter(r["site_class"] for r in novel_set))
        ordered = [r for r in novel_set if q.site_class in ("any", r["site_class"])]
        if q.novel_order == "recurrence":
            ordered.sort(key=recurrence)
        elif q.novel_order == "position":
            ordered.sort(key=lambda r: (r["lo"], r["hi"], r["strand"]))
    elif q.rank == "either":
        # Both sides can contribute unique junctions. Keep shared events too,
        # breaking equal differences by support, independently of track order.
        def difference(row):
            delta = detection_delta(row)
            return (
                -abs(delta) if delta is not None else 1,
                -sum(t["runs"] for t in row["tracks"]),
                row["lo"],
                row["hi"],
                row["strand"],
            )

        ordered = sorted(
            (r for r in records if any(t["runs"] >= q.min_runs for t in r["tracks"])),
            key=difference,
        )
        if q.compare and q.mode != "exact":
            counts["primary_only"] = sum(
                r["tracks"][1]["runs"] < q.min_runs for r in ordered
            )
            counts["comparison_only"] = len(ordered) - len(popular)
            counts["shared"] = len(popular) - counts["primary_only"]
    elif q.rank == "all":
        ordered = sorted(records, key=prevalence)
    elif q.rank == "balanced":
        result = {}
        for batch in zip_longest(popular, novel, repeated):
            for item in batch:
                if item:
                    result.setdefault(junction_key(item), item)
        ordered = list(result.values())
    else:
        ordered = {"prevalent": popular, "outside": novel, "recurring": repeated}[
            q.rank
        ]
    return ordered, counts
