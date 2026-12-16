"""Reproducible sort orders. Only observed study accessions count towards recurrence."""

from itertools import zip_longest
from .query import junction_key
from collections import Counter

RULE = "breadth-v1"


def outside(row):
    return row["reference"] in {"recombined", "one site", "neither"}


def site_class(row):
    if row["donor_known"]:
        return "pairing" if row["acceptor_known"] else "acceptor"
    return "donor" if row["acceptor_known"] else "both"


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
        counts["classes"] = dict(Counter(r["site_class"] for r in candidates))
        ordered = [r for r in candidates if q.site_class in ("any", r["site_class"])]
        if q.novel_order == "recurrence":
            ordered.sort(key=recurrence)
        elif q.novel_order == "position":
            ordered.sort(key=lambda r: (r["lo"], r["hi"], r["strand"]))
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
