"""Reproducible sort orders. Only observed study accessions count towards recurrence."""

from itertools import zip_longest
from .query import junction_key

RULE = "breadth-v1"


def outside(row):
    return row["reference"] in {"recombined", "one site", "neither"}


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
    novel = [r for r in popular if outside(r) and r["tracks"][0]["runs"] >= 2]
    repeated = sorted(
        (r for r in novel if r["tracks"][0]["repeated"] >= 2), key=recurrence
    )
    if q.rank == "all":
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
    return ordered, dict(
        prevalent=len(popular), outside=len(novel), recurring=len(repeated)
    )
