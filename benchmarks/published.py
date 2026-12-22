"""Report where published splice junctions appear in one or two evidence releases.

Usage: python benchmarks/published.py RELEASE.toml [OLDER.toml]

Each junction comes from a paper named in published.tsv. Controls are introns shared by most
transcripts of housekeeping genes, which should not show a repeated or a large difference.
"""

import csv
from pathlib import Path
import sys

from junctionatlas import JunctionAtlas

EVENTS = Path(__file__).with_name("published.tsv")
CLAIMS = {"topic", "disease", "tested", "observed", "repeated"}


def measure(atlas, event):
    gene = atlas.transcripts(event["gene"])
    where = {name: gene[name] for name in ("chrom", "lo", "hi", "strand")}
    key = lambda row: f"{row['chrom']}:{row['lo']}-{row['hi']}:{row['strand']}"
    start = {key(r): r for r in atlas.highlights("start", **where)["rows"]}
    kind = "novel" if event["kind"] == "novel" else "known"
    ranked = [key(r) for r in atlas.highlights("region", kind=kind, limit=250, **where)["rows"]]
    saved = atlas.highlights("shortlist", keys=event["junction"])["rows"]
    reasons = [reason for row in saved for reason in row["reasons"]]
    return dict(
        listed=event["junction"] in start,
        rank=ranked.index(event["junction"]) + 1 if event["junction"] in ranked else None,
        smaller=min(saved[0]["n_a"], saved[0]["n_b"]) if saved and saved[0]["n_a"] else None,
        kinds={r["kind"] for r in reasons},
        topic=next((r["text"].split(":")[0] for r in reasons if r["kind"] == "topic"), ""),
    )


def main():
    atlases = [JunctionAtlas.from_config(path) for path in sys.argv[1:3]]
    events = list(csv.DictReader(EVENTS.open(encoding="utf-8"), delimiter="\t"))
    totals = [dict(listed=0, claims=0) for _ in atlases]
    print("gene\tevent\tkind\t" + "\t".join(
        "start_here\timportance_rank\tsmaller_group\ttopic" for _ in atlases))
    for event in events:
        cells = []
        for atlas, total in zip(atlases, totals):
            m = measure(atlas, event)
            if event["kind"] == "control":
                total["claims"] += bool(m["kinds"] & CLAIMS)
            else:
                total["listed"] += m["listed"]
            cells += ["yes" if m["listed"] else "no", m["rank"] or ">250", m["smaller"] or "-", m["topic"] or "-"]
        print(event["gene"], event["event"], event["kind"], *cells, sep="\t")
    published = sum(e["kind"] != "control" for e in events)
    for atlas, total in zip(atlases, totals):
        print(
            f"# {atlas.highlights('discover', limit=1).get('snapshot')}: {total['listed']} of {published} "
            f"published junctions in Start here. {total['claims']} of {len(events) - published} "
            "controls show a difference between groups."
        )


if __name__ == "__main__":
    main()
