"""Usage of one junction across healthy organs, from the stored GTEx tissue profiles.

Every GTEx tissue whose splice site has reads is stored, so a tissue missing here had too few reads.
SRA organs are not used, because their labels have not been checked.
"""

MIN_COVERED = 10  # Samples with enough reads at the splice site.
SIMILAR = 0.10  # A smaller spread than this names no highest or lowest organ.
CULTURED = "Cells - "
NAMES = {
    "Minor Salivary Gland": "Salivary gland",
    "Whole Blood": "Blood",
    "Muscle": "Skeletal muscle",
    "Nerve": "Peripheral nerve",
}


def _percent(low, high):
    low, high = round(low * 100), round(high * 100)
    return f"{low}%" if low == high else f"{low}–{high}%"


def _organ(label):
    organ = label.split(" - ")[0]
    return NAMES.get(organ, organ.capitalize())


def describe(organs):
    """One sentence on where the junction is used most and least."""
    low, high = min(o["low"] for o in organs), max(o["high"] for o in organs)
    if len(organs) == 1:
        return f"Only {organs[0]['organ'].lower()} has enough reads: {_percent(low, high)}."
    if high < 0.01:
        return f"Below 1% in all {len(organs)} organs with enough reads."
    if high - low < SIMILAR:
        return f"Within 10 points in all {len(organs)} organs with enough reads: {_percent(low, high)}."
    top, bottom = organs[0], min(organs, key=lambda o: (o["low"], o["high"]))
    if top is bottom:
        return f"Varies most within {top['organ'].lower()}: {_percent(top['low'], top['high'])}."
    return (
        f"Highest in {top['organ'].lower()} ({_percent(top['low'], top['high'])}), "
        f"lowest in {bottom['organ'].lower()} ({_percent(bottom['low'], bottom['high'])})."
    )


def junction(connection, web, partition, coords, read):
    """Organs from highest to lowest usage at the splice site that differs more between them."""
    path = web / "profiles" / partition
    if not path.is_file():
        return None
    rows = read(
        connection,
        """SELECT site, label, eligible, covered, detected, mean FROM read_parquet(?)
           WHERE chrom=? AND lo=? AND hi=? AND strand=? AND study='GTEx' AND field='tissue'
             AND covered>=? AND NOT starts_with(label, ?) ORDER BY site, mean DESC, label""",
        [str(path), *coords, MIN_COVERED, CULTURED],
    )
    if not rows:
        return None
    sites = {}
    for row in rows:
        sites.setdefault(row.pop("site"), []).append(row)
    # An alternative end shows at the shared site, where the junction competes with others.
    site = max(
        sorted(sites),
        key=lambda s: round(max(r["mean"] for r in sites[s]) - min(r["mean"] for r in sites[s]), 6),
    )
    found = {}
    for row in sites[site]:
        found.setdefault(_organ(row["label"]), []).append(row)
    organs = [
        dict(
            organ=organ,
            low=min(t["mean"] for t in tissues),
            high=max(t["mean"] for t in tissues),
            detected=sum(t["detected"] for t in tissues),
            eligible=sum(t["eligible"] for t in tissues),
            tissues=tissues,
        )
        for organ, tissues in found.items()
    ]
    organs.sort(key=lambda o: (-o["high"], -o["low"], o["organ"]))
    return dict(site=site, text=describe(organs), organs=organs)
