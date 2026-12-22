"""Exon sequence on both sides of a junction, ready for primer or probe design."""

from pathlib import Path

from .query import QueryError, Unavailable, parse_region

MAX_FLANK = 500
COMPLEMENT = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")


def _fai_entry(fai, chrom):
    """Look up (size, offset, bases, width) for chrom, or None if absent."""
    try:
        with open(fai, encoding="ascii") as index:
            entry = next((line.split() for line in index if line.split("\t", 1)[0] == chrom), None)
        if entry is None:
            return None
        return tuple(map(int, entry[1:5]))
    except (OSError, ValueError, UnicodeDecodeError):
        raise Unavailable("The reference sequence could not be read.") from None


def read_sequence(fai, chrom, lo, hi):
    """Read one 1-based inclusive interval from the indexed FASTA beside its .fai file.

    Return None when the index has no such chromosome.
    """
    entry = _fai_entry(fai, chrom)
    if entry is None:
        return None
    try:
        size, offset, bases, width = entry
        lo, hi = max(1, lo), min(size, hi)
        if hi < lo:
            return ""
        start = offset + (lo - 1) // bases * width + (lo - 1) % bases
        stop = offset + (hi - 1) // bases * width + (hi - 1) % bases
        with open(Path(fai).with_suffix(""), "rb") as fasta:
            fasta.seek(start)
            data = fasta.read(stop - start + 1)
    except (OSError, ValueError, UnicodeDecodeError):
        raise Unavailable("The reference sequence could not be read.") from None
    return b"".join(data.split()).decode("ascii", "replace").upper()


def _side(connection, fai, loc, left, length, size):
    """Bases next to one end of the intron. Stop at the end of the annotated exon."""
    edge = loc["lo"] - 1 if left else loc["hi"] + 1
    exons = connection.execute(
        "SELECT lo, hi FROM exons WHERE chrom=? AND strand=? AND lo<=? AND hi>=?",
        [loc["chrom"], loc["strand"], edge, edge],
    ).fetchall()
    # An exon that ends exactly here explains the splice site better than one that spans it.
    exact = [e for e in exons if (e[1] if left else e[0]) == edge]
    chosen = max(exact or exons, key=lambda e: e[1] - e[0], default=None)
    if left:
        lo, hi = edge - length + 1, edge
        lo = max(lo, chosen[0]) if chosen else lo
    else:
        lo, hi = edge, edge + length - 1
        hi = min(hi, chosen[1]) if chosen else hi
    lo, hi = max(1, lo), min(size, hi)
    sequence = read_sequence(fai, loc["chrom"], lo, hi)
    if sequence is None:
        raise QueryError("The reference sequence has no such chromosome.")
    if loc["strand"] == "-":
        sequence = sequence.translate(COMPLEMENT)[::-1]
    return dict(
        sequence=sequence,
        lo=lo,
        hi=hi,
        exon="annotated" if exact else "inside an exon" if exons else "not annotated",
        whole_exon=bool(exact) and lo == chosen[0] and hi == chosen[1],
    )


def flanks(connection, config, key, length=150):
    """Return both flanks in transcript order and a template with the join marked."""
    if isinstance(length, str) and length.isascii() and length.isdigit():
        length = int(length)
    if type(length) is not int or not 20 <= length <= MAX_FLANK:
        raise QueryError(f"Choose 20 to {MAX_FLANK} bases on each side.")
    loc = parse_region(str(key))
    if loc["strand"] not in ("+", "-"):
        raise QueryError("Choose + or - strand for the junction.")
    if not config.get("fai"):
        raise Unavailable("No reference sequence is configured.")
    entry = _fai_entry(config["fai"], loc["chrom"])
    if entry is None:
        raise QueryError("The reference sequence has no such chromosome.")
    size = entry[0]
    if loc["hi"] > size:
        raise QueryError("Coordinates are outside the reference chromosome.")
    if loc["lo"] <= 1 or loc["hi"] >= size:
        raise QueryError("Junction reaches the end of the chromosome, leaving no exon flank.")
    left, right = (_side(connection, config["fai"], loc, side, length, size) for side in (True, False))
    upstream, downstream = (left, right) if loc["strand"] == "+" else (right, left)
    name = f"{loc['chrom']}:{loc['lo']}-{loc['hi']}:{loc['strand']}"
    template = upstream["sequence"] + downstream["sequence"]
    join = len(upstream["sequence"])
    return dict(
        key=name,
        upstream=upstream,
        downstream=downstream,
        join=join,
        fasta=f">{name} exon sequence, join after base {join}\n{template}\n",
        primer3="\n".join(
            [
                f"SEQUENCE_ID={name}",
                f"SEQUENCE_TEMPLATE={template}",
                # Count bases from 1, so that the join is directly after base number `join`.
                "PRIMER_FIRST_BASE_INDEX=1",
                f"SEQUENCE_OVERLAP_JUNCTION_LIST={join}",
                "=",
                "",
            ]
        ),
    )
