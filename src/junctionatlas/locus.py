"""Resolve reference identifiers and annotate complete introns on the same strand."""

from collections import defaultdict
import re
from .query import Ambiguous, QueryError, parse_region


def rows(c, sql, args=()):
    result = c.execute(sql, args)
    names = [col[0] for col in result.description]
    return [dict(zip(names, row)) for row in result.fetchall()]


def suggestions(c, prefix):
    prefix = prefix.strip().upper()
    if not 1 <= len(prefix) <= 100:
        return []
    if prefix.startswith(("ENST", "ENSMUST")):
        return rows(
            c,
            """SELECT DISTINCT transcript_id AS label,g.gene_id,g.symbol,g.chrom
            FROM exons e JOIN genes g USING(gene_id)
            WHERE starts_with(transcript_id,?) ORDER BY label LIMIT 12""",
            [prefix],
        )
    return rows(
        c,
        """WITH names AS (
      SELECT symbol AS label,gene_id FROM genes WHERE starts_with(upper(symbol),?)
      UNION SELECT alias,gene_id FROM aliases WHERE starts_with(upper(alias),?)
      UNION SELECT gene_id,gene_id FROM genes WHERE starts_with(gene_id,?))
      SELECT n.label,g.gene_id,g.symbol,g.chrom FROM names n JOIN genes g USING(gene_id)
      ORDER BY upper(label)=? DESC, upper(symbol)=? DESC,length(label),label,g.gene_id LIMIT 12""",
        [prefix] * 5,
    )


def region(c, q):
    term = q.q.strip()
    if ":" in term:
        loc = parse_region(term)
        if loc["strand"] and q.strand and q.strand != loc["strand"]:
            raise QueryError("Conflicting strands.")
        loc["strand"] = loc["strand"] or q.strand
        if q.mode == "auto":
            raise QueryError(
                "Choose exact junction, contained or overlap for coordinates."
            )
        return loc
    if q.mode == "exact":
        raise QueryError("Exact junction search requires coordinates.")
    key = term.upper()
    transcript = ""
    if re.fullmatch(r"ENS(?:MUS)?T\d+(?:\.\d+)?", key):
        hits = rows(
            c,
            """SELECT DISTINCT g.*, e.transcript_id FROM exons e JOIN genes g USING(gene_id)
                      WHERE transcript_id=? OR split_part(transcript_id,'.',1)=?""",
            [key, key],
        )
        if hits:
            transcript = hits[0]["transcript_id"]
    elif re.fullmatch(r"ENS(?:MUS)?G\d+(?:\.\d+)?", key):
        hits = rows(
            c,
            "SELECT * FROM genes WHERE gene_id=? OR split_part(gene_id,'.',1)=?",
            [key, key],
        )
    else:
        hits = rows(c, "SELECT * FROM genes WHERE upper(symbol)=?", [key])
        if not hits:
            hits = rows(
                c,
                "SELECT * FROM genes WHERE gene_id IN (SELECT gene_id FROM aliases WHERE upper(alias)=?)",
                [key],
            )
    if not hits:
        raise QueryError(
            "No match in this reference. Try a gene symbol or a region for the selected species."
        )
    if len(hits) > 1:
        raise Ambiguous(hits)
    loc = hits[0]
    if q.strand and q.strand != loc["strand"]:
        raise QueryError("The requested strand conflicts with the reference gene.")
    if transcript:
        loc["transcript_id"] = transcript
    return loc


def models(c, loc, selected):
    chrom, lo, hi = loc["chrom"], loc["lo"], loc["hi"]
    # A junction query usually lies between exons. Select by gene span first.
    genes = rows(
        c,
        """SELECT gene_id,symbol,strand,lo,hi FROM genes
             WHERE chrom=? AND lo<=? AND hi>=?
             ORDER BY gene_id=? DESC, strand=? DESC, lo,gene_id LIMIT 51""",
        [chrom, hi, lo, loc.get("gene_id", ""), loc["strand"]],
    )
    if loc.get("gene_id"):
        genes = [g for g in genes if g["gene_id"] == loc["gene_id"]]
    by_id = {g["gene_id"]: g for g in genes[:50]}
    options = []
    if by_id:
        options = rows(
            c,
            """SELECT transcript_id,gene_id,count(*) AS exon_count,
                 sum(hi-lo+1)::BIGINT AS bases FROM exons
                 WHERE gene_id IN (SELECT unnest(?))
                 GROUP BY transcript_id,gene_id
                 ORDER BY gene_id=? DESC, bases DESC,transcript_id""",
            [list(by_id), genes[0]["gene_id"]],
        )
    preferred = selected or loc.get("transcript_id")
    if preferred and not any(t["transcript_id"] == preferred for t in options):
        raise QueryError("Transcript is outside the resolved genes.")
    if not preferred and options:
        preferred = options[0]["transcript_id"]
    exons = []
    if preferred:
        exons = rows(
            c,
            "SELECT lo,hi,strand FROM exons WHERE transcript_id=? AND chrom=? ORDER BY lo",
            [preferred, chrom],
        )
    return dict(
        genes=genes[:50],
        genes_limited=len(genes) > 50,
        transcripts=options,
        selected=preferred,
        exons=exons,
    )


def annotate(c, loc, items):
    if not items:
        return
    chrom = loc["chrom"]
    # Boundary annotation must also include introns ending outside the viewport.
    starts = list({r["lo"] for r in items})
    ends = list({r["hi"] for r in items})
    left = set()
    right = set()
    pairs = defaultdict(set)
    for lo, hi, strand, gid in c.execute(
        """SELECT DISTINCT lo,hi,strand,gene_id FROM introns
         WHERE chrom=? AND (lo BETWEEN ? AND ? OR hi BETWEEN ? AND ?)""",
        [chrom, min(starts), max(starts), min(ends), max(ends)],
    ).fetchall():
        left.add((lo, strand))
        right.add((hi, strand))
        pairs[lo, hi, strand].add(gid)
    for r in items:
        s = r["strand"]
        r["genes"] = sorted(pairs.get((r["lo"], r["hi"], s), ()))
        a = (r["lo"], s) in left
        b = (r["hi"], s) in right
        r["reference"] = (
            "unknown"
            if s not in {"+", "-"}
            else "pair"
            if r["genes"]
            else "recombined"
            if a and b
            else "one site"
            if a or b
            else "neither"
        )
        r["donor_known"], r["acceptor_known"] = (
            (a, b) if s == "+" else (b, a) if s == "-" else (None, None)
        )
