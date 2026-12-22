"""Resolve reference identifiers and annotate complete introns on the same strand."""

from collections import defaultdict
import re
from .query import Ambiguous, NoMatch, QueryError, normalize_coordinates, parse_region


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
    hits = rows(
        c,
        """WITH names AS (
      SELECT symbol AS label,gene_id FROM genes WHERE starts_with(upper(symbol),?)
      UNION SELECT alias,gene_id FROM aliases WHERE starts_with(upper(alias),?)
      UNION SELECT gene_id,gene_id FROM genes WHERE starts_with(gene_id,?))
      SELECT n.label,g.gene_id,g.symbol,g.chrom FROM names n JOIN genes g USING(gene_id)
      ORDER BY upper(label)=? DESC, upper(symbol)=? DESC,length(label),label,g.gene_id LIMIT 12""",
        [prefix] * 5,
    )
    # Shorter text is usually unfinished rather than misspelled.
    return hits or (similar(c, prefix) if len(prefix) >= 5 else [])


def _plain(column):
    return f"regexp_replace(upper({column}),'[^A-Z0-9]','','g')"


def similar(c, term, limit=6):
    """Genes whose name differs by punctuation or a typing slip, closest first."""
    plain = re.sub(r"[^A-Z0-9]", "", term.upper())
    if not 3 <= len(plain) <= 24 or plain.startswith(("ENSG", "ENST", "ENSMUS")):
        return []
    # Longer names tolerate two slips. Short ones would match too much.
    slips = 1 if len(plain) < 6 else 2
    return rows(
        c,
        f"""WITH names AS (
              SELECT symbol AS label,gene_id,{_plain("symbol")} AS plain,0 AS alias FROM genes
              UNION ALL SELECT alias,gene_id,{_plain("alias")},1 FROM aliases),
            near AS (SELECT *,if(plain=?,0,damerau_levenshtein(plain,?)) AS slips FROM names
                     WHERE abs(length(plain)-?)<=? AND plain<>''),
            best AS (SELECT * FROM near WHERE slips<=?
                     QUALIFY row_number() OVER (PARTITION BY gene_id ORDER BY slips,alias,label)=1)
            SELECT b.label,g.gene_id,g.symbol,g.chrom FROM best b JOIN genes g USING(gene_id)
            ORDER BY list_sort(string_split(plain,''))<>list_sort(string_split(?,'')),
                     slips,left(plain,1)<>left(?,1),alias,length(label),label,g.gene_id LIMIT ?""",
        [plain, plain, len(plain), slips, slips, plain, plain, limit],
    )


def _no_match(c, term, key):
    if re.fullmatch(r"[NX][MRP]_\d+(?:\.\d+)?", key):
        return NoMatch(
            "RefSeq accessions are not indexed. Search the gene symbol or an Ensembl ID."
        )
    if re.fullmatch(r"RS\d+", key):
        return NoMatch(
            "Variant IDs are not indexed. Search a gene or the coordinates around the variant."
        )
    versioned = re.fullmatch(r"(ENS(?:MUS)?([GT])\d+)\.\d+", key)
    if versioned:
        table, column = (
            ("genes", "gene_id") if versioned[2] == "G" else ("exons", "transcript_id")
        )
        current = c.execute(
            f"SELECT {column} FROM {table} WHERE split_part({column},'.',1)=? LIMIT 1",
            [versioned[1]],
        ).fetchone()
        if current:
            return NoMatch(
                f"This reference has {current[0]}, not {term}. Search {versioned[1]} without the version."
            )
    # An unfinished name, a slip, or a gene followed by something else (KRAS G12D).
    found = suggestions(c, term) or similar(c, term) or suggestions(c, term.split()[0])
    choices = list({row["gene_id"]: row for row in reversed(found)}.values())[::-1][:6]
    return NoMatch(
        f"No gene is named “{term}” in this reference."
        + (" Did you mean one of these?" if choices else ""),
        choices,
    )


def region(c, q):
    term = q.q.strip()
    coordinates = normalize_coordinates(term) if q.mode != "auto" else None
    if coordinates or ":" in term:
        # Text that is not a loose variant goes to the strict parser for its message.
        loc = parse_region(coordinates or term)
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
            # TDP43 and TDP-43 name the same gene.
            plain = re.sub(r"[^A-Z0-9]", "", key)
            hits = rows(
                c,
                f"""SELECT * FROM genes WHERE {_plain("symbol")}=? OR gene_id IN
                    (SELECT gene_id FROM aliases WHERE {_plain("alias")}=?) ORDER BY gene_id""",
                [plain, plain],
            ) if len(plain) >= 3 else []
    if not hits:
        raise _no_match(c, term, key)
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
