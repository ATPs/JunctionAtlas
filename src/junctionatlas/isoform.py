"""Check transcript models against the reference annotation and the junction compilations.

A model is an ordered chain of exons (or of introns when only junctions are given).
Coordinates are 1-based inclusive throughout; BED input is converted on parsing.
Junction evidence is short-read only: detecting every junction of a model in one run
is consistent with the model but does not phase the junctions onto one molecule.
"""

from collections import defaultdict
import gzip
import io
import re

from . import locus, source
from .query import QueryError, junction_key

MAX_BYTES = 2_000_000
MAX_TRANSCRIPTS = 25
MAX_EXONS = 1000
MAX_SPAN = 2_000_000
# Gaps shorter than this are alignment indels, not introns.
MIN_INTRON = 25
MAX_TOLERANCE = 20
FORMATS = ("auto", "gtf", "gff3", "bed", "text")

CLASSES = {
    "FSM": "Full splice match",
    "ISM": "Incomplete splice match",
    "NIC": "Novel in catalog",
    "NNC": "Novel not in catalog",
    "fusion": "Fusion",
    "genic": "Genic, no shared splice sites",
    "antisense": "Antisense",
    "intergenic": "Intergenic",
    "mono-exon": "Mono-exonic",
    "junction-set": "Junction set",
}


def _chrom(name):
    name = name.strip()
    if re.fullmatch(r"(?:chr)?(?:[0-9]+|X|Y|M|MT)", name, re.I):
        core = name[3:] if name.lower().startswith("chr") else name
        core = core.upper()
        return "chr" + ("M" if core == "MT" else core)
    return name


def _int(value, where):
    if not re.fullmatch(r"[0-9]{1,10}", value.strip()):
        raise QueryError(f"{where}: expected a whole-number coordinate, got {value!r}.")
    return int(value)


def decode(data):
    """Bytes from an upload or a form field to text, accepting gzip."""
    if isinstance(data, str):
        data = data.encode("utf-8")
    if data[:2] == b"\x1f\x8b":
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(data)) as stream:
                data = stream.read(MAX_BYTES + 1)
        except OSError:
            raise QueryError("The gzip upload could not be read.") from None
    if len(data) > MAX_BYTES:
        raise QueryError("Input is limited to 2 MB. Use the CLI for larger files.")
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise QueryError("Input must be UTF-8 text.") from None


def detect(lines):
    for line in lines[:50]:
        cols = line.split("\t")
        if len(cols) == 9 and cols[3].strip().isdigit() and cols[4].strip().isdigit():
            attrs = cols[8]
            if re.search(r'(?:^|;)\s*(?:ID|Parent)=', attrs):
                return "gff3"
            if GTF_ATTR.search(attrs):
                return "gtf"
            return "gff3" if "=" in attrs and '"' not in attrs else "gtf"
    for line in lines[:50]:
        cols = line.split()
        if len(cols) >= 3 and cols[1].isdigit() and cols[2].isdigit():
            return "bed"
    return "text"


def parse(text, fmt="auto", limit=MAX_TRANSCRIPTS):
    """Return (models, warnings). Each model: name, chrom, strand, kind, blocks."""
    if fmt not in FORMATS:
        raise QueryError("Choose auto, GTF, GFF3, BED or coordinate text.")
    lines = []
    for n, line in enumerate(text.splitlines(), start=1):
        if line.strip() and not line.lstrip().startswith(("#", "track ", "browser ")):
            lines.append((n, line.rstrip("\r")))
        elif line.startswith(">") or line.startswith("##FASTA"):
            pass
    if not lines:
        raise QueryError("Paste or upload at least one transcript model.")
    used = detect([line for _, line in lines]) if fmt == "auto" else fmt
    parser = {"gtf": _gff, "gff3": _gff, "bed": _bed, "text": _text}[used]
    raw, warnings = parser(lines, used)
    if not raw:
        raise QueryError(f"No transcript models were found in the {used.upper()} input.")
    if limit is not None and len(raw) > limit:
        raise QueryError(
            f"{len(raw)} models found. The browser checks up to {limit} at once; "
            "split the file or use JunctionAtlas.isoform(..., limit=None) in Python."
        )
    models = []
    for item in raw:
        model, notes = build_model(item)
        warnings.extend(f"{item['name']}: {w}" for w in notes)
        models.append(model)
    return models, warnings, used


GTF_ATTR = re.compile(r'(\S+)\s+"([^"]*)"')


def _gff(lines, fmt):
    exons = defaultdict(list)
    cds = defaultdict(list)
    meta = {}
    order = []
    warnings = []
    for n, line in lines:
        cols = line.split("\t")
        if len(cols) != 9:
            if line.startswith(">"):
                break
            raise QueryError(f"Line {n}: expected 9 tab-separated {fmt.upper()} columns.")
        chrom, _, feature, start, end, _, strand, _, attrs = cols
        feature = feature.lower()
        if fmt == "gtf":
            values = dict(GTF_ATTR.findall(attrs))
            parents = [values.get("transcript_id")] if values.get("transcript_id") else []
            ident = values.get("transcript_id")
            label = values.get("transcript_name") or ident
            gene = values.get("gene_name") or values.get("gene_id")
        else:
            values = {}
            for part in attrs.split(";"):
                if "=" in part:
                    k, v = part.split("=", 1)
                    values[k.strip()] = v.strip()
            parents = [p for p in values.get("Parent", "").split(",") if p]
            ident = values.get("ID")
            label = values.get("Name") or ident
            gene = values.get("gene_name") or values.get("gene")
        if feature in ("transcript", "mrna", "ncrna", "lnc_rna", "primary_transcript") and ident:
            meta.setdefault(ident, {})["label"] = label
            if gene:
                meta[ident]["gene"] = gene
            continue
        if feature not in ("exon", "cds"):
            continue
        if not parents:
            raise QueryError(
                f"Line {n}: exon without {'transcript_id' if fmt == 'gtf' else 'Parent'}."
            )
        lo, hi = _int(start, f"Line {n}"), _int(end, f"Line {n}")
        if not 1 <= lo <= hi:
            raise QueryError(f"Line {n}: start must be ≥1 and ≤ end.")
        for parent in parents:
            if parent not in exons and parent not in cds:
                order.append(parent)
            target = exons if feature == "exon" else cds
            target[parent].append((_chrom(chrom), strand, lo, hi, n))
            if fmt == "gtf":
                if gene:
                    meta.setdefault(parent, {}).setdefault("gene", gene)
                if label and label != parent:
                    meta.setdefault(parent, {}).setdefault("label", label)
    out = []
    for tid in order:
        blocks = exons.get(tid)
        if not blocks:
            blocks = cds[tid]
            warnings.append(f"{tid}: no exon features; CDS segments used as exons.")
        chroms = {b[0] for b in blocks}
        strands = {b[1] for b in blocks}
        if len(chroms) != 1 or len(strands) != 1:
            raise QueryError(f"{tid}: exons lie on more than one contig or strand.")
        info = meta.get(tid, {})
        name = tid if info.get("label") in (None, tid) else f"{info['label']} ({tid})"
        out.append(
            dict(
                name=name,
                chrom=blocks[0][0],
                strand=blocks[0][1],
                kind="exons",
                blocks=[(b[2], b[3]) for b in blocks],
                gene_hint=info.get("gene"),
            )
        )
    return out, warnings


def _bed(lines, fmt):
    singles = {}
    out = []
    for n, line in lines:
        cols = line.split("\t") if "\t" in line else line.split()
        if len(cols) < 3:
            raise QueryError(f"Line {n}: BED needs at least chrom, start and end.")
        chrom = _chrom(cols[0])
        start, end = _int(cols[1], f"Line {n}"), _int(cols[2], f"Line {n}")
        if end <= start:
            raise QueryError(f"Line {n}: BED end must exceed start (0-based, half-open).")
        name = cols[3] if len(cols) > 3 and cols[3] not in ("", ".") else f"line{n}"
        strand = cols[5] if len(cols) > 5 and cols[5] in ("+", "-", ".") else "."
        if len(cols) >= 12:
            count = _int(cols[9], f"Line {n}")
            sizes = [s for s in cols[10].split(",") if s.strip()]
            starts = [s for s in cols[11].split(",") if s.strip()]
            if count != len(sizes) or count != len(starts) or not count:
                raise QueryError(f"Line {n}: blockCount disagrees with block lists.")
            blocks = []
            for size, offset in zip(sizes, starts):
                a = start + _int(offset, f"Line {n}")
                blocks.append((a + 1, a + _int(size, f"Line {n}")))
            if max(b for _, b in blocks) != end:
                raise QueryError(f"Line {n}: the last block must end at chromEnd.")
            out.append(dict(name=name, chrom=chrom, strand=strand, kind="exons", blocks=blocks))
        else:
            # BED3-BED6: lines sharing a name are the exons of one model.
            item = singles.get(name)
            if item is None:
                item = singles[name] = dict(
                    name=name, chrom=chrom, strand=strand, kind="exons", blocks=[]
                )
                out.append(item)
            elif item["chrom"] != chrom or item["strand"] != strand:
                raise QueryError(f"Line {n}: {name} changes contig or strand.")
            item["blocks"].append((start + 1, end))
    return out, []


TEXT_LINE = re.compile(
    r"^(?:(?P<name>[^\s:]+)\s+)?(?P<chrom>[A-Za-z0-9_.-]+)\s*:\s*"
    r"(?P<ranges>[0-9]+\s*[-–]\s*[0-9]+(?:\s*[,;]\s*[0-9]+\s*[-–]\s*[0-9]+)*)"
    r"\s*(?:\(\s*(?P<s1>[+.-])\s*\)|:?\s*(?P<s2>[+.-]))?\s*$"
)


def _text(lines, fmt):
    """One exon chain per line (≥2 ranges), or junction lines grouped into one model."""
    out = []
    group = None
    header = None
    for n, line in lines:
        stripped = line.strip()
        if stripped.startswith(">"):
            header = stripped[1:].strip() or f"model{n}"
            group = None
            continue
        m = TEXT_LINE.match(stripped)
        if not m:
            raise QueryError(
                f"Line {n}: use chr17:7668421-7669690,7670609-7670715 (-) for exons "
                "or chr17:7669691-7670608:- for one junction per line."
            )
        ranges = [
            tuple(_int(v, f"Line {n}") for v in re.split(r"\s*[-–]\s*", r.strip()))
            for r in re.split(r"[,;]", m["ranges"])
        ]
        chrom = _chrom(m["chrom"])
        strand = m["s1"] or m["s2"] or "."
        name = m["name"] or header
        if len(ranges) >= 2:
            out.append(
                dict(
                    name=name or f"model{len(out) + 1}",
                    chrom=chrom,
                    strand=strand,
                    kind="exons",
                    blocks=ranges,
                )
            )
            group = None
            continue
        key = (name, chrom, strand)
        if group is None or group["key"] != key:
            group = dict(
                key=key,
                name=name or f"junctions{len(out) + 1}",
                chrom=chrom,
                strand=strand,
                kind="introns",
                blocks=[],
            )
            out.append(group)
        group["blocks"].append(ranges[0])
    for item in out:
        item.pop("key", None)
    return out, []


def build_model(item):
    """Normalise blocks into sorted exons and introns. Returns (model, warnings)."""
    notes = []
    blocks = sorted(item["blocks"])
    for lo, hi in blocks:
        if not 1 <= lo <= hi <= 4294967295:
            raise QueryError(f"{item['name']}: invalid interval {lo}-{hi}.")
    if len(blocks) > MAX_EXONS:
        raise QueryError(f"{item['name']}: more than {MAX_EXONS} blocks.")
    chain = True
    if item["kind"] == "exons":
        exons = []
        for lo, hi in blocks:
            if exons and lo <= exons[-1][1] + MIN_INTRON:
                gap = lo - exons[-1][1] - 1
                if gap < 0:
                    notes.append(f"overlapping exons at {lo:,} were merged.")
                elif gap > 0:
                    notes.append(
                        f"a {gap} bp gap at {exons[-1][1] + 1:,} is shorter than "
                        f"{MIN_INTRON} bp and was treated as an alignment gap, not an intron."
                    )
                exons[-1] = (exons[-1][0], max(exons[-1][1], hi))
            else:
                exons.append((lo, hi))
        introns = [(a[1] + 1, b[0] - 1) for a, b in zip(exons, exons[1:])]
        ends_known = True
    else:
        introns = list(dict.fromkeys(blocks))
        chain = all(a[1] < b[0] - 1 for a, b in zip(introns, introns[1:]))
        if not chain:
            notes.append(
                "the junctions overlap, so they are checked one by one, not as a transcript."
            )
            exons = []
        else:
            # Internal exons are implied; terminal exons are unknown stubs.
            exons = [(max(1, introns[0][0] - 60), max(1, introns[0][0] - 1))]
            exons += [(a[1] + 1, b[0] - 1) for a, b in zip(introns, introns[1:])]
            exons.append((introns[-1][1] + 1, introns[-1][1] + 60))
        ends_known = False
    lo = min(b[0] for b in (exons or introns))
    hi = max(b[1] for b in (exons or introns))
    if hi - lo + 1 > MAX_SPAN:
        raise QueryError(f"{item['name']}: spans more than 2 Mb.")
    strand = item["strand"] if item["strand"] in ("+", "-") else "."
    return (
        dict(
            name=item["name"],
            chrom=item["chrom"],
            strand=strand,
            lo=lo,
            hi=hi,
            exons=exons,
            introns=introns,
            chain=chain,
            ends_known=ends_known,
            kind=item["kind"],
            gene_hint=item.get("gene_hint"),
        ),
        notes,
    )


# ---------------------------------------------------------------- reference comparison


def _overlap(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def _bases(xs, ys):
    total = 0
    for x in xs:
        for y in ys:
            total += _overlap(x, y)
    return total


def _contiguous(small, big):
    n = len(small)
    return any(big[i : i + n] == small for i in range(len(big) - n + 1))


def numbering(count, strand):
    """Block index (genomic order) to its 1-based number in transcript direction."""
    return (lambda k: k + 1) if strand != "-" else (lambda k: count - k)


def classify(model, annotations, refs, site_genes):
    """Return (class, closest ref or None). refs: same contig, both strands, overlapping."""
    strand = model["strand"]
    span = (model["lo"], model["hi"])
    same = [r for r in refs if r["strand"] == strand] if strand in ("+", "-") else []
    other = [r for r in refs if r["strand"] != strand] if strand in ("+", "-") else []
    introns = [tuple(i) for i in model["introns"]]

    def score(r):
        shared = len(set(introns) & set(r["introns"]))
        sites = len({i[0] for i in introns} & {i[0] for i in r["introns"]}) + len(
            {i[1] for i in introns} & {i[1] for i in r["introns"]}
        )
        ends = abs(model["lo"] - r["lo"]) + abs(model["hi"] - r["hi"])
        return (shared, sites, _bases(model["exons"] or introns, r["exons"]), -ends)

    near = [r for r in same if _overlap(span, (r["lo"], r["hi"]))]
    closest = max(near, key=score) if near else None

    if not model["chain"]:
        return "junction-set", closest
    if not introns:
        if near or (strand not in ("+", "-") and refs):
            return "mono-exon", closest
        return ("antisense" if other else "intergenic"), None
    chain = tuple(introns)
    if any(tuple(r["introns"]) == chain for r in same):
        exact = [r for r in same if tuple(r["introns"]) == chain]
        best = max(exact, key=score)
        return "FSM", best
    ism = [r for r in same if _contiguous(list(chain), r["introns"])]
    if ism:
        return "ISM", max(ism, key=score)
    known_sites = [a.get("donor_known") for a in annotations] + [
        a.get("acceptor_known") for a in annotations
    ]
    if len(site_genes) >= 2:
        spans = {r["gene_id"]: (r["gene_lo"], r["gene_hi"]) for r in same}
        check_lo = model["lo"] if model["ends_known"] else introns[0][0]
        check_hi = model["hi"] if model["ends_known"] else introns[-1][1]
        if not any(
            g in spans and spans[g][0] <= check_lo and check_hi <= spans[g][1]
            for g in site_genes
        ):
            return "fusion", closest
    if all(known_sites):
        return "NIC", closest
    if any(known_sites):
        return "NNC", closest
    if near or (strand not in ("+", "-") and refs):
        return "genic", closest
    return ("antisense" if other else "intergenic"), closest


def differences(model, ref, refs):
    """Human-readable structural differences between the model and one reference."""
    if ref is None or not model["introns"]:
        return []
    strand = model["strand"]
    rex, rin = ref["exons"], [tuple(i) for i in ref["introns"]]
    ex_no = numbering(len(rex), strand)
    in_no = numbering(len(rin), strand)
    uin = [tuple(i) for i in model["introns"]]
    uex = model["exons"]
    events = []
    if tuple(uin) == tuple(rin):
        if model["ends_known"]:
            first = (uex[0][0] - rex[0][0]) if strand != "-" else (rex[-1][1] - uex[-1][1])
            last = (uex[-1][1] - rex[-1][1]) if strand != "-" else (rex[0][0] - uex[0][0])
            if first:
                events.append(
                    dict(kind="end", text=f"5′ end {abs(first):,} bp {'shorter' if first > 0 else 'longer'}")
                )
            if last:
                events.append(
                    dict(kind="end", text=f"3′ end {abs(last):,} bp {'longer' if last > 0 else 'shorter'}")
                )
        return events
    if _contiguous(uin, rin):
        k = rin.index(uin[0])
        a, b = in_no(k), in_no(k + len(uin) - 1)
        lo_n, hi_n = min(a, b), max(a, b)
        events.append(
            dict(kind="fragment", text=f"Covers introns {lo_n}–{hi_n} of {len(rin)} (a fragment)")
        )
        return events
    span = (min(i[0] for i in uin), max(i[1] for i in uin))
    for k, e in enumerate(rex):
        if 0 < k < len(rex) - 1 and any(u[0] <= e[0] and e[1] <= u[1] for u in uin):
            events.append(
                dict(kind="skip", text=f"Skips exon {ex_no(k)} ({e[0]:,}–{e[1]:,}, {e[1] - e[0] + 1} bp)")
            )
    if model["ends_known"]:
        for k, r in enumerate(rin):
            if any(x[0] <= r[0] and r[1] <= x[1] for x in uex):
                events.append(
                    dict(kind="retained", text=f"Retains intron {in_no(k)} ({r[1] - r[0] + 1:,} bp)")
                )
    donor_side = "lo" if strand != "-" else "hi"
    for u in uin:
        if u in rin:
            continue
        same_lo = [k for k, r in enumerate(rin) if r[0] == u[0]]
        same_hi = [k for k, r in enumerate(rin) if r[1] == u[1]]
        if same_lo and same_hi:
            continue  # exon skipping, reported above
        if same_lo or same_hi:
            k = same_lo[0] if same_lo else same_hi[0]
            r = rin[k]
            moved = "hi" if same_lo else "lo"
            d = (u[1] - r[1]) if moved == "hi" else (u[0] - r[0])
            shift = d if strand != "-" else -d
            site = "5′ splice site (donor)" if moved == donor_side else "3′ splice site (acceptor)"
            events.append(
                dict(
                    kind="alt_site",
                    text=f"Alternative {site} of intron {in_no(k)}: {abs(shift):,} bp "
                    f"{'downstream' if shift > 0 else 'upstream'}",
                )
            )
            continue
        inside = [k for k, e in enumerate(rex) if e[0] <= u[0] and u[1] <= e[1]]
        if inside:
            events.append(
                dict(kind="new_intron", text=f"New intron {u[0]:,}–{u[1]:,} inside exon {ex_no(inside[0])}")
            )
        elif _overlap(u, span):
            events.append(dict(kind="new_intron", text=f"New intron {u[0]:,}–{u[1]:,}"))
    known_exons = {tuple(e) for r in refs if r["strand"] == strand for e in r["exons"]}
    internal = uex[1:-1] if len(uex) > 2 else []
    for e in internal:
        if any(_overlap(e, x) for x in rex):
            continue
        size = e[1] - e[0] + 1
        if tuple(e) in known_exons:
            other = next(
                r["transcript_id"]
                for r in refs
                if r["strand"] == strand and tuple(e) in {tuple(x) for x in r["exons"]}
            )
            events.append(
                dict(kind="exon_elsewhere", text=f"Includes exon {e[0]:,}–{e[1]:,} ({size} bp) of {other}")
            )
        else:
            frame = "keeps" if size % 3 == 0 else "shifts"
            events.append(
                dict(
                    kind="new_exon",
                    text=f"New exon {e[0]:,}–{e[1]:,} ({size} bp; {frame} the reading frame if coding)",
                )
            )
    if model["ends_known"] and len(uex) > 1:
        first, last = (uex[0], uex[-1]) if strand != "-" else (uex[-1], uex[0])
        rfirst, rlast = (rex[0], rex[-1]) if strand != "-" else (rex[-1], rex[0])
        if not any(_overlap(first, x) for x in rex):
            events.append(dict(kind="end", text="Alternative first exon"))
        elif not _overlap(first, rfirst):
            events.append(dict(kind="end", text="Starts at a downstream exon"))
        if not any(_overlap(last, x) for x in rex):
            events.append(dict(kind="end", text="Alternative last exon"))
        elif not _overlap(last, rlast):
            events.append(dict(kind="end", text="Ends at an upstream exon"))
    return events


# ---------------------------------------------------------------- database steps


def references(c, model):
    """Reference transcripts on the model contig whose gene overlaps the model, both strands."""
    data = locus.rows(
        c,
        """SELECT e.transcript_id,e.gene_id,g.symbol,g.strand,g.lo AS gene_lo,g.hi AS gene_hi,
                  list([e.lo,e.hi] ORDER BY e.lo) AS exons
           FROM exons e JOIN genes g USING(gene_id)
           WHERE g.chrom=? AND g.lo<=? AND g.hi>=?
           GROUP BY ALL""",
        [model["chrom"], model["hi"], model["lo"]],
    )
    for r in data:
        r["exons"] = [tuple(e) for e in r["exons"]]
        r["introns"] = [(a[1] + 1, b[0] - 1) for a, b in zip(r["exons"], r["exons"][1:])]
        r["lo"], r["hi"] = r["exons"][0][0], r["exons"][-1][1]
    data.sort(key=lambda r: (-sum(b - a + 1 for a, b in r["exons"]), r["transcript_id"]))
    return data


def site_genes(c, model):
    if not model["introns"] or model["strand"] not in ("+", "-"):
        return set()
    los = [i[0] for i in model["introns"]]
    his = [i[1] for i in model["introns"]]
    return {
        g
        for (g,) in c.execute(
            """SELECT DISTINCT gene_id FROM introns WHERE chrom=? AND strand=?
               AND (lo IN (SELECT unnest(?::UINTEGER[])) OR hi IN (SELECT unnest(?::UINTEGER[])))""",
            [model["chrom"], model["strand"], los, his],
        ).fetchall()
    }


def infer_strand(c, cfg, q, model):
    """Pick the strand with more reference sites, then more observed exact junctions."""
    if not model["introns"]:
        hits = locus.rows(
            c,
            "SELECT DISTINCT strand FROM genes WHERE chrom=? AND lo<=? AND hi>=?",
            [model["chrom"], model["hi"], model["lo"]],
        )
        return hits[0]["strand"] if len(hits) == 1 else None
    los = [i[0] for i in model["introns"]]
    his = [i[1] for i in model["introns"]]
    score = {"+": 0, "-": 0}
    for strand, n in c.execute(
        """SELECT strand,count(*) FROM introns WHERE chrom=?
           AND (lo IN (SELECT unnest(?::UINTEGER[])) OR hi IN (SELECT unnest(?::UINTEGER[])))
           GROUP BY 1""",
        [model["chrom"], los, his],
    ).fetchall():
        if strand in score:
            score[strand] += n * 1000
    path = source.files(c, cfg, source.dataset_for(cfg, q), model["chrom"])["junction"]
    _pairs(c, model["introns"])
    for strand, n in c.execute(
        """SELECT j.strand,sum(j.samples_count) FROM read_parquet(?) j
           JOIN iq q ON j.start=q.lo AND j."end"=q.hi
           WHERE j.chromosome=? AND j.start BETWEEN ? AND ? GROUP BY 1""",
        [path, model["chrom"], min(los), max(los)],
    ).fetchall():
        if strand in score:
            score[strand] += int(n or 0)
    best = max(score, key=score.get)
    return best if score[best] > 0 and score["+"] != score["-"] else None


def _pairs(c, introns):
    """Temp table iq(k, lo, hi) holding the model introns in genomic order."""
    c.execute("DROP TABLE IF EXISTS iq")
    c.execute("CREATE TEMP TABLE iq(k INTEGER, lo UINTEGER, hi UINTEGER)")
    c.executemany("INSERT INTO iq VALUES (?,?,?)", [[k, a, b] for k, (a, b) in enumerate(introns)])


def snap(c, cfg, q, model, tolerance):
    """Move each unobserved intron to the best-supported observed one within ±tolerance."""
    if not tolerance or not model["introns"]:
        return []
    path = source.files(c, cfg, source.dataset_for(cfg, q), model["chrom"])["junction"]
    shifts = []
    introns = list(model["introns"])
    for k, (lo, hi) in enumerate(introns):
        found = c.execute(
            """SELECT start,"end",samples_count FROM read_parquet(?) WHERE chromosome=? AND strand=?
               AND start BETWEEN ? AND ? AND "end" BETWEEN ? AND ?
               ORDER BY (start=? AND "end"=?) DESC, samples_count DESC,
                        abs(start::BIGINT-?)+abs("end"::BIGINT-?), start LIMIT 1""",
            [path, model["chrom"], model["strand"], max(1, lo - tolerance), lo + tolerance,
             max(1, hi - tolerance), hi + tolerance, lo, hi, lo, hi],
        ).fetchone()
        if found and (found[0], found[1]) != (lo, hi):
            introns[k] = (found[0], found[1])
            shifts.append(dict(index=k, original=[lo, hi], moved=[found[0], found[1]]))
    valid = all(a[1] < b[0] - 1 for a, b in zip(introns, introns[1:]))
    if not shifts or not valid:
        return []
    new_exons = None
    if model["exons"]:
        exons = [list(e) for e in model["exons"]]
        for k, (lo, hi) in enumerate(introns):
            exons[k][1] = lo - 1
            exons[k + 1][0] = hi + 1
        if any(a > b for a, b in exons):
            return []
        new_exons = [tuple(e) for e in exons]
    model["introns"] = introns
    if new_exons is not None:
        model["exons"] = new_exons
    return shifts


def cohort_tables(c, cfg, items):
    """Temp tables is{i}: the eligible runs of each cohort with their grouping labels."""
    cohorts = []
    for i, item in enumerate(items):
        ds = source.dataset_for(cfg, item)
        cond, args = source.cohort_filter(item, ds)
        c.execute(
            f"""CREATE OR REPLACE TEMP TABLE is{i} AS SELECT rail_id,run,study,tissue,cell_line
                FROM samples WHERE {cond} AND junction_count>0""",
            args,
        )
        eligible = c.execute(f"SELECT count(*) FROM is{i}").fetchone()[0]
        cohorts.append(
            dict(
                cohort=item.cohort,
                dataset=ds,
                eligible=eligible,
                filters=item.filters(),
                unit="indexed record" if ds == "gtexv2" else "run",
                field="tissue" if ds == "gtexv2" else "study",
            )
        )
    return cohorts


def support(c, cfg, item, cohort, i, model, novel):
    """Per-intron detection and per-run co-occurrence of the model's junctions."""
    introns = model["introns"]
    k_all = len(introns)
    empty = dict(
        per_intron=[dict(id=None, runs=0, studies=0, reads=0, source_runs=0) for _ in introns],
        all_runs=0,
        novel_runs=0 if novel else None,
        histogram=[0] * (k_all + 1),
        groups=[],
        group_count=0,
    )
    if not introns or model["strand"] not in ("+", "-"):
        empty["histogram"][0] = cohort["eligible"]
        return empty
    paths = source.files(c, cfg, cohort["dataset"], model["chrom"])
    for name in ("im", "ih"):
        c.execute(f"DROP TABLE IF EXISTS {name}")
    _pairs(c, introns)
    c.execute(
        """CREATE TEMP TABLE im AS SELECT q.k, j.snaptron_id AS id, j.left_motif, j.right_motif,
               j.annotated AS snaptron_annotated, j.samples_count AS source_runs,
               j.coverage_sum AS source_reads
           FROM read_parquet(?) j JOIN iq q ON j.start=q.lo AND j."end"=q.hi
           WHERE j.chromosome=? AND j.strand=? AND j.start BETWEEN ? AND ?""",
        [paths["junction"], model["chrom"], model["strand"], model["lo"], model["hi"]],
    )
    n, first, last = c.execute("SELECT count(*),min(id),max(id) FROM im").fetchone()
    chunks = [paths[k] for k in source.READ_PARTITIONS if k == "gt3" or int(k) >= item.min_reads]
    if n:
        c.execute(
            f"""CREATE TEMP TABLE ih AS
                SELECT m.k, r.rail_id, r.reads::UINTEGER AS reads, s.{cohort['field']} AS label
                FROM read_parquet(?, union_by_name=true) r JOIN im m ON m.id=r.snaptron_id
                JOIN is{i} s ON s.rail_id=r.rail_id
                WHERE r.snaptron_id BETWEEN ? AND ? AND r.reads>=?""",
            [chunks, first, last, item.min_reads],
        )
    else:
        c.execute("CREATE TEMP TABLE ih(k INTEGER, rail_id UINTEGER, reads UINTEGER, label VARCHAR)")
    per = {
        r["k"]: r
        for r in locus.rows(
            c,
            """SELECT m.k, m.id, m.left_motif, m.right_motif, m.snaptron_annotated,
                      m.source_runs, m.source_reads,
                      count(h.rail_id) AS runs, count(DISTINCT h.label) AS studies,
                      coalesce(sum(h.reads),0)::BIGINT AS reads, median(h.reads) AS median
               FROM im m LEFT JOIN ih h USING(k) GROUP BY ALL""",
        )
    }
    out = dict(
        per_intron=[
            per.get(k, dict(id=None, runs=0, studies=0, reads=0, source_runs=0))
            for k in range(k_all)
        ]
    )
    novel_list = sorted(novel)
    stats = c.execute(
        """WITH r AS (SELECT rail_id, any_value(label) AS label, count(DISTINCT k) AS n,
                count(DISTINCT k) FILTER (WHERE k IN (SELECT unnest(?::INTEGER[]))) AS nn
             FROM ih GROUP BY rail_id)
           SELECT n, count(*), count(*) FILTER (WHERE nn=?) FROM r GROUP BY n""",
        [novel_list, len(novel_list)],
    ).fetchall()
    hist = [0] * (k_all + 1)
    novel_runs = 0
    for n_found, runs, with_novel in stats:
        hist[n_found] = runs
        novel_runs += with_novel
    hist[0] = cohort["eligible"] - sum(hist[1:])
    out.update(
        histogram=hist,
        all_runs=hist[k_all],
        novel_runs=novel_runs if novel_list else None,
    )
    groups = locus.rows(
        c,
        f"""WITH r AS (SELECT rail_id, count(DISTINCT k) AS n,
                count(DISTINCT k) FILTER (WHERE k IN (SELECT unnest(?::INTEGER[]))) AS nn
             FROM ih GROUP BY rail_id),
           denom AS (SELECT {cohort['field']} AS label, count(*) AS eligible FROM is{i} GROUP BY 1),
           agg AS (SELECT s.{cohort['field']} AS label,
                count(*) FILTER (WHERE r.n=?) AS full_runs,
                count(*) FILTER (WHERE ? AND r.nn=?) AS novel_runs,
                count(*) FILTER (WHERE r.nn>0) AS any_novel,
                count(*) AS any_runs
             FROM r JOIN is{i} s USING(rail_id) GROUP BY 1)
           SELECT a.label, st.title, d.eligible, a.full_runs, a.novel_runs, a.any_novel, a.any_runs,
                  count(*) OVER () AS total
           FROM agg a JOIN denom d ON d.label IS NOT DISTINCT FROM a.label
           LEFT JOIN studies st ON st.dataset=? AND st.study=a.label
           WHERE a.label IS NOT NULL AND (a.full_runs>0 OR a.novel_runs>0)
           ORDER BY a.novel_runs DESC, a.full_runs DESC, a.full_runs/d.eligible DESC, a.label
           LIMIT 200""",
        [novel_list, k_all, bool(novel_list), len(novel_list), cohort["dataset"]],
    )
    out["group_count"] = groups[0]["total"] if groups else 0
    for g in groups:
        g.pop("total")
        if not novel_list:
            g["novel_runs"] = None
    out["groups"] = groups
    return out


def analyse(atlas, c, q, items, models, warnings, tolerance):
    cfg = atlas.config
    if not 0 <= tolerance <= MAX_TOLERANCE:
        raise QueryError(f"Tolerance must be between 0 and {MAX_TOLERANCE} bp.")
    cohorts = cohort_tables(c, cfg, items)
    results = []
    for model in models:
        notes = []
        if atlas.sizes:
            check_hi = model["hi"] if model["ends_known"] else max(b[1] for b in model["introns"])
            if model["chrom"] not in atlas.sizes or check_hi > atlas.sizes[model["chrom"]]:
                raise QueryError(
                    f"{model['name']}: {model['chrom']}:{model['lo']}-{model['hi']} is outside "
                    f"the {atlas.assembly} assembly. Check the species and assembly selector."
                )
            if not model["ends_known"] and model["exons"]:
                cap = atlas.sizes[model["chrom"]]
                last = model["exons"][-1]
                if last[1] > cap:
                    model["exons"][-1] = (min(last[0], cap), cap)
                    model["hi"] = cap
        if model["strand"] not in ("+", "-"):
            guess = infer_strand(c, cfg, items[0], model)
            if guess:
                model["strand"] = guess
                notes.append(f"Strand not given; inferred {guess} from known and observed junctions.")
            else:
                notes.append("Strand not given and could not be inferred; junction support is unavailable.")
        shifts = []
        if model["strand"] in ("+", "-"):
            shifts = snap(c, cfg, items[0], model, tolerance)
        for s in shifts:
            notes.append(
                f"Intron {s['original'][0]:,}–{s['original'][1]:,} snapped to observed "
                f"{s['moved'][0]:,}–{s['moved'][1]:,} (±{tolerance} bp tolerance)."
            )
        model["lo"] = min(b[0] for b in (model["exons"] or model["introns"]))
        model["hi"] = max(b[1] for b in (model["exons"] or model["introns"]))
        introns = [
            dict(chrom=model["chrom"], lo=a, hi=b, strand=model["strand"]) for a, b in model["introns"]
        ]
        if introns:
            locus.annotate(c, model, introns)
        for k, r in enumerate(introns):
            r["key"] = junction_key(r)
            r["length"] = r["hi"] - r["lo"] + 1
            r["shifted_from"] = next((s["original"] for s in shifts if s["index"] == k), None)
        refs = references(c, model)
        genes = site_genes(c, model)
        klass, closest = classify(model, introns, refs, genes)
        events = differences(model, closest, refs)
        novel = {k for k, r in enumerate(introns) if r["reference"] != "pair"}
        new_sites = sum(
            (not r.get("donor_known")) + (not r.get("acceptor_known"))
            for r in introns
            if r["reference"] != "pair"
        )
        tracks = []
        for i, (item, cohort) in enumerate(zip(items, cohorts)):
            tracks.append(support(c, cfg, item, cohort, i, model, novel))
        for k, r in enumerate(introns):
            for f in ("left_motif", "right_motif", "snaptron_annotated"):
                r[f] = None
                for t in tracks:
                    if t["per_intron"][k].get(f) is not None:
                        r[f] = t["per_intron"][k][f]
                        if f.endswith("motif"):
                            r[f] = r[f].upper()
                        break
            r["tracks"] = [
                {
                    key: t["per_intron"][k].get(key)
                    for key in ("id", "runs", "studies", "reads", "median", "source_runs")
                }
                for t in tracks
            ]
            r["novel"] = k in novel
            r["number"] = numbering(len(introns), model["strand"])(k)
        for t in tracks:
            t.pop("per_intron")
        gene = None
        if closest:
            gene = dict(gene_id=closest["gene_id"], symbol=closest["symbol"])
        else:
            same = [r for r in refs if r["strand"] == model["strand"]]
            if same:
                gene = dict(gene_id=same[0]["gene_id"], symbol=same[0]["symbol"])
        gene_refs = [r for r in refs if gene and r["gene_id"] == gene["gene_id"]]
        shared = len(set(map(tuple, model["introns"])) & set(closest["introns"])) if closest else 0
        results.append(
            dict(
                name=model["name"],
                chrom=model["chrom"],
                strand=model["strand"],
                lo=model["lo"],
                hi=model["hi"],
                kind=model["kind"],
                ends_known=model["ends_known"],
                exons=[list(e) for e in model["exons"]],
                introns=introns,
                cls=klass,
                class_label=CLASSES[klass],
                gene=gene,
                antisense=(
                    sorted({r["symbol"] for r in refs if r["strand"] != model["strand"]})
                    if model["strand"] in ("+", "-")
                    else []
                ),
                closest=None
                if closest is None
                else dict(
                    transcript_id=closest["transcript_id"],
                    gene_id=closest["gene_id"],
                    symbol=closest["symbol"],
                    introns=len(closest["introns"]),
                    shared=shared,
                ),
                events=events,
                novel_introns=len(novel),
                new_sites=new_sites,
                new_exons=sum(e["kind"] == "new_exon" for e in events),
                support=tracks,
                references=[
                    dict(transcript_id=r["transcript_id"], exons=[list(e) for e in r["exons"]])
                    for r in gene_refs[:60]
                ],
                reference_count=len(gene_refs),
                warnings=notes,
            )
        )
    return dict(transcripts=results, cohorts=cohorts, warnings=warnings)
