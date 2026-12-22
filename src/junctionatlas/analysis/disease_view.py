"""Serve the disease pages and the diseases of one junction."""

INDEX = (
    "disease", "label", "group", "material", "studies", "n_case", "n_control", "genes",
    "junctions", "novel", "top_genes",
)
GROUPS = INDEX[2:10]
STUDIES = (
    "study", "title", "cid", "sign", "case_label", "control_label", "only", "n_case", "n_control",
    "counted", "note",
)
JUNCTIONS = (
    "chrom", "lo", "hi", "strand", "symbol", "known", "site", "mean", "chance", "covered", "agree",
    "opposite", "without_one", "gtex", "copies", "rearranged", "partner", "place",
)
COLUMNS = {"diseases": INDEX, "disease": JUNCTIONS + ("others", "changes")}
NAMES = ("disease_groups", "disease_studies", "disease_junctions", "disease_elsewhere")
RARE = 0.01  # Share of GTEx samples below which a junction counts as rare in healthy tissue.
CHANGE = 0.05


def _files(web):
    paths = [web / f"{name}.parquet" for name in NAMES]
    return [str(p) for p in paths] if all(p.is_file() for p in paths) else None


def _quoted(names, prefix=""):
    return ",".join(f'{prefix}"{name}"' for name in names)


def index(connection, web, read):
    """Every disease and tissue group, with the genes that lead its list."""
    files = _files(web)
    if files is None:
        return dict(rows=[])
    return dict(
        rows=read(
            connection,
            f"""WITH genes AS (SELECT disease, "group", symbol, min(place) AS best FROM read_parquet(?)
                  WHERE symbol IS NOT NULL AND NOT starts_with(symbol,'ENSG') AND NOT copies AND NOT rearranged
                  GROUP BY ALL),
                top AS (SELECT disease, "group", list(symbol ORDER BY best)[:6] AS top_genes FROM genes GROUP BY ALL)
                SELECT {_quoted(INDEX[:-1], "g.")}, top_genes
                FROM read_parquet(?) g LEFT JOIN top USING (disease, "group")
                ORDER BY lower(label), junctions DESC, studies DESC""",
            [files[2], files[0]],
        )
    )


def page(connection, web, name, group, kind, gene, rare, limit, read):
    """One disease in one tissue group. Each gene shows its best junction unless a gene is named."""
    empty = dict(definition=None, studies=[], left_out=[], rows=[])
    files = _files(web)
    if files is None:
        return empty
    groups = read(
        connection,
        f"""SELECT label, {_quoted(GROUPS)} FROM read_parquet(?) WHERE disease=?
            ORDER BY junctions DESC, studies DESC, "group" """,
        [files[0], name],
    )
    if not groups:
        return empty
    label = groups[0]["label"]
    for row in groups:
        del row["label"]
    chosen = next((g for g in groups if g["group"] == group), groups[0])
    studies = read(
        connection,
        f"""SELECT {_quoted(STUDIES)} FROM read_parquet(?) WHERE disease=? AND "group"=? ORDER BY position""",
        [files[1], name, chosen["group"]],
    )
    for study in studies:
        study["cid"] = None if study["cid"] is None else str(study["cid"])
    left_out = read(
        connection,
        """SELECT study, title, note FROM read_parquet(?) WHERE disease=? AND "group" IS NULL ORDER BY study""",
        [files[1], name],
    )
    where, values = ['disease=?', '"group"=?'], [files[2], name, chosen["group"]]
    if kind:
        where.append("known=?")
        values.append(kind == "known")
    if gene:
        where.append("upper(symbol)=upper(?)")
        values.append(gene)
    if rare:
        where.append(f"gtex<={RARE}")
    rows = read(
        connection,
        f"""WITH picked AS (
              SELECT *, row_number() OVER same_gene AS turn, count(*) OVER (PARTITION BY gene)-1 AS others
              FROM (SELECT *, coalesce(symbol, chrom||':'||lo||strand) AS gene FROM read_parquet(?)
                    WHERE {" AND ".join(where)})
              WINDOW same_gene AS (PARTITION BY gene ORDER BY place))
            SELECT {_quoted(JUNCTIONS)}, others, positions, deltas, n_case, n_control FROM picked
            WHERE turn=1 OR ? ORDER BY copies OR rearranged, place LIMIT ?""",
        [*values, bool(gene), limit],
    )
    for row in rows:
        # One entry per study, in page order. None means too few reads, never a small change.
        found = {
            p: dict(change=round(d, 3), n_case=a, n_control=b)
            for p, d, a, b in zip(*(row.pop(n) for n in ("positions", "deltas", "n_case", "n_control")))
        }
        row["changes"] = [found.get(i) for i in range(len(studies))]
    return dict(
        definition=dict(disease=name, label=label, groups=groups, **chosen),
        studies=studies, left_out=left_out, rows=rows,
    )


def junction(connection, web, coords, read, limit=80):
    """What one junction does in every disease with enough reads, including no change."""
    files = _files(web)
    if files is None:
        return []
    return read(
        connection,
        """SELECT disease, label, "group", material, studies, site, mean, covered, agree, opposite, listed
           FROM read_parquet(?) WHERE chrom=? AND lo=? AND hi=? AND strand=?
           ORDER BY listed DESC, abs(mean) DESC, label, "group" LIMIT ?""",
        [files[3], *coords, limit],
    )


def best_disease(web, where):
    """SQL and paths for the strongest disease of each junction in a region."""
    files = _files(web)
    if files is None:
        return None
    return (
        f"""SELECT chrom, lo, hi, strand, max_by(struct_pack(label, "group", mean, covered, agree, chance),
                agree/covered*abs(mean)*least(covered,6)) AS disease_hit
            FROM (SELECT j.*, g.label FROM read_parquet(?) j
                  JOIN (SELECT disease, "group", label FROM read_parquet(?)) g USING (disease, "group")
                  WHERE NOT copies AND NOT rearranged)
            WHERE {where} GROUP BY ALL""",
        [files[2], files[0]],
    )


def describe(hit):
    verb = "used more" if hit["mean"] > 0 else "used less"
    return (
        f"{hit['label']} ({hit['group'].lower()}): {verb} in {hit['agree']} of {hit['covered']} "
        f"studies with enough reads, by {abs(hit['mean']) * 100:.0f} points on average."
    )


def flatten(payload):
    """Return formatted rows for a table export without mutating payload."""
    if payload["view"] == "diseases":
        return [{**row, "top_genes": ",".join(row["top_genes"] or [])} for row in payload["rows"]]
    names = [study["study"] for study in payload["studies"]]
    return [
        {
            **row,
            "changes": ";".join(
                f"{name}={'NA' if c is None else format(c['change'], '+.3f')}"
                for name, c in zip(names, row["changes"])
            ),
        }
        for row in payload["rows"]
    ]
