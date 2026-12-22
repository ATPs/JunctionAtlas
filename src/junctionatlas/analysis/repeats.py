"""Serve the topics whose studies change the same junctions."""

from functools import lru_cache
import re

import duckdb

INDEX = (
    "topic", "kind", "label", "aliases", "studies", "genes", "junctions", "novel",
    "top_genes", "top_novel",
)
STUDIES = (
    "study", "cid", "sign", "case_label", "control_label", "n_case", "n_control", "review",
)
JUNCTIONS = (
    "chrom", "lo", "hi", "strand", "symbol", "known", "site", "rising", "agree", "opposite",
    "size", "chance", "copies", "place", "covered",
)
COLUMNS = {"topics": INDEX, "topic": JUNCTIONS + ("others", "changes")}
STRICT = 0.05  # Chance rate at which a topic counts as a reason to look at a junction.


def _files(web):
    paths = [web / f"{name}.parquet" for name in ("topics", "topic_members", "topic_junctions")]
    return paths if all(p.is_file() for p in paths) else None


@lru_cache(maxsize=8)
def _has_covered(path, modified):
    with duckdb.connect() as c:
        return "covered" in [r[0] for r in c.execute("DESCRIBE FROM read_parquet(?)", [path]).fetchall()]


def _covered(files):
    """SQL for the studies with enough reads. Older releases cannot tell, so they give NULL."""
    path = files[2]
    return "covered" if _has_covered(str(path), path.stat().st_mtime_ns) else "NULL::INTEGER AS covered"


def index(connection, web, read):
    files = _files(web)
    if files is None:
        return dict(rows=[])
    return dict(
        rows=read(
            connection,
            f"SELECT {','.join(INDEX)} FROM read_parquet(?) ORDER BY kind, genes DESC, label",
            [str(files[0])],
        )
    )


def topic(connection, web, name, kind, gene, limit, read):
    """One topic with its studies. Each gene shows its best junction unless a gene is named."""
    files = _files(web)
    found = [] if files is None else read(
        connection, f"SELECT {','.join(INDEX)} FROM read_parquet(?) WHERE topic=?",
        [str(files[0]), name],
    )
    if not found:
        return dict(definition=None, studies=[], rows=[])
    studies = read(
        connection,
        f"SELECT {','.join(STUDIES)} FROM read_parquet(?) WHERE topic=? ORDER BY position",
        [str(files[1]), name],
    )
    for study in studies:
        study["cid"] = str(study["cid"])
    where, values = ["topic=?"], [str(files[2]), name]
    if kind:
        where.append("known=?")
        values.append(kind == "known")
    if gene:
        where.append("upper(symbol)=upper(?)")
        values.append(gene)
    rows = read(
        connection,
        f"""WITH picked AS (
              SELECT *, row_number() OVER same_gene AS turn, count(*) OVER (PARTITION BY gene)-1 AS others
              FROM (SELECT *, coalesce(symbol, chrom||':'||lo||strand) AS gene FROM read_parquet(?)
                    WHERE {" AND ".join(where)})
              WINDOW same_gene AS (PARTITION BY gene ORDER BY place))
            SELECT {",".join(JUNCTIONS[:-1])}, {_covered(files)}, others, positions, deltas FROM picked
            WHERE turn=1 OR ? ORDER BY copies, place LIMIT ?""",
        [*values, bool(gene), limit],
    )
    for row in rows:
        # One value per study, in the order of the studies. None means too few samples with
        # enough reads. In releases without covered it can also mean a change below 5 points.
        changes = dict(zip(row.pop("positions"), row.pop("deltas")))
        row["changes"] = [
            None if changes.get(i) is None else round(changes[i], 3) for i in range(len(studies))
        ]
    return dict(definition=found[0], studies=studies, rows=rows)


def junction(connection, web, coords, read, limit=12):
    """Topics that list one junction, with the most specific topic first."""
    files = _files(web)
    if files is None:
        return []
    rows = read(
        connection,
        f"""SELECT j.topic, t.kind, t.label, t.studies, site, rising, agree, opposite, size, chance, copies,
             {_covered(files)}
           FROM read_parquet(?) j JOIN read_parquet(?) t USING (topic)
           WHERE chrom=? AND lo=? AND hi=? AND strand=? ORDER BY t.junctions, size DESC LIMIT ?""",
        [str(files[2]), str(files[0]), *coords, limit],
    )
    for row in rows:
        row["text"] = describe(row)
    return rows


def best_topic(web, where):
    """SQL and paths for the most specific reliable topic of each junction in a region."""
    files = _files(web)
    if files is None:
        return None
    drop = "EXCLUDE (covered)" if _covered(files) == "covered" else ""
    return (
        f"""SELECT chrom, lo, hi, strand, min_by(struct_pack(topic, label, studies, rising, agree,
                opposite, size, chance, covered), junctions-size) AS topic_hit
            FROM (SELECT j.* {drop}, {_covered(files)}, t.label, t.studies, t.junctions FROM read_parquet(?) j
                  JOIN read_parquet(?) t USING (topic)
                  WHERE chance<={STRICT} AND NOT copies)
            WHERE {where} GROUP BY ALL""",
        [str(files[2]), str(files[0])],
    )


def describe(hit):
    verb = "used more" if hit["rising"] else "used less"
    chance = hit["chance"] * 100
    shown = "less than 1%" if chance < 1 else f"about {chance:.0f}%"
    # Older releases leave open whether the other studies have little change or little data.
    covered = hit.get("covered")
    share = f"{covered} studies with enough reads" if covered else f"the topic's {hit['studies']} studies"
    against = f" and the opposite in {hit['opposite']}" if hit["opposite"] else ""
    return (
        f"{hit['label']}: {verb} in {hit['agree']} of {share}{against}, by "
        f"{hit['size'] * 100:.0f} points on average. Chance alone explains {shown} of such findings."
    )


def spellings(connection, term):
    """Other names of the gene a search word spells out, or nothing for ordinary words."""
    plain = re.sub(r"[^A-Z0-9]", "", term.upper())
    if len(plain) < 3:
        return []
    strip = "regexp_replace(upper({}),'[^A-Z0-9]','','g')"
    found = connection.execute(
        f"""WITH hit AS (SELECT gene_id FROM genes WHERE {strip.format("symbol")}=?
                         UNION SELECT gene_id FROM aliases WHERE {strip.format("alias")}=?)
            SELECT symbol AS name, true AS main FROM genes JOIN hit USING (gene_id)
            UNION ALL SELECT alias, false FROM aliases JOIN hit USING (gene_id) ORDER BY 2 DESC, 1""",
        [plain, plain],
    ).fetchall()
    names = {}
    for name, main in found:
        key = re.sub(r"[^a-z0-9]", "", (name or "").lower())
        # Short or purely alphabetic aliases (CELL, MAX) would match unrelated labels.
        if len(key) >= 4 and (main or re.search(r"\d", key) or key == plain.lower()):
            names.setdefault(key, name)
    return list(names.items()) if 0 < len(found) <= 40 else []
