"""Query the cohort catalog, with optional release-specific descriptive metadata."""

from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
import json
import os

from . import samples
from .locus import rows
from .query import QueryError
from .source import cohort_scope, dataset_for


def _path(config):
    return Path(config["catalog"]).with_suffix(".discovery.json")


def _attributes(value):
    for item in value.split("|"):
        key, sep, label = item.partition(";;")
        if sep and label.strip().lower() not in ("", "na", "n/a", "unknown", "none"):
            yield key.lower().replace("_", " "), label.strip()


def build_index(config):
    """Read each source TSV once, then publish descriptions separately from the immutable catalog."""
    import duckdb

    output = _path(config)
    index = {}
    with duckdb.connect(config["catalog"], read_only=True, config={"threads": 2}) as db:
        index["release"] = db.execute(
            "select value from catalog_info where key='release'"
        ).fetchone()[0]
        hashes = dict(
            db.execute("select dataset,samples_sha256 from sources").fetchall()
        )
    if index["release"] != str(config["release"]):
        raise ValueError("Catalog release does not match the configuration.")
    index["sources"] = hashes
    studies = index["study"] = {}
    cells = index["cell_line"] = {}
    tissues = index["tissue"] = {}
    labels = defaultdict(Counter)
    sra = "srav1m" if config.get("species") == "mouse" else "srav3h"
    for dataset in (sra,) if sra == "srav1m" else (sra, "ccle", "gtexv2"):
        digest = sha256()
        with (Path(config["raw"]) / dataset / "samples.tsv").open("rb") as stream:
            head = stream.readline()
            digest.update(head)
            fields = head.decode("utf-8-sig").rstrip("\r\n").split("\t")
            keys = {
                sra: [
                    "study",
                    "study_abstract",
                    "study_description",
                    "sample_attributes",
                ],
                "ccle": ["sample_name", "sample_attributes"],
                "gtexv2": ["SMTSD", "SMTS"],
            }[dataset]
            columns = [fields.index(k) for k in keys]
            for line in stream:
                digest.update(line)
                fields = line.rstrip(b"\r\n").split(b"\t", max(columns) + 1)
                key, *data = (fields[i].decode("utf-8").strip() for i in columns)
                if not key:
                    continue
                if dataset == "gtexv2":
                    tissues[key] = data[0]
                elif dataset == "ccle":
                    cells[key] = " · ".join(
                        dict.fromkeys(
                            v
                            for k, v in _attributes(data[0])
                            if k in ("cell line", "tissue", "disease")
                        )
                    )
                else:
                    if not studies.get(key):
                        studies[key] = " ".join(
                            dict.fromkeys(s for s in data[:2] if s and s != "NA")
                        )[:6000]
                    for k, v in _attributes(data[2]):
                        if (
                            k
                            in {
                                "tissue",
                                "source name",
                                "cell line",
                                "cell type",
                                "disease",
                                "treatment",
                            }
                            and len(v) <= 65
                        ):
                            labels[key][v] += 1
        if digest.hexdigest() != hashes[dataset]:
            raise ValueError(f"{dataset} metadata differs from the catalog release.")
    index["examples"] = {
        k: [v for v, _ in counts.most_common(10)] for k, counts in labels.items()
    }
    with NamedTemporaryFile(mode="w", dir=output.parent, delete=False) as tmp:
        try:
            json.dump(index, tmp, ensure_ascii=False)
            tmp.flush()
            os.fsync(tmp.fileno())
            os.replace(tmp.name, output)
        finally:
            Path(tmp.name).unlink(missing_ok=True)
    return output


@lru_cache(maxsize=2)
def _read_index(path, mtime):
    with path.open() as stream:
        return json.load(stream)


def catalog_options(db, config, query, field):
    if not field:
        raise QueryError("Choose a filter available for this cohort.")
    dataset = dataset_for(config, query)
    with samples.attached(db, config, enabled=query.cohort == "ccle") as sample_db:
        relation, where, params, _ = cohort_scope(db, query, dataset, sample_db, field)
        entries = rows(
            db,
            f"""
            SELECT s.label,s.n,t.title FROM (
              SELECT {field} AS label, count(*) AS n
              FROM {relation} WHERE {where} AND junction_count>0 AND {field} IS NOT NULL GROUP BY 1
            ) s LEFT JOIN studies t ON ? AND t.dataset=? AND t.study=s.label
            ORDER BY s.n DESC, s.label
            """,
            [*params, field == "study", dataset],
        )
    if field == "cancer_type":
        return entries
    if field == "study" and query.cohort in ("bulk", "smartseq"):
        # A study can span strategies. Make the other strategy discoverable
        # while retaining a separate denominator for each.
        counts = dict(
            db.execute(
                """
            SELECT study,count(*) FROM samples WHERE dataset=?
            AND strategy=? AND junction_count>0 AND study IS NOT NULL GROUP BY study
        """,
                [dataset, "bulk" if query.cohort == "smartseq" else "smartseq"],
            ).fetchall()
        )
        for entry in entries:
            entry["other"] = counts.pop(entry["label"], 0)
        if counts:
            entries.extend(
                {"label": study, "n": 0, "other": counts[study], "title": title}
                for study, title in db.execute(
                    """
                   SELECT study,title FROM studies WHERE dataset=?
                   AND study IN (SELECT unnest(?)) ORDER BY study
                """,
                    [dataset, list(counts)],
                ).fetchall()
            )
    path = _path(config)
    if path.is_file():
        idx = _read_index(path, path.stat().st_mtime_ns)
        if idx["release"] == str(config["release"]) and idx["sources"] == dict(
            db.execute("SELECT dataset,samples_sha256 FROM sources").fetchall()
        ):
            for entry in entries:
                entry["description"] = idx[field].get(entry["label"], "")
                if field == "study":
                    entry["examples"] = idx["examples"].get(entry["label"], [])
    return entries


def search_options(entries, text, projects, page=1, size=12):
    """Match all words within a study. Enriched terms are available only to authorized callers."""
    if len(text) > 160 or not 1 <= page <= 100000:
        raise QueryError("Check the search length and page number.")
    words = text.casefold().split()
    matches = []
    for entry in entries:
        label = entry["label"]
        links = projects.get(label, [])
        primary = " ".join((label, entry.get("title") or "")).casefold()
        extra = " ".join(
            str(p.get(k) or "")
            for p in links
            for k in ("title", "description", "accession", "geo")
        )
        description = entry.get("description") or ""
        haystack = " ".join(
            (primary, description, extra, *entry.get("examples", []))
        ).casefold()
        if all(word in haystack for word in words):
            score = sum(1 for word in words if word in primary)
            if label.casefold() == text.casefold() or any(
                text.casefold()
                in (str(p.get("accession")).casefold(), str(p.get("geo")).casefold())
                for p in links
                if text
            ):
                score += 100
            matches.append((score, entry, links))
    matches.sort(key=lambda match: (-match[0], -match[1]["n"], match[1]["label"]))
    result = []
    for _, entry, links in matches[(page - 1) * size : page * size]:
        descriptions = [entry.get("description") or ""]
        descriptions.extend(p["description"] for p in links if p.get("description"))
        excerpt = max(
            descriptions, key=lambda s: (sum(w in s.casefold() for w in words), bool(s))
        )
        if words and excerpt:
            start = max(
                0,
                next(
                    (
                        excerpt.casefold().find(w)
                        for w in words
                        if w in excerpt.casefold()
                    ),
                    0,
                )
                - 65,
            )
        else:
            start = 0
        result.append(
            {
                **entry,
                "description": ("…" if start else "")
                + excerpt[start : start + 560]
                + ("…" if len(excerpt) > start + 560 else ""),
                "projects": [
                    {k: p.get(k) for k in ("accession", "url", "title", "geo")}
                    for p in links
                ],
            }
        )
    return {"items": result, "total": len(matches), "page": page, "size": size}
