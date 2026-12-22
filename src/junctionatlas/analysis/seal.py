"""Seal a staged copy of a release that adds disease pages and recounted topics.

Everything else must be unchanged from the parent. Sealing checks the new tables, points the
catalog at the new release, and writes the manifest that publishing requires.

Usage: python -m junctionatlas.analysis.seal STAGED PARENT
"""

from datetime import datetime, timezone
import json
from pathlib import Path
import sys

import duckdb

from . import require_staging
from .diseases import CHANGE, MAX_CHANCE
from .ingest import save_json, sha
from .refine import rebind_catalog
from .release import require

TOPICS = ("topics", "topic_members", "topic_junctions")
DISEASES = ("disease_groups", "disease_studies", "disease_junctions", "disease_elsewhere")
REPLACED = {"catalog.duckdb", "manifest.json", "validation.json", "topics.json",
            "diseases.json", *(f"web/{name}.parquet" for name in TOPICS + DISEASES)}
CODE = ("diseases.py", "disease_view.py", "organs.py", "topics.py", "repeats.py", "serving.py", "seal.py")
DATA = ("diseases.tsv", "topics.tsv", "topic_additions.tsv")
JUNCTION = "chrom,lo,hi,strand"


def unchanged(root, parent):
    """Every other file keeps its path and size. Staged copies share the rest with the parent."""
    def files(folder):
        return {
            str(p.relative_to(folder)): p.stat().st_size for p in folder.rglob("*") if p.is_file()
        }

    new, old = files(root), files(parent)
    moved = sorted(p for p in new.keys() | old.keys() if new.get(p) != old.get(p) and p not in REPLACED)
    require(not moved, f"files differ from the parent: {', '.join(moved[:5])}")
    return len(new)


def check_tables(c, root):
    """Count the rows that break a rule of the disease and topic tables. All must be zero."""
    t = {name: f"'{root}/web/{name}.parquet'" for name in TOPICS + DISEASES}
    group = 'disease,"group"'
    rules = dict(
        disease_rows_invalid=f"""select count(*) from {t["disease_junctions"]} where not coalesce(
            abs(mean)>={CHANGE} and chance between 0 and {MAX_CHANCE} and agree+opposite<=covered
            and covered=len(positions) and len(positions)=len(deltas) and gtex between 0 and 1,false)""",
        disease_rows_repeated=f"""select count(*)-count(distinct ({group},{JUNCTION}))
            from {t["disease_junctions"]}""",
        disease_studies_missing=f"""select count(*) from (select {group},unnest(positions) position
            from {t["disease_junctions"]}) j anti join {t["disease_studies"]} s using({group},position)""",
        disease_counts_wrong=f"""select count(*) from {t["disease_groups"]} g left join (select {group},
            count(*) n,count(*) filter(not known) new from {t["disease_junctions"]} group by all) j
            using({group}) where g.junctions<>coalesce(n,0) or g.novel<>coalesce(new,0)""",
        disease_lists_disagree=f"""select count(*) from (select {group},{JUNCTION} from
            {t["disease_junctions"]}) j full join (select {group},{JUNCTION} from
            {t["disease_elsewhere"]} where listed) e using({group},{JUNCTION})
            where j.chrom is null or e.chrom is null""",
        topic_rows_invalid=f"""select count(*) from {t["topic_junctions"]} where not coalesce(
            agree+opposite<=covered and len(positions)=len(deltas),false)""",
        topic_rows_orphaned=f"select count(*) from {t['topic_junctions']} anti join {t['topics']} using(topic)",
    )
    broken = {name: n for name, sql in rules.items() if (n := c.execute(sql).fetchone()[0])}
    require(not broken, f"inconsistent tables: {broken}")
    return dict(zip(
        ("topics", "diseases", "disease_tissue_groups", "disease_studies", "disease_listings"),
        c.execute(f"""select (select count(*) from {t["topics"]}),count(distinct disease),count(*),
            (select count(*) from {t["disease_studies"]} where position is not null),
            (select count(*) from {t["disease_junctions"]}) from {t["disease_groups"]}""").fetchone(),
    ))


def seal(root, parent):
    require_staging(root)
    root, parent = root.resolve(), parent.resolve()
    info = json.loads((parent / "manifest.json").read_text())
    require(info["status"] == "PASS" and root.parent == parent.parent, "invalid parent")
    files = unchanged(root, parent)
    with duckdb.connect() as c:
        added = check_tables(c, root)
    rebind_catalog(root, parent, TOPICS + DISEASES)
    here = Path(__file__)
    inputs = {f"parent:{name}": value for name, value in info["inputs"].items()}
    inputs |= {name: sha(here.with_name(name)) for name in CODE}
    inputs |= {name: sha(here.with_name("data") / name) for name in DATA}
    inputs["parent"] = sha(parent / "manifest.json")
    for name in ("topics", "diseases"):
        inputs[name] = sha(root / f"{name}.json")
    inputs |= {f"web/{name}": sha(root / f"web/{name}.parquet") for name in TOPICS + DISEASES}
    totals = info["totals"] | added
    validation = json.loads((parent / "validation.json").read_text()) | dict(totals=totals)
    save_json(root / "validation.json", validation)
    save_json(root / "manifest.json", dict(
        info, snapshot=root.name, parent=parent.name, inputs=inputs, totals=totals,
        catalog_sha256=sha(root / "catalog.duckdb"),
        created=datetime.now(timezone.utc).isoformat(),
    ))
    print(json.dumps(dict(added, files=files)), flush=True)


if __name__ == "__main__":
    seal(*map(Path, sys.argv[1:3]))
