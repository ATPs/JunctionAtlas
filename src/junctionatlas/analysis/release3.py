"""Verify the full Atlas 3 staging area and seal it for release.publish."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import duckdb

from . import require_staging, rare
from .ingest import PARTS, sha, save_json
from .release import require, catalog
from .serving import CONTROL_FILTER, TIERS, HighlightQuery, orders, load, compatible


def validate(root, parent):
    require_staging(root)
    src = root.parent.parent / "catalog.duckdb"
    previous = json.loads((parent / "manifest.json").read_text())
    require(
        previous["status"] == "PASS" and previous["analysis"] == "atlas2",
        "Invalid parent",
    )
    totals = previous["totals"].copy()
    require(sha(src) == previous["inputs"]["catalog"], "Catalog changed")
    libs = json.loads((root / "libraries.json").read_text())
    require(
        libs["observations"] == totals["observations"]
        and libs["digest"] == sha(root / "libraries.parquet"),
        "Library totals changed",
    )
    require(
        sha(root / "comparisons.parquet") == sha(parent / "comparisons.parquet"),
        "Comparison summaries changed",
    )
    for f in ["runs", "groups", "members", "comparisons"]:
        filename = f + ".parquet"
        require(
            sha(root / "registry" / filename) == previous["inputs"][filename],
            f,
        )
    for name in (
        "numeric",
        "registry",
        "events",
        "advanced",
        "replication",
        "web/comparison",
        "web/profiles",
        "web/effects",
        "web/context",
        "web/replication",
        "web/functional",
    ):
        for original in (parent / name).rglob("*.parquet"):
            require(
                (root / original.relative_to(parent)).stat().st_size
                == original.stat().st_size,
                str(original),
            )
    model = json.loads((root / "rare.json").read_text())
    require(model["model"] == rare.MODEL, "Unexpected ranking version")
    paths = [
        "abundance",
        "abundance_changes",
        "abundance_breadth",
        "families",
        "protein",
        "region",
    ]
    for name in paths:
        require(
            {f.stem for f in (root / "web" / name).glob("*.parquet")} == set(PARTS),
            name,
        )
    with duckdb.connect(str(src), read_only=True) as c:
        require(
            compatible(c, dict(c.execute("from catalog_info").fetchall()), previous),
            "Snapshot changed",
        )
    catalog(root)
    with duckdb.connect(
        str(root / "catalog.duckdb"), config={"threads": 12, "memory_limit": "32GB"}
    ) as c:
        c.execute("set enable_progress_bar=false")

        def check(sql, reason):
            require(
                not c.execute(f"select 1 from ({sql}) t limit 1").fetchall(), reason
            )

        for name in ("libraries", "families"):
            c.execute(f"create table {name} as from '{root}/{name}.parquet'")
        for name in paths:
            if name == "region":
                continue
            table = "family_effects" if name == "families" else name
            c.execute(f"""create view {table} as select * exclude(filename),
                regexp_extract(filename,'/([^/]+)[.]parquet$',1) as part
                from read_parquet('{root}/web/{name}/*.parquet',filename=true)""")
            totals[table] = c.execute(f"select count(*) from {table}").fetchone()[0]
        c.execute(f"create table assays as from '{root}/assays.parquet'")
        for source, target in (
            ("groups", "group_history"),
            ("comparisons", "comparison_history"),
        ):
            audit = root / "registry" / "audit" / f"{source}.parquet"
            if audit.is_file():
                c.execute(f"create table {target} as from '{audit}'")
        c.execute(f"create view discovery as from '{root}/web/discover.parquet'")
        c.execute(f"""create view ranked as select * exclude(filename),
             regexp_extract(filename,'/([^/]+)[.]parquet$',1) as part
             from read_parquet('{root}/web/region/*.parquet',filename=true)""")
        check(
            "from abundance where detected>eligible or eligible=0 or reads<4 or mean_jpm not between 0 and 1000000 or median_jpm not between 0 and 1000000",
            "profile range",
        )
        check(
            "from abundance_changes where least(n_a,n_b)<2 or least(jpm_a,jpm_b)<0 or greatest(jpm_a,jpm_b)>1000000",
            "change range",
        )
        check(
            "from abundance_breadth where strong_runs>eligible_runs or strong_studies>strong_runs or peak_jpm>1000000",
            "breadth range",
        )
        check(
            """from family_effects where (delta is null)<>(least(n_a,n_b)<2)
            or abs(delta-(usage_a-usage_b))>1e-10 or abs(delta)>1 or reads_a>depth_a or reads_b>depth_b
            or zero_a>n_a or zero_b>n_b or depth_a<10*n_a or depth_b<10*n_b
            or (unit='paired donor' and n_a<>n_b)""",
            "family range",
        )
        check(
            """select part,jid,site,family from family_effects join
            (select *,count(*) over(partition by family) n from families) using(cid)
            group by all having count(*)<>max(n) or count(distinct cid)<>max(n)""",
            "Incomplete study set",
        )
        check(
            "from protein where prediction_count<len(predictions) or len(predictions)>4",
            "prediction previews",
        )
        check("from functional where chrom='chrM'", "Splicing annotation on chrM")
        check("from assays anti join groups using(gid)", "Unknown assay group")
        check(
            "select gid from assays group by gid having count(*)<>1",
            "Duplicate assay group",
        )
        check(
            "from abundance where specificity not between 0 and 1 or other_detected>other_eligible or (specificity>0)<>(other_eligible>0)",
            "Invalid detection contrast",
        )
        check(
            "from comparisons where ga=gb or contains(label_a||label_b,repeat(chr(39),2))",
            "Uncorrected comparisons",
        )
        check(
            """from highlights where chrom='chrM' and (tier is distinct from 'Split read' or known is not null
            or badges is distinct from 'Mitochondrial' or rank_score<>0 or rare_score<>0 or repeat_score<>0
            or delta is not null or cid is not null or adjusted is not null or site is not null)""",
            "Splicing claim on chrM",
        )
        for table in [
            "splice_sites",
            "group_statistics",
            "differential",
            "family_effects",
            "abundance",
            "abundance_changes",
            "abundance_breadth",
        ]:
            check(
                f"""select 1 from {table} a
                where a.part='other' and a.jid in (select jid from junctions where part='other' and chrom='chrM')""",
                f"chrM in {table}",
            )
        result = c.execute("""select count(*) indexed_rows,countif(known) known_rows,
            countif(chrom='chrM') mitochondrial_split_reads,
            countif(not known) splicing_novel,
            countif(tier='Trace') trace,countif(contains(badges,'Recurrent')) recurrent,
            countif(rare_assay is not null) specialized_peaks,
            countif(rare_score>0) rare_ranked,countif(repeat_score>0) repeat_ranked,
            countif(repeat_score>0 and not known) repeat_novel,
            countif(repeat_score>0 and starts_with(finding,'Matched')) repeat_matched,
            countif(repeat_score>0 and starts_with(finding,'Matched') and not known) repeat_matched_novel,
            countif(rare_score not between 0 and 100 or repeat_score not between 0 and 100 or
            rare_score is null or repeat_score is null or finding is null) invalid
            from highlights""")
        stats = dict(zip([col[0] for col in result.description], result.fetchone()))
        require(
            stats["indexed_rows"] == totals["indexed"]
            and stats["known_rows"] == totals["indexed_known"]
            and not stats["invalid"],
            stats,
        )
        require(
            stats["splicing_novel"] + stats["mitochondrial_split_reads"]
            == totals["indexed_novel"],
            "Incomplete classification",
        )
        totals.update(stats)
        totals["indexed_novel"] = totals["novel"] = stats["splicing_novel"]
        totals["comparisons"] = c.execute(
            "select count(*) from comparisons"
        ).fetchone()[0]
        for key, sql in {
            "predicted": "select countif(prediction_count>0) from protein",
            "contrasts_reestimated": "select count(*) from families",
            "families": "select count(distinct family) from families",
            "covered_study_effects": "select count(delta) from family_effects",
            "families_missing": "select countif(delta is null) from family_effects",
            "strong_records_junctions": "select countif(strong_runs>0) from abundance_breadth",
            "discovery": "select count(*) from discovery",
        }.items():
            totals[key] = c.execute(sql).fetchone()[0]
        # Every genome-wide order must return the exact top 250 of the full
        # index (identity, ties and zero-score tails), without spike-in controls.
        for order, sort in orders(()).items():
            for novel in (True, False):
                for tier in ("", *TIERS):
                    q = HighlightQuery(
                        view="discover",
                        order=order,
                        kind="novel" if novel else "known",
                        tier=tier,
                        limit=250,
                    )
                    hits = load(
                        c, root, q, {"analysis": "atlas3", "rare_model": rare.MODEL}
                    )["rows"]
                    expected = c.execute(
                        f"""select chrom,lo,hi,strand from highlights
                        where known=? and (?='' or tier=?) and not {CONTROL_FILTER}
                        order by {sort} limit 250""",
                        [not novel, tier, tier],
                    ).fetchall()
                    require(
                        [(r["chrom"], r["lo"], r["hi"], r["strand"]) for r in hits]
                        == [tuple(x) for x in expected],
                        (order, novel, tier),
                    )
        require(
            not c.execute(
                f"select count(*) from discovery where {CONTROL_FILTER}"
            ).fetchone()[0],
            "control sequences in discovery",
        )
        c.execute("checkpoint")
    print(totals, flush=True)
    sources = [
        "abundance.cpp",
        "abundance.py",
        "libraries.py",
        "library_totals.cpp",
        "protein.py",
        "families.py",
        "concordance.py",
        "ranking3.py",
        "rare.py",
        "assays.py",
        "normalize.py",
        "refresh.py",
        "release3.py",
        "serving.py",
    ]
    inputs = {k: sha(Path(__file__).with_name(k)) for k in sources}
    inputs.update(
        parent=sha(parent / "manifest.json"),
        assays=sha(root / "assays.parquet"),
        rare=sha(root / "rare.json"),
        registry=sha(root / "registry/manifest.json"),
        families=sha(root / "families.parquet"),
        libraries=libs["digest"],
    )
    info = dict(
        previous,
        analysis="atlas3",
        snapshot=root.name,
        rare_model=rare.MODEL,
        parent=parent.name,
        inputs=inputs,
        catalog_sha256=sha(root / "catalog.duckdb"),
        created=datetime.now(timezone.utc).isoformat(),
        totals=totals,
    )
    save_json(
        root / "validation.json", dict(totals=totals, library=libs, partitions=PARTS)
    )
    save_json(root / "manifest.json", info)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("parent", type=Path)
    validate(**vars(p.parse_args()))
