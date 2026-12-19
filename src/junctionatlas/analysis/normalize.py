"""Correct doubled SQL-escaped apostrophes in an expanded comparison registry."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import duckdb

from ..samples import _sha256
from .expand import _choose_pairs, _group_statistics
from .registry import TABLE_ORDER, _require_empty


def _normalize_groups(db):
    # Preserve the source mode and exact scope, including analysis-unit and
    # preset scope identifiers. They encode different evidence populations.
    # list_distinct does not preserve order. For multi-label source values,
    # collapse only a list of identical labels exposed by the correction.
    db.execute("""
        CREATE MACRO normalized(label) AS (
            CASE WHEN contains(label, repeat(chr(39),2)) AND
                      len(list_distinct(string_split(
                          replace(label, repeat(chr(39),2), chr(39)), ' | ')))=1
                 THEN split_part(replace(label, repeat(chr(39),2), chr(39)), ' | ', 1)
                 ELSE replace(label, repeat(chr(39),2), chr(39)) END
        )
    """)
    db.execute("""
        CREATE TEMP TABLE group_map AS
        WITH labels AS (
            SELECT *,normalized(label) AS fixed FROM prior_groups
        )
        SELECT gid AS old_gid,
               first_value(gid) OVER (
                   PARTITION BY dataset,study,strategy,field,mode,scope,fixed
                   ORDER BY label<>fixed,gid
               ) AS new_gid,
               label AS old_label,fixed AS new_label
        FROM labels
    """)
    db.execute("""
        CREATE TEMP TABLE merged AS
        SELECT new_gid, count(*) AS old_groups FROM group_map
        GROUP BY new_gid HAVING count(*)>1
    """)
    db.execute("""
        CREATE TEMP TABLE group_audit AS
        SELECT old_gid,new_gid,old_label,new_label,p.dataset,p.study,p.strategy,p.field,p.mode,p.scope,
               p.source,p.n_runs AS old_n_runs,
               CASE WHEN old_gid<>new_gid THEN 'merged'
                    WHEN m.new_gid IS NOT NULL THEN 'membership'
                    ELSE 'label' END AS action
        FROM group_map x JOIN prior_groups p ON p.gid=x.old_gid
        LEFT JOIN merged m USING(new_gid)
        WHERE old_label<>new_label OR m.new_gid IS NOT NULL
    """)
    _require_empty(db, """
        SELECT x.new_gid FROM (SELECT unnest([ga,gb]) AS gid,unit FROM prior_comparisons) c
        JOIN group_map x ON x.old_gid=c.gid
        GROUP BY x.new_gid HAVING count(DISTINCT c.unit)>1 LIMIT 1
    """, "Correction would combine incompatible analysis units")
    db.execute("""
        CREATE TEMP TABLE members AS
        SELECT DISTINCT m.rid,x.new_gid AS gid
        FROM prior_members m JOIN group_map x ON m.gid=x.old_gid
    """)
    db.execute("""
        CREATE TEMP TABLE groups AS
        WITH provenance AS (
            SELECT x.new_gid,string_agg(DISTINCT g.source,' | ' ORDER BY g.source) AS source,
                   bool_or(g.profile) AS profile
            FROM group_map x JOIN prior_groups g ON g.gid=x.old_gid GROUP BY x.new_gid
        )
        SELECT g.* REPLACE (x.new_label AS label,p.source AS source,p.profile AS profile)
        FROM prior_groups g JOIN group_map x ON g.gid=x.old_gid
        JOIN provenance p USING(new_gid)
        WHERE x.new_gid=x.old_gid
    """)
    db.execute("""
        CREATE TEMP TABLE stats AS
        SELECT gid,
               count(*)::INTEGER AS n_runs,
               count(DISTINCT sample_id)::INTEGER AS n_samples,
               count(DISTINCT analysis_donor)::INTEGER AS n_donors,
               count(DISTINCT cell_line)::INTEGER AS n_cell_lines,
               count(*) FILTER(analysis_donor IS NULL)::INTEGER AS n_without_donor,
               count(*) FILTER(scope_flag)::INTEGER AS flagged,
               list_sort(list(DISTINCT sample_id) FILTER(sample_id IS NOT NULL)) AS samples,
               coalesce(list_sort(list(DISTINCT analysis_donor)
                        FILTER(analysis_donor IS NOT NULL)),[]) AS donors,
               coalesce(list_sort(list(DISTINCT cell_line)
                        FILTER(cell_line IS NOT NULL)),[]) AS lines,
               list(rid ORDER BY rid) AS ids,
               sha256(to_json(list(rid ORDER BY rid))) AS signature
        FROM members JOIN prior_runs USING(rid) GROUP BY gid
    """)
    db.execute("""
        UPDATE groups g SET n_runs=s.n_runs,n_samples=s.n_samples,
                            n_donors=s.n_donors,n_cell_lines=s.n_cell_lines
        FROM stats s JOIN merged m ON s.gid=m.new_gid WHERE g.gid=s.gid
    """)


def _normalize_comparisons(db):
    db.execute("""
        CREATE TEMP TABLE remapped AS
        SELECT c.* REPLACE (
            a.new_gid AS ga,b.new_gid AS gb,
            normalized(c.label_a) AS label_a,normalized(c.label_b) AS label_b
        ), c.ga AS old_ga,c.gb AS old_gb,
        (a.old_label<>a.new_label OR b.old_label<>b.new_label
            OR c.label_a<>normalized(c.label_a) OR c.label_b<>normalized(c.label_b)) AS relabeled,
        (ma.new_gid IS NOT NULL OR mb.new_gid IS NOT NULL) AS regrouped
        FROM prior_comparisons c JOIN group_map a ON c.ga=a.old_gid
        JOIN group_map b ON c.gb=b.old_gid
        LEFT JOIN merged ma ON ma.new_gid=a.new_gid
        LEFT JOIN merged mb ON mb.new_gid=b.new_gid
    """)
    db.execute("""
        UPDATE remapped c SET
            n_a_units=CASE unit WHEN 'sample' THEN a.n_samples WHEN 'donor' THEN a.n_donors
                                WHEN 'cell_line' THEN a.n_cell_lines ELSE a.n_runs END,
            n_b_units=CASE unit WHEN 'sample' THEN b.n_samples WHEN 'donor' THEN b.n_donors
                                WHEN 'cell_line' THEN b.n_cell_lines ELSE b.n_runs END,
            n_matched=CASE
                WHEN c.method='descriptive' AND starts_with(c.source,'expanded_') THEN 0
                WHEN unit='sample' THEN len(list_intersect(a.samples,b.samples))
                WHEN unit='donor' THEN len(list_intersect(a.donors,b.donors))
                WHEN unit='cell_line' THEN len(list_intersect(a.lines,b.lines))
                ELSE len(list_intersect(a.ids,b.ids)) END,
            shared_runs=len(list_intersect(a.ids,b.ids)),
            shared_samples=len(list_intersect(a.samples,b.samples)),
            runs_without_donor=a.n_without_donor+b.n_without_donor
        FROM stats a,stats b WHERE c.ga=a.gid AND c.gb=b.gid AND c.regrouped
    """)
    _require_empty(db, """
        SELECT c.cid FROM remapped c JOIN stats a ON c.ga=a.gid JOIN stats b ON c.gb=b.gid
        WHERE c.regrouped AND c.method<>'descriptive' AND (
            c.ga=c.gb OR c.shared_runs>0 OR c.shared_samples>0 OR a.flagged+b.flagged>0
            OR (c.unit='donor' AND c.dataset='srav3h' AND c.runs_without_donor>0)
            OR (c.method='paired' AND c.n_matched<3)
            OR (c.method='independent' AND (c.n_matched>0 OR least(c.n_a_units,c.n_b_units)<3))
        ) LIMIT 1
    """, "Corrected formal comparison requires renewed design review")
    # Identify exact run-set duplicates in either orientation. Preserve prior
    # independent comparisons unless the normalization introduces a duplicate.
    db.execute("""
        CREATE TEMP TABLE keys AS
        SELECT c.*,a.signature AS sig_a,b.signature AS sig_b,
               least(a.signature,b.signature) AS sig_lo,
               greatest(a.signature,b.signature) AS sig_hi
        FROM remapped c JOIN stats a ON c.ga=a.gid JOIN stats b ON c.gb=b.gid
    """)
    db.execute("""
        CREATE TEMP TABLE aliases AS
        WITH ranked AS (
            SELECT *,
                first_value(cid) OVER key_order AS keeper
            FROM keys
            WHERE sig_a<>sig_b AND ga<>gb
            WINDOW key_order AS (
                PARTITION BY sig_lo,sig_hi,unit,method
                ORDER BY regrouped,priority,(ga<>old_ga OR gb<>old_gb),cid
            )
        )
        SELECT cid,CASE WHEN regrouped THEN keeper ELSE cid END AS kept_cid
        FROM ranked
        UNION ALL
        SELECT cid,NULL::INTEGER FROM keys
        WHERE (ga=gb OR sig_a=sig_b) AND regrouped
        UNION ALL
        SELECT cid,cid FROM keys WHERE (ga=gb OR sig_a=sig_b) AND NOT regrouped
    """)
    _require_empty(db, """
        SELECT c.cid FROM remapped c JOIN aliases a USING(cid)
        WHERE a.kept_cid IS DISTINCT FROM a.cid AND
            (c.method<>'descriptive' OR c.source='preset' OR c.source='reviewed_sra')
        LIMIT 1
    """, "Correction would retire an explicitly reviewed comparison")
    db.execute("""
        CREATE TEMP TABLE comparisons AS
        SELECT c.* EXCLUDE(old_ga,old_gb,relabeled,regrouped)
        FROM remapped c JOIN aliases a USING(cid) WHERE a.kept_cid=c.cid
    """)
    db.execute("""
        CREATE TEMP TABLE comparison_audit AS
        SELECT k.cid AS old_cid,a.kept_cid AS new_cid,
               CASE WHEN a.kept_cid IS NOT NULL THEN k.sig_a<>t.sig_a END AS reverse,
               CASE WHEN a.kept_cid IS NULL THEN 'self'
                    WHEN a.kept_cid<>k.cid THEN 'duplicate'
                    WHEN k.regrouped THEN 'membership' ELSE 'label' END AS action,
               k.old_ga,k.old_gb,t.ga AS new_ga,t.gb AS new_gb,
               p.label_a AS old_label_a,p.label_b AS old_label_b,p.source AS old_source,
               p.source_id AS old_source_id,p.evidence AS old_evidence,p.design AS old_design
        FROM keys k JOIN aliases a USING(cid)
        JOIN prior_comparisons p USING(cid)
        LEFT JOIN keys t ON a.kept_cid=t.cid
        WHERE k.relabeled OR k.regrouped
    """)


def _add_missing_pairs(db):
    # Regenerate the exploratory candidates within merged scopes. Reuse the
    # expansion's eligibility, orientation, and cross-mode membership rules.
    db.execute("""
        CREATE TEMP VIEW old_runs AS FROM prior_runs;
        CREATE TEMP TABLE affected_studies AS
            SELECT DISTINCT dataset,study,strategy FROM groups g JOIN merged m ON g.gid=m.new_gid;
        CREATE TEMP TABLE old_groups AS
            SELECT g.* FROM groups g SEMI JOIN affected_studies USING(dataset,study,strategy);
        CREATE TEMP TABLE old_members AS
            SELECT m.* FROM members m SEMI JOIN old_groups g USING(gid);
        CREATE TEMP TABLE old_comparisons AS
            SELECT c.* FROM comparisons c SEMI JOIN affected_studies USING(dataset,study,strategy)
    """)
    _group_statistics(db)
    print("collected new pair statistics", flush=True)
    db.execute("""
        DELETE FROM candidate_groups g WHERE NOT EXISTS (
            SELECT 1 FROM groups x JOIN merged m ON x.gid=m.new_gid
            WHERE (x.dataset,x.study,x.strategy,x.field,x.mode,x.scope)=
                  (g.dataset,g.study,g.strategy,g.field,g.mode,g.scope)
        )
    """)
    print("selected eligible scopes", flush=True)
    _choose_pairs(db, 85000)
    print("selected new pairs", flush=True)
    db.execute("""
        CREATE TEMP TABLE selected_pairs AS
        SELECT n.* FROM new_pairs n JOIN groups a ON a.gid=n.base_a
        JOIN groups b ON b.gid=n.base_b
        WHERE a.scope=b.scope AND
            (n.base_a IN (SELECT new_gid FROM merged) OR
             n.base_b IN (SELECT new_gid FROM merged))
    """)
    _require_empty(db, """
        SELECT n.study,n.field,n.base_a,n.base_b FROM selected_pairs n
        JOIN (SELECT unnest([ga,gb]) AS gid,unit FROM comparisons) c
        ON n.base_a=c.gid OR n.base_b=c.gid WHERE c.unit<>n.unit LIMIT 1
    """, "New comparison requires a separate analysis-unit group")
    _require_empty(db, """
        SELECT gid FROM (SELECT unnest([base_a,base_b]) AS gid,unit FROM selected_pairs)
        GROUP BY gid HAVING count(DISTINCT unit)>1 LIMIT 1
    """, "New comparisons request inconsistent analysis units")
    db.execute("""
        CREATE TEMP TABLE additions AS
        SELECT (coalesce((SELECT max(cid) FROM prior_comparisons),-1)
                   + row_number() OVER (ORDER BY study,strategy,field,base_a,base_b))::INTEGER AS cid,
               base_a AS ga,base_b AS gb,n.* EXCLUDE(base_a,base_b)
        FROM selected_pairs n
    """)
    db.execute("""
        INSERT INTO comparisons BY NAME SELECT * FROM additions;
        INSERT INTO comparison_audit
        SELECT NULL,cid,NULL,'new',NULL,NULL,ga,gb,NULL,NULL,NULL,NULL,NULL,NULL
        FROM additions
    """)


def build(source: Path, output: Path) -> dict:
    """Write corrected registry and old-ID audit to a fresh directory."""
    source = Path(source).resolve(strict=True)
    output = Path(output).resolve()
    if output.exists() or output.is_relative_to(source):
        raise FileExistsError(output)
    original = json.loads((source / "manifest.json").read_text())
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".registry-normalize-", dir=output.parent) as temporary:
        stage = Path(temporary) / "result"
        stage.mkdir()
        (stage / "audit").mkdir()
        with duckdb.connect(config={"threads": "4", "memory_limit": "6GB",
                                    "temp_directory": temporary}) as db:
            for table in TABLE_ORDER:
                db.read_parquet(str(source / f"{table}.parquet")).create_view(f"prior_{table}")
            db.execute("SET enable_progress_bar=false")
            _normalize_groups(db)
            print("correcting comparisons", flush=True)
            _normalize_comparisons(db)
            print("generating newly eligible pairs", flush=True)
            _add_missing_pairs(db)
            print("writing registry", flush=True)
            copyfile(source / "runs.parquet", stage / "runs.parquet")
            for table in ("groups", "members", "comparisons"):
                db.execute(f"COPY (FROM {table} ORDER BY {TABLE_ORDER[table]}) TO ? "
                           "(FORMAT PARQUET, COMPRESSION ZSTD)", [str(stage / f"{table}.parquet")])
            db.execute("COPY (FROM group_audit ORDER BY old_gid) TO ? "
                       "(FORMAT PARQUET, COMPRESSION ZSTD)", [str(stage / "audit/groups.parquet")])
            db.execute("COPY (FROM comparison_audit ORDER BY old_cid NULLS LAST,new_cid) TO ? "
                       "(FORMAT PARQUET, COMPRESSION ZSTD)", [str(stage / "audit/comparisons.parquet")])
            manifest = {
                **original,
                "normalization_code_sha256": _sha256(Path(__file__)),
                "normalization_parent_sha256": {p.name: _sha256(p) for p in sorted(source.glob("*.parquet"))},
                "normalization_audit_sha256": {p.name: _sha256(p) for p in sorted((stage / "audit").glob("*.parquet"))},
                "groups_corrected": dict(db.execute("SELECT action,count(*) FROM group_audit GROUP BY action").fetchall()),
                "comparisons_corrected": dict(db.execute("SELECT action,count(*) FROM comparison_audit GROUP BY action").fetchall()),
                "row_counts": {"runs": original["row_counts"]["runs"]} | {
                    t: db.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
                    for t in ("groups","members","comparisons")
                },
                "groups_by_mode": dict(db.execute("SELECT mode,count(*) FROM groups GROUP BY mode").fetchall()),
                "comparisons_by_source": db.execute("""
                    SELECT source,method,count(*) FROM comparisons GROUP BY ALL ORDER BY 1,2
                """).fetchall(),
                "default_profile_groups": db.execute("SELECT count(*) FROM groups WHERE profile").fetchone()[0],
            }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        stage.rename(output)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(build(args.source,args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
