"""Extend an analysis registry with within-study exploratory SRA comparisons."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import duckdb

from ..samples import _sha256
from .registry import CONTROLS, TABLE_ORDER, _require_empty

MAX_COMPARISONS = 85000
MODES = ("all_sources", "partial", "run_recovery",
         "sample_and_experiment_attributes", "sample_attributes")
TECHNICAL_FIELD = (
    r"(^|_)(donor|subject|patient|sample_id|sample_number|barcode|run|batch|protocol|"
    r"platform|library|replicate|kit|technical|cell_identifier|sequencing|"
    r"rin|pmi|biomass|age_at_diagnosis|year_of_birth)(_|$)"
)
PLACEHOLDER = r"^(|n/?a|none available|missing|unspecified|unknown|not (known|available|applicable))$"

# Reviewed study designs. The live record checks authorize their analysis units.
CURATED = (
    ("ERP007185", "bulk", "disease", "tumour (squamous cell carcinoma)", "dysplasia", "paired",
     "Matched oral lesions from the same patients.", None),
    ("SRP118364", "bulk", "disease", "ulcerative colitis", "crohn's disease", "independent",
     "Five Crohn and six ulcerative colitis donors with epithelial biopsies. "
     "Unadjusted comparison of disease groups. Inflammation and the proportion of sampled biopsy states may contribute.",
     None),
    ("SRP118364", "bulk", "condition", "inflamed", "non-inflamed", "paired",
     "Use donor labels from the submitted clinical biopsy crosswalk. "
     "Pair within patient and report a biopsy inflammation association.", None),
    *(
        ("SRP130901", "bulk", "time_point", f"day {day}", "day 0", "paired",
         "Donor-matched mesenchymal cells during chondrogenesis. Culture state changes over time.", None)
        for day in (1, 3, 7, 14, 21)
    ),
    *(
        ("SRP068057", "bulk", "cell_type", a, b, "paired",
         "Donor-matched sorted dendritic cell populations from apheresis.", None)
        for a, b in (
            ("bdca2+cd2+ pdcs", "cd141+ dcs"),
            ("bdca2+cd2+ pdcs", "cd1c+ dcs"),
            ("bdca2+cd2- pdcs", "cd141+ dcs"),
            ("bdca2+cd2- pdcs", "cd1c+ dcs"),
        )
    ),
    *(
        ("SRP170933", "smartseq", "cell_type", a, b, "paired",
         "Donor-matched sorted fetal bone marrow populations sequenced as 100-cell libraries.", None)
        for a, b in (("mpp", "hsc"), ("lmpp", "mpp"), ("elp", "lmpp"), ("preprob", "elp"))
    ),
    *(
        ("SRP186274", "smartseq", "time_point", f"visit {day}", "visit 0 (baseline)", "paired",
         "Serial MAIT cell specimens from the same PBMC donors. Compare visit-associated usage.", None)
        for day in (5, 11, 13)
    ),
)

FIELD_FAMILIES = (
    ("SRP062885", "preset", "hepatocellular carcinoma (hcc)", "non-tumor liver"),
    ("SRP068976", "grouping_candidate", "tumor", "normal"),
)
HCC_FAMILY = "Hepatocellular carcinoma minus paired non-tumor liver"


def _group_statistics(db):
    db.execute("""
        CREATE TEMP TABLE group_statistics AS
        SELECT m.gid, sha256(to_json(list(m.rid ORDER BY m.rid))) AS membership,
               list_sort(list(DISTINCT r.sample_id) FILTER (r.sample_id IS NOT NULL)) AS samples,
               coalesce(list_sort(list(DISTINCT r.analysis_donor) FILTER (r.analysis_donor IS NOT NULL)),[]) AS donors,
               count(*) FILTER (r.analysis_donor IS NULL) AS missing_donors,
               count(*) FILTER (r.scope_flag) AS flagged
        FROM old_members m JOIN old_runs r USING(rid)
        WHERE r.junction_count>0
        GROUP BY m.gid
    """)
    db.execute("""
        CREATE TEMP TABLE candidate_groups AS
        WITH candidates AS (
            SELECT g.*,s.membership,s.samples,s.donors,s.missing_donors,
                   CASE mode WHEN 'all_sources' THEN 1 WHEN 'partial' THEN 2
                             WHEN 'run_recovery' THEN 3 WHEN 'sample_and_experiment_attributes' THEN 4
                             ELSE 5 END AS provenance,
                   lower(trim(label)) AS normalized,
                   lower(trim(label)) IN (SELECT unnest(?)) AS control,
                   CASE
                     WHEN regexp_matches(field, '(^|_)(dose|concentration)(_|$)') THEN 'dose'
                     WHEN regexp_matches(field, '(^|_)(time|timepoint|day|hour|visit|duration)(_|$)') THEN 'time'
                     WHEN regexp_matches(field, 'disease|diagnos|cancer|tumo[u]?r|phenotype|histology|infection') THEN 'disease'
                     WHEN regexp_matches(field, 'cell|cluster|selection_gate|population') THEN 'cell'
                     WHEN regexp_matches(field, 'tissue|anatom|body_site|brain_region') THEN 'tissue'
                     WHEN regexp_matches(field, 'genotyp|mutation|knock|strain|transfect|construct|perturbation') THEN 'genotype'
                     WHEN regexp_matches(field, 'treatment|stimulus|exposure|stimulation|drug|compound|treatments') THEN 'treatment'
                     ELSE 'other'
                   END AS category
            FROM old_groups g JOIN group_statistics s USING(gid)
            WHERE dataset='srav3h' AND mode IN (SELECT unnest(?))
              AND len(s.samples)>=2 AND flagged=0
              AND NOT regexp_matches(lower(field),?)
              AND NOT regexp_full_match(lower(trim(label)),?)
        )
        SELECT *,
            row_number() OVER (field_groups ORDER BY control DESC, len(samples) DESC, normalized, gid) AS size_rank,
            row_number() OVER (field_groups ORDER BY
               try_cast(regexp_extract(normalized,'[0-9]+(?:\\.[0-9]+)?',0) AS DOUBLE) NULLS LAST,
               normalized,gid) AS ordered_rank,
            count(*) OVER field_groups AS group_count,
            countif(control) OVER field_groups AS controls,
            regexp_replace(normalized,'[0-9]+(?:\\.[0-9]+)?','<n>','g') AS quantity_format
        FROM candidates
        WINDOW field_groups AS (PARTITION BY dataset,study,strategy,field,mode)
    """, [list(CONTROLS), list(MODES), TECHNICAL_FIELD, PLACEHOLDER])


def _choose_pairs(db, limit):
    db.execute("""
        CREATE TEMP TABLE curated (
            study VARCHAR,strategy VARCHAR,field VARCHAR,label_a VARCHAR,label_b VARCHAR,method VARCHAR,
            design VARCHAR,field_family VARCHAR
        )
    """)
    db.executemany("INSERT INTO curated VALUES (?,?,?,?,?,?,?,?)", CURATED)
    db.execute("""
        CREATE TEMP TABLE new_pairs AS
        WITH expanded AS (
            SELECT a.gid AS old_a, b.gid AS old_b, a.dataset,a.study,a.strategy,a.field,
                   a.label AS label_a,b.label AS label_b,a.normalized AS normalized_a,b.normalized AS normalized_b,
                   a.membership AS signature_a,b.membership AS signature_b,
                   a.provenance,a.mode,a.category,a.controls,a.control AS control_a,b.control AS control_b,
                   len(a.samples) AS sample_a,len(b.samples) AS sample_b,
                   len(a.donors) AS donor_a,len(b.donors) AS donor_b,
                   len(list_intersect(a.donors,b.donors)) AS matched,
                   a.missing_donors+b.missing_donors AS missing_donors,
                   p.method AS reviewed_method,p.design,p.field_family,
                   a.size_rank AS rank_a,b.size_rank AS rank_b,
                   a.ordered_rank AS order_a,b.ordered_rank AS order_b,
                   a.quantity_format AS quantity_a,b.quantity_format AS quantity_b
            FROM candidate_groups a
            JOIN candidate_groups b USING(dataset,study,strategy,field,mode)
            LEFT JOIN curated p ON (p.study,p.strategy,p.field)=(a.study,a.strategy,a.field)
              AND (p.label_a,p.label_b) IN ((a.normalized,b.normalized),(b.normalized,a.normalized))
            WHERE a.gid<b.gid AND a.membership<>b.membership AND len(list_intersect(a.samples,b.samples))=0
              AND (
                p.method IS NOT NULL OR a.group_count<=24
                OR (a.controls=1 AND a.control<>b.control AND greatest(a.size_rank,b.size_rank)<=200)
                OR (a.category IN ('time','dose') AND a.quantity_format=b.quantity_format
                    AND contains(a.quantity_format,'<n>') AND abs(a.ordered_rank-b.ordered_rank)=1)
                OR (a.controls<>1 AND
                    ((least(a.size_rank,b.size_rank)<=5 AND greatest(a.size_rank,b.size_rank)<=80)
                     OR greatest(a.size_rank,b.size_rank)<=18))
              )
        ), classified AS (
            SELECT *, CASE
                WHEN reviewed_method='paired' AND missing_donors=0 AND matched>=3 THEN 'paired'
                WHEN reviewed_method='independent' AND missing_donors=0 AND matched=0
                     AND least(donor_a, donor_b)>=3 THEN 'independent'
                ELSE 'descriptive' END AS method,
                CASE WHEN reviewed_method IS NOT NULL THEN EXISTS (
                    SELECT 1 FROM curated p
                    WHERE (p.study,p.strategy,p.field,p.label_a,p.label_b)=
                          (e.study,e.strategy,e.field,e.normalized_b,e.normalized_a)
                ) WHEN control_a<>control_b THEN control_a
                  WHEN category IN ('time','dose') AND quantity_a=quantity_b AND contains(quantity_a,'<n>')
                       THEN order_a<order_b
                  ELSE normalized_a>normalized_b END AS reversed,
                least(signature_a,signature_b) AS sig_lo,greatest(signature_a,signature_b) AS sig_hi
            FROM expanded e
        ), old_keys AS (
            SELECT DISTINCT least(a.membership,b.membership) AS sig_lo,
                  greatest(a.membership,b.membership) AS sig_hi
            FROM old_comparisons c JOIN group_statistics a ON c.ga=a.gid
            JOIN group_statistics b ON c.gb=b.gid
        ), unique_pairs AS (
            SELECT c.*
            FROM classified c ANTI JOIN old_keys USING(sig_lo,sig_hi)
            QUALIFY row_number() OVER (PARTITION BY sig_lo,sig_hi ORDER BY
                method='descriptive', category='other', provenance, field, old_a, old_b)=1
        )
        SELECT if(reversed,old_b,old_a) AS base_a,if(reversed,old_a,old_b) AS base_b,
               dataset,study,strategy,field,
               if(reversed,label_b,label_a) AS label_a,if(reversed,label_a,label_b) AS label_b,
               CASE WHEN mode='all_sources' THEN 'expanded_screened'
                    WHEN mode='partial' THEN 'expanded_partial'
                    WHEN mode='run_recovery' THEN 'expanded_recovery'
                    ELSE 'expanded_archive' END AS source,
               NULL::VARCHAR AS source_id,
               concat('Atlas 1 registry mode ',mode) AS evidence,
               coalesce(design,'Exploratory within-study comparison. Replication and covariates require review.') AS design,
               if(method='descriptive','sample','donor') AS unit,method,
               if(reversed,if(method='descriptive',sample_b,donor_b),if(method='descriptive',sample_a,donor_a))
                 ::INTEGER AS n_a_units,
               if(reversed,if(method='descriptive',sample_a,donor_a),if(method='descriptive',sample_b,donor_b))
                 ::INTEGER AS n_b_units,
               if(method='descriptive',0,matched)::INTEGER AS n_matched,
               0::BIGINT AS shared_runs, 0::BIGINT AS shared_samples,
               missing_donors::INTEGER AS runs_without_donor,
               CASE WHEN reviewed_method IS NOT NULL AND method='descriptive' THEN 'Donor eligibility check failed'
                    WHEN mode IN ('partial','run_recovery') THEN 'Partial or recovered labels. Review biological design.'
                    ELSE NULL END AS eligibility_note,
               if(method='descriptive',4,2)::INTEGER AS priority,
               method<>'descriptive' AS profile,
               field_family,
               CASE WHEN method<>'descriptive' THEN 'reviewed_design'
                    WHEN mode='all_sources' THEN 'screened'
                    WHEN mode='partial' THEN 'partial'
                    WHEN mode='run_recovery' THEN 'recovered' ELSE 'archive' END AS confidence,
               category
        FROM unique_pairs
        ORDER BY method='descriptive', category='other', provenance,
                 coalesce(least(sample_a,sample_b),0) DESC, study,strategy,field,old_a,old_b
        LIMIT ?
    """, [limit])


def _tables(db):
    db.execute("""
        CREATE TEMP TABLE old_units AS
            SELECT DISTINCT unnest([ga,gb]) AS gid,unit FROM old_comparisons
    """)
    _require_empty(db, """
        SELECT gid FROM old_units GROUP BY gid HAVING count(*)>1 LIMIT 1
    """, "The input registry uses incompatible analysis units")
    db.execute("""
        CREATE TEMP TABLE group_unit_map AS
        WITH requested AS (
            SELECT base_a AS gid,unit FROM new_pairs
            UNION SELECT base_b AS gid,unit FROM new_pairs
        ), assigned AS (
            SELECT r.gid,r.unit,
                   coalesce(o.unit,min(r.unit ORDER BY r.unit <> 'sample', r.unit)
                                     OVER (PARTITION BY r.gid)) AS assigned_unit
            FROM requested r LEFT JOIN old_units o USING(gid)
        )
        SELECT gid,unit,gid AS new_gid FROM assigned WHERE unit=assigned_unit
        UNION ALL
        SELECT gid,unit,
               (coalesce((SELECT max(gid) FROM old_groups),-1)
                 + row_number() OVER (ORDER BY gid,unit))::INTEGER AS new_gid
        FROM assigned WHERE unit<>assigned_unit
    """)
    db.execute("""
        CREATE TEMP TABLE groups AS FROM old_groups
        UNION ALL BY NAME
        SELECT x.new_gid AS gid, g.* EXCLUDE (gid,scope), g.scope || '/unit=' || x.unit AS scope
        FROM old_groups g JOIN group_unit_map x USING(gid) WHERE x.new_gid<>g.gid
    """)
    db.execute("""
        CREATE TEMP TABLE members AS FROM old_members
        UNION ALL
        SELECT m.rid,x.new_gid AS gid
        FROM old_members m JOIN group_unit_map x USING(gid) WHERE x.new_gid<>m.gid
    """)
    db.execute("""
        CREATE TEMP TABLE harmonized (
            study VARCHAR,source VARCHAR,label_a VARCHAR,label_b VARCHAR
        )
    """)
    db.executemany("INSERT INTO harmonized VALUES (?,?,?,?)", FIELD_FAMILIES)
    db.execute("""
        CREATE TEMP TABLE comparisons AS
        SELECT c.*, case when h.study IS NOT NULL THEN ? END AS field_family,
               NULL::VARCHAR AS confidence,NULL::VARCHAR AS category
        FROM old_comparisons c
        LEFT JOIN harmonized h ON (c.study,c.source,lower(c.label_a),lower(c.label_b))
                                 =(h.study,h.source,h.label_a,h.label_b)
        UNION ALL BY NAME
        SELECT (coalesce((SELECT max(cid) FROM old_comparisons),-1) +
                  row_number() OVER (ORDER BY n.priority,n.study,n.strategy,n.field,n.base_a,n.base_b))::INTEGER AS cid,
               a.new_gid AS ga,b.new_gid AS gb,n.* EXCLUDE (base_a,base_b)
        FROM new_pairs n JOIN group_unit_map a ON (n.base_a,n.unit)=(a.gid,a.unit)
        JOIN group_unit_map b ON (n.base_b,n.unit)=(b.gid,b.unit)
    """, [HCC_FAMILY])
    _require_empty(db, """
        SELECT gid FROM (SELECT unnest([ga,gb]) AS gid,unit FROM comparisons)
        GROUP BY gid HAVING count(DISTINCT unit)<>1 LIMIT 1
    """, "Expanded comparison group has incompatible analysis units")
    _require_empty(db, """
        SELECT cid FROM comparisons GROUP BY cid HAVING count(*)<>1 LIMIT 1
    """, "Expanded comparison identifiers are not unique")
    _require_empty(db, """
        SELECT c.cid,g FROM (SELECT cid,unnest([ga,gb]) AS g FROM comparisons) c
        ANTI JOIN groups x ON c.g=x.gid LIMIT 1
    """, "Expanded comparison references a missing arm")


def build(source: Path, output: Path, *, limit=MAX_COMPARISONS) -> dict:
    """Append to the Atlas 1 registry and atomically expose the expanded tables."""
    source = Path(source).resolve(strict=True)
    output = Path(output).resolve()
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    original = json.loads((source / "manifest.json").read_text())
    available = max(0, limit - original["row_counts"]["comparisons"])
    with TemporaryDirectory(prefix=".registry-expand-", dir=output.parent) as temporary:
        stage = Path(temporary) / "result"
        stage.mkdir()
        with duckdb.connect(config={"threads": "4", "memory_limit": "5GB",
                                    "temp_directory": temporary}) as db:
            db.execute("SET enable_progress_bar=false")
            for table in TABLE_ORDER:
                db.read_parquet(str(source / f"{table}.parquet")).create_view(f"old_{table}")
            _group_statistics(db)
            _choose_pairs(db, available)
            _tables(db)
            copyfile(source / "runs.parquet", stage / "runs.parquet")
            for table in ("groups", "members", "comparisons"):
                db.execute(f"COPY (FROM {table} ORDER BY {TABLE_ORDER[table]}) TO ? "
                           "(FORMAT PARQUET, COMPRESSION ZSTD)", [str(stage / f"{table}.parquet")])
            manifest = {
                **original,
                "parent_registry_sha256": {p.name: _sha256(p) for p in sorted(source.glob("*.parquet"))},
                "expansion_code_sha256": _sha256(Path(__file__)),
                "max_total_comparisons": limit,
                "row_counts": {
                    t: db.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
                    for t in ("groups", "members", "comparisons")
                } | {"runs": original["row_counts"]["runs"]},
                "groups_by_mode": dict(db.execute("SELECT mode,count(*) FROM groups GROUP BY mode").fetchall()),
                "comparisons_by_source": db.execute("""
                    SELECT source,method,count(*) FROM comparisons GROUP BY ALL ORDER BY 1,2
                """).fetchall(),
                "default_profile_groups": db.execute("SELECT count(*) FROM groups WHERE profile").fetchone()[0],
                "new_comparisons_by_category": dict(db.execute("""
                    SELECT category,count(*) FROM new_pairs GROUP BY category
                """).fetchall()),
                "new_comparisons_by_confidence": dict(db.execute("""
                    SELECT confidence,count(*) FROM new_pairs GROUP BY confidence
                """).fetchall()),
            }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        stage.rename(output)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--limit", type=int, default=MAX_COMPARISONS)
    args = parser.parse_args()
    print(json.dumps(build(args.source, args.output, limit=args.limit), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
