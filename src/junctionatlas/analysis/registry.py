"""Build a read-only comparison registry for a human JunctionAtlas release."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from ..query import configuration
from ..samples import _identity, _sha256

SCHEMA_VERSION = 1
MIN_UNITS = 3
TABLE_ORDER = {"runs": "rid", "groups": "gid", "members": "gid, rid", "comparisons": "cid"}
TISSUE_SAMPLE_TYPES = {"01": "Primary Tumor", "11": "Solid Tissue Normal"}

# Controls use exact normalized labels. These contrasts are proposed for exploration.
CONTROL_FIELDS = (
    "disease", "condition", "treatment", "genotype", "genetic_perturbation",
    "stimulus", "infection", "exposure",
)
CONTROLS = (
    "control", "healthy", "healthy control", "normal", "untreated", "vehicle",
    "vehicle control", "wild type", "wild-type", "wt", "mock", "mock treated",
    "mock-treated", "dmso", "untreated control", "non-targeting sirna",
)

# Each item specifies an explicit label comparison and a reviewed unit of analysis.
# Study-local run labels and their source rows remain in the grouping sidecar.
REVIEWED_SRA = (
    (
        "ERP007185", "bulk", "disease", "Dysplasia", "Normal Mucosa",
        "paired", None, None,
        "Oral dysplasia and normal mucosa from the same patients.",
    ),
    (
        "ERP007185", "bulk", "disease", "Tumour (squamous cell carcinoma)", "Normal Mucosa",
        "paired", None, None,
        "Oral squamous cell carcinoma and normal mucosa from the same patients.",
    ),
    (
        "SRP142614", "bulk", "genotype", "CD33 KO", "wt",
        "paired", None, None,
        "Donor-matched CD33 knockout and wild-type differentiated human CD34+ cells.",
    ),
    (
        "SRP065566", "bulk", "treatment", "IDR-1018", "untreated",
        "paired", None, None,
        "Macrophages from the same donors in peptide and untreated conditions.",
    ),
    (
        "SRP065566", "bulk", "treatment", "2-deoxy-d-glucose", "untreated",
        "paired", None, None,
        "Macrophages from the same donors with compound alone and untreated.",
    ),
    (
        "SRP065566", "bulk", "treatment", "2-deoxy-d-glucose + IDR-1018", "IDR-1018",
        "paired", None, None,
        "Donor-matched peptide treatments with and without 2-deoxy-d-glucose.",
    ),
    (
        "SRP130901", "bulk", "time_point", "Day 21", "Day 0",
        "paired", None, None,
        "Donor-matched endpoint and baseline during in-vitro chondrogenesis. "
        "The endpoint uses pellets pooled within each donor. The contrast includes changing specimen state.",
    ),
    (
        "SRP095674", "bulk", "time", "follow-up (post-treatment)", "baseline (pre-treatment)",
        "paired", None, None,
        "Serial PBMC samples from the same treated participants. Time and treatment co-vary.",
    ),
    (
        "SRP095674", "bulk", "time", "follow-up (no treatment)", "baseline (no treatment)",
        "paired", None, None,
        "Serial PBMC samples from the same untreated control participants.",
    ),
    (
        "ERP105640", "bulk", "dose", "100", "10", "descriptive", None, None,
        "Reported 100 versus 10 nM bisphenol A in the same SKOV3 line. "
        "Independent culture identifiers are unavailable.",
    ),
    (
        "SRP068057", "bulk", "cell_type", "CD141+ DCs", "CD1c+ DCs",
        "paired", None, None,
        "Donor-matched dendritic cell types isolated from apheresis.",
    ),
    (
        "SRP068057", "bulk", "cell_type", "BDCA2+CD2+ pDCs", "BDCA2+CD2- pDCs",
        "paired", None, None,
        "Donor-matched plasmacytoid dendritic cell sorting gates.",
    ),
    (
        "SRP170933", "smartseq", "cell_type", "Bcell", "HSC",
        "paired", None, None,
        "Donor-matched fetal bone marrow populations sequenced as 100-cell libraries.",
    ),
    (
        "SRP170933", "smartseq", "cell_type", "ProB", "PreProB",
        "paired", None, None,
        "Donor-matched fetal bone marrow populations sequenced as 100-cell libraries.",
    ),
    (
        "ERP017126", "smartseq", "cell_type", "alpha cell", "beta cell",
        "paired", None, None,
        "Donor-by-cell-type pseudobulk of quality-passing pancreatic cells. "
        "Use raw summed junction and total site counts within each donor and type.",
    ),
    (
        "ERP017126", "smartseq", "disease", "type II diabetes mellitus", "normal",
        "descriptive", "cell_type", "beta cell",
        "Quality-passing beta-cell pseudobulks across donors. Age and BMI can confound the disease association.",
    ),
)

# Treat a generic or pooled label as missing in inference while preserving the supplied donor in runs.
INVALID_DONOR = (
    r"(?i)^ *(unknown|missing|not (available|applicable|provided|reported)|"
    r"unavailable|unspecified|n[ /._-]*a|nd|null|none|donor|patient|control|healthy|"
    r"normal|tumou?r|[?._-]+) *$|(?i:pool|mixture|mix of)"
)


def _require_empty(db, query: str, message: str) -> None:
    row = db.execute(query).fetchone()
    if row is not None:
        raise ValueError(f"{message}: {row!r}")


def _run_table(db) -> None:
    _require_empty(db, """
        SELECT c.rail_id, c.run
        FROM main_catalog.samples c
        LEFT JOIN main_catalog.samples s
          ON s.dataset='srav3h' AND s.run=c.run
        WHERE c.dataset='ccle'
        GROUP BY c.rail_id, c.run
        HAVING count(s.rail_id)<>1 OR min(s.rail_id)<>c.rail_id
        LIMIT 1
    """, "CCLE run-to-SRA mapping is missing or ambiguous")
    _require_empty(db, """
        SELECT r.rail_id
        FROM grouping.catalog_runs r
        FULL JOIN (SELECT * FROM main_catalog.samples WHERE dataset='srav3h') s
          USING (dataset, rail_id)
        WHERE r.rail_id IS NULL OR s.rail_id IS NULL
           OR (r.study,r.strategy,r.sample_id,r.run,r.junction_count)
                IS DISTINCT FROM (s.study,s.strategy,s.sample_id,s.run,s.junction_count)
        LIMIT 1
    """, "Human SRA grouping sidecar run metadata differs from the main catalog")
    db.execute("""
        CREATE TEMP TABLE runs AS
        SELECT (row_number() OVER (ORDER BY s.dataset, s.rail_id)-1)::INTEGER AS rid,
            s.dataset, s.rail_id, s.study, s.sample_id,
            coalesce(s.donor, nullif(trim(m.donor_id),'')) AS donor, s.strategy,
            s.run, s.junction_count, s.tissue, coalesce(c.cell_line,s.cell_line) AS cell_line,
            CASE WHEN s.donor IS NOT NULL THEN 'catalog.samples.donor'
                 WHEN nullif(trim(m.donor_id),'') IS NOT NULL THEN 'catalog.groups.run_metadata.donor_id'
            END AS donor_source,
            c.rail_id IS NOT NULL AS ccle, cell.disease AS ccle_disease,
            cell.site AS ccle_site, cell.provider AS ccle_provider,
            EXISTS (SELECT 1 FROM grouping.run_flags f
                    WHERE f.study=s.study AND f.strategy=s.strategy AND f.run=s.run) AS scope_flag
        FROM main_catalog.samples s
        LEFT JOIN grouping.run_metadata m USING(dataset,rail_id)
        LEFT JOIN main_catalog.samples c ON s.dataset='srav3h' AND c.dataset='ccle'
                                       AND s.rail_id=c.rail_id AND s.run=c.run
        LEFT JOIN sample_index.cell_lines cell ON c.cell_line=cell.cell_line
        WHERE s.dataset <> 'ccle'
    """)
    db.execute("""
        ALTER TABLE runs ADD COLUMN analysis_donor VARCHAR
    """)
    db.execute("""
        UPDATE runs SET analysis_donor=lower(trim(donor))
        WHERE donor IS NOT NULL AND NOT regexp_matches(donor, ?)
    """, [INVALID_DONOR])


def _source_groups(db) -> list[dict]:
    db.execute("""
        CREATE TEMP TABLE published_values AS
        SELECT mode, strategy, study, field, lower(value) AS value, sum(runs) AS expected_runs
        FROM grouping.study_group_values GROUP BY ALL
    """)
    db.execute("""
        CREATE TEMP TABLE source_members AS
        WITH strict AS (
            SELECT r.rid, r.strategy, r.study, g.field, lower(g.value) AS value, r.sample_id
            FROM grouping.resolved_run_labels g JOIN runs r USING(dataset,rail_id)
            JOIN (SELECT DISTINCT strategy,study,field FROM published_values
                  WHERE mode='all_sources') f USING(strategy,study,field)
            WHERE r.junction_count>0 AND r.sample_id IS NOT NULL
              AND NOT r.scope_flag
              AND NOT (g.field='sample_type' AND (
                    lower(g.value) IN ('negative_control','positive_control','single_cell',
                    'single cell','1000cells','blank','ffpe','fresh_frozen','formalin_fixed','fresh frosen')
                    OR r.study IN ('SRP127325','SRP198959','SRP076615','SRP161905')))
            QUALIFY count(DISTINCT lower(g.value)) OVER
                      (PARTITION BY r.strategy,r.study,g.field,r.sample_id)=1
        ), archive_modes AS (
            SELECT 'sample_attributes' AS mode, g.*
            FROM grouping.run_group_labels g WHERE g.source='srav3h.sample_attributes'
            UNION ALL
            SELECT 'sample_and_experiment_attributes', g.*
            FROM grouping.run_group_labels g WHERE g.source LIKE 'srav3h.%'
        ), archive_values AS (
            SELECT a.mode, a.dataset, a.rail_id, a.field, min(lower(a.value)) AS value
            FROM archive_modes a
            JOIN (SELECT DISTINCT mode,field FROM published_values
                  WHERE mode IN ('sample_attributes','sample_and_experiment_attributes')) f
              USING(mode,field)
            GROUP BY ALL HAVING count(DISTINCT lower(a.value))=1
        )
        SELECT s.rid, s.study, s.strategy, s.field, s.value, v.mode, 'resolved_run_labels' AS source
        FROM strict s JOIN published_values v USING(strategy,study,field,value)
        WHERE v.mode='all_sources'
        UNION ALL
        SELECT r.rid, r.study, r.strategy, a.field, a.value, v.mode, 'run_group_labels'
        FROM archive_values a JOIN runs r USING(dataset,rail_id)
        JOIN published_values v USING(mode,strategy,study,field,value)
        WHERE r.junction_count>0
        UNION ALL
        SELECT r.rid, g.study, g.strategy, g.field, g.value, 'partial', 'partial_run_groups'
        FROM grouping.partial_run_groups g JOIN runs r USING(dataset,rail_id)
        UNION ALL
        SELECT r.rid, g.study, g.strategy, g.field, g.value, 'run_recovery', 'recovery_members'
        FROM grouping.recovery_members g JOIN runs r USING(dataset,rail_id)
    """)
    db.execute("""
        INSERT INTO assignments
        SELECT r.dataset, m.study, m.strategy, m.field, m.value, m.mode, '', m.rid, m.source
        FROM source_members m JOIN runs r USING(rid)
    """)
    fields = db.execute("""
        WITH actual AS (
            SELECT mode,strategy,study,field,lower(value) AS value,count(*) AS actual_runs
            FROM source_members GROUP BY ALL
        )
        SELECT mode,count(*) AS differing_groups
        FROM published_values FULL JOIN actual USING(mode,strategy,study,field,value)
        WHERE expected_runs IS DISTINCT FROM actual_runs
        GROUP BY mode ORDER BY mode
    """).fetchall()
    if any(mode in {"all_sources", "partial", "run_recovery"} for mode, _ in fields):
        raise ValueError(f"Failed to reconstruct current human SRA grouping memberships: {fields}")
    return [{"mode": mode, "differing_groups": count} for mode, count in fields]


def _read_source_tsv(path: Path, required: set[str]) -> list[dict]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        if not required <= set(reader.fieldnames or ()):
            raise ValueError(f"{path.name} lacks {sorted(required - set(reader.fieldnames or ()))}")
        return [{key: row[key] for key in required} for row in reader]


def _resource_groups(db, raw: Path, datasets: dict[str, str]) -> None:
    db.execute("""
        INSERT INTO assignments
        SELECT dataset,study,strategy,'tissue',tissue,'gtex','',rid,'catalog.samples.tissue'
        FROM runs WHERE dataset='gtexv2' AND study IS NOT NULL AND tissue IS NOT NULL
        UNION ALL
        SELECT dataset,study,strategy,'cancer_site',ccle_site,'ccle','',rid,'catalog.samples.cell_lines.site'
        FROM runs WHERE ccle AND study IS NOT NULL AND ccle_site IS NOT NULL
        UNION ALL
        SELECT dataset,study,strategy,'cancer_type',ccle_disease,'ccle',coalesce(ccle_site,''),rid,
               'catalog.samples.cell_lines.disease and site'
        FROM runs WHERE ccle AND study IS NOT NULL AND ccle_disease IS NOT NULL
        UNION ALL
        SELECT dataset,study,strategy,'tissue',tissue,'tcga','',rid,'catalog.samples.tissue'
        FROM runs WHERE dataset='tcgav2' AND study IS NOT NULL AND tissue IS NOT NULL
    """)
    if "tcgav2" in datasets:
        path = raw / "tcgav2" / "samples.tsv"
        if _sha256(path) != datasets["tcgav2"]:
            raise ValueError("TCGA raw sample TSV differs from the catalog source")
        tcga = _read_source_tsv(path, {"rail_id", "gdc_cases.samples.sample_type"})
        db.execute("CREATE TEMP TABLE tcga_metadata (rail_id UINTEGER, specimen VARCHAR)")
        if tcga:
            db.executemany("INSERT INTO tcga_metadata VALUES (?,?)", [
                (int(row["rail_id"]), row["gdc_cases.samples.sample_type"]) for row in tcga
            ])
        db.execute("""
            INSERT INTO assignments
            SELECT dataset,study,strategy,'specimen',specimen,'tcga','',rid,
                   'tcgav2.samples.tsv:gdc_cases.samples.sample_type'
            FROM runs r JOIN tcga_metadata t USING(rail_id)
            WHERE dataset='tcgav2' AND study IS NOT NULL AND length(trim(specimen))>0
            UNION ALL
            SELECT dataset,study,strategy,'specimen',specimen,'tcga_paired','',rid,
                   'TCGA barcode codes 01/11 concordant with GDC sample type'
            FROM runs r JOIN tcga_metadata t USING(rail_id)
            WHERE dataset='tcgav2' AND study IS NOT NULL
               AND ((specimen=? AND substr(r.sample_id,14,2)='01')
                 OR (specimen=? AND substr(r.sample_id,14,2)='11'))
               AND r.donor=substr(r.sample_id,1,12)
        """, [TISSUE_SAMPLE_TYPES["01"], TISSUE_SAMPLE_TYPES["11"]])
    if "encode1159" in datasets:
        path = raw / "encode1159" / "samples.tsv"
        if _sha256(path) != datasets["encode1159"]:
            raise ValueError("ENCODE raw sample TSV differs from the catalog source")
        columns = ("rail_id", "Experiment accession", "Assay", "Biosample term name",
                   "Biosample type", "Project", "Lab", "Library made from", "Experiment target",
                   "Library extraction method", "Library depleted in", "Platform")
        rows = _read_source_tsv(path, set(columns))
        db.execute("""
            CREATE TEMP TABLE encode_metadata (
                rail_id UINTEGER, experiment VARCHAR, assay VARCHAR, biosample VARCHAR,
                biosample_type VARCHAR, project VARCHAR, lab VARCHAR, library VARCHAR,
                target VARCHAR, extraction VARCHAR, depletion VARCHAR, platform VARCHAR
            )
        """)
        if rows:
            db.executemany("INSERT INTO encode_metadata VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                           [tuple(row[name] for name in columns) for row in rows])
        db.execute("""
            INSERT INTO assignments
            SELECT dataset,r.study,strategy,'experiment',r.study,'encode',
                   to_json([assay,biosample,biosample_type,project,lab,library]),rid,
                   'encode1159.samples.tsv:Experiment accession'
            FROM runs r JOIN encode_metadata e USING(rail_id)
            WHERE dataset='encode1159' AND r.study=e.experiment
            UNION ALL
            SELECT dataset,'ENCODE',strategy,'biosample',biosample,'encode',
                   to_json([assay,biosample_type,project,lab,library,extraction,depletion,platform]),rid,
                   'encode1159.samples.tsv:RNA-seq and Biosample term name'
            FROM runs r JOIN encode_metadata e USING(rail_id)
            WHERE dataset='encode1159' AND r.study=e.experiment AND assay='RNA-seq'
              AND length(trim(biosample))>0
            UNION ALL
            SELECT dataset,'ENCODE',strategy,'knockdown',target,'encode',
                   to_json([assay,biosample,biosample_type,project,lab,library,extraction,depletion,platform]),
                   rid,'encode1159.samples.tsv:Experiment target'
            FROM runs r JOIN encode_metadata e USING(rail_id)
            WHERE dataset='encode1159' AND r.study=e.experiment
              AND assay='shRNA knockdown followed by RNA-seq' AND length(trim(target))>0
              AND length(trim(biosample))>0 AND length(trim(lab))>0 AND length(trim(library))>0
        """)


def _preset_groups(db) -> None:
    db.execute("""
        CREATE TEMP TABLE presets AS
        SELECT p.*, sha256(to_json(list_sort(a_ids))) AS scope_a,
            sha256(to_json(list_sort(b_ids))) AS scope_b, c.source AS evidence, c.notes
        FROM grouping.comparison_presets p LEFT JOIN grouping.comparisons c
          USING(study,strategy,comparison_id)
    """)
    _require_empty(db, """
        SELECT study,strategy,comparison_id FROM presets GROUP BY ALL
        HAVING count(*)<>1 LIMIT 1
    """, "Preset comparison identifier is not unique within study and strategy")
    _require_empty(db, """
        WITH expected AS (
            SELECT study,strategy,comparison_id,unnest(list_concat(a_ids,b_ids)) AS rail_id
            FROM presets
        )
        SELECT e.study,e.strategy,e.comparison_id,e.rail_id
        FROM expected e ANTI JOIN runs r
          ON r.dataset='srav3h' AND (r.rail_id,r.study,r.strategy)=(e.rail_id,e.study,e.strategy)
        LIMIT 1
    """, "A preset member is absent from its catalog study and strategy")
    db.execute("""
        INSERT INTO assignments
        WITH arms AS (
            SELECT study,strategy,grouping_field AS field,group_a AS label,scope_a AS scope,
                   unnest(a_ids) AS rail_id
            FROM presets
            UNION ALL
            SELECT study,strategy,grouping_field,group_b,scope_b,unnest(b_ids)
            FROM presets
        )
        SELECT r.dataset,a.study,a.strategy,a.field,a.label,'preset',a.scope,r.rid,'comparison_presets'
        FROM arms a JOIN runs r ON r.dataset='srav3h' AND r.rail_id=a.rail_id
    """)


def _reviewed_groups(db) -> None:
    db.execute("""
        CREATE TEMP TABLE reviewed (
            study VARCHAR, strategy VARCHAR, field VARCHAR, label_a VARCHAR, label_b VARCHAR,
            method VARCHAR, filter_field VARCHAR, filter_value VARCHAR, design VARCHAR
        )
    """)
    db.executemany("INSERT INTO reviewed VALUES (?,?,?,?,?,?,?,?,?)", REVIEWED_SRA)
    db.execute("""
        INSERT INTO assignments
        WITH arms AS (
            SELECT study,strategy,field,label_a AS label,filter_field,filter_value FROM reviewed
            UNION
            SELECT study,strategy,field,label_b,filter_field,filter_value FROM reviewed
        )
        SELECT r.dataset,r.study,r.strategy,a.field,a.label,'reviewed',
            coalesce(CASE WHEN a.filter_field IS NOT NULL THEN
                         to_json([a.filter_field,a.filter_value])::VARCHAR END,''),
            r.rid,'resolved_run_labels plus review of study design'
        FROM arms a JOIN runs r USING(study,strategy)
        JOIN grouping.resolved_run_labels l
          ON (l.dataset,l.rail_id,l.field,lower(l.value))=(r.dataset,r.rail_id,a.field,lower(a.label))
        WHERE r.dataset='srav3h' AND r.junction_count>0 AND NOT r.scope_flag
          AND (a.filter_field IS NULL OR EXISTS (
               SELECT 1 FROM grouping.resolved_run_labels f
               WHERE (f.dataset,f.rail_id,f.field,lower(f.value))=
                     (r.dataset,r.rail_id,a.filter_field,lower(a.filter_value))
          ))
          AND (r.study<>'ERP017126' OR EXISTS (
               SELECT 1 FROM grouping.resolved_run_labels q
               WHERE (q.dataset,q.rail_id)=(r.dataset,r.rail_id)
                 AND q.field='cell_quality' AND lower(q.value)='ok'
          ))
    """)


def _group_tables(db) -> None:
    db.execute("""
        CREATE TEMP TABLE groups AS
        WITH identities AS (
            SELECT dataset,study,strategy,field,label,mode,scope,
                   string_agg(DISTINCT source, ' | ' ORDER BY source) AS source
            FROM assignments GROUP BY ALL
        )
        SELECT (row_number() OVER
            (ORDER BY dataset,study,strategy,mode,field,label,scope)-1)::INTEGER AS gid,
            *, mode IN ('preset','reviewed','gtex','ccle','tcga','tcga_paired','encode') AS profile
        FROM identities
    """)
    db.execute("""
        CREATE TEMP TABLE members AS
        SELECT DISTINCT a.rid,g.gid
        FROM assignments a JOIN groups g USING(dataset,study,strategy,field,label,mode,scope)
    """)
    db.execute("""
        CREATE TEMP TABLE group_units AS
        SELECT g.gid,
            count(*)::INTEGER AS n_runs,
            count(DISTINCT r.sample_id)::INTEGER AS n_samples,
            count(DISTINCT r.analysis_donor)::INTEGER AS n_donors,
            count(DISTINCT r.cell_line)::INTEGER AS n_cell_lines,
            count(*) FILTER (r.analysis_donor IS NULL)::INTEGER AS n_without_donor,
            list_sort(coalesce(list(DISTINCT r.analysis_donor)
                FILTER (r.analysis_donor IS NOT NULL),[])) AS donors,
            list_sort(coalesce(list(DISTINCT r.cell_line)
                FILTER (r.cell_line IS NOT NULL),[])) AS cell_lines,
            list_sort(coalesce(list(DISTINCT r.ccle_provider)
                FILTER (r.ccle_provider IS NOT NULL),[])) AS providers,
            list_sort(coalesce(list(DISTINCT r.sample_id)
                FILTER (r.sample_id IS NOT NULL),[])) AS samples,
            list(r.rid ORDER BY r.rid) AS member_ids,
            count(*) FILTER (r.scope_flag)::INTEGER AS flagged_runs
        FROM groups g JOIN members m USING(gid) JOIN runs r USING(rid)
        GROUP BY g.gid
    """)
    db.execute("""
        CREATE TEMP TABLE pairs (
            ga INTEGER, gb INTEGER, requested_method VARCHAR, unit VARCHAR, source VARCHAR,
            source_id VARCHAR, evidence VARCHAR, design VARCHAR, priority INTEGER
        )
    """)


def _comparison_pairs(db) -> None:
    db.execute("""
        INSERT INTO pairs
        SELECT a.gid,b.gid,'descriptive',
               CASE WHEN p.strategy='smartseq' THEN 'run' ELSE 'sample' END,
               'preset',p.comparison_id,p.evidence,
               concat_ws(' ',p.notes,'Reviewed arm labels. Biological replication and covariates require study review.'),
               1
        FROM presets p
        JOIN groups a ON (a.mode,a.study,a.strategy,a.field,a.label,a.scope)=
                         ('preset',p.study,p.strategy,p.grouping_field,p.group_a,p.scope_a)
        JOIN groups b ON (b.mode,b.study,b.strategy,b.field,b.label,b.scope)=
                         ('preset',p.study,p.strategy,p.grouping_field,p.group_b,p.scope_b)
    """)
    db.execute("""
        CREATE TEMP TABLE reviewed_pairs AS
        SELECT a.gid AS ga,b.gid AS gb,p.method AS requested_method,
               CASE WHEN p.method='descriptive' AND p.field='dose' THEN 'sample' ELSE 'donor' END AS unit,
               'reviewed_sra' AS source,
               to_json([p.field,p.label_a,p.label_b,p.filter_field,p.filter_value]) AS source_id,
               concat('https://www.ncbi.nlm.nih.gov/sra/?term=',p.study) AS evidence,
               p.design, 1 AS priority
        FROM reviewed p
        JOIN groups a ON (a.mode,a.study,a.strategy,a.field,a.label,a.scope)=
                         ('reviewed',p.study,p.strategy,p.field,p.label_a,
                         coalesce(CASE WHEN p.filter_field IS NOT NULL THEN
                             to_json([p.filter_field,p.filter_value])::VARCHAR END,''))
        JOIN groups b ON (b.mode,b.study,b.strategy,b.field,b.label,b.scope)=
                         ('reviewed',p.study,p.strategy,p.field,p.label_b,a.scope)
    """)
    # When a reviewed comparison already exists as a preset, retain the preset identifier.
    db.execute("""
        CREATE TEMP TABLE reviewed_preset_matches AS
        SELECT r.source_id, pa.study, pa.strategy, p.ga, p.gb,
               r.requested_method, r.unit, r.evidence, r.design
        FROM pairs p
        JOIN groups pa ON pa.gid=p.ga
        JOIN group_units ua ON ua.gid=p.ga
        JOIN group_units ub ON ub.gid=p.gb
        JOIN reviewed_pairs r ON true
        JOIN groups ra ON ra.gid=r.ga AND (ra.study,ra.strategy,ra.field)=(pa.study,pa.strategy,pa.field)
        JOIN group_units va ON va.gid=r.ga AND va.member_ids=ua.member_ids
        JOIN group_units vb ON vb.gid=r.gb AND vb.member_ids=ub.member_ids
        WHERE p.source='preset'
    """)
    db.execute("""
        UPDATE pairs AS p SET requested_method=m.requested_method,unit=m.unit,
               evidence=concat_ws(' | ', p.evidence,m.evidence),design=m.design
        FROM reviewed_preset_matches m WHERE p.source='preset' AND (p.ga,p.gb)=(m.ga,m.gb)
    """)
    db.execute("""
        INSERT INTO pairs
        SELECT r.* FROM reviewed_pairs r
        JOIN groups a ON a.gid=r.ga
        JOIN group_units ra ON ra.gid=r.ga JOIN group_units rb ON rb.gid=r.gb
        WHERE NOT EXISTS (
            SELECT 1 FROM reviewed_preset_matches m
            JOIN group_units ma ON ma.gid=m.ga JOIN group_units mb ON mb.gid=m.gb
            WHERE (m.study,m.strategy,m.source_id)=(a.study,a.strategy,r.source_id)
              AND (ma.member_ids,mb.member_ids)=(ra.member_ids,rb.member_ids)
        )
    """)
    db.execute("""
        INSERT INTO pairs
        SELECT a.gid,b.gid,'paired','donor','gtex',NULL,'https://gtexportal.org/',
               'Comparison of tissue-associated usage among donors with both tissues. Tissue composition and processing can contribute.',1
        FROM groups a JOIN groups b ON a.mode='gtex' AND b.mode=a.mode
            AND a.study=b.study AND a.field=b.field AND a.gid<b.gid
        UNION ALL
        SELECT a.gid,b.gid,'paired','donor','tcga',NULL,'https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes',
               'Within-project primary solid tumor and solid-tissue normal from matched TCGA patients. Tissue composition can contribute.',1
        FROM groups a JOIN groups b ON a.mode='tcga_paired' AND b.mode=a.mode
            AND a.study=b.study AND a.label=? AND b.label=?
        UNION ALL
        SELECT a.gid,b.gid,
               CASE WHEN len(list_intersect(ua.providers,ub.providers))>=1 THEN 'independent'
                    ELSE 'descriptive' END,'cell_line','ccle',NULL,'https://depmap.org/portal/',
               CASE WHEN len(list_intersect(ua.providers,ub.providers))>=1 THEN
                    'Cell-line-level observational association. Provider overlap was checked. Lineage and culture protocols can contribute.'
               ELSE 'Cell-line-level association with no documented provider overlap.' END,1
        FROM groups a JOIN groups b ON a.mode='ccle' AND b.mode=a.mode
            AND (a.study,a.field,a.scope)=(b.study,b.field,b.scope) AND a.gid<b.gid
        JOIN group_units ua ON ua.gid=a.gid
        JOIN group_units ub ON ub.gid=b.gid
        WHERE least(ua.n_cell_lines,ub.n_cell_lines)>=?
           AND (a.field='cancer_site' OR length(a.scope)>0)
        UNION ALL
        SELECT a.gid,b.gid,'descriptive','run','encode',NULL,'https://www.encodeproject.org/',
               'shRNA target versus recorded non-specific control within the same recorded assay, biosample, lab, library and platform stratum.',2
        FROM groups a JOIN groups b ON a.mode='encode' AND b.mode=a.mode
            AND (a.study,a.field,a.scope)=(b.study,b.field,b.scope)
        WHERE a.field='knockdown'
            AND a.label<>'Non-specific target control-human' AND b.label='Non-specific target control-human'
    """, [TISSUE_SAMPLE_TYPES["01"], TISSUE_SAMPLE_TYPES["11"], MIN_UNITS])
    db.execute("""
        INSERT INTO pairs
        WITH short_lists AS (
            SELECT a.study,a.strategy,a.field,
                min(a.gid) FILTER (lower(a.label) IN (SELECT unnest(?))) AS control_gid
            FROM groups a JOIN group_units u USING(gid)
            WHERE a.mode='all_sources' AND a.field IN (SELECT unnest(?)) AND u.n_samples>=3
            GROUP BY a.study,a.strategy,a.field
            HAVING count(*) BETWEEN 2 AND 8
                AND count(*) FILTER (lower(a.label) IN (SELECT unnest(?)))=1
        )
        SELECT a.gid,b.gid,'descriptive',CASE WHEN a.strategy='smartseq' THEN 'run' ELSE 'sample' END,
            'grouping_candidate',NULL,'catalog.groups.study_group_values',
            'Exploratory label versus the named control. Experimental units and potential confounders need study review.',3
        FROM short_lists s
        JOIN groups a USING(study,strategy,field)
        JOIN groups b ON b.gid=s.control_gid
        JOIN group_units ua ON ua.gid=a.gid
        JOIN group_units ub ON ub.gid=b.gid
        WHERE a.mode='all_sources' AND a.gid<>b.gid AND ua.n_samples>=3
          AND len(list_intersect(ua.samples,ub.samples))=0
          AND NOT EXISTS (
            SELECT 1 FROM pairs p
            JOIN groups x ON x.gid=p.ga AND (x.study,x.strategy,x.field)=(a.study,a.strategy,a.field)
            JOIN group_units ux ON ux.gid=p.ga JOIN group_units uy ON uy.gid=p.gb
            WHERE (ux.member_ids,uy.member_ids)=(ua.member_ids,ub.member_ids)
               OR (ux.member_ids,uy.member_ids)=(ub.member_ids,ua.member_ids)
          )
    """, [list(CONTROLS), list(CONTROL_FIELDS), list(CONTROLS)])


def _final_comparisons(db) -> None:
    _require_empty(db, """
        SELECT p.study,p.strategy,p.comparison_id,p.a_samples,p.b_samples
        FROM presets p
        LEFT JOIN groups a ON (a.mode,a.study,a.strategy,a.field,a.label,a.scope)=
                              ('preset',p.study,p.strategy,p.grouping_field,p.group_a,p.scope_a)
        LEFT JOIN groups b ON (b.mode,b.study,b.strategy,b.field,b.label,b.scope)=
                              ('preset',p.study,p.strategy,p.grouping_field,p.group_b,p.scope_b)
        LEFT JOIN group_units ua ON a.gid=ua.gid
        LEFT JOIN group_units ub ON b.gid=ub.gid
        WHERE p.a_samples IS DISTINCT FROM ua.n_samples OR p.b_samples IS DISTINCT FROM ub.n_samples
           OR len(list_intersect(ua.samples,ub.samples))>0
           OR len(ua.member_ids)<>len(p.a_ids) OR len(ub.member_ids)<>len(p.b_ids)
        LIMIT 1
    """, "Preset sample counts or arm disjointness differ from the review")
    db.execute("""
        CREATE TEMP TABLE comparisons AS
        WITH counts AS (
            SELECT p.*, a.dataset, a.study, a.strategy, a.field, a.label AS label_a, b.label AS label_b,
                CASE p.unit WHEN 'donor' THEN ua.n_donors WHEN 'cell_line' THEN ua.n_cell_lines
                     WHEN 'sample' THEN ua.n_samples ELSE ua.n_runs END AS n_a_units,
                CASE p.unit WHEN 'donor' THEN ub.n_donors WHEN 'cell_line' THEN ub.n_cell_lines
                     WHEN 'sample' THEN ub.n_samples ELSE ub.n_runs END AS n_b_units,
                CASE p.unit WHEN 'donor' THEN len(list_intersect(ua.donors,ub.donors))
                     WHEN 'cell_line' THEN len(list_intersect(ua.cell_lines,ub.cell_lines))
                     WHEN 'sample' THEN len(list_intersect(ua.samples,ub.samples))
                     ELSE len(list_intersect(ua.member_ids,ub.member_ids)) END::INTEGER AS n_matched,
                len(list_intersect(ua.member_ids,ub.member_ids)) AS shared_runs,
                len(list_intersect(ua.samples,ub.samples)) AS shared_samples,
                ua.n_without_donor+ub.n_without_donor AS runs_without_donor,
                ua.flagged_runs+ub.flagged_runs AS flagged_runs
            FROM pairs p
            JOIN groups a ON p.ga=a.gid JOIN groups b ON p.gb=b.gid
            JOIN group_units ua ON p.ga=ua.gid JOIN group_units ub ON p.gb=ub.gid
        ), audited AS (
            SELECT *, CASE
                WHEN requested_method='descriptive' THEN NULL
                WHEN shared_runs>0 OR shared_samples>0 THEN 'arms share runs or sample accessions'
                WHEN flagged_runs>0 THEN 'includes run with scope-review flag'
                WHEN unit='donor' AND dataset='srav3h' AND runs_without_donor>0 THEN 'missing or pooled SRA donor label'
                WHEN requested_method='paired' AND n_matched<? THEN 'insufficient matched units'
                WHEN requested_method='independent' AND (n_matched>0 OR least(n_a_units,n_b_units)<?)
                    THEN 'insufficient independent units'
            END AS eligibility_note
            FROM counts
        )
        SELECT (row_number() OVER (ORDER BY priority,dataset,study,strategy,field,ga,gb,source,source_id)-1)::INTEGER AS cid,
            ga,gb,dataset,study,strategy,field,label_a,label_b,source,source_id,evidence,design,unit,
            CASE WHEN eligibility_note IS NULL THEN requested_method ELSE 'descriptive' END AS method,
            n_a_units,n_b_units,n_matched,shared_runs,shared_samples,runs_without_donor,eligibility_note,priority,
            priority<=2 AS profile
        FROM audited WHERE ga<>gb
    """, [MIN_UNITS, MIN_UNITS])
    _require_empty(db, """
        SELECT p.study,p.strategy,p.comparison_id
        FROM presets p ANTI JOIN comparisons c ON c.source='preset'
           AND (c.study,c.strategy,c.source_id)=(p.study,p.strategy,p.comparison_id)
        LIMIT 1
    """, "A catalog comparison preset was lost during registry construction")
    db.execute("""
        ALTER TABLE groups ADD COLUMN n_runs INTEGER;
        ALTER TABLE groups ADD COLUMN n_samples INTEGER;
        ALTER TABLE groups ADD COLUMN n_donors INTEGER;
        ALTER TABLE groups ADD COLUMN n_cell_lines INTEGER;
        UPDATE groups g SET n_runs=u.n_runs, n_samples=u.n_samples, n_donors=u.n_donors,
               n_cell_lines=u.n_cell_lines FROM group_units u WHERE g.gid=u.gid
    """)


def build_registry(
    catalog: Path, raw: Path, output: Path, *, threads: int = 4, memory_mb: int = 3072,
) -> dict:
    """Read the main catalog and matching sidecars and atomically stage four Parquet tables."""
    catalog = catalog.resolve(strict=True)
    raw = raw.resolve(strict=True)
    output = output.resolve()
    if output.exists() or output.is_relative_to(raw):
        raise ValueError("The registry requires a new output directory outside the source data")
    grouping = catalog.with_suffix(".groups.duckdb").resolve(strict=True)
    sample_index = catalog.with_suffix(".samples.duckdb").resolve(strict=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    # Keep staging on the destination filesystem so the four outputs become visible together.
    with TemporaryDirectory(prefix=".registry-", dir=output.parent) as temporary:
        stage = Path(temporary) / "result"
        stage.mkdir()
        with duckdb.connect(config={"threads": str(threads), "memory_limit": f"{memory_mb}MB",
                                    "temp_directory": temporary}) as db:
            for alias, path in (("main_catalog", catalog), ("grouping", grouping), ("sample_index", sample_index)):
                db.execute(f"ATTACH '{str(path).replace(chr(39), chr(39)*2)}' AS {alias} (READ_ONLY)")
            # Shared identity helper reads unqualified table names from the default database.
            db.execute("CREATE TEMP VIEW catalog_info AS FROM main_catalog.catalog_info")
            db.execute("CREATE TEMP VIEW sources AS FROM main_catalog.sources")
            catalog_info = dict(db.execute("FROM catalog_info").fetchall())
            datasets = dict(db.execute("SELECT dataset,samples_sha256 FROM sources").fetchall())
            if catalog_info.get("assembly") != "GRCh38":
                raise ValueError("The comparison registry is defined for human GRCh38 catalogs")
            for alias in ("grouping", "sample_index"):
                stored = dict(db.execute(f"FROM {alias}.index_info").fetchall())
                expected = ("srav3h",) if alias == "grouping" else ("srav3h", "ccle", "gtexv2")
                if stored != _identity(db, expected):
                    raise ValueError(f"The {alias} sidecar does not match the release and sample identities")
            db.execute("""
                CREATE TEMP TABLE assignments (
                    dataset VARCHAR NOT NULL, study VARCHAR NOT NULL, strategy VARCHAR NOT NULL,
                    field VARCHAR NOT NULL, label VARCHAR NOT NULL, mode VARCHAR NOT NULL,
                    scope VARCHAR NOT NULL, rid INTEGER NOT NULL, source VARCHAR NOT NULL
                )
            """)
            _run_table(db)
            changed = _source_groups(db)
            _resource_groups(db, raw, datasets)
            _preset_groups(db)
            _reviewed_groups(db)
            _group_tables(db)
            _comparison_pairs(db)
            _final_comparisons(db)
            for table, key in TABLE_ORDER.items():
                db.execute(f"COPY (FROM {table} ORDER BY {key}) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)",
                           [str(stage / f"{table}.parquet")])
            manifest = {
                "schema_version": SCHEMA_VERSION,
                "catalog": catalog_info,
                "inputs": {p.name: _sha256(p) for p in (catalog, grouping, sample_index)},
                "samples_sha256": datasets,
                "registry_code_sha256": _sha256(Path(__file__)),
                "row_counts": {t: db.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
                               for t in TABLE_ORDER},
                "groups_by_mode": dict(db.execute("SELECT mode,count(*) FROM groups GROUP BY mode").fetchall()),
                "comparisons_by_source": db.execute("""
                    SELECT source,method,count(*) FROM comparisons GROUP BY ALL ORDER BY 1,2
                """).fetchall(),
                "default_profile_groups": db.execute("SELECT count(*) FROM groups WHERE profile").fetchone()[0],
                "historical_source_membership_differences": changed,
                "min_independent_units_or_pairs": MIN_UNITS,
            }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        stage.rename(output)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    config = configuration(args.config)
    manifest = build_registry(Path(config["catalog"]), Path(config["raw"]), args.output,
                              threads=config["threads"], memory_mb=config["memory_mb"])
    print(json.dumps(manifest, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
