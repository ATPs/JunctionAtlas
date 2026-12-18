"""Summarize repeated effect directions in reviewed human cohort comparisons."""

from collections import Counter
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from typing import NamedTuple

from ..samples import _sha256


class Cohort(NamedTuple):
    contrast: str
    study: str
    source: str
    field: str
    label_a: str
    label_b: str
    bioproject: str
    evidence: str


SRA_COHORTS = (
    Cohort(
        "Liver hepatocellular carcinoma versus paired non-tumor liver",
        "SRP062885", "preset", "disease", "hepatocellular carcinoma (HCC)", "non-tumor liver",
        "PRJNA294031", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA294031",
    ),
    Cohort(
        "Liver hepatocellular carcinoma versus paired non-tumor liver",
        "SRP068976", "grouping_candidate", "disease", "tumor", "normal",
        "PRJNA310012", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77314",
    ),
)
TCGA_CONTRAST = "TCGA primary tumor versus paired normal across indications"
TCGA_EVIDENCE = "https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes"
EFFECT_FILES = ("acceptor_effects.parquet", "cassette_effects.parquet", "donor_effects.parquet")
REGISTRY_FILES = ("comparisons.parquet", "groups.parquet", "members.parquet", "runs.parquet")
MIN_UNITS = 3
MATERIAL_DELTA = 0.10


class Comparison(NamedTuple):
    cid: int
    ga: int
    gb: int
    study: str
    method: str
    unit: str
    contrast: str
    scope: str
    bioproject: str | None
    evidence: str
    reverse: bool


def _numerical_inputs(root, part):
    numeric = root / "numeric" / part
    marker = numeric / "summary.json"
    if not marker.is_file():
        raise ValueError(f"Numerical partition {part!r} has no completion summary")
    summary = json.loads(marker.read_text())
    paths = [numeric / name for name in EFFECT_FILES]
    if any(not path.is_file() or path.stat().st_size != summary["files"].get(path.name)
           for path in paths):
        raise ValueError(f"Numerical effect files differ from the completion summary for {part!r}")
    registry = root / "registry"
    for name in REGISTRY_FILES:
        if name in summary.get("inputs", {}) and summary["inputs"][name] != _sha256(registry / name):
            raise ValueError(f"Numerical partition {part!r} references a different registry {name}")
    return [str(path) for path in paths]


def _comparisons(db, registry):
    actual = db.execute("""
        SELECT cid,ga,gb,study,method,unit,dataset,strategy,source,field,label_a,label_b,
               n_a_units,n_b_units,shared_runs,shared_samples
        FROM read_parquet(?)
        WHERE dataset IN ('srav3h','tcgav2')
    """, [str(registry / "comparisons.parquet")]).fetchall()
    specs = {
        (row.study, row.source, row.field, row.label_a, row.label_b): row for row in SRA_COHORTS
    }
    matches = []
    for row in actual:
        cid, ga, gb, study, method, unit, dataset, strategy, source, field, a, b, na, nb, sr, ss = row
        if min(na, nb) < MIN_UNITS or sr or ss:
            continue
        if dataset == "tcgav2" and source == "tcga" and method == "paired" and unit == "donor":
            if field == "specimen" and {a, b} == {"Primary Tumor", "Solid Tissue Normal"}:
                matches.append(Comparison(cid, ga, gb, study, method, unit, TCGA_CONTRAST,
                                          "tcga_indications", None, TCGA_EVIDENCE, a != "Primary Tumor"))
        elif dataset == "srav3h" and strategy == "bulk" and unit in {"sample", "donor"}:
            direct = specs.get((study, source, field, a, b))
            spec = direct or specs.get((study, source, field, b, a))
            if spec is not None:
                matches.append(Comparison(cid, ga, gb, study, method, unit, spec.contrast,
                                          "sra_cohorts", spec.bioproject, spec.evidence, direct is None))
    duplicate = [key for key, n in Counter((p.contrast, p.study) for p in matches).items() if n > 1]
    if duplicate:
        raise ValueError(f"Multiple comparisons select the same study within a harmonized contrast: {duplicate}")
    projects = Counter((p.contrast, p.bioproject) for p in matches if p.bioproject)
    if any(n > 1 for n in projects.values()):
        raise ValueError("Distinct study accessions share a reviewed BioProject")
    _require_independence(db, registry, matches)
    counts = Counter(row.contrast for row in matches)
    return [row for row in matches if counts[row.contrast] >= 2]


def _require_independence(db, registry, comparisons):
    """Check raw records and sample IDs across studies, plus global TCGA case IDs."""
    members = str(registry / "members.parquet")
    runs = str(registry / "runs.parquet")
    arms = [(row.contrast, row.scope, row.study, gid, side)
            for row in comparisons for gid, side in ((row.ga, "a"), (row.gb, "b"))]
    conflict = db.execute("""
        WITH arms AS (
            SELECT unnest(?::STRUCT(contrast VARCHAR,scope VARCHAR,study VARCHAR,
              gid INTEGER,side VARCHAR)[], recursive:=true)
        ), records AS (
            SELECT a.*, r.rid,r.dataset,r.study AS run_study,r.run,r.sample_id,r.analysis_donor
            FROM arms a
            LEFT JOIN read_parquet(?) m USING(gid)
            LEFT JOIN read_parquet(?) r USING(rid)
        ), identities AS (
            SELECT contrast,study,side,'run' AS kind,dataset || ':' || run AS identity
            FROM records WHERE run IS NOT NULL
            UNION ALL
            SELECT contrast,study,side,'sample',dataset || ':' || sample_id
            FROM records WHERE sample_id IS NOT NULL
            UNION ALL
            SELECT contrast,study,side,'donor',analysis_donor FROM records
            WHERE scope='tcga_indications' AND analysis_donor IS NOT NULL
        )
        SELECT contrast,kind,identity
        FROM identities GROUP BY ALL
        HAVING count(DISTINCT study)>1 OR (kind<>'donor' AND count(DISTINCT side)>1)
        UNION ALL
        SELECT contrast,'invalid linkage',coalesce(rid::VARCHAR,'missing')
        FROM records WHERE study IS DISTINCT FROM run_study
          OR (scope='sra_cohorts' AND (dataset<>'srav3h' OR run IS NULL OR sample_id IS NULL))
          OR (scope='tcga_indications' AND dataset<>'tcgav2')
        LIMIT 1
    """, [[dict(zip(("contrast","scope","study","gid","side"), arm)) for arm in arms], members, runs]).fetchone()
    if conflict:
        raise ValueError(f"Ineligible repeated direction cohort membership: {conflict}")


# Keep NULL and legacy negative p-values out of the provenance intervals. All effect
# values, including those below the magnitude floor, enter the heterogeneity summary.
SUMMARIES = """
    WITH selected AS (
        SELECT unnest(?::STRUCT(cid INTEGER,study VARCHAR,method VARCHAR,unit VARCHAR,contrast VARCHAR,
                                 scope VARCHAR,bioproject VARCHAR,evidence VARCHAR,reverse BOOLEAN)[], recursive:=true)
    ), families AS (
        SELECT contrast,count(*)::INTEGER AS expected_studies FROM selected GROUP BY contrast
    ), input AS (
        SELECT e.jid,e.site,s.cid,s.study,s.contrast,s.scope,s.method,s.unit,s.bioproject,s.evidence,s.reverse,
               e.usage_a,e.usage_b,e.n_a,e.n_b,e.positive,e.ci_low,e.ci_high,e.p
        FROM read_parquet(?) e JOIN selected s USING(cid)
        WHERE e.usage_a BETWEEN 0 AND 1 AND e.usage_b BETWEEN 0 AND 1
    ), effects AS (
        SELECT jid,site,cid,study,contrast,scope,method,unit,bioproject,evidence,
               if(reverse,usage_b-usage_a,usage_a-usage_b) AS delta,
               if(reverse,usage_b,usage_a) AS usage_a, if(reverse,usage_a,usage_b) AS usage_b,
               if(reverse,n_b,n_a) AS n_a, if(reverse,n_a,n_b) AS n_b,
               CASE WHEN method='paired' THEN positive END AS original_positive,
               reverse AS reversed,
               CASE WHEN p BETWEEN 0 AND 1 THEN if(reverse,-ci_high,ci_low) END AS ci_low,
               CASE WHEN p BETWEEN 0 AND 1 THEN if(reverse,-ci_low,ci_high) END AS ci_high,
               CASE WHEN p BETWEEN 0 AND 1 THEN p END AS p
        FROM input
    ), grouped AS (
        SELECT jid,site,contrast,scope,
               count(*)::INTEGER AS entries,
               count(DISTINCT study)::INTEGER AS studies,
               avg(delta ORDER BY study,cid) AS mean_delta,
               min(delta) AS min_delta,max(delta) AS max_delta,
               stddev_samp(delta ORDER BY study,cid) AS sd_delta,
               count(*) FILTER (delta>0 AND least(n_a,n_b)>=?)::INTEGER AS positive_studies,
               count(*) FILTER (delta<0 AND least(n_a,n_b)>=?)::INTEGER AS negative_studies,
               count(*) FILTER (delta>=? AND least(n_a,n_b)>=?)::INTEGER AS material_positive,
               count(*) FILTER (delta<=-? AND least(n_a,n_b)>=?)::INTEGER AS material_negative,
               list(struct_pack(cid:=cid,study:=study,method:=method,unit:=unit,bioproject:=bioproject,
                    evidence:=evidence,
                    delta:=delta,usage_a:=usage_a,usage_b:=usage_b,n_a:=n_a,n_b:=n_b,
                    original_positive:=original_positive,reversed:=reversed,
                    ci_low:=ci_low,ci_high:=ci_high,p:=p)
                    ORDER BY study,cid) AS effects
        FROM effects GROUP BY jid,site,contrast,scope
    ), directions AS (
        SELECT * EXCLUDE(entries),
               CASE WHEN material_positive>material_negative THEN 1
                    WHEN material_negative>material_positive THEN -1
                    WHEN mean_delta>0 THEN 1 WHEN mean_delta<0 THEN -1 END::INTEGER AS direction,
               entries=studies AS unique_studies
        FROM grouped
    ), flags AS (
        SELECT *, greatest(material_positive,material_negative) AS supporting_studies,
                  least(material_positive,material_negative) AS opposed_material_studies
        FROM directions
    )
    SELECT f.jid, f.site, f.contrast, f.studies, f.direction, f.mean_delta,
           unique_studies AND scope='sra_cohorts' AND supporting_studies>=2
             AND opposed_material_studies=0
             AND (CASE direction WHEN 1 THEN negative_studies ELSE positive_studies END)=0 AS qualifying,
           scope,expected_studies,supporting_studies,opposed_material_studies,
           positive_studies,negative_studies,material_positive,material_negative,
           min_delta,max_delta,max_delta-min_delta AS delta_range,sd_delta,
           unique_studies AND scope='tcga_indications' AND supporting_studies>=3
             AND opposed_material_studies=0 AND 5*supporting_studies>=4*studies AS consistency_across_indications,
           unique_studies,
           CASE WHEN scope='sra_cohorts' THEN
               'Descriptive comparison across studies. Sparse effects may omit small changes and coverage can vary.'
           ELSE 'Directional consistency across TCGA indications with distinct cases. The effects are within-project paired comparisons.'
           END AS interpretation,
           effects
    FROM flags f JOIN families USING(contrast)
    ORDER BY jid,site,contrast
"""


def build(c, root, part):
    """Build the direction summary for one completed numerical partition."""
    root = Path(root)
    if not re.fullmatch(r"[A-Za-z0-9_-]+", part):
        raise ValueError(f"Invalid partition {part!r}")
    from . import require_staging
    require_staging(root)
    paths = _numerical_inputs(root, part)
    columns = ("cid", "study", "method", "unit", "contrast", "scope", "bioproject", "evidence", "reverse")
    selected = [{field: getattr(p, field) for field in columns}
                for p in _comparisons(c, root / "registry")]
    target = root / "replication" / f"{part}.parquet"
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f".{part}-", dir=target.parent) as temporary:
        staged = Path(temporary) / target.name
        c.execute(f"COPY ({SUMMARIES}) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)", [
            selected, paths, MIN_UNITS, MIN_UNITS, MATERIAL_DELTA, MIN_UNITS,
            MATERIAL_DELTA, MIN_UNITS, str(staged),
        ])
        if c.execute("SELECT 1 FROM read_parquet(?) WHERE NOT unique_studies LIMIT 1",
                     [str(staged)]).fetchone():
            raise ValueError(f"Numerical partition {part!r} has repeated junction/site/study effects")
        staged.replace(target)
    return target
