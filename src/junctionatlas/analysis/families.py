"""Freeze reviewed, direction-aligned study families before analyzing outcomes."""

from __future__ import annotations

import argparse
from pathlib import Path

import duckdb


def validate_families(connection: duckdb.DuckDBPyConnection) -> None:
    """Check oriented arms and archive identity for the selected family members."""
    checks = {
        "invalid decision": """
            SELECT cid FROM decisions
            WHERE review IS NULL OR review NOT IN ('exact', 'related', 'uncertain', 'excluded')
               OR NULLIF(trim(family), '') IS NULL OR NULLIF(trim(label), '') IS NULL
               OR NULLIF(trim(details), '') IS NULL OR NULLIF(trim(context), '') IS NULL
               OR NULLIF(trim(provenance), '') IS NULL OR "reverse" IS NULL
        """,
        "duplicate comparison within family": """
            SELECT family, cid FROM decisions GROUP BY ALL HAVING count(*) > 1
        """,
        "unknown study, contrast or orientation": """
            SELECT d.cid, d.study FROM decisions d LEFT JOIN comparisons c USING (cid)
            WHERE d.study IS DISTINCT FROM c.study OR c.cid IS NULL
               OR c.dataset IS DISTINCT FROM 'srav3h'
               OR (d.review <> 'excluded' AND c.strategy IS DISTINCT FROM 'bulk')
               OR d.positive_label IS DISTINCT FROM
                  CASE WHEN d."reverse" THEN c.label_b ELSE c.label_a END
               OR d.reference_label IS DISTINCT FROM
                  CASE WHEN d."reverse" THEN c.label_a ELSE c.label_b END
        """,
        "multiple comparisons per study and family": """
            SELECT family, study FROM selected GROUP BY ALL HAVING count(*) > 1
        """,
        "missing study or conflicting family label": """
            SELECT family FROM selected GROUP BY family
            HAVING count(DISTINCT study) < 2 OR count(DISTINCT label) <> 1
        """,
        # Ranking adds the matched-question bonus per family, so exact and related
        # designs must not share a family and its divisor.
        "mixed exact and related designs within a family": """
            SELECT family FROM selected WHERE review <> 'uncertain'
            GROUP BY family HAVING count(DISTINCT review) > 1
        """,
        "fewer than two archived samples in an arm": """
            SELECT s.cid, arm.direction
            FROM selected s CROSS JOIN (VALUES ('positive'), ('reference')) arm(direction)
            LEFT JOIN arm_runs r ON r.cid = s.cid AND r.direction = arm.direction
            GROUP BY s.cid, arm.direction
            HAVING count(DISTINCT r.archive_sample) < 2
        """,
        "missing or incompatible submitted library metadata": """
            SELECT DISTINCT family, cid, study
            FROM arm_runs
            WHERE project IS NULL OR biosample IS NULL OR archive_sample IS NULL
               OR run_study IS DISTINCT FROM study OR dataset IS DISTINCT FROM 'srav3h'
               OR archive_study IS DISTINCT FROM study
               OR lower(library_strategy) IS DISTINCT FROM 'rna-seq'
               OR lower(library_source) IS DISTINCT FROM 'transcriptomic'
               OR lower(scientific_name) IS DISTINCT FROM 'homo sapiens'
        """,
        "conflicting records for a run": """
            SELECT cid, direction, run FROM arm_runs
            GROUP BY cid, direction, run HAVING count(*) > 1
        """,
        "shared sample or run within a study or across studies": """
            WITH identities AS (
                SELECT family, cid, study, direction, identifier, kind
                FROM arm_runs
                UNPIVOT (identifier FOR kind IN (run, sample_id, archive_sample, biosample, geo_sample))
            )
            SELECT family, kind, identifier FROM identities
            GROUP BY family, kind, identifier
            HAVING count(DISTINCT study) > 1 OR count(DISTINCT direction) > 1
        """,
        "shared BioProject across studies": """
            SELECT family, project FROM arm_runs GROUP BY ALL
            HAVING count(DISTINCT study) > 1
        """,
    }
    for message, query in checks.items():
        first_problem = connection.execute(query).fetchone()
        if first_problem is not None:
            raise ValueError(f"{message}: {first_problem}")


def build_families(
    catalog: Path, review: Path, archive: Path, output: Path, audit: Path
) -> None:
    """Write the reviewed registry and an arm-level audit of submitted identifiers."""
    with duckdb.connect(str(catalog), read_only=True) as connection:
        connection.execute(
            """
            CREATE TEMP TABLE decisions AS
            SELECT * FROM read_csv(?, delim='\t', header=true, all_varchar=true,
                                   types={'cid': 'INTEGER', 'reverse': 'BOOLEAN'})
            """,
            [str(review)],
        )
        connection.execute("""
            CREATE TEMP TABLE selected AS
            SELECT * FROM decisions WHERE review <> 'excluded'
        """)
        connection.execute(
            """
            CREATE TEMP TABLE arm_runs AS
            WITH archive AS (
                SELECT DISTINCT run_accession, study_accession, secondary_study_accession,
                       sample_accession, secondary_sample_accession, library_strategy,
                       library_source, scientific_name, library_selection, sample_alias
                FROM read_csv(?, delim='\t', header=true, all_varchar=true)
            )
            SELECT s.family, s.cid, s.study,
                   CASE WHEN (m.gid = c.ga) <> s."reverse"
                        THEN 'positive' ELSE 'reference' END AS direction,
                   r.run, r.study AS run_study, r.dataset, NULLIF(r.sample_id, '') AS sample_id,
                   NULLIF(r.analysis_donor, '') AS donor,
                   a.study_accession AS project, a.secondary_study_accession AS archive_study,
                   a.sample_accession AS biosample, a.secondary_sample_accession AS archive_sample,
                   a.library_strategy, a.library_source, a.scientific_name, a.library_selection,
                   NULLIF(regexp_extract(a.sample_alias, '^GSM[0-9]+$'), '') AS geo_sample
            FROM selected s JOIN comparisons c USING (cid)
            JOIN members m ON m.gid IN (c.ga, c.gb)
            JOIN runs r USING (rid)
            LEFT JOIN archive a ON a.run_accession = r.run
            """,
            [str(archive)],
        )
        validate_families(connection)
        connection.execute(
            """
            COPY (
                SELECT s.family, s.label, s.cid, s.study, s."reverse", s.review, s.details,
                       s.provenance, s.context, s.positive_label, s.reference_label
                FROM selected s ORDER BY family, study, cid
            ) TO ? (FORMAT PARQUET)
            """,
            [str(output)],
        )
        connection.execute(
            """
            COPY (
                SELECT family, cid, study, direction,
                       count(DISTINCT run) AS runs, count(DISTINCT archive_sample) AS samples,
                       count(DISTINCT biosample) AS biosamples, count(DISTINCT donor) AS donor_labels,
                       count(DISTINCT run) FILTER (WHERE donor IS NULL) AS runs_without_donor,
                       count(DISTINCT donor) FILTER (WHERE donor IN (
                           SELECT other.donor FROM arm_runs other
                           WHERE other.cid = r.cid AND other.study = r.study
                             AND other.direction <> r.direction
                       )) AS donors_in_both_arms,
                       string_agg(DISTINCT project, ', ' ORDER BY project) AS projects,
                       string_agg(DISTINCT library_selection, ', ' ORDER BY library_selection)
                           AS library_selection
                FROM arm_runs r GROUP BY family, cid, study, direction
                ORDER BY family, study, cid, direction
            ) TO ? (FORMAT CSV, DELIMITER '\t', HEADER)
            """,
            [str(audit)],
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path, help="read-only analysis registry catalog")
    parser.add_argument("review", type=Path, help="study review and oriented labels TSV")
    parser.add_argument("archive", type=Path, help="run-level ENA identity and assay crosswalk TSV")
    parser.add_argument("output", type=Path, help="reviewed family Parquet destination")
    parser.add_argument("audit", type=Path, help="arm-level accession and donor audit TSV destination")
    arguments = parser.parse_args()
    build_families(
        arguments.catalog, arguments.review, arguments.archive, arguments.output, arguments.audit
    )


if __name__ == "__main__":
    main()
