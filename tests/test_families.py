import csv

import duckdb
import pytest

from junctionatlas.analysis.families import build_families


@pytest.fixture
def family_inputs(tmp_path):
    catalog = tmp_path / "catalog.duckdb"
    with duckdb.connect(str(catalog)) as connection:
        connection.execute("""
            CREATE TABLE comparisons AS SELECT * FROM (VALUES
                (1, 1, 2, 'SRP1', 'srav3h', 'bulk', 'hypoxia', 'normoxia'),
                (2, 3, 4, 'SRP2', 'srav3h', 'bulk', 'normoxic', 'hypoxic')
            ) c(cid, ga, gb, study, dataset, strategy, label_a, label_b);
            CREATE TABLE members AS SELECT rid, (rid + 1) // 2 AS gid FROM range(1, 9) r(rid);
            CREATE TABLE runs AS
            SELECT rid, 'SRR' || rid AS run, 'SRS' || rid AS sample_id,
                   CASE WHEN rid < 5 THEN 'SRP1' ELSE 'SRP2' END AS study,
                   'srav3h' AS dataset,
                   'donor ' || ((rid + 1) % 2 + 1) AS analysis_donor
            FROM range(1, 9) r(rid);
        """)
    review_rows = [
        (
            "oxygen", "Hypoxia versus normoxia", 1, "SRP1", "false", "related",
            "Study one", "Paired by donor.", "archive/SRP1", "hypoxia", "normoxia",
        ),
        (
            "oxygen", "Hypoxia versus normoxia", 2, "SRP2", "true", "related",
            "Study two", "Different exposure time.", "archive/SRP2", "hypoxic", "normoxic",
        ),
    ]
    archive_rows = [
        (
            f"SRR{i}", f"PRJNA{1 if i < 5 else 2}", f"SRP{1 if i < 5 else 2}",
            f"SAMN{i}", f"SRS{i}", "RNA-Seq", "TRANSCRIPTOMIC", "Homo sapiens", "cDNA", f"GSM{i}",
        )
        for i in range(1, 9)
    ]

    def build():
        review = tmp_path / "review.tsv"
        archive = tmp_path / "archive.tsv"
        with review.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow([
                "family", "label", "cid", "study", "reverse", "review", "context", "details",
                "provenance", "positive_label", "reference_label",
            ])
            writer.writerows(review_rows)
        with archive.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow([
                "run_accession", "study_accession", "secondary_study_accession",
                "sample_accession", "secondary_sample_accession", "library_strategy",
                "library_source", "scientific_name", "library_selection", "sample_alias",
            ])
            writer.writerows(archive_rows)
        result = tmp_path / "families.parquet"
        audit = tmp_path / "arms.tsv"
        build_families(catalog, review, archive, result, audit)
        return result, audit

    return build, review_rows, archive_rows


def test_aligns_direction_and_keeps_donors_local(family_inputs):
    build, _, _ = family_inputs
    result, audit = build()
    with duckdb.connect() as connection:
        rows = connection.execute(
            'SELECT cid, "reverse", positive_label FROM read_parquet(?) ORDER BY cid',
            [str(result)],
        ).fetchall()
        assert rows == [(1, False, "hypoxia"), (2, True, "hypoxic")]
    with audit.open() as handle:
        assert {row["donors_in_both_arms"] for row in csv.DictReader(handle, delimiter="\t")} == {"2"}


@pytest.mark.parametrize(
    ("column", "value", "reason"),
    [
        (1, "PRJNA1", "shared BioProject"),
        (3, "SAMN1", "shared sample or run"),
        (3, "SAMN7", "shared sample or run"),
        (9, "GSM1", "shared sample or run"),
        (5, "ChIP-Seq", "incompatible submitted library"),
    ],
)
def test_rejects_overlapping_or_incompatible_sources(family_inputs, column, value, reason):
    build, _, archive = family_inputs
    changed = list(archive[4])
    changed[column] = value
    archive[4] = changed
    with pytest.raises(ValueError, match=reason):
        build()


def test_requires_reviewed_direction_and_distinct_studies(family_inputs):
    build, review, _ = family_inputs
    original = review[1]
    changed = list(original)
    changed[4] = "false"
    review[1] = changed
    with pytest.raises(ValueError, match="orientation"):
        build()
    review.pop()
    with pytest.raises(ValueError, match="missing study"):
        build()


def test_rejects_mixed_exact_and_related_designs(family_inputs):
    # The ranking's matched-question bonus and divisor apply per family.
    build, review, _ = family_inputs
    changed = list(review[0])
    changed[5] = "exact"
    review[0] = changed
    with pytest.raises(ValueError, match="mixed exact and related"):
        build()
    # Uncertain designs remain visible beside a matched study.
    changed = list(review[1])
    changed[5] = "uncertain"
    review[1] = changed
    build()
