"""Regression tests for comparing detection across user-selected run groups."""

from unittest import TestCase

from junctionatlas import Query
from junctionatlas.ranking import detection_delta, rank, sort_rows


def event(lo, a, b, denominators=(4, 8)):
    return dict(
        chrom="chr1",
        lo=lo,
        hi=100,
        strand="+",
        reference="pair",
        tracks=[
            dict(runs=n, fraction=n / total if total else None, median=4 if n else None)
            for n, total in zip((a, b), denominators)
        ],
    )


class ComparisonRankingTests(TestCase):
    def test_either_track_can_qualify_and_primary_counts_stay_primary(self):
        records = [event(1, 1, 1), event(2, 0, 8), event(3, 3, 0), event(4, 4, 8)]
        rows, counts = rank(records, Query("ABC", rank="either", min_runs=2))
        self.assertEqual([r["lo"] for r in rows], [2, 3, 4])
        self.assertEqual(counts["prevalent"], 2)
        self.assertEqual(counts["primary_only"], 1)
        self.assertEqual(counts["comparison_only"], 1)
        self.assertEqual(counts["shared"], 1)
        self.assertEqual([r["lo"] for r in sort_rows(rows, "-delta")], [3, 4, 2])
        self.assertEqual([r["lo"] for r in sort_rows(rows, "delta")], [2, 4, 3])

    def test_empty_denominator_is_never_interpreted_as_zero_detection(self):
        missing = event(1, 0, 8, (0, 8))
        self.assertIsNone(detection_delta(missing))
        for spec in ("delta", "-delta"):
            self.assertEqual(sort_rows([missing, event(2, 0, 8)], spec)[-1], missing)

    def test_swapping_groups_preserves_order_with_unequal_denominators(self):
        records = [event(1, 1, 6), event(2, 2, 0), event(3, 0, 0), event(4, 1, 2)]
        q = Query("ABC", rank="either")
        for _ in range(2):
            self.assertEqual([r["lo"] for r in rank(records, q)[0]], [1, 2, 4])
            for row in records:
                row["tracks"].reverse()
