"""Check the reasons behind the Start here list."""

import os

import duckdb
import pytest

from junctionatlas import JunctionAtlas
from junctionatlas.analysis import serving, start

COLUMNS = serving.UPDATED_COLUMNS["start"]
TYPES = {
    **dict.fromkeys(("chrom", "strand", "symbol", "badges", "method", "study", "site"), "varchar"),
    **dict.fromkeys(("arm_a", "arm_b", "finding", "rare_group", "rare_study"), "varchar"),
    "known": "boolean",
    **dict.fromkeys(("lo", "hi", "n_a", "n_b", "rare_units", "replicated_studies"), "integer"),
}


def pick(tmp_path, *records):
    path = tmp_path / "chr1.parquet"
    c = duckdb.connect()
    c.execute(
        "create table t (" + ",".join(f'"{n}" {TYPES.get(n, "double")}' for n in COLUMNS) + ")"
    )
    for i, record in enumerate(records):
        row = {
            **dict(chrom="chr1", lo=100 + i, hi=900, strand="+", known=False, badges="",
                   finding="", rank_score=50 - i, replicated_studies=0, repeat_score=0),
            **record,
        }
        c.execute(
            "insert into t values (" + ",".join("?" * len(COLUMNS)) + ")",
            [row.get(n) for n in COLUMNS],
        )
    c.execute(f"copy t to '{path}' (format parquet)")
    return start.load(c, path, COLUMNS, "chrom=?", ["chr1"], serving._rows)


OBSERVED = dict(
    method="descriptive", site="donor", study="SRP1", arm_a="knockdown",
    arm_b="control", delta=0.7, n_a=7, n_b=7,
)


def test_single_samples_are_not_a_reason(tmp_path):
    assert pick(tmp_path, dict(OBSERVED, delta=1.0, n_a=1, n_b=1)) == []
    (row,) = pick(tmp_path, OBSERVED)
    assert row["reasons"] == [dict(
        kind="observed",
        text="Used 70 points more in knockdown than in control (SRP1, 7 vs 7 samples). "
        "Not statistically tested.",
    )]


def test_each_reason_gets_a_turn(tmp_path):
    # Ten recurrent junctions with higher scores cannot crowd out the one difference.
    recurrent = [dict(replicated_studies=9, rank_score=90 - i) for i in range(10)]
    rows = pick(tmp_path, *recurrent, dict(OBSERVED, rank_score=1.0))
    assert len(rows) == start.PER_CLASS
    assert rows[0]["reasons"][0]["kind"] == "observed"
    assert {r["reasons"][0]["kind"] for r in rows[1:]} == {"recurrent"}
    assert rows[1]["reasons"][0]["text"] == "Found in at least two samples in each of 9 studies."


def test_classes_have_separate_lists_and_ranks(tmp_path):
    known = [dict(OBSERVED, known=True, delta=-0.9) for _ in range(9)]
    rows = pick(tmp_path, *known, OBSERVED)
    assert [r["known"] for r in rows] == [True] * start.PER_CLASS + [False]
    assert "90 points less" in rows[0]["reasons"][0]["text"]


def test_reason_text(tmp_path):
    rows = pick(
        tmp_path,
        dict(method="paired", adjusted=0.0, delta=-0.5, n_a=43, n_b=43, site="cassette",
             arm_a="Muscle", arm_b="Blood", study="GTEx"),
        dict(rare_units=8, rare_detection=0.8, rare_specificity=0.6, rare_score=30,
             rare_group="glioma", rare_study="SRP2"),
        dict(repeat_score=40, finding="Related · Drug · low dose versus control · 2/3 donor decreases"),
        dict(repeat_score=30, finding="Matched · Tumor versus normal · 1/2 donor increases"),
        dict(finding="Predicted frameshift", badges="Hotspot,Long read"),
    )
    text = {reason["kind"]: reason["text"] for row in rows for reason in row["reasons"]}
    assert text == dict(
        tested="Exon included 50 points less in Muscle than in Blood (GTEx, 43 matched pairs). "
        "Adjusted P below 1e-300.",
        specific="Found in 8 of 10 samples of glioma (SRP2), and less often in a comparison group.",
        repeated="Used less in 2 of 3 studies of Drug · low dose versus control. "
        "The study settings differ.",
        long_read="Present in GTEx long-read transcripts.",
        protein="Predicted protein effect: frameshift, if the rest of the transcript is unchanged.",
    )


def test_named_junctions_keep_their_order(tmp_path):
    pick(tmp_path, OBSERVED, dict(replicated_studies=1), dict(OBSERVED, delta=0.1))
    seen = []

    def read(*args):
        seen.append(args)
        return serving._rows(*args)

    items = [
        dict(chrom=chrom, lo=lo, hi=900, strand="+")
        for chrom, lo in (("chr1", 101), ("chr7", 5), ("chr1", 100), ("chr1", 100), ("chr1", 999))
    ]
    rows = start.load_keys(
        duckdb.connect(), tmp_path, serving._partition, COLUMNS, items, read
    )
    assert [row["lo"] for row in rows] == [101, 100]
    assert [[r["kind"] for r in row["reasons"]] for row in rows] == [[], ["observed"]]
    assert len(seen) == 1  # One read for each chromosome that has a file.


@pytest.mark.skipif(
    not os.environ.get("JA_SNAPSHOT_TEST_CONFIG"), reason="requires a release catalog"
)
@pytest.mark.parametrize(
    "gene,junctions",
    [
        # Published disease junctions. The default score ranks several of them low.
        ("UNC13A", {(17641557, 17642413), (17642542, 17642844)}),
        ("STMN2", {(79611215, 79616821)}),
        ("MET", {(116771655, 116774880)}),
        ("EGFR", {(55019366, 55155829)}),
        ("PKM", {(72202621, 72206727), (72203189, 72206727)}),
    ],
)
def test_published_junctions_are_listed(gene, junctions):
    atlas = JunctionAtlas.from_config(os.environ["JA_SNAPSHOT_TEST_CONFIG"])
    g = atlas.transcripts(gene)
    rows = atlas.highlights(
        "start", chrom=g["chrom"], lo=g["lo"], hi=g["hi"], strand=g["strand"]
    )["rows"]
    assert junctions <= {(r["lo"], r["hi"]) for r in rows}
    assert len(rows) <= 2 * start.PER_CLASS and all(r["reasons"] for r in rows)


@pytest.mark.skipif(
    not os.environ.get("JA_SNAPSHOT_TEST_CONFIG"), reason="requires a release catalog"
)
def test_shortlist_spans_chromosomes():
    atlas = JunctionAtlas.from_config(os.environ["JA_SNAPSHOT_TEST_CONFIG"])
    keys = ["chr19:17641557-17642413:-", "chr8:79611215-79616821:+"]
    rows = atlas.highlights("shortlist", keys="|".join(keys))["rows"]
    assert [r["symbol"] for r in rows] == ["UNC13A", "STMN2"]
    assert "tdp-43 negative" in rows[0]["reasons"][0]["text"]
    assert "UNC13A" in atlas.export_highlights("shortlist", keys=keys[0])
