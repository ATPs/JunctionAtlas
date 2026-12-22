"""Healthy organs: enough reads, the informative splice site, and a sentence that fits the numbers."""

import duckdb
import pytest

from junctionatlas.analysis import organs, serving

ROWS = [
    # The donor site barely differs, so the acceptor site is shown.
    (100, "donor", "GTEx", "tissue", "Liver", 50, 40, 45, 0.98),
    (100, "donor", "GTEx", "tissue", "Brain - Cortex", 50, 40, 45, 0.99),
    (100, "acceptor", "GTEx", "tissue", "Liver", 50, 40, 10, 0.05),
    (100, "acceptor", "GTEx", "tissue", "Brain - Cortex", 50, 40, 45, 0.90),
    (100, "acceptor", "GTEx", "tissue", "Brain - Amygdala", 30, 20, 25, 0.80),
    (100, "acceptor", "GTEx", "tissue", "Whole Blood", 50, 9, 9, 1.0),
    (100, "acceptor", "GTEx", "tissue", "Cells - Cultured fibroblasts", 50, 50, 50, 1.0),
    (100, "acceptor", "SRP1", "tissue", "liver", 50, 50, 50, 1.0),
    (200, "donor", "GTEx", "tissue", "Lung", 50, 9, 9, 0.5),
    (300, "donor", "GTEx", "tissue", "Lung", 50, 50, 3, 0.004),
    (300, "donor", "GTEx", "tissue", "Skin - Sun Exposed (Lower leg)", 50, 50, 3, 0.002),
]


@pytest.fixture
def web(tmp_path):
    (tmp_path / "profiles").mkdir()
    values = ",".join(f"('chr1',{r[0]},900,'+',{str(r[1:])[1:-1]})" for r in ROWS)
    duckdb.connect().execute(f"""COPY (SELECT * FROM (VALUES {values}) t(chrom,lo,hi,strand,site,study,
        field,label,eligible,covered,detected,mean)) TO '{tmp_path}/profiles/chr1.parquet'""")
    return tmp_path


def load(web, lo):
    return organs.junction(duckdb.connect(), web, "chr1.parquet", ("chr1", lo, 900, "+"), serving._rows)


def test_tissues_are_grouped_at_the_site_that_differs(web):
    data = load(web, 100)
    assert data["site"] == "acceptor"
    assert [(o["organ"], round(float(o["low"]), 2), round(float(o["high"]), 2)) for o in data["organs"]] == [
        ("Brain", 0.8, 0.9), ("Liver", 0.05, 0.05),
    ]
    assert (data["organs"][0]["detected"], data["organs"][0]["eligible"]) == (70, 80)
    assert data["text"] == "Highest in brain (80–90%), lowest in liver (5%)."


def test_too_few_reads_give_no_panel(web):
    assert load(web, 200) is None
    assert load(web, 999) is None
    assert organs.junction(None, web, "chr2.parquet", ("chr2", 1, 2, "+"), None) is None


def test_traces_are_not_ranked(web):
    assert load(web, 300)["text"] == "Below 1% in all 2 organs with enough reads."


def test_organ_names_read_as_plain_words():
    names = ["Whole Blood", "Adrenal Gland", "Skin - Sun Exposed (Lower leg)", "Muscle - Skeletal"]
    assert [organs._organ(n) for n in names] == ["Blood", "Adrenal gland", "Skin", "Skeletal muscle"]


@pytest.mark.parametrize("ranges, text", [
    ([(0.5, 0.55), (0.48, 0.5)], "Within 10 points in all 2 organs with enough reads: 48–55%."),
    ([(0.1, 0.9), (0.4, 0.5)], "Varies most within a: 10–90%."),
    ([(0.4, 0.5)], "Only a has enough reads: 40–50%."),
])
def test_sentence_fits_the_spread(ranges, text):
    rows = [dict(organ=chr(97 + i), low=low, high=high) for i, (low, high) in enumerate(ranges)]
    assert organs.describe(rows) == text
