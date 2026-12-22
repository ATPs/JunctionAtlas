"""Topic membership uses labels only, and each list carries a calibrated chance rate."""

import duckdb
import numpy as np
import pytest

from junctionatlas.analysis import topics

NAMES = {
    "TARDBP": "TARDBP", "TDP43": "TARDBP", "EZH2": "EZH2", "MAX": "MAX", "GMA": "MAG",
    "ROR1": "ROR1", "FUS": "FUS", "YAP": "YAP1",
}


def matched(case, control, n=(4, 4), entries=None):
    rows = [(1, "SRP000100", case, control, *n)]
    return topics.match(rows, topics.vocabulary() if entries is None else entries, NAMES)


@pytest.mark.parametrize(
    "label",
    ["tdp43 knockdown", "siTDP-43", "sirna anti-tdp-43", "TARDBP-human", "tdp-43 ko", "TARDBP -/-"],
)
def test_spellings_of_one_lost_gene(label):
    assert topics.lost_gene(label, NAMES) == "TARDBP"


@pytest.mark.parametrize(
    "label",
    [
        "tdp43(wt)-egfp", "tdp43 overexpression", "rescued tdp-43 ko", "fus and tdp43 knockdown",
        "dmso - sigma #d2438", "drug (anti-ROR1 antibody)", "tdp-43 negative", "control sirna",
    ],
)
def test_labels_that_do_not_state_the_loss_of_one_gene(label):
    assert topics.lost_gene(label, NAMES) is None


def test_gene_names_do_not_depend_on_row_order():
    rows = [("g1", "TRIM28"), ("g2", "TRIM-28"), ("g3", "SIRT1"), ("g4", "RT1")]
    maps = []
    for order in (rows, rows[::-1]):
        c = duckdb.connect()
        c.execute("CREATE TABLE genes(gene_id VARCHAR, symbol VARCHAR)")
        c.execute("CREATE TABLE aliases(gene_id VARCHAR, alias VARCHAR)")
        c.executemany("INSERT INTO genes VALUES (?,?)", order)
        maps.append(topics.gene_names(c))
    assert maps[0] == maps[1] and maps[0]["TRIM28"] == "TRIM28"
    assert topics.lost_gene("SIRT1 knockdown", maps[0]) == "SIRT1"


def test_orientation_follows_the_case_group():
    (up,) = matched("hypoxia", "normoxia")
    (down,) = matched("normoxia", "hypoxia", (5, 9))
    assert (up.topic, up.sign) == ("hypoxia", 1)
    assert (down.sign, down.n_case, down.n_control) == (-1, 9, 5)
    assert matched("siTDP43", "sicontrol")[0].topic == "loss_TARDBP"


@pytest.mark.parametrize(
    ("case", "control"),
    [
        ("no sepsis t0", "control t0"),
        ("tgf-alpha", "unstimulated"),
        ("haemophilus influenzae", "control"),
        ("lps", "lps"),
        ("jq1 + vorinostat", "dmso"),
        ("isoginkgetin", "control sirna"),
        ("hypoxia", "tgf-beta"),
        ("erlotinib", "pbs-1086"),
    ],
)
def test_misleading_labels_are_left_out(case, control):
    assert matched(case, control) == []


def test_small_groups_are_left_out():
    assert matched("hypoxia", "normoxia", (2, 20)) == []


@pytest.mark.parametrize(
    ("title", "other"),
    [
        ("nELAVL HITS-CLIP in Alzheimer's Disease patients", True),
        ("Binding sites [GRO-seq]", True),
        ("Ribosome profiling analysis of Dengue Virus", True),
        ("circNFIB suppresses metastasis", True),
        ("RNA-seq of micro RNAs (miRNAs) in cortex", True),
        ("RNA sequencing data from tissue degradation in DLPFC", True),
        ("miCLIP, RNA-Seq, and Ribo-Seq in MOLM13 cells", False),
        ("Circuitry of the circadian clock", False),
        ("Circulating cells in patients", False),
        (None, False),
    ],
)
def test_titles_that_name_another_assay(title, other):
    assert topics.other_assay(title) is other


def member(study, n, cid=1, topic="x", mismatch=0):
    return topics.Member(topic, "disease", "X", study, cid, 1, "x", "control", n, n, mismatch)


def test_one_comparison_per_study_and_nearby_deposits_count_once():
    chosen = topics.choose(
        [
            member("SRP000100", 3, 1), member("SRP000100", 9, 2), member("SRP000110", 5, 3),
            member("SRP009000", 4, 4), member("ENCODE", 4, 5),
        ]
    )
    assert [(m.study, m.cid) for m in chosen["x"]] == [
        ("ENCODE", 5), ("SRP000100", 2), ("SRP009000", 4)
    ]
    assert topics.choose([member("SRP000100", 3), member("SRP000110", 5)]) == {}


def test_odds_match_direct_enumeration():
    rises = np.array([0.5, 0.8, 0.3])
    changed = np.array([[1, 1, 0], [1, 1, 1], [0, 1, 1]], dtype=bool)
    expected = [0.5, 0.5 * 0.8 * 0.3 + 0.5 * 0.2 * 0.7, 0.8 * 0.3 + 0.2 * 0.7]
    assert topics.agreement_odds(changed, rises) == pytest.approx(expected)
    # Many studies use the mean share of rises, which is exact when all are equal.
    many = np.ones((1, 14), dtype=bool)
    from math import comb

    direct = 2 * sum(comb(14, i) for i in range(3)) / 2**14
    assert topics.agreement_odds(many, np.full(14, 0.5))[0] == pytest.approx(direct)


@pytest.mark.parametrize("rise", [0.5, 0.75])
def test_unrelated_studies_give_almost_no_findings(rise):
    rng = np.random.default_rng(7)
    signs = np.where(rng.random((4000, 4)) < rise, 1, -1)
    noise = signs * rng.uniform(0.1, 0.6, (4000, 4))
    result = topics.score(noise)
    listed = result["same"] & (result["chance"] <= topics.MAX_CHANCE)
    assert listed.sum() <= 5


def test_shared_changes_are_found_at_the_stated_rate():
    rng = np.random.default_rng(11)
    noise = rng.choice([-1, 1], (3000, 4)) * rng.uniform(0.1, 0.4, (3000, 4))
    real = rng.choice([-1, 1], (600, 1)) * rng.uniform(0.3, 0.8, (600, 4))
    result = topics.score(np.vstack([noise, real]))
    listed = result["same"] & (result["chance"] <= topics.MAX_CHANCE)
    truth = np.arange(3600) >= 3000
    assert (listed & truth).sum() >= 590
    assert (listed & ~truth).sum() / listed.sum() <= topics.MAX_CHANCE + 0.05


def test_reviewed_additions_name_an_existing_comparison():
    rows = [
        (1, "SRP000001", "tdp43 knockdown", "control", 3, 3),
        (2, "SRP185789", "tdp-43 negative", "tdp-43 positive", 7, 7),
    ]
    members = topics.add_reviewed(topics.match(rows, [], NAMES), rows)
    assert [(m.study, m.sign, bool(m.review)) for m in members] == [
        ("SRP000001", 1, False), ("SRP185789", 1, True)
    ]


@pytest.fixture
def staged(tmp_path):
    root = tmp_path / "release"
    for folder in ("numeric/chr1", "registry", "web/region"):
        (root / folder).mkdir(parents=True)
    catalog = tmp_path / "catalog.duckdb"
    with duckdb.connect(str(catalog)) as c:
        c.execute("CREATE TABLE genes AS SELECT 'g1' gene_id, 'TARDBP' symbol")
        c.execute("CREATE TABLE aliases AS SELECT 'g1' gene_id, 'TDP-43' alias")
        c.execute("CREATE TABLE studies AS SELECT 'SRP020000' study, 'iCLIP of TDP-43' title")
    studies = [("SRP000100", "sitdp43", "sicontrol"), ("SRP005000", "sicontrol", "sitdp43"),
               ("SRP009000", "sitdp43", "sicontrol"), ("SRP020000", "sitdp43", "sicontrol")]
    c = duckdb.connect()
    c.execute("CREATE TABLE cmp(cid INT, ga INT, gb INT, study VARCHAR, strategy VARCHAR, arm_a VARCHAR, arm_b VARCHAR, n_a_units INT, n_b_units INT)")
    c.executemany("INSERT INTO cmp VALUES (?,?,?,?,'bulk',?,?,3,3)",
                  [(i, 2 * i, 2 * i + 1, *s) for i, s in enumerate(studies)])
    c.execute(f"COPY cmp TO '{root}/comparisons.parquet'")
    c.execute(f"COPY cmp TO '{root}/registry/comparisons.parquet'")
    c.execute(f"COPY (SELECT i::INT rid, i::INT gid FROM range(8) t(i)) TO '{root}/registry/members.parquet'")
    c.execute(f"COPY (SELECT i::INT rid, 's'||i sample_id FROM range(8) t(i)) TO '{root}/registry/runs.parquet'")
    c.execute("""CREATE TABLE eff(jid UINTEGER, site UINTEGER, cid UINTEGER, n_a UINTEGER,
                 n_b UINTEGER, usage_a DOUBLE, usage_b DOUBLE)""")
    # Junction 1 rises with loss, 2 disagrees, 3 has too few samples in one study.
    c.execute("""INSERT INTO eff VALUES (1,1,0,3,3,.9,.1),(1,1,1,3,3,.1,.8),(1,1,2,3,3,.7,.1),
        (2,2,0,3,3,.9,.1),(2,2,1,3,3,.9,.1),(3,3,0,3,3,.9,.1),(3,3,1,3,2,.1,.9),(3,3,2,3,3,.1,.12)""")
    # Agreement is informative only when each study has both rises and falls.
    c.execute("""INSERT INTO eff SELECT i,i,cid,3,3,if(i%2=0,usage_b,usage_a-.01),if(i%2=0,usage_a,usage_b)
        FROM eff, range(4,20) t(i) WHERE jid=1""")
    c.execute(f"COPY eff TO '{root}/numeric/chr1/donor_effects.parquet'")
    c.execute(f"COPY (FROM eff LIMIT 0) TO '{root}/numeric/chr1/acceptor_effects.parquet'")
    c.execute(f"""COPY (SELECT i::UINTEGER jid, 'chr1' chrom, (100*i)::UINTEGER lo, (100*i+50)::UINTEGER hi,
        '+' strand, i<>1 known, 'NPIPA1' symbol FROM range(1,20) t(i)) TO '{root}/numeric/chr1/junctions.parquet'""")
    c.execute(f"COPY (SELECT * EXCLUDE jid FROM '{root}/numeric/chr1/junctions.parquet') TO '{root}/web/region/chr1.parquet'")
    return root, catalog


def test_build_orients_studies_and_writes_three_tables(staged):
    root, catalog = staged
    topics.build(root, catalog, workers=1, threads=1, memory="1GB")
    c = duckdb.connect()
    (topic,) = c.execute(f"SELECT topic, studies, aliases FROM '{root}/web/topics.parquet'").fetchall()
    assert topic == ("loss_TARDBP", 3, "TDP-43")
    signs = c.execute(f"SELECT sign FROM '{root}/web/topic_members.parquet' ORDER BY position").fetchall()
    assert signs == [(1,), (-1,), (1,)]
    found = c.execute(
        f"SELECT lo, rising, agree, opposite, deltas, copies FROM '{root}/web/topic_junctions.parquet' ORDER BY place"
    ).fetchall()
    lo, rising, agree, opposite, deltas, copies = found[0]
    assert (lo, rising, agree, opposite, copies) == (100, True, 3, 0, True)
    # The second study lists its control first, so its change is turned around.
    assert deltas == pytest.approx([0.8, 0.7, 0.6])
    assert {200, 300}.isdisjoint(f[0] for f in found) and len(found) == 17
    assert not list(root.glob("tmp*"))


def test_build_refuses_a_published_release(staged):
    root, catalog = staged
    (root / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="unpublished"):
        topics.build(root, catalog)


def test_diseases_are_left_to_their_own_pages():
    kinds = {entry.kind for entry in topics.vocabulary()}
    assert kinds == {"gene", "treatment", "infection"}
