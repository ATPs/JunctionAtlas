"""Exercise published highlights against a tiny release and the Django route."""

import csv
from decimal import Decimal
from io import StringIO
import json
from pathlib import Path

import duckdb
import pytest

from fixture_catalog import make_catalog
from junctionatlas import JunctionAtlas, QueryError, Unavailable
from junctionatlas.analysis import serving


def _parquet(db, path, columns, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    db.execute(
        "CREATE OR REPLACE TABLE output AS SELECT "
        + ", ".join(f"? AS {col}" for col in columns),
        [records[0].get(col) for col in columns],
    )
    for record in records[1:]:
        db.execute(
            "INSERT INTO output VALUES (" + ", ".join("?" for _ in columns) + ")",
            [record.get(col) for col in columns],
        )
    db.execute(
        "COPY (SELECT * FROM output ORDER BY ALL) TO ? (FORMAT PARQUET)", [str(path)]
    )


@pytest.fixture(scope="module")
def example(request):
    atlas = JunctionAtlas(make_catalog(request.addfinalizer))
    analyses = Path(atlas.config["catalog"]).parent / "analyses"
    root = analyses / "atlas1"
    web = root / "web"
    junction = dict(chrom="chr1", lo=100, hi=200, strand="-")
    row = dict(
        **junction,
        symbol="ALPHA",
        known=True,
        motif="GT-AG",
        site_class="pair",
        n1=30,
        n2=25,
        n4=20,
        n10=15,
        n20=8,
        reads=500,
        samples=19,
        donors=10,
        studies=6,
        replicated_studies=4,
        rank_score=20.5,
        badges="Differential, Switch",
        site="donor",
        cid=0,
        arm_a="Brain",
        arm_b="Liver",
        delta=Decimal("-0.625"),
        adjusted=0.04,
        peak_label="Brain",
        peak_usage=0.8,
        competitors=3,
    )
    nonlocal_lo = dict(
        row, lo=50, known=False, n4=40, rank_score=10.5, badges="Recurrent", delta=0.1
    )
    rows = [
        row,
        dict(row, strand="+", rank_score=0.5, n4=10, badges="Unannotated"),
        dict(row, hi=250, rank_score=0.6, n4=12, badges="Unannotated"),
        dict(row, hi=2_000_100, rank_score=99.5, n4=99),
        nonlocal_lo,
        # Qualifies as a distal alternative over the same low-coordinate splice site.
        dict(row, hi=1_000_100, n4=5, rank_score=0.4),
    ]
    profile = dict(
        **junction,
        site="donor",
        gid="group-A",
        study="GTEx",
        field="tissue",
        label="Brain",
        eligible=10,
        covered=5,
        detected=8,
        conditional=4,
        reads=50,
        depth=30.0,
        mean=0.5,
        median=0.0,
        q1=0.0,
        q3=0.8,
    )
    extra = dict(
        n_a=6,
        n_b=6,
        usage_a=0.875,
        usage_b=0.25,
        ci_low=-0.80,
        ci_high=-0.28,
        p=0.01,
        method="paired",
        study="GTEx",
    )
    effect = dict(
        **junction,
        **extra,
        site="donor",
        cid=row["cid"],
        arm_a=row["arm_a"],
        arm_b=row["arm_b"],
        delta=row["delta"],
        adjusted=row["adjusted"],
    )
    comparison = dict(
        cid=row["cid"],
        study="GTEx",
        field="tissue",
        method="paired",
        arm_a=row["arm_a"],
        arm_b=row["arm_b"],
        unit="donor",
        design="paired",
        source="gtexv2",
        results=1,
    )
    with atlas._connection() as (db, info):
        source_digests = dict(
            db.execute("SELECT dataset, manifest_sha256 FROM sources").fetchall()
        )
    with duckdb.connect(config={"threads": 2}) as db:
        _parquet(db, web / "region/chr1.parquet", serving.SUMMARY, rows)
        _parquet(
            db,
            web / "region/other.parquet",
            serving.SUMMARY,
            [dict(row, chrom="chrUn_KI270442v1"), dict(row, chrom="chrM")],
        )
        # A row can have supporting evidence without an estimated effect.
        _parquet(
            db,
            web / "discover.parquet",
            serving.SUMMARY,
            [row, dict(nonlocal_lo, delta=None)],
        )
        _parquet(
            db,
            web / "profiles/chr1.parquet",
            serving.PROFILES,
            [profile, dict(profile, strand="+")],
        )
        _parquet(
            db,
            web / "effects/chr1.parquet",
            serving.EFFECTS,
            [effect, dict(effect, hi=201)],
        )
        _parquet(
            db,
            web / "comparison/0.parquet",
            serving.COLUMNS["comparison"],
            [dict(row, **extra)],
        )
        _parquet(
            db,
            root / "comparisons.parquet",
            serving.REGISTRY,
            [
                comparison,
                dict(comparison, cid=1, arm_a="%_literal", results=0),
            ],
        )
    manifest = {k: info[k] for k in ("release", "assembly", "reference", "gtf_sha256")}
    manifest.update(status="PASS", analysis="atlas1", schema=1, sources=source_digests)
    (root / "manifest.json").write_text(json.dumps(manifest))
    (analyses / "current").symlink_to(root.name)
    return atlas, root, manifest


def test_contained_region_and_ranking(example):
    atlas, _, _ = example
    query = dict(view="region", chrom="1", lo=100, hi=250, strand="-")
    result = atlas.highlights(**query)
    assert (
        result["available"]
        and result["analysis"] == "atlas1"
        and result["scope"] == "global"
    )
    assert [(row["lo"], row["hi"]) for row in result["rows"]] == [
        (100, 200),
        (100, 250),
    ]
    assert atlas.highlights(**query, badge="Switch", kind="novel")["rows"] == []
    assert (
        atlas.highlights(**query, badge="Switch", kind="known")["rows"][0]["delta"]
        == -0.625
    )
    assert (
        atlas.highlights("discover", order="support", limit="1")["rows"][0]["lo"] == 50
    )
    assert atlas.highlights("discover", order="effect")["rows"][1]["delta"] is None
    assert atlas.highlights("region", chrom="chr2", lo=1, hi=100)["rows"] == []
    other = atlas.highlights("region", chrom="chrUn_KI270442v1", lo=1, hi=300)["rows"]
    assert [row["chrom"] for row in other] == ["chrUn_KI270442v1"]


def test_detail_and_tsv(example):
    atlas, _, _ = example
    key = "chr1:100-200:-"
    detail = atlas.highlights("detail", key=key)
    assert len(detail["rows"]) == len(detail["profiles"]) == len(detail["effects"]) == 1
    profile = detail["profiles"][0]
    assert (
        profile["eligible"],
        profile["covered"],
        profile["detected"],
        profile["conditional"],
    ) == (10, 5, 8, 4)
    assert profile["median"] == 0.0
    assert detail["effects"][0]["ci_low"] == -0.8
    assert [(row["lo"], row["hi"]) for row in detail["competitors"]] == [
        (50, 200),
        (100, 250),
        (100, 1_000_100),
    ]
    tsv = atlas.export_highlights("profiles", key=key)
    (profile_tsv,) = csv.DictReader(StringIO(tsv), delimiter="\t")
    assert profile_tsv["covered"] == "5"
    assert profile_tsv["analysis"] == "atlas1" and profile_tsv["scope"] == "global"
    assert atlas.highlights("detail", key="chr1:101-201:+")["rows"] == []


def test_comparison_registry(example):
    atlas, _, _ = example
    assert [row["cid"] for row in atlas.highlights("registry", q="brain")["rows"]] == [
        "0"
    ]
    assert [row["cid"] for row in atlas.highlights("registry", q="%_")["rows"]] == ["1"]
    assert atlas.highlights("registry", q="' OR 1=1 --")["rows"] == []
    data = atlas.highlights("comparison", cid="0")
    assert data["definition"]["unit"] == "donor"
    assert data["rows"][0]["usage_b"] == 0.25
    data = atlas.highlights("comparison", cid="1")
    assert data["definition"]["results"] == 0 and data["rows"] == []
    data = atlas.highlights("comparison", cid="missing")
    assert data["definition"] is None and data["rows"] == []


@pytest.mark.parametrize(
    "params",
    [
        dict(view="comparison", cid="../manifest"),
        dict(view="comparison", cid="bad*"),
        dict(view="region", chrom="chr1", lo=1, hi=2_000_001),
        dict(view="region", chrom="../chr1", lo=1, hi=250),
        dict(view="region", chrom="chr1", lo=9, hi=4),
        dict(view="region", chrom="chr1", lo=1, hi=4, strand="?"),
        dict(view="detail", key="chr1:100-200"),
        dict(view="detail", key="chr1:100-200:."),
        dict(view="registry", q="a" * 129),
        dict(view="discover", limit=251),
        dict(view="discover", limit=True),
        dict(order="invalid"),
        dict(badge="Differ"),
        dict(kind="annotated"),
        dict(view="dataset"),
    ],
)
def test_input_bounds(example, params):
    atlas, _, _ = example
    with pytest.raises(QueryError):
        atlas.highlights(**params)


@pytest.mark.parametrize(
    "invalid",
    [
        None,
        dict(status="PENDING"),
        dict(assembly="GRCm39"),
        dict(release="stale"),
        dict(reference="stale"),
        dict(gtf_sha256="stale"),
        dict(schema=True),
        dict(sources={"srav3h": "stale"}),
    ],
)
def test_absent_or_stale_analysis_keeps_reference_queries(example, tmp_path, invalid):
    atlas, _, manifest = example
    catalog = tmp_path / "catalog.duckdb"
    catalog.symlink_to(atlas.config["catalog"])
    another = JunctionAtlas(dict(atlas.config, catalog=str(catalog)))
    if invalid is not None:
        current = tmp_path / "analyses" / "current"
        current.mkdir(parents=True)
        (current / "manifest.json").write_text(json.dumps(dict(manifest, **invalid)))
    empty = another.highlights("detail", key="chr1:100-200:-")
    assert not empty["available"] and empty["rows"] == empty["effects"] == []
    assert another.transcripts("ALPHA")["transcripts"]


def test_mouse_and_corrupt_sidecar(example, tmp_path):
    atlas, _, manifest = example
    mouse = JunctionAtlas(dict(atlas.config, species="mouse"))
    assert not mouse.highlights("discover")["available"]

    catalog = tmp_path / "catalog.duckdb"
    catalog.symlink_to(atlas.config["catalog"])
    current = tmp_path / "analyses" / "current"
    (current / "web").mkdir(parents=True)
    (current / "manifest.json").write_text(json.dumps(manifest))
    (current / "web" / "discover.parquet").write_text("not a Parquet file")
    corrupt = JunctionAtlas(dict(atlas.config, catalog=str(catalog)))
    with pytest.raises(
        Unavailable, match=r"^The precomputed evidence files could not be read\.$"
    ):
        corrupt.highlights()


def test_route_get_json_tsv_and_safe_errors(example, monkeypatch):
    django = pytest.importorskip("django")
    from django.conf import settings
    from django.test import RequestFactory, override_settings
    from django.urls import resolve

    from junctionatlas.web import views

    atlas, _, _ = example
    monkeypatch.setattr(views, "atlas", lambda params: atlas)
    path = "/api/v1/highlights/"
    if not settings.configured:
        settings.configure(DEBUG=False)
        django.setup()
    with override_settings(
        ROOT_URLCONF="junctionatlas.web.urls", DEFAULT_CHARSET="utf-8"
    ):
        match = resolve(path)
        requests = RequestFactory()
        response = match.func(requests.get(path, dict(view="discover", limit=1)))
        assert (
            response.status_code == 200
            and len(json.loads(response.content)["rows"]) == 1
        )
        assert "no-store" in response["Cache-Control"]
        response = match.func(
            requests.get(path, dict(view="effects", key="chr1:100-200:-", format="tsv"))
        )
        assert response.status_code == 200 and response["Content-Type"].startswith(
            "text/tab-separated-values"
        )
        (effect,) = csv.DictReader(StringIO(response.content.decode()), delimiter="\t")
        assert effect["cid"] == "0"
        response = match.func(
            requests.get(path, dict(view="comparison", cid="../private"))
        )
        assert response.status_code == 400 and b"private" not in response.content
        assert match.func(requests.post(path)).status_code == 405
