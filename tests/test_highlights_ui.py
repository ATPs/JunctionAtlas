"""Exercise Atlas 2 filters, navigation and detail rendering in Chromium."""

from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest


def test_atlas2_registry_and_evidence():
    playwright = pytest.importorskip("playwright.sync_api")
    assets = (
        Path(__file__).resolve().parents[1]
        / "src/junctionatlas/web/static/junctionatlas"
    )
    meta = dict(
        analysis="atlas2", reference="GENCODE v50", available=True, scope="global"
    )
    trace = dict(
        chrom="chr15",
        lo=101,
        hi=120,
        strand="-",
        symbol="PKM",
        known=False,
        tier="Trace",
        rank_score=23,
        n1=2,
        n4=1,
        reads=12,
        badges="Trace,Long read",
        support_score=11,
        usage_score=2,
        effect_score=0,
        structure_score=10,
        replication_score=0,
    )
    adjusted = dict(
        trace,
        lo=103,
        hi=130,
        tier="Adjusted",
        rank_score=89,
        badges="Differential",
        effect_score=25,
        cid="60",
        site="donor",
        delta=0.08,
        p=0.001,
        adjusted=0.03,
        arm_a="Liver",
        arm_b="Muscle",
    )
    registry = [
        dict(
            cid=str(i),
            study="SRP123" if i < 51 else "SRP456",
            arm_a="Group A",
            arm_b="Group B",
            source="gtex" if i < 51 else "sra",
            method="paired" if i < 51 else "descriptive",
            strategy="gtex" if i < 51 else "bulk",
            results=1,
            tested=25,
            large_effects=12,
            field="disease",
            n_a_units=20,
            n_b_units=30,
            n_matched=19,
        )
        for i in range(61)
    ]
    functional = [
        dict(
            frame_status="compatible",
            frame_genes=[dict(gene_name="PKM", donor_phases=[0], acceptor_phases=[0])],
            long_read_model_count=3,
            long_read_model_ids=["flair-123"],
            conservation_track="phyloP",
            donor_conservation=1.23,
            donor_conservation_bases=6,
        )
    ]
    advanced = dict(
        longitudinal=[
            dict(
                site="donor",
                study="SRP130901",
                n_donors=3,
                slope_per_day=0.01,
                donors=[
                    dict(
                        slope=0.02,
                        n_timepoints=3,
                        visits=[dict(day=3, reads=2, depth=10, usage=0.2)],
                    )
                ],
            )
        ],
        hcc_meta=[
            dict(
                site="acceptor",
                pooled_delta=None,
                sparse_coverage=True,
                status="one_study_with_covered_pairs",
                studies=[dict(study="Reproduced cohort", delta=0.2, n_pairs=5)],
            )
        ],
    )
    seen = []

    def serve(route):
        url = urlsplit(route.request.url)
        if url.path == "/api/highlights/":
            query = {key: val[0] for key, val in parse_qs(url.query).items()}
            seen.append(query)
            result = dict(meta)
            if query["view"] == "registry":
                facets = ("source", "method", "strategy")
                rows = [
                    r
                    for r in registry
                    if all(
                        field not in query or r[field] == query[field]
                        for field in facets
                    )
                    and query.get("q", "").casefold() in r["study"].casefold()
                ]
                limit, n = int(query["limit"]), int(query.get("page", "1"))
                result.update(
                    rows=rows[(n - 1) * limit : n * limit],
                    total=len(rows),
                    page=n,
                    page_size=limit,
                    facets={f: sorted({r[f] for r in registry}) for f in facets},
                )
            elif query["view"] == "comparison":
                result.update(definition=registry[60], rows=[adjusted])
            else:
                result["rows"] = [
                    r
                    for r in (adjusted, trace)
                    if query.get("tier", r["tier"]) == r["tier"]
                ]
            route.fulfill(json=result)
        elif url.path == "/":
            route.fulfill(
                content_type="text/html",
                body="""
                <meta name="viewport" content="width=device-width">
                <link rel="stylesheet" href="/atlas.css"><link rel="stylesheet" href="/highlights.css">
                <main class="ja"><section id="global"></section><section id="detail"></section></main>
            """,
            )
        else:
            name = url.path.rsplit("/", 1)[-1]
            route.fulfill(
                path=assets / name,
                content_type="text/css" if name.endswith(".css") else "text/javascript",
            )

    with playwright.sync_playwright() as driver:
        if not Path(driver.chromium.executable_path).is_file():
            pytest.skip("Playwright Chromium is unavailable")
        browser = driver.chromium.launch()
        page = browser.new_page(viewport={"width": 390, "height": 844})
        page.set_default_timeout(5000)
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.route("https://atlas2.test/**", serve)
        page.goto("https://atlas2.test/")
        page.evaluate(
            """async values => {
            const m = await import('/highlights.js');
            const explorer = m.createGlobalExplorer(document.getElementById('global'), {api:'/api/'});
            window.discover = () => explorer.open('discover', {meta:values.meta});
            const slots = {};
            for (const key of ['overview', 'studies', 'patterns', 'structure', 'protein']) {
                slots[key] = document.createElement('div');
                document.getElementById('detail').append(slots[key]);
            }
            window.detail = () => m.renderEvidenceHighlights(slots,
              {...values.meta, rows:[values.trace], functional:values.functional, ...values.advanced}, {api:'/api/', key:'chr15:101-120:-'});
            explorer.open('comparisons', {meta:values.meta});
        }""",
            dict(meta=meta, trace=trace, functional=functional, advanced=advanced),
        )
        page.get_by_text("Showing 1–50 of 61").wait_for()
        page.get_by_role("button", name="Next →").click()
        page.get_by_text("Showing 51–61 of 61").wait_for()
        export_url = page.get_by_role(
            "link", name="Export this page TSV"
        ).get_attribute("href")
        assert "page=2" in export_url
        page.get_by_label("Method", exact=True).select_option("descriptive")
        page.wait_for_function(
            "document.querySelector('.ja-hl-title-cnt').textContent === '10'"
        )
        assert seen[-1]["method"] == "descriptive" and seen[-1]["page"] == "1"
        with page.expect_response(lambda response: "q=SRP456" in response.url):
            page.get_by_label("Search precomputed comparisons").fill("SRP456")
        page.get_by_role("button", name="Group A vs Group B").first.click()
        page.get_by_text(
            "Adjusted P values use Benjamini–Hochberg within each comparison.",
            exact=False,
        ).wait_for()
        page.evaluate("discover()")
        page.locator("#global").get_by_text("More filters", exact=True).click()
        with page.expect_response(lambda response: "tier=Trace" in response.url):
            page.get_by_label("Evidence tier").select_option("Trace")
        with page.expect_response(lambda response: "order=replication" in response.url):
            page.get_by_label("Order by").select_option("replication")
        page.evaluate("detail()")
        page.get_by_text("23.00 / 100").wait_for()
        assert page.locator(".ja-hl-score-part").count() == 5
        if not page.locator(".ja-hl-functional").first.is_visible():
            page.get_by_text("Long-read, coding frame and conservation evidence").click()
        assert (
            "3 collapsed transcript models"
            in page.locator(".ja-hl-functional").inner_text()
        )
        if not page.locator(".ja-hl-advanced").first.is_visible():
            page.get_by_text("Donor time course and HCC cohorts").click()
        assert (
            "Day 3 (20%, 2/10 reads)"
            in page.locator(".ja-hl-advanced").first.inner_text()
        )
        assert (
            "Pooled effect unavailable"
            in page.locator(".ja-hl-advanced").last.inner_text()
        )
        assert not errors
