"""Exercise Atlas 3 ranking and evidence in the complete JunctionAtlas page."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest

from fixture_catalog import make_catalog


def test_atlas3_rankings_and_evidence(request, tmp_path, monkeypatch):
    playwright = pytest.importorskip("playwright.sync_api")
    django = pytest.importorskip("django")
    from django.test import Client, override_settings

    monkeypatch.setenv("DJANGO_SETTINGS_MODULE", "junctionatlas.standalone")
    django.setup()
    config = make_catalog(request.addfinalizer)
    toml = tmp_path / "junctionatlas.toml"
    toml.write_text("\n".join(f"{key} = {json.dumps(value)}" for key, value in config.items()))
    assets = Path(__file__).resolve().parents[1] / "src/junctionatlas/web/static/junctionatlas"
    meta = dict(headline_model="three-per-group-v1",
                analysis="atlas3", reference="GENCODE v50", available=True, scope="global")
    finding = "Three studies detected this junction"
    row = dict(
        chrom="chr1", lo=100, hi=250, strand="-", symbol="ALPHA", known=False,
        motif="CT/GC", n1=8, n4=5, rank_score=64, tier="Supported", reads=39,
        rare_score=73, repeat_score=38, finding=finding, site_class="acceptor",
        rare_study="SRP-A", rare_group="Treated", rare_assay="RNA-seq",
        rare_units=5, rare_detection=0.5,
    )
    memberships = [
        dict(study="SRP-A", cid=0, arm_a="Treated", arm_b="Vehicle", review="exact",
             delta=0.18, ci_low=0.06, ci_high=0.28, n_a=8, n_b=9,
             depth_a=210, depth_b=223, reads_a=83, reads_b=48, zero_a=2, zero_b=3),
        dict(study="SRP-B", delta=-0.12, n_a=7, n_b=10),
        dict(study="SRP-C", delta=0.01, n_a=5, n_b=8),
        dict(study="SRP-D", review="uncertain", delta=None, n_a=0, n_b=1),
    ]
    detail = dict(
        rows=[row],
        findings=[
            dict(kind="replicated", text="There were eligible studies in both directions."),
            dict(kind="abundance", text="Treated samples averaged 5.6 JPM."),
            dict(kind="protein", text="A conditional alignment predicts an amino acid change."),
        ],
        diseases=[
            dict(disease="psoriasis", label="Psoriasis", group="Skin", mean=0.4, covered=2, agree=2, listed=True),
            dict(disease="als", label="ALS", group="Brain", mean=-0.01, covered=2, agree=0, listed=False),
            dict(disease="ms", label="MS", group="Blood", mean=-0.002, covered=2, agree=0, listed=False),
        ],
        organs=dict(site="donor", text="Highest in brain (80–90%), lowest in liver (5%).", organs=[
            dict(organ="Brain", low=0.8, high=0.9, detected=70, eligible=80, tissues=[
                dict(label="Brain - Cortex", mean=0.9, covered=40),
                dict(label="Brain - Amygdala", mean=0.8, covered=20)]),
            dict(organ="Liver", low=0.05, high=0.05, detected=10, eligible=50,
                 tissues=[dict(label="Liver", mean=0.05, covered=40)]),
            dict(organ="Testis", low=0.0, high=0.003, detected=1, eligible=50, tissues=[
                dict(label="Testis - A", mean=0.0, covered=20),
                dict(label="Testis - B", mean=0.003, covered=20)]),
        ]),
        abundance=[
            dict(study="SRP-A", label="Treated", unit="sample", eligible=10, detected=4,
                 mean_jpm=5.6, median_jpm=0, reads=48),
        ],
        abundance_breadth=dict(
            eligible_runs=9, strong_runs=5, strong_studies=3, strong_groups=2,
            run="SRR12", study="SRP-A", dataset="srav3h", peak_jpm=17,
        ),
        families=[
            dict(label="Treated vs vehicle", site="donor", positive=1, negative=1,
                 neutral=1, missing=1, effects=memberships),
        ],
        protein=[
            dict(predictions=[
                dict(
                    transcript_id="ENST000001.1", transcript_name="ALPHA-201",
                    path_source="conditional_reference_path", frame_status="frame_preserved",
                    ref_aa_start=101, alt_aa_start=101, alignment_reference="MCK",
                    alignment_match="| |", alignment_predicted="MVK",
                ),
            ]),
        ],
    )
    seen = []
    too_large = []
    lengths = []

    with (
        override_settings(ALLOWED_HOSTS=["testserver"], JUNCTIONATLAS_CONFIG=str(toml)),
        ThreadPoolExecutor(max_workers=1) as django_thread,
        playwright.sync_playwright() as driver,
    ):
        if not Path(driver.chromium.executable_path).is_file():
            pytest.skip("Playwright Chromium is unavailable")
        client = Client()
        browser = driver.chromium.launch()
        page = browser.new_page(viewport={"width": 1720, "height": 900})
        page.set_default_timeout(7000)
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))

        def serve(route):
            url = urlsplit(route.request.url)
            if url.path == "/api/v1/highlights/":
                query = {key: val[0] for key, val in parse_qs(url.query).items()}
                seen.append(query)
                if query.get("chrom") == "chrM" or query.get("key", "").startswith("chrM:"):
                    # Include inherited splicing fields to verify that the interface
                    # presents only support even when an older catalog is served.
                    payload = {**detail, "rows": [{**row, "chrom": "chrM", "tier": "Split read",
                                                   "badges": "Mitochondrial", "studies": 3}]}
                elif query["view"] == "detail":
                    payload = detail
                elif query["view"] == "comparison":
                    payload = {"rows": [], "definition": memberships[0]}
                elif query["view"] == "registry":
                    payload = {"rows": [], "facets": {}, "total": 0}
                elif query["view"] in ("start", "shortlist"):
                    reasons = [dict(kind="specific", text="Found in 5 of 10 samples of Treated."),
                               dict(kind="protein", text="Predicted protein effect.")]
                    payload = {"rows": [{**row, "reasons": reasons}]}
                elif query["view"] in ("topics", "topic"):
                    index = dict(topic="loss_BETA", kind="gene", label="BETA loss", aliases="B-52",
                                 studies=2, genes=1, junctions=1, novel=1, top_genes=["ALPHA"], top_novel=[])
                    quiet = {**index, "topic": "quiet", "label": "Quiet", "aliases": "",
                             "genes": 0, "junctions": 0, "novel": 0, "top_genes": []}
                    study = dict(study="S1", cid="7", sign=1, case_label="siBETA", control_label="siCtrl",
                                 n_case=3, n_control=3, review="")
                    hit = {**row, "site": "donor", "rising": True, "agree": 1, "opposite": 0, "size": 0.4,
                           "chance": 0.004, "copies": False, "others": 0, "changes": [0.4, None]}
                    unannotated = {**hit, "lo": 300, "hi": 400, "symbol": None, "others": 2}
                    payload = {"rows": [index, quiet]} if query["view"] == "topics" else {
                        "definition": index, "studies": [study, {**study, "study": "S2"}],
                        "rows": [hit, unannotated]}
                elif query["view"] in ("diseases", "disease"):
                    skin = dict(disease="psoriasis", label="Psoriasis", group="Skin", material="tissue",
                                studies=2, n_case=9, n_control=8, genes=1, junctions=1, novel=1,
                                top_genes=["ALPHA"])
                    cells = {**skin, "group": "Keratinocytes", "material": "cells", "genes": 0,
                             "junctions": 0, "novel": 0, "top_genes": []}
                    intergenic = {**skin, "disease": "asthma", "label": "Asthma", "group": "Airway epithelium",
                                  "material": "cells", "genes": 0, "junctions": 1, "novel": 1, "top_genes": []}
                    quiet = {**cells, "disease": "autism", "label": "Autism", "group": "Brain"}
                    study = dict(study="S1", title="Skin biopsies", cid=7, sign=1, case_label="lesion",
                                 control_label="healthy", only=None, n_case=5, n_control=4,
                                 counted="people", note="")
                    second = {**study, "study": "S2", "cid": None, "only": "in", "counted": "samples"}
                    change = dict(change=0.4, n_case=5, n_control=4)
                    hit = {**row, "mean": 0.4, "without_one": 0.4, "agree": 1, "opposite": 0,
                           "covered": 1, "chance": 0.004, "copies": False, "rearranged": False,
                           "others": 0, "gtex": 0.0, "partner": None, "changes": [change, None]}
                    if query["view"] == "diseases":
                        payload = {"rows": [skin, cells, intergenic, quiet]}
                    elif query.get("topic") == "asthma":
                        payload = {
                            "definition": {**intergenic, "groups": [intergenic]}, "studies": [study, second],
                            "left_out": [], "rows": [{**hit, "symbol": None}],
                        }
                    else:
                        chosen = cells if query.get("group") == "Keratinocytes" else skin
                        payload = {
                            "definition": {**chosen, "groups": [skin, cells]}, "studies": [study, second],
                            "left_out": [{**study, "study": "S3", "note": "Same patients as S1"}],
                            "rows": [hit] if chosen is skin else [],
                        }
                elif query["view"] == "discover":
                    if query.get("genes") == "BADGENE":
                        route.fulfill(status=400, json={"error": "Enter up to 200 gene symbols."})
                        return
                    # Known junctions outrank novel ones, as in the real genome-wide list.
                    known = {**row, "lo": 400, "hi": 500, "symbol": "BETA", "known": True}
                    payload = {"rows": [row] if query.get("kind") == "novel" else [known]}
                else:
                    payload = {"rows": [row]}
                route.fulfill(json={**meta, **payload})
            elif url.path == "/api/v1/search/" and too_large:
                route.fulfill(status=400, json={"error": "This selection is too large.", "code": "region_too_large"})
            elif url.path == "/api/v1/flanks/":
                query = parse_qs(url.query)
                assert query["key"] == ["chr1:100-250:-"]
                lengths.append(query["length"][0])
                flank = dict(sequence="ACGT", lo=1, hi=4, exon="annotated", whole_exon=True)
                route.fulfill(json=dict(
                    upstream=flank, downstream={**flank, "sequence": "TTGG", "exon": "not annotated"},
                    join=4, fasta=">x\nACGTTTGG\n", primer3="SEQUENCE_ID=x\n=\n",
                ))
            elif url.path.startswith("/static/junctionatlas/"):
                name = url.path.rsplit("/", 1)[-1]
                route.fulfill(
                    path=assets / name,
                    content_type="text/css" if name.endswith(".css") else "text/javascript",
                )
            else:
                mitochondrial = url.path.startswith("/api/v1/") and "chrM" in url.query
                query = url.query.replace("chrM", "chr1") if mitochondrial else url.query
                response = django_thread.submit(client.get, url.path + "?" + query).result()
                if mitochondrial and response.status_code == 200:
                    route.fulfill(json=json.loads(response.content.replace(b"chr1", b"chrM")))
                    return
                route.fulfill(
                    body=response.content, status=response.status_code,
                    content_type=response.headers["Content-Type"],
                )

        page.route("https://atlas3.test/**", serve)
        page.goto("https://atlas3.test/?q=ALPHA&tab=novel&novel_mode=rare")
        ranked = page.locator("#ja-novel-ranked")
        rank_controls = page.get_by_role("group", name="Candidate source")
        ranked.get_by_role("button", name=finding).wait_for()
        assert ranked.get_by_label("Order by").input_value() == "rare"
        chart = ranked.locator(".ja-junction-figure")
        chart.wait_for()
        assert "donor 250" in chart.text_content()
        assert "50 exonic bp" in ranked.locator(".ja-structure-head").inner_text()
        assert ranked.get_by_label("Evidence tier").is_visible()
        assert ranked.get_by_role("cell", name="73.00").is_visible()
        assert ranked.get_by_text("SRP-A", exact=True).is_visible()
        assert ranked.get_by_text("RNA-seq", exact=True).is_visible()
        assert ranked.get_by_text("5 detected units · 50", exact=False).is_visible()
        assert ranked.get_by_text("Rare score balances", exact=False).is_visible()
        assert any(q.get("order") == "rare" and q.get("kind") == "novel" for q in seen)

        ranked.get_by_label("Order by").select_option("replicated")
        ranked.get_by_role("cell", name="38.00").wait_for()
        export_url = ranked.get_by_role("link", name="Export returned rows TSV").get_attribute("href")
        assert "order=replicated" in export_url and "kind=novel" in export_url
        page.set_viewport_size({"width": 390, "height": 844})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.wait_for_function("""() => {
          const plot = document.querySelector('#ja-novel-ranked .ja-junction-figure');
          if (!plot || plot.viewBox.baseVal.width > 390) return false;
          const [left, right] = [...plot.querySelectorAll('.ja-fig-end')].map(e => e.getBoundingClientRect());
          return left.bottom <= right.top && left.left >= 0 && right.right <= innerWidth;
        }""")
        slider = ranked.get_by_role("slider", name="Scroll columns of novel junctions")
        slider.press("End")
        assert ranked.locator(".ja-table-scroll").evaluate("e => e.scrollLeft > 0")
        page.set_viewport_size({"width": 1720, "height": 900})

        rank_controls.get_by_role("button", name="Live cohort").click()
        live = page.locator("#ja-novel-live")
        live.get_by_role("button", name=finding).wait_for()
        assert rank_controls.get_by_role("button", name="Live cohort").get_attribute("aria-pressed") == "true"
        rank_controls.get_by_role("button", name="All human samples").click()
        assert ranked.get_by_label("Order by").input_value() == "replicated"
        rank_controls.get_by_role("button", name="Live cohort").click()
        live.get_by_label("Snaptron flag").select_option("unannotated")
        live.get_by_role("button", name=finding).click()
        page.locator("#ja-junction-heading").wait_for()
        assert "mode=exact" in page.url and "q=chr1%3A100-250%3A-" in page.url
        assert not page.locator(".ja-locus-banner").is_visible()
        assert not page.locator(".ja-tabs").is_visible()
        assert not page.locator("#ja-observation-controls").is_visible()
        assert "Donor 250" in page.locator(".ja-junction-sites").inner_text()
        nav = page.get_by_role("navigation", name="Junction sections")
        overview = page.locator(".ja-junction-findings")
        overview.get_by_text("Highest in brain (80–90%), lowest in liver (5%).").wait_for()
        assert overview.get_by_text("found in 88% of samples").is_visible()
        assert overview.locator(".ja-organ-track > span").count() == 5
        assert "0–<1%" not in overview.inner_text()
        assert overview.get_by_text("<1%", exact=True).is_visible()
        assert "disease=psoriasis" in overview.get_by_role("link", name="Psoriasis").get_attribute("href")
        assert not overview.get_by_role("link", name="ALS").is_visible()
        overview.get_by_text("2 more with enough reads").click()
        assert overview.get_by_role("link", name="ALS").is_visible()
        assert "−0" not in overview.inner_text()
        assert overview.get_by_role("link", name="MS").is_visible()
        # The primer panel loads on demand and follows the chosen length.
        assert not lengths
        page.get_by_role("button", name="Primer sequence").click()
        primers = page.get_by_role("region", name="Sequence for primers")
        primers.get_by_text("ACGT|TTGG").wait_for()
        assert primers.get_by_text("no annotated exon here", exact=False).is_visible()
        primers.get_by_label("Bases on each side").select_option("60")
        primers.get_by_role("button", name="Copy Primer3 input").wait_for()
        page.wait_for_function("document.querySelector('.ja-flanks select')?.value === '60'")
        assert lengths == ["150", "60"]
        page.get_by_role("button", name="Primer sequence").click()
        assert not primers.is_visible()
        page.get_by_role("link", name="View study estimates").click()
        assert "section=studies" in page.url
        forest = page.locator("#ja-family-evidence")
        assert forest.get_by_role("row").count() == 5
        assert forest.locator(".ja-family-point").count() == 3
        assert forest.locator(".ja-family-interval").count() == 1
        assert forest.get_by_text("Competing reads 127 / 175").is_visible()
        assert forest.get_by_role("cell", name="Insufficient coverage", exact=True).is_visible()
        assert forest.get_by_text("Uncertain design · excluded from ranking").is_visible()
        nav.get_by_role("button", name="Overview").click()
        page.get_by_role("link", name="View group counts").click()
        assert page.get_by_role("cell", name="4 / 10 (40%)").is_visible()
        assert page.get_by_role("link", name="SRR12").is_visible()
        nav.get_by_role("button", name="Overview").click()
        page.get_by_role("link", name="View sequence alignment").click()
        assert page.get_by_role("link", name="ALPHA-201").is_visible()
        assert page.get_by_text("MVK").is_visible()

        page.set_viewport_size({"width": 390, "height": 844})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        assert not page.locator("#ja-form").is_visible()
        page.get_by_role("button", name="New search").click()
        assert page.locator("#ja-form").is_visible()
        page.get_by_role("button", name="Close search").click()
        nav.get_by_role("button", name="Cohorts & runs").click()
        assert page.locator("#ja-observation-controls").is_visible()
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        nav.get_by_role("button", name="Study comparisons").click()
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.reload()
        nav.locator('[aria-current="page"][data-section="studies"]').wait_for()
        if not forest.get_by_role("table").first.is_visible():
            forest.locator("summary").click()
        with page.expect_response(lambda response: "view=comparison&cid=0" in response.url):
            forest.get_by_role("button", name="Treated vs Vehicle").click()
        page.get_by_role("button", name="Return to chr1:100-250:-").click()
        assert "section=studies" in page.url
        page.locator("#ja-junction-heading").wait_for()
        page.goto("https://atlas3.test/?q=ALPHA&tab=novel&novel_mode=rare")
        ranked.get_by_role("button", name=finding).click()
        page.locator("#ja-junction-heading").wait_for()
        page.get_by_role("button", name="Back to ALPHA").click()
        ranked.get_by_role("button", name=finding).wait_for()
        page.locator('[data-tab="highlights"]').click()
        region = page.locator("#ja-highlights-panel")
        region.get_by_label("Order by").select_option("rare")
        region.get_by_role("cell", name="73.00").first.wait_for()
        assert "highlights_order=rare" in page.url
        assert "undefined" not in region.inner_text()
        assert "Too few samples to compare" in region.get_by_label("Evidence badge").text_content()
        with page.expect_response(lambda response: "badge=Switch" in response.url):
            region.get_by_label("Evidence badge").select_option("Switch")

        page.goto("https://atlas3.test/?q=ALPHA&tab=compare&compare=")
        comparison = page.locator("#ja-compare-panel")
        study = comparison.get_by_role("link", name="SRPA")
        study.hover()
        assert "Study A" in comparison.get_by_role("tooltip").inner_text()
        study.press("Escape")
        assert not comparison.get_by_role("tooltip").is_visible()
        comparison.get_by_label("Search rows").fill("Study B")
        assert comparison.locator("tbody tr").count() == 1
        comparison.get_by_label("Eligible ≥").fill("3")
        assert comparison.locator("tbody tr").count() == 0
        comparison.get_by_role("button", name="Reset rows").click()
        comparison.get_by_label("Heatmap column").select_option("1")
        assert "Junction 2" in comparison.locator(".ja-structure").inner_text()
        assert "chr1:100-250:-" in comparison.locator(".ja-junction-figure").get_attribute("aria-label")
        comparison.get_by_label("Detection % ≤").fill("0")
        assert "0 with detection at column 2" in comparison.locator(".ja-heat-summary").inner_text()
        comparison.get_by_label("Detected ≥").fill("1")
        assert comparison.locator("tbody tr").count() == 0

        page.goto("https://atlas3.test/?tab=discover&discover_order=replicated")
        hub = page.locator("#ja-atlas-hub")
        hub.get_by_role("cell", name="38.00").first.wait_for()
        hub.get_by_label("Order by").select_option("rare")
        hub.get_by_role("cell", name="73.00").first.wait_for()
        assert "discover_order=rare" in page.url
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")

        assert hub.get_by_text("RNA-seq", exact=True).first.is_visible()

        # The default view ranks each class separately and keeps its filters in the URL.
        page.goto("https://atlas3.test/?tab=discover")
        hub.get_by_role("button", name="Split (1 known · 1 novel)").wait_for()
        assert hub.get_by_label("Evidence tier").is_visible()
        hub.get_by_label("Evidence tier").select_option("Supported")
        page.wait_for_url("**discover_tier=Supported**")
        hub.get_by_role("button", name="Novel only").click()
        page.wait_for_url("**discover_kind=novel**")
        page.reload()
        hub.get_by_text("1 shown of 1 returned").wait_for()
        assert hub.get_by_role("button", name="Novel only").get_attribute("aria-pressed") == "true"
        assert hub.get_by_label("Evidence tier").is_visible()
        assert hub.get_by_label("Evidence tier").input_value() == "Supported"
        assert seen[-1]["kind"] == "novel" and seen[-1]["tier"] == "Supported"
        page.go_back()
        hub.get_by_role("button", name="Split (1 known · 1 novel)").wait_for()
        # Genome-wide filters are sent to the server and kept in the link.
        hub.get_by_label("Tissue or disease").fill("retina")
        hub.get_by_label("Samples per group").fill("10")
        hub.get_by_role("button", name="Search genome").click()
        page.wait_for_url("**discover_group=retina&discover_min_group=10**")
        page.reload()
        hub.get_by_role("button", name="Split (1 known · 1 novel)").wait_for()
        assert hub.get_by_label("Tissue or disease").input_value() == "retina"
        assert (seen[-1]["group"], seen[-1]["min_group"]) == ("retina", "10")
        hub.get_by_role("button", name="Clear", exact=True).click()
        page.wait_for_function("!location.search.includes('discover_group')")
        hub.get_by_role("button", name="Split (1 known · 1 novel)").wait_for()
        hub.get_by_label("Genes").fill("BADGENE")
        hub.get_by_role("button", name="Search genome").click()
        hub.get_by_text("Enter up to 200 gene symbols.").wait_for()
        assert hub.get_by_label("Genes").is_visible()
        hub.get_by_role("button", name="Clear", exact=True).click()
        hub.get_by_role("button", name="Split (1 known · 1 novel)").wait_for()
        hub.get_by_label("Filter loaded rows").fill("GAMMA")
        hub.get_by_role("button", name="Search GAMMA as a gene").wait_for()

        # The start page offers three ways in and hides the results of earlier searches.
        page.goto("https://atlas3.test/?assembly=GRCh38")
        home = page.locator("#ja-home")
        home.get_by_role("heading", name="A tissue, disease or treatment").wait_for()
        assert not page.locator("#ja-results").is_visible()
        with page.expect_response(lambda response: "view=registry" in response.url and "q=heart" in response.url):
            home.get_by_label("Tissue, disease, treatment or study").fill("heart")
            home.get_by_role("button", name="Search").click()
        assert "comparison_search=heart" in page.url and not home.is_visible()
        page.go_back()
        home.get_by_role("heading", name="A gene").wait_for()
        assert not hub.is_visible()

        # A word that names a topic opens it, whatever the punctuation.
        home.get_by_label("Tissue, disease, treatment or study").fill("b52")
        home.get_by_role("button", name="Search").click()
        topics = page.locator("#ja-shortlist")
        topics.get_by_role("link", name="BETA loss").click()
        page.wait_for_url("**topic=loss_BETA**")
        topics.get_by_text("1 gene has a junction that changes the same way across 2 studies", exact=False).wait_for()
        assert "more in null" not in topics.inner_text()
        assert topics.locator(".ja-topic-cell").all_inner_texts() == ["+40", "·", "+40", "·"]
        topics.get_by_role("button", name="Novel", exact=True).click()
        page.wait_for_url("**topic_kind=novel**")
        assert "view=topic&" in topics.get_by_role("link", name="TSV").get_attribute("href")
        topics.get_by_role("button", name="← All topics").click()
        topics.get_by_text("1 topic has no junction that repeats beyond chance").wait_for()
        topics.get_by_label("Filter topics").fill("---")
        topics.get_by_text("No topic matches “---”.").wait_for()
        assert not topics.get_by_role("link", name="BETA loss").is_visible()

        # A disease name opens its page, where tissues stay apart and gaps are explained.
        page.goto("https://atlas3.test/?assembly=GRCh38")
        home.get_by_label("Tissue, disease, treatment or study").fill("psoriasis")
        home.get_by_role("button", name="Search").click()
        page.wait_for_url("**disease=psoriasis**")
        topics.get_by_text("1 gene has a junction that changes in the same direction across 2 studies", exact=False).wait_for()
        assert topics.locator(".ja-topic-cell").all_inner_texts() == ["+40", "·"]
        assert topics.get_by_text("Only samples labeled “in”").is_visible()
        assert topics.get_by_role("button", name="All changes in this study →").count() == 1
        topics.get_by_label("Rare in healthy tissue").check()
        page.wait_for_url("**rare=yes**")
        assert (seen[-1]["view"], seen[-1]["topic"], seen[-1]["rare"]) == ("disease", "psoriasis", "yes")
        assert "view=disease&" in topics.get_by_role("link", name="TSV").get_attribute("href")
        page.get_by_role("button", name="Diseases", exact=True).wait_for()
        topics.get_by_role("button", name="Keratinocytes").click()
        topics.get_by_text("no junction changes in the same direction", exact=False).wait_for()
        assert seen[-1]["group"] == "Keratinocytes"
        topics.get_by_role("button", name="← All diseases").click()
        topics.get_by_text("1 disease without a change that repeats beyond chance").wait_for()
        # A disease with only intergenic junctions still shows its table, filters and TSV link.
        topics.get_by_role("link", name="Asthma").click()
        page.wait_for_url("**disease=asthma**")
        topics.get_by_text("1 junction changes in the same direction across 2 studies, outside annotated genes.", exact=False).wait_for()
        assert topics.get_by_role("link", name="TSV").is_visible()
        assert topics.locator(".ja-topic-cell").all_inner_texts() == ["+40", "·"]
        topics.get_by_role("button", name="← All diseases").click()
        topics.get_by_label("Filter diseases").fill("---")
        topics.get_by_text("No disease page matches “---”.").wait_for()
        assert not topics.get_by_role("link", name="Psoriasis").is_visible()

        # The filter also finds genes, and always leads on to topics and comparisons.
        topics.get_by_label("Filter diseases").fill("alpha")
        topics.get_by_role("button", name="Search topics and comparisons for “alpha” →").wait_for()
        assert topics.get_by_role("link", name="Psoriasis").is_visible()
        page.goto("https://atlas3.test/?assembly=GRCh38")
        home.get_by_label("Tissue, disease, treatment or study").fill("alpha")
        home.get_by_role("button", name="Search").click()
        page.wait_for_url("**topic_search=alpha**")
        page.goto("https://atlas3.test/?assembly=GRCh38")

        # Pasted coordinates open the junction, or the interval when no junction matches.
        page.locator('[name="q"]').fill("1 100 250 -")
        page.get_by_role("button", name="Explore").click()
        page.wait_for_url("**q=chr1%3A100-250%3A-**")
        assert not home.is_visible()
        page.goto("https://atlas3.test/?q=chr1 90 260")
        page.get_by_text("No junction has exactly these ends", exact=False).wait_for()
        assert "mode=contained" in page.url

        # Gene pages lead with reasons, and each one opens its junction.
        page.goto("https://atlas3.test/?q=ALPHA")
        start = page.locator("#ja-start")
        start.get_by_text("Found in 5 of 10 samples of Treated.").wait_for()
        assert start.get_by_text("Protein effect", exact=True).is_visible()
        assert not page.locator("#ja-locus-highlights").is_visible()
        start.get_by_role("button", name="100–250 (-)").click()
        page.locator("#ja-junction-heading").wait_for()

        # Saved junctions survive a reload, and a link shows them without saving them.
        star = page.locator('#ja-evidence [data-star="chr1:100-250:-"]')
        star.click()
        assert star.get_attribute("aria-pressed") == "true"
        page.reload()
        page.get_by_role("link", name="Shortlist (1)").click()
        saved = page.locator("#ja-shortlist")
        saved.get_by_text("Found in 5 of 10 samples of Treated.").wait_for()
        assert "view=shortlist" in saved.get_by_role("link", name="TSV").get_attribute("href")
        saved.locator("[data-star]").click()
        assert not page.get_by_role("link", name="Shortlist (").is_visible()
        page.reload()
        saved.get_by_text("No junctions saved yet", exact=False).wait_for()
        page.goto("https://atlas3.test/?tab=shortlist&keys=chr1:100-250:-")
        saved.get_by_role("heading", name="Shared shortlist").wait_for()
        assert not page.get_by_role("link", name="Shortlist (").is_visible()

        # A gene too large for a live query still opens its precomputed junctions.
        too_large.append(True)
        page.goto("https://atlas3.test/?q=ALPHA")
        page.get_by_text("ALPHA is too large for a live cohort query", exact=False).wait_for()
        region.get_by_role("button", name=finding).first.wait_for()
        page.locator("#ja-start-large").get_by_text("Found in 5 of 10", exact=False).wait_for()
        assert page.locator('[data-tab="transcripts"]').is_enabled()
        assert not page.locator('[data-tab="overview"]').is_enabled()
        too_large.clear()

        # Absent parts of the findings summary must not print as text.
        page.goto("https://atlas3.test/?mode=exact&q=chr1:100-250:-")
        page.locator('[data-finding="replicated"]').wait_for()
        row["known"] = True
        page.reload()
        page.locator('[data-finding="replicated"]').wait_for()
        assert "null" not in page.locator(".ja-junction-findings").inner_text()
        row["known"] = False

        detail["effects"] = [dict(
            cid="17", study="Test study", arm_a="Muscle", arm_b="Blood",
            site="acceptor", method="paired", unit="donor", n_a=45, n_b=45,
            usage_a=0.1, usage_b=0.8, delta=-0.7, adjusted=0.0002,
        )]
        detail["findings"] = [dict(kind="differential", text="Comparison", cid="17", site="acceptor")]
        page.goto("https://atlas3.test/?mode=exact&q=chr1:100-250:-")
        lead = page.locator('[data-finding="differential"]')
        lead.get_by_text("Lower acceptor usage in Muscle than Blood").wait_for()
        assert "−70.0 pp" in lead.inner_text()
        assert "Benjamini" in page.locator(".ja-junction-finding-limit").inner_text()
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        lead.get_by_role("link", name="View study comparison").click()
        assert "section=studies#ja-study-effects" in page.url
        page.reload()
        page.locator("#ja-study-effects").wait_for()
        page.get_by_text("Tabular comparison effects", exact=False).click()
        assert page.get_by_role("table", name="Comparison effects").is_visible()

        page.goto("https://atlas3.test/?q=chrM%3A50-400&mode=contained&compare=gtex&tab=overview")
        page.get_by_role("heading", name="Mitochondrial split-read landscape").wait_for()
        assert page.locator("#ja-mitochondrial").is_visible()
        assert not page.locator('[data-tab="novel"]').is_visible()
        assert not page.locator("#ja-lg-outside").is_visible()
        page.get_by_role("button", name="View global support").click()
        split = page.locator("#ja-highlights-panel")
        split.get_by_role("heading", name="Precomputed mitochondrial split reads").wait_for()
        assert split.get_by_role("columnheader", name="Records ≥4 reads").is_visible()
        assert not split.get_by_text("73.00").is_visible()
        split.get_by_role("button", name="100–250 (-)").click()
        evidence = page.locator("#ja-evidence")
        evidence.get_by_role("heading", name="Precomputed mitochondrial split reads").wait_for()
        assert not evidence.get_by_text("Splice-site usage", exact=False).is_visible()
        assert not evidence.get_by_role("link", name="Isoform check", exact=False).is_visible()
        assert not evidence.get_by_text("Donor 250", exact=False).is_visible()
        assert nav.get_by_role("button").count() == 2
        evidence.get_by_role("button", name="Compare groups").click()
        comparison = page.locator("#ja-compare-panel")
        comparison.get_by_role("heading", name="Split-read heatmap").wait_for()
        assert not comparison.get_by_text("Splice-site usage", exact=False).is_visible()
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")

        meta["analysis"] = "atlas2"
        seen.clear()
        page.goto("https://atlas3.test/?q=ALPHA&tab=novel&novel_mode=rare")
        live.get_by_role("button", name="100–250 (-)", exact=True).wait_for()
        assert not rank_controls.is_visible()
        assert not page.locator("#ja-mitochondrial").is_visible()
        assert page.locator('[data-tab="novel"]').is_visible()
        assert all(q["view"] != "keys" for q in seen)
        assert not errors
