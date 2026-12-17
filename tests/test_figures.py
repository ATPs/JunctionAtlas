from io import BytesIO
import json
import re
from xml.etree import ElementTree

import pytest

from junctionatlas import figures
from junctionatlas.figures import (
    _Transcript,
    _genomic_scale,
    _options,
    _tracks,
    render_figure,
    render_preview,
)
from junctionatlas.query import QueryError


MODEL = {
    "symbol": "Example",
    "gene_id": "ENSG00000000000.1",
    "chrom": "chr1",
    "strand": "-",
    "lo": 100,
    "hi": 1100,
    "transcripts": [
        {"transcript_id": "ENST00000000001.1", "exons": [[100, 149], [1000, 1100]]},
        {
            "transcript_id": "ENST00000000002.1",
            "exons": [[130, 160], [700, 700], [1000, 1100]],
        },
    ],
}
REF = MODEL["transcripts"][0]["transcript_id"]
OTHER = MODEL["transcripts"][1]["transcript_id"]
SVG = "{http://www.w3.org/2000/svg}"


def test_compression_preserves_overlap_and_one_base_exon():
    exons = [(100, 149), (130, 160), (700, 700), (1000, 1100)]
    compressed = _genomic_scale(exons, 100, 50)
    proportional = _genomic_scale(exons, 100, 0)
    assert compressed.gaps == ((160.5, 699.5), (700.5, 999.5))
    assert compressed.at(699.5) - compressed.at(160.5) == 50
    assert compressed.at(1000) - compressed.at(700) == 51
    assert compressed.at(700.5) - compressed.at(699.5) == 1
    assert compressed.at(1100.5) - compressed.at(999.5) == 101
    assert compressed.at(149.5) - compressed.at(129.5) == 20
    assert proportional.at(1000) - proportional.at(700) == 300
    for coordinate in (100, 149, 160, 700, 1000, 1100):
        assert compressed.genomic(compressed.at(coordinate)) == coordinate
    assert compressed.genomic(compressed.at(160.5) + 1, snap=True) == 160
    assert compressed.genomic(compressed.at(699.5) - 1, snap=True) == 700
    assert compressed.genomic(compressed.at(400)) == pytest.approx(400)


def test_minus_strand_arrows_numbering_and_alternate_intervals():
    exons = {
        item["transcript_id"]: [tuple(exon) for exon in item["exons"]]
        for item in MODEL["transcripts"]
    }
    options = _options({"reference": REF, "exon_numbers": True}, exons)
    scale = _genomic_scale((e for row in exons.values() for e in row), MODEL["lo"], 50)
    boxes, highlights, introns, arrows, numbers, skipped = _tracks(
        {tx: _Transcript(tuple(intervals), None) for tx, intervals in exons.items()},
        set(exons[REF]),
        scale,
        (MODEL["lo"], MODEL["hi"]),
        -1,
        1,
        0.32,
        options,
    )
    assert len(boxes) == 3
    assert [block[0][0] for block in highlights] == [scale.at(129.5), scale.at(699.5)]
    assert boxes[1][0][0] == boxes[2][0][0]
    assert len(introns) == len(arrows) == 3
    assert all(arrow[1][0] < arrow[0][0] for arrow in arrows)
    assert [number for _, _, number in numbers] == ["2", "1", "3", "2", "1"]
    assert not skipped


def test_svg_editable_text_direction_and_color():
    pytest.importorskip("matplotlib")
    settings = {
        "title": 'Isoforms <A> & "B"',
        "reference": REF,
        "highlight_color": "#d50033",
        "max_intron": "50",
    }
    figures = []
    for direction in ("genomic", "transcription"):
        data = render_figure(MODEL, {**settings, "direction": direction}, "svg")
        root = ElementTree.fromstring(data)
        items = list(root.iter(SVG + "text"))
        strings = [node.text for node in items]
        assert strings.index(REF) < strings.index(OTHER)
        assert settings["title"] in strings
        assert any("Shared intronic gaps capped at 50 bp" in text for text in strings)
        assert f"Exon interval absent from {REF}" in strings
        assert b"#d50033" in data
        figures.append(
            {node.text: float(node.attrib["x"]) for node in items if "x" in node.attrib}
        )
    assert figures[0]["100"] < figures[0]["1,100"]
    assert figures[1]["100"] > figures[1]["1,100"]


def test_pdf_and_png_exports():
    pytest.importorskip("matplotlib")
    image = pytest.importorskip("PIL.Image")
    pdf = render_figure(MODEL, {"show_axis": False, "show_labels": False}, "pdf")
    assert pdf.startswith(b"%PDF-") and b"/FontFile2" in pdf
    data = render_figure(MODEL, {"width": 4, "dpi": 150}, "png")
    with image.open(BytesIO(data)) as png:
        assert png.format == "PNG"
        assert png.width == 4 * 150
        assert png.info["dpi"] == pytest.approx((150, 150), abs=0.1)


@pytest.mark.parametrize(
    "settings, message",
    [
        ({"width": "nan"}, "Figure width"),
        ({"reference": "outside"}, "reference transcript"),
        ({"show_axis": "perhaps"}, "Genomic axis"),
        ({"dpi": 200.5}, "PNG resolution"),
        ({"max_intron": 3}, "Intron cap"),
        ({"highlight_color": "red"}, "Highlight color"),
        ({"cds_color": "red"}, "CDS color"),
        ({"title": "Invalid\x00title"}, "single-line figure title"),
        ({"show_cds": "perhaps"}, "Coding sequence"),
        ({"line_width": 0.1}, "Intron line width"),
        ({"start": 120}, "both a zoom start and a zoom end"),
        ({"start": 120.2, "end": 300}, "Zoom start"),
        ({"start": 250, "end": 200}, "within the gene"),
        ({"start": 99, "end": 300}, "within the gene"),
    ],
)
def test_invalid_settings(settings, message):
    with pytest.raises(QueryError, match=message):
        render_figure(MODEL, settings, "svg")


def test_png_has_an_explicit_size_limit():
    pytest.importorskip("matplotlib")
    long_model = {
        **MODEL,
        "transcripts": [
            {"transcript_id": f"ENST{i:011}.1", "exons": [[100, 1100]]}
            for i in range(30)
        ],
    }
    with pytest.raises(QueryError, match="PNG is too large"):
        render_figure(long_model, {"width": 18, "row_height": 1, "dpi": 600}, "png")


def test_long_pdf_uses_multiple_pages(monkeypatch):
    pytest.importorskip("matplotlib")
    monkeypatch.setattr(figures, "_MAX_PDF_TRACK_HEIGHT", 0.30)
    data = render_figure(MODEL, {"reference": REF}, "pdf")
    assert len(re.findall(rb"/Type /Page\b", data)) == 2


def test_zoom_preserves_exon_numbers_and_cds_highlight():
    transcripts = {
        REF: _Transcript(((100, 149), (1000, 1100)), ((120, 130),)),
        OTHER: _Transcript(((100, 150), (1000, 1100)), ((120, 130),)),
        "noncoding": _Transcript(((100, 149),), ()),
        "legacy": _Transcript(((100, 149),), None),
    }
    options = _options({"reference": REF, "exon_numbers": True}, transcripts)
    scale = _genomic_scale(
        (exon for tx in transcripts.values() for exon in tx.exons), MODEL["lo"], 50
    )
    boxes, highlights, introns, _, numbers, _ = _tracks(
        transcripts,
        set(transcripts[REF].exons),
        scale,
        (125, 140),
        -1,
        0.2,
        0.32,
        options,
    )
    assert not introns
    cropped_exon, cropped_cds = highlights
    assert cropped_exon[0][0] == cropped_cds[0][0] == scale.at(124.5)
    assert cropped_exon[1][0] == scale.at(140.5)
    assert cropped_cds[1][0] == scale.at(130.5)

    def height(block):
        return block[3][1] - block[0][1]

    assert height(cropped_cds) == pytest.approx(2 * height(cropped_exon))
    assert height(boxes[2]) == pytest.approx(height(cropped_exon))
    assert height(boxes[3]) == pytest.approx(height(cropped_cds))
    assert [(y > 0, label) for _, y, label in numbers] == [
        (False, "2"),
        (True, "2"),
        (True, "1"),
        (True, "1"),
    ]


def test_zoom_inside_compressed_intron_and_selection_mapping():
    pytest.importorskip("matplotlib")
    opts = {
        "max_intron": 50,
        "start": 200,
        "end": 600,
        "direction": "transcription",
        "line_width": 2.25,
    }
    model = {**MODEL, "assembly": "GRCm39"}
    svg, mapping = render_preview(model, opts)
    assert json.loads(json.dumps(mapping)) == mapping
    assert mapping["reverse"] and 0 < mapping["left"] < mapping["right"] < 1
    assert (mapping["start"], mapping["end"]) == (200, 600)
    assert len(mapping["breakpoints"]) == 2
    assert mapping["breakpoints"][0][0] == 0
    assert mapping["breakpoints"][-1][0] == 1
    points = mapping["breakpoints"]
    assert (points[0][1] + points[1][1]) / 2 == pytest.approx(400)

    for data in (svg, render_figure(model, opts, "svg")):
        texts = [node.text for node in ElementTree.fromstring(data).iter(SVG + "text")]
        assert any("GRCm39" in text and "200–600" in text for text in texts)
        ticks = [
            int(text.replace(",", ""))
            for text in texts
            if text.replace(",", "").isdigit()
        ]
        assert min(ticks) >= 200 and max(ticks) <= 600 and len(ticks) > 2
        assert b"stroke-width: 2.25" in data
        assert b"#365874" not in data

    _, unzoomed = render_preview(MODEL, {"max_intron": 50})
    breaks = unzoomed["breakpoints"]
    assert [coordinate for _, coordinate in breaks[1:-1]] == [
        160.5,
        699.5,
        700.5,
        999.5,
    ]
    fractions = [fraction for fraction, _ in breaks]
    assert fractions == sorted(fractions)
    assert fractions[2] - fractions[1] == pytest.approx(
        50 * (fractions[3] - fractions[2])
    )


def test_cds_legend_and_toggle_apply_to_svg():
    pytest.importorskip("matplotlib")
    model = {
        **MODEL,
        "transcripts": [
            {**MODEL["transcripts"][0], "cds": [[120, 149], [1000, 1040]]},
            {**MODEL["transcripts"][1], "cds": []},
        ],
    }
    palette = {"cds_color": "#00a19d", "exon_color": "#223344", "reference": REF}
    marked = render_figure(model, palette, "svg")
    preview, _ = render_preview(model, palette)
    uniform = render_figure(model, {**palette, "show_cds": False}, "svg")
    for svg in (marked, preview):
        assert b"#00a19d" in svg
        assert b"#223344" in svg
    assert b"#00a19d" not in uniform
    assert b"Thick blocks mark CDS" in marked
    assert b"Thick blocks mark CDS" not in uniform
