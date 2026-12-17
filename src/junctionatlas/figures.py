"""Publication figures for aligned, 1-based inclusive transcript structures."""

from bisect import bisect_right
from dataclasses import dataclass
from io import BytesIO
import re
from threading import Lock

from .query import QueryError


# Matplotlib's font caches and rcParams are process-wide.
_RENDER_LOCK = Lock()
_FONTS = {"sans": "DejaVu Sans", "serif": "DejaVu Serif", "mono": "DejaVu Sans Mono"}
_FALLBACK_FONTS = {"sans": "sans-serif", "serif": "serif", "mono": "monospace"}
_INK = "#19252d"
_MUTED = "#505d66"
_MAX_PIXELS = 32_000_000
_MAX_PIXEL_SIDE = 32_000
# PDF viewers may reject pages greater than 200 inches.
_MAX_PDF_TRACK_HEIGHT = 190


@dataclass(frozen=True)
class _Options:
    scale: str = "compressed"
    direction: str = "genomic"
    reference: str = ""
    show_labels: bool = True
    show_axis: bool = True
    show_arrows: bool = True
    show_cds: bool = True
    exon_numbers: bool = False
    line_width: float = 0.75
    width: float = 8.5
    row_height: float = 0.28
    font_size: float = 9
    font: str = "sans"
    exon_color: str = "#365874"
    cds_color: str | None = None
    highlight_color: str = "#bd4d26"
    intron_color: str = "#77828e"
    title: str = ""
    dpi: int = 300
    max_intron: int = 500
    start: int | None = None
    end: int | None = None


@dataclass(frozen=True)
class _Transcript:
    exons: tuple
    cds: tuple | None


def _options(settings, transcript_ids):
    defaults = _Options()

    def choice(key, label, choices):
        value = settings.get(key, getattr(defaults, key))
        if value not in choices:
            raise QueryError(f"{label} must be {' or '.join(choices)}.")
        return value

    def flag(key, label):
        value = settings.get(key, getattr(defaults, key))
        if isinstance(value, bool):
            return value
        if isinstance(value, (int, str)):
            token = str(value).strip().lower()
            if token in ("1", "true", "on", "yes"):
                return True
            if token in ("0", "false", "off", "no", ""):
                return False
        raise QueryError(f"{label} must be on or off.")

    def number(key, label, low, high, unit, *, integer=False):
        raw = settings.get(key, getattr(defaults, key))
        try:
            value = float(raw) if not isinstance(raw, bool) else float("nan")
        except (OverflowError, ValueError, TypeError):
            value = float("nan")
        if not low <= value <= high or (integer and not value.is_integer()):
            raise QueryError(f"{label} must be between {low:g} and {high:g} {unit}.")
        return int(value) if integer else value

    def color(key, label):
        value = settings.get(key, getattr(defaults, key))
        if not isinstance(value, str) or not re.fullmatch(
            r"#[\da-fA-F]{6}", value, re.ASCII
        ):
            raise QueryError(f"{label} must use a six-digit hex color such as #365874.")
        return value

    reference = settings.get("reference", defaults.reference)
    if not isinstance(reference, str) or (
        reference and reference not in transcript_ids
    ):
        raise QueryError("Choose a reference transcript included in the figure.")
    title = settings.get("title", defaults.title)
    if (
        not isinstance(title, str)
        or len(title) > 120
        or re.search(r"[\x00-\x1f\x7f-\x9f\ud800-\udfff\ufffe\uffff]", title)
    ):
        raise QueryError("Enter a single-line figure title of up to 120 characters.")
    start, end = settings.get("start"), settings.get("end")
    if start in (None, "") and end in (None, ""):
        start = end = None
    elif start in (None, "") or end in (None, ""):
        raise QueryError("Enter both a zoom start and a zoom end.")
    else:
        start = number("start", "Zoom start", 1, 4294967295, "bp", integer=True)
        end = number("end", "Zoom end", 1, 4294967295, "bp", integer=True)
    return _Options(
        scale=choice("scale", "Scale", ("compressed", "proportional")),
        direction=choice("direction", "Direction", ("genomic", "transcription")),
        reference=reference,
        show_labels=flag("show_labels", "Transcript labels"),
        show_axis=flag("show_axis", "Genomic axis"),
        show_arrows=flag("show_arrows", "Strand arrows"),
        show_cds=flag("show_cds", "Coding sequence"),
        exon_numbers=flag("exon_numbers", "Exon numbers"),
        line_width=number("line_width", "Intron line width", 0.25, 3, "pt"),
        width=number("width", "Figure width", 4, 18, "inches"),
        row_height=number("row_height", "Row height", 0.18, 1, "inches"),
        font_size=number("font_size", "Font size", 6, 18, "pt"),
        font=choice("font", "Font", tuple(_FONTS)),
        exon_color=color("exon_color", "Exon color"),
        cds_color=color("cds_color", "CDS color") if "cds_color" in settings else None,
        highlight_color=color("highlight_color", "Highlight color"),
        intron_color=color("intron_color", "Intron color"),
        title=" ".join(title.split()),
        dpi=number("dpi", "PNG resolution", 72, 600, "DPI", integer=True),
        max_intron=number("max_intron", "Intron cap", 20, 100_000, "bp", integer=True),
        start=start,
        end=end,
    )


@dataclass(frozen=True)
class _GenomicScale:
    origin: float
    gaps: tuple
    gap_starts: tuple
    gap_stops: tuple
    shifts: tuple
    cap: int

    def at(self, coordinate):
        """Map a genomic base center or edge into the common display coordinates."""
        i = bisect_right(self.gap_stops, coordinate)
        if i < len(self.gaps):
            start, stop = self.gaps[i]
            if coordinate > start:
                return self.gap_starts[i] + (coordinate - start) * self.cap / (
                    stop - start
                )
        return coordinate - self.origin - self.shifts[i]

    def genomic(self, displayed, *, snap=False):
        """Invert the display coordinates, optionally snapping ticks away from gaps."""
        i = bisect_right(self.gap_starts, displayed)
        if i and displayed <= self.gap_starts[i - 1] + self.cap:
            start, stop = self.gaps[i - 1]
            fraction = (displayed - self.gap_starts[i - 1]) / self.cap
            if snap:
                return start - 0.5 if fraction < 0.5 else stop + 0.5
            return start + fraction * (stop - start)
        return displayed + self.origin + self.shifts[i]


def _genomic_scale(exons, lo, cap):
    """Compress only gaps between intervals in the union of displayed exons."""
    origin = lo - 0.5
    gaps = []
    gap_starts = []
    shifts = [0]
    boundary = origin
    for exon_lo, exon_hi in sorted(set(exons)):
        start = exon_lo - 0.5
        if cap and boundary > origin and start - boundary > cap:
            gaps.append((boundary, start))
            gap_starts.append(boundary - origin - shifts[-1])
            shifts.append(shifts[-1] + start - boundary - cap)
        boundary = max(boundary, exon_hi + 0.5)
    return _GenomicScale(
        origin,
        tuple(gaps),
        tuple(gap_starts),
        tuple(stop for _, stop in gaps),
        tuple(shifts),
        cap,
    )


def _wrap(line, width, measure):
    if measure(line) <= width:
        return [line]
    lines = []
    current = ""
    for word in line.split():
        combined = f"{current} {word}" if current else word
        if measure(combined) <= width:
            current = combined
            continue
        if current:
            lines.append(current)
        while measure(word) > width:
            stop = len(word) - 1
            while measure(word[:stop]) > width:
                stop -= 1
            lines.append(word[:stop])
            word = word[stop:]
        current = word
    return lines + [current]


def _axis_ticks(scale, lo, hi, gap, locator):
    """Keep a common genomic axis, with ticks spaced well enough to read."""
    left, right = scale.at(lo), scale.at(hi)
    edge_lo, edge_hi = scale.at(lo - 0.5), scale.at(hi + 0.5)
    gaps = [
        (max(edge_lo, start), min(edge_hi, start + scale.cap))
        for start in scale.gap_starts
        if start < edge_hi and start + scale.cap > edge_lo
    ]
    breaks = [
        (start + stop) / 2 for start, stop in gaps if stop - start < edge_hi - edge_lo
    ]
    count = min(8, max(1, int((right - left) / gap) + 1))
    if count == 1:
        genomic_ticks = [round(scale.genomic((left + right) / 2))]
    elif breaks:
        genomic_ticks = [lo]
        for i in range(1, count - 1):
            displayed = left + i * (right - left) / (count - 1)
            coordinate = round(scale.genomic(displayed, snap=True))
            if not lo <= coordinate <= hi:
                coordinate = round(scale.genomic(displayed))
            genomic_ticks.append(coordinate)
        genomic_ticks.append(hi)
    else:
        genomic_ticks = locator(nbins=count - 1, integer=True).tick_values(lo, hi)
    ticks = []
    labels = []
    for coordinate in genomic_ticks:
        if not lo <= coordinate <= hi:
            continue
        plotted = scale.at(coordinate)
        if ticks and plotted - ticks[-1] < gap:
            continue
        if any(abs(plotted - mark) < gap * 0.04 for mark in breaks):
            continue
        ticks.append(plotted)
        labels.append(f"{int(coordinate):,}")
    return ticks, labels, breaks


def _tracks(
    transcripts,
    reference,
    scale,
    bounds,
    strand,
    units_per_pt,
    row_height,
    options,
    coding_blocks=None,
):
    boxes, highlights, introns, arrows, numbers = [], [], [], [], []
    label_skipped = False
    # A visible exon has its true length, including a single base.
    half_height = min(0.27, 5 / (72 * row_height))
    arrow_width = max(1.65, options.line_width) * units_per_pt
    arrow_height = min(0.20, (1.3 + 0.6 * options.line_width) / (72 * row_height))
    arrow_minimum = max(7, options.line_width * 4) * units_per_pt
    number_gap = max(7, options.font_size * 1.15) * units_per_pt
    view_lo, view_hi = bounds

    def block(lo, hi, row, size):
        start, end = scale.at(lo - 0.5), scale.at(hi + 0.5)
        return (
            (start, row - size),
            (end, row - size),
            (end, row + size),
            (start, row + size),
        )

    for row, transcript in enumerate(transcripts.values()):
        exons = transcript.exons
        cds = transcript.cds if options.show_cds else None
        cds_index = 0
        previous_end = None
        previous_number = float("-inf")
        for index, (lo, hi) in enumerate(exons):
            if previous_end is not None:
                gap_lo, gap_hi = max(view_lo, previous_end + 1), min(view_hi, lo - 1)
                if gap_lo <= gap_hi:
                    start, end = scale.at(gap_lo - 0.5), scale.at(gap_hi + 0.5)
                    introns.append([(start, row), (end, row)])
                    if options.show_arrows and end - start >= arrow_minimum:
                        middle = (start + end) / 2
                        step = strand * arrow_width
                        arrows.append(
                            [
                                (middle - step, row - arrow_height),
                                (middle + step, row),
                                (middle - step, row + arrow_height),
                            ]
                        )
            if lo > view_hi:
                break
            previous_end = max(previous_end, hi) if previous_end is not None else hi
            clipped_lo, clipped_hi = max(lo, view_lo), min(hi, view_hi)
            if clipped_lo > clipped_hi:
                continue
            filled = (
                highlights if options.reference and (lo, hi) not in reference else boxes
            )
            filled.append(
                block(
                    clipped_lo,
                    clipped_hi,
                    row,
                    half_height if cds is None else half_height * 0.50,
                )
            )
            if cds:
                while cds_index < len(cds) and cds[cds_index][1] < clipped_lo:
                    cds_index += 1
                for cds_position in range(cds_index, len(cds)):
                    cds_lo, cds_hi = cds[cds_position]
                    if cds_lo > clipped_hi:
                        break
                    # Keep the difference color on CDS inside highlighted exons.
                    cds_fill = (
                        coding_blocks
                        if coding_blocks is not None and filled is boxes
                        else filled
                    )
                    cds_fill.append(
                        block(
                            max(cds_lo, clipped_lo),
                            min(cds_hi, clipped_hi),
                            row,
                            half_height,
                        )
                    )
            if options.exon_numbers:
                middle = (scale.at(clipped_lo - 0.5) + scale.at(clipped_hi + 0.5)) / 2
                if middle - previous_number >= number_gap:
                    number = index + 1 if strand > 0 else len(exons) - index
                    numbers.append((middle, row - half_height, str(number)))
                    previous_number = middle
                else:
                    label_skipped = True
    return boxes, highlights, introns, arrows, numbers, label_skipped


def _row_height(options):
    size = options.font_size
    height = options.row_height
    if options.show_labels:
        height = max(height, size * 1.35 / 72)
    if options.exon_numbers:
        height = max(height, (1.1 * max(5, size * 0.68) + 13) / 72)
    return height


def _figure(model, transcripts, all_transcripts, scale, bounds, options, fmt):
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.figure import Figure
    from matplotlib.font_manager import FontProperties
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import MaxNLocator

    lo, hi = bounds
    strand = -1 if model["strand"] == "-" else 1
    reverse = strand < 0 and options.direction == "transcription"
    left_edge, right_edge = scale.at(lo - 0.5), scale.at(hi + 0.5)
    pad = (right_edge - left_edge) * 0.012
    track_lo, track_hi = left_edge - pad, right_edge + pad
    width = options.width
    margin = 0.18
    size = options.font_size
    title_size = size * 1.27
    caption_size = max(6, min(12, size * 0.84))
    family = [_FONTS[options.font], _FALLBACK_FONTS[options.font]]
    ruler = RendererAgg(1, 1, 72)

    def measure(text, font_size, weight="normal"):
        prop = FontProperties(family=family, size=font_size, weight=weight)
        return ruler.get_text_width_height_descent(text, prop, ismath=False)[0] / 72

    tick_width = measure(f"{hi:,}", caption_size) if options.show_axis else 0
    left = max(margin, tick_width / 2 + 0.06)
    if options.show_labels:
        label_width = max(
            measure(label, size, "semibold" if label == options.reference else "normal")
            for label in all_transcripts
        )
        left = max(left, margin + label_width + 0.11)
    right = max(margin, tick_width / 2 + 0.06)
    plot_width = width - left - right
    if plot_width < 0.50:
        raise QueryError(
            "Increase the figure width or reduce the transcript label font size."
        )
    row_height = _row_height(options)
    tracks_height = row_height * len(transcripts)
    units_per_pt = (track_hi - track_lo) / (plot_width * 72)
    reference = all_transcripts.get(options.reference)
    coding_blocks = [] if options.cds_color else None
    boxes, highlights, introns, arrows, numbers, label_skipped = _tracks(
        transcripts,
        set(reference.exons) if reference else set(),
        scale,
        bounds,
        strand,
        units_per_pt,
        row_height,
        options,
        coding_blocks,
    )

    title = _wrap(
        options.title, width - 2 * margin, lambda t: measure(t, title_size, "semibold")
    )
    title_lines = title if options.title else []
    title_step = title_size * 1.3 / 72
    top = margin + len(title_lines) * title_step
    if options.exon_numbers:
        top += 0.07
    strand_label = "−" if strand < 0 else "+"
    identity = f"{model['symbol']}  ·  {model['gene_id']}  ·  {model['chrom']}  ·  {strand_label} strand"
    if model.get("reference") or model.get("assembly"):
        identity += f"  ·  {model.get('assembly', 'GRCh38')}"
    if model.get("reference"):
        identity += f"  ·  {model['reference']}"
    if bounds != (model["lo"], model["hi"]):
        identity += f"  ·  {model['chrom']}:{lo:,}–{hi:,}"
    scale_label = "Proportional genomic scale"
    if options.scale == "compressed":
        if scale.gaps:
            scale_label = f"Shared intronic gaps capped at {options.max_intron:,} bp"
        else:
            scale_label = f"No shared intronic gaps exceed {options.max_intron:,} bp"
    if options.show_axis:
        scale_label += "  ·  Genomic position (1-based bp)"
    captions = [(identity, None), (scale_label, None)]
    if options.show_cds and any(tx.cds is not None for tx in all_transcripts.values()):
        captions.append(
            ("Thick blocks mark CDS  ·  Thin blocks mark other exonic sequence", None)
        )
        if any(tx.cds is None for tx in all_transcripts.values()):
            captions.append(
                ("Rows lacking CDS annotations use full-height exon blocks", None)
            )
    if options.reference:
        captions.append(
            (f"Exon interval absent from {options.reference}", options.highlight_color)
        )
    if label_skipped:
        captions.append(("Exon numbers shown where space permits", None))
    footer = []
    for caption, swatch in captions:
        indent = 0.19 if swatch else 0
        lines = _wrap(
            caption, width - 2 * margin - indent, lambda t: measure(t, caption_size)
        )
        footer.extend(
            (line, indent, swatch if i == 0 else None) for i, line in enumerate(lines)
        )
    caption_step = caption_size * 1.35 / 72
    axis_gap = (caption_size + 11) / 72 if options.show_axis else 0.06
    bottom = margin + axis_gap + caption_step * len(footer)
    height = top + tracks_height + bottom
    if fmt == "png":
        px_width, px_height = int(width * options.dpi), int(height * options.dpi)
        if (
            max(px_width, px_height) > _MAX_PIXEL_SIDE
            or px_width * px_height > _MAX_PIXELS
        ):
            raise QueryError(
                "PNG is too large. Reduce the DPI, width or row height, or export as PDF or SVG."
            )

    figure = Figure(figsize=(width, height), facecolor="white")
    for i, line in enumerate(title_lines):
        figure.text(
            margin / width,
            1 - (margin + i * title_step) / height,
            line,
            color=_INK,
            fontfamily=family,
            fontsize=title_size,
            fontweight="semibold",
            va="top",
        )
    for i, (line, indent, swatch) in enumerate(footer):
        y = (margin + (len(footer) - i - 0.5) * caption_step) / height
        figure.text(
            (margin + indent) / width,
            y,
            line,
            color=_MUTED,
            fontfamily=family,
            fontsize=caption_size,
            va="center",
        )
        if swatch:
            figure.add_artist(
                Rectangle(
                    (margin / width, y - 0.027 / height),
                    0.13 / width,
                    0.054 / height,
                    transform=figure.transFigure,
                    facecolor=swatch,
                    edgecolor="none",
                )
            )
    axis = figure.add_axes(
        (left / width, bottom / height, plot_width / width, tracks_height / height)
    )
    axis.set_xlim((track_hi, track_lo) if reverse else (track_lo, track_hi))
    axis.set_ylim(len(transcripts) - 0.5, -0.5)
    axis.spines[["left", "top", "right", "bottom"]].set_visible(False)
    axis.set_axisbelow(True)
    if options.show_labels:
        axis.set_yticks(
            range(len(transcripts)),
            labels=list(transcripts),
            fontfamily=family,
            fontsize=size,
        )
        axis.tick_params(axis="y", length=0, pad=6, labelcolor=_INK)
        for label in axis.get_yticklabels():
            if label.get_text() == options.reference:
                label.set_fontweight("semibold")
    else:
        axis.set_yticks([])
    if options.show_axis:
        gap = (tick_width * 72 + 8) * units_per_pt
        ticks, labels, breaks = _axis_ticks(scale, lo, hi, gap, MaxNLocator)
        axis.spines["bottom"].set_visible(True)
        axis.spines["bottom"].set_linewidth(0.55)
        axis.spines["bottom"].set_color(_MUTED)
        axis.set_xticks(ticks, labels=labels, fontfamily=family, fontsize=caption_size)
        axis.tick_params(axis="x", length=3, width=0.55, pad=3, colors=_MUTED)
        axis.grid(axis="x", color="#e9edf0", linewidth=0.5)
        if breaks:
            axis.plot(
                breaks,
                [0] * len(breaks),
                transform=axis.get_xaxis_transform(),
                linestyle="none",
                marker="s",
                markersize=3.8,
                markeredgecolor="none",
                markerfacecolor="white",
                zorder=4,
                clip_on=False,
            )
            for delta in (-1, 1):
                axis.add_line(
                    Line2D(
                        [x + delta * 0.9 * units_per_pt for x in breaks],
                        [0] * len(breaks),
                        transform=axis.get_xaxis_transform(),
                        color=_MUTED,
                        linestyle="none",
                        marker=[(-0.7, -1.7), (0.7, 1.7)],
                        markersize=3.8,
                        markeredgewidth=0.55,
                        zorder=5,
                        clip_on=False,
                    )
                )
    else:
        axis.set_xticks([])
    for segments in (introns, arrows):
        if segments:
            axis.add_collection(
                LineCollection(
                    segments,
                    colors=options.intron_color,
                    linewidths=options.line_width,
                    capstyle="round",
                    joinstyle="round",
                    zorder=2,
                )
            )
    for blocks, color in (
        (boxes, options.exon_color),
        (highlights, options.highlight_color),
        (coding_blocks, options.cds_color),
    ):
        if blocks:
            axis.add_collection(
                PolyCollection(
                    blocks,
                    facecolors=color,
                    edgecolors="none",
                    zorder=3,
                )
            )
    for x, y, label in numbers:
        axis.annotate(
            label,
            (x, y),
            xytext=(0, 1.5),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontfamily=family,
            fontsize=max(5, size * 0.68),
            color=_MUTED,
        )

    return figure


def _preview_mapping(axis, scale, bounds):
    position = axis.get_position()
    left, right = sorted(map(float, axis.get_xlim()))
    coordinates = [scale.genomic(left)]
    for gap in scale.gaps:
        coordinates.extend(value for value in gap if left < scale.at(value) < right)
    coordinates.append(scale.genomic(right))
    points = [[0.0, coordinates[0]]]
    points.extend(
        [(scale.at(value) - left) / (right - left), value]
        for value in coordinates[1:-1]
    )
    points.append([1.0, coordinates[-1]])
    return {
        "left": float(position.x0),
        "right": float(position.x1),
        "reverse": bool(axis.xaxis_inverted()),
        "start": bounds[0],
        "end": bounds[1],
        "breakpoints": points,
    }


def _render(model, transcripts, bounds, options, fmt, preview):
    scale = _genomic_scale(
        (exon for tx in transcripts.values() for exon in tx.exons),
        model["lo"],
        options.max_intron if options.scale == "compressed" else 0,
    )
    stream = BytesIO()
    page_size = max(1, int(_MAX_PDF_TRACK_HEIGHT / _row_height(options)))
    if fmt == "pdf" and len(transcripts) > page_size:
        from matplotlib.backends.backend_pdf import PdfPages

        items = list(transcripts.items())
        with PdfPages(stream) as pdf:
            for offset in range(0, len(items), page_size):
                page = dict(items[offset : offset + page_size])
                pdf.savefig(
                    _figure(model, page, transcripts, scale, bounds, options, fmt)
                )
    else:
        figure = _figure(model, transcripts, transcripts, scale, bounds, options, fmt)
        figure.savefig(stream, format=fmt, dpi=options.dpi, facecolor="white")
        if preview:
            return stream.getvalue(), _preview_mapping(figure.axes[0], scale, bounds)
    return stream.getvalue()


def render_figure(model: dict, settings: dict, fmt: str) -> bytes:
    """Render ordered transcript rows to SVG/PDF/PNG, honoring the selected bounds."""
    if fmt not in ("svg", "pdf", "png"):
        raise QueryError("Choose SVG, PDF or PNG for the figure format.")
    return _render_checked(model, settings, fmt, preview=False)


def render_preview(model: dict, settings: dict) -> tuple[bytes, dict]:
    """Render an SVG with the piecewise genomic transform of its visible axis."""
    return _render_checked(model, settings, "svg", preview=True)


def _render_checked(model, settings, fmt, *, preview):
    transcripts = {
        transcript["transcript_id"]: _Transcript(
            tuple(sorted({tuple(exon) for exon in transcript["exons"]})),
            tuple(sorted({tuple(cds) for cds in transcript["cds"]}))
            if transcript.get("cds") is not None
            else None,
        )
        for transcript in model["transcripts"]
        if transcript["exons"]
    }
    if not transcripts:
        raise QueryError("Choose at least one transcript with annotated exons.")
    options = _options(settings, transcripts)
    bounds = options.start or model["lo"], options.end or model["hi"]
    if not model["lo"] <= bounds[0] <= bounds[1] <= model["hi"]:
        raise QueryError(
            "Choose a zoom start and end in ascending order within the gene."
        )
    try:
        from matplotlib import rc_context
    except ImportError as error:
        raise QueryError("Figure rendering requires Matplotlib.") from error
    with (
        _RENDER_LOCK,
        rc_context(
            {
                "svg.fonttype": "none",
                "pdf.fonttype": 42,
                "text.parse_math": False,
                "text.usetex": False,
                "savefig.bbox": None,
                "figure.autolayout": False,
                "figure.constrained_layout.use": False,
            }
        ),
    ):
        return _render(model, transcripts, bounds, options, fmt, preview)
