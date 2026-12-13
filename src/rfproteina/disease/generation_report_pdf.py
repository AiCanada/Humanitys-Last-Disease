"""Render a snapshot of saved binder generation results, without rescoring designs."""

from __future__ import annotations

from collections.abc import Sequence
from datetime import date
from io import BytesIO
from typing import TYPE_CHECKING
from xml.sax.saxutils import escape

from reportlab.lib.colors import HexColor
from reportlab.lib.enums import TA_RIGHT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import (
    BaseDocTemplate,
    CondPageBreak,
    Flowable,
    Frame,
    Image,
    LongTable,
    NextPageTemplate,
    PageBreak,
    PageTemplate,
    Paragraph,
    Table,
    TableStyle,
)

from rfproteina.disease.publish import scrub_for_upload

if TYPE_CHECKING:
    from rfproteina.disease.generation_benchmarks import Benchmark
    from rfproteina.disease.generation_report_data import GenerationReport, RunReport
    from rfproteina.disease.generation_report_structures import Backbone, StructurePanel


_MARGIN = 47
_WIDTH = letter[0] - 2 * _MARGIN
_INK = HexColor("#1c3637")
_GREEN = HexColor("#006c5a")
_MUTED = HexColor("#415d5a")
_LINE = HexColor("#a9c7bb")
_MINT = HexColor("#e1efe9")
_PAPER = HexColor("#f8f7f3")
_BODY = ParagraphStyle("Body", fontName="Helvetica", fontSize=10, leading=14, textColor=_INK, spaceAfter=7)
_TITLE = ParagraphStyle("Title", parent=_BODY, fontName="Times-Roman", fontSize=26, leading=30, keepWithNext=True)
_SECTION = ParagraphStyle("Section", parent=_TITLE, fontSize=17, leading=20, spaceBefore=9, spaceAfter=5)
_TABLE_HEADING = ParagraphStyle("Table heading", parent=_SECTION, keepWithNext=False)
_SUB = ParagraphStyle("Subtitle", parent=_BODY, fontName="Helvetica-Bold", textColor=_GREEN, keepWithNext=True)
_SMALL = ParagraphStyle("Small", parent=_BODY, fontSize=9, leading=12, textColor=_MUTED, spaceAfter=5)
_CELL = ParagraphStyle("Cell", parent=_BODY, fontSize=9, leading=12, spaceAfter=0)
_NAME = ParagraphStyle("Name", parent=_CELL, fontName="Helvetica-Bold")
_NUMBER = ParagraphStyle("Number", parent=_CELL, alignment=TA_RIGHT)
_RATE = ParagraphStyle("Rate", parent=_NUMBER, fontName="Helvetica-Bold", textColor=_GREEN)
_LABEL = ParagraphStyle("Label", parent=_NAME, fontSize=8, leading=10, textColor=_GREEN)
_RIGHT_LABEL = ParagraphStyle("RightLabel", parent=_LABEL, alignment=TA_RIGHT)
_SEQUENCE = ParagraphStyle("Sequence", parent=_CELL, fontName="Courier-Bold", fontSize=10, leading=14)


def _text(value: object, style: ParagraphStyle = _BODY) -> Paragraph:
    """All supplied fields are plain text, including user-authored benchmark data."""
    clean = scrub_for_upload(" ".join(str(value).split()))
    return Paragraph(escape(clean), style)


class _PageCountCanvas(Canvas):
    """Fill the shared page-count field once the last page has been laid out."""

    def save(self) -> None:
        pages = self.getPageNumber() - 1
        self.beginForm("PageCount", 0, 0, 60, 12)
        self.setFillColor(_INK)
        self.setFont("Helvetica-Bold", 8)
        self.drawRightString(60, 2, f"{pages:02}")
        self.endForm()
        super().save()


def _page(canvas: Canvas, document: BaseDocTemplate) -> None:
    right = _MARGIN + _WIDTH
    section = document.pageTemplate.id
    if getattr(document, "last_section", None) != section:
        canvas.bookmarkPage(section)
        canvas.addOutlineEntry(section.capitalize(), section)
        document.last_section = section
    canvas.saveState()
    canvas.setFillColor(_PAPER)
    canvas.rect(0, 0, *letter, stroke=0, fill=1)
    canvas.setStrokeColor(_LINE)
    canvas.line(_MARGIN, 744, right, 744)
    canvas.line(_MARGIN, 48, right, 48)
    canvas.setFillColor(_INK)
    canvas.setFont("Helvetica-Bold", 8)
    canvas.drawString(_MARGIN, 754, "Humanity's Last Disease  /  Binder generation report")
    canvas.drawRightString(right, 754, date.today().strftime("%d %b %Y").upper())
    canvas.drawString(_MARGIN, 34, document.pageTemplate.id)
    canvas.drawRightString(right - 30, 34, f"Page {document.page:02} of")
    canvas.translate(right - 60, 32)
    canvas.doForm("PageCount")
    canvas.restoreState()


def _table(
    headings: tuple[str, ...],
    widths: tuple[int, ...],
    rows: list[tuple[object, ...]],
    *,
    labels: int = 1,
    rate: bool = False,
) -> LongTable:
    header = [_text(name, _LABEL if i < labels else _RIGHT_LABEL) for i, name in enumerate(headings)]
    styles = [_NAME] + [_CELL] * (labels - 1) + [_NUMBER] * (len(headings) - labels)
    if rate:
        styles[-1] = _RATE
    values = [[_text(value, style) for value, style in zip(row, styles, strict=True)] for row in rows]
    return LongTable(
        [header, *values],
        colWidths=[_WIDTH * w / sum(widths) for w in widths],
        repeatRows=1,
        spaceAfter=8,
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), _MINT),
                ("BACKGROUND", (0, 1), (-1, -1), HexColor("#ffffff")),
                ("LINEBELOW", (0, 0), (-1, -1), 0.5, _LINE),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
            ]
        ),
    )


def _rate(passed: int, total: int) -> str:
    return f"{passed / total:.1%}" if total else "Unavailable"


def _results(runs: Sequence[RunReport]) -> tuple[int, int, int]:
    refs = [run.refolds for run in runs if run.refolds is not None]
    return sum(ref.passed for ref in refs), sum(ref.failed for ref in refs), sum(ref.unresolved for ref in refs)


def _denominators(runs: Sequence[RunReport]) -> tuple[int | None, int | None]:
    """Keep all recorded output files and all planned attempts distinct from the refold selection."""
    if not runs or not all(run.counts_available for run in runs):
        return None, None
    files = sum(run.generated + run.unreadable for run in runs)
    if any(run.planned is None or run.planned < run.generated + run.unreadable for run in runs):
        return files, None
    return files, sum(run.planned for run in runs if run.planned is not None)


def _highlight(runs: Sequence[RunReport]) -> Table:
    passed, failed, unresolved = _results(runs)
    total = passed + failed + unresolved
    files, _ = _denominators(runs)
    result = "Unavailable"
    if passed + failed:
        result = f"{passed:,} / {files:,}" if files else f"{passed:,} confirmed"
        base = (
            f"{_rate(passed, files)} of all generated files have confirmed passes. "
            if files
            else "The total number of generated files is unknown. "
        )
        detail = (
            base + f"In the refold selection, {passed:,} / {total:,} passed ({_rate(passed, total)}), "
            f"{failed:,} failed and {unresolved:,} remained unresolved."
        )
    elif total:
        detail = (
            "The selected design remains unresolved. No pass rate is available."
            if total == 1
            else f"All {total:,} selected designs remain unresolved. No pass rate is available."
        )
    else:
        detail = "No refold outcomes were recorded. A pass rate cannot be calculated from generation counts alone."
    return Table(
        [[[_text("TWO-OF-THREE PASSES", _LABEL), _text(result, _TITLE)], _text(detail, _CELL)]],
        colWidths=[190, _WIDTH - 190],
        spaceBefore=4,
        spaceAfter=5,
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), _MINT),
                ("LINEBEFORE", (0, 0), (0, 0), 3, _GREEN),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 12),
                ("RIGHTPADDING", (0, 0), (-1, -1), 12),
                ("TOPPADDING", (0, 0), (-1, -1), 10),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 10),
            ]
        ),
    )


def _count(value: int | None) -> str:
    return f"{value:,}" if value is not None else "Unknown"


def _total(counts: list[int | None]) -> str:
    if not counts or None in counts:
        return "unknown"
    return f"{sum(n for n in counts if n is not None):,}"


def _overview(report: GenerationReport) -> list[Flowable]:
    runs = report.runs
    available = [run for run in runs if run.counts_available]
    readable = sum(run.generated for run in available)
    screened = sum(run.screened for run in available)
    unreadable = _total([run.unreadable if run.counts_available else None for run in runs])
    summary = (
        f"The run records contain {readable:,} readable designs. "
        f"Of these, {screened:,} have a matching screening record."
    )
    if readable == 1:
        article = "a" if screened else "no"
        summary = f"The one readable design has {article} matching screening record."
    elif screened == 1:
        summary = f"The run records contain {readable:,} readable designs. One has a matching screening record."
    if not available:
        summary = "Output counts are unavailable."
    elif len(available) < len(runs):
        summary = (
            f"Counts are available for {len(available)} of {len(runs)} runs. "
            f"Readable designs  {readable:,}   /   Matching screening records  {screened:,}"
        )
    story: list[Flowable] = [
        _text("PROJECT H.U.M.A.N", _TITLE),
        _text("High Utility Molecular Affinity Nexus", _SUB),
        _text(report.disease or "Binder generation", _SECTION),
        _text(summary),
        _highlight(runs),
        CondPageBreak(115),
        _text("Per-target results", _TABLE_HEADING),
    ]
    if runs:
        rows = [
            (
                f"{i:02}  {run.target or 'Unknown'}",
                f"{run.entry_id or 'Unknown'} / {run.chain or '?'}",
                run.status,
                _count(run.planned),
                _count(run.generated if run.counts_available else None),
                _count(run.unreadable if run.counts_available else None),
                _count(run.missing),
                _count(run.screened if run.counts_available else None),
            )
            for i, run in enumerate(runs, 1)
        ]
        story.append(
            _table(
                (
                    "Run / target",
                    "Entry / chain or entity",
                    "Run status",
                    "Planned",
                    "Readable",
                    "Unreadable",
                    "Missing",
                    "Screened",
                ),
                (88, 82, 68, 53, 54, 62, 53, 58),
                rows,
                labels=3,
            )
        )
    else:
        story.append(_text("No generation runs were supplied."))
    story.extend(
        [
            _text(
                f"Planned  {_total([run.planned for run in runs])}   /   "
                f"Unreadable  {unreadable}   /   Missing  {_total([run.missing for run in runs])}",
                _SUB,
            ),
            _text(
                "Run status describes the generation process. A screening record confirms a saved result, "
                "which can include a failed or untested design. Unknown counts indicate incomplete run metadata.",
                _SMALL,
            ),
        ]
    )
    recorded = [
        (
            f"{i:02}  {run.target or 'Unknown'}",
            run.screen_call.replace("_", " "),
            len(run.methods) if run.methods else "Unknown",
            _count(run.hit_count),
            _count(run.untested_count),
        )
        for i, run in enumerate(runs, 1)
        if run.screen_call
    ]
    if recorded:
        story.extend(
            [
                CondPageBreak(110),
                _text("Saved screening results", _TABLE_HEADING),
                _table(
                    ("Run / target", "Screen call", "Selected methods", "Flagged axes", "Untested axes"),
                    (115, 126, 103, 84, 90),
                    recorded,
                    labels=2,
                ),
                _text(
                    "A flagged axis is a screening finding. See Additional screening metrics for individual "
                    "measurements and reasons a check remained untested.",
                    _SMALL,
                ),
            ]
        )
    story.extend(
        [
            CondPageBreak(125),
            _text("Refold results", _SECTION),
            _text(
                "A pass requires two passing predictor votes. Two failing votes give a failure. "
                "The remaining designs are unresolved. The recorded selection can cover fewer designs than the run."
            ),
        ]
    )
    selected = []
    for i, run in enumerate(runs, 1):
        if ref := run.refolds:
            total = ref.passed + ref.failed + ref.unresolved
            selected.append(
                (
                    f"{i:02}  {run.target or 'Unknown'}",
                    ref.passed,
                    ref.failed,
                    ref.unresolved,
                    total,
                    _rate(ref.passed, total) if ref.passed + ref.failed else "Unavailable",
                )
            )
    if selected:
        story.append(
            _table(
                ("Run / target", "Pass", "Fail", "Unresolved", "Selection", "Pass rate"),
                (172, 55, 55, 76, 77, 83),
                selected,
                rate=True,
            )
        )
    story.append(_text("These computational results do not establish experimental binding or medical benefit.", _SUB))
    return story


def _comparisons(report: GenerationReport, benchmarks: Sequence[Benchmark]) -> list[Flowable]:
    passed, failed, unresolved = _results(report.runs)
    total = passed + failed + unresolved
    story: list[Flowable] = [
        _text("Benchmark comparison", _TITLE),
        _text(
            "Each rate uses its own selection and pass criteria. Differences in targets, methods or "
            "selection can change the rates. These results do not establish a ranking."
        ),
    ]
    series = []
    if passed + failed:
        files, planned = _denominators(report.runs)
        if files:
            series.append(("This report", "All generated files", passed, files))
        if planned and planned != files:
            series.append(("This report", "All planned attempts", passed, planned))
        series.append(("This report", "Refold selection", passed, total))
        story.append(
            _text(
                "All local rows use the same confirmed two-of-three passes. Generated files include unreadable "
                "outputs. Planned attempts also include missing outputs. The selection includes unresolved designs. "
                "Unavailable totals are omitted.",
                _SMALL,
            )
        )
    else:
        story.append(_text("No local pass rate is available for comparison.", _SUB))
    series.extend((item.name, item.method, item.passed, item.total) for item in benchmarks)
    if series:
        story.append(
            _table(
                ("Series", "Basis or method", "Passes", "Total", "Pass rate"),
                (142, 186, 58, 55, 77),
                [(name, method, p, n, _rate(p, n)) for name, method, p, n in series],
                labels=2,
                rate=True,
            )
        )
    for item in benchmarks:
        story.append(_text(item.name, _SECTION))
        story.append(_text(f"Source  /  {item.source or 'Not supplied'}", _SMALL))
        if item.targets:
            story.append(
                _table(
                    ("Reference target", "Passes", "Total", "Pass rate"),
                    (250, 85, 85, 98),
                    [(row.label, row.passed, row.total, _rate(row.passed, row.total)) for row in item.targets],
                    rate=True,
                )
            )
    return story


def _details(runs: Sequence[RunReport]) -> list[Flowable]:
    story: list[Flowable] = [
        _text("Screening by run", _TITLE),
        _text(
            "The predictor rows show individual votes for the recorded selection. "
            "Each design contributes once to the two-of-three result."
        ),
    ]
    for i, run in enumerate(runs, 1):
        identity = "   /   ".join(part for part in (run.target, run.entry_id, run.chain) if part)
        story.append(_text(f"{i:02}   {identity or 'Unknown'}", _SECTION))
        ref = run.refolds
        total = ref.passed + ref.failed + ref.unresolved if ref else 0
        if ref and total:
            result = (
                f"{ref.passed:,} / {total:,} passed ({_rate(ref.passed, total)})"
                if ref.passed + ref.failed
                else "Pass rate unavailable"
            )
            story.append(
                _text(
                    f"{result}    ·    {ref.failed:,} failed    ·    {ref.unresolved:,} unresolved",
                    _SUB,
                )
            )
            if ref.votes:
                story.append(
                    _table(
                        ("Predictor", "Pass", "Fail", "Untested"),
                        (254, 80, 80, 104),
                        [(key, *votes) for key, votes in ref.votes.items()],
                    )
                )
        else:
            story.append(_text("No refold outcomes recorded.", _SMALL))
        if run.methods:
            story.append(_text("Selected screens  /  " + ", ".join(run.methods), _SMALL))
        story.extend(_text(note, _SMALL) for note in run.notes)
    return story


def _measurements(runs: Sequence[RunReport]) -> list[Flowable]:
    story: list[Flowable] = [
        _text("Additional screening metrics", _TITLE),
        _text(
            "Sample numbers follow each run's saved screening order. Each method retains its own result, "
            "scale and recorded units. The tables show up to eight significant digits for decimal values."
        ),
        _text(
            "Recorded means a value was saved. Only an explicit verdict indicates a pass or failure. "
            "Separate records have no verified link to a numbered sample.",
            _SMALL,
        ),
    ]
    for index, run in enumerate(runs, 1):
        if not run.readings:
            continue
        identity = " / ".join(part for part in (run.target, run.entry_id, run.chain) if part)
        story.extend([CondPageBreak(140), _text(f"Run {index:02}   {identity or 'Unknown'}", _TABLE_HEADING)])
        rows = []
        for reading in run.readings:
            # Split long result sets into printable rows without cutting off fields.
            details = reading.details or ("—",)
            for offset in range(0, len(details), 5):
                values = "   ·   ".join(details[offset : offset + 5]).replace("_", " ")
                label = reading.method
                if any(len(part) > 21 for part in label.split()):
                    label = label.replace("_", " ")
                rows.append((reading.scope, label, reading.outcome.replace("_", " "), values))
        # Keep table splitting local for large runs. Every continuation identifies its run.
        for start in range(0, len(rows), 128):
            story.append(
                _table(
                    (f"Run {index:02}", "Screen or method", "Result", "Measurements and notes"),
                    (65, 122, 84, 247),
                    rows[start : start + 128],
                    labels=4,
                )
            )
    return story


def _historical_rate(counts: tuple[int, int]) -> str:
    passed, total = counts
    return f"{passed}/{total} ({_rate(passed, total)})"


def _hotspot_comparison(runs: Sequence[RunReport], benchmarks: Sequence[Benchmark]) -> list[Flowable]:
    from rfproteina.disease.generation_benchmarks import (
        DEFAULT_BENCHMARKS,
        HISTORICAL_HOTSPOT_SCREEN,
        HISTORICAL_PDL1_CONTACT,
    )

    story: list[Flowable] = [
        _text("Screening with and without hotspots", _TITLE),
        _text(
            "The saved instructions determine the generation group. Each run shows its generated file count "
            "and confirmed two-of-three passes. A missing group or an unresolved screen has no pass rate."
        ),
    ]
    groups = {}
    unknown = []
    for i, run in enumerate(runs, 1):
        if run.hotspot_conditioned is None or not run.counts_available:
            unknown.append(f"{i:02}")
            continue
        identity = (run.target, run.entry_id, run.chain)
        # Unidentified samples must never appear as a matched pair across different runs.
        key = (*identity, None if all(identity) and run.target != "Local upload" else i)
        arms = groups.setdefault(key, ([], []))
        files = run.generated + run.unreadable
        ref = run.refolds
        value = f"Run {i:02} · {files:,} file{'s' if files != 1 else ''} · rate unavailable"
        if files and ref and (ref.passed or ref.failed):
            value = f"Run {i:02} · {ref.passed}/{files} ({_rate(ref.passed, files)})"
        arms[run.hotspot_conditioned].append(value)
    if groups:
        rows = []
        for (target, entry, chain, _), (plain, conditioned) in groups.items():
            for offset in range(max(len(plain), len(conditioned))):
                rows.append(
                    (
                        target or "Unknown",
                        f"{entry or 'Unknown'} / {chain or '?'}",
                        plain[offset] if offset < len(plain) else "Unavailable",
                        conditioned[offset] if offset < len(conditioned) else "Unavailable",
                    )
                )
        story.append(
            _table(
                ("Target", "Entry / chain or entity", "Unconditioned", "Hotspot-conditioned"),
                (80, 94, 172, 172),
                rows,
                labels=4,
            )
        )
        if not any(plain and conditioned for plain, conditioned in groups.values()):
            story.append(
                _text("No target in these runs has both generation groups. A local comparison is unavailable.", _SMALL)
            )
    if unknown:
        story.append(_text("Generation group unverified for run numbers " + ", ".join(unknown) + ".", _SMALL))
    if DEFAULT_BENCHMARKS[0] in benchmarks:
        story.extend(
            [
                CondPageBreak(140),
                _text("Historical screening comparison", _SECTION),
                _text(
                    "Initial Boltz-2 screen from the 11 December 2026 comparison report, page 5. "
                    "These historical pass counts use a different method from the two-of-three benchmark.",
                    _SMALL,
                ),
                _table(
                    ("Target", "Archive input", "Unconditioned", "Hotspot-conditioned"),
                    (95, 105, 159, 159),
                    [
                        (target, entry, _historical_rate(a), _historical_rate(b))
                        for target, entry, a, b in HISTORICAL_HOTSPOT_SCREEN
                    ],
                    labels=2,
                ),
                CondPageBreak(160),
                _text("PD-L1 contact on the same target construct", _SECTION),
                _text(
                    "Historical counts for 5O45, chain A. Both groups were checked at the same designated site.", _SMALL
                ),
                _table(
                    ("Outcome", "Unconditioned", "Hotspot-conditioned"),
                    (255, 123, 140),
                    [(outcome, _historical_rate(a), _historical_rate(b)) for outcome, a, b in HISTORICAL_PDL1_CONTACT],
                ),
                _text(
                    "The historical archive has no equivalent two-of-three result for the unconditioned groups.", _SMALL
                ),
            ]
        )
    return story


def _picture(target: tuple[Backbone, ...], binder: tuple[Backbone, ...], width: int, height: int) -> Flowable:
    from rfproteina.disease.generation_report_images import ribbon_image

    try:
        png = ribbon_image(target, binder, width, height)
    except (ValueError, ArithmeticError):
        png = None
    if png is None:
        return _text("No verified coordinates available.", _SMALL)
    return Image(BytesIO(png), width=width, height=height)


def _legend(panel: StructurePanel) -> Paragraph:
    from rfproteina.disease.generation_report_images import BINDER_COLOR, PALETTE

    labels = {"H": "H · Helix", "E": "E · Sheet strand", "C": "C · Coil"}
    if any("?" in chain.codes or not chain.codes for chain in (*panel.source, *panel.target, *panel.binder)):
        labels["?"] = "Unassigned"
    legend = " &nbsp; &nbsp; ".join(
        f'<font color="{PALETTE[code]}" size="12">&#9632;</font> {label}' for code, label in labels.items()
    )
    if panel.binder:
        legend += f' &nbsp; &nbsp; <font color="{BINDER_COLOR}" size="12">&#9632;</font> <b>Binder</b>'
    return Paragraph(f"<b>Protein secondary structure</b> &nbsp; &nbsp; {legend}", _SMALL)


def _illustration(panel: StructurePanel) -> Table:
    def caption(title: str, legend: str) -> Paragraph:
        return Paragraph(f"<b>{title}</b> &nbsp; / &nbsp; {escape(legend)}", _CELL)

    source_name = "Target" if panel.original else "Target from complex"

    def chain_labels(traces: tuple[Backbone, ...]) -> str:
        if not traces:
            return ""
        names = ", ".join(b.chain for b in traces)
        return " · " + (names if len(names) <= 12 else f"{len(traces)} chains")

    source_name += chain_labels(panel.source)
    binder_name = "Designed binder" + chain_labels(panel.binder)
    both = bool(panel.target and panel.binder)
    complex_view = (
        _picture(panel.target, panel.binder, 500, 218)
        if both
        else _text("The target and binder could not both be identified in the saved complex.", _SMALL)
    )
    return Table(
        [
            [caption("Disease structure", source_name), caption("Binder detail", binder_name)],
            [_picture(panel.source, (), 240, 155), _picture((), panel.binder, 240, 155)],
            [caption("Bound complex", "Disease structure with binder"), ""],
            [complex_view, ""],
        ],
        colWidths=[_WIDTH / 2] * 2,
        rowHeights=[24, 163, 24, 226],
        style=TableStyle(
            [
                ("SPAN", (0, 2), (1, 2)),
                ("SPAN", (0, 3), (1, 3)),
                ("BACKGROUND", (0, 0), (-1, -1), HexColor("#ffffff")),
                ("BACKGROUND", (0, 0), (-1, 0), _MINT),
                ("BACKGROUND", (0, 2), (-1, 2), _MINT),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("ALIGN", (0, 1), (-1, 1), "CENTER"),
                ("ALIGN", (0, 3), (-1, 3), "CENTER"),
                ("LINEAFTER", (0, 0), (0, 1), 0.5, _LINE),
                ("BOX", (0, 0), (-1, -1), 0.5, _LINE),
            ]
        ),
        spaceAfter=7,
    )


class _Residues(Flowable):
    """A selectable line with a secondary-structure strip registered to the printed letters."""

    def __init__(self, letters: str, codes: str):
        super().__init__()
        self.letters = " ".join(letters[n : n + 10] for n in range(0, len(letters), 10))
        self.codes = codes
        self.height = 16

    def draw(self) -> None:
        from rfproteina.disease.generation_report_images import PALETTE

        canvas = self.canv
        canvas.setFillColor(_INK)
        canvas.setFont(_SEQUENCE.fontName, _SEQUENCE.fontSize)
        canvas.drawString(0, 6, self.letters)
        pitch = canvas.stringWidth("M", _SEQUENCE.fontName, _SEQUENCE.fontSize)
        for i, code in enumerate(self.codes):
            if code in PALETTE:
                canvas.setFillColor(HexColor(PALETTE[code]))
                canvas.rect((i + i // 10) * pitch, 0, pitch, 2.5, stroke=0, fill=1)


def _sequence_table(label: str, backbone: Backbone, sequence: str) -> LongTable:
    """Keep the actual sequence selectable and the residue ranges separate from its letters."""
    chain = backbone.chain
    codes = ""
    if backbone.numbers == tuple(range(1, len(sequence) + 1)) and len(backbone.codes) == len(sequence):
        codes = backbone.codes
    headers = [
        _text("Residue", _LABEL),
        _text(
            f"Binder amino acid sequence   /   Chain {chain}   /   {len(sequence):,} binder residues   /   {label}",
            _LABEL,
        ),
    ]
    rows = [headers]
    for start in range(0, len(sequence), 60):
        part = sequence[start : start + 60]
        rows.append(
            [_text(f"{start + 1}\N{EN DASH}{start + len(part)}", _CELL), _Residues(part, codes[start : start + 60])]
        )
    return LongTable(
        rows,
        colWidths=[81, _WIDTH - 81],
        repeatRows=1,
        spaceAfter=6,
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), _MINT),
                ("BACKGROUND", (0, 1), (-1, -1), HexColor("#ffffff")),
                ("LINEBELOW", (0, 0), (-1, -1), 0.5, _LINE),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("TOPPADDING", (0, 0), (-1, -1), 5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
            ]
        ),
    )


def _illustrated_designs(runs: Sequence[RunReport]) -> list[Flowable]:
    story: list[Flowable] = []
    for index, run in enumerate(runs, 1):
        for panel in run.structures:
            if story:
                story.append(PageBreak())
            label = f"Run {index:02}   /   {panel.label}"
            title = "   /   ".join(x for x in (run.target, run.entry_id) if x) or "Structures"
            group = {True: "Hotspot-conditioned", False: "Unconditioned"}.get(run.hotspot_conditioned)
            subtitle = "   ·   ".join(
                x for x in (label, f"Chain or entity {run.chain}" if run.chain else "", group) if x
            )
            story.extend([_text(title, _TITLE), _text(subtitle, _SUB)])
            if run.refolds and (votes := run.refolds.sample_votes.get(panel.label)):
                names = {"esmfold2": "ESMFold2", "boltz2_msa": "Boltz-2", "opendde": "OpenDDE"}
                story.append(
                    _text(
                        "     /     ".join(
                            f"{names.get(method, method)}  {vote.capitalize()}" for method, vote in votes.items()
                        ),
                        _SMALL,
                    )
                )
            story.extend(
                [
                    _legend(panel),
                    _illustration(panel),
                    _text(
                        ("Dark blue marks the binder. " if panel.binder else "")
                        + "Target and sequence colors show secondary structure. Individual views use separate scales.",
                        _SMALL,
                    ),
                ]
            )
            sequences = dict(panel.sequences)
            for backbone in panel.binder:
                if sequence := sequences.get(backbone.chain):
                    story.append(_sequence_table(label, backbone, sequence))
                else:
                    story.append(_text(f"Binder amino acid sequence unavailable for chain {backbone.chain}.", _SMALL))
            if not panel.binder:
                story.append(
                    _text("Binder amino acid sequence unavailable. The binder chain was not identified.", _SMALL)
                )
    return story


def render_generation_report_pdf(report: GenerationReport, benchmarks: Sequence[Benchmark]) -> bytes:
    """Return a self-contained PDF without reading inputs or writing to a run directory."""
    buffer = BytesIO()
    document = BaseDocTemplate(
        buffer,
        pagesize=letter,
        title="Binder generation report",
        author="PROJECT H.U.M.A.N",
        subject="Humanity's Last Disease",
    )
    sections = [("GENERATION AND PER-TARGET RESULTS", _overview(report))]
    if benchmarks:
        sections.append(("BENCHMARK COMPARISON", _comparisons(report, benchmarks)))
    if any(run.structures for run in report.runs):
        sections.append(("ILLUSTRATED DESIGNS", _illustrated_designs(report.runs)))
    if any(run.structures or run.hotspot_conditioned is not None for run in report.runs):
        sections.append(("HOTSPOT CONTACT AND SCREENING SUCCESS", _hotspot_comparison(report.runs, benchmarks)))
    if report.runs:
        sections.append(("SCREENING BY RUN", _details(report.runs)))
    if any(run.readings for run in report.runs):
        sections.append(("ADDITIONAL SCREENING METRICS", _measurements(report.runs)))
    story: list[Flowable] = []
    for name, content in sections:
        frame = Frame(_MARGIN, 60, _WIDTH, 666, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
        document.addPageTemplates(PageTemplate(id=name, frames=frame, onPage=_page))
        if story:
            story.extend([NextPageTemplate(name), PageBreak()])
        story.extend(content)
    document.build(story, canvasmaker=_PageCountCanvas)
    return buffer.getvalue()
