"""Render a snapshot of saved binder generation results, without rescoring designs."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Sequence
from functools import lru_cache, partial
from io import BytesIO
from itertools import batched, groupby, islice
from typing import TYPE_CHECKING

from reportlab.lib.colors import Color, HexColor
from reportlab.lib.enums import TA_RIGHT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.platypus import (
    BaseDocTemplate,
    CondPageBreak,
    Flowable,
    Frame,
    KeepInFrame,
    KeepTogether,
    LongTable,
    NextPageTemplate,
    PageBreak,
    PageTemplate,
    Paragraph,
    Table,
    TableStyle,
)

from rfproteina.disease.generation_benchmarks import DEFAULT_BENCHMARKS, printable_benchmark
from rfproteina.disease.generation_report_layout import (
    BLUE,
    GREEN,
    INK,
    LIGHT,
    LINE,
    MARGIN,
    MINT,
    MUTED,
    PAPER,
    WHITE,
    WIDTH,
    PercentScale,
    RatePlot,
    ReportCanvas,
    ReportGuide,
    RunHeading,
    draw_page,
    link_page_navigation,
    pdf_safe_text,
    text_markup,
)
from rfproteina.disease.generation_report_locale import french as _french
from rfproteina.disease.generation_report_locale import report_language
from rfproteina.disease.generation_report_locale import tr as _tr
from rfproteina.disease.publish import scrub_for_upload

if TYPE_CHECKING:
    from rfproteina.disease.generation_benchmarks import Benchmark
    from rfproteina.disease.generation_report_data import GenerationReport, RunReport
    from rfproteina.disease.generation_report_structures import Backbone, StructurePanel


_BODY = ParagraphStyle("Body", fontName="Helvetica", fontSize=10, leading=14, textColor=INK, spaceAfter=7)
_TITLE = ParagraphStyle("Title", parent=_BODY, fontName="Times-Roman", fontSize=26, leading=30, keepWithNext=True)
_SECTION = ParagraphStyle("Section", parent=_TITLE, fontSize=17, leading=20, spaceBefore=9, spaceAfter=5)
_TABLE_HEADING = ParagraphStyle("Table heading", parent=_SECTION, keepWithNext=False)
_SUB = ParagraphStyle("Subtitle", parent=_BODY, fontName="Helvetica-Bold", textColor=GREEN, keepWithNext=True)
_SMALL = ParagraphStyle("Small", parent=_BODY, fontSize=9, leading=12, textColor=MUTED, spaceAfter=5)
_CELL = ParagraphStyle("Cell", parent=_BODY, fontSize=9, leading=12, spaceAfter=0)
_NAME = ParagraphStyle("Name", parent=_CELL, fontName="Helvetica-Bold")
_NUMBER = ParagraphStyle("Number", parent=_CELL, alignment=TA_RIGHT)
_RATE = ParagraphStyle("Rate", parent=_NUMBER, fontName="Helvetica-Bold", textColor=GREEN)
_LABEL = ParagraphStyle("Label", parent=_NAME, fontSize=8, leading=10, textColor=GREEN)
_RIGHT_LABEL = ParagraphStyle("RightLabel", parent=_LABEL, alignment=TA_RIGHT)
_SEQUENCE = ParagraphStyle("Sequence", parent=_CELL, fontName="Courier-Bold", fontSize=10, leading=14)
_DESIGN_TITLE = ParagraphStyle("Design title", parent=_TITLE, fontSize=23, leading=26, spaceAfter=3)
_DESIGN_SUB = ParagraphStyle("Design subtitle", parent=_SUB, leading=13, spaceAfter=4)
_VIEW_NOTE = ParagraphStyle("View note", parent=_RIGHT_LABEL, textColor=MUTED, fontName="Helvetica")
_KPI = ParagraphStyle("Summary number", parent=_TITLE, fontSize=22, leading=26, spaceAfter=4)
_KPI_LIGHT = ParagraphStyle("Summary on dark", parent=_KPI, textColor=WHITE)
_LABEL_LIGHT = ParagraphStyle("Label on dark", parent=_LABEL, textColor=HexColor("#b6f3df"))
_OVERVIEW = "GENERATION AND PER-TARGET RESULTS"


class _ReportParagraph(Paragraph):
    """Reuse a cell's line breaks while ReportLab measures, paginates and draws it."""

    _wrapped_width: float | None = None

    def wrap(self, availWidth: float, availHeight: float) -> tuple[float, float]:
        # Our text and styles stay fixed. Paragraph.wrap uses only the width,
        # but split() can discard blPara, or create a new part with its own lines.
        if self._wrapped_width == availWidth and hasattr(self, "blPara"):
            return self.width, self.height
        size = super().wrap(availWidth, availHeight)
        self._wrapped_width = size[0] or None
        return size


def _text(
    value: object, style: ParagraphStyle = _BODY, *, destination: str = "", anchor: str = "", emphasize: bool = False
) -> Paragraph:
    """All supplied fields are plain text, including user-authored benchmark data."""
    clean = text_markup(scrub_for_upload(" ".join(str(value).split())))
    if destination:
        if emphasize:
            clean = f'<font color="#006c5a"><u>{clean}</u></font>'
        clean = f'<link href="#{destination}">{clean}</link>'
    if anchor:
        clean = f'<a name="{anchor}"/>{clean}'
    return _ReportParagraph(clean, style)


def _cell_layout(horizontal: int, vertical: int) -> list[tuple]:
    return [
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LEFTPADDING", (0, 0), (-1, -1), horizontal),
        ("RIGHTPADDING", (0, 0), (-1, -1), horizontal),
        ("TOPPADDING", (0, 0), (-1, -1), vertical),
        ("BOTTOMPADDING", (0, 0), (-1, -1), vertical),
    ]


def _table(
    headings: tuple[str | Flowable, ...],
    widths: tuple[int, ...],
    rows: list[tuple[object, ...]],
    *,
    labels: int = 1,
    rate: bool = False,
    series_heading: Sequence[Flowable] = (),
) -> LongTable:
    header = [
        name if isinstance(name, Flowable) else _text(name, _LABEL if i < labels else _RIGHT_LABEL)
        for i, name in enumerate(headings)
    ]
    styles = [_NAME] + [_CELL] * (labels - 1) + [_NUMBER] * (len(headings) - labels)
    if rate:
        styles[-1] = _RATE
    # A column has one width and style. Linked cells are already Flowables and bypass reuse.
    columns = [lru_cache(maxsize=32)(partial(_text, style=style)) for style in styles]
    values = [
        [value if isinstance(value, Flowable) else cell(str(value)) for value, cell in zip(row, columns, strict=True)]
        for row in rows
    ]
    # A reference table can start on any page. Keep its identity and axis together on every sheet.
    data = [header, *values]
    heading_styles = []
    if series_heading:
        data.insert(0, [list(series_heading)] + [""] * (len(header) - 1))
        heading_styles = [
            ("SPAN", (0, 0), (-1, 0)),
            ("LEFTPADDING", (0, 0), (-1, 0), 0),
            ("RIGHTPADDING", (0, 0), (-1, 0), 0),
            ("TOPPADDING", (0, 0), (-1, 0), 0),
            ("BOTTOMPADDING", (0, 0), (-1, 0), 5),
        ]
    axis = 1 if series_heading else 0
    return LongTable(
        data,
        colWidths=[WIDTH * w / sum(widths) for w in widths],
        repeatRows=axis + 1,
        spaceBefore=series_heading[0].getSpaceBefore() if series_heading else 0,
        spaceAfter=8,
        style=TableStyle(
            [
                ("BACKGROUND", (0, axis), (-1, axis), MINT),
                ("BACKGROUND", (0, axis + 1), (-1, -1), WHITE),
                ("LINEBELOW", (0, axis), (-1, -1), 0.5, LINE),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
                *heading_styles,
            ]
        ),
    )


def _rate(passed: int, total: int) -> str:
    if not total:
        return _tr("Unavailable", "Non disponible")
    value = f"{passed / total:.1%}"
    return value.replace(".", ",").replace("%", "\u00a0%") if _french() else value


def _results(runs: Sequence[RunReport]) -> tuple[int, int, int]:
    refs = [run.refolds for run in runs if run.refolds is not None]
    return sum(ref.passed for ref in refs), sum(ref.failed for ref in refs), sum(ref.unresolved for ref in refs)


def _denominators(runs: Sequence[RunReport]) -> tuple[int | None, int | None]:
    """Keep all recorded output files and all planned attempts distinct from the refold selection."""
    if not runs or not all(run.counts_available for run in runs):
        return None, None
    files = sum(run.generated + run.unreadable for run in runs)
    # A missing planned file can be masked by an unrelated extra file, even in a smaller batch.
    if any(
        run.planned is None or run.missing is None or run.planned != run.generated + run.unreadable + run.missing
        for run in runs
    ):
        return files, None
    return files, sum(run.planned for run in runs if run.planned is not None)


def _highlight(runs: Sequence[RunReport], review_layout: bool) -> Table:
    passed, failed, unresolved = _results(runs)
    total = passed + failed + unresolved
    files, _ = _denominators(runs)
    result = _tr("Unavailable", "Non disponible")
    if passed + failed:
        result = (
            f"{_count(passed)} / {_count(files)}"
            if files
            else _tr(f"{passed:,} confirmed", f"Réussites confirmées\u00a0: {_count(passed)}")
        )
        if files:
            file_rate = _rate(passed, files)
            base = _tr(
                f"{file_rate} of all generated files have confirmed passes. ",
                f"Les réussites confirmées représentent {file_rate} de tous les fichiers générés. ",
            )
        else:
            base = _tr(
                "The total number of generated files is unknown. ",
                "Le nombre total de fichiers générés est inconnu. ",
            )
        selection_rate = _rate(passed, total)
        detail = base + _tr(
            f"In the refold selection, {passed:,} / {total:,} passed ({selection_rate}), "
            f"{failed:,} failed and {unresolved:,} remained unresolved.",
            "Parmi les conceptions retenues pour le repliement, le nombre de réussites est de "
            f"{_count(passed)} sur {_count(total)} ({selection_rate}). "
            f"Échecs\u00a0: {_count(failed)}. Résultats indéterminés\u00a0: {_count(unresolved)}.",
        )
    elif total:
        detail = (
            _tr(
                "The selected design remains unresolved. No pass rate is available.",
                "Le résultat de la conception sélectionnée reste indéterminé. "
                "Aucun taux de réussite n\u2019est disponible.",
            )
            if total == 1
            else _tr(
                f"All {total:,} selected designs remain unresolved. No pass rate is available.",
                f"Les résultats des {_count(total)} conceptions sélectionnées restent indéterminés. "
                "Aucun taux de réussite n\u2019est disponible.",
            )
        )
    else:
        detail = _tr(
            "No refold outcomes were recorded. A pass rate cannot be calculated from generation counts alone.",
            "Aucun résultat de repliement n\u2019a été enregistré. Le nombre de conceptions générées ne suffit pas "
            "pour calculer un taux de réussite.",
        )
    label = _text(_tr("TWO-OF-THREE PASSES", "RÉUSSITES (DEUX SUR TROIS)"), _LABEL)
    if review_layout:
        readable = sum(run.generated for run in runs)
        screened = sum(run.screened for run in runs)
        complete = files is not None and 0 <= screened <= readable
        count = f"{_count(screened)} / {_count(readable)}" if complete else _tr("Unknown", "Inconnu")
        coverage = [_text(_tr("SCREENED / READABLE", "CRIBLÉS / LISIBLES"), _LABEL_LIGHT), _text(count, _KPI_LIGHT)]
        if complete and readable:
            coverage.append(_Segments(145, ((screened, HexColor("#71dfbd")),), readable, track=HexColor("#446665")))
        else:
            message = (
                _tr("No readable files", "Aucun fichier lisible")
                if complete
                else _tr("Incomplete counts", "Décompte incomplet")
            )
            coverage.append(_text(message, _LABEL_LIGHT))
        cells = [coverage, [label, _text(result, _KPI), _text(detail, _CELL)]]
        accent = ("BACKGROUND", (0, 0), (0, 0), INK)
        width = 174
    else:
        cells = [[label, _text(result, _TITLE)], _text(detail, _CELL)]
        accent = ("LINEBEFORE", (0, 0), (0, 0), 3, GREEN)
        width = 190
    return Table(
        [cells],
        colWidths=[width, WIDTH - width],
        spaceBefore=4,
        spaceAfter=5,
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), MINT),
                accent,
                *_cell_layout(12, 10),
            ]
        ),
    )


def _count(value: int | None) -> str:
    if value is None:
        return _tr("Unknown", "Inconnu")
    text = f"{value:,}"
    return text.replace(",", "\u00a0") if _french() else text


def _total(counts: list[int | None]) -> str:
    if not counts or None in counts:
        return _tr("unknown", "inconnu")
    return _count(sum(n for n in counts if n is not None))


def _target_label(target: str) -> str:
    return _tr(target, "Fichier local") if target == "Local upload" else target


def _overview(report: GenerationReport, guide: list[tuple[str, str]] | None) -> list[Flowable]:
    review_layout = guide is not None
    runs = report.runs
    available = [run for run in runs if run.counts_available]
    readable = sum(run.generated for run in available)
    screened = sum(run.screened for run in available)
    unreadable = _total([run.unreadable if run.counts_available else None for run in runs])
    summary = _tr(
        f"The run records contain {readable:,} readable designs. "
        f"Of these, {screened:,} have a matching screening record.",
        f"Les fiches d\u2019exécution recensent {_count(readable)} conceptions lisibles. "
        f"Nombre de ces conceptions ayant une fiche de criblage correspondante\u00a0: {_count(screened)}.",
    )
    if _french() and not readable:
        summary = f"Aucune conception lisible. Fiches de criblage correspondantes\u00a0: {_count(screened)}."
    elif readable == 1:
        article = "a" if screened else "no"
        summary = _tr(
            f"The one readable design has {article} matching screening record.",
            "Une fiche de criblage correspond à la seule conception lisible."
            if screened
            else "Aucune fiche de criblage ne correspond à la seule conception lisible.",
        )
    elif screened == 1:
        summary = _tr(
            f"The run records contain {readable:,} readable designs. One has a matching screening record.",
            f"Les fiches d\u2019exécution recensent {_count(readable)} conceptions lisibles. "
            "Une seule a une fiche de criblage correspondante.",
        )
    if not available:
        summary = _tr("Output counts are unavailable.", "Le nombre de fichiers de sortie n\u2019est pas disponible.")
    elif len(available) < len(runs):
        summary = _tr(
            f"Counts are available for {len(available)} of {len(runs)} runs. "
            f"Readable designs  {readable:,}   /   Matching screening records  {screened:,}",
            f"Exécutions avec décompte disponible\u00a0: {_count(len(available))} sur {_count(len(runs))}. "
            f"Conceptions lisibles\u00a0: {_count(readable)}   /   Fiches de "
            f"criblage correspondantes\u00a0: {_count(screened)}",
        )
    title = report.disease or _tr("Binder generation", "Génération de liants")
    if review_layout:
        masthead = [
            Paragraph("PROJECT H.U.M.A.N &nbsp; / &nbsp; High Utility Molecular Affinity Nexus", _SUB),
            _text(title, _TITLE),
        ]
        note = _tr(
            "Select a run to see its screening summary. Run status describes generation. "
            "A saved screen can include failed or untested designs. Unknown counts indicate incomplete metadata.",
            "Sélectionnez une exécution pour consulter son sommaire de "
            "criblage. L\u2019état de l\u2019exécution décrit "
            "la génération. Un criblage enregistré peut inclure des conceptions qui ont échoué ou qui n\u2019ont pas "
            "été testées. Les décomptes inconnus indiquent que les métadonnées sont incomplètes.",
        )
    else:
        masthead = [
            _text("PROJECT H.U.M.A.N", _TITLE),
            _text("High Utility Molecular Affinity Nexus", _SUB),
            _text(title, _SECTION),
        ]
        note = _tr(
            "Run status describes the generation process. A screening record confirms a saved result, "
            "which can include a failed or untested design. Unknown counts indicate incomplete run metadata.",
            "L\u2019état de l\u2019exécution décrit le processus de génération. Une fiche de criblage confirme "
            "l\u2019enregistrement d\u2019un résultat, même si la conception a échoué ou n\u2019a pas été testée. "
            "Les décomptes inconnus indiquent que les métadonnées de l\u2019exécution sont incomplètes.",
        )
    story: list[Flowable] = [
        *masthead,
        _text(summary),
        _highlight(runs, review_layout),
        *([ReportGuide(guide)] if guide else []),
        CondPageBreak(115),
        _text(_tr("Per-target results", "Résultats par cible"), _TABLE_HEADING),
    ]
    run_target = _tr("Run / target", "Exécution / cible")
    unknown = _tr("Unknown", "Inconnue")
    run_statuses = {"completed": "Terminée", "failed": "Échec", "unknown": "Inconnu"} if _french() else {}
    if runs:
        rows = [
            (
                _text(
                    f"{i:02}  {_target_label(run.target) or unknown}",
                    _NAME,
                    destination=f"screen-run-{i}",
                    emphasize=review_layout,
                ),
                f"{run.entry_id or unknown} / {run.chain or '?'}",
                run_statuses.get(run.status, run.status),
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
                    run_target,
                    _tr("Entry / chain or entity", "Entrée / chaîne ou entité"),
                    _tr("Run status", "État de l\u2019exécution"),
                    _tr("Planned", "Prévus"),
                    _tr("Readable", "Lisibles"),
                    _tr("Unreadable", "Illisibles"),
                    _tr("Missing", "Absents"),
                    _tr("Screened", "Criblés"),
                ),
                (88, 82, 68, 53, 54, 62, 53, 58),
                rows,
                labels=3,
            )
        )
    else:
        story.append(_text(_tr("No generation runs were supplied.", "Aucune exécution de génération fournie.")))
    planned = _total([run.planned for run in runs])
    missing = _total([run.missing for run in runs])
    story.extend(
        [
            _text(
                _tr(
                    f"Planned  {planned}   /   Unreadable  {unreadable}   /   Missing  {missing}",
                    f"Fichiers prévus\u00a0: {planned}   /   Illisibles\u00a0: "
                    f"{unreadable}   /   Absents\u00a0: {missing}",
                ),
                _SUB,
            ),
            _text(
                note
                if runs
                else _tr("There are no run records to summarize.", "Aucune fiche d\u2019exécution à résumer."),
                _SMALL,
            ),
        ]
    )
    recorded = [
        (
            _text(
                f"{i:02}  {_target_label(run.target) or unknown}",
                _NAME,
                destination=f"metrics-{i}" if run.readings else "",
                emphasize=review_layout,
            ),
            _outcome_label(run.screen_call) if _french() else run.screen_call.replace("_", " "),
            len(run.methods) if run.methods else _tr("Unknown", "Inconnu"),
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
                _text(_tr("Saved screening results", "Résultats de criblage enregistrés"), _TABLE_HEADING),
                _table(
                    (
                        run_target,
                        _tr("Screen call", "Résultat du criblage"),
                        _tr("Selected methods", "Méthodes choisies"),
                        _tr("Flagged axes", "Axes signalés"),
                        _tr("Untested axes", "Axes non testés"),
                    ),
                    (115, 126, 103, 84, 90),
                    recorded,
                    labels=2,
                ),
                _text(
                    _tr(
                        "A flagged axis is a screening finding. See Additional screening metrics for individual "
                        "measurements and reasons a check remained untested.",
                        "Un axe signalé correspond à une observation faite lors du criblage. Consultez la section "
                        "«\u00a0Mesures de criblage supplémentaires\u00a0» "
                        "pour connaître les mesures individuelles et les "
                        "raisons pour lesquelles certaines vérifications n\u2019ont pas été effectuées.",
                    ),
                    _SMALL,
                ),
            ]
        )
    story.extend(
        [
            CondPageBreak(125),
            _text(_tr("Refold results", "Résultats du repliement"), _SECTION),
            _text(
                _tr(
                    "A pass requires two passing predictor votes. Two failing votes give a failure. "
                    "The remaining designs are unresolved. The recorded "
                    "selection can cover fewer designs than the run.",
                    "Deux votes favorables des prédicteurs sont nécessaires pour conclure à une réussite. "
                    "Deux votes défavorables indiquent un échec. Les autres résultats restent indéterminés. "
                    "La sélection enregistrée peut ne couvrir qu\u2019une partie des conceptions de l\u2019exécution.",
                )
            ),
        ]
    )
    selected = []
    for i, run in enumerate(runs, 1):
        if ref := run.refolds:
            total = ref.passed + ref.failed + ref.unresolved
            selected.append(
                (
                    f"{i:02}  {_target_label(run.target) or unknown}",
                    ref.passed,
                    ref.failed,
                    ref.unresolved,
                    total,
                    _rate(ref.passed, total) if ref.passed + ref.failed else _tr("Unavailable", "Non disponible"),
                )
            )
    if selected:
        story.append(
            _table(
                (
                    run_target,
                    _tr("Pass", "Réussites"),
                    _tr("Fail", "Échecs"),
                    _tr("Unresolved", "Indéterminés"),
                    _tr("Selection", "Sélection"),
                    _tr("Pass rate", "Taux de réussite"),
                ),
                (172, 55, 55, 76, 77, 83),
                selected,
                rate=True,
            )
        )
    story.append(
        _text(
            _tr(
                "These computational results do not establish experimental binding or medical benefit.",
                "Ces résultats de calcul ne démontrent ni une liaison expérimentale ni un bénéfice médical.",
            ),
            _SUB,
        )
    )
    return story


def _benchmark_heading(item: Benchmark) -> Table:
    """Carry the reference name, rate and source together even in a long list of benchmarks."""
    name = ParagraphStyle("Reference", parent=_SECTION, textColor=WHITE, spaceBefore=0)
    return Table(
        [
            [
                [_text(_tr("REFERENCE SERIES", "SÉRIE DE RÉFÉRENCE"), _LABEL_LIGHT), _text(item.name, name)],
                [
                    _text(_tr("PASS RATE", "TAUX DE RÉUSSITE"), _LABEL_LIGHT),
                    _text(_rate(item.passed, item.total), _KPI_LIGHT),
                ],
            ],
            [_text(f"Source  /  {item.source or _tr('Not supplied', 'Non fournie')}", _CELL), ""],
        ],
        colWidths=[WIDTH - 112, 112],
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), INK),
                ("LINEBEFORE", (1, 0), (1, 0), 0.5, MUTED),
                ("SPAN", (0, 1), (1, 1)),
                ("BACKGROUND", (0, 1), (-1, 1), MINT),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 12),
                ("TOPPADDING", (0, 0), (-1, -1), 8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
            ]
        ),
        spaceBefore=10,
        spaceAfter=7,
    )


def _comparisons(report: GenerationReport, benchmarks: Sequence[Benchmark], review_layout: bool) -> list[Flowable]:
    benchmarks = tuple(printable_benchmark(item) for item in benchmarks)
    passed, failed, unresolved = _results(report.runs)
    total = passed + failed + unresolved
    story: list[Flowable] = [
        _text(_tr("Benchmark comparison", "Comparaison avec les données de référence"), _TITLE),
        _text(
            _tr(
                "Each rate uses its own selection and pass criteria. Differences in targets, methods or "
                "selection can change the rates. These results do not establish a ranking.",
                "Chaque taux repose sur une sélection et des critères de réussite qui lui sont propres. "
                "Les taux peuvent varier selon les cibles, les méthodes ou la sélection. Ces résultats "
                "ne permettent pas d\u2019établir un classement.",
            )
        ),
    ]
    series = []
    if passed + failed:
        files, planned = _denominators(report.runs)
        this_report = _tr("This report", "Ce rapport")
        if files:
            series.append((this_report, _tr("All generated files", "Tous les fichiers générés"), passed, files))
        if planned and planned != files:
            series.append((this_report, _tr("All planned attempts", "Toutes les tentatives prévues"), passed, planned))
        series.append((this_report, _tr("Refold selection", "Sélection pour le repliement"), passed, total))
        story.append(
            _text(
                _tr(
                    "All local rows use the same confirmed two-of-three passes. Generated files include unreadable "
                    "outputs. Planned attempts also include missing outputs. "
                    "The selection includes unresolved designs. "
                    "Unavailable totals are omitted.",
                    "Toutes les lignes de résultats locaux utilisent les "
                    "mêmes réussites confirmées selon la règle des deux "
                    "sur trois. Le nombre de fichiers générés inclut les fichiers illisibles. Le nombre de tentatives "
                    "prévues tient aussi compte des fichiers manquants. La sélection inclut les conceptions dont le "
                    "résultat est indéterminé. Les totaux non disponibles sont omis.",
                ),
                _SMALL,
            )
        )
    else:
        story.append(
            _text(
                _tr(
                    "No local pass rate is available for comparison.",
                    "Aucun taux de réussite local n\u2019est disponible pour la comparaison.",
                ),
                _SUB,
            )
        )
    for item in benchmarks:
        method = item.method
        if _french() and item in DEFAULT_BENCHMARKS and method == "Two-of-three predictor passes":
            method = "Réussites selon deux prédicteurs sur trois"
        series.append((item.name, method, item.passed, item.total))
    if series:
        story.append(
            _table(
                (
                    _tr("Series", "Série"),
                    _tr("Basis or method", "Base de calcul ou méthode"),
                    _tr("Passes", "Réussites"),
                    "Total",
                    _tr("Pass rate", "Taux de réussite"),
                ),
                (142, 179, 60, 60, 77),
                [(name, method, p, n, _rate(p, n)) for name, method, p, n in series],
                labels=2,
                rate=True,
            )
        )
    rate_label = _tr("Overall pass rate", "Taux de réussite global")
    for item in benchmarks:
        overall = item.passed / item.total if item.total else None
        if review_layout:
            heading = [_benchmark_heading(item)]
        else:
            source = f"Source  /  {item.source or _tr('Not supplied', 'Non fournie')}"
            if item.targets:
                source = f"{rate_label} {_rate(item.passed, item.total)}   ·   {source}"
            heading = [_text(item.name, _SECTION), _text(source, _SMALL)]
        if not item.targets:
            story.append(KeepTogether(heading))
            continue
        if review_layout:
            series_rate = _rate(item.passed, item.total)
            heading.append(
                _text(
                    _tr(
                        "Each bar shows the share passing for one reference target. "
                        f"The vertical line marks the overall rate for this series ({series_rate}).",
                        "Chaque barre indique le taux de réussite pour une cible de référence. "
                        f"La ligne verticale indique le taux global de réussite pour cette série ({series_rate}).",
                    ),
                    _SMALL,
                )
            )
        # A long title or source can expand into many lines of glyph fallback text.
        # Print it in full once, then repeat a compact series label with the axis.
        if sum(part.wrap(WIDTH, 666)[1] for part in heading) > 240:
            story.extend(heading)
            heading = [_text(f"{item.name}   /   {rate_label} {_rate(item.passed, item.total)}", _LABEL)]
        rows = []
        for row in item.targets:
            if not row.total:
                bar = "—"
            elif review_layout:
                bar = RatePlot(198, row.passed / row.total, reference=overall)
            else:
                bar = _Segments(149, ((row.passed, GREEN),), row.total)
            rows.append((row.label, bar, row.passed, row.total, _rate(row.passed, row.total)))
        axis = (
            PercentScale(198)
            if review_layout
            else _tr("Share passing (0 to 100%)", "Taux de réussite (0 à 100\u00a0%)")
        )
        story.append(
            _table(
                (
                    _tr("Reference target", "Cible de référence"),
                    axis,
                    _tr("Passes", "Réussites"),
                    "Total",
                    _tr("Pass rate", "Taux de réussite"),
                ),
                (123, 210, 60, 60, 65) if review_layout else (156, 162, 63, 64, 73),
                rows,
                labels=2,
                rate=True,
                series_heading=heading,
            )
        )
    return story


_BAR = ParagraphStyle("Bar heading", parent=_NAME, textColor=WHITE, fontSize=10)
_BAR_LINK = ParagraphStyle("Bar link", parent=_BAR, fontSize=9, alignment=TA_RIGHT)
_AMBER = HexColor("#ad610b")


class _Segments(Flowable):
    """A vector bar with a shared denominator, accompanied by printed counts."""

    def __init__(self, width: int, parts: Sequence[tuple[int, Color]], total: int, *, track: Color = LIGHT):
        super().__init__()
        self.width = width
        self.height = 8
        self.parts = parts
        self.total = total
        self.track = track

    def draw(self) -> None:
        self.canv.setFillColor(self.track)
        self.canv.rect(0, 0, self.width, self.height, fill=1, stroke=0)
        if not self.total:
            return
        left = 0.0
        for count, color in self.parts:
            if not count:
                continue
            amount = count / self.total * self.width
            self.canv.setFillColor(color)
            self.canv.rect(left, 0, amount, self.height, fill=1, stroke=0)
            left += amount


def _run_label(index: int, run: RunReport) -> str:
    identity = "   /   ".join(part for part in (_target_label(run.target), run.entry_id) if part) or _tr(
        "Unknown", "Inconnu"
    )
    chain = f"    ·    {_tr('Chain or entity', 'Chaîne ou entité')} {run.chain}" if run.chain else ""
    return f"{_tr('Run', 'Exécution')} {index:02}    ·    {identity}{chain}"


def _predictors(votes: dict[str, tuple[int, int, int]]) -> Table:
    colors = (GREEN, HexColor("#af4632"), _AMBER)
    rows = [
        [
            _tr("Predictor", "Prédicteur"),
            _tr("Pass", "Réussite"),
            _tr("Fail", "Échec"),
            _tr("Untested", "Non testé"),
            _tr("Vote distribution", "Répartition des votes"),
        ]
    ]
    for method, counts in votes.items():
        label = f"{_display_label(method)}    /    {method}"
        bar = _Segments(134, tuple(zip(counts, colors, strict=True)), sum(counts))
        rows.append([_text(label, _CELL), *counts, bar])
    return Table(
        rows,
        colWidths=[179, 51, 51, 78, WIDTH - 359],
        style=TableStyle(
            [
                ("FONT", (0, 0), (-1, -1), "Helvetica-Bold", 9, 11),
                ("FONT", (0, 0), (-1, 0), "Helvetica-Bold", 8, 10),
                ("TEXTCOLOR", (0, 0), (-1, -1), INK),
                *(("TEXTCOLOR", (i, 0), (i, -1), color) for i, color in enumerate(colors, 1)),
                ("BACKGROUND", (0, 0), (-1, 0), HexColor("#f1f6f4")),
                ("LINEBELOW", (0, 0), (-1, -1), 0.4, LINE),
                *_cell_layout(10, 4),
                ("ALIGN", (1, 0), (3, -1), "CENTER"),
            ]
        ),
    )


def _run_card(index: int, run: RunReport, cell: Callable[[str, ParagraphStyle], Paragraph]) -> LongTable:
    heading = text_markup(scrub_for_upload(_run_label(index, run)))
    name = RunHeading(index, heading, _BAR)
    link = _tr("View metrics", "Voir les mesures")
    jump = Paragraph(f'<link href="#metrics-{index}"><u>{link}</u></link>', _BAR_LINK) if run.readings else ""
    readable = run.generated if run.counts_available else None
    screened = run.screened if run.counts_available else None
    stats = _count_strip(
        (
            _tr("Readable designs", "Conceptions lisibles"),
            _tr("Screened designs", "Conceptions criblées"),
            _tr("Flagged axes", "Axes signalés"),
            _tr("Untested axes", "Axes non testés"),
        ),
        (readable, screened, run.hit_count, run.untested_count),
    )
    rows = [[name, "", jump], [stats, "", ""]]
    styles = [
        ("SPAN", (0, 0), (1, 0)),
        ("BACKGROUND", (0, 0), (-1, 0), INK),
        ("BACKGROUND", (0, 2), (-1, -1), WHITE),
        *_cell_layout(10, 5),
        ("LINEBELOW", (0, 2), (-1, -1), 0.4, LINE),
        ("BOX", (0, 0), (-1, -1), 0.4, LINE),
    ]
    full_width = {1}
    if run.screen_call:
        flagged = dict.fromkeys(
            _display_label(r.method.split(" / ")[0])
            for r in run.readings
            if r.scope in {"Run", "Aggregate"} and r.outcome == "hit" and r.method != "Screen call"
        )
        result = _record_result(run.screen_call)
        if flagged and len(flagged) <= 8:
            result = cell(f"{_outcome_label(run.screen_call)}    /    {', '.join(flagged)}", _NAME)
        rows.append([cell(_tr("Screen result", "Résultat du criblage"), _NAME), result, ""])
    if readable and screened is not None and 0 <= screened <= readable:
        coverage = _Segments(170, ((screened, BLUE),), readable)
        caption = cell(
            _tr(
                f"{screened:,} of {readable:,} with a matching record",
                f"{_count(screened)} sur {_count(readable)} avec une fiche correspondante",
            ),
            _CELL,
        )
        line = Table([[coverage, caption]], colWidths=[186, 198], style=TableStyle(_cell_layout(0, 0)))
        rows.append([cell(_tr("Screen coverage", "Couverture du criblage"), _NAME), line, ""])
    if run.methods:
        methods = [_display_label(scrub_for_upload(method)) for method in run.methods]
        for i, group in enumerate(batched(methods, 10)):
            label = _tr("More screens", "Autres criblages") if i else _tr("Selected screens", "Criblages sélectionnés")
            rows.append([cell(label, _NAME), cell("   ·   ".join(group), _CELL), ""])
    ref = run.refolds
    total = ref.passed + ref.failed + ref.unresolved if ref else 0
    if ref and total:
        result = (
            _tr(f"{ref.passed:,} / {total:,} passed", f"Réussites\u00a0: {_count(ref.passed)} / {_count(total)}")
            + f" ({_rate(ref.passed, total)})"
            if ref.passed + ref.failed
            else _tr("Pass rate unavailable", "Taux de réussite non disponible")
        )
        detail = _tr(
            f"{result}    ·    {ref.failed:,} failed    ·    {ref.unresolved:,} unresolved",
            f"{result}    ·    Échecs\u00a0: {_count(ref.failed)}    ·    "
            f"Résultats indéterminés\u00a0: {_count(ref.unresolved)}",
        )
        rows.append([cell(_tr("Two of three", "Deux sur trois"), _NAME), cell(detail, _CELL), ""])
        if ref.votes:
            full_width.add(len(rows))
            rows.append([_predictors(ref.votes), "", ""])
    else:
        empty = _tr("No refold outcomes recorded.", "Aucun résultat de repliement enregistré.")
        rows.append([cell(_tr("Refolding", "Repliement"), _NAME), cell(empty, _CELL), ""])

    reasons = {}
    for reading in run.readings:
        status = _status_key(reading.outcome)
        if reading.scope not in {"Run", "Aggregate"} or status not in {"untested", "skipped"}:
            continue
        method = _method_label(reading.method)
        if status == "skipped":
            method += _tr(" (skipped)", " (méthode omise)")
        for field in reading.details:
            key, sep, reason = field.partition(" = ")
            # Skipped methods save their reason directly, without a "blocker = " prefix.
            if not sep and status == "skipped":
                reason = field
            elif not key.endswith("blocker"):
                continue
            if reason:
                reasons.setdefault(reason, []).append(method)
    blockers = [
        f"<b>{text_markup(_display_label(scrub_for_upload(reason)))}</b> &nbsp; / &nbsp; "
        + text_markup(scrub_for_upload(", ".join(group)))
        for reason, methods in reasons.items()
        for group in batched(dict.fromkeys(methods), 4)
    ]
    for i, paragraph in enumerate(_detail_blocks(blockers, width=384, limit=10)):
        label = _tr("More blockers", "Autres obstacles") if i else _tr("Reported blockers", "Obstacles signalés")
        rows.append([cell(label, _NAME), paragraph, ""])

    repeated = {f"Saved screen call was {run.screen_call}."}
    if run.untested_count:
        noun = "axis" if run.untested_count == 1 else "axes"
        repeated.add(f"{run.untested_count} screening {noun} remained untested.")
    for note in run.notes:
        if note not in repeated:
            rows.append([cell(_tr("Run note", "Note sur l\u2019exécution"), _NAME), cell(note, _CELL), ""])
    for i in range(1, len(rows)):
        if i in full_width:
            for side in ("TOP", "BOTTOM", "LEFT", "RIGHT"):
                styles.append((f"{side}PADDING", (0, i), (-1, i), 0))
        styles.append(("SPAN", (0 if i in full_width else 1, i), (-1, i)))
    return LongTable(rows, colWidths=[114, WIDTH - 212, 98], repeatRows=1, spaceAfter=14, style=TableStyle(styles))


def _details(runs: Sequence[RunReport]) -> list[Flowable]:
    story: list[Flowable] = [
        _text(_tr("Screening by run", "Criblage par exécution"), _TITLE),
        _text(
            _tr(
                "Coverage counts readable designs with a saved screen. "
                "Each design counts once in the two-of-three result.",
                "La couverture correspond au nombre de conceptions lisibles dont le criblage a été enregistré. "
                "Chaque conception compte une seule fois dans le résultat «\u00a0Deux sur trois\u00a0».",
            ),
            _SMALL,
        ),
    ]
    cell = lru_cache(maxsize=64)(_text)
    for i, run in enumerate(runs, 1):
        card = _run_card(i, run, cell)
        # Let an oversized first card split below its title, instead of stranding the introduction.
        story.append(card if i == 1 else KeepTogether([card]))
    return story


_RECORD = ParagraphStyle("Record label", parent=_CELL, leading=12)
_READING = ParagraphStyle("Reading", parent=_CELL, textColor=MUTED, leading=12)
_OUTCOME = ParagraphStyle("Outcome", parent=_NAME, leading=11)
_METHOD_NAMES = {
    "esmfold2": "ESMFold2",
    "boltz2_msa": "Boltz-2",
    "opendde": "OpenDDE",
    "mhc_class_i": "MHC class I",
    "mhc_class_ii": "MHC class II",
    "mhc_i": "MHC I",
    "mhc_ii": "MHC II",
    "ppi": "PPI",
    "dna": "DNA",
    "biotite_sasa_kdtree_v3": "Biotite SASA KDTree v3",
    "cctbx_molprobity_geometry_v1": "CCTBX MolProbity geometry v1",
    "pdbcheck_0_1_0_interchain_heavy_atom": "PDBCheck 0.1.0 interchain heavy-atom contacts",
    "wwpdb_ccd_ideal_bond_angle_v1": "wwPDB CCD ideal bond-angle geometry v1",
    "cctbx_geostd_intracomponent_bond_angle_v1": "CCTBX geostd calibrated bond-angle restraints",
    "target_interface_attribution": "Target construct interface attribution",
    "ada": "ADA",
    "proteome_offtarget": "Proteome off-target",
    "molprobity_geometry": "MolProbity geometry",
    "pdbcheck": "PDBCheck interchain contacts",
    "bond_angle": "Bond-angle geometry (wwPDB CCD, degrees)",
    "gravy": "GRAVY",
    "aggrescan": "AGGRESCAN",
    "psea": "P-SEA",
}
_FIELD_LABELS = {
    "ipsae_min": "ipSAE (min)",
    "iptm": "ipTM",
    "target_aligned_binder_ca_rmsd": "Target-aligned binder C\N{GREEK SMALL LETTER ALPHA} pose RMSD (Å)",
    "target_ca_rmsd": "Target C\N{GREEK SMALL LETTER ALPHA} RMSD (Å)",
    "ipsae_target_to_binder": "ipSAE from target to binder",
    "ipsae_binder_to_target": "ipSAE from binder to target",
    "pre_oracle_pass": "Pre-oracle pass",
    "gravy": "GRAVY",
    "ic50": "IC50",
}
_FRENCH_METHOD_NAMES = {
    "Screen call": "Résultat du criblage",
    "Saved structure screen": "Criblage structural enregistré",
    "residue_counts": "Nombre de résidus",
    "atom_counts": "Nombre d\u2019atomes",
    "residue_composition": "Composition en résidus",
    "mhc_class_i": "MHC de classe I",
    "mhc_class_ii": "MHC de classe II",
    "cctbx_molprobity_geometry_v1": "Géométrie CCTBX MolProbity v1",
    "pdbcheck_0_1_0_interchain_heavy_atom": "PDBCheck 0.1.0 · Contacts entre atomes lourds de différentes chaînes",
    "wwpdb_ccd_ideal_bond_angle_v1": "wwPDB CCD · Géométrie idéale des angles de liaison v1",
    "cctbx_geostd_intracomponent_bond_angle_v1": "CCTBX geostd · Contraintes étalonnées des angles de liaison",
    "target_interface_attribution": "Attribution de l\u2019interface du construit cible",
    "proteome_offtarget": "Effets hors cible dans le protéome",
    "molprobity_geometry": "Géométrie MolProbity",
    "pdbcheck": "PDBCheck · Contacts entre chaînes",
    "bond_angle": "Géométrie des angles de liaison (CCD du wwPDB, degrés)",
}
_FRENCH_FIELD_LABELS = {
    "value": "Valeur",
    "count": "Nombre",
    "score": "Score",
    "target_aligned_binder_ca_rmsd": "RMSD de pose du liant (C\N{GREEK SMALL LETTER ALPHA}, cible alignée) (Å)",
    "target_ca_rmsd": "RMSD des C\N{GREEK SMALL LETTER ALPHA} de la cible (Å)",
    "ipsae_target_to_binder": "ipSAE de la cible vers le liant",
    "ipsae_binder_to_target": "ipSAE du liant vers la cible",
    "pre_oracle_pass": "Réussite avant l\u2019oracle",
}


def _field_label(key: str) -> str:
    label = _FIELD_LABELS.get(key, _METHOD_NAMES.get(key, key.replace("_", " ")))
    return _tr(label, _FRENCH_FIELD_LABELS.get(key, _FRENCH_METHOD_NAMES.get(key, label)))


def _display_label(value: str) -> str:
    """Preserve case in identifiers and metric units while removing source delimiters."""
    label = _METHOD_NAMES.get(value, value.replace("_", " "))
    label = _tr(label, _FRENCH_METHOD_NAMES.get(value, label))
    return label[:1].upper() + label[1:]


def _method_label(method: str) -> str:
    return " / ".join(_display_label(part) for part in scrub_for_upload(method).split(" / "))


def _metric_detail(field: str) -> str:
    """Restrict markup to the report's own formatting, including on unfamiliar screens."""
    key, sep, value = scrub_for_upload(field).partition(" = ")
    if not sep:
        return text_markup(key.replace("_", " "))
    label = _field_label(key)
    # Keep label, value, sign, precision and supplied unit together in the PDF text.
    color = "#874309" if key.endswith("blocker") else "#1c3637"
    if key.endswith("blocker"):
        # A field heading describes the scope. The value carries the actual blocker code.
        if key == "blocker":
            label = _tr("Reason", "Motif")
        elif key.endswith("_blocker"):
            scope = _display_label(key.removesuffix("_blocker"))
            label = _tr(f"{scope} blocker", f"Obstacle pour {scope}")
        value = value.replace("_", " ")
    return f'{text_markup(label)} = <font name="Helvetica-Bold" color="{color}">{text_markup(value)}</font>'


def _metric_lines(fields: Sequence[str]) -> Iterator[str]:
    """Lay out adjacent counts compactly, without combining values or methods."""
    for group, items in groupby(fields, key=lambda field: field.partition(" / ")[0]):
        if group not in {"residue_counts", "atom_counts", "residue_composition"}:
            for item in items:
                yield _metric_detail(item)
            continue
        for batch in batched(items, 4):
            values = (_metric_detail(item.removeprefix(group + " / ")) for item in batch)
            caption = _tr(
                _display_label(group),
                {
                    "residue_counts": "Nombre de résidus",
                    "atom_counts": "Nombre d\u2019atomes",
                    "residue_composition": "Composition en résidus",
                }[group],
            )
            yield caption + " &nbsp; " + " &nbsp; &nbsp; ".join(values)


def _detail_blocks(lines: Iterable[str], *, width: float, limit: int) -> Iterator[Paragraph]:
    """Keep a method and status beside each portion of even a very long observation."""
    for batch in batched(lines, limit):
        block = _ReportParagraph("<br/>".join(batch), _READING)
        while block.wrap(width, 300)[1] > 300:
            first, block = block.split(width, 300)
            yield first
        yield block


def _status_key(result: str) -> str:
    """Group equivalent spellings in the chart without changing the original records."""
    return " ".join(result.casefold().replace("_", " ").split())


_FRENCH_OUTCOMES = {
    "recorded": "Enregistré",
    "untested": "Non testé",
    "skipped": "Omis",
    "pass": "Réussite",
    "passed": "Réussite",
    "fail": "Échec",
    "failed": "Échec",
    "clear": "Aucun signal",
    "hit": "Signal détecté",
    "axis hit": "Axe signalé",
    "screened clear": "Aucun axe signalé",
    "unresolved": "Indéterminé",
    "not evaluated": "Non évalué",
    "unavailable": "Non disponible",
    "partial": "Partiel",
    "error": "Erreur",
    "unknown": "Inconnu",
}


def _outcome_label(result: str) -> str:
    if _french() and (label := _FRENCH_OUTCOMES.get(_status_key(result))):
        return label
    return _display_label(result)


def _scope_label(scope: str) -> str:
    """Translate display labels only. Keep the original scope for links and lookups."""
    if _french():
        kind, _, number = scope.partition(" ")
        if kind in {"Sample", "Design"} and number.isdecimal():
            return ("Échantillon " if kind == "Sample" else "Conception ") + number
        return {"Run": "Exécution", "Aggregate": "Ensemble", "Separate record": "Fiche distincte"}.get(scope, scope)
    return scope


def _outcome_color(result: str) -> str:
    status = _status_key(result)
    if status in {"fail", "failed", "error"}:
        return "#9a3725"
    if status in {"untested", "not evaluated", "unavailable", "skipped", "unresolved", "partial"}:
        return "#874309"
    return "#006c5a" if status in {"pass", "passed", "clear"} else "#254f79"


def _record_result(result: str) -> Paragraph:
    color = _outcome_color(result)
    label = text_markup(_outcome_label(scrub_for_upload(result)))
    return _ReportParagraph(f'<font color="{color}">&#8226; &nbsp;{label}</font>', _OUTCOME)


def _count_strip(labels: tuple[str, ...], counts: tuple[int | None, ...]) -> Table:
    return Table(
        [
            [_count(n) if n is not None else "—" for n in counts],
            list(labels),
        ],
        colWidths=[WIDTH / 4] * 4,
        rowHeights=[27, 19],
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), MINT),
                ("LINEBEFORE", (1, 0), (-1, 1), 1, PAPER),
                ("LEFTPADDING", (0, 0), (-1, -1), 11),
                ("FONT", (0, 0), (-1, 0), "Helvetica-Bold", 16, 18),
                ("FONT", (0, 1), (-1, 1), "Helvetica", 9, 11),
                ("TEXTCOLOR", (0, 0), (-1, 0), GREEN),
                ("TEXTCOLOR", (0, 1), (-1, 1), INK),
                ("BOTTOMPADDING", (0, 0), (-1, 0), 0),
                ("BOTTOMPADDING", (0, 1), (-1, 1), 6),
            ]
        ),
    )


def _status_chart(counts: Counter[str]) -> Table:
    """Count saved rows by their own status without converting any scores to shared units."""
    entries = counts.most_common(8)
    maximum = entries[0][1]
    columns = (len(entries) + 1) // 2
    rows = []
    for i in range(columns):
        row = []
        for outcome, count in entries[i::columns]:
            label = _text(_outcome_label(outcome), _CELL)
            bar = _Segments(103, ((count, HexColor(_outcome_color(outcome))),), maximum)
            row.extend([label, bar, _text(_count(count), _NUMBER)])
        rows.append(row if len(row) == 6 else [*row, "", "", ""])
    return Table(
        rows,
        colWidths=[105, 114, WIDTH / 2 - 219] * 2,
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), WHITE),
                ("LINEBEFORE", (3, 0), (3, -1), 1, MINT),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 10),
                ("LEFTPADDING", (1, 0), (1, -1), 3),
                ("LEFTPADDING", (4, 0), (4, -1), 3),
                ("TOPPADDING", (0, 0), (-1, -1), 3),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
            ]
        ),
        spaceAfter=7,
    )


_RecordRow = tuple[Paragraph, Paragraph, Paragraph]
_RECORD_WIDTHS = (149, 91, WIDTH - 240)
_LEFT_PAD, _RIGHT_PAD, _VERTICAL_PAD = 8, 6, 5
_CONTENT_WIDTHS = tuple(width - _LEFT_PAD - _RIGHT_PAD for width in _RECORD_WIDTHS)


def _record_rows(index: int, run: RunReport, review_layout: bool) -> Iterator[_RecordRow]:
    # All reuse is local to this table. The name key includes any figure link and continuation.
    name_cell = lru_cache(maxsize=32)(partial(_ReportParagraph, style=_RECORD))
    result_cell = lru_cache(maxsize=16)(_record_result)
    method_label = lru_cache(maxsize=64)(_method_label)
    blocks = partial(_detail_blocks, width=_CONTENT_WIDTHS[2], limit=8)

    @lru_cache(maxsize=16)
    def short_details(fields: tuple[str, ...]) -> tuple[Paragraph, ...]:
        return tuple(blocks(_metric_lines(fields)))

    # Link only an exact, unique sample label within this run. File-order labels are not sample numbers.
    counts = Counter(panel.label for panel in run.structures)
    figures = {
        panel.label: f"figure-{index}-{number}"
        for number, panel in enumerate(run.structures, 1)
        if panel.label.startswith("Sample ") and counts[panel.label] == 1
    }
    for record in run.readings:
        method = text_markup(method_label(record.method))
        scope = text_markup(_display_label(_scope_label(scrub_for_upload(record.scope))))
        if destination := figures.get(record.scope):
            if review_layout:
                scope = f"<u>{scope} · Structure</u>"
            scope = f'<link href="#{destination}">{scope}</link>'
        result = result_cell(record.outcome)
        fields = record.details or (_tr("No additional values", "Aucune valeur supplémentaire"),)
        # Keep large observations streaming, even when one field spans many pages.
        short = isinstance(fields, tuple) and len(fields) <= 8 and sum(map(len, fields)) <= 512
        details = short_details(fields) if short else blocks(_metric_lines(fields))
        for start, detail in enumerate(details):
            continuation = _tr("  ·  continued", "  ·  suite") if start else ""
            name = name_cell(f'<b>{method}</b><br/><font color="#006c5a" size="8">{scope}{continuation}</font>')
            yield name, result, detail


class _RecordTable(LongTable):
    """Let ReportLab find the page boundary, then refill just the unprinted portion."""

    def __init__(self, data: list, *args, refill: Callable[[int], LongTable] | None = None, **kwargs):
        super().__init__(data, *args, **kwargs)
        self.row_count = len(data)
        self.refill = refill

    def split(self, availWidth: float, availHeight: float) -> list[LongTable]:
        parts = super().split(availWidth, availHeight)
        if len(parts) == 2 and self.refill:
            parts[1] = self.refill(parts[0].row_count)
        return parts


def _record_table(
    header: tuple[Paragraph, str, Paragraph],
    records: Iterator[_RecordRow],
    pending: Sequence[_RecordRow] = (),
    *,
    summary: Flowable | None = None,
) -> LongTable:
    # A 666-point frame holds fewer than 32 rows even at 22 points per row.
    # A full buffer must split. Reuse the unplaced rows and consume the iterator only once.
    limit = 32
    rows = [*pending, *islice(records, limit - len(pending))]

    # On the opening page, keep the run and its links above the summary, even
    # when the first measurement needs a page of its own. Continuations omit
    # the summary and repeat both the identity and the column headings.
    columns = 2 if summary else 1
    first = columns + 1
    # Each data cell is a single paragraph. Measure it once at its final width so
    # ReportLab can paginate and split without sizing every data row again.
    heights = [
        max(cell.wrap(width, 666)[1] for cell, width in zip(row, _CONTENT_WIDTHS, strict=True)) + 2 * _VERTICAL_PAD
        for row in rows
    ]

    def refill(printed_rows: int) -> LongTable:
        # The column headings travel with the first record. A summary-only
        # page therefore has one fewer row than the complete header.
        printed = max(0, printed_rows - first)
        return _record_table(header, records, rows[printed:])

    # ReportLab carries the dividing rule over an ordinary page split. Restore it on a refilled table too.
    divider = HexColor("#d1dfd9")
    continued = [("LINEABOVE", (0, first), (-1, first), 0.35, divider)] if pending else []
    opening = []
    if summary:
        opening = [
            ("SPAN", (0, 1), (-1, 1)),
            ("LEFTPADDING", (0, 1), (-1, 1), 0),
            ("RIGHTPADDING", (0, 1), (-1, 1), 0),
            ("NOSPLIT", (0, columns), (-1, first)),
        ]
    return _RecordTable(
        [
            header,
            *([[summary, "", ""]] if summary else []),
            [
                _tr("Screen or method", "Criblage ou méthode"),
                _tr("Result", "Résultat"),
                _tr("Measurements and notes", "Mesures et notes"),
            ],
            *rows,
        ],
        colWidths=_RECORD_WIDTHS,
        rowHeights=[None] * first + heights,
        refill=refill if summary or len(rows) == limit else None,
        repeatRows=1 if summary else 2,
        style=TableStyle(
            [
                ("SPAN", (0, 0), (1, 0)),
                ("BACKGROUND", (0, 0), (-1, 0), MINT),
                ("BACKGROUND", (0, columns), (-1, columns), INK),
                ("TEXTCOLOR", (0, columns), (-1, columns), WHITE),
                ("FONT", (0, columns), (-1, columns), "Helvetica-Bold", 9, 11),
                ("ROWBACKGROUNDS", (0, first), (-1, -1), (WHITE, HexColor("#f3f7f5"))),
                *continued,
                ("LINEBELOW", (0, first), (-1, -1), 0.35, divider),
                ("LINEBEFORE", (2, first), (2, -1), 0.35, divider),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), _LEFT_PAD),
                ("RIGHTPADDING", (0, 0), (-1, -1), _RIGHT_PAD),
                ("TOPPADDING", (0, 0), (-1, -1), _VERTICAL_PAD),
                ("BOTTOMPADDING", (0, 0), (-1, -1), _VERTICAL_PAD),
                *opening,
            ]
        ),
    )


def _measurements(runs: Sequence[RunReport], review_layout: bool) -> list[Flowable]:
    story: list[Flowable] = []
    for index, run in enumerate(runs, 1):
        if not run.readings:
            continue
        if story:
            story.append(PageBreak())
        back = _tr("Back to run", "Retour à l\u2019exécution")
        links = f'<link href="#screen-run-{index}"><u>{back} {index:02}</u></link>'
        if review_layout:
            overview = _tr("Overview", "Vue d\u2019ensemble")
            links += f' &nbsp; / &nbsp; <link href="#{_OVERVIEW}"><u>{overview}</u></link>'
        header = (_text(_run_label(index, run), _NAME), "", _ReportParagraph(links, _RIGHT_LABEL))
        counts = Counter(_status_key(item.outcome) for item in run.readings)
        samples = {item.scope for item in run.readings if item.scope.startswith("Sample ")}
        summary = _count_strip(
            (
                _tr("Saved records", "Fiches enregistrées"),
                _tr("Numbered samples", "Échantillons numérotés"),
                _tr("Untested records", "État «\u00a0Non testé\u00a0»"),
                _tr("Skipped records", "État «\u00a0Omis\u00a0»"),
            ),
            (len(run.readings), len(samples), counts["untested"], counts["skipped"]),
        )
        chart_title = (
            _tr("Most frequent record statuses", "États les plus fréquents des fiches")
            if len(counts) > 8
            else _tr("Records by status", "Fiches par état")
        )
        note = _tr(
            "Each record counts once. Recorded means a value was saved. Only an explicit verdict indicates a pass.",
            "Chaque fiche compte une seule fois. La mention «\u00a0Enregistré\u00a0» "
            "signifie qu\u2019une valeur a été enregistrée. "
            "Seul un verdict explicite indique une réussite.",
        )
        if any(r.scope == "Separate record" for r in run.readings):
            note += _tr(
                " Separate records have no verified sample match.",
                " Aucune correspondance avec un échantillon n\u2019a été vérifiée pour les fiches distinctes.",
            )
        title = _tr("Additional screening metrics", "Mesures de criblage supplémentaires")
        story.append(Paragraph(f'<a name="metrics-{index}"/>{title}', _TITLE))
        # Leave room in the frame for the title and a multi-line run identifier.
        intro = KeepInFrame(
            WIDTH, 470, [summary, _text(chart_title, _SECTION), _status_chart(counts), _text(note, _SMALL)]
        )
        story.append(_record_table(header, _record_rows(index, run, review_layout), summary=intro))
    return story


def _historical_rate(counts: tuple[int, int]) -> str:
    passed, total = counts
    return f"{passed}/{total} ({_rate(passed, total)})"


def _historical_pair(plain: tuple[int, int], conditioned: tuple[int, int]) -> tuple[Flowable, ...]:
    """Use the same order and colors for the paired bars and their printed fractions."""

    def label(counts: tuple[int, int], color: Color) -> Paragraph:
        return _text(_historical_rate(counts), ParagraphStyle("Fraction", parent=_RATE, textColor=color))

    rates = (passed / total if total else None for passed, total in (plain, conditioned))
    return RatePlot(126, *rates), label(plain, BLUE), label(conditioned, GREEN)


def _contact_label(outcome: str) -> str:
    if not _french():
        return outcome
    return {
        "Contact in the generated design": "Contact dans la conception générée",
        "Contact after the initial refold": "Contact après le repliement initial",
        "Contact at both stages": "Contact aux deux étapes",
        "Initial Boltz-2 pass and contact after refolding": (
            "Réussite initiale avec Boltz-2 et contact après le repliement"
        ),
    }.get(outcome, outcome)


def _track_legend() -> Paragraph:
    return Paragraph(
        _tr(
            '<font color="#346795"><b>Upper bar</b> &nbsp; Unconditioned</font>'
            ' &nbsp; &nbsp; / &nbsp; &nbsp; <font color="#006c5a"><b>Lower bar</b> &nbsp; Hotspot-conditioned</font>',
            '<font color="#346795"><b>Barre du haut</b> &nbsp; Sans guidage</font>'
            ' &nbsp; &nbsp; / &nbsp; &nbsp; <font color="#006c5a"><b>Barre du bas</b> &nbsp; Avec guidage</font>',
        ),
        _SMALL,
    )


def _hotspot_comparison(
    runs: Sequence[RunReport], benchmarks: Sequence[Benchmark], review_layout: bool
) -> list[Flowable]:
    from rfproteina.disease.generation_benchmarks import (
        HISTORICAL_HOTSPOT_SCREEN,
        HISTORICAL_PDL1_CONTACT,
    )

    story: list[Flowable] = [
        _text(_tr("Screening with and without hotspots", "Criblage avec et sans guidage par points chauds"), _TITLE),
        _text(
            _tr(
                "The saved instructions determine the generation group. Each run shows its generated file count "
                "and confirmed two-of-three passes. A missing group or an unresolved screen has no pass rate.",
                "Les instructions enregistrées déterminent le groupe de génération. Pour chaque exécution, le rapport "
                "indique le nombre de fichiers générés et le nombre de réussites confirmées selon la règle des deux "
                "sur trois. Aucun taux de réussite n\u2019est fourni si le "
                "groupe est absent ou si le criblage n\u2019a pas "
                "permis de conclure.",
            )
        ),
    ]
    plain_label = _tr("Unconditioned", "Sans guidage")
    conditioned_label = _tr("Hotspot-conditioned", "Avec guidage")
    groups = {}
    unknown = []
    plot_local = False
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
        value = _tr(
            f"Run {i:02} · {files:,} file{'s' if files != 1 else ''} · rate unavailable",
            f"Exécution {i:02} · {_count(files)} fichier{'s' if files > 1 else ''} · taux non disponible",
        )
        rate = None
        if files and ref and (ref.passed or ref.failed):
            value = f"{_tr('Run', 'Exéc.')} {i:02} · {ref.passed}/{files} ({_rate(ref.passed, files)})"
            rate = ref.passed / files
            plot_local = review_layout
        arms[run.hotspot_conditioned].append((value, rate))
    if groups:
        rows = []
        location = (_tr("Target", "Cible"), _tr("Entry / chain or entity", "Entrée / chaîne ou entité"))
        labels = (plain_label, conditioned_label)
        missing = (_tr("Unavailable", "Non disponible"), None)
        unknown_label = _tr("Unknown", "Inconnue")
        for (target, entry, chain, _), (plain, conditioned) in groups.items():
            for offset in range(max(len(plain), len(conditioned))):
                a, first = plain[offset] if offset < len(plain) else missing
                b, second = conditioned[offset] if offset < len(conditioned) else missing
                plot = (RatePlot(108, first, second),) if plot_local else ()
                rows.append(
                    (_target_label(target) or unknown_label, f"{entry or unknown_label} / {chain or '?'}", *plot, a, b)
                )
        if plot_local:
            story.append(_track_legend())
            story.append(_table((*location, PercentScale(108), *labels), (70, 84, 120, 122, 122), rows, labels=5))
        else:
            story.append(_table((*location, *labels), (80, 94, 172, 172), rows, labels=4))
        if not any(plain and conditioned for plain, conditioned in groups.values()):
            story.append(
                _text(
                    _tr(
                        "No target in these runs has both generation groups. A local comparison is unavailable.",
                        "Dans ces exécutions, aucune cible ne figure dans les deux groupes de génération. "
                        "La comparaison locale est donc impossible.",
                    ),
                    _SMALL,
                )
            )
    if unknown:
        prefix = _tr(
            "Generation group unverified for run numbers ",
            "Groupe de génération non vérifié pour " + ("les exécutions " if len(unknown) > 1 else "l\u2019exécution "),
        )
        story.append(_text(prefix + ", ".join(unknown) + ".", _SMALL))
    if DEFAULT_BENCHMARKS[0] in benchmarks:
        groups_header = (
            PercentScale(126),
            _text(plain_label, ParagraphStyle("First track", parent=_RIGHT_LABEL, textColor=BLUE)),
            _text(conditioned_label, _RIGHT_LABEL),
        )
        story.extend(
            [
                CondPageBreak(140),
                _text(_tr("Historical screening comparison", "Comparaison des criblages antérieurs"), _SECTION),
                _text(
                    _tr(
                        "Initial Boltz-2 screen from the 11 December 2026 comparison report, page 5. "
                        "These historical pass counts use a different method from the two-of-three benchmark.",
                        "Criblage initial avec Boltz-2 présenté à la page 5 du rapport comparatif du 11 décembre 2026. "
                        "Le décompte des réussites reposait alors sur une méthode différente de la règle de référence "
                        "des deux sur trois.",
                    ),
                    _SMALL,
                ),
                _track_legend(),
                _table(
                    (_tr("Target", "Cible"), _tr("Archive input", "Entrée archivée"), *groups_header),
                    (77, 87, 138, 102, 114),
                    [(target, entry, *_historical_pair(a, b)) for target, entry, a, b in HISTORICAL_HOTSPOT_SCREEN],
                    labels=2,
                ),
                # Keep the longer French footnote with the corresponding table.
                CondPageBreak(275 if _french() else 230),
                _text(
                    _tr(
                        "PD-L1 contact on the same target construct",
                        "Contact avec PD-L1 sur la même construction cible",
                    ),
                    _SECTION,
                ),
                _text(
                    _tr(
                        "Historical counts for 5O45, chain A. Both groups were checked at the same designated site.",
                        "Décomptes antérieurs pour 5O45, chaîne A. Les deux groupes ont été vérifiés "
                        "au même site désigné.",
                    ),
                    _SMALL,
                ),
                _track_legend(),
                _table(
                    (_tr("Outcome", "Résultat"), *groups_header),
                    (164, 138, 102, 114),
                    [(_contact_label(outcome), *_historical_pair(a, b)) for outcome, a, b in HISTORICAL_PDL1_CONTACT],
                ),
                _text(
                    _tr(
                        "The historical archive has no equivalent two-of-three result for the unconditioned groups.",
                        "Les archives ne donnent aucun résultat équivalent «\u00a0deux sur trois\u00a0» pour les "
                        "groupes sans guidage.",
                    ),
                    _SMALL,
                ),
            ]
        )
    return story


class _Picture(Flowable):
    """Rasterize at draw time and reuse a repeated target only within this document."""

    def __init__(self, target: tuple[Backbone, ...], binder: tuple[Backbone, ...], width: int, height: int):
        super().__init__()
        self.target, self.binder = target, binder
        self.width, self.height = width, height

    def draw(self) -> None:
        from rfproteina.disease.generation_report_images import ribbon_image

        canvas = self.canv
        key = (self.target, self.width, self.height)
        if not self.binder and canvas.last_target and canvas.last_target[:3] == key:
            reader = canvas.last_target[3]
        else:
            try:
                png = ribbon_image(self.target, self.binder, self.width, self.height)
            except (ValueError, ArithmeticError):
                png = None
            if not png:
                canvas.setFont("Helvetica", 9)
                canvas.setFillColor(MUTED)
                canvas.drawCentredString(
                    self.width / 2,
                    self.height / 2,
                    _tr("No verified coordinates available.", "Aucune coordonnée vérifiée disponible."),
                )
                return
            reader = ImageReader(BytesIO(png))
            if not self.binder:
                canvas.last_target = (*key, reader)
        canvas.drawImage(reader, 0, 0, width=self.width, height=self.height)


def _legend(panel: StructurePanel) -> Paragraph:
    from rfproteina.disease.generation_report_images import BINDER_COLOR, PALETTE

    labels = {
        "H": _tr("H · Helix", "H · Hélice"),
        "E": _tr("E · Sheet strand", "E · Brin de feuillet"),
        "C": _tr("C · Coil", "C · Pelote"),
    }
    if any("?" in chain.codes or not chain.codes for chain in (*panel.source, *panel.target, *panel.binder)):
        labels["?"] = _tr("Unassigned", "Non attribué")
    legend = " &nbsp; &nbsp; ".join(
        f'<font color="{PALETTE[code]}" size="12">&#9632;</font> {label}' for code, label in labels.items()
    )
    if panel.binder:
        binder = _tr("Binder", "Liant")
        legend += f' &nbsp; &nbsp; <font color="{BINDER_COLOR}" size="12">&#9632;</font> <b>{binder}</b>'
    title = _tr("Protein secondary structure", "Structure secondaire des protéines")
    return Paragraph(f"<b>{title}</b> &nbsp; &nbsp; {legend}", _SMALL)


def _illustration(panel: StructurePanel, *, compact: bool) -> Table:
    def caption(title: str, legend: str) -> Paragraph:
        return Paragraph(f"<b>{title}</b> &nbsp; / &nbsp; {text_markup(legend)}", _CELL)

    source_name = _tr("Target", "Cible") if panel.original else _tr("Target from complex", "Cible du complexe")

    def chain_labels(traces: tuple[Backbone, ...]) -> str:
        if not traces:
            return ""
        names = ", ".join(b.chain for b in traces)
        unit = _tr("chains", "chaînes" if len(traces) > 1 else "chaîne")
        return " · " + (names if len(names) <= 12 else f"{len(traces)} {unit}")

    source_name += chain_labels(panel.source)
    binder_name = _tr("Designed binder", "Liant conçu") + chain_labels(panel.binder)
    both = bool(panel.target and panel.binder)
    complex_height = 216 if compact else 248
    note = _tr("Dark blue marks the binder. Views scaled separately.", "Liant en bleu foncé. Échelles distinctes.")
    complex_view = (
        _Picture(panel.target, panel.binder, 506, complex_height)
        if both
        else _text(
            _tr(
                "The target and binder could not both be identified in the saved complex.",
                "Impossible d\u2019identifier à la fois la cible et le liant dans le complexe enregistré.",
            ),
            _SMALL,
        )
    )
    caption_height = None if _french() else 21
    return Table(
        [
            [
                caption(_tr("Disease structure", "Structure associée à la maladie"), source_name),
                caption(_tr("Binder detail", "Détail du liant"), binder_name),
            ],
            [_Picture(panel.source, (), 247, 155), _Picture((), panel.binder, 247, 155)],
            [
                caption(
                    _tr("Bound complex", "Complexe lié"),
                    _tr("Disease structure with binder", "Structure associée à la maladie avec liant"),
                ),
                _text(note if panel.binder else "", _VIEW_NOTE),
            ],
            [complex_view, ""],
        ],
        colWidths=[WIDTH / 2] * 2,
        rowHeights=[caption_height, 161, caption_height, complex_height + 6],
        style=TableStyle(
            [
                ("SPAN", (0, 3), (1, 3)),
                ("BACKGROUND", (0, 0), (-1, -1), WHITE),
                ("BACKGROUND", (0, 0), (-1, 0), MINT),
                ("BACKGROUND", (0, 2), (-1, 2), MINT),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("ALIGN", (0, 1), (-1, 1), "CENTER"),
                ("ALIGN", (0, 3), (-1, 3), "CENTER"),
                ("LINEAFTER", (0, 0), (0, 1), 0.5, LINE),
                ("BOX", (0, 0), (-1, -1), 0.5, LINE),
            ]
        ),
        spaceAfter=7,
    )


def _confidence(panel: StructurePanel, votes: dict[str, str]) -> Table:
    """Present saved scores directly below the corresponding complex, one method per row."""
    heading = _tr("Refold confidence", "Fiabilité du repliement")
    if not votes:
        unavailable = _tr(
            "No verified refold scores are available for this sample.",
            "Aucun score de repliement vérifié n\u2019est disponible pour cet échantillon.",
        )
        heading_width = 130 if _french() else 112
        return Table(
            [[heading, unavailable]],
            colWidths=[heading_width, WIDTH - heading_width],
            rowHeights=[26],
            spaceAfter=7,
            style=TableStyle(
                [
                    ("BACKGROUND", (0, 0), (-1, 0), MINT),
                    ("FONT", (0, 0), (-1, 0), "Helvetica", 9),
                    ("FONTNAME", (0, 0), (0, 0), "Helvetica-Bold"),
                    ("TEXTCOLOR", (0, 0), (-1, 0), INK),
                    ("VALIGN", (0, 0), (-1, 0), "MIDDLE"),
                ]
            ),
        )

    names = {method: _METHOD_NAMES[method] for method in ("esmfold2", "boltz2_msa", "opendde")}
    pose_label = _field_label("target_aligned_binder_ca_rmsd")
    rows = [[heading, _tr("Result", "Résultat"), "ipSAE (min)", "ipTM", pose_label]]
    styles = [
        ("BACKGROUND", (0, 0), (-1, 0), INK),
        ("TEXTCOLOR", (0, 0), (-1, 0), WHITE),
        ("FONT", (0, 0), (-1, 0), "Helvetica-Bold", 8),
        ("BACKGROUND", (0, 1), (-1, -1), WHITE),
        ("TEXTCOLOR", (0, 1), (-1, -1), INK),
        ("FONT", (0, 1), (-1, -1), "Helvetica-Bold", 9),
        ("ALIGN", (2, 0), (-1, -1), "RIGHT"),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LINEBELOW", (0, 1), (-1, -1), 0.5, LINE),
    ]
    for i, (method, label) in enumerate(names.items(), 1):
        vote = votes.get(method, "untested")
        score = panel.scores.get(method)
        if score and vote in ("pass", "fail"):
            values = [f"{v:.3f}" for v in (score.ipsae_min, score.iptm, score.pose_rmsd)]
            result = _tr(vote.capitalize(), "Réussite" if vote == "pass" else "Échec")
            rows.append([label, result, *values])
            styles.append(("TEXTCOLOR", (1, i), (1, i), GREEN if vote == "pass" else HexColor("#a53d28")))
        else:
            status = _tr("Untested", "Non testé") if vote == "untested" else _tr("Unverified", "Non vérifié")
            rows.append([label, status, "—", "—", "—"])
            styles.extend(
                [
                    ("TEXTCOLOR", (0, i), (-1, i), MUTED),
                    ("FONTNAME", (1, i), (-1, i), "Helvetica"),
                ]
            )
    return Table(
        rows,
        colWidths=[112, 66, 59, 50, WIDTH - 287] if _french() else [110, 80, 73, 64, WIDTH - 327],
        rowHeights=[19, 17, 17, 17],
        style=TableStyle(styles),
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
        canvas.setFillColor(INK)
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
        _text(_tr("Residue", "Résidu"), _LABEL),
        _text(
            _tr(
                f"Binder amino acid sequence   /   Chain {chain}   /   {len(sequence):,} binder residues   /   {label}",
                f"Séquence d\u2019acides aminés du liant   /   Chaîne {chain}   /   "
                f"{_count(len(sequence))} résidu{'s' if len(sequence) > 1 else ''} du liant   /   {label}",
            ),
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
        colWidths=[81, WIDTH - 81],
        repeatRows=1,
        spaceAfter=6,
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), MINT),
                ("BACKGROUND", (0, 1), (-1, -1), WHITE),
                ("LINEBELOW", (0, 0), (-1, -1), 0.5, LINE),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("TOPPADDING", (0, 0), (-1, -1), 5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
            ]
        ),
    )


def _illustrated_designs(runs: Sequence[RunReport], review_layout: bool) -> list[Flowable]:
    story: list[Flowable] = []
    for index, run in enumerate(runs, 1):
        for number, panel in enumerate(run.structures, 1):
            if story:
                story.append(PageBreak())
            label = f"{_tr('Run', 'Exécution')} {index:02}   /   {_scope_label(panel.label)}"
            title = "   /   ".join(x for x in (_target_label(run.target), run.entry_id) if x) or "Structures"
            group = {
                True: _tr("Hotspot-conditioned", "Avec guidage par points chauds"),
                False: _tr("Unconditioned", "Sans guidage par points chauds"),
            }.get(run.hotspot_conditioned)
            chain = f"{_tr('Chain or entity', 'Chaîne ou entité')} {run.chain}" if run.chain else ""
            subtitle = "   ·   ".join(x for x in (label, chain, group) if x)
            votes = run.refolds.sample_votes.get(panel.label, {}) if run.refolds else {}
            heading = _text(
                title,
                _DESIGN_TITLE,
                anchor=f"figure-{index}-{number}",
                destination="" if review_layout else f"screen-run-{index}",
            )
            if review_layout:
                view_run = _tr("View run", "Voir l\u2019exécution")
                links = f'<link href="#screen-run-{index}"><u>{view_run}</u></link>'
                if run.readings:
                    view_metrics = _tr("View metrics", "Voir les mesures")
                    links += f' &nbsp; / &nbsp; <link href="#metrics-{index}"><u>{view_metrics}</u></link>'
                link_width = 158 if _french() else 130
                navigation = Table(
                    [[_text(subtitle, _DESIGN_SUB), Paragraph(links, _RIGHT_LABEL)]],
                    colWidths=[WIDTH - link_width, link_width],
                    style=TableStyle(_cell_layout(0, 0)),
                    spaceAfter=4,
                )
            else:
                navigation = _text(subtitle, _DESIGN_SUB, destination=f"metrics-{index}" if run.readings else "")
            story.extend(
                [
                    heading,
                    navigation,
                    _legend(panel),
                    _illustration(panel, compact=bool(votes)),
                    _confidence(panel, votes),
                ]
            )
            sequences = dict(panel.sequences)
            for backbone in panel.binder:
                if sequence := sequences.get(backbone.chain):
                    story.append(_sequence_table(label, backbone, sequence))
                else:
                    story.append(
                        _text(
                            _tr(
                                f"Binder amino acid sequence unavailable for chain {backbone.chain}.",
                                f"Séquence d\u2019acides aminés du liant "
                                f"non disponible pour la chaîne {backbone.chain}.",
                            ),
                            _SMALL,
                        )
                    )
            if not panel.binder:
                story.append(
                    _text(
                        _tr(
                            "Binder amino acid sequence unavailable. The binder chain was not identified.",
                            "La séquence d\u2019acides aminés du liant n\u2019est pas disponible. "
                            "La chaîne du liant n\u2019a pas été identifiée.",
                        ),
                        _SMALL,
                    )
                )
    return story


def render_generation_report_pdf(
    report: GenerationReport, benchmarks: Sequence[Benchmark], *, review_layout: bool = True, language: str = "en"
) -> bytes:
    """Return a self-contained PDF without reading inputs or writing to a run directory."""
    with report_language(language):
        return _render_report(report, benchmarks, review_layout)


def _render_report(report: GenerationReport, benchmarks: Sequence[Benchmark], review_layout: bool) -> bytes:
    buffer = BytesIO()
    study = pdf_safe_text(scrub_for_upload(" ".join((report.disease or "").split())))
    title = _tr("Binder generation report", "Rapport de génération de liants")
    document = BaseDocTemplate(
        buffer,
        pagesize=letter,
        title=f"{study} - {title}" if study else title,
        author="PROJECT H.U.M.A.N",
        subject=study,
    )
    sections = []
    if benchmarks:
        sections.append(("BENCHMARK COMPARISON", "Benchmarks", _comparisons(report, benchmarks, review_layout)))
    if any(run.structures for run in report.runs):
        sections.append(("ILLUSTRATED DESIGNS", "Structures", _illustrated_designs(report.runs, review_layout)))
    if any(run.structures or run.hotspot_conditioned is not None for run in report.runs):
        sections.append(
            (
                "HOTSPOT CONTACT AND SCREENING SUCCESS",
                "Hotspots",
                _hotspot_comparison(report.runs, benchmarks, review_layout),
            )
        )
    if report.runs:
        sections.append(("SCREENING BY RUN", "Run summaries", _details(report.runs)))
    if any(run.readings for run in report.runs):
        sections.append(("ADDITIONAL SCREENING METRICS", "Measurements", _measurements(report.runs, review_layout)))
    # Destinations are stable across languages, even when translated text
    # causes a section to move to a different page.
    labels = {
        "Benchmarks": "Comparaisons",
        "Structures": "Structures",
        "Hotspots": "Points chauds",
        "Run summaries": "Exécutions",
        "Measurements": "Mesures",
    }
    guide = [(name, _tr(label, labels[label])) for name, label, _ in sections] if review_layout else None
    sections.insert(0, (_OVERVIEW, "Overview", _overview(report, guide)))
    story: list[Flowable] = []
    for name, _, content in sections:
        frame = Frame(MARGIN, 60, WIDTH, 666, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
        document.addPageTemplates(PageTemplate(id=name, frames=frame, onPage=draw_page, onPageEnd=link_page_navigation))
        if story:
            story.extend([NextPageTemplate(name), PageBreak()])
        story.extend(content)
    document.build(story, canvasmaker=partial(ReportCanvas, review_layout=review_layout))
    return buffer.getvalue()
