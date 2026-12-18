"""Page furniture and print navigation for single-pass ReportLab exports."""

from __future__ import annotations

import os
from datetime import date
from functools import lru_cache
from itertools import groupby
from pathlib import Path
from threading import RLock
from typing import TYPE_CHECKING
from xml.sax.saxutils import escape

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import letter
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.cidfonts import UnicodeCIDFont
from reportlab.pdfbase.ttfonts import TTFError, TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import BaseDocTemplate, Flowable, Paragraph

from rfproteina.disease.generation_report_locale import french, tr

if TYPE_CHECKING:
    from reportlab.lib.utils import ImageReader

    from rfproteina.disease.generation_report_structures import Backbone


MARGIN = 47
WIDTH = letter[0] - 2 * MARGIN
INK = HexColor("#1c3637")
GREEN = HexColor("#006c5a")
MUTED = HexColor("#415d5a")
LINE = HexColor("#a9c7bb")
MINT = HexColor("#e1efe9")
PAPER = HexColor("#f8f7f3")
BLUE = HexColor("#346795")
WHITE = HexColor("#ffffff")
LIGHT = HexColor("#e2eae8")
_MASTHEAD = "Humanity's Last Disease  /  Binder generation report"
_SECTIONS_FR = {
    "GENERATION AND PER-TARGET RESULTS": "GÉNÉRATION ET RÉSULTATS PAR CIBLE",
    "BENCHMARK COMPARISON": "COMPARAISON AVEC LES DONNÉES DE RÉFÉRENCE",
    "ILLUSTRATED DESIGNS": "CONCEPTIONS ILLUSTRÉES",
    "HOTSPOT CONTACT AND SCREENING SUCCESS": "CONTACT AVEC LES POINTS CHAUDS ET RÉUSSITE DU CRIBLAGE",
    "SCREENING BY RUN": "CRIBLAGE PAR EXÉCUTION",
    "ADDITIONAL SCREENING METRICS": "MESURES DE CRIBLAGE SUPPLÉMENTAIRES",
}
_MONTHS_FR = ("JANV.", "FÉVR.", "MARS", "AVR.", "MAI", "JUIN", "JUILL.", "AOÛT", "SEPT.", "OCT.", "NOV.", "DÉC.")
_FONT_LOCK = RLock()


def _masthead() -> str:
    return tr(_MASTHEAD, "Humanity's Last Disease  /  Rapport de génération de liants")


def _section(name: str) -> str:
    return tr(name, _SECTIONS_FR.get(name, name))


@lru_cache(maxsize=16)
def _fallback_face(filename: str) -> TTFont | None:
    """Load a local TrueType face once. ReportLab embeds only the characters used."""
    roots = [
        Path("/usr/share/fonts/truetype"),
        Path("/Library/Fonts"),
        Path("/System/Library/Fonts/Supplemental"),
    ]
    if os.name == "nt":
        roots.insert(0, Path(os.environ.get("SYSTEMROOT", "C:/Windows")) / "Fonts")
    elif "WSL_DISTRO_NAME" in os.environ:
        roots.append(Path("/mnt/c/Windows/Fonts"))
    for root in roots:
        path = root / filename
        try:
            if path.is_file():
                face = TTFont("Report-" + path.stem, str(path))
                pdfmetrics.registerFont(face)
                return face
        except (OSError, TTFError):
            continue
    return None


@lru_cache(maxsize=4096)
def _font_for(char: str) -> str | None:
    """Keep ordinary text in the report style. Use a matching face for other scripts."""
    try:
        char.encode("cp1252")
        return None
    except UnicodeEncodeError:
        pass
    code = ord(char)
    if 0x3040 <= code <= 0x30FF:
        candidates, cid = ("YuGothR.ttc", "msgothic.ttc"), "HeiseiKakuGo-W5"
    elif 0xAC00 <= code <= 0xD7AF or 0x1100 <= code <= 0x11FF:
        candidates, cid = ("malgun.ttf", "nanum/NanumGothic.ttf"), "HYGoThic-Medium"
    elif 0x3000 <= code <= 0x9FFF or 0xF900 <= code <= 0xFAFF or 0xFF00 <= code <= 0xFFEF:
        candidates, cid = ("wqy/wqy-zenhei.ttc", "msyh.ttc", "simsun.ttc", "msjh.ttc"), "STSong-Light"
    else:
        candidates, cid = ("dejavu/DejaVuSans.ttf", "Arial Unicode.ttf", "arial.ttf", "seguisym.ttf"), ""
    with _FONT_LOCK:
        for filename in candidates:
            face = _fallback_face(filename)
            if face is not None and face.face.charToGlyph.get(code):
                return face.fontName
        # Standard PDF CJK font collections work on installations without local CJK fonts.
        if cid and cid not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(UnicodeCIDFont(cid))
        return cid


def pdf_safe_text(text: str) -> str:
    """Keep display text and PDF metadata encodable, including damaged saved titles.

    ReportLab can embed a glyph above U+FFFF but its TrueType ToUnicode map then
    contains an invalid hex string. Use a searchable label for those characters
    as well as isolated surrogates and non-printing controls.
    """
    if text.isascii() and text.isprintable():
        return text
    parts = []
    for char in text:
        if char.isspace():
            parts.append(" ")
        elif ord(char) <= 0xFFFF and char.isprintable():
            parts.append(char)
        else:
            parts.append(f"[U+{ord(char):04X}]")
    return "".join(parts)


def text_markup(text: str) -> str:
    """Escape supplied text and style only the runs outside the standard PDF encoding."""
    text = pdf_safe_text(text)
    if text.isascii():
        return escape(text)
    parts = []
    for face, chars in groupby(text, _font_for):
        if face == "":
            parts.extend(f"[U+{ord(char):04X}]" for char in chars)
        else:
            plain = escape("".join(chars))
            parts.append(f'<font name="{face}">{plain}</font>' if face else plain)
    return "".join(parts)


def _study_heading(text: str) -> tuple[float, list[tuple[str, str]]]:
    """Fit the running title using the same character widths and fallbacks as the title page."""
    original = "Helvetica-Bold"
    limit = 180 if french() else 208
    width = 0.0
    runs = []
    for char in pdf_safe_text(text):
        face = _font_for(char)
        glyph = f"[U+{ord(char):04X}]" if face == "" else char
        advance = pdfmetrics.stringWidth(glyph, face or original, 8)
        if width + advance > limit:
            runs.append((original, "..."))
            width += pdfmetrics.stringWidth("...", original, 8)
            break
        runs.append((face or original, glyph))
        width += advance
    groups = groupby(runs, key=lambda item: item[0])
    return width, [(face, "".join(glyph for _, glyph in group)) for face, group in groups]


class ReportCanvas(Canvas):
    """Resolve printed references after layout, without retaining or rendering pages twice."""

    last_target: tuple[tuple[Backbone, ...], int, int, ImageReader] | None = None

    def __init__(self, *args, review_layout: bool = True, **kwargs):
        if french():
            kwargs["lang"] = "fr-CA"
        super().__init__(*args, **kwargs)
        self.review_layout = review_layout
        self.study_heading = lru_cache(maxsize=1)(_study_heading)
        self.section_pages: dict[str, int] = {}
        self.anchored_runs: set[int] = set()
        today = date.today()
        self.report_date = tr(
            today.strftime("%d %b %Y").upper(), f"{today.day:02} {_MONTHS_FR[today.month - 1]} {today.year}"
        )

    def save(self) -> None:
        pages = self.getPageNumber() - 1
        self.beginForm("PageCount", 0, 0, 60, 12)
        self.setFillColor(INK)
        self.setFont("Helvetica-Bold", 8)
        if self.review_layout:
            self.drawString(0, 2, f"{pages:02}")
        else:
            self.drawRightString(60, 2, f"{pages:02}")
        self.endForm()
        for index, page in enumerate(self.section_pages.values()):
            if self.review_layout and index:
                self.beginForm(f"Start{index}", 0, 0, 80, 12)
                self.setFillColor(GREEN)
                self.setFont("Helvetica-Bold", 8)
                self.drawString(0, 2, f"Page {page:02}")
                self.endForm()
        super().save()


def draw_page(canvas: ReportCanvas, document: BaseDocTemplate) -> None:
    right = MARGIN + WIDTH
    section = document.pageTemplate.id
    if section not in canvas.section_pages:
        canvas.bookmarkPage(section)
        canvas.addOutlineEntry(_section(section).capitalize(), section)
        canvas.section_pages[section] = document.page
    canvas.saveState()
    canvas.setFillColor(PAPER)
    canvas.rect(0, 0, *letter, stroke=0, fill=1)
    canvas.setStrokeColor(LINE)
    canvas.line(MARGIN, 744, right, 744)
    canvas.line(MARGIN, 48, right, 48)
    canvas.setFillColor(INK)
    canvas.setFont("Helvetica-Bold", 8)
    canvas.drawString(MARGIN, 754, _masthead())
    if canvas.review_layout and document.page > 1 and document.subject:
        width, runs = canvas.study_heading(document.subject)
        line = canvas.beginText(right - 76 - width, 754)
        line.setFillColor(GREEN)
        for face, text in runs:
            line.setFont(face, 8)
            line.textOut(text)
        canvas.drawText(line)
        canvas.setFillColor(INK)
    canvas.drawRightString(right, 754, canvas.report_date)
    canvas.drawString(MARGIN, 34, _section(section))
    page_label = f"Page {document.page:02} " + tr("of", "sur")
    label_offset, count_offset = (26, 23) if canvas.review_layout else (30, 60)
    canvas.drawRightString(right - label_offset, 34, page_label)
    canvas.translate(right - count_offset, 32)
    canvas.doForm("PageCount")
    canvas.restoreState()


def link_page_navigation(canvas: ReportCanvas, document: BaseDocTemplate) -> None:
    """Append navigation after content links, in the same order as the PDF outline."""
    if canvas.review_layout:
        canvas.saveState()
        for i, template in enumerate(document.pageTemplates):
            x = MARGIN + WIDTH - 191 + 16 * i
            canvas.setFillColor(GREEN if template.id == document.pageTemplate.id else LINE)
            canvas.rect(x, 36, 13, 3, stroke=0, fill=1)
            # Enlarge the click area vertically and leave a gap between adjacent links.
            canvas.linkAbsolute(_section(template.id).capitalize(), template.id, (x - 1, 28, x + 14, 47), thickness=0)
        canvas.restoreState()
    elif document.pageTemplate.id == "ADDITIONAL SCREENING METRICS":
        # The classic layout has a return link on the masthead instead of section markers.
        right = MARGIN + canvas.stringWidth(_masthead(), "Helvetica-Bold", 8)
        canvas.linkAbsolute(
            tr("Overview", "Aperçu"), document.pageTemplates[0].id, (MARGIN, 751, right, 763), thickness=0
        )


class ReportGuide(Flowable):
    """A clickable first-page contents strip with the same destinations as the PDF outline."""

    def __init__(self, sections: list[tuple[str, str]]):
        super().__init__()
        self.sections = sections
        self.width, self.height = WIDTH, 40
        self.spaceBefore, self.spaceAfter = 3, 4

    def draw(self) -> None:
        canvas = self.canv
        width = self.width / len(self.sections)
        for index, (key, label) in enumerate(self.sections, 1):
            canvas.saveState()
            canvas.translate((index - 1) * width, 0)
            canvas.setFillColor(WHITE)
            canvas.rect(0, 0, width - 2, self.height, stroke=0, fill=1)
            canvas.setFillColor(INK)
            canvas.setFont("Helvetica-Bold", 9)
            canvas.drawString(9, 23, label)
            canvas.linkRect(label, key, (0, 0, width - 2, self.height), relative=1, thickness=0)
            canvas.translate(9, 5)
            canvas.doForm(f"Start{index}")
            canvas.restoreState()


class PercentScale(Flowable):
    """A shared percentage axis printed again with the header on each continuation."""

    def __init__(self, width: int):
        super().__init__()
        self.width, self.height = width, 13

    def draw(self) -> None:
        canvas = self.canv
        canvas.setFont("Helvetica-Bold", 7 if french() and self.width < 140 else 8)
        canvas.setFillColor(MUTED)
        suffix = tr("%", "\u00a0%")
        canvas.drawString(0, 3, "0" + suffix)
        for tick in (50,) if french() and self.width < 120 else (25, 50, 75):
            canvas.drawCentredString(self.width * tick / 100, 3, f"{tick}{suffix}")
        canvas.drawRightString(self.width, 3, "100" + suffix)


class RatePlot(Flowable):
    """One series or two separate tracks. A missing observation leaves its track empty."""

    def __init__(self, width: int, *rates: float | None, reference: float | None = None):
        super().__init__()
        self.width = width
        self.height = 14 if len(rates) > 1 else 22
        self.rates, self.reference = rates, reference

    def draw(self) -> None:
        canvas = self.canv
        pair = len(self.rates) == 2
        for index, rate in enumerate(self.rates):
            if rate is None or not 0 <= rate <= 1:
                continue
            y = (8 if index == 0 else 0) if pair else 6
            height = 6 if pair else 10
            canvas.setFillColor(LIGHT)
            canvas.rect(0, y, self.width, height, stroke=0, fill=1)
            canvas.setFillColor(BLUE if pair and index == 0 else GREEN)
            if rate:
                canvas.rect(0, y, rate * self.width, height, stroke=0, fill=1)
            canvas.setStrokeColor(WHITE)
            canvas.setLineWidth(0.8)
            for tick in (0.25, 0.5, 0.75):
                x = tick * self.width
                canvas.line(x, y, x, y + height)
        if self.reference is not None:
            x = self.width * self.reference
            for color, weight in ((WHITE, 3), (INK, 1.4)):
                canvas.setStrokeColor(color)
                canvas.setLineWidth(weight)
                canvas.line(x, 3, x, self.height - 3)


class RunHeading(Paragraph):
    """Anchor a run once, even though ReportLab repeats its heading when a table splits."""

    def __init__(self, index: int, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.index = index

    def draw(self) -> None:
        if self.index not in self.canv.anchored_runs:
            self.canv.bookmarkHorizontal(f"screen-run-{self.index}", 0, self.height + 5)
            self.canv.anchored_runs.add(self.index)
        super().draw()
