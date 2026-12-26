"""Printable inventory of the local handoff, using the generation report's print styles."""

from __future__ import annotations

import json
from datetime import date
from functools import cache, partial
from io import BytesIO
from pathlib import Path

from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.platypus import (
    BaseDocTemplate,
    CondPageBreak,
    Frame,
    LongTable,
    PageTemplate,
    Paragraph,
    Table,
    TableStyle,
)

from rfproteina.disease.generation_report_data import generation_report_title
from rfproteina.disease.generation_report_layout import (
    GREEN,
    INK,
    LINE,
    MARGIN,
    MINT,
    MUTED,
    WIDTH,
    ReportCanvas,
    text_markup,
)
from rfproteina.disease.generation_report_locale import report_language, tr
from rfproteina.disease.publish import scrub_for_upload

if __package__:
    from .handoff_request import Brief
else:
    from handoff_request import Brief

SUMMARY_NAME = "Handoff-Summary.pdf"
GUIDE_NAME = "Start-Here.html"
NOTE_NAME = "Submission-Note.txt"
_DESCRIPTIONS = {
    "submission_note": ("Submission message and record index", "Message de transfert et index des dossiers"),
    "recipient_guide": ("Offline guide and file check", "Guide et vérification hors ligne"),
    "handoff_summary": ("Printable shortlist and inventory", "Présélection et inventaire à imprimer"),
    "manifest": ("Checksums, sizes and gaps", "Sommes de contrôle, tailles et lacunes"),
    "full_run_generation_report": ("Full generation report", "Rapport de génération complet"),
    "laboratory_workbook": ("Editable submission workbook", "Classeur de demande modifiable"),
    "package_guide": ("Instructions and scope", "Consignes et portée"),
    "candidate_index": ("Selected records", "Dossiers sélectionnés"),
    "component_index": ("Molecular components", "Composants moléculaires"),
    "evidence_status": ("Evidence status and blockers", "État des données et obstacles"),
    "recorded_metrics": ("Recorded metrics", "Mesures enregistrées"),
    "candidate_assessments": ("Automated candidate reviews", "Examens automatisés des candidats"),
    "experimental_records": ("Experimental records", "Données expérimentales"),
    "method_evidence": ("Method-specific evidence", "Données par méthode"),
    "conditioning_input": ("Conditioning input", "Entrée de conditionnement"),
    "run_provenance": ("Run provenance", "Provenance de l'exécution"),
    "research_trace": ("Research trace", "Trace de recherche"),
    "generated_design": ("Design coordinates", "Coordonnées de la conception"),
    "designed_sequence": ("Designed sequence", "Séquence conçue"),
    "proposed_production_sequences": ("Proposed production sequences", "Séquences de production proposées"),
    "proposed_coding_insert_fasta": ("Proposed coding DNA FASTA", "ADN codant proposé en FASTA"),
    "proposed_coding_insert_genbank": ("Proposed coding insert GenBank", "Insert codant proposé en GenBank"),
    "proposed_cloning_plan": ("Proposed cloning plan", "Plan de clonage proposé"),
    "proposed_synthesis_request_draft": (
        "Draft synthesis request worksheet", "Fiche provisoire de demande de synthèse"
    ),
    "cif_derived_molecular_graph": ("Molecular graph from CIF", "Graphe moléculaire du CIF"),
    "isomeric_smiles": ("Isomeric SMILES", "SMILES isomérique"),
    "matched_saved_molecular_graph": ("Saved molecular graph", "Graphe moléculaire enregistré"),
    "saved_ligand_nomination": ("Saved ligand record", "Dossier du ligand enregistré"),
    "refold_record": ("Refolding record", "Dossier de repliement"),
    "refold_prediction": ("Refolded structure", "Structure repliée"),
    "refold_confidence": ("Refolding confidence", "Confiance du repliement"),
}
_STATUSES = {
    "verified": ("Verified", "Vérifié"),
    "usable_unverified": ("Unverified chains", "Chaînes non vérifiées"),
    "unverified": ("Unverified", "Non vérifié"),
    "recorded_legacy": ("Legacy record", "Dossier ancien"),
    "missing": ("Missing", "Manquant"),
    "pass": ("Pass", "Conforme"),
    "fail": ("Fail", "Non conforme"),
    "verified_fail": ("Verified failure", "Échec vérifié"),
    "verified_pass": ("Documented criteria passed", "Critères documentés satisfaits"),
    "review": ("Review required", "Examen requis"),
    "reviewed": ("Reviewed", "Examiné"),
    "unresolved": ("Unresolved", "Indéterminé"),
    "untested": ("Untested", "Non testé"),
    "not_recorded": ("Not recorded", "Non consigné"),
    "recorded": ("Recorded", "Consigné"),
    "available": ("Available", "Disponible"),
    "not_applicable": ("Not applicable", "Sans objet"),
    "incomplete": ("Incomplete", "Incomplet"),
    "complete": ("Complete", "Complet"),
}

_BODY = ParagraphStyle("Body", fontName="Helvetica", fontSize=10, leading=14, textColor=INK, spaceAfter=6)
_TITLE = ParagraphStyle("Title", parent=_BODY, fontName="Times-Roman", fontSize=24, leading=27)
_HEADING = ParagraphStyle("Section", parent=_TITLE, fontSize=16, leading=19, spaceBefore=9, spaceAfter=5)
_CELL = ParagraphStyle("Cell", parent=_BODY, fontSize=8.5, leading=11, spaceAfter=0)
_LABEL = ParagraphStyle("Label", parent=_CELL, fontName="Helvetica-Bold", textColor=GREEN)
_NUMBER = ParagraphStyle("Number", parent=_LABEL, fontSize=16, leading=19)


def _text(value: str, style: ParagraphStyle = _BODY) -> Paragraph:
    return Paragraph(text_markup(scrub_for_upload(value)), style)


def status_label(value: str, *, identity: bool = False) -> str:
    if identity and value in {"verified", "unverified", "blocked"}:
        return tr(_STATUSES[value][0], _STATUSES[value][1] + "e")
    return tr(*_STATUSES[value]) if value in _STATUSES else value


def recorded_status(value: str, *, identity: bool = False) -> str:
    """Preserve the original English codes in the workbook index and README."""
    return tr(value, status_label(value, identity=identity))


def qualification_totals(candidates: list[dict], *, with_label: bool = True) -> str:
    """Count one verdict per shortlisted record. File gaps can overlap any verdict."""
    passed = sum(row.get("scientific_qualification_status") == "verified_pass" for row in candidates)
    failed = sum(row.get("scientific_qualification_status") == "verified_fail" for row in candidates)
    incomplete = len(candidates) - passed - failed
    totals = tr(
        f"Documented passes {passed} · Verified failures {failed} · Incomplete {incomplete}",
        f"Réussites documentées {passed} · Échecs vérifiés {failed} · Incomplets {incomplete}",
    )
    if with_label:
        return tr("Scientific qualification", "Qualification scientifique") + " · " + totals
    return totals


def measurement_totals(candidates: list[dict]) -> str:
    count = sum(row.get("computational_review_status") == "reviewed" for row in candidates)
    return tr(
        f"Automated screen review · {count} of {len(candidates)} records with candidate measurements",
        f"Examen automatisé du criblage · {count} dossiers sur {len(candidates)} avec mesures du candidat",
    )


@cache
def _qualification_french() -> dict[str, str]:
    path = Path(__file__).parent / "locales" / "screening-availability.fr-CA.json"
    return json.loads(path.read_text(encoding="utf-8"))


def qualification_blocker_label(code: str) -> str:
    from rfproteina.disease.screen_board import blocker_description

    description = blocker_description(code)
    if not description:
        return code
    label = description["explanation"]
    return tr(label, _qualification_french().get(label, label))


def experimental_label(value: str) -> str:
    """Translate standard scope codes and preserve free text supplied with a record."""
    scope, separator, status = value.partition(" / ")
    scopes = {"candidate": "candidat", "run": "exécution", "none": "aucune"}
    if not separator or scope not in scopes:
        return value
    label = {"not_recorded": "non consigné", "measured": "mesuré (measured)"}.get(status, status)
    return tr(value, scopes[scope] + separator + label)


def modality_label(value: str) -> str:
    labels = {"protein": "protéine", "peptide": "peptide", "ligand": "ligand", "small_molecule": "petite molécule"}
    return tr(value, ", ".join(labels.get(part, part) for part in value.split(", ")))


def file_label(kind: str) -> str:
    return tr(*_DESCRIPTIONS[kind])


def _file_path(path: str) -> list[Paragraph]:
    """Wrap at folder boundaries so copying an ID doesn't lose a trailing digit."""
    lines = []
    line = ""
    for part in path.split("/"):
        if line and stringWidth(line + part + "/", _CELL.fontName, _CELL.fontSize) > 353:
            lines.append(_text(line, _CELL))
            line = ""
        line += part + "/"
    return [*lines, _text(line[:-1], _CELL)]


def _table(headers: tuple[str, ...], widths: tuple[int, ...], rows: list) -> LongTable:
    return LongTable(
        [[_text(label, _LABEL) for label in headers], *rows],
        colWidths=widths,
        repeatRows=1,
        splitInRow=1,
        style=TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), MINT),
                ("LINEBELOW", (0, 1), (-1, -1), 0.4, LINE),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("TOPPADDING", (0, 0), (-1, -1), 5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
            ]
        ),
    )


def _page(canvas: ReportCanvas, doc: BaseDocTemplate) -> None:
    canvas.saveState()
    canvas.setStrokeColor(LINE)
    canvas.line(MARGIN, 744, MARGIN + WIDTH, 744)
    canvas.line(MARGIN, 48, MARGIN + WIDTH, 48)
    canvas.setFont("Helvetica-Bold", 9)
    canvas.setFillColor(GREEN)
    canvas.drawString(MARGIN, 754, "PROJECT H.U.M.A.N.   /   " + tr("Wet Lab Handoff", "Transfert au laboratoire"))
    canvas.setFillColor(MUTED)
    canvas.drawRightString(MARGIN + WIDTH, 754, tr("Export date", "Date d'exportation") + "   " + doc.subject)
    canvas.setFont("Helvetica-Bold", 8)
    canvas.drawString(MARGIN, 34, doc.title)
    canvas.drawRightString(MARGIN + WIDTH - 17, 34, f"Page {doc.page:02} " + tr("of", "sur"))
    canvas.translate(MARGIN + WIDTH - 60, 32)
    canvas.doForm("PageCount")
    canvas.restoreState()


def render_summary(
    candidates: list[dict],
    artifacts: list[dict],
    *,
    title: str,
    studies: list[str],
    revision: str,
    language: str,
    locations: dict | None = None,
    exported_on: str = "",
    brief: Brief | None = None,
) -> bytes:
    """List the planned guide, the summary itself and the manifest alongside written files."""
    with report_language(language):
        study = generation_report_title(title.strip() or None, (name or None for name in studies))
        output = BytesIO()
        doc = BaseDocTemplate(
            output,
            pagesize=letter,
            title=tr("Handoff summary", "Sommaire du transfert"),
            author="PROJECT H.U.M.A.N.",
            subject=exported_on or date.today().isoformat(),
        )
        frame = Frame(MARGIN, 56, WIDTH, 680, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
        doc.addPageTemplates(PageTemplate("summary", [frame], onPage=_page))
        story = _contents(study, len(studies), revision, candidates, artifacts, locations, brief)
        doc.build(story, canvasmaker=partial(ReportCanvas, review_layout=False))
        return output.getvalue()


def _contents(
    study: str,
    runs: int,
    revision: str,
    candidates: list[dict],
    artifacts: list[dict],
    locations: dict | None,
    brief: Brief | None,
) -> list:
    delivered = [(item["path"], item["kind"]) for item in artifacts if item["path"]]
    delivered.extend([(SUMMARY_NAME, "handoff_summary"), ("artifacts.csv", "manifest")])
    unavailable = [item for item in artifacts if not item["path"] and item["kind"] != "evidence_availability"]
    totals = [
        (runs, tr("Selected runs", "Exécutions choisies")),
        (len(candidates), tr("Selected records", "Dossiers sélectionnés")),
        (sum(bool(row["gaps"]) for row in candidates), tr("Records with gaps", "Dossiers avec lacunes")),
        (len(delivered), tr("Files in ZIP", "Fichiers dans le ZIP")),
    ]
    story = [
        _text(tr("Handoff summary", "Sommaire du transfert"), _TITLE),
        _text(study, _BODY),
        Table(
            [[[_text(str(value), _NUMBER), _text(label, _LABEL)] for value, label in totals]],
            colWidths=[WIDTH / len(totals)] * len(totals),
            style=[
                ("BACKGROUND", (0, 0), (-1, -1), MINT),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("TOPPADDING", (0, 0), (-1, -1), 8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
            ],
            spaceAfter=9,
        ),
        _text(qualification_totals(candidates)),
        _text(measurement_totals(candidates)),
        _text(
            tr(
                "Extract the ZIP and open Start-Here.html to check your copy. The workbook covers the shortlist. "
                "Full-Run-Generation-Report.pdf covers every selected run, including designs outside the shortlist.",
                "Extrayez le ZIP et ouvrez Start-Here.html pour vérifier votre copie. Le classeur couvre "
                "la présélection. "
                "Full-Run-Generation-Report.pdf couvre toutes les exécutions, même les conceptions hors présélection.",
            )
        ),
    ]
    if brief:
        story.append(
            _table(
                (
                    tr("Recipient instructions", "Consignes au destinataire"),
                    tr("All shortlisted records", "Tous les dossiers présélectionnés"),
                ),
                (140, 378),
                [[_text(label, _LABEL), _text(value, _CELL)] for label, value in brief.details()],
            )
        )
        if brief.reply:
            story.append(
                _text(
                    tr(
                        "Fill the underlined blue cells on each applicable row. "
                        "Check your saved copy in Start-Here.html.",
                        "Remplissez les cellules bleues soulignées des lignes applicables. "
                        "Vérifiez la copie dans Start-Here.html.",
                    ),
                    _CELL,
                )
            )
    story.extend(
        [
            _text(tr("Archive revision", "Révision de l'archive"), _LABEL),
            _text(revision, _CELL),
            _text(tr("Integrity", "Intégrité"), _HEADING),
            _text(
                tr(
                    "Archive verified at export. Check SHA-256 and byte counts against exported_sha256 and size in "
                    "artifacts.csv before editing. Rows without paths describe known gaps. Keep the original. "
                    "If a response is requested, use a copy. Match IDs after sorting.",
                    "Archive vérifiée à l'exportation. Comparez la somme SHA-256 et la taille en octets de chaque "
                    "fichier aux champs exported_sha256 et size dans artifacts.csv. Les lignes sans chemin signalent "
                    "des lacunes connues. "
                    "Gardez le classeur original. Si une réponse est demandée, utilisez une copie. Après un tri, "
                    "repérez les ID.",
                )
            ),
            CondPageBreak(100),
            _text(tr("Selected records", "Dossiers sélectionnés"), _HEADING),
        ]
    )
    records, gaps, qualification = [], [], []
    for row in candidates:
        identity = [_text(row["example_id"], _LABEL), _text(row["candidate_id"], _CELL)]
        if locations:
            cells = locations[row["candidate_id"]]
            identity.append(
                _text("Candidates!" + cells["Candidates"][0] + "   /   Review!" + cells["Review"][0], _CELL)
            )
        records.append(
            [
                identity,
                [_text(row["original_run_name"], _CELL), _text(row["run_id"], _CELL), _text(row["target"], _CELL)],
                [
                    _text(label + " · " + status_label(row[key], identity=key == "identity_status"), _CELL)
                    for label, key in (
                        (tr("Identity", "Identité"), "identity_status"),
                        (tr("Refolding", "Repliement"), "refold_status"),
                        ("PDBCheck", "pdbcheck_status"),
                        (tr("Calibrated angles", "Angles étalonnés"), "calibrated_bond_angle_status"),
                        (tr("Computational verdict", "Verdict de calcul"), "computational_verdict"),
                        (tr("Experimental review", "Examen expérimental"), "experimental_review_status"),
                        (tr("Scientific qualification", "Qualification scientifique"),
                         "scientific_qualification_status"),
                        (tr("Screening", "Criblage"), "screen_status"),
                        (tr("Record", "Dossier"), "completeness"),
                    )
                    if key in row
                ],
            ]
        )
        if row.get("calibrated_bond_angle_summary"):
            records[-1][-1].append(_text(row["calibrated_bond_angle_summary"], _CELL))
        if row.get("public_reference_accession"):
            deposited = row["public_reference_deposited"] or "—"
            public = row["public_reference_accession"]
            records[-1][-1].append(_text(tr(
                f"Target context only · Deposited {deposited} · RCSB SIFTS {public}",
                f"Contexte de la cible uniquement · Dépôt {deposited} · RCSB SIFTS {public}",
            ), _CELL))
        if row["gaps"]:
            gaps.append([_text(row["candidate_id"], _CELL), [_text(gap, _CELL) for gap in row["gaps"].splitlines()]])
        if row.get("scientific_qualification_blockers"):
            qualification.append([
                _text(row["candidate_id"], _CELL),
                [_text(f"{qualification_blocker_label(reason)} ({reason})", _CELL)
                 for reason in row["scientific_qualification_blockers"].splitlines()],
            ])
    story.append(
        _table(
            (
                tr("Sample / candidate ID", "Échantillon / ID du candidat"),
                tr("Run / ID / target", "Exécution / ID / cible"),
                tr("Recorded status", "État enregistré"),
            ),
            (225, 134, 159),
            records,
        )
    )
    if qualification:
        story.append(CondPageBreak(115))
        story.append(_text(tr("Scientific qualification blockers", "Obstacles à la qualification scientifique"),
                           _HEADING))
        story.append(_table((tr("Candidate ID", "ID du candidat"), tr("Recorded blockers", "Obstacles consignés")),
                            (225, 293), qualification))
    story.append(CondPageBreak(115))
    story.append(_text(tr("Missing information", "Renseignements manquants"), _HEADING))
    if gaps:
        story.append(
            _table((tr("Candidate ID", "ID du candidat"), tr("Recorded gaps", "Lacunes signalées")), (225, 293), gaps)
        )
    else:
        story.append(_text(tr("No recorded candidate gaps.", "Aucune lacune signalée pour les candidats.")))
    if unavailable:
        story.append(CondPageBreak(100))
        story.append(_text(tr("Unavailable files", "Fichiers indisponibles"), _HEADING))
        story.append(
            _table(
                (
                    tr("Candidate or run ID", "ID du candidat ou de l'exécution"),
                    tr("File and status", "Fichier et état"),
                    tr("Reason", "Motif"),
                ),
                (225, 118, 175),
                [
                    [
                        _text(item["candidate_id"] or item["run_id"], _CELL),
                        [_text(file_label(item["kind"]), _CELL), _text(status_label(item["status"]), _CELL)],
                        _text(item["blocker"], _CELL),
                    ]
                    for item in unavailable
                ],
            )
        )
    story.append(CondPageBreak(100))
    story.append(_text(tr("File guide", "Guide des fichiers"), _HEADING))
    story.append(
        _table(
            (tr("Relative path in ZIP", "Chemin relatif dans le ZIP"), tr("Contents", "Contenu")),
            (365, 153),
            [[_file_path(path), _text(file_label(kind), _CELL)] for path, kind in sorted(delivered)],
        )
    )
    return story
