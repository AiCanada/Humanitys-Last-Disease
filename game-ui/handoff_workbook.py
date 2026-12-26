"""Laboratory submission workbook for a reviewed wet lab shortlist."""

from __future__ import annotations

import io
import json
import math
from collections.abc import Mapping, Sequence
from itertools import groupby

from openpyxl import Workbook
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE, Cell
from openpyxl.comments import Comment
from openpyxl.styles import Alignment, Border, Font, PatternFill, Protection, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.worksheet.worksheet import Worksheet

from rfproteina.disease.generation_report_locale import french, tr
from rfproteina.disease.handoff_protein import DEFAULT_TAG

if __package__:
    from .handoff_request import EDITABLE_COLUMNS, RESPONSE_FIELDS, Brief, InvalidBriefError, workbook_label
    from .handoff_summary import qualification_totals, recorded_status
else:
    from handoff_request import EDITABLE_COLUMNS, RESPONSE_FIELDS, Brief, InvalidBriefError, workbook_label
    from handoff_summary import qualification_totals, recorded_status

CellMap = dict[str, dict[str, list[str]]]
_HEADER = "18394B"
_EDITABLE = "E4F2FC"
_RECORDED = "F1F5F5"
_STATUS = {
    "verified": "CDEBDC",
    "verified_pass": "CDEBDC",
    "verified_fail": "F8D8D5",
    "review": "FFE7B8",
    "pass": "CDEBDC",
    "fail": "F8D8D5",
    "unverified": "FFE7B8",
    "unresolved": "FFE7B8",
    "missing": "FFE7B8",
    "not_recorded": "FFE7B8",
    "blocked": "F8D8D5",
    "recorded_legacy": "FFE7B8",
    "not_applicable": "E9EEF1",
    "usable_unverified": "FFE7B8",
    "incomplete": "FFE7B8",
    "complete": "CDEBDC",
}


def _fill(color: str) -> PatternFill:
    return PatternFill("solid", fgColor=color)


def _literal(value: object) -> object:
    if isinstance(value, dict | list | tuple):
        value = json.dumps(value, ensure_ascii=False, separators=(",", ":"))
    if isinstance(value, str):
        value = ILLEGAL_CHARACTERS_RE.sub("", value)
        # Excel has a fixed per-cell limit. The exact machine-readable record
        # is also delivered in the corresponding evidence CSV or molecular file.
        if len(value) > 32767:
            notice = tr(
                "See the corresponding package file for the full value.",
                "Consultez le fichier correspondant dans le dossier pour lire la valeur complète.",
            )
            value = value[: 32767 - len(notice) - 1] + "\n" + notice
    return value


def _sheet(
    book: Workbook,
    name: str,
    columns: Sequence[tuple[str, str, int]],
    rows: Sequence[Mapping],
    *,
    editable: set[str] = frozenset(),
) -> Worksheet:
    sheet = book.create_sheet(name)
    sheet.append([caption for _, caption, _ in columns])
    for cell in sheet[1]:
        if french() and name != "Start Here":
            # Stable English headers are also the keys used to check returned copies.
            cell.comment = Comment(workbook_label(cell.value), "PROJECT H.U.M.A.N.")
            cell.comment.width = 250
            cell.comment.height = 70
        cell.fill = _fill(_HEADER)
        cell.font = Font(bold=True, color="FFFFFF", size=11)
        cell.alignment = Alignment(vertical="center", wrap_text=True)
    sheet.row_dimensions[1].height = 34
    for index, record in enumerate(rows, 2):
        lines = 1
        for col, (key, _, width) in enumerate(columns, 1):
            value = _literal(record.get(key))
            cell = sheet.cell(index, col, value)
            if isinstance(value, str):
                cell.data_type = "s"  # Saved text is a literal, including formula-like sequences or notes.
            edit = key in editable and not (
                name == "Constructs" and record.get("modality") == "ligand" and key in {"host", "vector"}
            )
            if isinstance(value, str):
                lines = max(
                    lines, sum(max(1, math.ceil(len(line) / max(10, width - 3))) for line in value.splitlines())
                )
            cell.protection = Protection(locked=not edit)
            color = _EDITABLE if edit else _STATUS.get(str(value), _RECORDED if index % 2 == 0 else "FFFFFF")
            cell.fill = _fill(color)
            cell.font = Font(color="15394B" if edit else "172B34", size=11)
            cell.alignment = Alignment(vertical="top", wrap_text=True)
        sheet.row_dimensions[index].height = min(108, max(36, 15 * lines + 8))
    for index, (_, _, width) in enumerate(columns, 1):
        sheet.column_dimensions[get_column_letter(index)].width = width
    sheet.freeze_panes = "B2" if name != "Start Here" else "A2"
    sheet.auto_filter.ref = sheet.dimensions
    sheet.sheet_view.showGridLines = False
    sheet.sheet_properties.pageSetUpPr.fitToPage = True
    sheet.print_title_rows = "1:1"
    return sheet


def _locations(book: Workbook) -> CellMap:
    """Read actual row IDs and contiguous blue ranges, including multi-component records."""
    locations: CellMap = {}
    for sheet in book.worksheets[1:]:
        for row in sheet.iter_rows(min_row=2):
            places = locations.setdefault(row[0].value, {}).setdefault(sheet.title, [])
            if sheet.title == "Candidates":
                places.append(row[0].coordinate)
                continue
            for locked, group in groupby(row, key=lambda cell: cell.protection.locked):
                if not locked:
                    cells = list(group)
                    places.append(f"{cells[0].coordinate}:{cells[-1].coordinate}")
    return locations


def _jump(cell: Cell, sheet: str, address: str) -> None:
    """An internal workbook jump, with no filename or external target."""
    cell.hyperlink = Hyperlink(ref=cell.coordinate, location=f"'{sheet}'!{address}")
    cell.font = Font(size=11, color="006C5A", underline="single")


def _french_index(start: Worksheet, columns: dict[str, dict[str, str]], checks: dict) -> None:
    """Keep the glossary after the record links so a reader can search it without showing Excel notes."""
    shortcut = next(cell for cell in start["A"] if cell.value == "Repères en français")
    first = start.max_row + 1
    _jump(shortcut, start.title, f"A{first}")
    start.append(["Lexique des colonnes", "Retour aux repères en français"])
    _jump(start[f"B{first}"], start.title, shortcut.coordinate)
    start[f"A{first}"].fill = _fill(_HEADER)
    start[f"A{first}"].font = Font(bold=True, color="FFFFFF", size=11)
    start.row_dimensions[first].height = 26
    row = first
    for sheet, entries in columns.items():
        requested = checks.get("sheets", {}).get(sheet, {}).get("required", {})
        for letter, heading in entries.items():
            text = f"{workbook_label(heading)} ({heading})"
            if letter in requested:
                text += " · Champ demandé"
            start.append([f"{sheet}!{letter}1", text])
            row += 1
            _jump(start.cell(row, 1), sheet, letter + "1")
            detail = start.cell(row, 2)
            detail.fill = _fill("DDF4EA" if letter in requested else _RECORDED if row % 2 == 0 else "FFFFFF")
            detail.alignment = Alignment(vertical="center", wrap_text=True)
            start.row_dimensions[row].height = 34


def _response_checks(book: Workbook, brief: Brief, revision: str) -> dict:
    """Use the actual sheet layout and cell locks. Row order may change in the returned copy."""
    sheets = {}
    border = Border(bottom=Side(style="medium", color="006C5A"))
    for sheet in book.worksheets[1:]:
        headers = [cell.value for cell in sheet[1]]
        fields = RESPONSE_FIELDS.get(sheet.title, {})
        required = {headers.index(name) + 1: name for key, name in fields.items() if key in brief.fields}
        identities, exceptions = [], {}
        used = set()
        for row in sheet.iter_rows(min_row=2):
            identity = [row[0].value]
            if sheet.title in ("Candidates", "Constructs"):
                identity.append(row[1].value)
            identities.append(identity)
            for index in required:
                cell = row[index - 1]
                if cell.protection.locked:
                    exceptions.setdefault(len(identities) - 1, []).append(cell.column_letter)
                else:
                    used.add(index)
                    cell.border = border
        if set(required) - used:
            raise InvalidBriefError("A requested field has no editable cells in this shortlist. Choose another field.")
        sheets[sheet.title] = {
            "headers": headers,
            "ids": identities,
            "required": {get_column_letter(i): label for i, label in required.items()},
            "except": exceptions,
        }
        if french() and required:
            sheets[sheet.title]["field_labels"] = {label: workbook_label(label) for label in required.values()}
    return {
        "request": brief.request_id,
        "revision": revision,
        "start": {
            tr("Request ID", "ID de la demande"): brief.request_id,
            tr("Archive revision", "Révision de l'archive"): revision,
        },
        "sheets": sheets,
    }


def build_workbook(
    candidates: list[dict],
    components: list[dict],
    *,
    run_count: int,
    revision: str,
    locations: CellMap | None = None,
    brief: Brief | None = None,
    checks: dict | None = None,
    columns: dict[str, dict[str, str]] | None = None,
) -> bytes:
    """Create six working sheets. The blue cells are intentionally available for the lab."""
    book = Workbook()
    book.remove(book.active)
    book.properties.title = "PROJECT H.U.M.A.N. " + tr("Wet Lab Handoff", "Transfert au laboratoire")
    book.properties.creator = "PROJECT H.U.M.A.N."
    book.properties.description = tr(
        "Selected molecules, recorded computational evidence and editable laboratory submission.",
        "Présélection, données de calcul consignées et formulaire de transfert au laboratoire.",
    )
    summary = [
        {
            "item": tr("Start with the extracted folder", "Ouvrir le dossier extrait"),
            "detail": tr(
                "Open Start-Here.html to check the files and find each record. Keep this original and edit a copy.",
                "Ouvrez Start-Here.html pour vérifier les fichiers et repérer les dossiers. Modifiez une copie.",
            ),
        },
        {"item": tr("Saved runs in full PDF", "Exécutions du PDF complet"), "detail": run_count},
        {"item": tr("Selected candidates", "Candidats sélectionnés"), "detail": len(candidates)},
        {
            "item": tr("Suggested by structural checks", "Suggestions des contrôles structuraux"),
            "detail": sum(row["suggested"] for row in candidates),
        },
        {
            "item": tr("Scientific qualification", "Qualification scientifique"),
            "detail": qualification_totals(candidates, with_label=False),
        },
        {
            "item": tr("Selected records with evidence gaps", "Dossiers avec lacunes"),
            "detail": sum(bool(row["gaps"]) for row in candidates),
        },
        {"item": tr("Archive revision", "Révision de l'archive"), "detail": revision},
        {
            "item": tr("Full generation report", "Rapport de génération complet"),
            "detail": "Full-Run-Generation-Report.pdf",
        },
        {
            "item": tr("Printable shortlist and file guide", "Présélection et guide à imprimer"),
            "detail": "Handoff-Summary.pdf",
        },
        {
            "item": tr("Submission message and record index", "Message de transfert et index des dossiers"),
            "detail": "Submission-Note.txt",
        },
        {
            "item": tr("Molecular identity", "Identité moléculaire"),
            "detail": tr(
                "candidates.csv and molecular_components.csv identify the exact CIFs, sequences and saved chemistry.",
                "candidates.csv et molecular_components.csv indiquent les CIF, les séquences et la chimie enregistrée.",
            ),
        },
        {
            "item": tr("Proposed protein production", "Production de protéines proposée"),
            "detail": tr(
                "In Constructs, see the proposed synthesis method and its basis. SPPS sequences are untagged. "
                f"The proposed recombinant sequence adds {DEFAULT_TAG} (His6-TEV) at the N-terminus. "
                "Confirm the route and construct before ordering.",
                "Dans Constructs, consultez la méthode de synthèse proposée et sa justification. Les séquences SPPS "
                f"sont sans étiquette. La séquence recombinante proposée ajoute {DEFAULT_TAG} (His6-TEV) "
                "à l'extrémité N-terminale. Confirmez la voie de synthèse et la construction avant de commander.",
            ),
        },
        {
            "item": tr("Theoretical protein QC", "Contrôle qualité théorique des protéines"),
            "detail": tr(
                "MW, pI and A280 extinction are theoretical estimates. Check the extinction basis for the selected "
                "value. The reduced and maximum cystine-pairing estimates are supplied for comparison. The "
                "annotated extinction uses validated intrachain pairs only. "
                "Native values can be calculated before choosing the production route. Review automated QC flags. "
                "Blank estimates indicate unavailable or inapplicable values.",
                "La masse moléculaire, le pI et le coefficient d'extinction à 280 nm sont des estimations théoriques. "
                "Vérifiez l'hypothèse du coefficient retenu. Les estimations à l'état réduit et avec le maximum "
                "d'appariements de cystéines sont fournies à titre comparatif. Le coefficient annoté se fonde "
                "uniquement sur les paires intrachaînes validées. Les valeurs natives peuvent être "
                "calculées avant le choix de la voie de synthèse. Examinez les alertes automatiques. "
                "Les cellules vides indiquent des valeurs indisponibles ou sans objet.",
            ),
        },
        {
            "item": tr("A280 quantification", "Quantification à 280 nm"),
            "detail": tr(
                "For NanoDrop or UV-Vis, use the molar extinction coefficient (M^-1 cm^-1) for your sequence and "
                "oxidation state. Without Trp (W) and Tyr (Y), A280 may be very weak, also after tag cleavage. "
                "Low A280 alone does not establish failed purification. Consider A205 or a buffer-compatible "
                "Bradford/BCA assay.",
                "Pour NanoDrop ou UV-Vis, utilisez le coefficient d'extinction molaire (M^-1 cm^-1) adapté à votre "
                "séquence et à son état d'oxydation. Sans Trp (W) et Tyr (Y), l'absorbance à 280 nm peut être très "
                "faible, y compris après clivage de l'étiquette. Une faible absorbance ne suffit pas à établir "
                "l'échec d'une purification. Envisagez A205 ou un dosage Bradford/BCA compatible avec le tampon.",
            ),
        },
        {
            "item": tr("Disulfide evidence", "Données probantes sur les ponts disulfure"),
            "detail": tr(
                "Use the CIF pair count and native chain and residue positions to review disulfides. Interchain bonds "
                "count in each participating component. Blank counts indicate missing evidence, and an ambiguous "
                "count may be incomplete. The maximum intrachain pair count is a sequence-based estimate.",
                "Examinez les ponts disulfure à l'aide du nombre de paires consignées dans le CIF, de la chaîne et de "
                "la position des résidus natifs. Un pont interchaîne est compté pour chaque composant participant. "
                "Un nombre laissé en blanc indique des données manquantes. Un nombre ambigu peut être incomplet. "
                "Le maximum intrachaîne est estimé à partir de la séquence.",
            ),
        },
        {
            "item": tr("Redox review", "Examen de l'état rédox"),
            "detail": tr(
                "DTT or TCEP may disrupt required bridges. Review nonreducing conditions for designed bridges and "
                "consider oxidizing E. coli SHuffle for recombinant expression. Confirm whether potentially "
                "unpaired cysteines need a compatible reducing agent.",
                "Le DTT ou le TCEP peuvent rompre les ponts requis. Envisagez des conditions non réductrices et la "
                "souche oxydante E. coli SHuffle pour une production recombinante avec de tels ponts. Vérifiez si "
                "les cystéines potentiellement libres nécessitent un réducteur compatible.",
            ),
        },
        {
            "item": tr("Construct mass and identity", "Masse et identité de la construction"),
            "detail": tr(
                "Construct MW is the theoretical average mass of the intact reduced, unmodified production sequence "
                "before TEV cleavage. Native MW uses the reduced untagged sequence. Verify any residual tag residues "
                "after cleavage. Oxidized construct mass is available for validated annotated intrachain pairs only. "
                "SDS-PAGE gives approximate apparent MW. Use LC-MS to verify actual mass, oxidation and processing.",
                "La masse de la construction est la masse moyenne théorique de la séquence de production intacte, "
                "réduite et non modifiée avant le clivage TEV. La masse native correspond à la séquence réduite "
                "sans étiquette. Vérifiez "
                "les résidus de l'étiquette après clivage. La masse oxydée est estimée uniquement pour les paires "
                "intrachaînes annotées et validées. La SDS-PAGE donne une masse apparente approximative. Utilisez "
                "la LC-MS pour vérifier la masse réelle, l'oxydation et la maturation.",
            ),
        },
        {
            "item": tr("Computational evidence", "Données de calcul"),
            "detail": tr(
                "evidence/generation_metrics.csv, evidence/evaluation_metrics.csv and evidence/methods/ "
                "retain recorded values and method identity.",
                "evidence/generation_metrics.csv, evidence/evaluation_metrics.csv et evidence/methods/ "
                "conservent les valeurs et les méthodes.",
            ),
        },
        {
            "item": tr("Integrity and gaps", "Intégrité et lacunes"),
            "detail": tr(
                "evidence/evidence_status.csv and artifacts.csv give scope, missing evidence, exported "
                "paths and checksums.",
                "evidence/evidence_status.csv et artifacts.csv précisent la portée, les lacunes, les "
                "chemins et les sommes de contrôle.",
            ),
        },
        {
            "item": tr("Experimental records", "Données expérimentales"),
            "detail": tr(
                "evidence/experimental_records.csv preserves existing bench records and their candidate or run scope.",
                "evidence/experimental_records.csv indique si les résultats concernent un candidat ou "
                "toute une exécution.",
            ),
        },
        {
            "item": tr("Working copy", "Copie de travail"),
            "detail": tr(
                "Use blue cells for your entries. Preserve IDs and recorded values. Use Review for "
                "questions or a decision. "
                "Leave unknowns blank.",
                "Utilisez les cellules bleues. Conservez les ID et les données. Inscrivez vos questions ou "
                "votre décision "
                "dans Review. Laissez les valeurs inconnues en blanc.",
            ),
        },
        {
            "item": tr("Computational criterion", "Critère de calcul"),
            "detail": tr(
                "Applicable protein complexes require at least two verified methods (ESMFold2, Boltz2 MSA, OpenDDE). "
                "Minimum ipSAE ≥ 0.5, ipTM ≥ 0.5, target-aligned binder Cα RMSD < 2.2 Å.",  # noqa: RUF001
                "Les complexes visés exigent deux méthodes vérifiées ou plus (ESMFold2, Boltz2 MSA, OpenDDE). "
                "ipSAE minimal ≥ 0,5, ipTM ≥ 0,5, RMSD des Cα du liant après alignement sur la cible < 2,2 Å.",  # noqa: RUF001
            ),
        },
        {
            "item": tr("Evidence scope", "Portée des données"),
            "detail": tr(
                "Each method retains its recorded scale, thresholds and provenance. Run-level records "
                "apply to the run.",
                "Chaque méthode garde son échelle, ses seuils et sa provenance. Les données globales "
                "concernent l'exécution.",
            ),
        },
        {
            "item": tr("Find a candidate", "Trouver un candidat"),
            "detail": tr(
                "Follow an ID below to Candidates. Match column A across sheets. Constructs can have "
                "several rows per ID.",
                "Cliquez sur un ID pour ouvrir Candidates. Repérez cet ID en colonne A. Constructs peut "
                "avoir plusieurs lignes par ID.",
            ),
        },
    ]
    if brief:
        instructions = [{"item": label, "detail": value} for label, value in brief.details()]
        if brief.reply:
            instructions.append(
                {
                    "item": tr("Before returning", "Avant le retour"),
                    "detail": tr(
                        "Complete the blue cells with a green underline on every applicable row. Save your copy and "
                        "check it in Start-Here.html. Confirm extra attachments separately.",
                        "Remplissez les cellules bleues soulignées en vert de chaque ligne applicable. Enregistrez "
                        "la copie et vérifiez-la dans Start-Here.html. Vérifiez les pièces jointes séparément.",
                    ),
                }
            )
        else:
            summary = [row for row in summary if row["item"] != tr("Working copy", "Copie de travail")]
            summary[0]["detail"] = tr(
                "Use Start-Here.html to check your files and find the records. Keep the original workbook.",
                "Ouvrez Start-Here.html pour vérifier les fichiers et trouver les dossiers. Conservez le classeur.",
            )
        summary[1:1] = instructions
    if french():
        summary.insert(
            1,
            {
                "item": "Repères en français",
                "detail": "Cliquez sur Repères en français pour ouvrir le lexique. Chaque adresse mène à la "
                "colonne du classeur. Les en-têtes anglais contiennent aussi une note en français.\n"
                + " · ".join(f"{sheet} ({workbook_label(sheet)})" for sheet in ("Candidates", *RESPONSE_FIELDS)),
            },
        )
    first_candidate = len(summary) + 2
    summary.extend(
        {
            "item": row["candidate_id"],
            "detail": f"{row['example_id']} | {row['target']} | "
            f"{recorded_status(row['identity_status'], identity=True)} | {recorded_status(row['refold_status'])} | "
            f"{tr('Scientific qualification', 'Qualification scientifique')} · "
            f"{recorded_status(row.get('scientific_qualification_status', 'incomplete'))}",
        }
        for row in candidates
    )
    start = _sheet(
        book, "Start Here", [("item", tr("Item", "Élément"), 37), ("detail", tr("Details", "Détails"), 108)], summary
    )
    for index in range(2, start.max_row + 1):
        start.row_dimensions[index].height = max(40, start.row_dimensions[index].height)

    common = [("candidate_id", "Candidate ID", 43)]
    _sheet(
        book,
        "Candidates",
        [
            *common,
            ("run_id", "Archive run ID", 30),
            ("example_id", "Original sample", 22),
            ("disease", "Disease / study", 32),
            ("target", "Target / accession", 24),
            ("entry_id", "Source structure", 20),
            ("target_chain", "Recorded source chain", 19),
            ("modality", "Molecule", 17),
            ("identity_status", "Molecular identity", 23),
            ("designed_chains", "Designed chains", 22),
            ("target_chains", "Assigned target chains", 22),
            ("conditioning_input", "Conditioning input file", 52),
            ("selection_basis", "Selection basis", 31),
            ("refold_status", "Verified two-of-three verdict", 24),
            ("refold_summary", "Individual refold evidence", 49),
            ("metric_summary", "Recorded generation / evaluation", 52),
            ("screen_summary", "Screening evidence", 43),
            ("experimental_status", "Recorded experimental status", 31),
            ("design_file", "Design CIF", 58),
            ("gaps", "Evidence gaps", 50),
            ("calibrated_bond_angle_status", "Calibrated bond-angle verdict", 30),
            ("calibrated_bond_angle_blocker", "Calibrated bond-angle blocker", 40),
            ("scientific_qualification_status", "Scientific qualification", 28),
            ("scientific_qualification_blockers", "Scientific qualification blockers", 49),
            ("pdbcheck_status", "PDBCheck contact verdict", 28),
            ("pdbcheck_steric", "PDBCheck steric contacts", 22),
            ("pdbcheck_tight", "PDBCheck tight contacts", 22),
            ("calibrated_bond_angle_summary", "Calibrated angle measurements", 54),
            ("calibrated_bond_angle_reference_match", "Pinned angle reference verified", 26),
            ("experimental_review_status", "Experimental review", 28),
            ("experimental_review_id", "Experimental review ID", 32),
            ("target_interface_accession", "Intended target accession", 28),
            ("target_interface_intended_pairs", "Intended target atom pairs at 4 Å", 28),
            ("target_interface_carrier_pairs", "Fusion carrier atom pairs at 4 Å", 28),
            ("computational_review_status", "Automated screen review", 26),
            ("computational_verdict", "Computational verdict", 26),
            ("computational_measurement_sets", "Candidate measurement sets", 28),
            ("computational_blockers", "Computational blockers", 42),
            ("public_reference_deposited", "Deposited target accessions", 26),
            ("public_reference_accession", "SIFTS target accession", 26),
            ("public_reference_status", "Public target mapping", 26),
        ],
        candidates,
    )

    production = EDITABLE_COLUMNS["Constructs"]
    _sheet(
        book,
        "Constructs",
        [
            *common,
            ("component_id", "Component ID", 24),
            ("chain", "Designed chain", 18),
            ("entity", "CIF entity", 14),
            ("modality", "Molecule", 18),
            ("sequence", "Exact sequence", 60),
            ("sequence_status", "Sequence representation", 29),
            ("monomers", "Recorded component codes", 45),
            ("smiles", "Isomeric SMILES", 45),
            ("charge", "Formal charge", 16),
            ("stereochemistry", "Stereochemistry evidence", 35),
            ("design_file", "Original chemistry / coordinates", 58),
            ("sequence_file", "FASTA file", 50),
            ("chemistry_file", "Molecular graph file", 50),
            *production,
            ("aa_seq_native", "Native amino acid sequence", 60),
            ("synthesis_method", "Proposed synthesis method", 30),
            ("synthesis_method_basis", "Synthesis method basis", 42),
            ("aa_seq_tagged", "Proposed production sequence", 60),
            ("length_aa", "Construct length (aa)", 20),
            ("mw_da_tagged", "Construct MW (Da)", 22),
            ("pi_theoretical", "Theoretical pI", 17),
            ("ext_coeff_m1cm1", "Extinction at 280 nm (M^-1 cm^-1)", 28),
            ("ext_coeff_reduced_m1cm1", "Reduced extinction (M^-1 cm^-1)", 28),
            ("ext_coeff_oxidized_m1cm1", "Oxidized extinction (M^-1 cm^-1)", 28),
            ("ext_coeff_basis", "Extinction basis", 28),
            ("cys_count", "Cysteine count", 17),
            ("auto_qc_flags", "Automated QC flags", 62),
            ("tagged_sequence_file", "Proposed construct FASTA", 36),
            ("coding_host", "Coding host profile", 24),
            ("coding_sequence_file", "Proposed coding DNA FASTA", 58),
            ("coding_genbank_file", "Proposed coding insert GenBank", 58),
            ("cloning_plan_file", "Proposed cloning plan", 58),
            ("coding_method", "Coding design method", 35),
            ("codon_profile_source", "Codon profile source", 65),
            ("codon_profile_sha256", "Codon profile SHA-256", 67),
            ("coding_excluded_sites", "Excluded coding DNA motifs", 42),
            ("coding_route_review", "Coding route review", 60),
            ("coding_gc_fraction", "Coding GC fraction", 20),
            ("coding_dna_sha256", "Coding DNA SHA-256", 67),
            ("mw_da_native", "Native MW (Da)", 22),
            ("ext_coeff_native_reduced_m1cm1", "Native reduced extinction (M^-1 cm^-1)", 28),
            ("ext_coeff_native_oxidized_m1cm1", "Native maximum paired extinction (M^-1 cm^-1)", 32),
            ("cys_count_native", "Native cysteine count", 20),
            ("max_intrachain_disulfide_pairs", "Maximum intrachain disulfide pairs", 29),
            ("disulfide_pairs", "Disulfide pairs (CIF)", 23),
            ("disulfide_pair_residues", "Disulfide residues (native numbering)", 42),
            ("disulfide_basis", "Disulfide evidence basis", 28),
            ("mw_da_tagged_oxidized", "Construct MW with annotated bridges (Da)", 31),
            ("ext_coeff_annotated_m1cm1", "Annotated disulfide extinction (M^-1 cm^-1)", 32),
            ("redox_guidance", "Redox guidance", 65),
        ],
        [row for row in components if row["role"] == "designed"],
        editable={key for key, _, _ in production},
    )

    request = EDITABLE_COLUMNS["Assay Requests"]
    _sheet(
        book,
        "Assay Requests",
        [*common, ("target", "Recorded target / accession", 28), *request],
        candidates,
        editable={key for key, _, _ in request},
    )

    results = EDITABLE_COLUMNS["Assay Results"]
    _sheet(
        book,
        "Assay Results",
        [
            *common,
            ("experimental_status", "Recorded bench status / scope", 32),
            ("experimental_reference", "Recorded bench reference", 45),
            ("recorded_experiment", "Recorded experimental observations", 58),
            *results,
        ],
        candidates,
        editable={key for key, _, _ in results},
    )

    review = EDITABLE_COLUMNS["Review"]
    _sheet(
        book,
        "Review",
        [
            *common,
            ("identity_status", "Recorded identity status", 24),
            ("identity_basis", "Chain assignment basis", 30),
            ("refold_status", "Verified refold verdict", 24),
            ("completeness", "Evidence completeness", 28),
            ("gaps", "Recorded blockers / gaps", 58),
            ("synthesis_receipt", "Synthesis-review receipt", 24),
            *review,
            ("calibrated_bond_angle_status", "Calibrated bond-angle verdict", 30),
            ("scientific_qualification_status", "Scientific qualification", 28),
            ("scientific_qualification_blockers", "Scientific qualification blockers", 49),
        ],
        candidates,
        editable={key for key, _, _ in review},
    )
    spec = {}
    if brief and brief.reply:
        spec = _response_checks(book, brief, revision)
        if checks is not None:
            checks.update(spec)
    cells = _locations(book)
    if locations is not None:
        locations.update(cells)
    for index in range(first_candidate, start.max_row + 1):
        cell = start.cell(index, 1)
        address = cells[cell.value]["Candidates"][0]
        _jump(cell, "Candidates", address)
    headers = {sheet.title: {cell.column_letter: cell.value for cell in sheet[1]} for sheet in book.worksheets[1:]}
    if columns is not None:
        columns.update(headers)
    if french():
        _french_index(start, headers, spec)
    buffer = io.BytesIO()
    book.save(buffer)
    return buffer.getvalue()
