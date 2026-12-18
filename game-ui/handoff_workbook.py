"""Laboratory submission workbook for a reviewed wet lab shortlist."""

from __future__ import annotations

import io
import json
import math
from collections.abc import Mapping, Sequence

from openpyxl import Workbook
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.styles import Alignment, Font, PatternFill, Protection
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.worksheet import Worksheet

_HEADER = "18394B"
_EDITABLE = "E4F2FC"
_RECORDED = "F1F5F5"
_STATUS = {
    "verified": "CDEBDC",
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
            value = value[:32720] + "\nSee the corresponding package file for the full value."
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


def build_workbook(candidates: list[dict], components: list[dict], *, run_count: int, revision: str) -> bytes:
    """Create six working sheets. The blue cells are intentionally available for the lab."""
    book = Workbook()
    book.remove(book.active)
    book.properties.title = "PROJECT H.U.M.A.N. Wet Lab Handoff"
    book.properties.creator = "PROJECT H.U.M.A.N."
    book.properties.description = (
        "Selected molecules, recorded computational evidence and editable laboratory submission."
    )
    summary = [
        {
            "item": "Purpose",
            "detail": "Review the selected molecules, prepare an experimental request and record observed results.",
        },
        {"item": "Saved runs in full PDF", "detail": run_count},
        {"item": "Selected candidates", "detail": len(candidates)},
        {"item": "Selected verified passers", "detail": sum(row["suggested"] for row in candidates)},
        {"item": "Selected records with evidence gaps", "detail": sum(bool(row["gaps"]) for row in candidates)},
        {"item": "Archive revision", "detail": revision},
        {"item": "Full generation report", "detail": "Full-Run-Generation-Report.pdf"},
        {
            "item": "Molecular identity",
            "detail": "candidates.csv and molecular_components.csv identify the exact CIFs, "
            "sequences and saved chemistry.",
        },
        {
            "item": "Computational evidence",
            "detail": "evidence/generation_metrics.csv, evidence/evaluation_metrics.csv and evidence/methods/ "
            "retain recorded values and method identity.",
        },
        {
            "item": "Integrity and gaps",
            "detail": "evidence/evidence_status.csv and artifacts.csv give scope, missing evidence, "
            "exported paths and checksums.",
        },
        {
            "item": "Experimental records",
            "detail": "evidence/experimental_records.csv preserves existing bench records and their "
            "candidate or run scope.",
        },
        {
            "item": "Review and submit",
            "detail": "Review identity and blockers, complete the blue laboratory fields in Constructs "
            "and Assay Requests, "
            "then record measurements in Assay Results. Add rows for additional assays or replicates.",
        },
        {
            "item": "Computational criterion",
            "detail": "Applicable protein complexes require at least two verified methods "
            "(ESMFold2, Boltz2 MSA, OpenDDE). "
            "Minimum ipSAE ≥ 0.5, ipTM ≥ 0.5, target-aligned binder Cα RMSD < 2.2 Å.",  # noqa: RUF001
        },
        {
            "item": "Evidence scope",
            "detail": "Each method retains its recorded scale, thresholds and provenance. "
            "Run-level records apply to the run. "
            "Blank laboratory cells await collaborator input.",
        },
    ]
    summary.extend(
        {
            "item": row["candidate_id"],
            "detail": f"{row['example_id']} | {row['target']} | {row['identity_status']} | {row['refold_status']}",
        }
        for row in candidates
    )
    start = _sheet(book, "Start Here", [("item", "Item", 37), ("detail", "Details", 108)], summary)
    for index in range(2, start.max_row + 1):
        start.row_dimensions[index].height = 40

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
        ],
        candidates,
    )

    production = [
        ("host", "Expression host", 28),
        ("synthesis_route", "Synthesis route / production method", 32),
        ("vector", "Vector", 22),
        ("tags", "Tags / labels", 22),
        ("modifications", "Requested modifications", 30),
        ("quantity", "Requested quantity", 18),
        ("quantity_unit", "Quantity unit", 17),
        ("purity", "Requested purity", 19),
        ("handling", "Handling / storage", 32),
        ("production_notes", "Production notes", 45),
    ]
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
        ],
        [row for row in components if row["role"] == "designed"],
        editable={key for key, _, _ in production},
    )

    request = [
        ("objective", "Experimental objective", 37),
        ("reagent", "Target reagent / lot", 32),
        ("measurement", "Proposed measurement", 30),
        ("controls", "Controls", 40),
        ("acceptance", "Acceptance criteria", 35),
        ("request_notes", "Request notes", 40),
    ]
    _sheet(
        book,
        "Assay Requests",
        [*common, ("target", "Recorded target / accession", 28), *request],
        candidates,
        editable={key for key, _, _ in request},
    )

    results = [
        ("assay_id", "Assay / request ID", 24),
        ("measurement", "Measured endpoint", 29),
        ("value", "Measured value", 20),
        ("unit", "Unit", 15),
        ("replicates", "Replicate count", 15),
        ("uncertainty", "Uncertainty / statistic", 28),
        ("lot", "Material lot", 22),
        ("conditions", "Experimental conditions", 45),
        ("raw_data", "Raw-data reference", 38),
        ("result_notes", "Result notes", 40),
    ]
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

    review = [
        ("lab_identity", "Lab identity verification", 30),
        ("disposition", "Laboratory disposition", 26),
        ("reviewer", "Reviewer", 25),
        ("review_date", "Review date", 20),
        ("review_notes", "Review notes", 42),
    ]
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
        ],
        candidates,
        editable={key for key, _, _ in review},
    )
    buffer = io.BytesIO()
    book.save(buffer)
    return buffer.getvalue()
