"""A shareable cover message and record index compiled from the checked handoff inventory."""

from __future__ import annotations

from collections import Counter

from rfproteina.disease.generation_report_data import generation_report_title
from rfproteina.disease.generation_report_locale import tr
from rfproteina.disease.publish import scrub_for_upload

if __package__:
    from .handoff_guide import files_by_scope, gap_explanation, record_issues, required_cells
    from .handoff_request import Brief, single_line
    from .handoff_summary import (
        GUIDE_NAME,
        SUMMARY_NAME,
        experimental_label,
        file_label,
        measurement_totals,
        modality_label,
        qualification_totals,
        status_label,
    )
else:
    from handoff_guide import files_by_scope, gap_explanation, record_issues, required_cells
    from handoff_request import Brief, single_line
    from handoff_summary import (
        GUIDE_NAME,
        SUMMARY_NAME,
        experimental_label,
        file_label,
        measurement_totals,
        modality_label,
        qualification_totals,
        status_label,
    )


def _line(*values: object) -> str:
    # A multiline saved label must not introduce an instruction or another record.
    return " · ".join(single_line(str(value)) for value in values if value)


def _file_summary(rows: list[dict], gaps: str = "") -> list[str]:
    kinds = Counter(row["kind"] for row in rows if row["path"])
    files = ", ".join(f"{file_label(kind)} ({count})" for kind, count in sorted(kinds.items()))
    lines = [_line(tr("Files included", "Fichiers inclus"), files or tr("None", "Aucun"))]
    missing, other = record_issues(rows, gaps)
    for row in missing:
        code = row["blocker"]
        lines.append(
            _line(
                tr("Unavailable at export", "Indisponible à l'exportation"),
                file_label(row["kind"]),
                gap_explanation(code),
                code,
            )
        )
    for code in other:
        lines.append(_line(tr("Recorded gap", "Lacune consignée"), gap_explanation(code), code))
    return lines


def submission_note(
    candidates: list[dict],
    artifacts: list[dict],
    locations: dict,
    *,
    checks: dict,
    runs: list[tuple[str, str, str, str]],
    title: str,
    revision: str,
    exported_on: str,
    brief: Brief | None,
) -> tuple[bytes, int]:
    """Return UTF-8 text and its cover length in bytes, before the detailed appendix."""
    study = generation_report_title(title.strip() or None, (run[3] or None for run in runs))
    by_candidate, by_run, _ = files_by_scope(artifacts)
    required = required_cells(checks)
    counts = Counter(row["run_id"] for row in candidates)
    cover = [
        _line("PROJECT H.U.M.A.N.", tr("Wet Lab Handoff", "Transfert au laboratoire"), exported_on),
        _line(study),
        "",
        _line(tr("Shortlisted records", "Dossiers présélectionnés"), str(len(candidates))),
        qualification_totals(candidates),
        measurement_totals(candidates),
        _line(tr("Runs represented in the shortlist", "Exécutions de la présélection"), str(len(counts))),
        _line(
            tr("Records with known gaps", "Dossiers avec lacunes connues"),
            str(sum(bool(row["gaps"]) for row in candidates)),
        ),
        _line(tr("Runs in the full report", "Exécutions du rapport complet"), str(len(runs))),
        "",
    ]
    if brief:
        cover.extend(_line(label, value) for label, value in brief.details())
    else:
        cover.append(
            tr(
                "Work and return arrangements are separate. Confirm them with the sender before responding.",
                "Le travail et le retour sont à convenir séparément avec la personne qui vous a envoyé ce dossier.",
            )
        )
    cover.extend(
        [
            "",
            tr(
                f"Extract Wet-Lab-Handoff.zip and open {GUIDE_NAME} to verify the files and find records by ID.",
                f"Extrayez Wet-Lab-Handoff.zip et ouvrez {GUIDE_NAME} pour vérifier les fichiers et repérer les ID.",
            ),
            tr(
                f"{SUMMARY_NAME} lists the selected records, known gaps and files in the ZIP.",
                f"{SUMMARY_NAME} indique les dossiers choisis, les lacunes et les fichiers du ZIP.",
            ),
            tr(
                "Full-Run-Generation-Report.pdf covers all selected runs and may include other records.",
                "Full-Run-Generation-Report.pdf couvre toutes les exécutions et peut inclure d'autres dossiers.",
            ),
        ]
    )
    if brief and brief.reply:
        total = sum(map(len, required.values()))
        cover.append(_line(tr("Required workbook cells", "Cellules requises dans le classeur"), str(total)))
        cover.append(
            tr(
                "Fill the underlined blue cells in a copy. Check it in Start-Here.html before returning it.",
                "Remplissez les cellules bleues soulignées dans une copie. "
                "Vérifiez-la dans Start-Here.html avant le retour.",
            )
        )
    cover.extend(["", _line(tr("Archive revision", "Révision de l'archive"), revision)])
    message = (scrub_for_upload("\n".join(cover)) + "\n").encode("utf-8")
    index = [
        "",
        tr("SHORTLIST", "PRÉSÉLECTION"),
        "",
        tr(
            "Use the full ID after sorting. Cell references refer to the original workbook.",
            "Après un tri, utilisez l'ID complet. Les cellules indiquées sont celles du classeur original.",
        ),
        tr(
            "Computational status and experimental records are reported separately.",
            "Les résultats des calculs et les données expérimentales sont présentés séparément.",
        ),
    ]
    for n, row in enumerate(candidates, 1):
        key = row["candidate_id"]
        cells = locations[key]
        requested = [
            _line(tr("Required cells", "Cellules requises"), sheet, ", ".join(required[key, sheet]))
            for sheet in cells
            if (key, sheet) in required
        ]
        index.extend(
            [
                "",
                _line(f"{n:02}", row["example_id"], row["target"], modality_label(row["modality"])),
                _line("candidate_id", key),
                _line("run_id", row["run_id"], row["original_run_name"], row["disease"]),
                _line("Lab-Submission.xlsx", "Candidates!" + cells["Candidates"][0], "Review!" + cells["Review"][0]),
                *requested,
                _line(
                    tr("Identity", "Identité"),
                    status_label(row["identity_status"], identity=True),
                    tr("Refolding", "Repliement"),
                    status_label(row["refold_status"]),
                    tr("Screening record", "Dossier de criblage"),
                    status_label(row["screen_status"]),
                ),
                _line(
                    tr("Experimental record and scope", "Données expérimentales · portée et état"),
                    experimental_label(row["experimental_status"]),
                ),
                *_file_summary(by_candidate[key], row["gaps"]),
            ]
        )
    index.extend(["", tr("SHARED RUN FILES", "FICHIERS COMMUNS PAR EXÉCUTION")])
    for key, name, target, _ in runs:
        index.extend(
            [
                "",
                _line("run_id", key, name, target),
                _line(tr("Shortlisted records", "Dossiers présélectionnés"), str(counts[key])),
                *_file_summary(by_run[key]),
            ]
        )
    index.extend(
        [
            "",
            tr("REFERENCES", "RÉFÉRENCES"),
            _line(
                "candidates.csv",
                "molecular_components.csv",
                tr("Selected records and component IDs", "Dossiers choisis et ID des composants"),
            ),
            _line("evidence/evidence_status.csv", tr("Gaps and scope", "Lacunes et portée")),
            _line("evidence/experimental_records.csv", tr("Recorded observations and scope", "Observations et portée")),
            _line(
                "artifacts.csv", tr("Exported paths, sizes and SHA-256 checksums", "Chemins, tailles et sommes SHA-256")
            ),
            tr(
                "See Start-Here.html for matching CSV rows. Keep each method's units and thresholds separate.",
                "Consultez Start-Here.html pour les lignes CSV. Conservez les unités et les seuils de chaque méthode.",
            ),
        ]
    )
    appendix = (scrub_for_upload("\n".join(index)) + "\n").encode("utf-8")
    return message + appendix, len(message)
