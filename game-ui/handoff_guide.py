"""Self-contained recipient document for the extracted ZIP. All record values are plain text."""

from __future__ import annotations

import base64
import hashlib
import json
from collections import defaultdict
from html import escape
from pathlib import Path
from urllib.parse import quote

from rfproteina.disease.generation_report_data import generation_report_title
from rfproteina.disease.generation_report_locale import report_language, tr
from rfproteina.disease.publish import scrub_for_upload

if __package__:
    from .handoff_request import Brief, workbook_label
    from .handoff_summary import (
        GUIDE_NAME,
        NOTE_NAME,
        SUMMARY_NAME,
        experimental_label,
        file_label,
        measurement_totals,
        qualification_blocker_label,
        qualification_totals,
        status_label,
    )
else:
    from handoff_request import Brief, workbook_label
    from handoff_summary import (
        GUIDE_NAME,
        NOTE_NAME,
        SUMMARY_NAME,
        experimental_label,
        file_label,
        measurement_totals,
        qualification_blocker_label,
        qualification_totals,
        status_label,
    )

# Browser verification uses one Web Crypto digest per block for large files.
BLOCK_SIZE = 4 * 1024 * 1024

_GAPS = {
    "candidate_research_trace_missing": ("No trace was linked to this record.", "Aucune trace liée à ce dossier."),
    "refold_criterion_unresolved": (
        "The recorded evidence does not settle the refolding criterion.",
        "Les données ne permettent pas de trancher le critère de repliement.",
    ),
    "synthesis_review_receipt_absent": ("No review receipt was found.", "Aucun reçu de révision trouvé."),
    "experimental_evidence_not_recorded": (
        "No experimental result was recorded here.",
        "Aucun résultat expérimental consigné ici.",
    ),
    "bench_record_scope_unverified": (
        "It is unclear which record the result applies to.",
        "On ignore à quel dossier le résultat se rapporte.",
    ),
    "target_identity_not_fully_recorded": (
        "Part of the target identifier is missing.",
        "Une partie de l'identifiant de la cible manque.",
    ),
    "chain_assignment_unverified": (
        "The recorded chain assignments could not be confirmed.",
        "Les attributions de chaînes n'ont pas pu être confirmées.",
    ),
    "metrics_not_recorded": (
        "No measurements were recorded in this table.",
        "Aucune mesure consignée dans ce tableau.",
    ),
    "metrics_row_absent": ("The table has no matching row.", "Le tableau ne contient aucune ligne correspondante."),
    "screen_not_recorded": ("No screening record was found.", "Aucun dossier de criblage trouvé."),
    "legacy_screen_without_design_digest": (
        "The older screening record lacks a design checksum.",
        "Le dossier de criblage antérieur ne contient pas la somme de contrôle de la conception.",
    ),
    "screen_design_identity_unverified": (
        "The screening record could not be tied to this design.",
        "Le dossier de criblage n'a pas pu être associé à cette conception.",
    ),
    "screen_design_digest_mismatch": (
        "The screening checksum differs from the saved design.",
        "La somme de contrôle du criblage diffère de celle de la conception.",
    ),
    "method_report_absent": ("No report was saved for this method.", "Aucun rapport enregistré pour cette méthode."),
    "attributable_prediction_unavailable": (
        "No prediction file could be attributed to this record.",
        "Aucun fichier de prédiction attribuable à ce dossier.",
    ),
    "prediction_missing_or_unreadable": (
        "The prediction file was missing or unreadable.",
        "Le fichier de prédiction était absent ou illisible.",
    ),
    "confidence_file_missing": ("The confidence file was absent.", "Le fichier de confiance était absent."),
    "confidence_unreadable": ("The confidence file could not be read.", "Impossible de lire le fichier de confiance."),
    "unsupported_confidence_format": (
        "This confidence file format could not be exported.",
        "Ce format de fichier de confiance ne pouvait pas être exporté.",
    ),
    "conditioning_input_missing": ("The input was absent.", "Le fichier d'entrée était absent."),
    "conditioning_input_unreadable": ("An input could not be read.", "Une entrée était illisible."),
    "conditioning_input_missing_or_unreadable": (
        "At least one input was absent or unreadable.",
        "Au moins une entrée était absente ou illisible.",
    ),
    "conditioning_input_assignment_unresolved": (
        "The input linked to this record is uncertain.",
        "Le lien entre l'entrée et ce dossier est incertain.",
    ),
    "run_provenance_missing": ("No provenance file was saved.", "Aucun fichier de provenance enregistré."),
    "provenance_file_unreadable": ("A provenance file could not be read.", "Un fichier de provenance était illisible."),
    "cif_only_modified_chemistry": (
        "The CIF retains details that FASTA cannot represent.",
        "Le CIF conserve les détails que le format FASTA ne peut pas représenter.",
    ),
    "separate_saved_nomination_absent": (
        "No separate saved nomination was available.",
        "Aucune désignation distincte enregistrée.",
    ),
}


def _text(value: object) -> str:
    return escape(scrub_for_upload(str(value)))


def gap_explanation(code: str) -> str:
    """Use the same wording in both recipient documents, including method-prefixed codes."""
    reason = _GAPS.get(code.rsplit(": ", 1)[-1])
    return (
        tr(*reason)
        if reason
        else tr(
            "Check this recorded issue with the sender.", "Vérifiez ce point avec la personne qui a envoyé le dossier."
        )
    )


def _gap(code: str) -> str:
    return f"<li>{_text(gap_explanation(code))}<code>{_text(code)}</code></li>"


def _link(path: str, caption: str) -> str:
    return f'<a href="./{quote(path, safe="/")}">{_text(caption)}</a>'


def _files(rows: list[dict]) -> str:
    links = []
    for row in rows:
        if not row["path"]:
            continue
        title = file_label(row["kind"])
        path = row["path"]
        links.append(f"<li>{_link(path, title)}<code>{_text(path)}</code></li>")
    if not links:
        return ""
    return f'<ul class="files">{"".join(links)}</ul>'


def record_issues(rows: list[dict], gaps: str = "") -> tuple[list[dict], list[str]]:
    """An absent export and the same blocker in evidence_status.csv describe one issue."""
    missing = [item for item in rows if not item["path"] and item["kind"] != "evidence_availability"]
    repeated = {item["blocker"] for item in missing}
    return missing, [code for code in gaps.splitlines() if code and code not in repeated]


def _issues(rows: list[dict], gaps: str = "") -> str:
    missing, notes = record_issues(rows, gaps)
    parts = []
    if missing:
        parts.append("<h4>" + tr("Unavailable at export", "Indisponibles à l'exportation") + "</h4>")
        for item in missing:
            parts.append(f'<p>{_text(file_label(item["kind"]))} · {_text(status_label(item["status"]))}</p>')
            parts.append('<ul class="issues">' + _gap(item["blocker"]) + "</ul>")
    if notes:
        parts.append("<h4>" + tr("Other recorded gaps", "Autres lacunes consignées") + "</h4>")
        parts.append(f'<ul class="issues">{"".join(map(_gap, notes))}</ul>')
    return "".join(parts)


def _table_guide(tables: dict[str, list[str]], *, run: bool = False) -> str:
    if not tables:
        return ""
    heading = (
        tr("CSV rows for the whole run", "Lignes CSV de toute l'exécution")
        if run
        else tr("CSV rows for this ID", "Lignes CSV de cet ID")
    )
    note = tr(
        "Use the original spreadsheet order with headers in row 1. Some rows document a gap.",
        "Gardez l'ordre original du tableur, avec les titres à la ligne 1. Certaines lignes signalent une lacune.",
    )
    links = "".join(f'<li>{_link(path, path)}<code>{", ".join(ranges)}</code></li>' for path, ranges in tables.items())
    return f'<details class="tables"><summary>{heading}</summary><p>{note}</p><ul>{links}</ul></details>'


def _cell_reference(sheet: str, places: list[str], requested: list[str]) -> str:
    extra = ""
    if requested:
        label = tr("Required", "Requis")
        extra = f'<span class="required">{label} · {", ".join(requested)}</span>'
    return f"<div><dt>{sheet}</dt><dd><code>{', '.join(places)}</code>{extra}</dd></div>"


def _record(
    row: dict, number: int, cells: dict, files: list[dict], run_number: int, tables: dict, required: dict
) -> str:
    key = row["candidate_id"]
    name = row["example_id"]
    run = row["original_run_name"]
    issues = _issues(files, row["gaps"])
    status = [
        (tr("Identity", "Identité"), status_label(row["identity_status"], identity=True)),
        (tr("Refolding", "Repliement"), status_label(row["refold_status"])),
        (tr("Screening record", "Dossier de criblage"), status_label(row["screen_status"])),
        (
            tr("Experimental record · scope / status", "Données expérimentales · portée / état"),
            experimental_label(row["experimental_status"]),
        ),
    ]
    for label, field in (
        ("PDBCheck", "pdbcheck_status"),
        (tr("Calibrated bond-angle verdict", "Verdict des angles de liaison étalonnés"),
         "calibrated_bond_angle_status"),
        (tr("Automated screen review", "Examen automatisé du criblage"), "computational_review_status"),
        (tr("Computational verdict", "Verdict de calcul"), "computational_verdict"),
        (tr("Experimental review", "Examen expérimental"), "experimental_review_status"),
        (tr("Scientific qualification", "Qualification scientifique"), "scientific_qualification_status"),
    ):
        if field in row:
            status.append((label, status_label(row[field])))
    if row.get("calibrated_bond_angle_summary"):
        status.append((tr("Angle measurements", "Mesures des angles"), row["calibrated_bond_angle_summary"]))
    if row.get("public_reference_accession"):
        status.append((tr("Deposited accession", "Numéro d'accès déposé"), row["public_reference_deposited"] or "—"))
        status.append((tr("RCSB SIFTS accession", "Numéro d'accès SIFTS du RCSB"), row["public_reference_accession"]))
    qualification = ""
    if row.get("scientific_qualification_blockers"):
        reasons = "".join(f"<li>{_text(qualification_blocker_label(reason))}<code>{_text(reason)}</code></li>"
                          for reason in row["scientific_qualification_blockers"].splitlines())
        title = tr("Scientific qualification blockers", "Obstacles à la qualification scientifique")
        qualification = f"<h3>{title}</h3><ul>{reasons}</ul>"
    values = "".join(f"<div><dt>{label}</dt><dd>{_text(value)}</dd></div>" for label, value in status)
    references = "".join(
        _cell_reference(sheet, places, required.get((key, sheet), [])) for sheet, places in cells.items()
    )
    selection = (
        tr("Selected from verified suggestions", "Sélection parmi les suggestions vérifiées")
        if row["suggested"]
        else tr("Selected for manual review", "Sélection pour examen manuel")
    )
    caption = tr("Recorded gaps", "Lacunes consignées") if issues else tr("No recorded gaps", "Aucune lacune consignée")
    context = " · ".join(_text(part) for part in (row["target"], run) if part)
    return f"""
<details class="record" id="record-{number}" data-gaps="{int(bool(issues))}" data-run="{_text(row["run_id"])}">
<summary><span class="ordinal">{number:02}</span>
<span><strong>{_text(name)}</strong><span class="context">{context}</span><code>{_text(key)}</code></span>
<span class="signal">{caption}</span></summary>
<div class="body">
<p>{selection} · <a href="#run-{run_number}">{tr("Shared run files", "Fichiers communs de l'exécution")}</a></p>
<dl class="status">{values}</dl>
{qualification}
<div class="split"><section><h3>{tr("Workbook cells", "Cellules du classeur")}</h3>
<p>{tr(
    "Candidates is for reference. The other ranges are editable.",
    "Consultez Candidates. Les autres plages sont modifiables.",
)}</p>
<dl class="cells">{references}</dl></section>
<section><h3>{tr("Files for this record", "Fichiers de ce dossier")}</h3>{_files(files)}</section></div>
{_table_guide(tables)}
{issues}
</div></details>"""


def _inventory(artifacts: list[dict], blocks: dict[str, list[str]]) -> str:
    # Only exported paths belong in the receiving check. No paths from missing-source rows.
    return "".join(
        f'<i data-path="{_text(item["path"])}" data-size="{item["size"]}" '
        f'data-hashes="{" ".join(blocks.get(item["path"], [item["exported_sha256"]]))}"></i>'
        for item in artifacts
        if item["path"]
    )


def files_by_scope(artifacts: list[dict]) -> tuple[dict, dict, list]:
    by_record, by_run, common = defaultdict(list), defaultdict(list), []
    for item in artifacts:
        if item["candidate_id"]:
            by_record[item["candidate_id"]].append(item)
        elif item["run_id"]:
            by_run[item["run_id"]].append(item)
        else:
            common.append(item)
    return by_record, by_run, common


def required_cells(checks: dict | None) -> dict[tuple[str, str], list[str]]:
    """Match the original workbook by record and sheet, excluding locked exceptions."""
    required = defaultdict(list)
    if checks:
        for sheet, spec in checks["sheets"].items():
            for n, identity in enumerate(spec["ids"]):
                for column in spec["required"]:
                    if column not in spec["except"].get(n, []):
                        required[identity[0], sheet].append(f"{column}{n+2}")
    return required


def _column_index(columns: dict[str, dict[str, str]] | None, checks: dict | None) -> str:
    """Render actual sheet addresses even when the reader has no script or Excel support."""
    if not columns:
        return ""
    groups = []
    for sheet, entries in columns.items():
        requested = checks["sheets"][sheet]["required"] if checks else {}
        caption = workbook_label(sheet)
        title = caption if caption == sheet else f"{caption} ({sheet})"
        items = []
        for letter, heading in entries.items():
            label = workbook_label(heading)
            original = f'<span lang="en">{_text(heading)}</span>' if label != heading else ""
            flag = ""
            if letter in requested:
                flag = '<strong class="required">' + tr("Requested", "Champ demandé") + "</strong>"
            items.append(f"<li><code>{_text(sheet)}!{letter}1</code><div>{_text(label)}{original}{flag}</div></li>")
        groups.append(f'<section><h4>{_text(title)}</h4><ul>{"".join(items)}</ul></section>')
    toggle = ""
    if checks:
        toggle = (
            '<label><input id="column-required" type="checkbox"> '
            + tr("Requested fields only", "Champs demandés seulement")
            + "</label>"
        )
    return f"""
<details id="columns">
<summary>{tr("Workbook column index", "Lexique des colonnes du classeur")}</summary>
<p>{tr(
    "Each address points to the header in row 1. Open a record below for its own row and requested cells.",
    "Chaque adresse indique la cellule de l'en-tête, à la ligne 1. Ouvrez un dossier ci-dessous pour "
    "repérer sa ligne et les cellules demandées.",
)}</p>
<div id="column-tools" hidden>
<label for="column-search">{tr(
    "Find a sheet, heading or cell address",
    "Rechercher une feuille, un en-tête en français ou en anglais, ou une adresse de cellule",
)}</label>
<div class="actions">
<input id="column-search" type="search" aria-controls="column-list" autocomplete="off" placeholder="Review!L2">
{toggle}
<output id="column-count" role="status"></output>
<button type="button" id="column-reset">{tr("Reset", "Réinitialiser")}</button>
</div></div>
<div id="column-list" tabindex="0">{"".join(groups)}</div>
</details>"""


def render_guide(
    candidates: list[dict],
    artifacts: list[dict],
    locations: dict,
    blocks: dict,
    *,
    table_rows: dict[tuple[str, str], dict[str, list[str]]],
    runs: list[tuple[str, str, str, str]],
    title: str,
    revision: str,
    language: str,
    exported_on: str,
    manifest_prefix: bytes,
    brief: Brief | None = None,
    checks: dict | None = None,
    columns: dict[str, dict[str, str]] | None = None,
) -> bytes:
    with report_language(language):
        study = generation_report_title(title.strip() or None, (run[3] or None for run in runs))
        by_record, by_run, common = files_by_scope(artifacts)
        run_numbers = {run[0]: i for i, run in enumerate(runs, 1)}
        records = []
        included = set()
        required = required_cells(checks)
        for i, row in enumerate(candidates, 1):
            key = row["candidate_id"]
            included.add(row["run_id"])
            tables = table_rows.get((row["run_id"], key), {})
            records.append(
                _record(row, i, locations[key], by_record[key], run_numbers[row["run_id"]], tables, required)
            )
        shared = []
        for key, name, target, _ in runs:
            rows = by_run[key]
            scope = ""
            if key not in included:
                note = tr(
                    "The full report covers this run. No shortlisted record comes from it.",
                    "Le rapport complet inclut cette exécution. Aucun dossier présélectionné n'en provient.",
                )
                scope = f"<p>{note}</p>"
            context = " · ".join(_text(part) for part in (name, target) if part)
            tables = table_rows.get((key, ""), {})
            shared.append(
                f'<section id="run-{run_numbers[key]}" class="run"><h3>{context}</h3>'
                f"<code>{_text(key)}</code>{scope}{_files(rows)}"
                f"{_table_guide(tables, run=True)}{_issues(rows)}</section>"
            )
        return _document(
            study,
            language,
            revision,
            exported_on,
            candidates,
            len(runs),
            "".join(records),
            "".join(shared),
            common,
            _inventory(artifacts, blocks),
            manifest_prefix,
            brief,
            checks,
            _column_index(columns, checks),
        ).encode("utf-8")


def _document(
    study: str,
    language: str,
    revision: str,
    date: str,
    candidates: list[dict],
    runs: int,
    records: str,
    shared: str,
    common: list[dict],
    inventory: str,
    manifest_prefix: bytes,
    brief: Brief | None,
    checks: dict | None,
    column_index: str,
) -> str:
    css = Path(__file__).with_name("handoff-guide.css").read_text(encoding="utf-8")
    script = Path(__file__).with_name("handoff-guide.js").read_text(encoding="utf-8")
    if checks:
        script += "\n" + Path(__file__).with_name("handoff-response.js").read_text(encoding="utf-8")
    digest = base64.b64encode(hashlib.sha256(script.encode()).digest()).decode("ascii")
    heading = tr("Recipient guide", "Guide de réception")
    report = "Full-Run-Generation-Report.pdf"
    workbook = "Lab-Submission.xlsx"
    others = [item for item in common if item["path"] not in {SUMMARY_NAME, NOTE_NAME, workbook, report}]
    reply_title = tr("What to return", "Éléments à retourner")
    if brief:
        reply_title = (
            tr("Check your response", "Vérifier votre réponse")
            if brief.reply
            else tr("Questions for the sender", "Questions à poser")
        )
    return f"""<!doctype html>
<html lang="{language}">
<head>
<meta charset="utf-8">
<meta http-equiv="Content-Security-Policy"
content="default-src 'none'; script-src 'sha256-{digest}';
style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="referrer" content="no-referrer">
<title>{heading} | {_text(study)}</title>
<style>{css}</style>
</head>
<body><main>
<header><b>PROJECT H.U.M.A.N.</b><span>{tr("Wet Lab Handoff", "Transfert au laboratoire")} / {date}</span></header>
<div class="intro">
<p class="kicker">{heading}</p>
<h1>{_text(study)}</h1>
<p>{tr("Shortlisted records", "Dossiers présélectionnés")} <strong>{len(candidates)}</strong> &nbsp;·&nbsp;
{tr("Runs in full report", "Exécutions du rapport complet")} <strong>{runs}</strong></p>
<p>{_text(qualification_totals(candidates))}</p>
<p>{_text(measurement_totals(candidates))}</p>
<nav>{_link(SUMMARY_NAME, tr("Printable summary", "Sommaire à imprimer"))}
{_link(NOTE_NAME, tr("Submission note", "Note de transfert"))}
{_link(workbook, tr("Excel workbook", "Classeur Excel"))}
<a href="#records">{tr("Find a record", "Trouver un dossier")}</a>
{('<a href="#columns">' + tr('Column index', 'Lexique des colonnes') + '</a>') if column_index else ''}
<a href="#reply">{reply_title}</a>
<a href="#shared">{tr("All run files", "Fichiers par exécution")}</a></nav>
</div>

{_assignment(brief)}
<section class="check">
<h2><span>01</span>{tr("Check your copy", "Vérifier votre copie")}</h2>
<p>{tr(
    "Extract the entire ZIP to a new folder. Before editing, choose the folder containing this "
    "guide. Your browser may say “Upload”. The check runs locally and sends nothing.",
    "Extrayez le ZIP dans un nouveau dossier. Avant toute modification, choisissez le dossier "
    "contenant ce guide. Même si le navigateur propose un téléversement, la vérification se fait "
    "sur cet appareil, sans envoi.",
)}</p>
<div class="actions" id="verify" hidden>
<input id="folder" type="file" multiple webkitdirectory>
<label for="folder">{tr("Choose extracted folder", "Choisir le dossier extrait")}</label>
<output id="result" role="status">{tr("Not checked on this device", "Copie non vérifiée sur cet appareil")}</output>
</div>
<ul id="problems"></ul>
<p id="fallback">{tr(
    "If folder selection is unavailable, compare sizes and SHA-256 values with the",
    "Si vous ne pouvez pas sélectionner le dossier, comparez les tailles et les sommes SHA-256 aux valeurs du",
)} <a href="#manual">{tr("checksum manifest", "manifeste des sommes de contrôle")}</a>.</p>
<details><summary>{tr("What does the check cover?", "Que vérifie cet outil?")}</summary>
<p>{tr(
    "It checks the files delivered at export, including this guide. The original archive may "
    "already have gaps. Those are listed below. A match confirms consistency with the inventory. "
    "It cannot confirm who sent the ZIP or validate the research.",
    "Il compare les fichiers reçus, y compris ce guide, à l'inventaire du ZIP. Les lacunes déjà "
    "présentes dans l'archive sont indiquées ci-dessous. Cette vérification ne confirme ni l'identité "
    "de l'expéditeur ni la validité des données scientifiques.",
)}</p>
<p>{tr(
    "For a mismatch, extract the original ZIP again into an empty folder. If it persists, quote "
    "the affected paths and archive revision to the sender.",
    "En cas d'écart, extrayez de nouveau le ZIP original dans un dossier vide. Si l'écart "
    "persiste, signalez les chemins touchés et la révision de l'archive à la personne qui vous a "
    "envoyé le ZIP.",
)}</p></details>
</section>

<section id="records">
<h2><span>02</span>{tr("Find a shortlisted record", "Trouver un dossier présélectionné")}</h2>
{column_index}
<p>{tr(
    "Open a record for its files, workbook cells and known gaps. Names can repeat. Use the full "
    "candidate ID in column A, especially after sorting.",
    "Ouvrez un dossier pour voir ses fichiers, ses cellules et ses lacunes. Les noms peuvent se "
    "répéter. Fiez-vous à l'ID complet de la colonne A, surtout après un tri.",
)}</p>
<p class="note">{tr(
    "A computational pass is not an experimental result. An unresolved or untested status means "
    "the evidence does not support a decision.",
    "La réussite d'un critère de calcul ne constitue pas un résultat expérimental. Un statut "
    "indéterminé ou non testé signifie que les données ne permettent pas de trancher.",
)}</p>
<div id="filters" hidden>
<label for="search">{tr(
    "Search by ID, sample, target or run",
    "Rechercher un ID, un échantillon, une cible ou une exécution",
)}</label>
<div class="actions"><input type="search" id="search" autocomplete="off">
<label><input type="checkbox" id="gaps"> {tr("With gaps only", "Avec lacunes seulement")}</label>
<output id="found" role="status"></output>
<button id="reset" type="button">{tr("Reset", "Réinitialiser")}</button></div></div>
<div id="shortlist">{records}</div>
</section>

<section id="reply"><h2><span>03</span>{reply_title}</h2>
{_reply_instructions(brief,checks)}
<p class="revision">{tr("Archive revision", "Révision de l'archive")} <code id="revision">{_text(revision)}</code></p>
<div id="message" hidden>
<label for="draft">{tr("Question for the sender", "Question pour l'expéditeur")}</label>
<p>{tr(
    "Select a recorded gap or file problem to include its details. Copy the text into your usual "
    "channel. This page sends nothing.",
    "Sélectionnez une lacune ou un problème de fichier pour inclure les détails. Copiez le texte "
    "dans votre outil de communication habituel. Cette page n'envoie rien.",
)}</p>
<textarea id="draft" readonly rows="6"></textarea>
<button type="button" id="general">{tr("General question", "Question générale")}</button>
</div>
</section>

{_shared_section(report, shared, others)}
<footer>
<a href="#records">{tr("Back to the shortlist", "Retour à la présélection")}</a>
<span>PROJECT H.U.M.A.N.</span></footer>
</main>
<div hidden id="inventory" data-guide="{GUIDE_NAME}" data-prefix="{hashlib.sha256(manifest_prefix).hexdigest()}"
data-prefix-size="{len(manifest_prefix)}" data-block="{BLOCK_SIZE}">{inventory}</div>
<script>{script}</script>
</body></html>
"""


def _assignment(brief: Brief | None) -> str:
    if brief is None:
        return ""
    parts = ['<section id="assignment"><h2>' + tr("Recipient instructions", "Consignes au destinataire") + "</h2>"]
    if brief.reply:
        parts.append(
            "<p>"
            + tr(
                "Apply the request to all shortlisted records. Only editable cells in the listed fields are required.",
                "La demande porte sur tous les dossiers présélectionnés. Seules les cellules modifiables des champs "
                "indiqués sont requises.",
            )
            + "</p>"
        )
    parts.append('<dl class="sheets">')
    for label, value in brief.details():
        locator = ' id="request-id"' if value == brief.request_id else ""
        parts.append(f"<dt>{_text(label)}</dt><dd{locator}>{_text(value)}</dd>")
    parts.append("</dl></section>")
    return "".join(parts)


def _reply_instructions(brief: Brief | None, checks: dict | None) -> str:
    if brief and not brief.reply:
        return (
            "<p>"
            + tr(
                "No return is requested. Keep the files for reference. You can still ask about a gap.",
                "Aucun retour demandé. Conservez les fichiers pour consultation. Vous pouvez signaler une lacune.",
            )
            + "</p>"
        )
    if brief:
        return _return_check(brief, checks)
    return f"""<p>{tr(
    "Keep the original files unchanged. Save a working copy of Lab-Submission.xlsx outside this "
    "folder. The references above point to the original rows. Edit only blue cells and leave "
    "unknowns blank.",
    "Gardez les originaux intacts. Enregistrez une copie de Lab-Submission.xlsx hors de ce "
    "dossier. Les références ci-dessus visent les lignes d'origine. Modifiez seulement les "
    "cellules bleues et laissez les valeurs inconnues en blanc.",
)}</p>
<dl class="sheets">
<dt>Review</dt><dd>{tr(
    "Record questions, your decision and any unresolved ID or file reference.",
    "Notez vos questions, votre décision et tout ID ou fichier à clarifier.",
)}</dd>
<dt>Constructs</dt><dd>{tr(
    "There may be several rows for one ID. Match the component ID in column B.",
    "Un ID peut avoir plusieurs lignes. Repérez l'ID du composant dans la colonne B.",
)}</dd>
<dt>Assay Requests</dt><dd>{tr(
    "Use for agreed requests. A blank form does not specify the work expected.",
    "Consignez les demandes convenues. Un formulaire vide ne précise pas le travail attendu.",
)}</dd>
<dt>Assay Results</dt><dd>{tr(
    "Keep the existing observations. Use the blue cells for additional results and raw data "
    "references.",
    "Conservez les observations existantes. Inscrivez les nouveaux résultats et les références aux "
    "données brutes dans les cellules bleues.",
)}</dd></dl>
<p>{tr(
    "For a review, return your working copy with the Review fields filled in. Confirm any other "
    "deliverables, the deadline and the return channel with the sender. No return address or "
    "deadline is set by this ZIP.",
    "Pour un examen, retournez votre copie de travail en remplissant les champs de Review. "
    "Confirmez les autres livrables, l'échéance et le mode de retour avec la personne qui vous a "
    "envoyé le ZIP. Le ZIP ne fournit ni adresse de retour ni échéance.",
)}</p>
"""


def _return_check(brief: Brief, checks: dict) -> str:
    spec = escape(json.dumps(checks, separators=(",", ":")))
    extra = ""
    if brief.extras:
        extra_label = tr("I have included the additional items", "J'ai joint les éléments supplémentaires")
        extra = (
            '<label class="extras"><input type="checkbox" id="extras-checked"> '
            f"{extra_label} · {_text(brief.extras)}</label>"
        )
    return f"""
<p>{tr(
    "Save a working copy of Lab-Submission.xlsx outside the extracted folder. Fill the blue cells "
    "underlined in green on every applicable row. Preserve the IDs. If you cannot supply an entry, "
    "ask the sender how to handle it.",
    "Enregistrez une copie de Lab-Submission.xlsx hors du dossier extrait. Remplissez les cellules "
    "bleues soulignées en vert de chaque ligne applicable. Conservez les ID. Si une réponse vous "
    "manque, demandez à la personne qui vous a envoyé le dossier comment procéder.",
)}</p>
<div id="response" data-spec="{spec}">
<dl id="check-status" hidden>
<dt>{tr("Original folder", "Dossier d'origine")}</dt><dd id="check-package"></dd>
<dt>{tr("Workbook IDs", "ID du classeur")}</dt><dd id="check-identity"></dd>
<dt>{tr("Required entries", "Champs obligatoires")}</dt><dd id="check-fields"></dd>
{f'<dt>{tr("Additional items", "Éléments supplémentaires")}</dt><dd id="check-extras"></dd>' if brief.extras else ""}
</dl>
<div class="actions" id="response-picker" hidden>
<input id="response-file" type="file" accept=".xlsx">
<label for="response-file">{tr("Check saved workbook", "Vérifier le classeur enregistré")}</label>
<span id="response-name"></span>
</div>
<p>{tr(
    "The local check compares IDs and looks for entries in the required cells. It does not assess "
    "their meaning, verify attachments or send anything. Repeat the check after saving changes.",
    "La vérification se fait sur votre appareil. Elle compare les ID et repère les champs obligatoires "
    "vides. Elle ne valide ni le contenu ni les pièces jointes et ne transmet rien. Refaites la "
    "vérification après avoir enregistré vos modifications.",
)}</p>
<p id="response-fallback">{tr(
    "If the checker is unavailable, compare the request ID, all candidate and component IDs and "
    "the required cells with this guide. Match by ID after sorting.",
    "Si la vérification ne fonctionne pas, utilisez ce guide pour comparer l'ID de la demande, les ID "
    "des candidats et des composants et les cellules requises. Après un tri, fiez-vous aux ID.",
)}</p>
{extra}
<output id="response-result" role="status">{tr("Workbook not checked", "Classeur non vérifié")}</output>
<div class="actions" id="response-pages" hidden>
<button type="button" id="response-prev" aria-controls="response-errors">{tr("Previous", "Précédent")}</button>
<span id="response-page" role="status"></span>
<button type="button" id="response-next" aria-controls="response-errors">{tr("Next", "Suivant")}</button>
</div>
<ul id="response-errors"></ul>
</div>
<p class="return-route"><strong>{tr("Return your saved copy", "Retour de la copie enregistrée")}</strong>
 · {_text(brief.return_to)} · {_text(brief.channel)} ·
{_text(brief.deadline or tr("No fixed deadline", "Aucune date limite"))}
<br><a href="#assignment">{tr("Review the instructions", "Revoir les consignes")}</a></p>
"""


def _shared_section(report: str, shared: str, others: list[dict]) -> str:
    return f"""<section id="shared">
<h2><span>04</span>{tr("Run files and supporting records", "Fichiers des exécutions et pièces justificatives")}</h2>
<p>{_link(report, tr("Full generation report", "Rapport de génération complet"))} ·
{tr(
    "Covers all selected runs. Only the shortlisted records above were selected for handoff.",
    "Couvre toutes les exécutions choisies. Seuls les dossiers présélectionnés ci-dessus font "
    "partie du transfert individuel.",
)}</p>
{shared}
<h3>{tr("Tables and references", "Tableaux et références")}</h3>
<p>{tr(
    "Filter by candidate_id and run_id. Run-level entries apply to the whole run. Keep each "
    "method's original units, thresholds and scope.",
    "Filtrez par candidate_id et run_id. Les données globales concernent toute l'exécution. "
    "Respectez les unités, les seuils et la portée de chaque méthode.",
)}</p>
{_files(others)}
<h3 id="manual">{_link("artifacts.csv", tr("Checksum manifest", "Manifeste des sommes de contrôle"))}</h3>
<p>{tr(
    "For a manual check, compare each path's file size in bytes and SHA-256 with size and "
    "exported_sha256. Rows without paths describe known gaps. The manifest excludes itself.",
    "Pour une vérification manuelle, comparez la taille en octets et le SHA-256 de chaque fichier "
    "aux champs size et exported_sha256. Les lignes sans chemin indiquent des lacunes connues. Le "
    "manifeste exclut sa propre entrée.",
)}</p>
</section>
"""
