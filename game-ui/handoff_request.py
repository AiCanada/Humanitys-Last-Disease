"""Optional return instructions for an export. No changes to saved research or measured values."""

from __future__ import annotations

import hashlib
import json
import re
import unicodedata
from dataclasses import dataclass
from datetime import date
from functools import cache
from pathlib import Path
from urllib.parse import unquote

from rfproteina.disease.generation_report_locale import french, tr
from rfproteina.disease.publish import scrub_for_upload

# One source for the sender's choices, workbook columns and offline response checks.
EDITABLE_COLUMNS = {
    "Review": [
        ("lab_identity", "Lab identity verification", 30),
        ("disposition", "Laboratory disposition", 26),
        ("reviewer", "Reviewer", 25),
        ("review_date", "Review date", 20),
        ("review_notes", "Review notes", 42),
    ],
    "Constructs": [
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
    ],
    "Assay Requests": [
        ("objective", "Experimental objective", 37),
        ("reagent", "Target reagent / lot", 32),
        ("measurement", "Proposed measurement", 30),
        ("controls", "Controls", 40),
        ("acceptance", "Acceptance criteria", 35),
        ("request_notes", "Request notes", 40),
    ],
    "Assay Results": [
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
    ],
}
RESPONSE_FIELDS = {
    sheet: {f"{sheet}.{key}": caption for key, caption, _ in columns} for sheet, columns in EDITABLE_COLUMNS.items()
}


@cache
def _workbook_french() -> dict[str, str]:
    """The browser and offline documents use the same local glossary."""
    return json.loads((Path(__file__).parent / "locales" / "handoff.fr-CA.json").read_text(encoding="utf-8"))


def workbook_label(name: str) -> str:
    return _workbook_french()[name] if french() else name


def single_line(value: str) -> str:
    """Flatten line breaks while retaining French nonbreaking spaces around punctuation."""
    return re.sub(r"[^\S\u00a0\u202f]+", " ", value.strip())


class InvalidBriefError(ValueError):
    """A sender instruction cannot be used as supplied."""


# These fields are copied to multiple recipient documents. Check private local
# destinations and links carrying credentials in addition to the shared scrubber.
_PRIVATE_DESTINATION = re.compile(
    r"\bfile:[/\\]|(?<![\w./])(?:/users/|[a-z]:[/\\]|\\\\[^\\\s]+\\"
    r"|(?:~|%userprofile%|\$(?:home|\{home\}|env:userprofile))[/\\])"
    r"|\b[a-z][a-z0-9+.-]*://[^/?#\s]*@"
    r"|[?&#;](?:token|sig|signature|secret|x-(?:amz|goog)-(?:signature|credential|security-token))\s*=\s*[^&\s]"
    r"""|\b(?:api[-_]?key|password|client[_-]secret|access[_-]token|refresh[_-]token)["']?\s*[:=]\s*\S"""
    r"""|\bauthorization["']?\s*[:=]\s*["']?(?:bearer|basic|token|digest)(?:\s+|\+)\S""",
    re.IGNORECASE,
)


def _private_text(value: str) -> bool:
    # Inspect pasted links, including escaped links inside another URL. Never
    # rewrite valid addresses, punctuation or the text used for the request ID.
    while True:
        normalized = " ".join(unicodedata.normalize("NFKC", value).split())
        if scrub_for_upload(value) != value or _PRIVATE_DESTINATION.search(normalized):
            return True
        if normalized != value and scrub_for_upload(normalized) != normalized:
            return True
        decoded = unquote(normalized)
        if decoded == normalized:
            return False
        value = decoded


def shareable_title(value: str) -> str:
    """Redact an unsafe title consistently before any handoff document is rendered."""
    title = scrub_for_upload(value)
    return "[redacted]" if _private_text(title) else title


@dataclass(frozen=True)
class Brief:
    mode: str
    task: str
    request_id: str
    fields: tuple[str, ...] = ()
    return_to: str = ""
    channel: str = ""
    deadline: str = ""
    extras: str = ""

    @property
    def reply(self) -> bool:
        return self.mode == "workbook"

    def details(self) -> list[tuple[str, str]]:
        """Use the same language, instructions and literal sheet headers in every document."""
        rows = [(tr("Requested work", "Travail demandé") if self.reply else tr("Purpose", "Objet"), self.task)]
        if self.reply:
            rows.extend(
                [
                    (
                        tr("What to return", "À retourner"),
                        tr("Your completed copy of Lab-Submission.xlsx", "Votre copie remplie de Lab-Submission.xlsx"),
                    ),
                    (tr("Return to", "Destinataire du retour"), self.return_to),
                    (tr("How to return it", "Mode de retour"), self.channel),
                    (tr("Due date", "Date limite"), self.deadline or tr("No fixed deadline", "Aucune date limite")),
                ]
            )
            if self.extras:
                rows.append((tr("Also return", "À joindre"), self.extras))
            for sheet, columns in RESPONSE_FIELDS.items():
                names = [caption for key, caption in columns.items() if key in self.fields]
                if names:
                    headings = ", ".join(names)
                    if french():
                        headings += " (" + ", ".join(map(workbook_label, names)) + ")"
                    rows.append((tr("Required", "Champs requis") + " · " + sheet, headings))
        else:
            rows.append(
                (
                    tr("Response", "Réponse"),
                    tr(
                        "For information only. No reply requested.",
                        "Pour information seulement. Aucune réponse demandée.",
                    ),
                )
            )
        rows.append((tr("Request ID", "ID de la demande"), self.request_id))
        return rows


def parse_brief(data: object, revision: str, ids: list[str]) -> Brief | None:
    """Reject private paths and secrets instead of returning an unusable redacted destination."""
    if data is None:
        return None
    invalid = "Check the recipient instructions, required fields and return details."
    if not isinstance(data, dict) or data.get("mode") not in ("reference", "workbook"):
        raise InvalidBriefError(invalid)
    mode = data["mode"]
    allowed = {"mode", "task"}
    if mode == "workbook":
        allowed.update(("fields", "return_to", "channel", "deadline", "extras"))
    if data.keys() - allowed:
        raise InvalidBriefError(invalid)

    def field(name: str, limit: int, *, required: bool = False) -> str:
        value = data.get(name, "")
        if not isinstance(value, str) or len(value) > limit:
            raise InvalidBriefError(invalid)
        if any(not char.isprintable() and not char.isspace() for char in value):
            raise InvalidBriefError(invalid)
        value = single_line(value)
        if required and not value:
            raise InvalidBriefError(invalid)
        if _private_text(value):
            raise InvalidBriefError("Remove private paths and credentials from the recipient instructions.")
        return value

    task = field("task", 400, required=True)
    return_to = field("return_to", 100, required=mode == "workbook")
    channel = field("channel", 180, required=mode == "workbook")
    extras = field("extras", 200)
    deadline = field("deadline", 10)
    if deadline:
        try:
            if date.fromisoformat(deadline).isoformat() != deadline:
                raise ValueError
        except ValueError:
            raise InvalidBriefError("Choose a valid return date.") from None
    fields = data.get("fields", [])
    if not isinstance(fields, list) or not all(isinstance(item, str) for item in fields):
        raise InvalidBriefError(invalid)
    selected = tuple(key for group in RESPONSE_FIELDS.values() for key in group if key in fields)
    if len(selected) != len(fields) or (mode == "workbook" and not selected):
        raise InvalidBriefError(invalid)
    # The same archive may be used for different shortlists or requests.
    content = [revision, sorted(ids), mode, task, selected, return_to, channel, deadline, extras]
    identifier = hashlib.sha256(json.dumps(content).encode()).hexdigest()[:20]
    return Brief(mode, task, identifier, selected, return_to, channel, deadline, extras)
