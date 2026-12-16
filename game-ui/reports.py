"""Discover and preview existing local reports. No report producers run here."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import re
import stat
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import islice
from pathlib import Path

from rfproteina.disease.ligand_inputs import read_regular
from rfproteina.disease.publish import scrubbed_json

TEXT_LIMIT = 2 * 1024 * 1024
PDF_LIMIT = 32 * 1024 * 1024
PREVIEW_LIMIT = 96 * 1024
_FILES = (
    ("generation", "generation.json"),
    ("generation", "inference_metrics/aggregated_metrics.csv"),
    ("generation", "inference_metrics/per_example_metrics.csv"),
    ("screening", "screen.json"),
    ("refolding", "inference_metrics/aggregated_metrics_reeval.csv"),
    ("refolding", "inference_metrics/per_example_metrics_reeval.csv"),
    ("refolding", "evaluation_metrics/aggregated_metrics.csv"),
    ("refolding", "evaluation_metrics/per_example_metrics.csv"),
    ("refolding", "confidence.json"),
    ("human", "human_protocol.json"),
    ("dynamics", "dynamics.json"),
    ("pdf", "generation-report.pdf"),
    ("pdf", "generation_report.pdf"),
)
_PDF_NAME = re.compile(r"generation-[0-9]{8}-[0-9]{6}-[0-9a-f]{8}\.pdf")
_SENSITIVE = re.compile(
    r"api[-_ ]?key|authorization|credential|password|secret|token|private[-_ ]?key|"
    r"^(?:user(?:name)?|host(?:name)?|machine|account|environment|env|source|command|argv)$",
    re.IGNORECASE,
)
_PATH = re.compile(r"(?:^|[\s=('\"])(?:[a-zA-Z]:[\\/]|\\\\|/[^/]|~/)")
_CREDENTIAL = re.compile(r"(?:authorization|bearer\s+|(?:api[-_ ]?key|token|password|secret)\s*[:=])", re.IGNORECASE)


@dataclass(frozen=True)
class _Report:
    path: Path
    category: str
    name: str
    size: int
    section: dict | None = None

    @property
    def identifier(self) -> str:
        return hashlib.sha256(f"{self.category}/{self.name}".encode()).hexdigest()[:24]


def _folder(path: Path) -> bool:
    try:
        info = path.lstat()
    except OSError:
        return False
    linked = getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
    return stat.S_ISDIR(info.st_mode) and not linked


def _files(run: Path) -> Iterator[tuple[str, str]]:
    # Only literal filenames under the run and its immediate directories.
    folders = {run: True}
    for category, name in _FILES:
        parent = (run / name).parent
        if parent not in folders:
            folders[parent] = parent.parent == run and _folder(parent)
        if folders[parent]:
            yield category, name
    folder = run / "generation-reports"
    try:
        if not _folder(folder):
            return
        with os.scandir(folder) as entries:
            names = [entry.name for entry in islice(entries, 512) if _PDF_NAME.fullmatch(entry.name)]
        for name in sorted(names, reverse=True)[:24]:
            yield "pdf", f"generation-reports/{name}"
    except OSError:
        return


def _json(raw: bytes) -> dict:
    record = json.loads(raw.decode("utf-8-sig"), parse_constant=str)
    if not isinstance(record, dict):
        raise ValueError("Expected a report object.")
    return record


def _sections(path: Path, size: int) -> Iterator[_Report]:
    """Surface only sections actually present in the saved screen."""
    try:
        screen = _json(read_regular(path, TEXT_LIMIT, "report", ValueError))
    except (OSError, ValueError, RecursionError):
        return
    for category, key in (("human", "human_protocol"), ("dynamics", "dynamics")):
        if isinstance(screen.get(key), dict) and screen[key]:
            yield _Report(path, category, f"screen.json · {key}", size, screen[key])
    refolds = {}
    if isinstance(screen.get("refold"), dict) and screen["refold"]:
        refolds["refold"] = screen["refold"]
    selection = screen.get("method_selection")
    if isinstance(selection, dict) and selection.get("binder_refold_summary"):
        refolds["method_selection"] = {"binder_refold_summary": selection["binder_refold_summary"]}
    if refolds:
        yield _Report(path, "refolding", "screen.json · refold", size, refolds)


def _documents(run: Path) -> Iterator[_Report]:
    try:
        if run.resolve(strict=True) != run.absolute() or not run.is_dir():
            return
    except (OSError, RuntimeError):
        return
    for category, name in _files(run):
        path = run / name
        try:
            info = path.lstat()
            if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
                continue
            if not 0 < info.st_size <= (PDF_LIMIT if category == "pdf" else TEXT_LIMIT):
                continue
            if getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
                continue
        except (OSError, RuntimeError):
            continue
        yield _Report(path, category, name, info.st_size)
        if name == "screen.json":
            yield from _sections(path, info.st_size)


def list_reports(run: Path) -> list[dict]:
    """Public document names and source sizes for a server-selected run."""
    return [
        {"id": doc.identifier, "category": doc.category, "name": doc.name, "size": doc.size} for doc in _documents(run)
    ]


def _table(raw: bytes) -> dict:
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig")), strict=True)
    columns = next(reader, [])
    if not columns or len(columns) > 1024:
        raise ValueError("Invalid table header.")
    private = {i for i, key in enumerate(columns) if _SENSITIVE.search(key)}
    rows = []
    for row in islice(reader, 50):
        if len(row) != len(columns):
            raise ValueError("Invalid table row.")
        rows.append(["[redacted]" if i in private else value for i, value in enumerate(row)])
    return {"columns": columns, "rows": rows, "moreRows": next(reader, None) is not None}


def _redact(value: object, depth: int = 0) -> object:
    if depth > 24:
        return "[omitted]"
    if isinstance(value, str) and _PATH.search(value):
        return "[path]"
    if isinstance(value, str) and _CREDENTIAL.search(value):
        return "[redacted]"
    if isinstance(value, dict):
        return {
            "[path]" if _PATH.search(key) else key: "[redacted]" if _SENSITIVE.search(key) else _redact(item, depth + 1)
            for key, item in value.items()
        }
    if isinstance(value, list):
        return [_redact(item, depth + 1) for item in value]
    return value


def read_report(run: Path, identifier: str) -> tuple[bytes, str]:
    """Recheck availability on every request. The client supplies only an opaque ID."""
    doc = next((doc for doc in _documents(run) if doc.identifier == identifier), None)
    if doc is None:
        raise FileNotFoundError
    if doc.category == "pdf":
        data = read_regular(doc.path, PDF_LIMIT, "report", ValueError)
        if not data.startswith(b"%PDF-") or not data.rstrip().endswith(b"%%EOF"):
            raise ValueError("The archived PDF is incomplete.")
        return data, "application/pdf"
    try:
        record = doc.section
        if record is None:
            raw = read_regular(doc.path, TEXT_LIMIT, "report", ValueError)
            record = _table(raw) if doc.path.suffix == ".csv" else _json(raw)
        text = scrubbed_json(_redact(record))
    except (csv.Error, UnicodeError, ValueError, RecursionError) as error:
        raise ValueError("The saved report could not be previewed.") from error
    if len(text) > PREVIEW_LIMIT:
        text = text[:PREVIEW_LIMIT] + "\n… Preview truncated."
    return text.encode(), "text/plain; charset=utf-8"
