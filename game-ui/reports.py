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
TABLE_LIMIT = 8 * 1024 * 1024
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


def _identifier(category: str, name: str) -> str:
    return hashlib.sha256(f"{category}/{name}".encode()).hexdigest()[:24]


_SECTIONS = (("human", "human_protocol"), ("dynamics", "dynamics"), ("refolding", "refold"))
_SECTION_IDS = tuple(_identifier(category, f"screen.json · {key}") for category, key in _SECTIONS)


@dataclass(frozen=True)
class _Report:
    path: Path
    category: str
    name: str
    size: int
    section: dict | None = None


def _local_stat(path: Path, kind: int) -> os.stat_result | None:
    try:
        info = path.lstat()
    except (OSError, RuntimeError):
        return None
    linked = getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
    return info if stat.S_IFMT(info.st_mode) == kind and not linked else None


def _files(run: Path) -> Iterator[tuple[str, str]]:
    # Only literal filenames under the run and its immediate directories.
    folders = {"": True}
    for category, name in _FILES:
        parent = name.rpartition("/")[0]
        if parent not in folders:
            folder = run / parent
            folders[parent] = folder.parent == run and _local_stat(folder, stat.S_IFDIR) is not None
        if folders[parent]:
            yield category, name
    folder = run / "generation-reports"
    try:
        if _local_stat(folder, stat.S_IFDIR) is None:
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
    refold = screen.get("refold")
    screen["refold"] = {"refold": refold} if isinstance(refold, dict) and refold else {}
    selection = screen.get("method_selection")
    if isinstance(selection, dict) and selection.get("binder_refold_summary"):
        screen["refold"]["method_selection"] = {"binder_refold_summary": selection["binder_refold_summary"]}
    for category, key in _SECTIONS:
        if isinstance(screen.get(key), dict) and screen[key]:
            yield _Report(path, category, f"screen.json · {key}", size, screen[key])


def _documents(run: Path, identifier: str | None = None) -> Iterator[_Report]:
    try:
        if run.resolve(strict=True) != run.absolute() or not run.is_dir():
            return
    except (OSError, RuntimeError):
        return
    for category, name in _files(run):
        section = name == "screen.json" and identifier in _SECTION_IDS
        if identifier is not None and not section and identifier != _identifier(category, name):
            continue
        path = run / name
        info = _local_stat(path, stat.S_IFREG)
        if info is None or info.st_nlink != 1:
            continue
        if not 0 < info.st_size <= (PDF_LIMIT if category == "pdf" else TEXT_LIMIT):
            continue
        yield _Report(path, category, name, info.st_size)
        if name == "screen.json":
            yield from _sections(path, info.st_size)


def list_reports(run: Path) -> list[dict]:
    """Public document names and source sizes for a server-selected run."""
    return [
        {"id": _identifier(doc.category, doc.name), "category": doc.category, "name": doc.name, "size": doc.size}
        for doc in _documents(run)
    ]


def _table_rows(raw: bytes) -> tuple[list[str], Iterator[list[str]]]:
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    columns = next(reader, [])
    if not columns or len(columns) > 1024:
        raise ValueError("Invalid table header.")
    private = {i for i, key in enumerate(columns) if _SENSITIVE.search(key)}

    def rows() -> Iterator[list[str]]:
        for row in reader:
            if len(row) != len(columns):
                raise ValueError("Invalid table row.")
            yield ["[redacted]" if i in private else value for i, value in enumerate(row)]

    return columns, rows()


def _table(raw: bytes) -> dict:
    columns, reader = _table_rows(raw)
    return {"columns": columns, "rows": list(islice(reader, 50)), "moreRows": next(reader, None) is not None}


def _complete_table(raw: bytes) -> bytes:
    """Apply the preview's redactions before passing CSV to the local paging worker."""
    columns, rows = _table_rows(raw)
    output = io.BytesIO()
    # Bound the expanded output and the in-memory rows even for a dense
    # file of empty cells. Only return a complete, successfully parsed table.
    batch = [columns]
    size = max(1, 8192 // len(columns))
    while batch:
        block = io.StringIO(newline="")
        clean = json.loads(scrubbed_json(_redact(batch), indent=0))
        csv.writer(block).writerows(clean)
        output.write(block.getvalue().encode("utf-8"))
        if output.tell() > TABLE_LIMIT:
            raise ValueError("Expanded table too large.")
        batch = list(islice(rows, size))
    return output.getvalue()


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


def read_report(run: Path, identifier: str, *, full_table: bool = False) -> tuple[bytes, str]:
    """Recheck availability on every request. The client supplies only an opaque ID."""
    doc = next((d for d in _documents(run, identifier) if _identifier(d.category, d.name) == identifier), None)
    if doc is None or (full_table and doc.path.suffix != ".csv"):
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
            if full_table:
                return _complete_table(raw), "text/plain; charset=utf-8"
            record = _table(raw) if doc.path.suffix == ".csv" else _json(raw)
        text = scrubbed_json(_redact(record))
    except (csv.Error, UnicodeError, ValueError, RecursionError) as error:
        raise ValueError("The saved report could not be previewed.") from error
    if len(text) > PREVIEW_LIMIT:
        text = text[:PREVIEW_LIMIT] + "\n… Preview truncated."
    return text.encode(), "text/plain; charset=utf-8"
