"""Immutable browser screening receipts, scoped to one run and candidate selection."""

from __future__ import annotations

import heapq
import json
import os
import re
import stat
from collections.abc import Iterator, Sequence
from contextlib import ExitStack, contextmanager
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

from rfproteina.disease.catalogue_methods import BY_KEY
from rfproteina.disease.ligand_inputs import read_regular
from rfproteina.disease.publish import scrubbed_json, write_text_atomically

_DIRECTORY = "screen_picker_history"
_MAX_BYTES = 16 * 1024 * 1024
_RECENT_PER_METHOD = 4
_NAME = re.compile(r"(run|[0-9a-f]{24})-(\d{8}T\d{12}Z)-[0-9a-f]{32}-([a-z0-9_+]+)\.json")
_STATUSES = {"reported", "partial", "untested", "inapplicable"}


def _scope_name(scope: str | None) -> str:
    if scope is None:
        return "run"
    if not isinstance(scope, str) or not re.fullmatch(r"[0-9a-f]{24}", scope):
        raise ValueError("Choose a candidate from the current screening plan.")
    return scope


@contextmanager
def _history_folder(directory: Path, *, create: bool) -> Iterator[Path]:
    """On Linux pin directory handles through the write, including across a rename."""
    with ExitStack() as resources:
        def checked(path: Path) -> Path:
            info = path.lstat()
            reparse_point = getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
            if not stat.S_ISDIR(info.st_mode) or reparse_point:
                raise ValueError("Screening history requires a regular run-local directory.")
            if os.name == "posix" and Path("/proc/self/fd").is_dir():
                fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
                resources.callback(os.close, fd)
                if not os.path.samestat(info, os.fstat(fd)):
                    raise ValueError("The screening history directory changed.")
                return Path("/proc/self/fd") / str(fd)
            return path

        folder = checked(directory) / _DIRECTORY
        if create:
            folder.mkdir(mode=0o700, exist_ok=True)
        yield checked(folder)


def _outcome(row: dict) -> dict:
    key, status = row.get("id"), row.get("status")
    if not isinstance(key, str) or key not in BY_KEY or not isinstance(status, str) or status not in _STATUSES:
        raise ValueError("Invalid catalogue screening result.")
    saved = {"id": key, "status": status}
    if isinstance(row.get("measurement"), dict):
        measurement = row["measurement"]
        if measurement.get("method", key) != key or measurement.get("status", status) != status:
            raise ValueError("The saved measurement disagrees with its screening method or status.")
        saved["measurement"] = measurement
    elif not isinstance(row.get("reason"), str) or not row["reason"].strip():
        raise ValueError("A screening result requires a measurement or a reason.")
    if isinstance(row.get("reason"), str):
        saved["reason"] = row["reason"]
    evidence = row.get("performance")
    if isinstance(evidence, dict):
        saved["performance"] = {name: evidence[name] for name in (
            "status", "basis", "summary", "interpretation", "significance", "source",
        ) if isinstance(evidence.get(name), str)}
    return saved


def save(directory: Path, scope: str | None, results: Sequence[dict]) -> str | None:
    """Return the UTC timestamp of the saved receipt, or None for an empty catalogue selection."""
    prefix = _scope_name(scope)
    saved = [_outcome(row) for row in results if isinstance(row.get("id"), str) and row["id"] in BY_KEY]
    if not saved:
        return None
    keys = sorted(row["id"] for row in saved)
    if len(set(keys)) != len(keys):
        raise ValueError("A method may occur only once in a screening receipt.")
    now = datetime.now(timezone.utc)
    recorded = now.isoformat(timespec="microseconds").replace("+00:00", "Z")
    data = scrubbed_json({"schema_version": 1, "recorded_at": recorded, "scope": scope, "results": saved}, indent=0)
    if len(data.encode("utf-8")) > _MAX_BYTES:
        raise ValueError("The screening receipt exceeds the 16 MiB history limit.")
    name = f"{prefix}-{now:%Y%m%dT%H%M%S%fZ}-{uuid4().hex}-{'+'.join(keys)}.json"
    with _history_folder(directory, create=True) as folder:
        write_text_atomically(folder / name, data)
    return recorded


def _recent_names(folder: Path, prefix: str) -> dict[str, set[str]]:
    """Retain bounded fallback candidates per method without opening unrelated receipts."""
    recent: dict[str, list[str]] = {key: [] for key in BY_KEY}
    with os.scandir(folder) as entries:
        for entry in entries:
            match = _NAME.fullmatch(entry.name)
            if not match or match[1] != prefix or not entry.is_file(follow_symlinks=False):
                continue
            keys = match[3].split("+")
            if keys != sorted(set(keys)) or not all(key in recent for key in keys):
                continue
            for key in keys:
                names = recent[key]
                if len(names) < _RECENT_PER_METHOD:
                    heapq.heappush(names, entry.name)
                else:
                    heapq.heappushpop(names, entry.name)
    wanted: dict[str, set[str]] = {}
    for key, names in recent.items():
        for name in names:
            wanted.setdefault(name, set()).add(key)
    return wanted


def latest(directory: Path, scope: str | None) -> list[dict]:
    """Restore the newest readable outcome for each method in this exact selection."""
    prefix = _scope_name(scope)
    found = {}
    try:
        with _history_folder(directory, create=False) as folder:
            candidates = _recent_names(folder, prefix)
            for name in sorted(candidates, reverse=True):
                needed = candidates[name] - found.keys()
                if not needed:
                    continue
                try:
                    saved = json.loads(read_regular(folder / name, _MAX_BYTES, "screening_receipt", ValueError))
                    if (not isinstance(saved, dict) or type(saved.get("schema_version")) is not int
                            or saved["schema_version"] != 1
                            or "scope" not in saved or saved["scope"] != scope):
                        continue
                    recorded = saved.get("recorded_at")
                    if not isinstance(recorded, str) or not recorded.endswith("Z"):
                        continue
                    stamp = datetime.fromisoformat(recorded[:-1] + "+00:00").strftime("%Y%m%dT%H%M%S%fZ")
                    if name.split("-", 2)[1] != stamp:
                        continue
                    rows = saved.get("results")
                    if not isinstance(rows, list) or len(rows) > len(BY_KEY):
                        continue
                    outcomes = [_outcome(row) for row in rows if isinstance(row, dict)]
                    expected_keys = name.rsplit("-", 1)[1][:-5].split("+")
                    if sorted(row["id"] for row in outcomes) != expected_keys or len(outcomes) != len(rows):
                        continue
                    for row in outcomes:
                        if row["id"] in needed:
                            found[row["id"]] = {**row, "recorded_at": recorded}
                except (OSError, ValueError, RecursionError):
                    continue
    except (OSError, ValueError):
        return []
    return [found[key] for key in BY_KEY if key in found]
