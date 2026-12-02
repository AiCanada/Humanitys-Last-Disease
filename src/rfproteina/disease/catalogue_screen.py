"""Run-local manifests for optional post-generation calculations and evidence readers."""

from __future__ import annotations

import csv
import hashlib
import json
import stat
import subprocess
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path, PureWindowsPath

from rfproteina.disease import corpus_provenance
from rfproteina.disease.ligand_inputs import read_regular


class InputError(ValueError):
    """A specific, user-readable reason the input cannot yield this result."""


def local_file(directory: Path, name: object, limit: int = 16 * 1024 * 1024) -> Path:
    """Accept a bounded, regular run-local file with no linked path components."""
    if not isinstance(name, str) or not name or "\x00" in name:
        raise InputError("Supply a run-relative input filename.")
    path = Path(name)
    windows = PureWindowsPath(name)
    if path.is_absolute() or windows.anchor or ".." in windows.parts or ":" in name:
        raise InputError("Input files must be inside the selected run.")
    root = directory.resolve(strict=True)
    current = root
    try:
        for part in path.parts:
            current /= part
            info = current.lstat()
            if stat.S_ISLNK(info.st_mode) or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
                raise InputError("Supply original run-local files without symbolic links.")
        info = current.stat()
        if not stat.S_ISREG(info.st_mode) or not 0 < info.st_size <= limit:
            raise InputError("An input is empty, oversized, or not a regular file.")
    except OSError as exc:
        raise InputError("A required input file is missing or unreadable.") from exc
    return current


def _unique_keys(pairs: list[tuple[str, object]]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise InputError("Use each manifest setting only once.")
    return result


@dataclass(frozen=True)
class CatalogueScreen:
    key: str
    label: str
    kinds: tuple[str, ...]
    purpose: str
    operation: str
    files: tuple[str, ...]
    installed: Callable[[], bool]
    measure: Callable[[Path, dict], dict]
    requirement: str
    validate: Callable[[Path, dict], None] | None = None
    fixed_files: tuple[str, ...] = ()

    @property
    def manifest_name(self) -> str:
        return f"{self.key}.json"

    @property
    def picker_inputs(self) -> tuple[str, ...]:
        return (self.manifest_name,)

    @property
    def missing_input(self) -> str:
        fields = " and ".join(self.files)
        return f"Supply {self.manifest_name}. Set candidate_id and specify {fields} using a run-relative filename."

    def inputs(self, directory: Path, candidate: str | None) -> tuple[dict, str]:
        path = local_file(directory, self.manifest_name, limit=64 * 1024)
        raw = read_regular(path, 64 * 1024, "manifest", InputError)
        try:
            settings = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=_unique_keys)
        except (UnicodeError, json.JSONDecodeError, RecursionError) as exc:
            raise InputError("The screen manifest must be a UTF-8 JSON object.") from exc
        identity = settings.get("candidate_id") if isinstance(settings, dict) else None
        if not isinstance(identity, str) or not identity.strip() or len(identity) > 256:
            raise InputError("Identify the candidate in the manifest's candidate_id field.")
        if candidate is not None and candidate != identity:
            raise InputError("This manifest belongs to a different candidate.")
        for field in self.files:
            if field not in settings:
                raise InputError(f"The manifest requires a {field} filename.")
            local_file(directory, settings[field])
        if self.validate is not None:
            self.validate(directory, settings)
        return settings, hashlib.sha256(raw).hexdigest()

    def tracked_files(self, settings: dict) -> dict[str, str]:
        """Run-local files whose bytes are part of this measurement."""
        names = {field: settings[field] for field in self.files}
        names.update({name: name for name in self.fixed_files})
        return names

    def measurement_inputs(self, directory: Path, candidate: str | None) -> tuple[dict, str]:
        """Resolve inputs for execution. Picker previews call the read-only inputs method."""
        return self.inputs(directory, candidate)

    def run(self, directory: Path, candidate: str | None) -> dict:
        receipt = {
            "method": self.key,
            "operation": self.operation,
            "corpus_provenance": corpus_provenance.declare(self.key),
        }
        try:
            settings, digest = self.measurement_inputs(directory, candidate)
            receipt.update(candidate_id=settings["candidate_id"], manifest_sha256=digest)
            filenames = self.tracked_files(settings)

            def input_hashes() -> dict[str, str]:
                hashes = {}
                for field, name in filenames.items():
                    data = read_regular(local_file(directory, name), 16 * 1024 * 1024, field, InputError)
                    hashes[field] = hashlib.sha256(data).hexdigest()
                return hashes

            snapshots = input_hashes()
            result = self.measure(directory, settings)
            if input_hashes() != snapshots:
                raise InputError("An input changed during measurement. Run this screen again.")
        except InputError as exc:
            return {**receipt, "status": "untested", "blocker": str(exc)}
        except (ImportError, OSError, ValueError, RuntimeError, csv.Error, subprocess.SubprocessError, OverflowError):
            return {
                **receipt, "status": "untested", "blocker": "The local provider could not process the supplied inputs."
            }
        return {**result, **receipt, "input_sha256": snapshots}
