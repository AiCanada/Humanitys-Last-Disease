"""Read-only access to the project's saved structure archive."""

from __future__ import annotations

import gzip
import hashlib
import json
from collections.abc import Iterator
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import zstandard

from rfproteina.disease.archive import generation_archive_root

STRUCTURE_LIMIT = 12 * 1024 * 1024
ARCHIVE_LIMIT = 160
RECORD_LIMIT = 16 * 1024
SUFFIXES = (".cif", ".mmcif", ".pdb", ".cif.gz", ".mmcif.gz", ".pdb.gz", ".cif.zst", ".mmcif.zst", ".pdb.zst")


def _identifier(root: Path, path: Path) -> str:
    return hashlib.sha256(path.relative_to(root).as_posix().encode()).hexdigest()[:24]


@dataclass(frozen=True)
class Structure:
    root: Path
    path: Path
    disease: str = ""
    target: str = ""
    run_id: str = ""

    @property
    def identifier(self) -> str:
        return _identifier(self.root, self.path)

    @property
    def format(self) -> str:
        return "pdb" if self.path.name.lower().removesuffix(".gz").removesuffix(".zst").endswith(".pdb") else "cif"

    def item(self) -> dict[str, str]:
        return {
            "id": self.identifier,
            "name": self.path.name,
            "disease": self.disease,
            "target": self.target,
            "runId": self.run_id,
            "format": self.format,
        }

    def coordinates(self) -> bytes:
        path = self.path.resolve(strict=True)
        if not path.is_relative_to(self.root) or not path.is_file():
            raise FileNotFoundError
        if path.stat().st_size > STRUCTURE_LIMIT:
            raise ValueError("The structure exceeds the viewer limit.")
        with path.open("rb") as source:
            if path.suffix == ".gz":
                with gzip.GzipFile(fileobj=source) as stream:
                    data = stream.read(STRUCTURE_LIMIT + 1)
            elif path.suffix == ".zst":
                with zstandard.ZstdDecompressor().stream_reader(source) as stream:
                    data = stream.read(STRUCTURE_LIMIT + 1)
            else:
                data = source.read(STRUCTURE_LIMIT + 1)
        if len(data) > STRUCTURE_LIMIT:
            raise ValueError("The structure exceeds the viewer limit.")
        return data


def _children(directory: Path) -> list[Path]:
    if directory.is_symlink() or not directory.is_dir():
        return []
    return sorted(directory.iterdir(), key=lambda path: path.name.casefold())


def _coordinate_files(run: Path) -> Iterator[Path]:
    for folder in (run / "inference_samples", run / "evaluation_samples", run):
        for path in _children(folder):
            if path.name.lower().endswith(SUFFIXES) and not path.is_symlink() and path.is_file():
                yield path


def _run_metadata(run: Path) -> tuple[str, str]:
    """Older or incomplete archives may have only a folder and coordinates."""
    path = run / "generation.json"
    try:
        if path.is_symlink() or not path.is_file():
            return "", ""
        with path.open("rb") as stream:
            raw = stream.read(RECORD_LIMIT + 1)
        if len(raw) > RECORD_LIMIT:
            return "", ""
        record = json.loads(raw)
    except (OSError, ValueError, RecursionError):
        return "", ""
    if not isinstance(record, dict):
        return "", ""
    binder = record.get("binder_kind")
    if binder not in ("protein", "ligand", "peptide", "nucleic"):
        binder = ""
    saved = record.get("saved_at")
    if not isinstance(saved, str) or len(saved) > 40:
        return binder, ""
    try:
        datetime.fromisoformat(saved)
    except ValueError:
        return binder, ""
    return binder, saved


def scan_library(repository: Path, *, run_folders: dict[str, Path] | None = None) -> tuple[dict, dict[str, Structure]]:
    """Return the public catalogue and a private lookup for coordinate reads."""
    diseases = []
    runs = []
    structures = {}
    count = 0
    truncated = False
    example = repository / "website/assets/structures/cam_resolved.cif.gz"
    if not example.is_symlink() and example.is_file():
        specimen = Structure(repository, example)
        structures[specimen.identifier] = specimen

    archive = generation_archive_root(repository / "disease_runs")
    folders = [] if archive.parent.is_symlink() else _children(archive)
    for disease in folders:
        if disease.is_symlink() or not disease.is_dir():
            continue
        targets = []
        for target in _children(disease):
            if target.is_symlink() or not target.is_dir():
                continue
            targets.append(target.name)
            for run in _children(target):
                if run.is_symlink() or not run.is_dir():
                    continue
                run_id = _identifier(archive, run)
                if run_folders is not None:
                    run_folders[run_id] = run
                binder, saved_at = _run_metadata(run)
                runs.append(
                    {
                        "id": run_id,
                        "name": run.name,
                        "disease": disease.name,
                        "target": target.name,
                        "binder": binder,
                        "savedAt": saved_at,
                    }
                )
                if truncated:
                    continue
                for path in _coordinate_files(run):
                    if count >= ARCHIVE_LIMIT:
                        truncated = True
                        break
                    item = Structure(archive, path, disease.name, target.name, run_id)
                    structures[item.identifier] = item
                    count += 1
        diseases.append({"name": disease.name, "targets": targets})
    return {
        "diseases": diseases,
        "runs": runs,
        "structures": [item.item() for item in structures.values()],
        "truncated": truncated,
    }, structures
