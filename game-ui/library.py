"""Read-only access to the project's saved structure archive."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import secrets
import stat
from collections import deque
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import Future, ThreadPoolExecutor
from copy import deepcopy
from dataclasses import dataclass
from datetime import datetime
from functools import cached_property
from heapq import nsmallest
from itertools import islice
from pathlib import Path
from threading import Lock
from time import perf_counter
from typing import TypeVar

import zstandard

from rfproteina.disease.archive import generation_archive_root
from rfproteina.disease.edited_structures import STRUCTURE_LIMIT
from rfproteina.disease.ligand_inputs import read_regular
from rfproteina.utils.metrics_files import file_version

ARCHIVE_LIMIT = 160
RECORD_LIMIT = 16 * 1024
_Input = TypeVar("_Input")
_Result = TypeVar("_Result")
SUFFIXES = (".cif", ".mmcif", ".pdb", ".cif.gz", ".mmcif.gz", ".pdb.gz", ".cif.zst", ".mmcif.zst", ".pdb.zst")


def ordered_reads(
    read: Callable[[_Input], _Result], items: Iterable[_Input], *, large_files: bool = False
) -> Iterator[_Result]:
    """Overlap slow independent reads. Keep fast local scans serial and bound work ahead of the caller."""
    source = iter(items)
    # Enumerating the first entry can itself sort thousands of directory
    # names. Only measure the reads that workers can actually overlap.
    if not large_files:
        initial = list(islice(source, 8))
        if len(initial) < 8:
            yield from map(read, initial)
            return
        start = perf_counter()
        sample = list(map(read, initial))
        elapsed = perf_counter() - start
        yield from sample
        if elapsed < 0.002:
            yield from map(read, source)
            return
    with ThreadPoolExecutor(max_workers=4, thread_name_prefix="archive") as pool:
        pending = deque(pool.submit(read, item) for item in islice(source, 8))
        for item in source:
            yield pending.popleft().result()
            pending.append(pool.submit(read, item))
        for result in pending:
            yield result.result()


def _identifier(root: Path, path: Path) -> str:
    return _relative_identifier(path.relative_to(root).as_posix())


def _relative_identifier(relative_path: str) -> str:
    return hashlib.sha256(relative_path.encode()).hexdigest()[:24]


@dataclass(frozen=True)
class Structure:
    root: Path
    path: Path
    disease: str = ""
    target: str = ""
    run_id: str = ""
    edited: bool = False

    @cached_property
    def identifier(self) -> str:
        return _identifier(self.root, self.path)

    @property
    def format(self) -> str:
        return "pdb" if self.path.name.lower().removesuffix(".gz").removesuffix(".zst").endswith(".pdb") else "cif"

    def item(self) -> dict[str, str]:
        return {
            "id": self.identifier,
            "name": self.path.name,
            **({"category": "edited"} if self.edited else {}),
            "disease": self.disease,
            "target": self.target,
            "runId": self.run_id,
            "format": self.format,
        }

    def coordinates(self) -> bytes:
        path = self.path.resolve(strict=True)
        if not path.is_relative_to(self.root):
            raise FileNotFoundError
        info = path.stat()
        if not stat.S_ISREG(info.st_mode):
            raise FileNotFoundError
        if info.st_size > STRUCTURE_LIMIT:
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


@dataclass(frozen=True, slots=True)
class SavedRun:
    folder: Path
    item: dict[str, str]
    version: tuple[int, ...] | None


@dataclass(frozen=True, slots=True)
class LibrarySnapshot:
    catalog: dict
    structures: dict[str, Structure]
    runs: dict[str, SavedRun]


def _directory(directory: Path) -> bool:
    # A single non-following lookup also rejects Windows directory junctions.
    try:
        info = directory.lstat()
    except (FileNotFoundError, NotADirectoryError):
        return False
    return stat.S_ISDIR(info.st_mode) and getattr(info, "st_reparse_tag", 0) != getattr(
        stat, "IO_REPARSE_TAG_MOUNT_POINT", -1
    )


def _subfolders(directory: Path) -> Iterator[Path]:
    if not _directory(directory):
        return
    try:
        with os.scandir(directory) as entries:
            names = sorted(
                (entry.name for entry in entries if entry.is_dir(follow_symlinks=False) and not entry.is_junction()),
                key=str.casefold,
            )
    except (FileNotFoundError, NotADirectoryError):
        return
    for name in names:
        yield directory / name


def _coordinate_files(run: Path) -> Iterator[Path]:
    # Inspect the root once. Most sparse archives have neither sample directory.
    if not _directory(run):
        return
    try:
        with os.scandir(run) as entries:
            children = set()

            def coordinates() -> Iterator[str]:
                for entry in entries:
                    if entry.name.casefold() in ("inference_samples", "evaluation_samples"):
                        children.add(entry.name.casefold())
                    if entry.name.lower().endswith(SUFFIXES) and entry.is_file(follow_symlinks=False):
                        yield entry.name

            root_files = nsmallest(ARCHIVE_LIMIT + 1, coordinates(), key=str.casefold)
    except (FileNotFoundError, NotADirectoryError):
        return
    for name in ("inference_samples", "evaluation_samples"):
        if name not in children:
            continue
        folder = run / name
        if not _directory(folder):
            continue
        try:
            with os.scandir(folder) as entries:
                def designs(entries: Iterator[os.DirEntry[str]], folder: Path) -> Iterator[Path]:
                    for entry in entries:
                        if entry.name.lower().endswith(SUFFIXES) and entry.is_file(follow_symlinks=False):
                            yield Path(entry.name)
                        elif entry.is_dir(follow_symlinks=False) and not entry.is_junction():
                            # Current generators keep each example's files in its own
                            # immediate child directory. Legacy flat samples still work.
                            design = folder / entry.name
                            if not _directory(design):
                                continue
                            try:
                                with os.scandir(design) as files:
                                    for file in files:
                                        if file.name.lower().endswith(SUFFIXES) and file.is_file(follow_symlinks=False):
                                            yield Path(entry.name) / file.name
                            except (FileNotFoundError, NotADirectoryError):
                                continue

                selected = nsmallest(
                    ARCHIVE_LIMIT + 1, designs(entries, folder), key=lambda path: path.as_posix().casefold()
                )
        except (FileNotFoundError, NotADirectoryError):
            continue
        for name in selected:
            yield folder / name
    for name in root_files:
        yield run / name


def _parse_metadata(raw: bytes) -> tuple[str, str]:
    try:
        record = json.loads(raw)
    except (ValueError, RecursionError):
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


def _metadata_version(info: os.stat_result) -> tuple[int, ...]:
    return (*file_version(info), info.st_mode)


if os.name == "nt":
    import ctypes
    from ctypes import wintypes

    class _FileBasicInfo(ctypes.Structure):
        _fields_ = (
            ("creation_time", ctypes.c_longlong),
            ("last_access_time", ctypes.c_longlong),
            ("last_write_time", ctypes.c_longlong),
            ("change_time", ctypes.c_longlong),
            ("file_attributes", wintypes.DWORD),
        )

    _kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    _READ_ATTRIBUTES = 0x80
    _SHARE_ALL = 7  # read, write and delete
    _OPEN_EXISTING = 3
    _OPEN_REPARSE_POINT = 0x00200000
    _INVALID_HANDLE = ctypes.c_void_p(-1).value
    _FILE_BASIC_INFO = 0
    _open_attributes = _kernel32.CreateFileW
    _open_attributes.argtypes = (
        wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, wintypes.LPVOID,
        wintypes.DWORD, wintypes.DWORD, wintypes.HANDLE,
    )
    _open_attributes.restype = wintypes.HANDLE
    _file_information = _kernel32.GetFileInformationByHandleEx
    _file_information.argtypes = (wintypes.HANDLE, ctypes.c_int, wintypes.LPVOID, wintypes.DWORD)
    _file_information.restype = wintypes.BOOL
    _close_attributes = _kernel32.CloseHandle
    _close_attributes.argtypes = (wintypes.HANDLE,)
    _close_attributes.restype = wintypes.BOOL

    def _change_stamp(path: Path) -> int | None:
        # Python 3.12 reports the Windows creation time as st_ctime. The
        # filesystem's ChangeTime also detects writes that restore mtime.
        # Open only attributes, with all sharing modes and no reparse traversal.
        handle = _open_attributes(
            os.fspath(path), _READ_ATTRIBUTES, _SHARE_ALL, None, _OPEN_EXISTING, _OPEN_REPARSE_POINT, None
        )
        if handle in (None, _INVALID_HANDLE):
            return None
        try:
            info = _FileBasicInfo()
            if _file_information(handle, _FILE_BASIC_INFO, ctypes.byref(info), ctypes.sizeof(info)):
                return info.change_time or None
            return None
        finally:
            _close_attributes(handle)

else:

    def _change_stamp(path: Path) -> int:
        # POSIX st_ctime_ns is already part of the version.
        return 0


def _saved_run(run: Path, run_id: str, disease: str, target: str, previous: SavedRun | None) -> SavedRun:
    """Reuse verified metadata while its file identity and version remain unchanged."""
    path = run / "generation.json"
    version = None
    binder = saved_at = ""
    try:
        info = path.lstat()
        if stat.S_ISREG(info.st_mode) and info.st_size <= RECORD_LIMIT:
            base = _metadata_version(info)
            stamp = _change_stamp(path)
            current = (*base, stamp) if stamp is not None else None
            if current is not None and previous is not None and previous.folder == run and previous.version == current:
                return previous
            raw = read_regular(path, RECORD_LIMIT, "report", ValueError, expected_stat=info)
            binder, saved_at = _parse_metadata(raw)
            # The bounded reader verifies the open file's identity and
            # stability. Keep the pre-read version so an edit concurrent
            # with the read will be checked again at the next refresh.
            version = current
    except (OSError, ValueError):
        # A missing or temporarily unreadable file can become readable at any
        # refresh. Do not cache a failed read against its previous version.
        pass
    item = {
        "id": run_id,
        "name": run.name,
        "disease": disease,
        "target": target,
        "binder": binder,
        "savedAt": saved_at,
    }
    if previous is not None and previous.folder == run and previous.item == item:
        if previous.version == version:
            return previous
        item = previous.item
    return SavedRun(run, item, version)


def _scan_library(repository: Path, archive: Path, previous: LibrarySnapshot | None) -> LibrarySnapshot:
    diseases = []
    runs = []
    run_index = {}
    structures = {}
    count = 0
    truncated = False
    example = repository / "website/assets/structures/cam_resolved.cif.gz"
    try:
        example_regular = stat.S_ISREG(example.lstat().st_mode)
    except (FileNotFoundError, NotADirectoryError):
        example_regular = False
    if example_regular:
        specimen = Structure(repository, example)
        structures[specimen.identifier] = specimen

    # User copies do not consume generated-run slots or become example files.
    edited = repository / "disease_runs" / "edited_structures"
    if _directory(edited.parent) and _directory(edited):
        with os.scandir(edited) as entries:
            copies = sorted(
                (entry.name for entry in entries
                 if entry.name.lower().endswith((".cif", ".pdb")) and entry.is_file(follow_symlinks=False)),
                key=str.casefold,
            )
        for name in copies:
            item = Structure(repository, edited / name, edited=True)
            structures[item.identifier] = item

    folders = _subfolders(archive) if _directory(archive.parent) else ()
    last_runs = previous.runs if previous is not None else {}

    def folders_to_scan() -> Iterator[tuple[Path, str, str]]:
        for disease in folders:
            targets = []
            for target in _subfolders(disease):
                targets.append(target.name)
                for run in _subfolders(target):
                    yield run, disease.name, target.name
            diseases.append({"name": disease.name, "targets": targets})

    def read_folder(entry: tuple[Path, str, str]) -> tuple[SavedRun, tuple[Path, ...]] | None:
        run, disease, target = entry
        # Recheck after enumeration, including for queued reads.
        if not _directory(run):
            return None
        run_id = _relative_identifier(f"{disease}/{target}/{run.name}")
        saved = _saved_run(run, run_id, disease, target, last_runs.get(run_id))
        paths = () if truncated else tuple(islice(_coordinate_files(run), ARCHIVE_LIMIT + 1))
        return saved, paths

    for result in ordered_reads(read_folder, folders_to_scan()):
        if result is None:
            continue
        saved, paths = result
        run_id = saved.item["id"]
        run_index[run_id] = saved
        runs.append(saved.item)
        for path in paths:
            if count >= ARCHIVE_LIMIT:
                truncated = True
                break
            item = Structure(archive, path, saved.item["disease"], saved.item["target"], run_id)
            structures[item.identifier] = item
            count += 1
    catalog = {
        "diseases": diseases,
        "runs": runs,
        "structures": [item.item() for item in structures.values()],
        "truncated": truncated,
    }
    if previous is not None and all(value == previous.catalog[key] for key, value in catalog.items()):
        # Reports and coordinates can change independently of these labels.
        # Only reuse the catalogue and opaque lookups here, not file contents.
        catalog = previous.catalog
        structures = previous.structures
        if run_index == previous.runs:
            return previous
    else:
        catalog["revision"] = secrets.token_hex(16)
    return LibrarySnapshot(catalog, structures, run_index)


class LibraryIndex:
    """Keep the current catalogue and coalesce refreshes of the same archive."""

    def __init__(self) -> None:
        self._lock = Lock()
        self._pending: dict[tuple[Path, Path], Future[LibrarySnapshot]] = {}
        self._key: tuple[Path, Path] | None = None
        self._snapshot: LibrarySnapshot | None = None

    def refresh(self, repository: Path) -> LibrarySnapshot:
        archive = generation_archive_root(repository / "disease_runs")
        key = (repository, archive)
        with self._lock:
            pending = self._pending.get(key)
            if pending is None:
                pending = self._pending[key] = Future()
                previous = self._snapshot if self._key == key else None
                scan = True
            else:
                scan = False
        if not scan:
            return pending.result()

        try:
            snapshot = _scan_library(repository, archive, previous)
        except BaseException as error:
            with self._lock:
                del self._pending[key]
                pending.set_exception(error)
            raise
        with self._lock:
            self._snapshot = snapshot
            self._key = key
            del self._pending[key]
            pending.set_result(snapshot)
        return snapshot

    def run_folder(self, run_id: str) -> Path | None:
        with self._lock:
            run = self._snapshot.runs.get(run_id) if self._snapshot is not None else None
        return run.folder if run is not None else None

    def structure(self, identifier: str) -> Structure | None:
        with self._lock:
            return self._snapshot.structures.get(identifier) if self._snapshot is not None else None


_LIBRARY = LibraryIndex()


def scan_library(repository: Path, *, run_folders: dict[str, Path] | None = None) -> tuple[dict, dict[str, Structure]]:
    """Return the public catalogue and a private lookup for coordinate reads."""
    snapshot = _LIBRARY.refresh(repository)
    if run_folders is not None:
        run_folders.clear()
        run_folders.update((key, run.folder) for key, run in snapshot.runs.items())
    # Callers of this helper own their returned dictionaries. The server
    # holds its own index and can use the snapshot without copying.
    return deepcopy(snapshot.catalog), dict(snapshot.structures)
