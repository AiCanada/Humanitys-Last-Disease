"""Paths and bounded output browsing shared by the standalone and Game UIs."""

from __future__ import annotations

import os
import re
import stat
import sys
from itertools import islice
from pathlib import Path

#: How many output files and folders one page lists.
LIST_LIMIT = 40
#: Names read from one directory before the page stops and sorts.
SCAN_CAP = 2000
#: Directories a name search will open before it stops.
WALK_CAP = 800
_SKIP_WALK = frozenset({".git", ".venv", "__pycache__", "node_modules", ".grok"})
_WIN_DRIVE = re.compile(r"^([A-Za-z]):[/\\](.*)$")
_WSL_MOUNT = re.compile(r"/mnt/([A-Za-z])(?:/(.*))?$")


def same_path(left: Path | str, right: Path | str) -> bool:
    return Path(process_path(str(left))).resolve() == Path(process_path(str(right))).resolve()


def display_directory(text: str, *, already_resolved: bool = False) -> str:
    """Complete path for the Structures Directory fields, using forward slashes.

    A Windows drive path is shown as ``A:/...``. A WSL mount ``/mnt/a/...`` is
    shown the same way. A network share is shown exactly as it was typed. Any
    other path is the absolute path.
    """
    raw = text.strip()
    if not raw:
        return raw
    if raw.startswith(("\\\\", "//")):
        # A UNC share has no local parent to resolve against. Resolving it would
        # relocate it under the working directory, and because this value is
        # what the page posts back, the relocation would then be adopted as the
        # user's choice. Shown unchanged, it round-trips.
        return raw
    windows = _WIN_DRIVE.match(raw)
    if windows:
        return _drive_text(windows.group(1), windows.group(2).replace("\\", "/"))
    resolved = Path(raw)
    if not already_resolved or not resolved.is_absolute() or raw != text:
        resolved = safe_resolve(resolved)
    posix = resolved.as_posix()
    mount = _WSL_MOUNT.fullmatch(posix)
    if mount:
        return _drive_text(mount.group(1), mount.group(2) or "")
    if resolved.drive:
        return _drive_text(resolved.drive[:1], posix.split(":", 1)[-1].lstrip("/"))
    return posix


def _drive_text(letter: str, rest: str) -> str:
    """``A:/`` plus the remainder, with no doubled slash after the drive."""
    return f"{letter.upper()}:/{rest.lstrip('/')}"


def process_path(text: str) -> str:
    """The path this process can open.

    A posted ``A:/...`` value is the Windows form of a WSL mount. Relative paths
    and paths that already work here are kept as posted.
    """
    raw = text.strip()
    windows = _WIN_DRIVE.match(raw)
    if not windows or sys.platform.startswith("win"):
        return raw
    letter = windows.group(1).lower()
    if not Path(f"/mnt/{letter}").is_dir():
        return raw
    rest = windows.group(2).replace("\\", "/").lstrip("/")
    return f"/mnt/{letter}/{rest}" if rest else f"/mnt/{letter}"


def list_output_entries(
    directory: str,
    query: str = "",
    *,
    limit: int = LIST_LIMIT,
    scan_cap: int = SCAN_CAP,
    walk_cap: int = WALK_CAP,
) -> tuple[tuple[str, str], ...]:
    """Files and folders under the output directory, for the mouse list.

    Each row is ``(kind, path)``. ``kind`` is ``parent``, ``dir``, or ``file``.
    ``parent`` is the folder above, so a click can move up. An empty query lists
    the directory itself. A query matches names inside it.
    """
    root = safe_resolve(Path(process_path(directory or "disease_runs")))
    rows: list[tuple[str, str]] = []
    parent = root.parent
    if parent != root:
        rows.append(("parent", str(parent)))
    if _path_type(root) != stat.S_IFDIR:
        return tuple(rows)
    needle = query.strip().casefold()
    matches = _search_output(root, needle, limit, walk_cap) if needle else _list_children(root, limit, scan_cap)
    rows.extend((kind, str(path)) for kind, path in matches)
    return tuple(rows)


def choose_output_path(picked: str) -> tuple[str, str] | None:
    """Return the native output directory and selected file, or None for a stale row.

    Selecting a folder clears the selected file. Selecting a file moves the
    output directory to its parent.
    """
    raw = picked.strip()
    if not raw:
        return None
    path = safe_resolve(Path(process_path(raw)))
    kind = _path_type(path)
    if kind == stat.S_IFDIR:
        return str(path), ""
    if kind == stat.S_IFREG:
        return str(path.parent), str(path)
    return None


def safe_resolve(path: Path) -> Path:
    """Preserve unresolvable input such as an unknown ~user when redrawing a field."""
    try:
        return path.expanduser().resolve()
    except (OSError, RuntimeError, ValueError):
        return path


def _path_type(path: Path) -> int | None:
    """A stale, inaccessible or overlong path should not stop browsing."""
    try:
        return stat.S_IFMT(path.stat().st_mode)
    except (OSError, ValueError):
        return None


def _resolved_child(path: Path, entry: os.DirEntry[str] | None = None) -> Path:
    """We already resolved the root and never descend through links during search."""
    try:
        # Windows also needs resolve() for junctions and other reparse points.
        if os.name != "nt" and path.is_absolute() and not (entry or path).is_symlink():
            return path
    except OSError:
        pass
    return safe_resolve(path)


def _list_children(root: Path, limit: int, scan_cap: int) -> list[tuple[str, Path]]:
    # Reuse the directory's type information. On a mounted drive a separate
    # stat for each of the first 2,000 entries can dominate the entire page.
    folders, files = [], []
    try:
        with os.scandir(root) as entries:
            for child in islice(entries, scan_cap):
                try:
                    folder = child.is_dir()
                except OSError:
                    # Pathlib treats some errors (e.g. a symlink loop) as
                    # non-directories. Preserve its answer for these cases.
                    kind = _entry_kind(Path(child))
                    if kind is None:
                        continue
                    folder = kind == "dir"
                (folders if folder else files).append(child)
    except OSError:
        return []
    if limit == 0:
        return []
    rows = []
    # Sort files only if the folders leave space. Recheck access for visible rows.
    for group in (folders, files):
        group.sort(key=lambda entry: entry.name.casefold())
        for entry in group:
            child = Path(entry)
            kind = _entry_kind(child)
            if kind is not None:
                rows.append((kind, _resolved_child(child, entry)))
                if len(rows) == limit:
                    return rows
    return rows if limit >= 0 else rows[:limit]


def _entry_kind(path: Path) -> str | None:
    """``"dir"``, ``"file"``, or None when the filesystem will not answer."""
    try:
        return "dir" if path.is_dir() else "file"
    except OSError:
        return None


def _search_output(root: Path, needle: str, limit: int, walk_cap: int) -> list[tuple[str, Path]]:
    found: list[tuple[str, Path]] = []
    walk = root.walk(top_down=True, follow_symlinks=False)
    for dirpath, dirnames, filenames in islice(walk, walk_cap):
        dirnames[:] = [name for name in dirnames if name not in _SKIP_WALK and not name.startswith(".")]
        # Keep the walk order intact. Only matching names need sorting.
        for kind, names in (("dir", dirnames), ("file", filenames)):
            matches = (name for name in names if needle in name.casefold())
            for name in sorted(matches, key=str.casefold):
                found.append((kind, _resolved_child(dirpath / name)))
                if len(found) >= limit:
                    return found
    return found


def output_files_hint(directory: str, rows: tuple[tuple[str, str], ...], query: str, selected: str) -> str:
    root = safe_resolve(Path(process_path(directory or "disease_runs")))
    files = sum(kind == "file" for kind, _path in rows)
    folders = sum(kind == "dir" for kind, _path in rows)
    kind = _path_type(root)
    if kind is None:
        text = "This output directory does not exist yet. Click .. to choose a folder that does."
    elif kind != stat.S_IFDIR:
        text = "That output path is a file. Click .. to choose the folder around it."
    elif query.strip() and files + folders == 0:
        text = f"No file or folder matches {query.strip()}."
    elif files + folders == 0:
        text = "No files or folders in this directory. Click .. to move up."
    else:
        file_label = "file" if files == 1 else "files"
        folder_label = "folder" if folders == 1 else "folders"
        text = f"{files} {file_label} and {folders} {folder_label}."
        if files + folders >= LIST_LIMIT:
            text += f" Showing the first {files + folders}."
    if selected:
        text += f" Selected {display_directory(selected)}."
    return text
