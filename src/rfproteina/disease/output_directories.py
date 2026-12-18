"""Paths and bounded output browsing shared by the standalone and Game UIs."""

from __future__ import annotations

import os
import re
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
    tail = rest.lstrip("/")
    return f"{letter.upper()}:/{tail}" if tail else f"{letter.upper()}:/"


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
    if not _is_dir(root):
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
    if _is_dir(path):
        return str(path), ""
    if _is_file(path):
        return str(path.parent), str(path)
    return None


def safe_resolve(path: Path) -> Path:
    """Preserve unresolvable input such as an unknown ~user when redrawing a field."""
    try:
        return path.expanduser().resolve()
    except (OSError, RuntimeError, ValueError):
        return path


def _is_dir(path: Path) -> bool:
    """A stale, inaccessible or overlong path should not stop browsing."""
    try:
        return path.is_dir()
    except OSError:
        return False


def _is_file(path: Path) -> bool:
    """Whether ``path`` is a file. Guarded like :func:`_is_dir`."""
    try:
        return path.is_file()
    except OSError:
        return False


def _list_children(root: Path, limit: int, scan_cap: int) -> list[tuple[str, Path]]:
    # Reuse the directory's type information. On a mounted drive a separate
    # stat for each of the first 2,000 entries can dominate the entire page.
    usable: list[tuple[os.DirEntry[str], str]] = []
    try:
        with os.scandir(root) as entries:
            for child in islice(entries, scan_cap):
                try:
                    kind = "dir" if child.is_dir() else "file"
                except OSError:
                    # Pathlib treats some errors (e.g. a symlink loop) as
                    # non-directories. Preserve its answer for these cases.
                    kind = _entry_kind(Path(child))
                    if kind is None:
                        continue
                usable.append((child, kind))
    except OSError:
        return []
    usable.sort(key=lambda item: (item[1] != "dir", item[0].name.casefold()))
    rows = []
    for entry, _ in usable:
        if limit >= 0 and len(rows) >= limit:
            break
        # A readable directory can still deny access to its children. Only
        # check the rows we are about to offer, skipping inaccessible paths.
        child = Path(entry)
        kind = _entry_kind(child)
        if kind is None:
            continue
        # The parent was resolved once by list_output_entries. Windows also
        # needs resolve() for junctions and other reparse points.
        try:
            resolve = os.name == "nt" or not root.is_absolute() or entry.is_symlink()
        except OSError:
            resolve = True
        if resolve:
            child = safe_resolve(child)
        rows.append((kind, child))
    return rows if limit >= 0 else rows[:limit]


def _entry_kind(path: Path) -> str | None:
    """``"dir"``, ``"file"``, or None when the filesystem will not answer."""
    try:
        return "dir" if path.is_dir() else "file"
    except OSError:
        return None


def _ignore_walk_error(_error: OSError) -> None:
    """Skip a directory the search cannot open."""
    return


def _search_output(root: Path, needle: str, limit: int, walk_cap: int) -> list[tuple[str, Path]]:
    found: list[tuple[str, Path]] = []
    walk = root.walk(top_down=True, on_error=_ignore_walk_error, follow_symlinks=False)
    for dirpath, dirnames, filenames in islice(walk, walk_cap):
        dirnames[:] = [name for name in dirnames if name not in _SKIP_WALK and not name.startswith(".")]
        # Keep the walk order intact. Only matching names need sorting.
        for kind, names in (("dir", dirnames), ("file", filenames)):
            matches = (name for name in names if needle in name.casefold())
            for name in sorted(matches, key=str.casefold):
                found.append((kind, safe_resolve(dirpath / name)))
                if len(found) >= limit:
                    return found
    return found


def output_files_hint(directory: str, rows: tuple[tuple[str, str], ...], query: str, selected: str) -> str:
    root = safe_resolve(Path(process_path(directory or "disease_runs")))
    files = sum(kind == "file" for kind, _path in rows)
    folders = sum(kind == "dir" for kind, _path in rows)
    try:
        exists, is_dir = root.exists(), root.is_dir()
    except OSError:
        # A path the filesystem will not even stat -- a component past its
        # length limit -- is reported as not existing rather than ending the
        # run from inside a page the user is still filling in.
        exists, is_dir = False, False
    if not exists:
        text = "This output directory does not exist yet. Click .. to choose a folder that does."
    elif not is_dir:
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
