"""Read-only directory choices for the Structures tab."""

from __future__ import annotations

from pathlib import Path

from rfproteina.disease.archive import generation_archive_root
from rfproteina.disease.output_directories import (
    choose_output_path,
    display_directory,
    list_output_entries,
    output_files_hint,
    process_path,
    same_path,
)


class DirectoryError(ValueError):
    """A path-free message for invalid requests or stale selections."""


def _previous_results(directory: str) -> dict:
    from rfproteina.disease.screen import SCREEN_LISTING_PREFIX, screen_reports_for_directory

    reports = []
    notices = []
    for label, lines in screen_reports_for_directory(Path(directory)):
        # Listing notices describe the whole directory, even when returned on the last run.
        own = [line for line in lines if not line.startswith(SCREEN_LISTING_PREFIX)]
        notices.extend(line for line in lines if line.startswith(SCREEN_LISTING_PREFIX))
        if own:
            reports.append({"label": label, "lines": own})
    if notices:
        reports.append({"label": "", "lines": notices})
    return {"reports": reports}


def directory_view(data: dict) -> dict:
    """Resolve paths without creating folders. Only an explicit browse lists names."""
    strings = {"out_dir", "download_dir", "query", "pick"}
    flags = {"paths_only", "history_only"}
    if (
        data.keys() - strings - flags
        or any(not isinstance(data[key], str) or "\x00" in data[key] for key in strings & data.keys())
        or any(not isinstance(data[key], bool) for key in flags & data.keys())
        or (data.get("paths_only") and data.get("history_only"))
    ):
        raise DirectoryError("Invalid directory request.")

    output = process_path(data.get("out_dir", "")) or "disease_runs"
    if data.get("history_only"):
        return _previous_results(output)

    download = process_path(data.get("download_dir", ""))
    # Compare before the click changes the output directory.
    follows_output = not download or same_path(download, output)
    query = data.get("query", "").strip()
    pick = data.get("pick", "").strip()
    selected = ""
    if pick:
        choice = choose_output_path(pick)
        if choice is None:
            raise DirectoryError("That file or folder is no longer available. Refresh the list and try again.")
        output, selected = choice
        if not selected:
            query = ""

    shown = display_directory(output)
    # The displayed drive uses forward slashes even when it is not mounted in WSL.
    archive_base = shown.replace("\\", "/") if shown.startswith("\\\\") else shown
    rows = () if data.get("paths_only") else list_output_entries(output, query)
    return {
        "out_dir": shown,
        "download_dir": shown if follows_output else display_directory(download),
        "generation_archive": display_directory(str(generation_archive_root(archive_base))),
        "query": query,
        "selected": display_directory(selected),
        "entries": [{"kind": kind, "path": display_directory(path, already_resolved=True)} for kind, path in rows],
        "hint": "" if data.get("paths_only") else output_files_hint(output, rows, query, selected),
    }
