"""Read one snapshot of existing run outputs for a generation report."""

from __future__ import annotations

import hashlib
import json
import re
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease.binder_refold_summary import METHODS, from_screen
from rfproteina.disease.generation_run_status import generation_run_status
from rfproteina.disease.generation_screen_results import ScreenReading, screen_readings
from rfproteina.disease.publish import scrub_for_upload
from rfproteina.disease.screen import job_file_for_directory, read_screen, sample_cifs
from rfproteina.disease.structures import StructureOption

if TYPE_CHECKING:
    from rfproteina.disease.generation_report_structures import StructurePanel


@dataclass(frozen=True)
class RunInput:
    directory: Path | None
    option: StructureOption | None = None
    returncode: int | None = None
    planned: int | None = None
    screen_status: str | None = None


@dataclass(frozen=True)
class RefoldReport:
    """The selected cohort only. Each method has pass, fail and untested counts."""

    passed: int
    failed: int
    unresolved: int
    votes: dict[str, tuple[int, int, int]]
    sample_votes: dict[str, dict[str, str]] = field(default_factory=dict)


@dataclass(frozen=True)
class RunReport:
    """Generated counts readable files. Screened counts matching saved sample rows."""

    target: str
    entry_id: str
    chain: str
    status: str
    planned: int | None
    generated: int
    unreadable: int
    missing: int | None
    screened: int
    refolds: RefoldReport | None
    methods: tuple[str, ...]
    notes: tuple[str, ...]
    counts_available: bool = True
    readings: tuple[ScreenReading, ...] = ()
    screen_call: str = ""
    hit_count: int | None = None
    untested_count: int | None = None
    structures: tuple[StructurePanel, ...] = field(default=(), repr=False)
    hotspot_conditioned: bool | None = None


@dataclass(frozen=True)
class GenerationReport:
    disease: str
    runs: tuple[RunReport, ...]


def _identifier(value: object) -> str:
    """Exclude paths, credentials and free-form fields from identifier columns."""
    if isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9_.-]{1,80}", value) and scrub_for_upload(value) == value:
        return value
    return ""


def _metadata(path: Path | None) -> dict:
    if path is None or path.is_symlink() or not path.is_file():
        return {}
    try:
        value = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, ValueError, RecursionError):
        return {}
    return value if isinstance(value, dict) else {}


def _identity(run: RunInput) -> tuple[str, str, str]:
    if option := run.option:
        if option.source == "upload":
            return "Local upload", "", ""
        return _identifier(option.accession), _identifier(option.entry_id), _identifier(option.chain)
    directory = run.directory
    if directory is None:
        return "", "", ""
    archive = _metadata(directory / "generation.json")
    target = _identifier(archive.get("target_id"))
    entry, chain = _identifier(archive.get("entry_id")), _identifier(archive.get("chain"))
    # An archived copy has its own metadata. A live run keeps the same identity in its traces.
    if not (target and entry and chain) or target == entry:
        for path in (directory / "research_traces").glob("*.json"):
            trace = _metadata(path)
            structure, selected = trace.get("target_structure"), trace.get("selected_target")
            if not isinstance(structure, dict) or not isinstance(selected, dict):
                continue
            if structure.get("source") == "upload":
                return "Local upload", "", ""
            target = target or _identifier(selected.get("accession"))
            entry = entry or _identifier(structure.get("entry_id"))
            chain = chain or _identifier(structure.get("chain"))
            break
    if not target:
        target = _identifier(_metadata(job_file_for_directory(directory)).get("target_id"))
    # Older uploads used the same filename stem for both identifiers, sometimes without a trace.
    if target and target == entry:
        return "Unverified local identifier", "", ""
    return target, entry, chain


def _refolds(result: Mapping[str, object] | None, sample_order: tuple[str, ...]) -> RefoldReport | None:
    # Use the same verified, selection-aware votes as the offline refold summary.
    # Aggregate screen calls and unrelated pass flags cannot supply votes.
    if not result or not result["samples"]:
        return None
    votes = {}
    for method in METHODS:
        tally = Counter(sample["votes"][method] for sample in result["samples"])
        votes[method] = (tally["pass"], tally["fail"], tally["untested"])
    counts = result["counts"]
    by_id = {sample["example_id"]: sample["votes"] for sample in result["samples"]}
    per_sample = {f"Sample {i}": by_id[name] for i, name in enumerate(sample_order, 1) if name in by_id}
    return RefoldReport(counts["pass"], counts["fail"], counts["unresolved"], votes, per_sample)


def _screen_stamp(path: Path) -> tuple[int, ...] | None:
    try:
        stat = path.stat()
    except FileNotFoundError:
        return None
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _saved_conditioning(directory: Path) -> bool | None:
    """Require a consistent saved instruction for every design in this run.

    Contact in a resulting structure cannot establish how the run was requested.
    Do not infer the comparison group from a folder name or an absent setting.
    """
    from rfproteina.disease.provenance import NOT_RECORDED
    from rfproteina.disease.trace import _spec_fields, _spec_path

    try:
        path = _spec_path(directory)
        if path is None or path.is_symlink():
            return None
        raw = path.read_bytes()
        hotspot = _spec_fields(raw.decode("utf-8-sig"))[1]
        digest = hashlib.sha256(raw).hexdigest()
        files = {key: p.relative_to(directory).as_posix() for key, p in sample_cifs(directory).items()}
    except (OSError, ValueError):
        return None
    if not files or hotspot in ("", NOT_RECORDED):
        return None
    seen = set()
    for trace in (directory / "research_traces").glob("*.json"):
        data = _metadata(trace)
        sample = data.get("example_id")
        if not isinstance(sample, str) or sample not in files:
            continue
        params = data.get("design_parameters")
        if (
            sample in seen
            or data.get("structure_file") != files[sample]
            or not isinstance(params, dict)
            or params.get("spec_digest") != digest[:16]
            or params.get("hotspot") != hotspot
        ):
            return None
        seen.add(sample)
    if seen != files.keys():
        return None
    job = _metadata(job_file_for_directory(directory))
    selection = job.get("hotspot_selection")
    if selection is not None and not isinstance(selection, dict):
        return None
    if hotspot == "not_set":
        if "hotspot_conditioning" in job or (selection is not None and selection.get("mode") != "none"):
            return None
        return False
    if (
        selection
        and selection.get("mode") in ("manual", "selected")
        and selection.get("generation_spec_sha256") == digest
        and job.get("hotspot_conditioning")
    ):
        return True
    return None


def _run_report(run: RunInput) -> RunReport:
    identity = _identity(run)
    status = "unknown" if run.returncode is None else "completed" if run.returncode == 0 else "failed"
    directory = run.directory
    if directory is None or not directory.is_dir():
        return RunReport(*identity, status, run.planned, 0, 0, run.planned, 0, None, (), ("No local output found.",))
    screen_path = directory / "screen.json"
    try:
        before = _screen_stamp(screen_path)
        snapshot = generation_run_status(directory, expected=run.planned)
    except (OSError, ValueError, RecursionError):
        return RunReport(
            *identity,
            status,
            run.planned,
            0,
            0,
            None,
            0,
            None,
            (),
            ("Output counts unavailable. Run metadata was unreadable, inconsistent or changed during the scan.",),
            counts_available=False,
        )
    generation, screening = snapshot["generation"], snapshot["screening"]
    notes = []
    readings = ()
    screen_call = ""
    sample_order = ()
    hits = untested_count = None
    plan, missing = snapshot["requested_designs"], generation["missing"]
    exclude_screen = status == "failed" or run.screen_status in ("failed", "skipped")
    if exclude_screen and snapshot["requested_source"] == "screen_snapshot":
        plan = missing = None
    elif extra := generation["extra"]:
        notes.append(f"Found {extra} additional outputs outside the plan.")
    methods: tuple[str, ...] = ()
    refolds = None
    screened = screening["matched"]
    if run.screen_status in ("failed", "skipped"):
        screened = 0
        notes.append(f"Screening {run.screen_status}. Previous screening results were excluded.")
    elif status == "failed":
        screened = 0
        notes.append("Request failed. Existing screen results cannot be attributed to this attempt.")
    elif screening["report"] not in ("per_sample", "legacy"):
        notes.append(f"Per-sample screening unavailable. Screen record is {screening['report']}.")
    else:
        try:
            saved = read_screen(directory)
            if before != _screen_stamp(screen_path):
                saved = None
                screened = 0
        except (OSError, ValueError, RecursionError):
            saved = None
            screened = 0
        legacy = screening["report"] == "legacy"
        if not saved or (
            not legacy and (not isinstance(saved.get("samples"), list) or len(saved["samples"]) != screened)
        ):
            notes.append("Screen records could not all be matched to readable outputs. Refold totals withheld.")
            if screening["stale"]:
                notes.append("A saved file checksum did not match. Use the original run folder to verify the screen.")
        elif saved.get("job_mismatch"):
            screened = 0
            notes.append("Screen and job metadata disagree. Refold totals withheld.")
        else:
            selection = saved.get("method_selection")
            selected = selection.get("selected") if isinstance(selection, dict) else None
            if isinstance(selected, list):
                methods = tuple(dict.fromkeys(name for value in selected if (name := _identifier(value))))
            if call := _identifier(saved.get("call")):
                screen_call = call
                notes.append(f"Saved screen call was {call}.")
            if isinstance(hit_list := saved.get("hits"), list):
                hits = len(hit_list)
            if isinstance(untested := saved.get("untested"), list):
                untested_count = len(untested)
                if untested_count:
                    noun = "axis" if untested_count == 1 else "axes"
                    notes.append(f"{untested_count} screening {noun} remained untested.")
            if legacy:
                notes.append("Saved aggregate only. Individual results cannot be matched to designs.")
            else:
                sample_order = tuple(row["example_id"] for row in saved["samples"])
            summary = None if legacy else from_screen(saved)
            refolds = _refolds(summary, sample_order)
            readings = screen_readings(saved, summary, legacy=legacy)
    panels = ()
    conditioned = None
    if generation["readable"] and not exclude_screen:
        from rfproteina.disease.generation_report_structures import structure_panels

        panels = structure_panels(directory, identity[1], identity[2], sample_order)
        if not screening["stale"] and not screening["duplicate_ids"] and not generation["unreadable"]:
            conditioned = _saved_conditioning(directory)
        if len(panels) < generation["readable"]:
            notes.append(
                f"Structure views available for {len(panels)} of {generation['readable']} readable files. "
                "Some files lack usable coordinates or chain assignments."
            )
    return RunReport(
        *identity,
        status,
        plan,
        generation["readable"],
        generation["empty"] + generation["unreadable"],
        missing,
        screened,
        refolds,
        methods,
        tuple(notes),
        readings=readings,
        screen_call=screen_call,
        hit_count=hits,
        untested_count=untested_count,
        structures=panels,
        hotspot_conditioned=conditioned,
    )


def _saved_study(directory: Path | None) -> str | None:
    """Use confirmed metadata only. Never print a search query or directory name."""
    if directory is None:
        return None
    name = _metadata(directory / "generation.json").get("disease_name")
    if isinstance(name, str) and name.strip():
        return name.strip()
    names = set()
    for path in (directory / "research_traces").glob("*.json"):
        info = _metadata(path).get("disease_input")
        if isinstance(info, dict) and isinstance(name := info.get("confirmed_name"), str) and name.strip():
            names.add(name.strip())
    return names.pop() if len(names) == 1 else None


def build_generation_report(disease: str | None, runs: Iterable[RunInput]) -> GenerationReport:
    """Keep every request in caller order, including failed requests with no files."""
    if disease is None:
        runs = tuple(runs)
        names = {_saved_study(run.directory) for run in runs}
        disease = names.pop() if len(names) == 1 and None not in names else "Saved generation runs"
    name = " ".join(scrub_for_upload(disease).split())
    if "/" in name or "\\" in name or "<home>" in name:
        name = "Local study"
    return GenerationReport(name, tuple(_run_report(run) for run in runs))
