"""Read-only counts of produced designs and their saved per-sample screening records."""

from __future__ import annotations

import hashlib
import os
import re
import stat
from collections import Counter, defaultdict
from collections.abc import Iterable
from heapq import nsmallest
from pathlib import Path

from rfproteina.disease import screen
from rfproteina.disease.archive_redaction import digest_matches
from rfproteina.disease.campaign_receipts import parse_campaign_json
from rfproteina.inference_utils.generation_plan import PLAN_FILENAME, read_generation_plan


def _record(path: Path) -> dict | None:
    try:
        before = path.stat()
    except FileNotFoundError:
        return None
    if not stat.S_ISREG(before.st_mode):
        raise ValueError(f"{path.name} must be a regular file.")
    try:
        payload = parse_campaign_json(path.read_text(encoding="utf-8-sig"))
    except (RecursionError, ValueError):
        raise ValueError(f"Invalid JSON in {path.name}.") from None
    after = path.stat()
    if _stamp(before) != _stamp(after):
        raise ValueError(f"{path.name} changed while it was being read.")
    if not isinstance(payload, dict):
        raise ValueError(f"{path.name} must contain a JSON object.")
    return payload


def _count(value: object, source: str, *, minimum: int) -> int:
    if type(value) is not int or value < minimum:
        raise ValueError(f"Invalid requested design count in {source}.")
    return value


def _requested(planned: int | None, job_file: Path | None, expected: int | None) -> tuple[int | None, str | None]:
    sources: dict[str, int] = {}
    if planned is not None:
        sources["generation_plan"] = planned

    if job_file is not None:
        job = _record(job_file)
        if job is None:
            raise ValueError("The generation job record disappeared during the scan.")
        selection = job.get("hotspot_selection")
        if isinstance(selection, dict) and "generation_variant" in selection:
            variant = selection["generation_variant"]
            if not isinstance(variant, dict):
                raise ValueError("Invalid generation_variant in the job record.")
            sources["generation_variant"] = _count(variant.get("num_replicates"), "generation_variant", minimum=1)
    if expected is not None:
        sources["explicit"] = _count(expected, "--expected", minimum=0)
    if len(set(sources.values())) > 1:
        summary = ", ".join(f"{key}={value}" for key, value in sources.items())
        raise ValueError(f"Conflicting requested design counts ({summary}).")
    if not sources:
        return None, None
    source = next(iter(sources))
    return sources[source], source


def _screen_rows(directory: Path) -> tuple[str, dict[str, list[dict]], int, int | None]:
    rows: dict[str, list[dict]] = defaultdict(list)
    try:
        record = _record(directory / "screen.json")
    except (ValueError, OSError):
        return "invalid", rows, 0, None
    if record is None:
        return "missing", rows, 0, None
    if not isinstance(record.get("call"), str) or not record["call"].strip():
        return "invalid", rows, 0, None
    version = record.get("screen_version", 1)
    if type(version) is not int or version < 1:
        return "invalid", rows, 0, None
    requested = record.get("requested_designs")
    if type(requested) is not int or requested < 0 or record.get("requested_designs_blocker"):
        requested = None
    if "samples" not in record:
        # Version 1 covered several older record shapes, including aggregate-only reports.
        if version == 1:
            return "legacy", rows, 0, requested
        return "invalid", rows, 0, None
    if not isinstance(record["samples"], list):
        return "invalid", rows, 0, None
    invalid = 0
    for row in record["samples"]:
        sample_id = row.get("example_id") if isinstance(row, dict) else None
        if not isinstance(sample_id, str) or not sample_id.strip() or sample_id != sample_id.strip():
            invalid += 1
            continue
        if version >= 21 or "design_text_sha256" in row:
            digest = row.get("design_text_sha256")
            if not isinstance(digest, str) or not re.fullmatch(r"[a-fA-F0-9]{64}", digest):
                invalid += 1
                # Keep the ID occupied so a second row cannot silently win a duplicate.
                rows[sample_id].append({})
                continue
        rows[sample_id].append(row)
    return "per_sample", rows, invalid, requested


class GenerationScanCache:
    """Decoded file states retained only for the designs in the current watch scan."""

    def __init__(self) -> None:
        self._entries: dict[Path, tuple[tuple[int, ...], str, str | None]] = {}

    def retain(self, paths: Iterable[Path]) -> None:
        for previous in self._entries.keys() - set(paths):
            del self._entries[previous]


def _stamp(metadata: os.stat_result) -> tuple[int, ...]:
    return metadata.st_dev, metadata.st_ino, metadata.st_size, metadata.st_mtime_ns, metadata.st_ctime_ns


def _record_stamps(directory: Path, job: Path | None) -> dict[Path, tuple[int, ...] | None]:
    paths = [directory / PLAN_FILENAME, directory / "screen.json"]
    if job is not None:
        paths.append(job)
    stamps = {}
    for path in paths:
        try:
            stamps[path] = _stamp(path.stat())
        except FileNotFoundError:
            stamps[path] = None
    return stamps


def _mark_planned(states: dict[str, str], samples_root: Path, path: Path, state: str) -> None:
    """Match the writer's relative output path across its supported CIF encodings."""
    if not path.is_relative_to(samples_root):
        return
    stem = screen._design_stem(path.name)
    if stem != path.name:
        key = path.with_name(stem + "_generated").relative_to(samples_root).as_posix()
        if key in states:
            states[key] = state


def _sample_state(path: Path, check_digest: bool, cache: GenerationScanCache | None) -> tuple[str, str | None]:
    try:
        before = path.stat()
        if not stat.S_ISREG(before.st_mode):
            return "unreadable", None
        identity = _stamp(before)
        if cache is not None and path in cache._entries:
            stamp, state, digest = cache._entries[path]
            if stamp == identity and (not check_digest or digest is not None or state == "empty"):
                return state, digest
            del cache._entries[path]
        text = screen._cif_text(path)
        after = path.stat()
    except FileNotFoundError:
        raise ValueError("A generated design disappeared during the scan. Read the run again.") from None
    except OSError:
        return "unreadable", None
    if identity != _stamp(after):
        raise ValueError("A generated design changed during the scan.")
    if text is None:
        return "unreadable", None
    state = "empty" if not text or text.isspace() else "readable"
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest() if state == "readable" and check_digest else None
    if cache is not None:
        cache._entries[path] = identity, state, digest
    return state, digest


def generation_run_status(
    directory: Path, expected: int | None = None, *, cache: GenerationScanCache | None = None
) -> dict:
    """Report counts for one ordinary generation directory, including a partial run."""
    directory = directory.resolve(strict=True)
    if not directory.is_dir():
        raise ValueError("Expected a generation output directory.")
    job = screen.job_file_for_directory(directory)
    before = _record_stamps(directory, job)
    planned, roster = read_generation_plan(directory)
    requested, source = _requested(planned, job, expected)
    report, rows, invalid_rows, snapshot_count = _screen_rows(directory)
    if requested is None and snapshot_count is not None:
        requested, source = snapshot_count, "screen_snapshot"
    candidates = screen.sample_cifs(directory)
    if cache is not None:
        cache.retain(candidates.values())
    refused = screen._refused_designs(directory, list(candidates.values()))
    refused_ids = screen._sample_ids(
        directory, [*candidates.values(), *refused], preserved={path: key for key, path in candidates.items()}
    )[len(candidates) :]
    generation: Counter[str] = Counter(dict.fromkeys(("readable", "empty", "unreadable"), 0))
    screening = dict.fromkeys(("matched_by_id", "verified_digest", "stale"), 0)
    planned_states = dict.fromkeys(roster, "absent") if roster is not None else {}
    native_samples = directory / "inference_samples"
    for sample_id, path in candidates.items():
        matches = rows.get(sample_id, [])
        row = matches[0] if len(matches) == 1 else {}
        has_digest = "design_text_sha256" in row
        digest = row.get("design_text_sha256")
        state, current = _sample_state(path, bool(row) and has_digest, cache)
        generation[state] += 1
        planned_state = state
        if state == "readable" and row:
            if not has_digest:
                screening["matched_by_id"] += 1
                planned_state = "screened"
            elif digest_matches(directory, path, digest, current, decoded=True):
                screening["verified_digest"] += 1
                planned_state = "screened"
            else:
                screening["stale"] += 1
        if planned_states:
            _mark_planned(planned_states, native_samples, path, planned_state)
    for path in refused:
        try:
            empty = path.stat().st_size == 0
        except FileNotFoundError:
            raise ValueError("A generated design disappeared during the scan. Read the run again.") from None
        except OSError:
            empty = False
        state = "empty" if empty else "unreadable"
        generation[state] += 1
        if planned_states:
            _mark_planned(planned_states, native_samples, path, state)

    if before != _record_stamps(directory, screen.job_file_for_directory(directory)):
        raise ValueError("Run metadata changed during the scan. Read the run again.")

    produced = sum(generation.values())
    matched = screening["matched_by_id"] + screening["verified_digest"]
    present, readable, screened = produced, generation["readable"], matched
    coverage_basis = "unknown" if requested is None else "count_only"
    diagnostics = {}
    if roster is not None:
        coverage_basis = "planned_paths"
        counts = Counter(planned_states.values())
        present = len(roster) - counts["absent"]
        screened = counts["screened"]
        readable = counts["readable"] + screened
        # Bound JSON and watch output even when the entire roster is outstanding.
        diagnostics["planned_path_examples"] = {
            label: nsmallest(10, (key for key, state in planned_states.items() if state in states))
            for label, states in (
                ("missing", {"absent"}),
                ("empty_or_unreadable", {"empty", "unreadable"}),
                ("readable_without_screen", {"readable"}),
            )
        }
    return {
        "mode": "generation_run",
        "requested_designs": requested,
        "requested_source": source,
        "coverage_basis": coverage_basis,
        **diagnostics,
        "generation": {
            **generation,
            "produced": produced,
            "missing": max(0, requested - present) if requested is not None else None,
            "missing_readable": max(0, requested - readable) if requested is not None else None,
            "extra": produced - min(requested, present) if requested is not None else None,
        },
        "screening": {
            **screening,
            "report": report,
            "matched": matched,
            "missing": generation["readable"] - matched,
            "missing_requested": max(0, requested - screened) if requested is not None else None,
            "duplicate_ids": sum(len(matches) > 1 for matches in rows.values()),
            "orphan_ids": len(rows.keys() - candidates.keys() - set(refused_ids)),
            "invalid_rows": invalid_rows,
        },
    }
