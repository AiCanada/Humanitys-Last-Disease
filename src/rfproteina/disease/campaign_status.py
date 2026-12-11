"""Inspect a generation run, comparison manifest, or registered campaign ledger."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import stat
import sys
import time
from collections import Counter
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path, PureWindowsPath
from threading import TIMEOUT_MAX
from typing import TYPE_CHECKING, TextIO

from rfproteina.disease.campaign_receipts import parse_campaign_json, receipt_counts
from rfproteina.disease.screen import ScreenWalkTruncatedError, job_file_for_directory, read_screen, walk_for_screens
from rfproteina.inference_utils.generation_plan import PLAN_FILENAME

if TYPE_CHECKING:
    from rfproteina.disease.generation_run_status import GenerationScanCache


def _open_table(path: str, flags: int) -> int:
    # A named pipe at a manifest or gate path must not stall the watch loop.
    return os.open(path, flags | getattr(os, "O_NONBLOCK", 0))


@contextmanager
def _stable_table(path: Path) -> Iterator[TextIO]:
    """Reject an append, truncate or replacement observed while reading a table."""
    with open(path, encoding="utf-8-sig", newline="", opener=_open_table) as handle:
        before = os.fstat(handle.fileno())
        if not stat.S_ISREG(before.st_mode):
            raise ValueError(f"{path.name} must be a regular file.")
        yield handle
        try:
            after = path.stat()
        except FileNotFoundError:
            raise ValueError(f"{path.name} disappeared during the scan. Read it again.") from None
        if not os.path.samestat(before, after) or any(
            getattr(before, field) != getattr(after, field) for field in ("st_size", "st_mtime_ns", "st_ctime_ns")
        ):
            raise ValueError(f"{path.name} changed during the scan. Read it again.")


def _withheld_inputs(path: Path, designs: dict[str, object], jobs_digest: str) -> dict[str, object] | None:
    """Read the comparison builder's companion rejection list when inspecting its jobs file."""
    if path.name != "jobs.jsonl":
        return None
    problems = path.with_name("manifest_problems.json")
    try:
        with _stable_table(problems) as handle:
            records = parse_campaign_json(handle.read())
    except FileNotFoundError:
        # An absent companion is normal for independently authored manifests.
        if problems.is_symlink():
            raise ValueError(f"{problems.name} points to a missing file.") from None
        return None
    except (ValueError, RecursionError) as exc:
        raise ValueError(f"Cannot read {problems.name}: {exc}") from None
    if not isinstance(records, list):
        raise ValueError(f"{problems.name} must contain a list of withheld inputs.")
    withheld: set[str] = set()
    verified = 0
    for index, record in enumerate(records, 1):
        design_id = record.get("design_id") if isinstance(record, dict) else None
        if not isinstance(design_id, str) or not design_id or design_id != design_id.strip():
            raise ValueError(f"Invalid design_id in {problems.name} at record {index}.")
        if design_id in designs or design_id in withheld:
            raise ValueError(f"Duplicate design_id across input records in {problems.name} at record {index}.")
        if not isinstance(record.get("problem"), str) or not record["problem"].strip():
            raise ValueError(f"Missing reason in {problems.name} at record {index}.")
        withheld.add(design_id)
        if "jobs_text_sha256" in record:
            if record["jobs_text_sha256"] != jobs_digest:
                raise ValueError(f"{problems.name} belongs to a different jobs manifest (record {index}).")
            verified += 1
    if 0 < verified < len(withheld):
        raise ValueError(f"{problems.name} mixes linked and unlinked records.")
    return {
        "linked_record_total": len(designs) + verified if verified else None,
        "exported_jobs": len(designs),
        "withheld_inputs": len(withheld),
    }


def _manifest(path: Path) -> tuple[dict[str, object], dict[str, object] | None]:
    designs: dict[str, object] = {}
    jobs_digest = hashlib.sha256()
    with _stable_table(path) as handle:
        for number, line in enumerate(handle, 1):
            jobs_digest.update(line.encode("utf-8"))
            if not line.strip():
                continue
            try:
                row = parse_campaign_json(line)
            except (ValueError, RecursionError):
                raise ValueError(f"Invalid JSON in {path.name} on line {number}.") from None
            design_id = row.get("design_id") if isinstance(row, dict) else None
            if not isinstance(design_id, str) or not design_id.strip() or design_id != design_id.strip():
                raise ValueError(f"Invalid design_id in {path.name} on line {number}.")
            if design_id in designs:
                raise ValueError(f"Duplicate design_id in {path.name} on line {number}.")
            designs[design_id] = row.get("design")
        # Keep the jobs handle open while reading its companion so replacement or
        # truncation of the job table during the joint scan invalidates the report.
        selection = _withheld_inputs(path, designs, jobs_digest.hexdigest())
    if not designs and not (selection and selection["withheld_inputs"]):
        raise ValueError(f"{path.name} has no design rows.")
    return designs, selection


def _generation_coverage(root: Path, designs: dict[str, object]) -> dict[str, dict[str, int]]:
    root = root.resolve(strict=True)
    if not root.is_dir():
        raise ValueError("The artifact root must be a directory.")
    files = dict.fromkeys(("present_nonempty", "empty", "missing", "invalid"), 0)
    screens = dict.fromkeys(("with_report", "missing", "invalid", "unmapped_designs"), 0)
    runs: set[Path] = set()
    references: Counter[Path] = Counter()
    for raw in designs.values():
        if not isinstance(raw, str) or not raw.strip() or PureWindowsPath(raw).anchor:
            files["invalid"] += 1
            screens["unmapped_designs"] += 1
            continue
        try:
            # Older Windows-produced manifests can be inspected from WSL.
            path = root.joinpath(*PureWindowsPath(raw).parts).resolve()
            relative = path.relative_to(root)
        except (OSError, RuntimeError, ValueError):
            files["invalid"] += 1
            screens["unmapped_designs"] += 1
            continue
        samples = next((parent for parent in relative.parents if parent.name == "inference_samples"), None)
        if samples is None:
            screens["unmapped_designs"] += 1
        else:
            runs.add(root / samples.parent)
        references[path] += 1

    # Read each resolved path once. Two names can also be hard links to one file.
    artifacts: dict[str, Counter[tuple[int, int] | Path]] = {"present_nonempty": Counter(), "empty": Counter()}
    for path, count in references.items():
        try:
            info = path.stat()
        except FileNotFoundError:
            files["missing"] += count
        except OSError:
            files["invalid"] += count
        else:
            if not stat.S_ISREG(info.st_mode):
                files["invalid"] += count
                continue
            state = "present_nonempty" if info.st_size else "empty"
            files[state] += count
            identity = (info.st_dev, info.st_ino) if info.st_ino else path
            artifacts[state][identity] += count

    if artifacts["present_nonempty"].keys() & artifacts["empty"].keys():
        raise ValueError("A shared generation file changed size during the scan. Read it again.")
    shared = [n for group in artifacts.values() for n in group.values() if n > 1]
    distinct = {
        "distinct_nonempty_files": len(artifacts["present_nonempty"]),
        "distinct_empty_files": len(artifacts["empty"]),
        "files_with_multiple_design_ids": len(shared),
        "design_ids_sharing_files": sum(shared),
    }

    for run in runs:
        try:
            report_path = run / "screen.json"
            report_path.resolve().relative_to(root)
            report_info = report_path.stat()
            if not stat.S_ISREG(report_info.st_mode) or read_screen(run) is None:
                screens["invalid"] += 1
            else:
                screens["with_report"] += 1
        except FileNotFoundError:
            screens["missing"] += 1
        except (OSError, RuntimeError, ValueError):
            screens["invalid"] += 1
    screens["run_directories"] = len(runs)
    return {"generation_files": files, "generation_artifacts": distinct, "disease_screen_runs": screens}


def _gate_coverage(path: Path, designs: dict[str, object]) -> dict[str, object]:
    seen: set[str] = set()
    outcomes: Counter[str] = Counter()
    decisions = 0
    with _stable_table(path) as handle:
        reader = csv.DictReader(handle, strict=True)
        names = reader.fieldnames or []
        if not {"design_id", "gate"}.issubset(names) or len(set(names)) != len(names):
            raise ValueError(f"{path.name} needs unambiguous design_id and gate columns.")
        # The comparison exporter pairs each method's verdict with both columns.
        # Keep these published decisions separate from the raw worker receipts.
        methods: dict[str, Counter[str]] = {
            name: Counter() for name in names if f"needs_{name}" in names and f"{name}_blocker" in names
        }
        for row in reader:
            design_id = row["design_id"]
            if None in row or None in row.values() or not row["gate"].strip():
                raise ValueError(f"Incomplete gate record in {path.name} on line {reader.line_num}.")
            if design_id not in designs or design_id in seen:
                raise ValueError(f"Unrecognized or duplicate design_id in {path.name} on line {reader.line_num}.")
            seen.add(design_id)
            outcomes[row["gate"].strip()] += 1
            decisions += bool(row.get("coverage_decision", "").strip())
            for name, counts in methods.items():
                counts[row[name].strip()] += 1
    return {
        "recorded": len(seen),
        "missing": len(designs) - len(seen),
        "outcomes": dict(sorted(outcomes.items())),
        "with_coverage_decision": decisions,
        "method_outcomes": {
            name: {
                "outcomes": {key: n for key, n in sorted(counts.items()) if key},
                "missing": len(designs) - len(seen) + counts[""],
            }
            for name, counts in methods.items()
        },
    }


def campaign_status(
    manifest: Path, root: Path, receipts: Sequence[tuple[str, Path]], gate: Path | None
) -> dict[str, object]:
    """Count only the declared cohort and keep independent sources on their own terms."""
    designs, selection = _manifest(manifest)
    generation = _generation_coverage(root, designs)
    directories: dict[str, list[Path]] = {}
    for method, directory in receipts:
        if not method.strip() or method != method.strip():
            raise ValueError("Each receipt directory needs a nonempty, unpadded method name.")
        directories.setdefault(method, []).append(directory)
    return {
        "manifest_designs": len(designs),
        **({"input_selection": selection} if selection is not None else {}),
        **generation,
        "method_receipts": {name: receipt_counts(designs.keys(), paths, name) for name, paths in directories.items()},
        "comparison_gate": _gate_coverage(gate, designs) if gate is not None else None,
    }


_RUN_FILES = frozenset((PLAN_FILENAME, "screen.json", "generation.json"))
_RUN_DIRS = ("inference_samples", "evaluation_samples", "inference_metrics", "evaluation_metrics")


def _run_marker(directory: Path, files: Sequence[str] | None) -> bool:
    if files is None:
        return any((directory / name).exists() for name in _RUN_FILES)
    return not _RUN_FILES.isdisjoint(files)


def _ordinary_status(
    source: Path, expected: int | None, caches: dict[Path, GenerationScanCache] | None
) -> dict[str, object]:
    from rfproteina.disease.generation_run_status import GenerationScanCache, generation_run_status

    def inspect_directory(directory: Path) -> dict:
        cache = None
        if caches is not None:
            if directory not in caches:
                caches[directory] = GenerationScanCache()
            cache = caches[directory]
        return generation_run_status(directory, expected, cache=cache)

    if _run_marker(source, None) or any((source / name).is_dir() for name in _RUN_DIRS):
        return inspect_directory(source)
    runs = {}
    truncated = False
    read_errors = 0

    def scan_error(_exc: OSError) -> None:
        nonlocal read_errors
        read_errors += 1

    try:
        for child, files in walk_for_screens(source, prepared=_run_marker, on_error=scan_error):
            if not _run_marker(child, files) and not any((child / name).is_dir() for name in _RUN_DIRS):
                continue
            if expected is not None:
                raise ValueError("--expected applies to an individual run. Choose a child run directory.")
            try:
                result = inspect_directory(child)
            except (OSError, ValueError) as exc:
                result = {"error": str(exc)}
            runs[child.relative_to(source).as_posix()] = result
    except ScreenWalkTruncatedError:
        truncated = True
    complete = not truncated and not read_errors
    if runs or not complete:
        if caches is not None:
            for old in caches.keys() - {source / name for name in runs}:
                del caches[old]
        return {
            "mode": "run_collection",
            "discovery_complete": complete,
            "discovery_truncated": truncated,
            "directory_read_errors": read_errors,
            "runs": runs,
        }
    if expected is not None or job_file_for_directory(source) is not None:
        return inspect_directory(source)
    raise ValueError("No run metadata found. Choose a run directory or supply its expected design count.")


def inspect_run(
    source: Path,
    *,
    root: Path | None,
    receipts: Sequence[tuple[str, Path]],
    gate: Path | None,
    expected: int | None,
    caches: dict[Path, GenerationScanCache] | None = None,
) -> dict[str, object]:
    """Resolve the source on each poll, including runs whose metadata has just appeared."""
    comparison_options = root is not None or bool(receipts) or gate is not None
    if source.is_dir():
        ledger = source / "campaign.sqlite"
        manifest = source / "jobs.jsonl"
        if ledger.exists() and not (comparison_options and manifest.is_file()):
            source = ledger
        elif manifest.exists():
            source = manifest
        else:
            if comparison_options:
                raise ValueError("Comparison options require a JSONL manifest or a directory containing jobs.jsonl.")
            return _ordinary_status(source, expected, caches)

    if source.suffix.casefold() in {".sqlite", ".sqlite3", ".db"}:
        if expected is not None or comparison_options:
            raise ValueError(
                "A ledger uses its registered records. Pass a run directory or manifest for other options."
            )
        from rfproteina.disease.campaign_ledger_status import ledger_status

        return {"mode": "ledger", **ledger_status(source)}
    if expected is not None:
        raise ValueError("--expected applies to a generation run directory.")
    return {"mode": "comparison", **campaign_status(source, root or Path.cwd(), receipts, gate)}


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="human campaign-status", description=__doc__)
    parser.add_argument("source", type=Path, help="Run directory, campaign directory, SQLite ledger or JSONL manifest")
    parser.add_argument("--expected", type=int, metavar="N", help="Total designs requested for an ordinary run")
    parser.add_argument("--root", type=Path, help="Base for comparison manifest design paths (default: cwd)")
    parser.add_argument(
        "--receipts",
        nargs=2,
        action="append",
        default=[],
        metavar=("METHOD", "DIRECTORY"),
        help="Directory of per-design JSON receipts for this method. Repeat for additional methods.",
    )
    parser.add_argument("--gate", type=Path, help="Published comparison CSV with design_id and gate columns")
    parser.add_argument(
        "--watch", type=float, metavar="SECONDS", help="Poll the artifacts and print JSON lines when coverage changes"
    )
    args = parser.parse_args(argv)
    if args.expected is not None and (args.expected < 0 or args.root is not None or args.receipts or args.gate):
        parser.error("--expected requires a nonnegative count and ordinary run options.")
    if args.watch is not None and (not math.isfinite(args.watch) or not 1 <= args.watch <= TIMEOUT_MAX):
        parser.error("--watch must be at least one second and fit the platform timer.")
    receipts = [(method, Path(directory)) for method, directory in args.receipts]
    caches = {} if args.watch is not None else None
    last = None
    try:
        while True:
            try:
                result = inspect_run(
                    args.source,
                    root=args.root,
                    receipts=receipts,
                    gate=args.gate,
                    expected=args.expected,
                    caches=caches,
                )
            except (ValueError, OSError, csv.Error) as exc:
                if args.watch is None:
                    print(str(exc), file=sys.stderr)
                    return 2
                result = {"error": str(exc)}
            if result != last:
                print(json.dumps(result, sort_keys=True, indent=2 if args.watch is None else None), flush=True)
                last = result
            if args.watch is None:
                return 0
            time.sleep(args.watch)
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
