"""Persist the intended outputs independently of completed designs or metrics."""

from __future__ import annotations

import json
import logging
import os
import stat
from pathlib import Path, PureWindowsPath
from uuid import uuid4

PLAN_FILENAME = "generation_plan.json"


def _distinct_fields(pairs: list[tuple[str, object]]) -> dict[str, object]:
    record = dict(pairs)
    if len(record) != len(pairs):
        raise ValueError("Duplicate field in generation plan")
    return record


def _reject_constant(value: str) -> None:
    raise ValueError(f"Invalid JSON constant {value}")


def _validate_counts(input_examples: int, replicates_per_example: int) -> None:
    if type(input_examples) is not int or input_examples < 0:
        raise ValueError("Input example count must be a nonnegative integer.")
    if type(replicates_per_example) is not int or replicates_per_example < 1:
        raise ValueError("Replicates per example must be a positive integer.")


def _output_roster(outputs: object, requested: int | None) -> frozenset[str]:
    if not isinstance(outputs, list) or len(outputs) != requested:
        raise ValueError(f"Invalid expected_outputs count in {PLAN_FILENAME}.")
    for key in outputs:
        if not isinstance(key, str):
            raise ValueError(f"Invalid output key in {PLAN_FILENAME}.")
        design_id, _, filename = key.partition("/")
        if (
            design_id in {"", ".", ".."}
            or "\\" in design_id
            or PureWindowsPath(design_id).drive
            or any(ord(char) < 32 for char in design_id)
            or filename != f"{design_id}_generated"
        ):
            raise ValueError(f"Invalid output key in {PLAN_FILENAME}.")
    roster = frozenset(outputs)
    if len({key.casefold() for key in outputs}) != requested:
        raise ValueError(f"Duplicate output keys in {PLAN_FILENAME}.")
    return roster


def read_generation_plan(directory: Path) -> tuple[int | None, frozenset[str] | None]:
    """Read the global count and, when available, its canonical output keys."""
    path = directory / PLAN_FILENAME
    try:
        metadata = path.stat()
    except FileNotFoundError:
        return None, None
    if not stat.S_ISREG(metadata.st_mode):
        raise ValueError(f"{PLAN_FILENAME} must be a regular file.")
    try:
        with path.open(encoding="utf-8-sig") as handle:
            record = json.load(handle, object_pairs_hook=_distinct_fields, parse_constant=_reject_constant)
    except (UnicodeError, ValueError, RecursionError) as exc:
        raise ValueError(f"Invalid JSON in {PLAN_FILENAME}.") from exc
    current = path.stat()
    if not os.path.samestat(metadata, current) or (metadata.st_size, metadata.st_mtime_ns) != (
        current.st_size,
        current.st_mtime_ns,
    ):
        raise ValueError(f"{PLAN_FILENAME} changed while it was being read.")
    if (
        not isinstance(record, dict)
        or type(record.get("schema_version")) is not int
        or record["schema_version"] != 1
        or "requested_designs" not in record
    ):
        raise ValueError(f"Unrecognized {PLAN_FILENAME} format.")
    requested = record["requested_designs"]
    if requested is not None and (type(requested) is not int or requested < 0):
        raise ValueError(f"Invalid requested_designs in {PLAN_FILENAME}.")
    if "input_examples" in record or "replicates_per_example" in record:
        inputs = record.get("input_examples")
        replicates = record.get("replicates_per_example")
        _validate_counts(inputs, replicates)
        if requested != inputs * replicates:
            raise ValueError(f"Conflicting requested_designs and input counts in {PLAN_FILENAME}.")
    roster = _output_roster(record["expected_outputs"], requested) if "expected_outputs" in record else None
    return requested, roster


def read_requested_designs(directory: Path) -> int | None:
    requested, _ = read_generation_plan(directory)
    return requested


def write_generation_plan(
    directory: Path, input_examples: int, replicates_per_example: int, *, expected_outputs: list[str] | None = None
) -> None:
    """Publish the whole request, including samples handled by other workers or earlier attempts."""
    _validate_counts(input_examples, replicates_per_example)
    record: dict[str, object] = {
        "schema_version": 1,
        "input_examples": input_examples,
        "replicates_per_example": replicates_per_example,
        "requested_designs": input_examples * replicates_per_example,
    }
    if expected_outputs is not None:
        try:
            _output_roster(expected_outputs, input_examples * replicates_per_example)
        except ValueError as exc:
            # Inputs may have colliding or nonportable names. Preserve their denominator.
            logging.getLogger(__name__).warning("Recording count-only generation plan. %s", exc)
        else:
            record["expected_outputs"] = expected_outputs
    directory.mkdir(parents=True, exist_ok=True)
    destination = directory / PLAN_FILENAME
    temporary = destination.with_name(f".{PLAN_FILENAME}.{uuid4().hex}.tmp")
    handle = temporary.open("x", encoding="utf-8")
    try:
        with handle:
            json.dump(record, handle, indent=2)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)
