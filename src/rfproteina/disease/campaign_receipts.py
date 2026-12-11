"""Read the per-design JSON receipts from a comparison campaign."""

from __future__ import annotations

import json
import math
import os
import re
import stat
from collections import Counter
from collections.abc import Collection, Sequence
from decimal import Decimal, InvalidOperation
from pathlib import Path, PureWindowsPath

_RECORDED = ("reported", "failed", "untested")
_MAX_RECEIPT_BYTES = 2_000_000
_UNSAFE_FILENAME = re.compile(r'[<>"/\\|?*\x00-\x1f]')


def _unique_fields(pairs: list[tuple[str, object]]) -> dict[str, object]:
    record = dict(pairs)
    if len(record) != len(pairs):
        raise ValueError("Duplicate JSON field")
    return record


def _reject_constant(value: str) -> None:
    raise ValueError(f"Invalid JSON constant {value}")


def _finite_float(token: str) -> float:
    number = float(token)
    if not math.isfinite(number):
        raise ValueError("JSON number exceeds the supported finite range")
    return number


def _exact_decimal(token: str) -> tuple[str, Decimal, bool]:
    _finite_float(token)
    try:
        value = Decimal(token)
    except InvalidOperation as exc:
        raise ValueError("Invalid decimal in receipt") from exc
    return "decimal", value, value.is_signed()


def _exact_integer(token: str) -> tuple[str, int]:
    return "integer", int(token)


def parse_campaign_json(text: str, *, compare_numbers: bool = False) -> object:
    """Read strict JSON, optionally retaining exact, type-aware numbers for receipt equality."""
    # Tags are tuples, which cannot collide with JSON arrays or objects. They
    # keep integer 1 distinct from boolean true and decimal 1.0 at any depth.
    return json.loads(
        text,
        object_pairs_hook=_unique_fields,
        parse_constant=_reject_constant,
        parse_float=_exact_decimal if compare_numbers else _finite_float,
        parse_int=_exact_integer if compare_numbers else int,
    )


def legacy_probe_status(record: dict) -> str | None:
    """Read the historical CUDA probe's geometry receipt, which predates a status field."""
    if "status" in record or "protocol" in record or record.get("method") != "esmfold2_cuda_bf16_probe":
        return None
    geometry = record.get("geometry_status")
    if geometry == "measured":
        return "reported"
    if geometry == "untested":
        return "untested"
    return None


def _read_receipt(path: Path, *, compare_numbers: bool = False) -> object:
    """Read one bounded, regular JSON receipt. A missing file raises FileNotFoundError."""
    metadata = path.lstat()
    if not stat.S_ISREG(metadata.st_mode) or metadata.st_size > _MAX_RECEIPT_BYTES:
        raise ValueError("Expected a regular receipt file of at most 2 MB")
    with path.open("rb") as stream:
        data = stream.read(_MAX_RECEIPT_BYTES + 1)
    if len(data) > _MAX_RECEIPT_BYTES:
        raise ValueError("Receipt exceeds 2 MB")
    return parse_campaign_json(data.decode("utf-8-sig"), compare_numbers=compare_numbers)


def _receipt_status(directories: Sequence[Path], name: str, design_id: str, method: str) -> str:
    status = "missing"
    first_receipt = None
    try:
        for directory in directories:
            try:
                record = _read_receipt(directory / name, compare_numbers=True)
            except FileNotFoundError:
                continue
            if not isinstance(record, dict) or record.get("design_id") != design_id:
                return "invalid"
            declared = record["status"] if "status" in record else legacy_probe_status(record)
            protocol = record.get("protocol", {})
            if declared not in _RECORDED or not isinstance(protocol, dict):
                return "invalid"
            labels = [obj[key] for obj in (record, protocol) for key in ("method", "oracle") if key in obj]
            if any(label != method for label in labels):
                return "invalid"
            status = declared if labels else "unattributed"
            if len(directories) > 1:
                # The same status can describe different protocols or outputs.
                # Compare the full record, retaining the JSON types of all fields.
                if first_receipt is not None and record != first_receipt:
                    return "invalid"
                first_receipt = record
    except (OSError, ValueError, RecursionError):
        return "invalid"
    return status


def receipt_counts(design_ids: Collection[str], directory: Path | Sequence[Path], method: str) -> dict[str, int]:
    """Count each distinct manifest ID once over the named method's receipt directories.

    Historical workers replaced colons with underscores in filenames. Two IDs
    that map to the same portable filename cannot have independent receipts.
    Historical failures sometimes lack method labels, as do some successful
    records. An unlabelled receipt can establish neither method's coverage.
    """
    if not isinstance(method, str) or not method.strip():
        raise ValueError("A method name is required for receipt coverage")
    directories = (directory,) if isinstance(directory, Path) else tuple(dict.fromkeys(directory))
    if not directories:
        raise ValueError("At least one receipt directory is required")
    for source in directories:
        # An unavailable shard tells us nothing about its missing designs.
        # Reading the first entry also checks directory access on lazy iterators.
        with os.scandir(source) as entries:
            next(entries, None)
    counts = dict.fromkeys((*_RECORDED, "missing", "invalid", "unattributed"), 0)
    names = {design_id: design_id.replace(":", "_") + ".json" for design_id in set(design_ids)}
    aliases = Counter(name.casefold() for name in names.values())
    for design_id, name in names.items():
        if (
            not design_id.strip()
            or _UNSAFE_FILENAME.search(name)
            or PureWindowsPath(name).is_reserved()
            or aliases[name.casefold()] != 1
        ):
            status = "invalid"
        else:
            status = _receipt_status(directories, name, design_id, method)
        counts[status] += 1
    return counts
