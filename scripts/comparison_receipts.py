"""Publish one comparison result without losing evidence to a failed attempt."""

from __future__ import annotations

import json
import os
import tempfile
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import ModuleType


def _source_module(name: str) -> ModuleType:
    # Standalone oracle environments need these stdlib-only helpers without the
    # model package's environment setup and optional dependencies.
    source = Path(__file__).resolve().parents[1] / "src" / "rfproteina" / "disease" / f"{name}.py"
    spec = spec_from_file_location(name, source)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {name} for campaign receipts")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_receipts = _source_module("campaign_receipts")
_writer_lock = _source_module("screen_input_files").input_writer_lock
read_json = _receipts._read_receipt


def _status(record: dict) -> str:
    design_id = record.get("design_id") if isinstance(record, dict) else None
    if not isinstance(design_id, str) or not design_id.strip():
        raise ValueError("missing design identity")
    status = record.get("status")
    if status in ("reported", "failed", "untested"):
        if isinstance(record.get("protocol"), dict) and record["protocol"]:
            return status
        # Earlier ESMFold2 failures retained the design path and error, but no protocol.
        if (
            status == "failed"
            and "protocol" not in record
            and isinstance(record.get("design"), str)
            and record["design"]
            and isinstance(record.get("error"), str)
            and record["error"]
        ):
            return status
    probe_status = _receipts.legacy_probe_status(record)
    if probe_status is not None:
        return probe_status
    raise ValueError("unrecognized receipt status or protocol")


def _protocol(record: dict) -> dict | None:
    protocol = record.get("protocol")
    if protocol and protocol.get("msa") == "msa_server" and protocol.get("model") == "boltz2":
        # Older files included the cohort selection inside the measurement protocol.
        return {key: value for key, value in protocol.items() if key != "selection"}
    return protocol


def _same_identity(previous: dict, incoming: dict) -> bool:
    if previous["design_id"] != incoming["design_id"]:
        return False
    for key in ("method", "oracle"):
        if key in previous and previous[key] != incoming.get(key):
            return False
    if "design" in previous and "design" in incoming and previous["design"] != incoming["design"]:
        return False
    if "protocol" not in previous and "protocol" not in incoming:
        return previous.get("method") == incoming.get("method") and previous.get("design") == incoming.get("design")
    if _protocol(previous) == _protocol(incoming):
        return True
    # Only the old ESMFold2 failure format can be upgraded without a protocol.
    return (
        "protocol" not in previous
        and previous.get("status") == "failed"
        and incoming.get("method") == "esmfold2"
        and previous.get("design") == incoming.get("design")
    )


def write_json(path: Path, payload: dict) -> None:
    """Atomically update a receipt while serializing competing writers."""
    status = _status(payload)
    path.parent.mkdir(parents=True, exist_ok=True)

    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as stream:
            temporary = Path(stream.name)
            json.dump(payload, stream, indent=2, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        # Compare the stored JSON types, so e.g. true and 1 cannot identify the
        # same protocol. Validate the complete staged file before taking the lock.
        incoming = read_json(temporary, compare_numbers=True)
        with _writer_lock(path.parent / ".comparison-receipts.lock"):
            try:
                previous = read_json(path, compare_numbers=True)
                previous_status = _status(previous)
            except FileNotFoundError:
                pass
            except (ValueError, RecursionError) as error:
                raise ValueError(f"Cannot replace invalid receipt {path.name}: {error}") from error
            else:
                if not _same_identity(previous, incoming):
                    raise ValueError(f"Receipt identity or protocol differs for {path.name}")
                if previous_status == "reported" and status != "reported":
                    print(f"Preserved reported receipt {path.name} after {status} attempt.", flush=True)
                    return
            os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
