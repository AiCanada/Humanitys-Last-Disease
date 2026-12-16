"""Identity and scope checks for fixed structural benchmark archives."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable, Mapping
from pathlib import Path

from rfproteina.disease.ligand_inputs import read_regular


def digest(item: object) -> str:
    data = json.dumps(item, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(data.encode()).hexdigest()


def _unique(pairs: list) -> dict:
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate benchmark key")
    return obj


def _read(path: Path) -> bytes:
    if path.resolve() != path.absolute():
        raise ValueError("Linked reference file")
    return read_regular(path, 2 * 1024 * 1024, "reference", ValueError)


def checked_rows(
    report: Mapping, example: str | None, *, method: str, proof_key: str, index_sha: str,
    observation: Callable[[dict], tuple[str, int | float]], unit: str = "residues",
) -> dict[str, dict]:
    """Match the selected rows to an authenticated full index and their displayed observations."""
    from rfproteina.disease.screen_inventory import ATTACHMENT

    proof = report[proof_key]
    if proof.keys() != {"index", "rows"} or digest(proof["index"]) != index_sha:
        return {}
    entries, rows = proof["index"]["entries"], proof["rows"]
    names = set(entries) if example is None else {example}
    counts = {"sample_observations": 0, "metric_cells": 0, "attached_observations": len(names),
              "omitted_observations": 0}
    if (not names or rows.keys() != names or not names <= entries.keys()
            or report.keys() != counts.keys() | {"method", "status", "observations", proof_key}
            or report["method"] != method or report["status"] != "recorded"
            or any(type(report[k]) is not int or report[k] != v for k, v in counts.items())
            or not isinstance(report["observations"], list) or len(report["observations"]) != len(names)):
        return {}
    checked = {}
    for shown in report["observations"]:
        name = shown["candidate_id"]
        if name not in names or name in checked or digest(rows[name]) != entries[name]:
            return {}
        label, value = observation(rows[name]["reported"])
        if unit == "residues" and (type(value) is not int or value < 1):
            return {}
        if (type(value) not in (int, float) or type(shown["value"]) not in (float, int)
                or shown != {"candidate_id": name, "endpoint": label, "unit": unit,
                             "source": ATTACHMENT, "value": value}):
            return {}
        checked[name] = rows[name]
    return checked


def review(
    directory: Path, record: dict, example: str | None, *, archive: str, proof_key: str, index_sha: str,
    readings: Callable[[Mapping, str | None], dict], blocker: str, companions: tuple[tuple[str, str], ...] = (),
) -> dict:
    """Verify the entire panel before returning the selected evidence."""
    from rfproteina.disease.screen_inventory import ATTACHMENT
    from rfproteina.disease.validation_checks import _candidates, _inventory

    try:
        panel = json.loads(_read(directory / archive), object_pairs_hook=_unique)
        index, rows = panel["index"], panel["rows"]
        if (panel.keys() != {"index", "rows"} or digest(index) != index_sha
                or hashlib.sha256(_read(directory / ATTACHMENT)).hexdigest() != index["observations_sha256"]
                or {n: digest(row) for n, row in rows.items()} != index["entries"]):
            raise ValueError("Incomplete or changed reference evidence")
        seen = set()
        for candidate in _candidates(_inventory(directory)):
            name = candidate.example_id
            path, = candidate.files
            if (name in seen or name not in rows or path.name != f"{name}_generated.cif"
                    or hashlib.sha256(_read(path)).hexdigest() != rows[name]["input_sha256"]):
                raise ValueError("Incorrect input for reference")
            for pattern, field in companions:
                if hashlib.sha256(_read(directory / pattern.format(name))).hexdigest() != rows[name][field]:
                    raise ValueError("Changed reference or report")
            seen.add(name)
        if seen != rows.keys():
            raise ValueError("Missing input")
        selected = rows if example is None else {example: rows[example]}
        proof = {proof_key: {"index": index, "rows": selected}}
        if readings({**record, **proof}, example):
            return proof
    except (OSError, ValueError, KeyError, AttributeError, TypeError, RuntimeError, OverflowError):
        pass
    return {"export_blocker": blocker}
