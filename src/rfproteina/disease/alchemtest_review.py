"""Review two pinned AlchemTest reference cases without applying a rule to other TI results."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

from rfproteina.disease.ligand_inputs import read_regular

ARCHIVE = "alchemtest.json"
REVISION = "47d29ce55590453d750735ad1f75e34a7a588ed9"
ENDPOINT = "alchemtest_hydration_overlap"
_STAGES = ("Coulomb", "VDW")
_FIELDS = ("delta_g_final_minus_initial", "standard_error")


@dataclass(frozen=True)
class Reference:
    inchikey: str
    structure_sha256: str
    stages_sha256: str
    center: Decimal
    radius: Decimal


# Experimental ranges from alchemtest/gmx/<name>/descr.rst at REVISION.
# Only the two reviewed files and their complete 2.5.0 stage records qualify.
# The stage hash covers both native reports, including the window counts, time
# cuts, input Parquet digests, units, temperature and direction. No verdict is stored.
REFERENCES = {
    "benzene": Reference(
        "UHOVQNZJYSORNB-UHFFFAOYSA-N",
        "95c48d62ac99f94711cd5a7cc5bbc9e5d213149fdf7852e64e86c29a0971db1c",
        "e8c6a2d991000737bb2ac507225f492da26b7815c5d241d0686b520fb3d81636",
        Decimal("-0.90"), Decimal("0.20"),
    ),
    "ethanol": Reference(
        "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
        "f253961a324f4e7db971cdc2c38fc04a2a1eff42129d8358dacff46ed1fa93af",
        "8341aeeb12f5afba62b4ee15c4ff90ce138625d2714dc506344ab6d434245b15",
        Decimal("-5.00"), Decimal("0.60"),
    ),
}


def _digest(value: object) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _unique(pairs: list) -> dict:
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate benchmark field")
    return obj


def compare(stages: Mapping, ref: Reference) -> tuple[Decimal, Decimal, Decimal, Decimal, bool | None]:
    """Reverse the two-stage path and add the endpoints of the permitted intervals."""
    center = -sum(Decimal(str(stages[k][_FIELDS[0]])) for k in _STAGES)
    width = sum(Decimal(str(stages[k][_FIELDS[1]])) for k in _STAGES)
    lo, hi = center - width, center + width
    left, right = ref.center - ref.radius, ref.center + ref.radius
    overlap = min(hi, right) - max(lo, left)
    return lo, hi, left, right, None if overlap == 0 else overlap > 0


def _validate(record: Mapping, example: str | None) -> dict:
    from rfproteina.disease.screen_inventory import ATTACHMENT

    samples = record["alchemtest"]
    rows = record["observations"]
    counts = {"sample_observations": 0, "metric_cells": 0, "attached_observations": len(rows),
              "omitted_observations": 0}
    if (record.keys() != {"method", "status", "alchemtest", "observations", *counts}
            or record["method"] != "alchemlyb" or record["status"] != "recorded"
            or any(type(record[k]) is not int or record[k] != v for k, v in counts.items())
            or not isinstance(rows, list) or not isinstance(samples, dict) or not samples
            or not samples.keys() <= REFERENCES.keys() or (example is not None and samples.keys() != {example})):
        return {}
    expected = {}
    for name, proof in samples.items():
        ref = REFERENCES[name]
        stages = proof["stages"]
        if (proof.keys() != {"structure_sha256", "stages"} or proof["structure_sha256"] != ref.structure_sha256
                or _digest(stages) != ref.stages_sha256):
            return {}
        for leg in _STAGES:
            for field in _FIELDS:
                expected[name, f"{leg} {field}"] = stages[leg][field]
    missing = object()
    for row in rows:
        if (row.keys() != {"candidate_id", "endpoint", "source", "value", "unit"}
                or row["source"] != ATTACHMENT or row["unit"] != "kcal/mol"
                or type(row["value"]) not in (int, float)
                or expected.pop((row["candidate_id"], row["endpoint"]), missing) != row["value"]):
            return {}
    return {} if expected else samples


def readings(record: Mapping, example: str | None) -> dict:
    """Recheck both native records and all four observations on every history read."""
    try:
        return _validate(record, example)
    except (ValueError, TypeError, AttributeError, KeyError, OverflowError, RecursionError):
        return {}


def _review(directory: Path, record: dict, example: str | None) -> dict:
    from rfproteina.disease.screen_inventory import _MAX_RECORD, ATTACHMENT
    from rfproteina.disease.validation_checks import _candidates, _inventory

    def load(name: str) -> dict:
        data = read_regular(directory / name, _MAX_RECORD, "report", ValueError)
        return json.loads(data, object_pairs_hook=_unique)

    archive = load(ARCHIVE)
    if archive.keys() != {"revision", "benchmarks"} or archive["revision"] != REVISION:
        raise ValueError("Wrong dataset revision")
    items = archive["benchmarks"]
    if not isinstance(items, dict) or not items.keys() <= REFERENCES.keys():
        raise ValueError("Unknown benchmark")
    raw = load(ATTACHMENT)["alchemlyb"]
    selected = [row for row in raw if example is None or row["candidate_id"] == example]
    for row, observed in zip(selected, record["observations"], strict=True):
        if type(row["value"]) not in (float, int) or observed != {**row, "source": ATTACHMENT} or "source" in row:
            raise ValueError("Observation mismatch")
    proofs = {}
    for c in _candidates(_inventory(directory)):
        name = c.example_id
        if name not in items or (example is not None and name != example):
            continue
        entry = items[name]
        path, = c.files
        if (name in proofs or path.resolve() != path or not path.name.endswith("_generated.cif")
                or entry.keys() != {"inchikey", "structure_sha256", "stages"}
                or entry["inchikey"] != REFERENCES[name].inchikey):
            raise ValueError("Ambiguous benchmark")
        data = read_regular(path, _MAX_RECORD, "structure", ValueError)
        if hashlib.sha256(data).hexdigest() != entry["structure_sha256"]:
            raise ValueError("Changed benchmark structure")
        proofs[name] = {"structure_sha256": entry["structure_sha256"], "stages": entry["stages"]}
    if (example is None and items.keys() != proofs.keys()) or not readings({**record, "alchemtest": proofs}, example):
        raise ValueError("Incomplete or inconsistent benchmark")
    return {"alchemtest": proofs}


def review(directory: Path, record: dict, example: str | None) -> dict:
    try:
        return _review(directory, record, example)
    except (OSError, ValueError, TypeError, AttributeError, KeyError, OverflowError, RuntimeError):
        return {"export_blocker": "Review the AlchemTest structure, both stage records and all four measurements."}
