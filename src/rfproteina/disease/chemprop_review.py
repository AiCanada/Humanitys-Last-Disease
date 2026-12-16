"""Check the two saved Chemprop BSEP reference similarities without making predictions."""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease.ligand_inputs import read_regular

ARCHIVE = "chemprop_bsep_reference.json"
ENDPOINT = "chemprop_bsep_similarity"
LIMIT = 0.4
# The verified reference snapshot identifies the fit, source subset and both drawings.
# Row 45291 has a saved similarity only. It has no archived prediction flag.
_ARCHIVE_SHA = "793cff33a3e4152c202ba938b36e5d499f4c78a51a467fe117d4f2c1f31fe5cf"
_ATTACHMENT_SHA = "077479ac0dec72697c147d96e08d4a60e41c7e4c28b9ab6d8e7f5b25ef8734ba"
_CONTROLS = {
    "reference_45291": (0.8113207547169812, "48b58e1989b77ae8106ddf41d856b444f956046b7f97e12440365f9a348ae966"),
    "med_02": (0.3492, "75651a537a646d6feec09d572c6295462e5c5224abea1ad9daed67f0246ecfd5"),
}


def _sha(path: Path) -> str:
    if path.absolute() != path.resolve():
        raise ValueError("linked reference")
    return hashlib.sha256(read_regular(path, 1024 * 1024, "reference", ValueError)).hexdigest()


def readings(report: Mapping, example: str | None) -> dict[str, float]:
    """Require the original scope and matching saved values even when replaying a receipt."""
    from rfproteina.disease.screen_inventory import ATTACHMENT

    if example is not None and example not in _CONTROLS:
        return {}
    names = list(_CONTROLS) if example is None else [example]
    counts = {"metric_cells": 0, "sample_observations": 0, "attached_observations": len(names),
              "omitted_observations": 0}
    if (report.keys() != counts.keys() | {"method", "status", "observations", "chemprop_bsep"}
            or report["method"] != "bindingdb_chemprop" or report["status"] != "recorded"
            or any(type(report[k]) is not int or report[k] != n for k, n in counts.items())):
        return {}
    proof = {"archive_sha256": _ARCHIVE_SHA, "scope": example,
             "structure_sha256": {name: _CONTROLS[name][1] for name in names}}
    rows = report["observations"]
    if report["chemprop_bsep"] != proof or not isinstance(rows, list) or len(rows) != len(names):
        return {}
    values = {}
    for row, name in zip(rows, names, strict=True):
        if not isinstance(row, dict) or type(row.get("value")) is not float or row != {
            "candidate_id": name, "endpoint": "Chemprop BSEP nearest training similarity",
            "unit": "count Tanimoto", "value": _CONTROLS[name][0], "source": ATTACHMENT,
        }:
            return {}
        values[name] = row["value"]
    return values


def review(directory: Path, record: dict, example: str | None) -> dict:
    """Opt in only through the pinned reference archive, never an ordinary ligand nomination."""
    from rfproteina.disease.screen_inventory import ATTACHMENT
    from rfproteina.disease.validation_checks import _candidates, _inventory

    try:
        if _sha(directory / ARCHIVE) != _ARCHIVE_SHA or _sha(directory / ATTACHMENT) != _ATTACHMENT_SHA:
            raise ValueError("different reference")
        hashes = {}
        for candidate in _candidates(_inventory(directory)):
            name = candidate.example_id
            if example is not None and name != example:
                continue
            path, = candidate.files
            if name in hashes or name not in _CONTROLS or path.name != f"{name}_generated.cif":
                raise ValueError("ambiguous reference")
            hashes[name] = _sha(path)
        proof = {"chemprop_bsep": {"archive_sha256": _ARCHIVE_SHA, "scope": example, "structure_sha256": hashes}}
        if readings({**record, **proof}, example):
            return proof
    except (OSError, ValueError, TypeError, RuntimeError):
        pass
    return {"export_blocker": "Check the Chemprop BSEP reference archive, saved similarities and drawings."}
