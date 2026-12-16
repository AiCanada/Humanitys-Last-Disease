"""Check a saved BayeshERG reference report against the attached readings and candidate files."""

from __future__ import annotations

import hashlib
import json
import math
import re
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease import ligand_safety
from rfproteina.disease.ligand_inputs import read_regular

ARCHIVE = "bayesherg.json"
_RELEASE = "https://github.com/GIST-CSBL/BayeshERG/tree/25e9466499905a952f9d41cc6bc6886c3f247acb"
# The original Windows report hashes the two source files before LF normalization.
_CRLF = {
    "main.py": "d02b320e16a503416b0ebd6ae0befb0e2d8595326fb96c959b0337ffdba0e80a",
    "model/BayeshERG_model.py": "8e78ac612b1348b98de96263108c89c32b2dcf5c2413427970368b58e5f7f779",
}
_UNITS = {"herg_prob": "probability", "aleatoric": "probability_squared", "epistemic": "probability_squared"}
_PROVIDER = {
    "method": ligand_safety.BAYESHERG_METHOD,
    "device": "cpu",
    "samples_per_prediction": 30,
    "weights_sha256": ligand_safety._BAYESHERG_WEIGHTS_SHA256,
}


def _unique(pairs: list) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate key")
    return result


def _fraction(value: object) -> bool:
    return type(value) in (int, float) and 0 <= value <= 1


def _digest(value: object) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _sha(value: object) -> bool:
    return isinstance(value, str) and re.fullmatch("[a-f0-9]{64}", value) is not None


def _values(record: Mapping, example: str | None) -> dict[str, dict]:
    from rfproteina.disease.screen_inventory import ATTACHMENT

    rows = record.get("observations")
    if (record.get("method") != "bayesherg" or record.get("status") != "recorded"
            or not isinstance(rows, list) or not 0 < len(rows) <= 512):
        return {}
    counts = {"metric_cells": 0, "sample_observations": 0, "omitted_observations": 0,
              "attached_observations": len(rows)}
    if any(type(record.get(k)) is not int or record[k] != v for k, v in counts.items()):
        return {}
    values = {}
    for row in rows:
        if not isinstance(row, dict) or row.keys() != {"candidate_id", "endpoint", "source", "unit", "value"}:
            return {}
        name, endpoint = row["candidate_id"], row["endpoint"]
        if (not isinstance(name, str) or not name.strip() or (example is not None and name != example)
                or row["source"] != ATTACHMENT or not isinstance(endpoint, str) or endpoint not in _UNITS
                or row["unit"] != _UNITS[endpoint] or not _fraction(row["value"])
                or endpoint in values.setdefault(name, {})):
            return {}
        values[name][endpoint] = row["value"]
    for readings in values.values():
        if readings.keys() != _UNITS.keys():
            return {}
        p = readings["herg_prob"]
        if not math.isclose(readings["aleatoric"] + readings["epistemic"], p * (1 - p),
                            rel_tol=1e-5, abs_tol=2e-7 * p):
            return {}
    return values


def _verify(directory: Path, record: dict, example: str | None) -> dict:
    from rfproteina.disease.screen_inventory import _MAX_RECORD, ATTACHMENT
    from rfproteina.disease.validation_checks import _candidates, _inventory

    values = _values(record, example)
    if not values:
        raise ValueError("incomplete measurements")
    data = read_regular(directory / ARCHIVE, _MAX_RECORD, "report", ValueError)
    archive = json.loads(data, object_pairs_hook=_unique)
    result = archive["result"]
    if (archive.get("method") != "bayesherg-live" or archive.get("device") != "CPU, CUDA hidden"
            or result.get("release") != _RELEASE or result.get("model_weights_sha256") != _PROVIDER["weights_sha256"]
            or result.get("source_sha256") not in (_CRLF, ligand_safety._BAYESHERG_SOURCE_SHA256)
            or type(result.get("samples_per_prediction")) is not int or result["samples_per_prediction"] != 30
            or result.get("seeds") != "upstream stochastic default"):
        raise ValueError("unverified producer")
    structures = {}
    for candidate in _candidates(_inventory(directory)):
        name = candidate.example_id
        if name not in values:
            continue
        path, = candidate.files
        if name in structures or path.resolve() != path or not path.name.endswith("_generated.cif"):
            raise ValueError("ambiguous structure")
        content = read_regular(path, _MAX_RECORD, "structure", ValueError)
        if not content.strip():
            raise ValueError("empty structure")
        structures[name] = hashlib.sha256(content).hexdigest()
        reference = result["reference_compounds"][name]
        reading = result["observations"][name]
        if (not isinstance(reference, str) or not reference.strip()
                or reading.keys() != {"method", "herg_prob", "uncertainty_variances"}
                or reading["method"] != _PROVIDER["method"]
                or reading["uncertainty_variances"].keys() != {"aleatoric", "epistemic"}):
            raise ValueError("missing reference measurement")
        original = {"herg_prob": reading["herg_prob"], **reading["uncertainty_variances"]}
        if not all(_fraction(v) for v in original.values()) or original != values[name]:
            raise ValueError("reference mismatch")
    if structures.keys() != values.keys():
        raise ValueError("missing structure")
    source = hashlib.sha256(data).hexdigest()
    # Check the original types and both hashes before accepting the normalized inventory rows.
    raw = read_regular(directory / ATTACHMENT, _MAX_RECORD, "attachment", ValueError)
    attached = json.loads(raw, object_pairs_hook=_unique)["bayesherg"]
    selected = [row for row in attached if example is None or row["candidate_id"] == example]
    for row, observation in zip(selected, record["observations"], strict=True):
        expected = {k: v for k, v in observation.items() if k != "source"}
        expected.update(source_sha256=source, structure_sha256=structures[observation["candidate_id"]])
        if not _fraction(row["value"]) or row != expected:
            raise ValueError("attachment mismatch")
    return {"provider": dict(_PROVIDER), "source_sha256": source, "structure_sha256": structures}


def review(directory: Path, record: dict, example: str | None) -> dict:
    """Keep mismatches visible for manual review without promoting a generic attachment to a prediction."""
    try:
        proof = _verify(directory, record, example)
        return {**proof, "review_sha256": _digest({**record, **proof})}
    except (OSError, ValueError, KeyError, TypeError, AttributeError, RuntimeError, OverflowError):
        return {"export_blocker": "Check the BayeshERG reference report, structures and all three attached readings."}


def readings(record: Mapping, example: str | None) -> dict[str, dict]:
    """Replay only complete receipts from the saved reference reader."""
    if record.keys() != {"method", "status", "metric_cells", "sample_observations", "attached_observations",
                         "omitted_observations", "observations", "provider", "source_sha256",
                         "structure_sha256", "review_sha256"}:
        return {}
    structures = record["structure_sha256"]
    if (record["provider"] != _PROVIDER or type(record["provider"]["samples_per_prediction"]) is not int
            or not _sha(record["source_sha256"]) or not isinstance(structures, dict)
            or not all(_sha(digest) for digest in structures.values())):
        return {}
    values = _values(record, example)
    if not values or structures.keys() != values.keys():
        return {}
    fields = {k: v for k, v in record.items() if k != "review_sha256"}
    return values if _digest(fields) == record["review_sha256"] else {}
