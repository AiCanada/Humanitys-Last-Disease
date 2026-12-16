"""Review the two public HPA group comparisons separately from a run's fold limit."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease.ligand_inputs import read_regular

ARCHIVE = "plasma_fold_hpa.json"
ENDPOINT = "hpa_differential_abundance"
# Each digest covers the cohort, control, table hashes and all rows in that view.
# Only the two reference files carry verified chain-to-accession mappings.
_SCOPES = {
    None: "3214d065627e692a14d03d2a728663303ad5828cc4fbf92e95dda014e609f04e",
    "1N8Z": "683baac9d1ac84d9035227fc4e29f7b292c986794e3e5c8b775f4f5b0df07774",
    "1YCR": "ea612f53e5b56336a2e2cdcb49ba2bf981ab3941a1a5d9d975c88dae491e547d",
}


def _digest(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def _unique(pairs: list) -> dict:
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate reference key")
    return obj


def _read(path: Path) -> bytes:
    if path.resolve() != path.absolute():
        raise ValueError("Linked reference")
    return read_regular(path, 2 * 1024 * 1024, "reference", ValueError)


def _flag(fold: float, adjusted_p: float) -> bool:
    """HPA Disease Atlas differential abundance flag, using the original log2 scale."""
    if not math.isfinite(fold) or not 0 <= adjusted_p <= 1:
        raise ValueError("Invalid differential abundance data")
    return abs(fold) > 0.5 and adjusted_p < 0.05


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool, str]]:
    """Recheck both readings against the selected public record on every replay."""
    from rfproteina.disease.screen_inventory import ATTACHMENT

    try:
        panel = report["hpa_comparison"]
        if _digest(panel) != _SCOPES[example]:
            return {}
        rows = panel["rows"]
        count = len(rows) * 2
        counts = {"attached_observations": count, "sample_observations": 0,
                  "metric_cells": 0, "omitted_observations": 0}
        if (report.keys() != counts.keys() | {"method", "status", "observations", "hpa_comparison"}
                or report["method"] != "plasma_fold" or report["status"] != "recorded"
                or any(type(report[k]) is not int or report[k] != v for k, v in counts.items())):
            return {}
        expected = []
        results = {}
        for name, row in sorted(rows.items()):
            fold, adj = float(row["logFC"]), float(row["adjusted_p"])
            flagged = _flag(fold, adj)
            for label, value, unit in (("HPA log2 fold change", fold, "log2"),
                                       ("HPA adjusted p-value", adj, "probability")):
                expected.append({"candidate_id": name, "endpoint": label, "value": value,
                                 "unit": unit, "source": ATTACHMENT})
            state = "flagged" if flagged else "unflagged"
            reason = (
                f"HPA group comparison only. {panel['disease']} versus healthy controls. "
                f"{row['gene']} ({row['accession']}, chain {row['chain']}) was {state}. "
                f"Log2 fold change {row['logFC']}, adjusted p {row['adjusted_p']}. "
                "The flag requires absolute log2 change above 0.5 and adjusted p below 0.05."
            )
            results[name] = flagged, reason
        if report["observations"] != expected or any(type(o["value"]) is not float for o in report["observations"]):
            return {}
        return results
    except (AttributeError, KeyError, TypeError, ValueError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    """Verify the complete source pair before narrowing to the requested reference."""
    from rfproteina.disease.screen_inventory import ATTACHMENT
    from rfproteina.disease.validation_checks import _candidates, _inventory

    try:
        panel = json.loads(_read(directory / ARCHIVE), object_pairs_hook=_unique)
        if (_digest(panel) != _SCOPES[None]
                or hashlib.sha256(_read(directory / ATTACHMENT)).hexdigest() != panel["observations_sha256"]
                or hashlib.sha256(_read(directory / "plasma_fold.tsv")).hexdigest() != panel["table_sha256"]):
            raise ValueError("Changed HPA evidence")
        rows = panel["rows"]
        seen = set()
        for candidate in _candidates(_inventory(directory)):
            name = candidate.example_id
            path, = candidate.files
            if (name in seen or name not in rows or path.name != f"{name}_generated.cif"
                    or hashlib.sha256(_read(path)).hexdigest() != rows[name]["input_sha256"]):
                raise ValueError("Incorrect reference")
            seen.add(name)
        if seen != rows.keys():
            raise ValueError("Missing reference")
        if example is not None:
            panel["rows"] = {example: rows[example]}
        proof = {"hpa_comparison": panel}
        if readings({**record, **proof}, example):
            return proof
    except (OSError, ValueError, KeyError, AttributeError, TypeError, RuntimeError, OverflowError):
        pass
    return {"export_blocker": "Check the HPA study, control group, reference files and saved measurements."}
