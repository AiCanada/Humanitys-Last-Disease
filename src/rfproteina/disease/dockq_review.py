"""The published 1A2K and 1EXB DockQ examples, scored only against the requested high band."""

from __future__ import annotations

import math
from collections.abc import Mapping
from pathlib import Path

from . import interactions, reference_panel

ARCHIVE = "dockq_references.json"
ENDPOINT = "dockq_high_band"
_PROOF = "dockq_reference"
# Hash of both example identities, their reports and the named global observations.
_INDEX_SHA = "8cb597f5f6e3db8520b4a7652b130a8d388f4572caac739863230522a2fc5689"
_HIGH = 0.80


def _observation(reported: dict) -> tuple[str, float]:
    score = reported["global_dockq"]
    if type(score) not in (int, float) or not 0 <= score <= 1:
        raise ValueError("Invalid global DockQ score")
    model, native = reported["mapping"].split(":")
    mapping = dict(zip(native, model, strict=True))
    if not model or len(set(model)) != len(mapping) or len(mapping) != len(native):
        raise ValueError("Ambiguous chain mapping")
    interfaces = reported["interfaces"]
    scores = []
    for pair, row in interfaces.items():
        if (len(pair) != 2 or pair[0] == pair[1] or pair[::-1] in interfaces
                or row["model"] != "".join(mapping[chain] for chain in pair)
                or type(row["score"]) not in (int, float) or not 0 <= row["score"] <= 1):
            raise ValueError("Invalid interface")
        scores.append(row["score"])
    # Each interface and the global score were independently printed to three decimals.
    if not scores or abs(math.fsum(scores) / len(scores) - score) > 0.001:
        raise ValueError("Inconsistent DockQ totals")
    return "GlobalDockQ", score


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool, str]]:
    """A saved sum, scalar or record from another panel cannot supply this decision."""
    try:
        rows = reference_panel.checked_rows(
            report, example, method="dockq", proof_key=_PROOF, index_sha=_INDEX_SHA,
            observation=_observation, unit="DockQ",
        )
        results = {}
        for name, row in rows.items():
            saved = row["reported"]
            score = saved["global_dockq"]
            band = interactions.dockq_quality(score)
            reason = (
                f"DockQ high band only. {name} GlobalDockQ {score:.3f} ({band}) over "
                f"{len(saved['interfaces'])} interfaces. Model to reference mapping {saved['mapping']}. "
                "At least 0.80 required for this archived comparison."
            )
            results[name] = score >= _HIGH, reason
        return results
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key=_PROOF, index_sha=_INDEX_SHA,
        readings=readings, blocker="Check the saved DockQ models, references, chain mappings and global scores.",
        companions=(("references/{}.pdb", "reference_sha256"), ("reports/{}.txt", "report_sha256")),
    )
