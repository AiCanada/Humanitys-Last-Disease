"""Review the saved target-side surface for two public A/B regression controls."""

from __future__ import annotations

import math
from collections.abc import Mapping
from pathlib import Path

from . import reference_panel

ARCHIVE = "contact_surface_references.json"
ENDPOINT = "contact_surface_ab"
_PROOF = "contact_surface_reference"
# Includes both model files, original-format comparisons, method digests and the attached areas.
_INDEX_SHA = "7ecb51cb2bb938c92487752bc8458dd0240eeb6e10455e2066587d64fb5a6659"


def _observation(reported: dict) -> tuple[str, float]:
    raw, area = reported["raw"], reported["contact_ms"]
    if (reported["selected_chain"] != "A" or reported["measured_chain"] != "B"
            or reported["formats_agree"] is not True
            or type(reported["atoms"]) is not int or reported["atoms"] <= 0
            or any(type(v) not in (int, float) or not math.isfinite(v) or v < 0 for v in (area, raw))
            or float(f"{raw:.4f}") != area or (raw == 0) != (area == 0)):
        raise ValueError("Invalid target-side area")
    return "Contact surface on B facing A", area


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool | None, str]]:
    """Keep this comparison separate from buried area and whole-complex results."""
    try:
        rows = reference_panel.checked_rows(
            report, example, method="contact_surface", proof_key=_PROOF, index_sha=_INDEX_SHA,
            observation=_observation, unit="A^2",
        )
        results = {}
        for name, row in rows.items():
            data = row["reported"]
            if data["case"] != name:
                return {}
            area = data["contact_ms"]
            reason = f"Contact surface on B facing A in the archived model was {area:.4f} Å²."
            results[name] = None, "Measurement only. " + reason
        return results
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key=_PROOF, index_sha=_INDEX_SHA,
        readings=readings, blocker="Check the two saved contact surfaces, chain labels and model files.",
        companions=(("evidence/{}.json", "evidence_sha256"),),
    )
