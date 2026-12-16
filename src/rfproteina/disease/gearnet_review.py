"""Review class and architecture agreement on the fixed public GearNet controls."""

from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease import reference_panel

ARCHIVE = "gearnet_references.json"
ENDPOINT = "gearnet_class_architecture"
# Includes checkpoint, mapping, reference list, 3NIR numbering proof, observed rows and input digests.
_INDEX_SHA = "7a3f5bf34ab93766d3f2fc786424c993db685d48ffee50673ec2e97b26e87418"


def _labels(row: Mapping) -> tuple[str, str]:
    broad, architecture = row.get("C"), row.get("A")
    if (not isinstance(broad, str) or not isinstance(architecture, str)
            or not re.fullmatch(r"[0-9]+\.[0-9]+", architecture) or architecture.partition(".")[0] != broad):
        raise ValueError("Missing or inconsistent CATH labels")
    return broad, architecture


def _compare(row: dict) -> tuple[bool, str]:
    result = row["reported"]
    if (result.get("reported_levels_consistent") is not True or result.get("annotator") != "proteina_classifier"
            or result.get("method") != "proteina_classifier" or result.get("classifier_blocker")
            or result.get("classifier_level_blockers") != {"T": "classifier_label_count_mismatch"}
            or result.get("T") is not None or result.get("H") is not None):
        raise ValueError("Unverified GearNet release or label levels")
    actual = _labels(result)
    expected = _labels(row["reference"])
    reason = (
        f"GearNet reference check only. Class {actual[0]}, architecture {actual[1]}. "
        f"Expected class {expected[0]}, architecture {expected[1]}. Both must match. "
        "Topology untested because the label count differs from the model output count."
    )
    return actual == expected, reason


def _observation(output: dict) -> tuple[str, int]:
    return f"GearNet class {output['C']}, architecture {output['A']}. Resolved alpha carbons", output["resolved_ca"]


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool, str]]:
    """Check the selected observations again before accepting a saved decision."""
    try:
        rows = reference_panel.checked_rows(
            report, example, method="gearnet", proof_key="gearnet_reference",
            index_sha=_INDEX_SHA, observation=_observation,
        )
        return {name: _compare(row) for name, row in rows.items()}
    except (AttributeError, KeyError, TypeError, ValueError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key="gearnet_reference",
        index_sha=_INDEX_SHA, readings=readings,
        blocker="Check the complete GearNet reference panel, files and saved labels.",
    )
