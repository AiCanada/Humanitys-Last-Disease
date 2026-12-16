"""Review the program's recorded clear and hit states for a fixed MMseqs2 regression panel."""

from __future__ import annotations

import math
from collections.abc import Mapping
from pathlib import Path

from . import reference_panel

ARCHIVE = "mmseqs_references.json"
ENDPOINT = "mmseqs_reference_match"
_PROOF = "mmseqs_reference"
# Covers both inputs, the individual and joint completion receipts, full tables and displayed values.
_INDEX_SHA = "874eb3c01276cafd234a5161b79c6790060a8f32c3f0e81a5b57cdded5e0a640"


def _observation(reported: dict) -> tuple[str, float]:
    native = reported["native"]
    count, length = reported["table_rows"], reported["positions"]
    value = native["measurement"]
    if (reported["completed"] is not True or reported["chain"] != "A"
            or type(length) is not int or length <= 0 or type(count) is not int or count < 0
            or native["blocker"] is not None or native["skipped_on_target"] is not False
            or type(value) not in (int, float) or not 0 <= value <= 1):
        raise ValueError("Incomplete MMseqs2 result")
    fields = {"state", "measurement", "blocker", "off_target", "skipped_on_target"}
    if native["state"] == "clear":
        if native.keys() != fields or native["off_target"] is not None or value != 0:
            raise ValueError("Inconsistent clear result")
    elif native["state"] == "hit":
        scores = {"identity", "coverage", "evalue", "bits"}
        if (not count or native.keys() != fields | scores
                or not isinstance(native["off_target"], str) or not native["off_target"].strip()
                or any(type(native[k]) not in (int, float) or not math.isfinite(native[k]) for k in scores)
                or native["identity"] != value or not 0 < value <= 1
                or not 0 < native["coverage"] <= 1 or native["evalue"] < 0):
            raise ValueError("Inconsistent match result")
    else:
        raise ValueError("Missing MMseqs2 verdict")
    return "Highest scoring qualifying match identity", value


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool, str]]:
    """Use the saved native verdict. A standalone zero cannot prove completion."""
    try:
        rows = reference_panel.checked_rows(
            report, example, method="mmseqs", proof_key=_PROOF, index_sha=_INDEX_SHA,
            observation=_observation, unit="fraction",
        )
        results = {}
        for name, row in rows.items():
            data = row["reported"]
            if data["case"] != name:
                return {}
            native = data["native"]
            clear = native["state"] == "clear"
            reason = f"Archived MMseqs2 search completed for chain A. Rows returned {data['table_rows']}. "
            if clear:
                reason += "No qualifying match in the saved reference."
            else:
                reason += (
                    f"Qualifying match {native['off_target']} with {native['identity']:.1%} identity, "
                    f"{native['coverage']:.1%} minimum coverage and E-value {native['evalue']:g}."
                )
            results[name] = clear, reason
        return results
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key=_PROOF, index_sha=_INDEX_SHA,
        readings=readings, blocker="Check the saved MMseqs2 inputs, completion receipts and alignment tables.",
        companions=(("evidence/{}.json", "evidence_sha256"),),
    )
