"""Read the project's archived CATH topology comparisons, including unclassified records."""

from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease import reference_panel

ARCHIVE = "cath_s95_references.json"
ENDPOINT = "cath_s95_topology_agreement"
# The digest binds the archived scorer, request manifest, original labels and 24 file identities.
_INDEX_SHA = "0d3ae072262dd090c872b001fc96fab83a40dea3d295a03ab5ec57428a60c0a7"
_TOPOLOGY = re.compile(r"[0-9]+\.[0-9]+\.[0-9]+")


def _observation(output: dict) -> tuple[str, int]:
    label = output["T"] or "unclassified"
    return f"CATH S95 topology {label}. Recorded residue count", int(output["residues"])


def _compare(name: str, row: dict) -> tuple[bool | None, str]:
    """Replay the T column of score_cath_axis.py. Missing labels stay in the cohort."""
    requested = row["requested"]
    found = row["reported"]
    measured = found["T"]
    if (row["level"] != "T" or not _TOPOLOGY.fullmatch(requested)
            or found["example_id"] != name or found["file"] != f"{name}_generated.cif"):
        raise ValueError("Mismatched CATH request or file")
    prefix = f"CATH S95 v4.4.0 topology check only. Requested {requested}."
    if (found["blocker"] == "no_cath_hit" and row["score"] == "unmeasured"
            and all(found[k] == "" for k in "CATH")):
        return None, f"{prefix} No CATH hit. The archive has no measured topology."
    if (found["blocker"] or not _TOPOLOGY.fullmatch(measured) or found["type"] not in ("H", "T")
            or measured.rpartition(".")[0] != found["A"] or measured.partition(".")[0] != found["C"]
            or (found["type"] == "H" and found["H"].rpartition(".")[0] != measured)
            or (found["type"] == "T" and found["H"])):
        raise ValueError("Incomplete or inconsistent CATH labels")
    matches = requested == measured
    if row["score"] != ("yes" if matches else "no"):
        raise ValueError("Stored result disagrees with the requested topology comparison")
    outcome = "matches" if matches else "differs from"
    return matches, f"{prefix} The recorded topology {measured} {outcome} the request."


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool | None, str]]:
    try:
        rows = reference_panel.checked_rows(
            report, example, method="cath_s95", proof_key="cath_s95_reference",
            index_sha=_INDEX_SHA, observation=_observation,
        )
        return {name: _compare(name, row) for name, row in rows.items()}
    except (AttributeError, KeyError, TypeError, ValueError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key="cath_s95_reference",
        index_sha=_INDEX_SHA, readings=readings,
        blocker="Check the archived CATH requests, labels, observations and all 24 original files.",
    )
