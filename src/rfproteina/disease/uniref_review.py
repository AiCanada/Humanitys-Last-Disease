"""Retain the original UniRef50 membership flags for two archived public records."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

from . import reference_panel

ARCHIVE = "uniref_references.json"
ENDPOINT = "uniref50_other_members"
_PROOF = "uniref_reference"
# Both source bundles, structures, accession mappings, observations and native lookup results.
_INDEX_SHA = "58a34a907ddf21b883df48ddf935c4eb46ee88dcf6f97ec3cc7b7a70db774daa"


def _observation(reported: dict) -> tuple[str, int]:
    from . import target_liability as target

    members = reported["members"]
    native = reported["native"]
    count = native["measurement"]
    if (not isinstance(members, list) or not 0 < len(members) < target._MEMBER_LIMIT
            or len(set(members)) != len(members) or reported["accession"] not in members
            or type(count) is not int or count != len(members) - 1
            or native["cluster"] != reported["cluster"] or native["method"] != target._UNIREF_METHOD
            or native["units"] != target._UNIREF_UNITS
            or native["state"] != ("hit" if count else "untested")
            or native["blocker"] != (None if count else "cluster_singleton_not_evidence")
            or not isinstance(native["paralogs"], list) or len(native["paralogs"]) != count):
        raise ValueError("Inconsistent UniRef50 membership record")
    return "Other reviewed human members in UniRef50", count


def readings(report: Mapping, example: str | None) -> dict[str, str]:
    """A singleton leaves the original check untested. Neither result judges the structure."""
    try:
        rows = reference_panel.checked_rows(
            report, example, method="uniref", proof_key=_PROOF, index_sha=_INDEX_SHA,
            observation=_observation, unit="members",
        )
        results = {}
        for name, row in rows.items():
            data = row["reported"]
            count = data["native"]["measurement"]
            detail = (
                "Original hit indicates shared membership only." if count
                else "Original check untested. Related proteins can belong to other clusters."
            )
            results[name] = (
                f"Measurement only. Chain {data['chain']}, {data['accession']}. "
                f"{data['cluster']} returned {count} other reviewed human members. {detail}"
            )
        return results
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key=_PROOF, index_sha=_INDEX_SHA,
        readings=readings, blocker="Check the saved UniRef50 source records, structures and accession mappings.",
        companions=(("evidence/{}.json", "evidence_sha256"),),
    )
