"""Contact recovery on the first published interface of each of two fixed software examples."""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

from . import reference_panel

ARCHIVE = "fnat_references.json"
ENDPOINT = "fnat_first_interface"
_PROOF = "fnat_reference"
# Pins both complete lists in publication order, the models, reports and both reference copies.
_INDEX_SHA = "76b6df2563c60f7a6d3e6bf207d59b009e87229e44932166be2f69b6d21fa5ae"


def _observation(reported: dict) -> tuple[str, float]:
    """Keep Fnat and the extra-contact fraction separate. Never order interfaces by score."""
    model, native = reported["mapping"].split(":")
    mapping = dict(zip(native, model, strict=True))
    interfaces = reported["interfaces"]
    if (reported["method"] != "fnat_capri_v2" or not isinstance(interfaces, list) or not interfaces
            or not native or len(set(model)) != len(mapping) or len(mapping) != len(native)):
        raise ValueError("Missing or ambiguous Fnat evidence")
    seen = set()
    for row in interfaces:
        pair = row["reference"]
        if (len(pair) != 2 or pair[0] == pair[1] or frozenset(pair) in seen
                or row["model"] != "".join(mapping[c] for c in pair)):
            raise ValueError("Invalid interface correspondence")
        seen.add(frozenset(pair))
        got, total, count = row["recovered"], row["native"], row["model_count"]
        if (any(type(x) is not int for x in (got, total, count)) or min(total, count) <= 0
                or not 0 <= got <= min(total, count) or row["dockq_counts"] != [got, total, count]):
            raise ValueError("Missing or inconsistent contact counts")
        for key, fraction in (("fnat", got / total), ("fnonnat", (count - got) / count)):
            if (type(row[key]) not in (int, float) or row[key] != fraction
                    or row["published_" + key] != f"{fraction:.3f}"):
                raise ValueError("Inconsistent contact fraction")
    return "Fnat first interface", interfaces[0]["fnat"]


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool, str]]:
    """Only an intact archive can establish which interface was listed first."""
    try:
        rows = reference_panel.checked_rows(
            report, example, method="fnat", proof_key=_PROOF, index_sha=_INDEX_SHA,
            observation=_observation, unit="fraction",
        )
        results = {}
        for name, row in rows.items():
            first = row["reported"]["interfaces"][0]
            got, total, count = first["recovered"], first["native"], first["model_count"]
            reason = (
                f"First listed interface only. {name} model {first['model']} to reference {first['reference']} "
                f"recovered {got}/{total} contacts. Fnat {first['fnat']:.3f}. Extra model contacts "
                f"{count - got}/{count}. Complete recovery required for this archived comparison."
            )
            results[name] = got == total, reason
        return results
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key=_PROOF, index_sha=_INDEX_SHA,
        readings=readings, blocker="Check the saved Fnat models, references, chain mappings and interface reports.",
        companions=(("references/{}.pdb", "reference_sha256"), ("mapped/{}.pdb", "mapped_sha256"),
                    ("reports/{}.txt", "report_sha256")),
    )
