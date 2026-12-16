"""Verified, measurement-only replay of the two archived Ensembl Compara controls."""

from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path

from . import reference_panel

ARCHIVE = "ensembl_references.json"
ENDPOINT = "ensembl_paralog_identity"
_PROOF = "ensembl_reference"
# Pins both source bundles, gene mappings, input files, comparison summaries and observations.
_INDEX_SHA = "a2fc038c4a02f3654d7b8989770ed1d5298068a5ca685fceeb00854edbbc1812"


def _observation(reported: dict) -> tuple[str, float]:
    from . import target_liability as target

    examined, scored = reported["examined"], reported["scored"]
    identity = reported["identity"]
    if (type(examined) is not int or type(scored) is not int or not 0 < scored == examined <= target._COMPARA_LIMIT
            or type(identity) not in (int, float) or not 0 <= identity <= 100
            or not target._ACCESSION.fullmatch(reported["accession"])
            or reported["cluster"] != "UniRef50_" + reported["accession"]
            or not all(re.fullmatch(r"ENSG[0-9]{11}", reported[k]) for k in ("gene_id", "closest"))
            or reported["gene_id"] == reported["closest"]
            or not all(isinstance(reported[k], str) and reported[k].strip() for k in ("chain", "gene"))):
        raise ValueError("Incomplete Ensembl comparison")
    return "Highest reported paralog identity", identity


def readings(report: Mapping, example: str | None) -> dict[str, str]:
    """Keep the saved percentages separate from the optional live identity limit."""
    try:
        rows = reference_panel.checked_rows(
            report, example, method="ensembl_paralog", proof_key=_PROOF, index_sha=_INDEX_SHA,
            observation=_observation, unit="percent",
        )
        results = {}
        for name, row in rows.items():
            data = row["reported"]
            results[name] = (
                f"Measurement only. Chain {data['chain']}, {data['gene']} ({data['accession']}). "
                f"Highest reported paralog identity {data['identity']}% across "
                f"{data['scored']} of {data['examined']} comparisons. No acceptance limit."
            )
        return results
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    return reference_panel.review(
        directory, record, example, archive=ARCHIVE, proof_key=_PROOF, index_sha=_INDEX_SHA,
        readings=readings, blocker="Check the saved Ensembl comparisons, gene IDs and structure mappings.",
        companions=(("evidence/{}.json", "evidence_sha256"),),
    )
