"""Attribution and public-view checks for reports with a private structure dictionary."""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Mapping

from rfproteina.disease import ligand_inputs

_ID = re.compile(r"smiles_sha256_[0-9a-f]{64}")


def nominations(report: Mapping, example: str | None, *, atom_maps: bool) -> dict[str, str | None]:
    """Map each unambiguous name to its graph, including blocked inputs without a graph."""
    source, inputs = report.get("source"), report.get("inputs")
    if (not isinstance(inputs, list) or not inputs or report.get("candidate_scope_unverified")
            or report.get("input_warning") or "candidate_id" in report
            or (source != "sdf" and not ligand_inputs.valid_saved_smiles_scope(source, inputs))
            or not all(isinstance(v, dict) and isinstance(v.get("candidate_id"), str) for v in inputs)):
        return {}
    names = Counter(v["candidate_id"] for v in inputs)
    if example is not None and (source == "run_ligand" or names != {example: 1}):
        return {}

    fields = {"candidate_id", "compound_id"}
    if atom_maps:
        fields.add("source_atom_indices_by_map")
    result = {}
    for item in inputs:
        name = item["candidate_id"]
        if "blocker" in item:
            if (item.keys() != {"candidate_id", "blocker"} or not isinstance(item["blocker"], str)
                    or not item["blocker"]):
                return {}
            if name and names[name] == 1:
                result[name] = None
            continue
        key = item.get("compound_id")
        if (item.keys() != fields or not name or names[name] != 1 or not isinstance(key, str)
                or not _ID.fullmatch(key)):
            return {}
        result[name] = key
    return result


def visible_report(raw: Mapping, public: object) -> bool:
    """Only structure text may be absent when forwarding locally verified decisions."""
    return "structures" in raw and public == {k: v for k, v in raw.items() if k != "structures"}
