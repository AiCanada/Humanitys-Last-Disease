"""Validate SyGMa parent outcomes in local reports without invoking the worker."""

from __future__ import annotations

from collections.abc import Mapping

from rfproteina.disease import ligand_metabolites, ligand_reports, sygma_engine
from rfproteina.disease.ligand_reports import visible_report as visible_report

_SUMMARIES = ("attempted", "unique_parents", "screened_parents", "parents_without_products", "ranked_products")


def _parent_valid(row: dict, report: Mapping, phase1: int, phase2: int, referenced: set[str]) -> bool:
    if row.get("method") != sygma_engine.METHOD or "provider" in row or "structures" in row:
        return False
    if row.get("status") == "untested":
        return row.get("products") == [] and isinstance(row.get("blocker"), str) and bool(row["blocker"])
    counts = row.get("counts")
    if ("blocker" in row or type(row.get("size_filtered_structures")) is not int
            or row["size_filtered_structures"] < 0 or not isinstance(counts, dict)
            or not all(type(counts.get(k)) is int and counts[k] >= 0
                       for k in ("reaction_matches", "unsanitizable_fragments"))
            or counts["reaction_matches"] > sygma_engine.MAX_OUTCOMES
            or not isinstance(row.get("products"), list)
            or (not counts["reaction_matches"] and (row["products"] or row["size_filtered_structures"]))
            or len(row["products"]) + row["size_filtered_structures"] >= sygma_engine.MAX_STATES):
        return False

    # profile() stores the worker's structures and provider at the report level.
    # Reattach only the entries referenced by this parent, including intermediate steps.
    try:
        key = row["compound_id"]
        ids = {key}
        for product in row["products"]:
            ids.add(product["product_id"])
            ids.update(step["product_id"] for step in product["pathway"])
        local = {identifier: report["structures"][identifier] for identifier in ids}
        referenced.update(ids)
        worker = {**row, "provider": report.get("provider"), "structures": local}
        return ligand_metabolites._valid_report(worker, key, phase1, phase2)
    except (KeyError, TypeError, ValueError, OverflowError):
        return False


def checked_inputs(report: Mapping, example: str | None) -> list[tuple[str, dict | None]]:
    """Join unambiguous nominations to verified parent rows, retaining untested inputs."""
    source, inputs, parents = (report.get(k) for k in ("source", "inputs", "parents"))
    scenario, structures = report.get("scenario"), report.get("structures")
    if (not isinstance(scenario, dict) or scenario.keys() != {"phase1_cycles", "phase2_cycles"}
            or not isinstance(parents, list) or not isinstance(structures, dict)):
        return []
    phase1, phase2 = scenario["phase1_cycles"], scenario["phase2_cycles"]
    if not sygma_engine.scenario_valid(phase1, phase2):
        return []
    expected = ligand_metabolites._base(source, phase1, phase2)
    if any(report.get(k) != expected[k] for k in (
        "method", "endpoint", "score_definition", "fragment_filter", "corpus_provenance",
    )):
        return []
    names = ligand_reports.nominations(report, example, atom_maps=False)
    if not names:
        return []
    nominated = {key for key in names.values() if key is not None}
    if not all(isinstance(s, str) and s and s.isascii() and k == sygma_engine.structure_id(s)
               for k, s in structures.items()):
        return []
    by_id = {}
    referenced = set(nominated)
    for row in parents:
        if not isinstance(row, dict):
            return []
        key = row.get("compound_id")
        if (not isinstance(key, str) or key not in nominated or key not in structures or key in by_id
                or not _parent_valid(row, report, phase1, phase2, referenced)):
            return []
        by_id[key] = row
    if by_id.keys() != nominated or structures.keys() != referenced:
        return []

    screened = sum(row["status"] in ("ranked", "no_products") for row in parents)
    empty = sum(row["status"] == "no_products" for row in parents)
    totals = (len(inputs), len(parents), screened, empty, sum(len(row["products"]) for row in parents))
    if any(type(report.get(k)) is not int or report[k] != n for k, n in zip(_SUMMARIES, totals, strict=True)):
        return []
    complete = screened == len(parents) and all("compound_id" in item for item in inputs)
    status = "complete" if complete else "partial" if screened else "untested"
    if (report.get("status") != status or (screened and "blocker" in report)
            or (not screened and not report.get("blocker"))):
        return []
    return [(name, by_id.get(key)) for name, key in names.items()]
