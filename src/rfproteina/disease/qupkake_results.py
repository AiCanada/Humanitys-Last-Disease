"""Verify saved QupKake site assignments locally without rerunning the model."""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from types import ModuleType

from rfproteina.disease import ligand_reports, qupkake
from rfproteina.disease import qupkake_worker as worker

_PROVIDER = {
    "revision": worker.REVISION,
    "xtb": "6.4.1",
    "device": "cpu",
    "packages": worker._VERSIONS,
    "code_sha256": worker._CODE_DIGEST,
    "asset_sha256": worker._ASSETS,
}
_SUMMARIES = (
    "attempted", "unique_compounds", "compounds_with_predictions",
    "compounds_without_enumerated_sites", "predicted_sites",
)


def _digest(text: str) -> str:
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def _atoms(key: str, state: dict, chem: ModuleType) -> tuple[str, dict]:
    mapped = state["atom_mapped_smiles"]
    if key != "state_" + _digest(mapped):
        raise ValueError("state_identifier_mismatch")
    mol = chem.MolFromSmiles(mapped)
    plain = chem.MolFromSmiles(state["smiles"])
    if mol is None or plain is None or chem.GetFormalCharge(mol) != state["formal_charge"]:
        raise ValueError("invalid_state")
    for atom in mol.GetAtoms():
        atom.SetIntProp("_q_parent", atom.GetAtomMapNum())
        atom.SetAtomMapNum(0)
    # The worker and the reader can use different canonical SMILES orderings.
    smiles = chem.MolToSmiles(mol)
    if smiles != chem.MolToSmiles(plain):
        raise ValueError("state_graph_mismatch")
    return smiles, worker._atoms(mol)


def _valid_compound(row: dict, structure: dict, report: Mapping, size: int) -> bool:
    if row.get("method") != qupkake.METHOD or "provider" in row or "states" in row:
        return False
    smiles, states = structure["canonical_input_smiles"], structure["states"]
    if (not isinstance(smiles, str) or not smiles or row["compound_id"] != "smiles_sha256_" + _digest(smiles)
            or not isinstance(states, dict)):
        return False
    if not states:
        # A failure before enumeration carries no graph states, even in a mixed batch.
        return (row.keys() == {"method", "compound_id", "sites", "status", "blocker"}
                and row["status"] == "untested" and qupkake._valid_report(row))
    if (report.get("provider") != _PROVIDER
            or not qupkake._valid_report({**row, "provider": report["provider"], "states": states})
            or ("blocker" in row) != (row["status"] == "untested")):
        return False
    original, selected = row["input_state_id"], row["selected_state_id"]
    count = row["tautomers_considered"]
    if report["tautomerize"]:
        if type(count) is not int or count < 1:
            return False
    elif count is not None or original != selected:
        return False

    from rdkit import Chem, rdBase

    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or mol.GetNumAtoms() != size:
            return False
        for atom in mol.GetAtoms():
            atom.SetIntProp("_q_parent", atom.GetIdx() + 1)
        graphs = {key: _atoms(key, state, Chem) for key, state in states.items()}
        if graphs[original] != (Chem.MolToSmiles(mol), worker._atoms(mol)):
            return False
    before = graphs[selected][1]
    worker._same_skeleton(graphs[original][1], before)
    failed = {item["kind"] for item in row["failed_site_heads"]}
    if len(failed) != len(row["failed_site_heads"]):
        return False
    referenced = {original, selected}
    nominations = set()
    for site in row["sites"]:
        kind, index = site["kind"], site["site_atom_map"]
        if kind in failed or ("blocker" in site) != (site["status"] == "untested"):
            return False
        for nominee in site["nominated_atom_maps"]:
            if nominee not in before or (kind, nominee) in nominations:
                return False
            nominations.add((kind, nominee))
        other = site["protonated_state_id" if kind == "basic" else "deprotonated_state_id"]
        if (worker._reaction_site(before, graphs[other][1], kind) != index
                or before[index][0] != site["atomic_number"]):
            return False
        referenced.add(other)
    return states.keys() == referenced


def _checked(report: Mapping, names: dict) -> list[tuple[str, dict | None]]:
    structures, compounds = report["structures"], report["compounds"]
    sizes = {}
    for item in report["inputs"]:
        if "compound_id" in item:
            order = item["source_atom_indices_by_map"]
            if (not isinstance(order, list) or not order or not all(type(i) is int and i >= 0 for i in order)
                    or len(set(order)) != len(order)
                    or sizes.setdefault(item["compound_id"], len(order)) != len(order)):
                return []
    if not isinstance(structures, dict) or structures.keys() != sizes.keys() or not isinstance(compounds, list):
        return []
    by_id = {}
    for row in compounds:
        if not isinstance(row, dict):
            return []
        key = row["compound_id"]
        if (key not in sizes or key in by_id or not isinstance(structures[key], dict)
                or not _valid_compound(row, structures[key], report, sizes[key])):
            return []
        by_id[key] = row
    if by_id.keys() != sizes.keys():
        return []

    predicted = sum(c["status"] in ("predicted", "partial") for c in compounds)
    empty = sum(c["status"] == "no_sites" for c in compounds)
    sites = sum(site["status"] == "predicted" for c in compounds for site in c["sites"])
    totals = (len(report["inputs"]), len(compounds), predicted, empty, sites)
    if any(type(report.get(k)) is not int or report[k] != n for k, n in zip(_SUMMARIES, totals, strict=True)):
        return []
    complete = (all("compound_id" in item for item in report["inputs"])
                and all(c["status"] in ("predicted", "no_sites") for c in compounds))
    status = "complete" if complete else "partial" if predicted or empty else "untested"
    if report.get("status") != status or ("blocker" in report) != (status == "untested"):
        return []
    return [(name, by_id.get(key)) for name, key in names.items()]


def checked_inputs(report: Mapping, example: str | None) -> list[tuple[str, dict | None]]:
    """Validate compound-level results and join them to the submitted names, including aliases."""
    names = ligand_reports.nominations(report, example, atom_maps=True)
    if not names or type(report.get("tautomerize")) is not bool or type(report.get("embedding_seed")) is not int:
        return []
    expected = qupkake._base(report["tautomerize"], report["source"])
    if any(report.get(k) != expected[k] for k in (
        "method", "endpoint", "revision", "unit", "embedding_seed", "applicability", "corpus_provenance",
    )):
        return []
    try:
        return _checked(report, names)
    except (KeyError, TypeError, ValueError, OverflowError, RuntimeError, ImportError, OSError):
        # A malformed or unverifiable local receipt cannot establish prediction absence.
        return []
