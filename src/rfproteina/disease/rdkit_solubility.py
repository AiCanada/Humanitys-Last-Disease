"""Optional identity checks for the supplied RDKit Huuskonen test table."""

from __future__ import annotations

import hashlib
import io
import math
from collections import Counter
from collections.abc import Mapping
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import ligand_inputs
from rfproteina.disease.screening_tools import data_dir

if TYPE_CHECKING:
    from rdkit import Chem

ARCHIVE = "solubility.test.sdf"
ARCHIVE_SHA256 = "71fbac86a75146b2f7a142f8939c159435d20813fbc0022f9fce0510f0e7ee02"
METHOD = "RDKit Huuskonen"
SOURCE = "Huuskonen 2000, doi:10.1021/ci9901338"
UNIT = "RDKit SOL"
ENDPOINT = "rdkit_solubility_class"
LABELS = {"(A) low": False, "(B) medium": None, "(C) high": True}
Index = dict[str, tuple[str, float, str]]


def reference_path() -> Path:
    return data_dir("rdkit", ARCHIVE)


def _digest(mol: Chem.Mol) -> str:
    from rdkit import Chem

    return hashlib.sha256(Chem.MolToSmiles(mol, isomericSmiles=True).encode("ascii")).hexdigest()


def _graph(text: str) -> str | None:
    from rdkit import Chem, rdBase

    # RDKit's parser can echo the complete input string on failure.
    with rdBase.BlockLogs():
        mol = ligand_inputs.parse_nominated_smiles(text, Chem, remove_hs=True)
    return _digest(mol) if mol is not None and mol.GetNumAtoms() else None


@lru_cache(maxsize=1)
def _index(data: bytes) -> Index:
    """Use the file's own labels. Require agreement between the SD graph and its SMILES field."""
    from rdkit import Chem

    items = {}
    counts = Counter()
    for mol in Chem.ForwardSDMolSupplier(io.BytesIO(data)):
        if mol is None:
            raise ValueError("Unreadable RDKit solubility record")
        key = mol.GetProp("ID").strip()
        if not key.isdigit() or key in items:
            raise ValueError("Ambiguous RDKit solubility ID")
        digest = _digest(mol)
        counts[digest] += 1
        score, label = float(mol.GetProp("SOL")), mol.GetProp("SOL_classification").strip()
        if (math.isfinite(score) and label in LABELS and mol.HasProp("SMILES")
                and _graph(mol.GetProp("SMILES")) == digest):
            items[key] = (digest, score, label)
    return {k: v for k, v in items.items() if counts[v[0]] == 1}


def load_index() -> Index:
    data = ligand_inputs.read_regular(reference_path(), 2 * 1024**2, "rdkit_solubility", ValueError)
    if hashlib.sha256(data).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("Unverified RDKit reference")
    return _index(data).copy()


def _matches(row: Mapping, key: str, entry: tuple[str, float, str]) -> bool:
    _, score, label = entry
    return (label in LABELS and type(row.get("score")) in (int, float) and row["score"] == score
            and row.get("method") == METHOD and row.get("unit") == UNIT and row.get("source") == SOURCE
            and row.get("note") == f"{ARCHIVE} ID {key} {label}")


def evidence(directory: Path, scores: list[dict]) -> dict | None:
    """A note or an ID alone cannot identify a molecule. Keep unverified rows as supplied readings."""
    if not any(row.get("method") == METHOD for row in scores):
        return None
    try:
        path = directory / ARCHIVE
        if path.is_symlink() or path.exists():
            raw = ligand_inputs.read_regular(path, 2 * 1024**2, "rdkit_solubility", ValueError)
            if hashlib.sha256(raw).hexdigest() != ARCHIVE_SHA256:
                return None
        index = load_index()
        by_graph = {entry[0]: k for k, entry in index.items()}
        scope, rows, blocker = ligand_inputs.nominated_inputs(directory, "smiles", None, max_bytes=1024**2)
        if blocker or scope != "candidate_table" or any(len(r) != 2 for r in rows):
            return None
        names = Counter(r[0] for r in rows)
        molecules = dict(rows)
        matches = []
        for row in scores:
            name = row.get("candidate_id")
            if not name or names[name] != 1 or row.get("method") != METHOD:
                continue
            graph = _graph(molecules[name])
            key = by_graph.get(graph)
            if key and _matches(row, key, index[key]):
                matches.append({"candidate_id": name, "record_id": key, "graph_sha256": graph})
        if matches:
            return {"sha256": ARCHIVE_SHA256, "matches": matches}
    except (ImportError, OSError, ValueError, TypeError, KeyError, RuntimeError, OverflowError):
        return None
    return None


def verified(report: Mapping) -> dict[str, tuple[str, float, str]]:
    """Recheck the original graph, record, class and measurement on every replay."""
    proof = report.get("rdkit_test")
    if (report.keys() != {"scores", "rows", "rdkit_test"} or not isinstance(proof, Mapping)
            or proof.keys() != {"sha256", "matches"} or proof["sha256"] != ARCHIVE_SHA256
            or not isinstance(proof["matches"], list)):
        return {}
    samples = report["scores"]
    if (not isinstance(samples, list) or type(report["rows"]) is not int or report["rows"] != len(samples)
            or not 0 < len(proof["matches"]) <= len(samples) <= 32
            or not all(isinstance(r, Mapping) and isinstance(r.get("candidate_id"), str) for r in samples)):
        return {}
    # A candidate can have a separate reading from each supplied method.
    native = [r for r in samples if r.get("method") == METHOD]
    by_name = {r["candidate_id"]: r for r in native}
    if len(by_name) != len(native):
        return {}
    try:
        index = load_index()
    except (ImportError, OSError, ValueError, TypeError, KeyError, RuntimeError, OverflowError):
        return {}
    found = {}
    for match in proof["matches"]:
        if not isinstance(match, Mapping) or match.keys() != {"candidate_id", "record_id", "graph_sha256"}:
            return {}
        name, key = match["candidate_id"], match["record_id"]
        if (not isinstance(name, str) or name not in by_name or name in found
                or not isinstance(key, str) or key not in index):
            return {}
        graph, score, label = index[key]
        row = by_name[name]
        if (graph != match["graph_sha256"] or not _matches(row, key, index[key])
                or row.keys() != {"candidate_id", "method", "source", "score", "note", "unit"}):
            return {}
        found[name] = (key, score, label)
    return found
