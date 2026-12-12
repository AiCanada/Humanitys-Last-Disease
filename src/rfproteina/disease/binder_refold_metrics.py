"""Sequence-verified interface measurements on a saved protein complex and its refold."""

from __future__ import annotations

import re
import zlib
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path
from zipfile import BadZipFile

import numpy as np

from rfproteina.disease.design_spec import cif_text
from rfproteina.disease.results_compare import kabsch_transform


def read_prediction_array(path: Path, key: str) -> np.ndarray:
    """Load a predictor NPZ member, including its integrity check, before closing the archive."""
    try:
        with np.load(path, allow_pickle=False) as archive:
            value = archive[key]
            # NumPy returns raw bytes for a ZIP member without a valid NPY header.
            if not isinstance(value, np.ndarray):
                raise TypeError("expected NumPy array")
            return value
    except (BadZipFile, EOFError, zlib.error, KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"invalid_prediction_archive_{key}") from exc


def _chains(path: Path) -> tuple[dict[str, str], dict[str, np.ndarray]]:
    from biotite.file import DeserializationError
    from biotite.sequence import ProteinSequence
    from biotite.structure.io.pdbx import CIFFile

    text = cif_text(path)
    if not text:
        raise ValueError("unreadable_structure")
    try:
        block = CIFFile.deserialize(text).block
        atoms = block["atom_site"]
        groups, residues, chains, residue_ids, names = (
            atoms[key].as_array(str)
            for key in ("group_PDB", "label_comp_id", "label_asym_id", "label_seq_id", "label_atom_id")
        )
        keep = ~np.isin(residues, ["HOH", "DOD"])
        if "pdbx_PDB_model_num" in atoms:
            models = atoms["pdbx_PDB_model_num"].as_array(str)
            keep &= models == models[0]
        standard = {ProteinSequence.convert_letter_1to3(letter): letter for letter in "ACDEFGHIKLMNPQRSTVWY"}
        if not set(residues[keep]) <= standard.keys() or set(groups[keep]) != {"ATOM"}:
            raise ValueError("complex_contains_nonstandard_or_nonprotein_entities")
        xyz = np.column_stack([atoms["Cartn_" + axis].as_array(float) for axis in "xyz"])
        identities: dict[str, dict[int, str]] = {}
        calphas: dict[str, dict[int, np.ndarray]] = {}
        for index in np.flatnonzero(keep):
            chain, pos = chains[index], int(residue_ids[index])
            residue = standard[residues[index]]
            if identities.setdefault(chain, {}).setdefault(pos, residue) != residue:
                raise ValueError("ambiguous_residue_identity")
            if names[index] == "CA":
                sites = calphas.setdefault(chain, {})
                if pos in sites or not np.isfinite(xyz[index]).all():
                    raise ValueError("ambiguous_or_nonfinite_c_alpha")
                sites[pos] = xyz[index]
        seqs = {}
        coordinates = {}
        for chain, labels in identities.items():
            positions = sorted(labels)
            if (
                len(positions) != positions[-1] - positions[0] + 1
                or set(labels) != calphas.get(chain, {}).keys()
            ):
                raise ValueError("incomplete_c_alpha_coverage")
            seqs[chain] = "".join(labels[pos] for pos in positions)
            coordinates[chain] = np.array([calphas[chain][pos] for pos in positions])
        if "entity" in block and "type" in block["entity"]:
            types = {kind.lower() for kind in block["entity"]["type"].as_array(str)}
            if types - {"polymer", "water"}:
                raise ValueError("complex_contains_nonprotein_entities")
        if "entity_poly" in block:
            polymers = block["entity_poly"]
            if "type" in polymers and any(
                value.lower() != "polypeptide(l)" for value in polymers["type"].as_array(str)
            ):
                raise ValueError("complex_contains_nonprotein_polymers")
            if "entity_id" in polymers and "label_entity_id" in atoms:
                polymer_ids = polymers["entity_id"].as_array(str)
                declared = {
                    field: dict(zip(polymer_ids, polymers[field].as_array(str), strict=True))
                    for field in ("pdbx_seq_one_letter_code_can", "pdbx_seq_one_letter_code")
                    if field in polymers
                }
                monomers = {}
                if "entity_poly_seq" in block:
                    table = block["entity_poly_seq"]
                    for entity, pos, name in zip(
                        *(table[k].as_array(str) for k in ("entity_id", "num", "mon_id")), strict=True
                    ):
                        if name not in standard or int(pos) in monomers.setdefault(entity, {}):
                            raise ValueError("ambiguous_or_nonstandard_declared_polymer")
                        monomers[entity][int(pos)] = standard[name]
                entities = atoms["label_entity_id"].as_array(str)
                for chain, sequence in seqs.items():
                    (entity,) = set(entities[keep & (chains == chain)])
                    # Boltz can write only X in the canonical string even for ordinary
                    # residues. Each X needs a concrete identity in another declaration.
                    resolved = [False] * len(sequence)
                    if entity in monomers:
                        if monomers[entity] != identities[chain]:
                            raise ValueError("observed_sequence_differs_from_declared_polymer")
                        resolved = [True] * len(sequence)
                    for strings in declared.values():
                        value = "".join(strings[entity].split())
                        if value in {"", ".", "?"}:
                            continue
                        letters = re.sub(r"\(([A-Z0-9]+)\)", lambda m: standard.get(m[1], "?"), value)
                        if len(letters) != len(sequence):
                            raise ValueError("observed_sequence_differs_from_declared_polymer")
                        for i, letter in enumerate(letters):
                            if letter != "X":
                                if letter != sequence[i]:
                                    raise ValueError("observed_sequence_differs_from_declared_polymer")
                                resolved[i] = True
                    if declared and not all(resolved):
                        raise ValueError("unresolved_declared_polymer")
        return seqs, coordinates
    except (KeyError, IndexError, TypeError, DeserializationError) as error:
        raise ValueError("invalid_protein_structure") from error


def chain_sequences(design: Path) -> dict[str, str]:
    """Return complete canonical protein chains by mmCIF label_asym_id."""
    return _chains(design)[0]


def _directional_ipsae(errors: np.ndarray) -> float:
    """PAE-only, residue-normalized ipSAE, with a strict 10 Å PAE cutoff."""
    selected = errors < 10
    counts = selected.sum(axis=1)
    d0 = np.maximum(1.0, 1.24 * np.cbrt(counts - 15) - 1.8)
    values = np.where(selected, 1 / (1 + (errors / d0[:, None]) ** 2), 0)
    return float(np.max(values.sum(axis=1) / np.maximum(counts, 1)))


def score_interface(
    design: Path,
    prediction: Path,
    sequences: Mapping[str, str],
    chain_mapping: Mapping[str, str],
    binder_chain: str,
    target_chains: Sequence[str],
    pae: np.ndarray,
    token_chains: Sequence[str],
    iptm: float,
) -> dict[str, float]:
    """Measure pose and confidence only when every input chain and PAE token is accounted for."""
    reference_seq, reference = _chains(design)
    folded_seq, folded = _chains(prediction)
    if reference_seq != sequences or not target_chains or {binder_chain, *target_chains} != set(sequences):
        raise ValueError("incomplete_binder_target_roles")
    if binder_chain in target_chains or len(set(target_chains)) != len(target_chains):
        raise ValueError("ambiguous_binder_target_roles")
    if (
        set(chain_mapping) != set(sequences)
        or len(set(chain_mapping.values())) != len(sequences)
        or set(chain_mapping.values()) != set(folded_seq)
        or any(folded_seq[chain_mapping[c]] != seq for c, seq in sequences.items())
    ):
        raise ValueError("prediction_chain_identity_mismatch")
    tokens = np.asarray(token_chains)
    errors = np.asarray(pae, dtype=float)
    if (
        tokens.ndim != 1
        or Counter(tokens) != {c: len(s) for c, s in sequences.items()}
        or errors.shape != (len(tokens), len(tokens))
        or not np.isfinite(errors).all()
        or np.any(errors < 0)
    ):
        raise ValueError("invalid_pae_or_chain_tokens")
    if isinstance(iptm, bool | np.bool_) or not 0 <= float(iptm) <= 1:
        raise ValueError("invalid_global_iptm")
    target = np.concatenate([reference[c] for c in target_chains])
    fitted = np.concatenate([folded[chain_mapping[c]] for c in target_chains])
    if len(target) < 3 or min(np.linalg.matrix_rank(x - x.mean(0)) for x in (target, fitted)) < 2:
        raise ValueError("target_alignment_requires_three_noncollinear_c_alphas")
    rotation, translation = kabsch_transform(fitted, target)
    predicted_binder = folded[chain_mapping[binder_chain]] @ rotation.T + translation
    binder = tokens == binder_chain
    forward = _directional_ipsae(errors[np.ix_(~binder, binder)])
    reverse = _directional_ipsae(errors[np.ix_(binder, ~binder)])
    return {
        "target_aligned_binder_ca_rmsd": float(
            np.sqrt(((predicted_binder - reference[binder_chain]) ** 2).sum(1).mean())
        ),
        "target_ca_rmsd": float(np.sqrt(((fitted @ rotation.T + translation - target) ** 2).sum(1).mean())),
        "iptm": float(iptm),
        "ipsae_min": min(forward, reverse),
        "ipsae_target_to_binder": forward,
        "ipsae_binder_to_target": reverse,
    }
