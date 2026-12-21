"""Attribute a generated interface to the actual reference segments of its target construct."""

from __future__ import annotations

import hashlib
import math
from collections import defaultdict
from dataclasses import dataclass, field

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from rfproteina.disease.corpus_provenance import declare
from rfproteina.disease.handoff_molecules import _rows
from rfproteina.disease.target_liability import uniprot_accession

METHOD_ID = "target_interface_attribution"
METHOD = "target_interface_reference_contacts_v1"
CONTACT_DISTANCE_ANGSTROM = 4.0
MAX_ATOMS = 100_000
CARRIER_BLOCKER = "target_interface_carrier_only"
_GROUPS = ("intended", "fusion_carrier", "other_reference", "unmapped")


@dataclass
class _Chain:
    residues: dict[int, tuple[str, str, str]] = field(default_factory=dict)
    authors: set[str] = field(default_factory=set)
    atoms: list[tuple[int, tuple[float, float, float]]] = field(default_factory=list)
    annotated_positions: bool = True


def _chains(block: gemmi.cif.Block, labels: set[str], *, coordinates: bool) -> dict[str, _Chain]:
    rows = _rows(block, "_atom_site.")
    if not rows or len(rows) > MAX_ATOMS:
        raise ValueError("target_interface_structure_size_unavailable")
    if len({row.get("pdbx_PDB_model_num", "1") for row in rows}) != 1:
        raise ValueError("target_interface_multiple_models")
    result = {}
    entities = {label: _entity(block, label) for label in labels} if not coordinates else {}
    labels_by_author = defaultdict(set)
    atom_keys = set()
    for row in rows:
        chain = row.get("label_asym_id", "")
        author = row.get("auth_asym_id", "")
        if row.get("label_seq_id") and author and chain:
            labels_by_author[author].add(chain)
        if chain not in labels:
            continue
        # The audited scope is polymer residue identity. Water and unrelated
        # ligand entity rows carry no label sequence position.
        if not row.get("label_seq_id"):
            continue
        if entities.get(chain) and row.get("label_entity_id") and row["label_entity_id"] != entities[chain]:
            raise ValueError("target_interface_chain_identity_unavailable")
        try:
            position = int(row["label_seq_id"])
        except ValueError as error:
            raise ValueError("target_interface_residue_identity_unavailable") from error
        code = row.get("label_comp_id", "")
        signature = code, row.get("auth_seq_id", ""), row.get("pdbx_PDB_ins_code", "")
        if position < 1 or not code or not author or not signature[1]:
            raise ValueError("target_interface_residue_identity_unavailable")
        item = result.setdefault(chain, _Chain())
        if signature != item.residues.setdefault(position, signature):
            raise ValueError("target_interface_residue_identity_unavailable")
        item.authors.add(author)
        if not coordinates:
            continue
        if row.get("annotation_src-component_1_atom") != f"{chain}{position}":
            item.annotated_positions = False
        element = row.get("type_symbol", "").upper()
        name = row.get("label_atom_id", "")
        if not element or not name or row.get("label_alt_id", ""):
            raise ValueError("target_interface_atom_identity_unavailable")
        if element in {"H", "D", "T"}:
            continue
        key = chain, position, name
        if key in atom_keys:
            raise ValueError("target_interface_atom_identity_unavailable")
        atom_keys.add(key)
        try:
            occupancy = float(row.get("occupancy", "") or "1")
            coord = tuple(float(row[f"Cartn_{axis}"]) for axis in "xyz")
        except (ValueError, KeyError) as error:
            raise ValueError("target_interface_coordinates_unavailable") from error
        if not math.isfinite(occupancy) or not 0 <= occupancy <= 1 or not all(map(math.isfinite, coord)):
            raise ValueError("target_interface_coordinates_unavailable")
        if occupancy > 0:
            item.atoms.append((position, coord))
    if set(result) != labels or any(
        len(item.authors) != 1 or len(labels_by_author[next(iter(item.authors))]) != 1 for item in result.values()
    ):
        raise ValueError("target_interface_chain_identity_unavailable")
    return result


def _entity(block: gemmi.cif.Block, label: str) -> str:
    entities = [r.get("entity_id") for r in _rows(block, "_struct_asym.") if r.get("id") == label]
    return entities[0] if len(entities) == 1 and entities[0] else ""


def _gene_accession(block: gemmi.cif.Block, target: str, labels: list[str]) -> str:
    """Require a unique primary human gene and UniProt reference on the exact source entity."""
    if not labels or not target or not target.isascii():
        return ""
    entities = {_entity(block, label) for label in labels}
    if "" in entities or len(entities) != 1:
        return ""
    gene = [r for r in _rows(block, "_entity_src_gen.") if r.get("entity_id") in entities]
    if (len(gene) != 1 or gene[0].get("pdbx_gene_src_ncbi_taxonomy_id") != "9606"
            or gene[0].get("pdbx_gene_src_gene", "").split(",")[0].strip() != target):
        return ""
    refs = [r for r in _rows(block, "_struct_ref.") if r.get("entity_id") in entities
            and r.get("db_name", "").upper() in {"UNP", "UNIPROT"}]
    if len(refs) != 1:
        return ""
    return uniprot_accession(refs[0].get("pdbx_db_accession", "")) or ""


def _residue_mapping(block: gemmi.cif.Block, name: str, source: _Chain, model: _Chain) -> tuple[str, int]:
    """Map normalized whole chains only when every position has independent source support."""
    if source.residues == model.residues and source.authors == model.authors:
        return "exact_source_labels", 0
    # Some saved workflows write dense 1..N residue labels. The source labels
    # remain the only valid coordinate system for _struct_ref_seq. Require an
    # exact, end-anchored bijection, never alignment or a best sequence hit.
    entity = _entity(block, name)
    offset = min(source.residues) - 1
    if (not entity or not model.annotated_positions or model.authors != {name}
            or len(model.residues) != max(source.residues) - offset
            or set(model.residues) != set(range(1, len(model.residues) + 1))
            or any(ins for _, _, ins in source.residues.values())):
        raise ValueError("target_interface_source_residue_mismatch")
    sequence = {}
    for row in _rows(block, "_entity_poly_seq."):
        if row.get("entity_id") != entity:
            continue
        try:
            position = int(row["num"])
        except (KeyError, ValueError) as exc:
            raise ValueError("target_interface_source_residue_mismatch") from exc
        if position in sequence or not row.get("mon_id"):
            raise ValueError("target_interface_source_residue_mismatch")
        sequence[position] = row["mon_id"]
    # Positions without deposited coordinates may be retained with zero
    # occupancy. They must agree with the polymer and supply no contact.
    if {pos + offset for pos, _ in model.atoms} != set(source.residues):
        raise ValueError("target_interface_source_residue_mismatch")
    for pos, (code, author, ins) in model.residues.items():
        original = source.residues.get(pos + offset)
        if (author != str(pos) or ins or sequence.get(pos + offset) != code
                or (original is not None and original[0] != code)):
            raise ValueError("target_interface_source_residue_mismatch")
    return "annotated_whole_chain", offset


def _reference_segments(block: gemmi.cif.Block, author: str, entity: str) -> list[tuple[str, int, int]]:
    refs: dict[str, set[str]] = defaultdict(set)
    foreign = set()
    for row in _rows(block, "_struct_ref."):
        if entity and row.get("entity_id") and row["entity_id"] != entity:
            foreign.add(row.get("id", ""))
            continue
        if row.get("db_name", "").upper() in {"UNP", "UNIPROT"} and (
            accession := uniprot_accession(row.get("pdbx_db_accession", ""))
        ):
            refs[row.get("id", "")].add(accession)
    result = []
    for row in _rows(block, "_struct_ref_seq."):
        if author not in {name.strip() for name in row.get("pdbx_strand_id", "").split(",")}:
            continue
        if row.get("ref_id", "") in foreign:
            raise ValueError("target_interface_reference_mapping_ambiguous")
        accessions = refs.get(row.get("ref_id", ""), set())
        named = uniprot_accession(row.get("pdbx_db_accession", ""))
        if not accessions:
            continue
        if len(accessions) != 1 or (named and named not in accessions):
            raise ValueError("target_interface_reference_mapping_ambiguous")
        try:
            begin, end = int(row["seq_align_beg"]), int(row["seq_align_end"])
        except (ValueError, KeyError) as error:
            raise ValueError("target_interface_reference_mapping_ambiguous") from error
        if begin < 1 or begin > end:
            raise ValueError("target_interface_reference_mapping_ambiguous")
        result.append((next(iter(accessions)), begin, end))
    return sorted(set(result))


def _count(tree: cKDTree, selected: list[tuple[int, tuple[float, float, float]]]) -> dict:
    if not selected:
        return {"heavy_atoms": 0, "heavy_atom_pairs": 0, "contact_residues": 0, "min_distance_angstrom": None}
    coords = [coord for _, coord in selected]
    counts = tree.query_ball_point(coords, CONTACT_DISTANCE_ANGSTROM, return_length=True)
    distances, _ = tree.query(coords, k=1)
    if not np.isfinite(distances).all():
        raise ValueError("target_interface_coordinates_unavailable")
    return {
        "heavy_atoms": len(selected),
        "heavy_atom_pairs": int(np.sum(counts, dtype=np.int64)),
        "contact_residues": len({pos for (pos, _), count in zip(selected, counts, strict=True) if count}),
        "min_distance_angstrom": float(np.min(distances)),
    }


def measure(source: str, design: str, target: str, *, binders: list[str], targets: list[str]) -> dict:
    """Compare exact residue labels against source `_struct_ref_seq` segments.

    A zero-contact qualification blocker requires an identified fusion, a contact
    assigned to the other mapped protein on that fusion, and no contact to the
    intended or unmapped segments or any separate reference partner. The 4 Å
    contact definition measures proximity, without asserting affinity or selectivity.
    """
    intended = uniprot_accession(target)
    result = {
        "method": METHOD,
        "status": "untested",
        "intended_accession": intended or "",
        "contact_distance_angstrom": CONTACT_DISTANCE_ANGSTROM,
        "reference_category": "_struct_ref_seq",
        "corpus_provenance": declare(METHOD),
        "source_decoded_sha256": hashlib.sha256(source.encode()).hexdigest(),
        "design_decoded_sha256": hashlib.sha256(design.encode()).hexdigest(),
        "qualification_status": "unresolved",
    }
    if not binders or not targets or set(binders) & set(targets):
        return {**result, "blocker": "target_interface_chain_identity_unavailable"}
    try:
        source_block = gemmi.cif.read_string(source).sole_block()
        if not intended:
            intended = _gene_accession(source_block, target, targets)
            if not intended:
                return {"method": METHOD, "status": "not_applicable"}
            result.update(intended_accession=intended, source_gene=target)
        model_block = gemmi.cif.read_string(design).sole_block()
        reference = _chains(source_block, set(targets), coordinates=False)
        model = _chains(model_block, set(binders + targets), coordinates=True)
        binder_atoms = [coord for name in binders for _, coord in model[name].atoms]
        if not binder_atoms:
            raise ValueError("target_interface_coordinates_unavailable")
        tree = cKDTree(binder_atoms)
        chains = []
        for name in targets:
            mapping, offset = _residue_mapping(source_block, name, reference[name], model[name])
            author = next(iter(reference[name].authors))
            segments = _reference_segments(source_block, author, _entity(source_block, name))
            accessions = {accession for accession, _, _ in segments}
            fusion = intended in accessions and len(accessions) > 1
            classes = {}
            for position in model[name].residues:
                hits = {acc for acc, begin, end in segments if begin <= position + offset <= end}
                if len(hits) > 1:
                    raise ValueError("target_interface_reference_mapping_ambiguous")
                classes[position] = (
                    "intended"
                    if intended in hits
                    else "fusion_carrier"
                    if fusion and hits
                    else "other_reference"
                    if hits
                    else "unmapped"
                )
            classes_stats = {}
            for group in _GROUPS:
                subset = [(pos, xyz) for pos, xyz in model[name].atoms if classes[pos] == group]
                classes_stats[group] = {
                    "modeled_residues": len({pos for pos, _ in subset}),
                    **_count(tree, subset),
                }
            chains.append(
                {
                    "chain": name,
                    "author_chain": author,
                    "residue_mapping": mapping,
                    "source_label_offset": offset,
                    "is_fusion": fusion,
                    "segments": [{"accession": a, "label_seq_begin": b, "label_seq_end": e} for a, b, e in segments],
                    "groups": classes_stats,
                }
            )
        totals = {group: sum(chain["groups"][group]["heavy_atom_pairs"] for chain in chains) for group in _GROUPS}
        result.update(chains=chains, heavy_atom_pairs=totals)
        if not any(chain["groups"]["intended"]["heavy_atoms"] for chain in chains):
            return {**result, "blocker": "target_interface_intended_reference_unmapped"}
        result["status"] = "reported"
        if totals["intended"]:
            result["qualification_status"] = "intended_contact_observed"
        elif totals["unmapped"]:
            result["qualification_status"] = "unmapped_contacts"
        elif totals["fusion_carrier"] and not totals["other_reference"]:
            result.update(qualification_status="carrier_contact_only", qualification_blocker=CARRIER_BLOCKER)
        elif not sum(totals.values()):
            result["qualification_status"] = "no_contacts_at_4_angstrom"
        else:
            result["qualification_status"] = "no_intended_contact"
    except (ValueError, RuntimeError, KeyError, TypeError, OverflowError) as error:
        blocker = str(error)
        result["blocker"] = (
            blocker if blocker.startswith("target_interface_") else "target_interface_structure_unavailable"
        )
    return result
