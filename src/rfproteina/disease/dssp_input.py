"""Recover only the redundant residue index missing from some generated mmCIFs."""

from __future__ import annotations

import math
import re
from pathlib import Path

import gemmi

_CANONICAL = frozenset("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
_SCHEME = "_pdbx_poly_seq_scheme."
_COLUMNS = (
    "asym_id entity_id seq_id mon_id ndb_seq_num pdb_seq_num auth_seq_num "
    "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code hetero"
).split()
_ATOMS = (
    "id group_PDB pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id "
    "label_seq_id auth_seq_id label_comp_id auth_comp_id label_atom_id auth_atom_id "
    "label_alt_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z"
).split()


def _rows(block: gemmi.cif.Block) -> list[list[str]] | None:
    if not re.fullmatch(r"[A-Za-z0-9_.-]+_generated\.cif", block.name) or block.find_value("_entry.id") != block.name:
        return None
    entity = block.find_value("_entity.id")
    chain = block.find_value("_entity_poly.pdbx_strand_id")
    if not re.fullmatch(r"0|[1-9][0-9]*", entity or "") or not re.fullmatch(r"[A-Za-z0-9]", chain or ""):
        return None
    if (
        block.find_value("_entity.type") != "polymer"
        or block.find_value("_entity_poly.type") != "polypeptide(L)"
        or block.find_value("_entity_poly.entity_id") != entity
    ):
        return None
    if block.find_mmcif_category("_struct_asym.") and (
        block.find_value("_struct_asym.id") != chain or block.find_value("_struct_asym.entity_id") != entity
    ):
        return None

    declared = {}
    sequence = block.find("_entity_poly_seq.", ["entity_id", "num", "mon_id", "hetero"])
    for number, (owner, position, monomer, hetero) in enumerate(sequence, 1):
        if owner != entity or position != str(number) or monomer not in _CANONICAL or hetero != "n":
            return None
        declared[position] = monomer

    observed = {}
    seen = set()
    for serial, row in enumerate(block.find("_atom_site.", _ATOMS), 1):
        values = list(row)
        if values[:6] != [str(serial), "ATOM", "1", entity, chain, chain]:
            return None
        pos, auth_pos, mon, auth_mon, atom, auth_atom, alt, ins = values[6:14]
        if pos != auth_pos or mon != auth_mon or declared.get(pos) != mon or alt != "." or ins != ".":
            return None
        if atom != auth_atom or not re.fullmatch(r"[A-Z][A-Z0-9]{0,3}", atom) or (pos, atom) in seen:
            return None
        if not all(math.isfinite(gemmi.cif.as_number(value)) for value in values[14:]):
            return None
        observed[pos] = mon
        seen.add((pos, atom))
    if not declared or observed != declared:
        return None
    return [[chain, entity, p, m, p, p, p, m, m, chain, ".", "n"] for p, m in declared.items()]


def sequence_index(path: Path) -> bytes | None:
    """Return an append-only scheme for a temporary DSSP copy, or decline ambiguous inputs."""
    try:
        if path.suffix.lower() not in {".cif", ".mmcif"} or path.stat().st_size > 16 * 1024 * 1024:
            return None
        text = path.read_bytes().decode("utf-8")
        if "\x00" in text or _SCHEME in text.lower():
            return None
        rows = _rows(gemmi.cif.read_string(text).sole_block())
        if not rows:
            return None
        headers = [_SCHEME + column for column in _COLUMNS]
        suffix = "\n".join(["", "#", "loop_", *headers, *(" ".join(row) for row in rows), "#", ""])
        checked = gemmi.cif.read_string(text + suffix).sole_block().find(_SCHEME, _COLUMNS)
        if [list(row) for row in checked] == rows:
            return suffix.encode("ascii")
    except (OSError, RuntimeError, ValueError, IndexError, OverflowError):
        return None
    return None
