"""Check the coordinate prerequisite for a study of a two-protein interface."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from itertools import repeat
from typing import TYPE_CHECKING, Literal

if TYPE_CHECKING:
    from biotite.structure.io.pdbx import CIFFile

_MISSING = {"", ".", "?"}
_ASSEMBLY_ASSIGNMENTS = {
    "author_defined_assembly": "author assigned",
    "software_defined_assembly": "software assigned",
    "author_and_software_defined_assembly": "author and software assigned",
}

@dataclass(frozen=True)
class DepositedAssembly:
    identifier: str
    assigned_by: str
    oligomeric_details: str | None
    subunit_count: int | None
    operations: tuple[str, ...]

    def record(self) -> dict[str, object]:
        return {"assembly_id": self.identifier, "assigned_by": self.assigned_by,
                "oligomeric_details": self.oligomeric_details, "subunit_count": self.subunit_count,
                "chain_operations": list(self.operations)}

    def description(self) -> str:
        parts = [f"Assembly {self.identifier}", self.assigned_by]
        if self.oligomeric_details:
            parts.append(self.oligomeric_details)
        if self.subunit_count:
            unit = "subunit" if self.subunit_count == 1 else "subunits"
            parts.append(f"{self.subunit_count} {unit}")
        return " · ".join(parts)


def deposited_assemblies(cif: CIFFile, selected: str) -> tuple[DepositedAssembly, ...]:
    """Read the archive's assembly descriptions that explicitly include this label chain."""
    from biotite.file import DeserializationError, InvalidFileError

    try:
        gen = cif.block["pdbx_struct_assembly_gen"]
        operations: dict[str, set[str]] = defaultdict(set)
        for identifier, labels, expression in zip(
            *(gen[key].as_array(str) for key in ("assembly_id", "asym_id_list", "oper_expression")), strict=True,
        ):
            if identifier not in _MISSING and selected in {label.strip() for label in labels.split(",")}:
                operations[identifier].add(str(expression))
        table = cif.block["pdbx_struct_assembly"]
        columns = [
            table[key].as_array(str) if key in table else repeat("", table.row_count)
            for key in ("id", "details", "oligomeric_details", "oligomeric_count")
        ]
        assemblies: dict[str, DepositedAssembly | None] = {}
        for identifier, details, oligomer, count in zip(*columns, strict=True):
            if identifier not in operations:
                continue
            assignment = _ASSEMBLY_ASSIGNMENTS.get(details.strip().casefold(), "assignment unspecified")
            number = int(count) if count.isascii() and count.isdecimal() and len(count) <= 9 else 0
            assembly = DepositedAssembly(str(identifier), assignment, None if oligomer in _MISSING else str(oligomer),
                                         number or None, tuple(sorted(operations[identifier] - _MISSING)))
            if identifier not in assemblies:
                assemblies[identifier] = assembly
            elif assemblies[identifier] != assembly:
                assemblies[identifier] = None
    except (DeserializationError, InvalidFileError, IndexError, KeyError, ValueError):
        return ()
    return tuple(assembly for assembly in assemblies.values() if assembly is not None)


@dataclass(frozen=True)
class CoordinatePartners:
    state: Literal["present", "absent", "unknown"]
    protein_chains: tuple[str, ...] = ()
    same_entity_chains: tuple[str, ...] = ()
    deposited_disulfide_chains: tuple[str, ...] = ()

    def explanation(self, chain: str) -> str:
        if self.state == "absent":
            return (f"No second protein chain shares a coordinate model with chain {chain} in this download. "
                    "A two-protein interface cannot be verified from these coordinates.")
        if self.state == "present":
            names = ", ".join(self.protein_chains)
            label = "chain" if len(self.protein_chains) == 1 else "chains"
            details = [f"Chain {chain} shares a coordinate model with protein {label} {names}."]
            if self.same_entity_chains:
                copies = ", ".join(self.same_entity_chains)
                details.append(f"Other copies of the selected protein entity include {copies}.")
            if self.deposited_disulfide_chains:
                partners = ", ".join(self.deposited_disulfide_chains)
                details.append(f"The archive records interchain disulfide bonding between {chain} and {partners}.")
            return " ".join(details)
        return "The coordinate or entity records are insufficient to identify a second protein chain."

    def record(self) -> dict[str, object]:
        record = {"state": self.state, "co_modelled_protein_chains": list(self.protein_chains)}
        if self.same_entity_chains:
            record["same_entity_chains"] = list(self.same_entity_chains)
        if self.deposited_disulfide_chains:
            record["deposited_disulfide_chains"] = list(self.deposited_disulfide_chains)
        return record


def assembly_context(check: CoordinatePartners, assemblies: tuple[DepositedAssembly, ...]) -> str:
    """Explain when the coordinate model and a reported assembly answer different questions."""
    multimers = [a for a in assemblies if a.subunit_count and a.subunit_count > 1]
    if check.state == "absent" and multimers:
        larger = multimers[0]
        return f"The archive lists {larger.subunit_count} subunits in assembly {larger.identifier}."
    if check.state == "present":
        author_monomer = next(
            (a for a in assemblies if a.assigned_by == "author assigned" and a.subunit_count == 1), None,
        )
        software_multimer = next((a for a in multimers if a.assigned_by == "software assigned"), None)
        if author_monomer and software_multimer:
            return (f"The authors assign a monomer in assembly {author_monomer.identifier}. "
                    f"Software assigns {software_multimer.subunit_count} subunits "
                    f"in assembly {software_multimer.identifier}.")
    return ""


_UNKNOWN = CoordinatePartners("unknown")
_PROTEIN = {"polypeptide(l)", "polypeptide(d)"}
_NUCLEIC = {"polydeoxyribonucleotide", "polyribonucleotide", "peptide nucleic acid",
            "polydeoxyribonucleotide/polyribonucleotide hybrid"}


def _entity_types(cif: CIFFile, category: str, key: str) -> dict[str, str]:
    table = cif.block[category]
    values: dict[str, str] = {}
    for identifier, kind in zip(table[key].as_array(str), table["type"].as_array(str), strict=True):
        normalized = kind.strip().casefold()
        if identifier in values and values[identifier] != normalized:
            raise ValueError("Conflicting entity types in the downloaded file.")
        values[identifier] = normalized
    return values


def _deposited_disulfides(cif: CIFFile, selected: str, proteins: set[str]) -> tuple[str, ...]:
    """Read explicit interchain bonds in the deposited asymmetric unit, without inferring bonds from distance."""
    from biotite.file import DeserializationError, InvalidFileError

    try:
        table = cif.block["struct_conn"]
        fields = ("conn_type_id", "ptnr1_label_asym_id", "ptnr2_label_asym_id", "ptnr1_symmetry", "ptnr2_symmetry")
        partners = set()
        for kind, left, right, sym_left, sym_right in zip(*(table[k].as_array(str) for k in fields), strict=True):
            if kind != "disulf" or (sym_left, sym_right) != ("1_555", "1_555"):
                continue
            if left == selected and right in proteins:
                partners.add(str(right))
            elif right == selected and left in proteins:
                partners.add(str(left))
        return tuple(sorted(partners))
    except (DeserializationError, InvalidFileError, IndexError, KeyError, ValueError):
        return ()


def coordinate_partners(cif: CIFFile, selected: str) -> CoordinatePartners:
    """Count co-modeled proteins, allowing multiple chain copies of one entity.

    A shared model is necessary for verification against the downloaded assembly.
    It does not establish contact. Omitted symmetry mates and unmodeled entities
    are outside the file. Partial metadata must never establish a negative.
    """
    import numpy as np
    from biotite.file import DeserializationError, InvalidFileError

    try:
        entities = _entity_types(cif, "entity", "id")
        polymers = _entity_types(cif, "entity_poly", "entity_id")
        atoms = cif.block["atom_site"]
        models = (atoms["pdbx_PDB_model_num"].as_array(str) if "pdbx_PDB_model_num" in atoms
                  else repeat("1", atoms.row_count))
        # mmCIF numeric columns may contain masked values. Read the masks
        # explicitly: a numeric reader can otherwise substitute zero for them.
        valid = np.ones(atoms.row_count, dtype=bool)
        for name in ("Cartn_x", "Cartn_y", "Cartn_z"):
            column = atoms[name]
            if column.mask is not None:
                valid &= column.mask.array == 0
            valid &= np.isfinite(column.as_array(float))
        rows = zip(models, atoms["label_asym_id"].as_array(str), atoms["label_entity_id"].as_array(str), valid,
                   strict=True)
        model_chains: dict[int, set[str]] = defaultdict(set)
        missing_xyz: dict[int, set[str]] = defaultdict(set)
        entities_by_chain: dict[str, set[str]] = defaultdict(set)
        for model, chain, entity, has_xyz in rows:
            if not model.isascii() or not model.isdecimal() or chain in _MISSING or entity in _MISSING:
                return _UNKNOWN
            model_id = int(model)
            if model_id < 1:
                return _UNKNOWN
            if has_xyz:
                model_chains[model_id].add(chain)
            else:
                missing_xyz[model_id].add(chain)
            entities_by_chain[chain].add(entity)
    except (DeserializationError, InvalidFileError, IndexError, KeyError, ValueError, OverflowError):
        return _UNKNOWN

    companions: set[str] = set()
    incomplete = False
    for model, chains in model_chains.items():
        if selected in chains:
            companions.update(chains)
            incomplete |= bool(missing_xyz.get(model, set()) - chains)
    if not companions:
        return _UNKNOWN
    proteins = set()
    unresolved = set()
    for chain in companions:
        ids = entities_by_chain[chain]
        if len(ids) != 1:
            unresolved.add(chain)
            continue
        (identifier,) = ids
        kind = entities.get(identifier)
        polymer = polymers.get(identifier)
        if kind == "polymer" and polymer in _PROTEIN:
            proteins.add(chain)
        elif not ((kind == "polymer" and polymer in _NUCLEIC)
                  or (kind in {"water", "non-polymer", "branched", "macrolide"} and polymer is None)):
            unresolved.add(chain)
    if selected not in proteins:
        return _UNKNOWN
    proteins.remove(selected)
    if proteins:
        copies = tuple(sorted(chain for chain in proteins if entities_by_chain[chain] == entities_by_chain[selected]))
        return CoordinatePartners(
            "present", tuple(sorted(proteins)), copies, _deposited_disulfides(cif, selected, proteins),
        )
    return _UNKNOWN if unresolved or incomplete else CoordinatePartners("absent")
