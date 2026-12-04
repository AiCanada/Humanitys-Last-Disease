"""Check the named atom pairs in two archived experimental interface structures."""

from __future__ import annotations

import math
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import pairwise
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from biotite.structure.io.pdbx import CIFFile

    from rfproteina.disease.hotspot_references import ReferenceInterface


# These are measurements of the reviewed coordinate files in contact-list order,
# not distance cutoffs for detecting new contacts. 1XQS deposits two assemblies.
_MEASUREMENTS = {
    ("1XQS", "C", "A"): ("1", ((2.739,), (2.665,), (2.823,))),
    ("1XQS", "D", "B"): ("2", ((2.570,), (2.669,), (2.685,))),
    ("4Y0Y", "A", "B"): ("1", ((2.730, 2.809), (2.815, 2.900))),
}


def _rows(cif: CIFFile, category: str, *columns: str) -> Iterator[tuple[str, ...]]:
    table = cif.block[category]
    return zip(*(table[column].as_array(str) for column in columns), strict=True)


@dataclass(frozen=True)
class _Site:
    label_asym_id: str
    auth_asym_id: str
    entity_id: str
    label_seq_id: int | None
    auth_seq_id: int
    comp_id: str
    atom_id: str


@dataclass(frozen=True)
class _Observation:
    site: _Site
    alt_id: str | None
    occupancy: float
    xyz: tuple[float, float, float]

    def record(self) -> dict[str, object]:
        return {**vars(self.site), "alt_id": self.alt_id, "occupancy": self.occupancy}


def _observed_atoms(cif: CIFFile, sites: set[_Site]) -> dict[_Site, _Observation]:
    # Author residue numbers can repeat across polymers and waters. Use all
    # identifiers to resolve each atom, including label IDs and the entity.
    indexed = {(s.label_asym_id, str(s.auth_seq_id), s.atom_id): s for s in sites}
    observed = {}
    fields = ("label_asym_id", "auth_seq_id", "label_atom_id", "auth_asym_id", "label_entity_id",
              "label_seq_id", "label_comp_id", "auth_comp_id", "auth_atom_id", "pdbx_PDB_ins_code",
              "group_PDB", "type_symbol", "pdbx_PDB_model_num", "label_alt_id", "occupancy",
              "Cartn_x", "Cartn_y", "Cartn_z")
    for row in _rows(cif, "atom_site", *fields):
        (label, author_seq, atom, author, entity, seq, comp, auth_comp, auth_atom, ins, group,
         element, model, alt, occ, x, y, z) = row
        site = indexed.get((label, author_seq, atom))
        if site is None or model != "1":
            continue
        expected_seq = "." if site.label_seq_id is None else str(site.label_seq_id)
        expected_group = "HETATM" if site.label_seq_id is None else "ATOM"
        if ((author, entity, seq, comp, auth_comp, auth_atom, group, element)
                != (site.auth_asym_id, site.entity_id, expected_seq, site.comp_id, site.comp_id,
                    site.atom_id, expected_group, site.atom_id[0]) or ins not in (".", "?")):
            raise ValueError(f"Conflicting identifiers for {site.comp_id} {author_seq} {atom} in chain {label}.")
        xyz = (float(x), float(y), float(z))
        occupancy = float(occ)
        if not 0 < occupancy <= 1 or not all(map(math.isfinite, xyz)) or alt in ("", "?"):
            raise ValueError(f"Invalid observation for {site.comp_id} {author_seq} {atom} in chain {label}.")
        if site in observed:
            raise ValueError(f"Ambiguous observation for {site.comp_id} {author_seq} {atom} in chain {label}.")
        observed[site] = _Observation(site, None if alt == "." else str(alt), occupancy, xyz)
    if observed.keys() != sites:
        raise ValueError("A named contact atom is missing from the deposited coordinate model.")
    return observed


def _verify(cif: CIFFile, reference: ReferenceInterface, sha256: str) -> tuple[dict[str, object], ...]:
    entry, target, partner = reference.reference_entry, reference.reference_chain, reference.reference_partner_chain
    pair = (entry, target, partner)
    if (pair not in _MEASUREMENTS or sha256 != reference.reference_sha256
            or cif.block["entry"]["id"].as_item() != entry
            or cif.block["exptl"]["method"].as_item() != "X-RAY DIFFRACTION"):
        raise ValueError("The CIF does not match a reviewed experimental complex and chain pair.")
    assembly_id, lengths = _MEASUREMENTS[pair]
    is_trypsin = entry == "4Y0Y"
    target_entity, partner_entity = ("1", "2") if is_trypsin else ("2", "1")
    target_author, partner_author = ("E", "I") if is_trypsin else (target, partner)
    if (reference.reference_author_chain, reference.reference_partner_author_chain) != (target_author, partner_author):
        raise ValueError("Author chains do not match the reviewed complex.")
    # The 1XQS deposit uses the historical P08107 accession. The reviewed SIFTS
    # record maps the same residues on chains C and D to modern P0DMV8.
    target_accession = "P00760" if is_trypsin else "P08107"
    asymmetries = dict(_rows(cif, "struct_asym", "id", "entity_id"))
    entities = dict(_rows(cif, "entity", "id", "type"))
    refs = list(_rows(cif, "struct_ref", "entity_id", "db_name", "pdbx_db_accession"))
    polymers = list(_rows(cif, "entity_poly", "entity_id", "type", "pdbx_strand_id"))
    for label, author, entity, accession in ((target, target_author, target_entity, target_accession),
                                             (partner, partner_author, partner_entity, reference.partner_accession)):
        if (asymmetries.get(label) != entity or entities.get(entity) != "polymer"
                or [(db, acc) for e, db, acc in refs if e == entity] != [("UNP", accession)]
                or not any(e == entity and kind == "polypeptide(L)" and author in strands.split(",")
                           for e, kind, strands in polymers)):
            raise ValueError(f"Entity and UniProt records do not identify the reviewed protein on chain {label}.")
    needed = {target, partner}
    if is_trypsin:
        if asymmetries.get("O") != "6" or entities.get("6") != "water":
            raise ValueError("The bridging-water entity does not match the reference.")
        needed.add("O")
    assemblies = _rows(cif, "pdbx_struct_assembly_gen", "assembly_id", "oper_expression", "asym_id_list")
    if not any(a == assembly_id and op == "1" and needed.issubset(chains.split(",")) for a, op, chains in assemblies):
        raise ValueError("The named atoms must belong to the same deposited biological assembly.")

    paths = []
    for contact in reference.contacts:
        target_site = _Site(target, target_author, target_entity, contact.reference_label, contact.reference_author,
                            contact.comp_id, contact.atom)
        comp, author_seq, atom = contact.partner_atom.split()
        partner_label = {("1XQS", "175"): 96, ("1XQS", "217"): 138, ("4Y0Y", "15"): 15}[(entry, author_seq)]
        partner_site = _Site(partner, partner_author, partner_entity, partner_label, int(author_seq), comp, atom)
        path = [target_site]
        if contact.water:
            water_author, water_seq, water_atom = contact.water.split()
            path.append(_Site("O", water_author, "6", None, int(water_seq), "HOH", water_atom))
        paths.append((*path, partner_site))
    observed = _observed_atoms(cif, {site for path in paths for site in path})
    evidence = []
    for path, expected in zip(paths, lengths, strict=True):
        atoms = [observed[site] for site in path]
        if len({a.alt_id for a in atoms if a.alt_id is not None}) > 1:
            raise ValueError("The named contact atoms belong to incompatible alternate conformers.")
        distances = tuple(round(math.dist(a.xyz, b.xyz), 3) for a, b in pairwise(atoms))
        if distances != expected:
            raise ValueError("The named contact distances differ from the reviewed deposited coordinates.")
        names = ("target", "water", "partner") if len(path) == 3 else ("target", "partner")
        legs = ("target_water", "water_partner") if len(path) == 3 else ("target_partner",)
        evidence.append({
            "assembly_id": assembly_id, "model": 1,
            **{name: atom.record() for name, atom in zip(names, atoms, strict=True)},
            "distances_angstrom": dict(zip(legs, distances, strict=True)),
        })
    return tuple(evidence)


def verify_deposited_contacts(
    cif: CIFFile, reference: ReferenceInterface, *, sha256: str,
) -> tuple[dict[str, object], ...]:
    """Return measured contacts for a parsed CIF and its caller-computed archive digest.

    Raise ValueError if any part of the reviewed coordinate evidence is missing or ambiguous.
    """
    try:
        return _verify(cif, reference, sha256)
    except (KeyError, TypeError, IndexError) as exc:
        raise ValueError("The CIF lacks identifiers needed to verify the reviewed complex.") from exc
