"""Identify the actual components of a saved design for laboratory delivery."""

from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

import gemmi
import yaml

from rfproteina.disease import ligand_inputs
from rfproteina.disease.results_actions import binder_sequences
from rfproteina.disease.structure_view import _match_label

if TYPE_CHECKING:
    from rdkit import Chem

_AA = dict(
    zip(
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        "ACDEFGHIKLMNPQRSTVWY",
        strict=True,
    )
)
_NA = {**{base: base for base in "ACGTU"}, **{f"D{base}": base for base in "ACGT"}}
_UNKNOWN = {"UNK", "UNL", "UNX", "XAA", "N", "DN", "?", ".", ""}
DisulfideEndpoint = tuple[str, int]
DisulfidePair = tuple[DisulfideEndpoint, DisulfideEndpoint]


def _value(value: object) -> str:
    # Gemmi represents the two CIF nulls as None and False.
    return value if isinstance(value, str) and value not in {"?", "."} else ""


def _rows(block: gemmi.cif.Block, name: str) -> list[dict[str, str]]:
    columns = block.get_mmcif_category(name)
    return [dict(zip(columns, map(_value, row), strict=True)) for row in zip(*columns.values(), strict=True)]


@dataclass
class Component:
    chain: str
    entity: str
    author_chains: str
    modality: str
    role: str = "context"
    polymer_type: str = ""
    monomers: tuple[str, ...] = ()
    declared_sequence: str = ""
    sequence: str = ""
    sequence_status: str = "not_applicable"
    blocker: str = ""
    smiles: str = ""
    charge: int | None = None
    stereochemistry: str = ""
    chemistry_source: str = ""
    mol: str = field(default="", repr=False)
    nominations: list[tuple[Path, str]] = field(default_factory=list, repr=False)
    disulfide_pairs: tuple[DisulfidePair, ...] = ()
    disulfide_basis: str = ""


@dataclass
class MolecularIdentity:
    components: list[Component]
    basis: str = ""
    blocker: str = ""
    verified_roles: bool = False

    @property
    def designed(self) -> list[Component]:
        return [item for item in self.components if item.role == "designed"]

    @property
    def targets(self) -> list[Component]:
        return [item for item in self.components if item.role == "target"]


def _polymer_kind(polymer: str, monomers: set[str]) -> str:
    kind = polymer.casefold()
    if "polypeptide" in kind:
        return "protein"
    if "ribonucleotide" in kind:
        return "nucleic"
    if monomers and monomers <= _AA.keys():
        return "protein"
    if monomers and monomers <= _NA.keys():
        return "nucleic"
    return "polymer" if polymer else "ligand"


def _polymer(component: Component, atoms: list[dict], polymer: dict, declared: list[dict], text: str) -> None:
    observed: dict[int, str] = {}
    try:
        for row in atoms:
            pos, name = int(row["label_seq_id"]), row["label_comp_id"]
            if pos < 1 or name != observed.setdefault(pos, name):
                raise ValueError
        reference = {}
        for row in declared:
            pos, name = int(row["num"]), row["mon_id"]
            if pos in reference:
                raise ValueError
            reference[pos] = name
        if reference and any(reference.get(pos) != name for pos, name in observed.items()):
            raise ValueError
        residues = reference or observed
        if not residues or set(residues) != set(range(1, max(residues) + 1)) or set(residues.values()) & _UNKNOWN:
            raise ValueError
    except (KeyError, ValueError, TypeError):
        component.blocker = "polymer_residue_identity_unresolved"
        component.sequence_status = "unavailable"
        return
    component.monomers = tuple(residues[pos] for pos in sorted(residues))
    raw = "".join(polymer.get("pdbx_seq_one_letter_code", "").split())
    canonical = "".join(polymer.get("pdbx_seq_one_letter_code_can", "").split())
    component.declared_sequence = raw or canonical
    letters = _NA if component.modality == "nucleic" else _AA
    sequence = "".join(letters.get(name, "?") for name in component.monomers)
    tokens = re.findall(r"\(([^()]+)\)|([A-Z])", raw)
    if raw and (
        "".join(f"({code})" if code else letter for code, letter in tokens) != raw
        or len(tokens) != len(component.monomers)
        or any(
            (code and code != name) or (letter and letter not in {letters.get(name, letter), "X"})
            for (code, letter), name in zip(tokens, component.monomers, strict=False)
        )
    ):
        component.blocker = "polymer_declaration_mismatch"
        component.sequence_status = "unavailable"
        return
    # A modified residue, D-polymer or nonstandard linkage belongs in the CIF
    # and in the ordered component codes, even when a canonical parent is saved.
    modified = (
        "?" in sequence
        or component.polymer_type.casefold() == "polypeptide(d)"
        or polymer.get("nstd_monomer", "").casefold() == "yes"
        or polymer.get("nstd_linkage", "").casefold() == "yes"
    )
    if modified:
        component.sequence_status = "cif_only_modified_chemistry"
        return
    if canonical and (
        len(canonical) != len(sequence) or any(a not in {b, "X"} for a, b in zip(canonical, sequence, strict=False))
    ):
        component.blocker = "polymer_declaration_mismatch"
        component.sequence_status = "unavailable"
        return
    # Reuse the results-page sequence extraction and check it against the
    # entity/atom identity above. A canonical string alone cannot prove a modification.
    if raw or canonical:
        saved = binder_sequences(
            [{"sample": "design", "complex_token": "local", "binder_chains": [component.chain]}],
            lambda _: text.encode("utf-8"),
        )[0]
        if (
            saved.found
            and saved.strand == component.chain
            and re.fullmatch(r"[A-Z]+", saved.sequence)
            and saved.sequence != sequence
            and "X" not in saved.sequence
        ):
            component.blocker = "polymer_declaration_mismatch"
            component.sequence_status = "unavailable"
            return
    component.sequence = sequence
    component.sequence_status = "exact"


def _component(block: gemmi.cif.Block, chain: str, atoms: list[dict], text: str) -> Component:
    asym = [row["entity_id"] for row in _rows(block, "_struct_asym.") if row.get("id") == chain]
    entities = {row.get("label_entity_id", "") for row in atoms} - {""}
    entities.update(asym)
    entity = next(iter(entities)) if len(entities) == 1 else ""
    authors = sorted({row.get("auth_asym_id", "") for row in atoms} - {""})
    polymers = _rows(block, "_entity_poly.")
    matches = [row for row in polymers if entity and row.get("entity_id") == entity]
    if not matches:
        matches = [row for row in polymers if chain in row.get("pdbx_strand_id", "").replace(" ", "").split(",")]
    polymer = matches[0] if len(matches) == 1 else {}
    names = {row["label_comp_id"] for row in atoms}
    kind = _polymer_kind(polymer.get("type", ""), names)
    if polymer and kind == "ligand":
        kind = "polymer"
    if names <= {"HOH", "DOD", "WAT"}:
        kind = "water"
    result = Component(chain, entity, ", ".join(authors), kind, polymer_type=polymer.get("type", ""))
    if len(entities) > 1 or len(matches) > 1:
        result.blocker = "chain_entity_assignment_ambiguous"
    elif kind in {"protein", "nucleic", "polymer"}:
        declared = [row for row in _rows(block, "_entity_poly_seq.") if entity and row.get("entity_id") == entity]
        _polymer(result, atoms, polymer, declared, text)
    else:
        result.monomers = tuple(sorted(names))
    return result


def _disulfide_annotation(row: dict[str, str]) -> bool:
    kind = row.get("conn_type_id", "").casefold()
    return kind in {"disulf", "disulfide"} or (
        kind == "covale"
        and all(
            (row.get(f"{side}_label_comp_id") or row.get(f"{side}_auth_comp_id", "")).upper() == "CYS"
            and (row.get(f"{side}_label_atom_id") or row.get(f"{side}_auth_atom_id", "")).upper() == "SG"
            for side in ("ptnr1", "ptnr2")
        )
    )


def _disulfide_partner(
    row: dict[str, str], side: str, proteins: dict[str, Component], by_chain: dict[str, list[dict]]
) -> tuple[DisulfideEndpoint | None, set[str]]:
    """Resolve a named endpoint to the model's native label sequence numbering."""
    label_chain = row.get(f"{side}_label_asym_id", "")
    auth_chain = row.get(f"{side}_auth_asym_id", "")
    if label_chain:
        chains = {label_chain} & proteins.keys()
    elif auth_chain:
        chains = {
            chain for chain in proteins if any(atom.get("auth_asym_id") == auth_chain for atom in by_chain[chain])
        }
    else:
        chains = set()
    label_seq = row.get(f"{side}_label_seq_id", "")
    if label_seq:
        try:
            positions = {(chain, int(label_seq)) for chain in chains}
        except ValueError:
            return None, chains
    else:
        auth_seq = row.get(f"{side}_auth_seq_id", "")
        ins_code = row.get(f"pdbx_{side}_PDB_ins_code", "")
        positions = {
            (chain, int(atom["label_seq_id"]))
            for chain in chains
            if not proteins[chain].blocker
            for atom in by_chain[chain]
            if auth_seq
            and atom.get("auth_seq_id") == auth_seq
            and (not auth_chain or atom.get("auth_asym_id") == auth_chain)
            and (not ins_code or atom.get("pdbx_PDB_ins_code") == ins_code)
        }
    if len(positions) != 1:
        return None, chains
    ((chain, pos),) = positions
    item = proteins[chain]
    if (
        item.blocker
        or not 1 <= pos <= len(item.monomers)
        or item.monomers[pos - 1] != "CYS"
        or any(row.get(f"{side}_{field}", "").upper() not in {"", "CYS"} for field in ("label_comp_id", "auth_comp_id"))
        or any(row.get(f"{side}_{field}", "").upper() not in {"", "SG"} for field in ("label_atom_id", "auth_atom_id"))
        or row.get(f"{side}_symmetry", "1_555") != "1_555"
        or row.get(f"pdbx_{side}_label_alt_id", "")
    ):
        return None, chains
    return (chain, pos), chains


def _record_disulfides(block: gemmi.cif.Block, components: list[Component], by_chain: dict[str, list[dict]]) -> None:
    """Record explicit bonds only. Missing connection records leave bonding untested."""
    proteins = {item.chain: item for item in components if item.modality in {"protein", "peptide"}}
    if not proteins:
        return
    pairs: set[DisulfidePair] = set()
    ambiguous: set[str] = set()
    for row in _rows(block, "_struct_conn."):
        if not _disulfide_annotation(row):
            continue
        left, left_chains = _disulfide_partner(row, "ptnr1", proteins, by_chain)
        right, right_chains = _disulfide_partner(row, "ptnr2", proteins, by_chain)
        if left is None or right is None or left == right:
            ambiguous.update(left_chains | right_chains)
            continue
        pairs.add((left, right) if left < right else (right, left))

    # A cysteine can have at most one disulfide partner. Reversed and repeated
    # annotations are deduplicated above; distinct partners are conflicting.
    occurrences = Counter(endpoint for pair in pairs for endpoint in pair)
    for pair in sorted(pairs):
        chains = {endpoint[0] for endpoint in pair}
        if any(occurrences[endpoint] > 1 for endpoint in pair):
            ambiguous.update(chains)
        else:
            for chain in chains:
                proteins[chain].disulfide_pairs += (pair,)
    for chain, item in proteins.items():
        if chain in ambiguous:
            item.disulfide_basis = "ambiguous"
        elif item.disulfide_pairs:
            item.disulfide_basis = "cif_annotated"
        elif item.sequence_status == "exact" and not item.blocker and "C" not in item.sequence:
            item.disulfide_basis = "no_cysteine"
        else:
            item.disulfide_basis = "unrecorded"


def _ligand_graph(
    block: gemmi.cif.Block, component: Component, atoms: list[dict], nomination: Chem.Mol | None = None
) -> Chem.Mol:
    """Read explicit CIF bonds and charges, retaining the saved coordinates."""
    from rdkit import Chem

    if len(component.monomers) != 1 or component.monomers[0] in _UNKNOWN:
        raise ValueError("ligand_component_identity_unresolved")
    name = component.monomers[0]
    declared_rows = [row for row in _rows(block, "_chem_comp_atom.") if row.get("comp_id") == name]
    declared = {row["atom_id"]: row for row in declared_rows}
    if len(declared_rows) != len(declared):
        raise ValueError("ligand_component_inventory_mismatch")
    bonds = [row for row in _rows(block, "_chem_comp_bond.") if row.get("comp_id") == name]
    orders = {
        "SING": Chem.BondType.SINGLE,
        "DOUB": Chem.BondType.DOUBLE,
        "TRIP": Chem.BondType.TRIPLE,
        "AROM": Chem.BondType.AROMATIC,
        "DELO": Chem.BondType.AROMATIC,
    }
    if (
        any(row.get("label_alt_id") for row in atoms)
        or len({(row.get("auth_seq_id"), row.get("label_seq_id")) for row in atoms}) > 1
    ):
        raise ValueError("ligand_conformer_or_residue_ambiguous")
    molecule = Chem.RWMol()
    indexes = {}
    positions = []
    charges = {}
    hydrogens = {row["label_atom_id"] for row in atoms if row["type_symbol"].upper() == "H"}
    hydrogens.update(name for name, row in declared.items() if row.get("type_symbol", "").upper() == "H")
    for row in atoms:
        atom_id = row["label_atom_id"]
        if atom_id in hydrogens:
            continue
        if atom_id in indexes:
            raise ValueError("ligand_atom_identity_ambiguous")
        element = row["type_symbol"].capitalize()
        atom = Chem.Atom("H" if element == "D" else element)
        if element == "D":
            atom.SetIsotope(2)
        saved = declared.get(atom_id, {})
        if saved.get("type_symbol") and saved["type_symbol"].capitalize() != element:
            raise ValueError("ligand_component_inventory_mismatch")
        charge, declared_charge = row.get("pdbx_formal_charge", ""), saved.get("charge", "")
        if charge and declared_charge and int(charge) != int(declared_charge):
            raise ValueError("ligand_charge_mismatch")
        known_charge = int(charge or declared_charge) if charge or declared_charge else None
        if known_charge is not None:
            atom.SetFormalCharge(known_charge)
        indexes[atom_id] = molecule.AddAtom(atom)
        charges[indexes[atom_id]] = known_charge
        positions.append(tuple(float(row["Cartn_" + axis]) for axis in "xyz"))
    missing = set(declared) - indexes.keys() - hydrogens
    if missing:
        raise ValueError("ligand_component_inventory_mismatch")
    for row in bonds:
        left, right = row["atom_id_1"], row["atom_id_2"]
        if left in hydrogens or right in hydrogens:
            continue
        if left not in indexes or right not in indexes:
            if {left, right} - indexes.keys() <= missing:
                continue
            raise ValueError("ligand_bond_atom_unresolved")
        order = (
            Chem.BondType.AROMATIC
            if row.get("pdbx_aromatic_flag") == "Y"
            else orders.get(row.get("value_order", "").upper())
        )
        if order is None or molecule.GetBondBetweenAtoms(indexes[left], indexes[right]) is not None:
            raise ValueError("ligand_bond_order_unresolved")
        molecule.AddBond(indexes[left], indexes[right], order)
    if not indexes or (len(indexes) > 1 and (not bonds or len(Chem.GetMolFrags(molecule)) != 1)):
        raise ValueError("ligand_bond_graph_missing_or_disconnected")
    for row in _rows(block, "_struct_conn."):
        left, right = row.get("ptnr1_label_asym_id"), row.get("ptnr2_label_asym_id")
        if left != right and component.chain in (left, right) and row.get("conn_type_id", "").startswith("covale"):
            raise ValueError("ligand_covalent_context_requires_review")
    conformer = Chem.Conformer(len(indexes))
    for index, position in enumerate(positions):
        conformer.SetAtomPosition(index, position)
    conformer.Set3D(True)
    molecule.AddConformer(conformer)
    if nomination is not None:
        # The CIF may give a complete bonded heavy-atom graph without formal
        # charges. Match the saved graph before borrowing its exact charge form.
        query = Chem.RWMol()
        for atom in molecule.GetAtoms():
            isotope = str(atom.GetIsotope()) if atom.GetIsotope() else ""
            query.AddAtom(Chem.AtomFromSmarts(f"[{isotope}#{atom.GetAtomicNum()}]"))
        for bond in molecule.GetBonds():
            query.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondType())
        if nomination.GetNumAtoms() != molecule.GetNumAtoms() or nomination.GetNumBonds() != molecule.GetNumBonds():
            raise ValueError("ligand_nomination_graph_mismatch")
        identity = Chem.MolToSmiles(nomination, isomericSmiles=True)
        matched = None
        for mapping in nomination.GetSubstructMatches(query, uniquify=False, maxMatches=512):
            if any(
                charge is not None and nomination.GetAtomWithIdx(mapping[idx]).GetFormalCharge() != charge
                for idx, charge in charges.items()
            ):
                continue
            form = Chem.Mol(nomination)
            form.RemoveAllConformers()
            geometry = Chem.Conformer(len(mapping))
            geometry.Set3D(True)
            for idx, atom_idx in enumerate(mapping):
                geometry.SetAtomPosition(atom_idx, positions[idx])
            form.AddConformer(geometry)
            Chem.AssignStereochemistryFrom3D(form, replaceExistingTags=True)
            if Chem.MolToSmiles(form, isomericSmiles=True) == identity:
                matched = form, {name: mapping[idx] for name, idx in indexes.items()}
                break
        if matched is None:
            raise ValueError("ligand_nomination_graph_mismatch")
        molecule, indexes = matched
    else:
        if any(charge is None for charge in charges.values()):
            raise ValueError("ligand_charge_unrecorded")
        Chem.SanitizeMol(molecule)
        Chem.AssignStereochemistryFrom3D(molecule, replaceExistingTags=True)
    for atom_id, index in indexes.items():
        declared_stereo = declared.get(atom_id, {}).get("pdbx_stereo_config", "").upper()
        atom = molecule.GetAtomWithIdx(index)
        if declared_stereo in {"R", "S"} and (
            not atom.HasProp("_CIPCode") or atom.GetProp("_CIPCode") != declared_stereo
        ):
            raise ValueError("ligand_stereochemistry_mismatch")
    for row in bonds:
        left, right = row["atom_id_1"], row["atom_id_2"]
        stereo = row.get("pdbx_stereo_config", "").upper()
        if stereo in {"E", "Z"} and left in indexes and right in indexes:
            bond = molecule.GetBondBetweenAtoms(indexes[left], indexes[right])
            expected = Chem.BondStereo.STEREOE if stereo == "E" else Chem.BondStereo.STEREOZ
            if bond.GetStereo() != expected:
                raise ValueError("ligand_stereochemistry_mismatch")
    for row in _rows(block, "_chem_comp."):
        charge = row.get("pdbx_formal_charge", "")
        if row.get("id") == name and charge and int(charge) != Chem.GetFormalCharge(molecule):
            raise ValueError("ligand_charge_mismatch")
    return Chem.RemoveHs(molecule)


def _saved_mol(directory: Path, example: str) -> Path | None:
    """Find one explicitly named drawing for the same saved molecular nomination."""
    if not example or not re.fullmatch(r"[A-Za-z0-9_.-]+", example) or example in {".", ".."}:
        return None
    paths = [directory / f"{example}.mol"]
    samples = directory / "inference_samples" / example
    paths.extend((samples / f"{example}.mol", samples / "ligand.mol"))
    present = [path for path in paths if path.is_file() and path.resolve() == path.absolute()]
    if len(present) > 1:
        raise ValueError("ligand_mol_nomination_ambiguous")
    return present[0] if present else None


def _ligand(directory: Path, name: str, block: gemmi.cif.Block, item: Component, atoms: list[dict]) -> None:
    try:
        from rdkit import Chem

        nominations = []
        scope, rows, blocker = ligand_inputs.read_smiles_candidates(directory)
        if blocker:
            raise ValueError("ligand_nomination_unreadable")
        saved = ligand_inputs.unique_named_smiles(rows or [], name if scope == "candidate_table" else "run_ligand")
        if saved:
            nomination = ligand_inputs.parse_nominated_smiles(saved, Chem, remove_hs=True)
            if nomination is None:
                raise ValueError("ligand_nomination_graph_mismatch")
            nominations.append(nomination)
            item.nominations.append(
                (directory / ("ligand_candidates.tsv" if scope == "candidate_table" else "ligand_smiles.txt"), saved)
            )
        sdf = directory / "ligand_candidates.sdf"
        if sdf.is_file():
            matches = [row for row in ligand_inputs.read_sdf_candidates(sdf) if row[0] == name]
            if matches:
                if len(matches) != 1 or matches[0][2]:
                    raise ValueError("ligand_sdf_nomination_ambiguous")
                mol = Chem.MolFromMolBlock(matches[0][1], removeHs=True, strictParsing=True)
                if mol is None:
                    raise ValueError("ligand_nomination_graph_mismatch")
                nominations.append(mol)
                item.nominations.append((sdf, matches[0][1] + "$$$$\n"))
        if mol_file := _saved_mol(directory, name):
            original = mol_file.read_text(encoding="utf-8-sig")
            mol = Chem.MolFromMolBlock(original, removeHs=True, strictParsing=True)
            if mol is None:
                raise ValueError("ligand_nomination_graph_mismatch")
            nominations.append(mol)
            item.nominations.append((mol_file, original))
        if len({Chem.MolToSmiles(mol, isomericSmiles=True) for mol in nominations}) > 1:
            raise ValueError("ligand_nomination_graph_mismatch")
        molecule = _ligand_graph(block, item, atoms, nominations[0] if nominations else None)
        identity = Chem.MolToSmiles(molecule, isomericSmiles=True)
        if any(stereo.specified != Chem.StereoSpecified.Specified for stereo in Chem.FindPotentialStereo(molecule)):
            raise ValueError("ligand_stereochemistry_unresolved")
        item.smiles, item.charge = identity, Chem.GetFormalCharge(molecule)
        item.stereochemistry = (
            "specified in matched molecular graph" if item.nominations else "from saved CIF graph and coordinates"
        )
        item.chemistry_source = (
            "matched saved nomination and CIF" if item.nominations else "explicit CIF component graph"
        )
        item.mol = Chem.MolToMolBlock(molecule)
    except ImportError:
        item.blocker = "ligand_graph_reader_unavailable"
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        item.blocker = str(error) if re.fullmatch(r"ligand_[a-z_]+", str(error)) else "ligand_graph_unverified"


def chain_signatures(text: str, ligand_smiles: tuple[str, ...] = ()) -> dict[str, tuple]:
    """Identify a prediction's molecular chains without applying its candidate roles."""
    block = gemmi.cif.read_string(text).sole_block()
    by_chain = defaultdict(list)
    for row in _rows(block, "_atom_site."):
        by_chain[row["label_asym_id"]].append(row)
    if not by_chain:
        raise ValueError("structure_chains_absent")
    signatures = {}
    for chain, atoms in by_chain.items():
        item = _component(block, chain, atoms, text)
        if item.blocker or not item.monomers:
            raise ValueError("structure_chain_identity_unverified")
        if item.modality == "water":
            continue
        if item.modality == "ligand":
            from rdkit import Chem

            matched = set()
            for smiles in ligand_smiles:
                try:
                    graph = _ligand_graph(block, item, atoms, Chem.MolFromSmiles(smiles))
                    matched.add(Chem.MolToSmiles(graph, isomericSmiles=True))
                except (ValueError, RuntimeError, KeyError):
                    continue
            if not matched:
                graph = _ligand_graph(block, item, atoms)
                matched.add(Chem.MolToSmiles(graph, isomericSmiles=True))
            if len(matched) != 1:
                raise ValueError("ligand_graph_unverified")
            signatures[chain] = (item.modality, matched.pop())
        else:
            signatures[chain] = (item.modality, item.monomers)
    return signatures


def whole_fixed_chains(spec: Path | None) -> list[str]:
    """Only a recorded whole-chain sequence condition supplies a target role."""
    if spec is None:
        return []
    try:
        payload = yaml.safe_load(spec.read_text(encoding="utf-8"))
        sequence = payload["binder"]["conditions"]["C_SEQ"]
        selections = sequence.get(True, sequence.get("true", sequence.get("True", [])))
    except (OSError, ValueError, KeyError, TypeError, AttributeError, yaml.YAMLError):
        return []
    chains = []
    if isinstance(selections, list):
        for row in selections:
            select = row.get("select") if isinstance(row, dict) else None
            if isinstance(select, str) and (
                match := re.fullmatch(r"sel\(\s*['\"]([A-Za-z0-9_-]+)['\"]\s*\)", select.strip())
            ):
                chains.append(match.group(1))
    return list(dict.fromkeys(chains))


def identify(
    text: str,
    directory: Path,
    example: str,
    binder_kind: str,
    *,
    fixed: list[str],
    interest: str = "",
    verified_interest: bool = False,
) -> MolecularIdentity:
    """Resolve design and context chains before extracting exact designed material."""
    try:
        block = gemmi.cif.read_string(text).sole_block()
        atom_rows = _rows(block, "_atom_site.")
        if not atom_rows or len({row.get("pdbx_PDB_model_num", "1") for row in atom_rows}) != 1:
            return MolecularIdentity([], blocker="structure_has_no_single_model")
        by_chain = defaultdict(list)
        for row in atom_rows:
            if not all(row.get(key) for key in ("label_asym_id", "label_atom_id", "label_comp_id")):
                raise ValueError
            if not all(math.isfinite(float(row["Cartn_" + axis])) for axis in "xyz"):
                raise ValueError
            by_chain[row["label_asym_id"]].append(row)
        components = [_component(block, chain, atoms, text) for chain, atoms in by_chain.items()]
    except (ValueError, RuntimeError, KeyError, TypeError):
        return MolecularIdentity([], blocker="structure_unreadable_or_invalid")

    result = MolecularIdentity(components)
    labels = list(by_chain)
    targets = {_match_label(labels, chain) for chain in fixed}
    if None in targets:
        result.blocker = "conditioned_target_chain_unresolved"
        return result
    interests = {_match_label(labels, value.strip()) for value in re.split(r"[,;]", interest) if value.strip()}
    modality = {"peptide": "protein", "nucleic acid": "nucleic"}.get(binder_kind, binder_kind)
    eligible = {
        item.chain
        for item in components
        if item.modality == modality or (not modality and item.modality in {"protein", "nucleic", "ligand", "polymer"})
    }
    if targets:
        # Full-chain fixed sequence instructions identify targets, including
        # multiple designed chains of a modality. Other entities remain context.
        source_only = {
            chain
            for chain, atoms in by_chain.items()
            if all(row.get("annotation_src-component_1_atom") for row in atoms)
        }
        designed = (eligible - targets - source_only) | (interests & (eligible - targets))
        if interests and (None in interests or not interests <= designed):
            result.blocker = "designed_chain_assignment_conflicts_with_conditioning"
            return result
        result.basis, result.verified_roles = "fixed_target_sequence", True
    elif interests and None not in interests and interests <= eligible:
        designed = interests
        targets = {item.chain for item in components if item.modality == "protein" and item.chain not in designed}
        result.basis, result.verified_roles = "recorded_chain_of_interest", verified_interest
    elif not interests and len(eligible) == len(components) == 1:
        designed = eligible
        result.basis, result.verified_roles = "single_molecular_component", True
    else:
        result.blocker = "designed_chain_assignment_unresolved"
        return result
    if not designed:
        result.blocker = "designed_material_absent"
        return result
    for item in components:
        if item.chain in designed:
            item.role = "designed"
            if binder_kind == "peptide" and item.modality == "protein":
                item.modality = "peptide"
            if item.modality == "ligand" and not item.blocker:
                _ligand(directory, example, block, item, by_chain[item.chain])
        elif item.chain in targets:
            item.role = "target"
        if item.role != "designed" and item.modality == "ligand" and not item.blocker:
            try:
                from rdkit import Chem

                graph = _ligand_graph(block, item, by_chain[item.chain])
                item.smiles = Chem.MolToSmiles(graph, isomericSmiles=True)
                item.charge = Chem.GetFormalCharge(graph)
                item.chemistry_source = "explicit CIF component graph"
            except (ImportError, ValueError, RuntimeError, KeyError):
                item.blocker = "context_chemistry_graph_unverified"
    _record_disulfides(block, components, by_chain)
    blockers = sorted({item.blocker for item in result.designed if item.blocker})
    if blockers:
        result.blocker = ", ".join(blockers)
    return result
