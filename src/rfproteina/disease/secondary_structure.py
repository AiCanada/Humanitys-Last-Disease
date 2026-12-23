"""Display-only protein conformations and chemical components in PDB and mmCIF."""

from __future__ import annotations

import io
import math
import re
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from itertools import repeat
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import gemmi
    import numpy as np
    from biotite.structure.io.pdbx import CIFBlock, CIFCategory

_MISSING = {"", ".", "?"}
_AMINO_ACIDS = frozenset(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL SEC PYL MSE".split()
)
_PEPTIDES = {"polypeptide(l)", "polypeptide(d)"}
_WATER_COMPONENTS = {"HOH", "DOD", "WAT", "H2O"}
_CIF = 0
_PSEA = 1
_PDB = 2
# Biotite P-SEA's 5.2 Å contact grid uses a pointer and a 32-bit count per cell.
# Bound its dense allocation to about 48 MB for each optional viewer estimate.
_MAX_PSEA_GRID_CELLS = 4_000_000


def _column(table: CIFCategory, name: str) -> Iterable[str]:
    if name in table:
        return table[name].as_array(str)
    return repeat("", table.row_count)


@dataclass(slots=True)
class _Residue:
    rows: list[int] = field(default_factory=list)
    observed_spans: list[int] = field(default_factory=list)
    ca: tuple[float, float, float] | None = None
    ca_row: int | None = None
    ca_rank: tuple[float, bool, bool, str] | None = None


_Chain = dict[int, _Residue]
_RangeEvent = tuple[int, str, int]
_Assignment = tuple[str, int]


def _extend_span(spans: list[int], row: int) -> None:
    if spans and spans[-1] == row - 1:
        spans[-1] = row
    else:
        spans.extend((row, row))


def _coordinate_models(atoms: CIFCategory) -> dict[str, list[int]]:
    """Index all atom rows by deposited model, including unassigned residues and HETATM rows."""
    models: dict[str, list[int]] = defaultdict(list)
    if "pdbx_PDB_model_num" in atoms:
        for serial, model in enumerate(atoms["pdbx_PDB_model_num"].as_array(str)):
            _extend_span(models[model if model not in _MISSING else "1"], serial)
    return models


def _model_atom_tables(text: str, models: dict[str, list[int]]) -> dict[str, str | list[str]]:
    """Serialize each model before WebGL bond inference, retaining raw atom tokens and their order."""
    import gemmi

    source = gemmi.cif.read_string(text).sole_block()
    atoms = source.find_mmcif_category("_atom_site.")
    # These are the shared coordinate-system and symmetry records used by the vendored CIF reader.
    shared = gemmi.cif.Block(source.name)
    for prefix in ("_cell.", "_symmetry_equiv.", "_pdbx_struct_oper_list."):
        if source.find_mmcif_category(prefix):
            shared.set_mmcif_category(prefix, source.get_mmcif_category(prefix, raw=True), raw=True)

    tags = list(atoms.tags)
    if not tags:
        raise ValueError("The ensemble has no readable atom table.")
    bodies = []
    header = ""
    for spans in models.values():
        frame = gemmi.cif.Block("frame")
        loop = frame.init_loop("", tags)
        for first, last in zip(spans[::2], spans[1::2], strict=True):
            for index in range(first, last + 1):
                loop.add_row(list(atoms[index]))
        # Split the writer's own loop declaration, never the source lines or serialized row values.
        declaration, tag_line, body = frame.as_string().partition("\n" + tags[-1] + "\n")
        if not tag_line:
            raise ValueError("The ensemble atom table could not be serialized.")
        if not header:
            header = shared.as_string() + declaration.partition("\n")[2] + tag_line
        bodies.append(body)
    return {"header": header, "bodies": bodies}


def _identity_map(block: CIFBlock, category: str, key: str, field_name: str) -> dict[str, str | None]:
    """Preserve unique declarations. A conflicting ID stays ambiguous in any row order."""
    values: dict[str, str | None] = {}
    if category not in block:
        return values
    table = block[category]
    for identifier, value in zip(_column(table, key), _column(table, field_name), strict=True):
        if identifier in _MISSING or value in _MISSING:
            continue
        if field_name == "type":
            value = value.strip().casefold()
        if values.setdefault(identifier, value) != value:
            values[identifier] = None
    return values


def _protein_residues(block: CIFBlock) -> dict[tuple[str, str], _Chain]:
    entities = _identity_map(block, "entity", "id", "type")
    poly_types = _identity_map(block, "entity_poly", "entity_id", "type")
    asym_entities = _identity_map(block, "struct_asym", "id", "entity_id")
    atoms = block["atom_site"]
    names = ("group_PDB", "pdbx_PDB_model_num", "label_asym_id", "label_seq_id", "label_entity_id",
             "label_comp_id", "label_atom_id", "type_symbol", "label_alt_id", "occupancy",
             "Cartn_x", "Cartn_y", "Cartn_z")
    chains = defaultdict(dict)
    for serial, row in enumerate(zip(*(_column(atoms, name) for name in names), strict=True)):
        group, model, chain, seq, entity, comp, atom, elem, alt, occupancy, x, y, z = row
        if group.upper() not in {"", "ATOM", "HETATM"} or chain in _MISSING or not seq.isascii() or not seq.isdecimal():
            continue
        chain_entity = asym_entities.get(chain, "")
        if chain_entity is None:
            continue
        if entity in _MISSING:
            entity = chain_entity
        elif chain_entity not in _MISSING and chain_entity != entity:
            continue
        if entity in entities and entities[entity] != "polymer":
            continue
        if poly_types and entity not in _MISSING:
            if poly_types.get(entity) not in _PEPTIDES:
                continue
        elif group.upper() == "HETATM" or comp.upper() not in _AMINO_ACIDS:
            continue
        try:
            number = int(seq)
        except ValueError:
            continue
        chain_residues = chains[model if model not in _MISSING else "1", chain]
        if number not in chain_residues:
            chain_residues[number] = _Residue()
        residue = chain_residues[number]
        residue.rows.append(serial)
        try:
            weight = 1.0 if occupancy in _MISSING else float(occupancy)
            xyz = (float(x), float(y), float(z))
        except ValueError:
            continue
        if not math.isfinite(weight) or weight <= 0 or not all(map(math.isfinite, xyz)):
            continue
        _extend_span(residue.observed_spans, serial)
        if atom != "CA" or (elem not in _MISSING and elem.upper() != "C"):
            continue
        # Choose the most occupied alpha carbon; resolve ties independently of atom order.
        rank = (-weight, alt not in _MISSING, alt != "A", alt)
        if residue.ca_rank is None or rank < residue.ca_rank:
            residue.ca_rank, residue.ca, residue.ca_row = rank, xyz, serial
        elif rank == residue.ca_rank and residue.ca != xyz:
            residue.ca = None
            residue.ca_row = None
    return chains


def _conformation(kind: str) -> str | None:
    kind = kind.upper()
    if kind.startswith("HELX_") and kind.endswith("_P"):
        return "H"
    if kind in {"STRN", "STRN_P"}:
        return "E"
    if kind in {"BEND", "OTHER"} or (kind.startswith("TURN_") and kind.endswith("_P")):
        return "C"
    return None


def _range_events(block: CIFBlock) -> dict[tuple[str | None, str], list[_RangeEvent]]:
    from biotite.file import DeserializationError

    events = defaultdict(list)
    for category in ("struct_conf", "struct_sheet_range"):
        # Categories are lazily deserialized. A corrupt sheet loop has no bearing
        # on a readable helix record or on the coordinates for an estimate.
        try:
            table = block[category]
        except (KeyError, DeserializationError):
            continue
        names = ("beg_label_asym_id", "end_label_asym_id", "beg_label_seq_id", "end_label_seq_id",
                 "conf_type_id", "pdbx_PDB_model_num")
        for chain, end_chain, start, end, kind, model in zip(*(_column(table, key) for key in names), strict=True):
            code = "E" if category == "struct_sheet_range" else _conformation(kind)
            if not code or chain != end_chain or chain in _MISSING:
                continue
            try:
                first, last = int(start), int(end)
            except ValueError:
                continue
            if first <= last:
                changes = events[None if model in _MISSING else model, chain]
                changes.extend(((first, code, 1), (last + 1, code, -1)))
    return events


def _connected(left: _Residue, right: _Residue) -> bool:
    if left.ca is None or right.ca is None:
        return False
    # Include the shorter cis-peptide spacing; reject collapsed bonds and jumps.
    return 2.5 <= math.dist(left.ca, right.ca) <= 4.5


def _trace_segments(residues: _Chain, numbers: Sequence[int]) -> Iterator[list[int]]:
    segment = []
    for number in numbers:
        ca = residues[number].ca
        if segment and (number != segment[-1] + 1 or not _connected(residues[segment[-1]], residues[number])):
            yield segment
            segment = []
        if ca is not None:
            segment.append(number)
    if segment:
        yield segment


def _psea_coordinates(xyz: np.ndarray) -> np.ndarray | None:
    import numpy as np

    def fits_grid(points: np.ndarray) -> bool:
        return math.prod(int(span / 5.2) + 1 for span in np.ptp(points, axis=0)) <= _MAX_PSEA_GRID_CELLS

    # Remove large translations before converting to the float32 AtomArray.
    xyz = xyz - xyz[0]
    if fits_grid(xyz):
        return xyz
    # An obliquely oriented fibril can enclose an enormous empty box. Try its
    # principal axes first, preserving handedness for the dihedral calculation.
    xyz -= xyz.mean(axis=0)
    _, axes = np.linalg.eigh(xyz.T @ xyz)
    if np.linalg.det(axes) < 0:
        axes[:, 0] *= -1
    rotated = xyz @ axes
    return rotated if fits_grid(rotated) else None


def _chain_assignments(
    residues: _Chain, numbers: Sequence[int], events: Iterable[_RangeEvent],
) -> dict[int, _Assignment | None]:
    import numpy as np
    from biotite.structure import AtomArray, annotate_sse

    # A sweep over observed residue IDs avoids expanding an annotation across
    # a potentially very large gap or allocating by the highest sequence ID.
    active = Counter()
    event_iter = iter(sorted(events))
    event = next(event_iter, None)
    result = {}
    for number in numbers:
        while event and event[0] <= number:
            _, code, delta = event
            active[code] += delta
            if not active[code]:
                del active[code]
            event = next(event_iter, None)
        if active:
            # Overlapping incompatible records cannot establish one assignment.
            result[number] = (next(iter(active)), _CIF) if len(active) == 1 else None
    for segment in _trace_segments(residues, numbers):
        if len(segment) <= 5 or all(n in result for n in segment):
            continue
        xyz = _psea_coordinates(np.asarray([residues[n].ca for n in segment]))
        if xyz is None:
            continue
        trace = AtomArray(len(segment))
        # P-SEA uses only CA geometry. Protein identity was checked above;
        # a uniform peptide residue name also handles modified amino acids.
        trace.atom_name[:] = "CA"
        trace.res_name[:] = "ALA"
        trace.res_id[:] = range(1, len(segment) + 1)
        trace.coord[:] = xyz
        bonds = np.diff(trace.coord, axis=0)
        bends = np.linalg.norm(np.cross(bonds[:-1], bonds[1:]), axis=1)
        if not np.any(bends > 1e-6):
            continue
        codes = {"a": "H", "b": "E", "c": "C"}
        try:
            with np.errstate(invalid="ignore", divide="ignore"):
                estimates = annotate_sse(trace)
        except (ValueError, FloatingPointError):
            # A failed optional estimate leaves the other segments and deposits intact.
            continue
        # An exactly straight or folded-back triplet has an undefined dihedral.
        estimates[1:-1][bends <= 1e-6] = ""
        for number, value in zip(segment, estimates, strict=True):
            if number not in result and value in codes:
                result[number] = (codes[value], _PSEA)
    return result


@dataclass(slots=True)
class _Component:
    spans: list[int] = field(default_factory=list)
    het_spans: list[int] = field(default_factory=list)
    atoms: set[tuple[str, str]] = field(default_factory=set)


def _component_residues(block: CIFBlock) -> list[list]:
    """Locate observed components by entity and residue instance, including mixed record types."""
    import gemmi

    entities = _identity_map(block, "entity", "id", "type")
    asym = _identity_map(block, "struct_asym", "id", "entity_id")
    kinds = _identity_map(block, "chem_comp", "id", "type")
    parents = _identity_map(block, "chem_comp", "id", "mon_nstd_parent_comp_id")
    if "pdbx_struct_mod_residue" in block:
        table = block["pdbx_struct_mod_residue"]
        modified = set(zip(*(_column(table, name) for name in (
            "label_asym_id", "label_seq_id", "label_comp_id",
        )), strict=True))
    else:
        modified = set()
    atoms = block["atom_site"]
    names = ("group_PDB", "label_comp_id", "label_asym_id", "label_entity_id", "label_seq_id",
             "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "pdbx_PDB_model_num",
             "type_symbol", "label_atom_id", "occupancy", "Cartn_x", "Cartn_y", "Cartn_z")
    columns = [_column(atoms, name) for name in names]
    het_names = {name for group, name in zip(*columns[:2], strict=True) if group.upper() == "HETATM"}
    # Missing columns are generated lazily and may have been consumed by the name scan.
    columns[:2] = [_column(atoms, name) for name in names[:2]]
    groups = {}
    for serial, row in enumerate(zip(*columns, strict=True)):
        group, comp, chain, entity, seq, auth_chain, auth, ins, model, elem, atom, occupancy, x, y, z = row
        if comp in _MISSING:
            continue
        chain_entity = asym.get(chain, "")
        consistent = chain_entity is not None and (
            entity in _MISSING or chain_entity in _MISSING or entity == chain_entity
        )
        if entity in _MISSING:
            entity = chain_entity
        entity_type = entities.get(entity, "") if consistent else None
        chem_type = kinds.get(comp) or ""
        nonpolymer = entity_type in {"non-polymer", "branched", "water"} or (
            entity_type == "" and seq in _MISSING and (chem_type == "non-polymer" or comp.upper() in _WATER_COMPONENTS)
        )
        if not nonpolymer and comp not in het_names:
            continue
        try:
            weight = 1.0 if occupancy in _MISSING else float(occupancy)
            if not math.isfinite(weight) or weight <= 0 or not all(math.isfinite(float(v)) for v in (x, y, z)):
                continue
        except ValueError:
            continue
        chain = (auth_chain if auth_chain not in _MISSING else "") if chain in _MISSING else chain
        auth = seq if auth in _MISSING else auth
        # Distinct unnumbered molecules cannot safely be merged solely by component ID.
        key = (model if model not in _MISSING else "1", chain, auth, ins, comp, seq, auth_chain,
               entity_type, nonpolymer, serial if auth in _MISSING else None)
        if key not in groups:
            groups[key] = _Component()
        component = groups[key]
        _extend_span(component.spans, serial)
        if group.upper() == "HETATM":
            _extend_span(component.het_spans, serial)
        component.atoms.add((atom, elem.upper()))

    result = []
    for (model, chain, auth, ins, comp, seq, _, entity_type, nonpolymer, _), component in groups.items():
        if not nonpolymer and not component.het_spans:
            continue
        name = comp.upper()
        if entity_type == "polymer":
            info = gemmi.find_tabulated_residue(name)
            modified_monomer = (info.is_amino_acid() or info.is_nucleic_acid()) and not info.is_standard()
            kind = "modified" if parents.get(comp) or (chain, seq, comp) in modified or modified_monomer else "hetero"
        elif entity_type == "water" or name in _WATER_COMPONENTS:
            kind = "water"
        elif len(component.atoms) == 1 and next(iter(component.atoms))[1] == name and (
            gemmi.Element(name).is_metal or name in {"F", "CL", "BR", "I"}
        ):
            kind = "ion"
        elif nonpolymer or (entity_type == "" and seq in _MISSING):
            kind = "ligand"
        else:
            kind = "hetero"
        het = "all" if component.het_spans == component.spans else component.het_spans or "none"
        number = (auth if auth not in _MISSING else "") + (ins if ins not in _MISSING else "")
        result.append([component.spans[0], model, chain, number, component.spans, kind, comp, het])
    return result


def _pdb_display(text: str) -> tuple[str, list[list[int]]]:
    """Normalize legacy records solely for rendering. Retain original files for downloads."""
    import gemmi

    lines = text.splitlines()
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            try:
                if len(line) < 54 or not all(math.isfinite(float(line[i:i + 8])) for i in (30, 38, 46)):
                    raise ValueError
            except ValueError:
                raise ValueError("A PDB atom has missing or invalid coordinates.") from None
    try:
        structure = gemmi.read_pdb_string(text)
        if not any(model.count_atom_sites() for model in structure):
            raise ValueError("The PDB contains no coordinate records.")
        structure.setup_entities()
        structure.assign_label_seq_id(True)
        document = structure.make_mmcif_document()
        _restore_pdb_record_types(lines, structure, document.sole_block())
        cif = document.as_string()
    except RuntimeError as error:
        raise ValueError("The PDB coordinate records could not be read.") from error
    return cif, _pdb_bonds(lines, structure)


def _restore_pdb_record_types(lines: Sequence[str], structure: gemmi.Structure, block: gemmi.cif.Block) -> None:
    """Gemmi stores ATOM/HETATM per residue. Retain the deposited type for mixed residues."""
    from biotite.structure.io.pdb.hybrid36 import decode_hybrid36

    residue_types = {}
    mixed = set()
    model = 0
    for line in lines:
        if line.startswith("MODEL "):
            model += 1
        if line.startswith(("ATOM  ", "HETATM")):
            residue = (model or 1, line[17:27])
            if residue_types.setdefault(residue, line[:6]) != line[:6]:
                mixed.add(residue)
    if not mixed:
        return
    flags = {}
    model = 0
    for line in lines:
        if line.startswith("MODEL "):
            model += 1
        if line.startswith(("ATOM  ", "HETATM")) and (model or 1, line[17:27]) in mixed:
            try:
                serial = decode_hybrid36(line[6:11].strip())
                seq = decode_hybrid36(line[22:26].strip())
            except ValueError:
                continue
            key = (model or 1, line[20:22].strip(), seq, line[26:27].strip(), line[17:20].strip(),
                   serial, line[12:16].strip(), line[16:17].strip())
            flags[key] = line[:6].strip()
    records = block.find_values("_atom_site.group_PDB")
    row = 0
    for model, atoms in enumerate(structure, 1):
        for chain in atoms:
            for residue in chain:
                for atom in residue:
                    key = (model, chain.name, residue.seqid.num, residue.seqid.icode.strip(), residue.name,
                           atom.serial, atom.name, atom.altloc.strip(" \0"))
                    if key in flags:
                        records[row] = flags[key]
                    row += 1


def _pdb_bonds(lines: Sequence[str], structure: gemmi.Structure) -> list[list[int]]:
    """Map covalent CONECT fields to normalized CIF row IDs, within the appropriate model."""
    if not any(line.startswith(("CONECT", "REMARK 950 HUMAN BOND ")) for line in lines):
        return []
    from biotite.structure.io.pdb.hybrid36 import decode_hybrid36

    serials = {}
    row = 0
    for model_index, model in enumerate(structure, 1):
        lookup = {}
        for chain in model:
            for residue in chain:
                for atom in residue:
                    lookup[atom.serial] = None if atom.serial in lookup else row
                    row += 1
        serials[model_index] = lookup
    bonds = {}
    model_index = 0
    in_model = False
    for line in lines:
        if line.startswith("MODEL "):
            model_index += 1
            in_model = True
        elif line.startswith("ENDMDL"):
            in_model = False
        elif line.startswith("CONECT"):
            try:
                start = decode_hybrid36(line[6:11].strip())
                targets = Counter(
                    decode_hybrid36(field) for i in range(11, 31, 5) if (field := line[i:i + 5].strip())
                )
            except ValueError:
                continue
            models = (serials.get(model_index, {}),) if in_model else serials.values()
            for lookup in models:
                first = lookup.get(start)
                if first is None:
                    continue
                for target, order in targets.items():
                    last = lookup.get(target)
                    if last is not None and first != last and order <= 3:
                        pair = (min(first, last), max(first, last))
                        bonds[pair] = max(order, bonds.get(pair, 0))
    # PDB cannot express an explicit absence in CONECT. The editor stores
    # overrides by frame ordinal and serial number, never by display index.
    for line in lines:
        match = re.fullmatch(r"REMARK 950 HUMAN BOND (\d{1,6}) (\d{1,5}) (\d{1,5}) ([0-3])\s*", line)
        if match:
            frame, a, b, order = map(int, match.groups())
            lookup = serials.get(frame, {})
            left, right = lookup.get(a), lookup.get(b)
            if left is not None and right is not None and left != right:
                bonds[min(left, right), max(left, right)] = order
    return [[a, b, order] for (a, b), order in sorted(bonds.items())]


def pdb_view_cif(text: str) -> str:
    """Return a display CIF for PDB text, or pass an existing CIF through."""
    from rfproteina.disease.results_compare import looks_like_pdb

    return _pdb_display(text)[0] if looks_like_pdb(text) else text


_VIEW_CATEGORIES = {
    "_atom_site", "_entity", "_entity_poly", "_struct_asym", "_chem_comp",
    "_pdbx_struct_mod_residue", "_struct_conf", "_struct_sheet_range",
}
_VIEW_FIELDS = {
    name.lower(): name for name in (
        "id type entity_id mon_nstd_parent_comp_id group_PDB type_symbol label_atom_id label_alt_id "
        "label_comp_id label_asym_id label_entity_id label_seq_id auth_atom_id auth_comp_id auth_asym_id "
        "auth_seq_id Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv pdbx_formal_charge pdbx_PDB_ins_code "
        "pdbx_PDB_model_num beg_label_asym_id end_label_asym_id beg_label_seq_id end_label_seq_id "
        "conf_type_id sheet_id"
    ).split()
}
# Skip semicolon-delimited data; a literal "LOOP_" on its own line is common in examples.
_CIF_DECLARATION = re.compile(r"^;.*?^;[^\n]*|^[ \t]*(data_|loop_|_\w+\.\w+)", re.M | re.S | re.I)


def _view_tag(tag: str) -> str:
    category, dot, name = tag.partition(".")
    if not dot:
        return tag.lower()
    if category.lower() not in _VIEW_CATEGORIES:
        return tag
    return category.lower() + dot + _VIEW_FIELDS.get(name.lower(), name)


def _uploaded_cif_case(text: str) -> str:
    """Reserialize variant declarations for case-sensitive readers without editing data tokens."""
    if not any((tag := match[1]) and tag != _view_tag(tag) for match in _CIF_DECLARATION.finditer(text)):
        return text
    import gemmi

    try:
        doc = gemmi.cif.read_string(text)
        block = doc.sole_block()
        for prefix in block.get_mmcif_category_names():
            if prefix[:-1].lower() not in _VIEW_CATEGORIES:
                continue
            tags = block.find_mmcif_category(prefix).tags
            if all(tag == _view_tag(tag) for tag in tags):
                continue
            columns = block.get_mmcif_category(prefix, raw=True)
            # Raw CIF values retain quoting, missing-value markers and multiline strings.
            block.set_mmcif_category(prefix.lower(), {
                _view_tag(prefix + name).partition(".")[2]: values for name, values in columns.items()
            }, raw=True)
        return doc.as_string()
    except (RuntimeError, ValueError) as error:
        raise ValueError("Could not read a single CIF coordinate block.") from error


def secondary_structure_view(text: str, *, require_coordinates: bool = False) -> dict:
    """Index inspected components and protein conformations using rendered CIF row IDs."""
    from rfproteina.disease.results_compare import looks_like_pdb

    empty = {"secondary_structure": [], "secondary_residues": []}
    deposited_source = _CIF
    if looks_like_pdb(text):
        text, bonds = _pdb_display(text)
        empty["cif"] = text
        if bonds:
            empty["component_bonds"] = bonds
        deposited_source = _PDB
    elif require_coordinates:
        normalized = _uploaded_cif_case(text)
        if normalized != text:
            empty["cif"] = text = normalized
    if not require_coordinates and not re.search(r"_atom_site\.", text, flags=re.IGNORECASE):
        return empty
    try:
        from biotite.file import DeserializationError, InvalidFileError
        from biotite.structure.io.pdbx import CIFFile
    except ImportError as error:
        if require_coordinates:
            raise ValueError("The structure reader is unavailable.") from error
        return empty
    try:
        cif = CIFFile.read(io.StringIO(text))
        if len(cif) != 1 or "atom_site" not in cif.block:
            raise ValueError("Expected one coordinate block.")
        block = cif.block
        atoms = block["atom_site"]
        if require_coordinates:
            if not atoms.row_count:
                raise ValueError("The structure has no atoms.")
            for axis in ("Cartn_x", "Cartn_y", "Cartn_z"):
                if axis not in atoms or not all(math.isfinite(float(v)) for v in atoms[axis].as_array(str)):
                    raise ValueError("An atom has missing or invalid coordinates.")
    except (DeserializationError, InvalidFileError, ValueError, KeyError, IndexError) as error:
        if require_coordinates:
            raise ValueError("Expected one coordinate block with finite x, y and z values for each atom.") from error
        return empty
    if "_human_bond." in text:
        import gemmi

        from rfproteina.disease.edited_structures import edited_bonds

        try:
            empty["component_bonds"] = edited_bonds(gemmi.cif.read_string(text).sole_block())
        except (RuntimeError, ValueError, IndexError) as error:
            if require_coordinates:
                raise ValueError("Invalid editor bond records.") from error
    models = _coordinate_models(atoms)
    if len(models) > 1:
        empty["coordinate_models"] = [[model, spans] for model, spans in models.items()]
        try:
            empty["coordinate_model_atoms"] = _model_atom_tables(text, models)
        except (ValueError, RuntimeError, IndexError) as error:
            if require_coordinates:
                raise ValueError("Could not read the ensemble atom tables.") from error
    try:
        components = _component_residues(block)
        if components:
            empty["component_residues"] = components
    except (DeserializationError, InvalidFileError, ValueError, KeyError, IndexError):
        # An unreadable chemical component dictionary does not erase the protein annotation.
        pass
    try:
        chains = _protein_residues(block)
        events = _range_events(block)
        by_row = [None] * block["atom_site"].row_count
        index = []
        for (model, chain), residues in chains.items():
            numbers = sorted(residues)
            changes = [*events.get((None, chain), ()), *events.get((model, chain), ())]
            assigned = _chain_assignments(residues, numbers, changes)
            for number in numbers:
                assignment = assigned.get(number)
                if not assignment:
                    continue
                code, source = assignment
                if source == _CIF:
                    source = deposited_source
                previous = assigned.get(number - 1)
                following = assigned.get(number + 1)
                first = not previous or previous[0] != code or not _connected(residues[number - 1], residues[number])
                last = not following or following[0] != code or not _connected(residues[number], residues[number + 1])
                flags = int(first) | (2 * int(last))
                mark = (code, source, flags)
                for row in residues[number].rows:
                    by_row[row] = mark
                residue = residues[number]
                if residue.observed_spans:
                    anchor = residue.ca_row if residue.ca_row is not None else residue.observed_spans[0]
                    index.append([anchor, model, chain, number, residue.observed_spans])
        runs = []
        for row, mark in enumerate(by_row):
            if mark is None:
                continue
            if row and by_row[row - 1] == mark:
                runs[-1][1] = row
            else:
                runs.append([row, row, *mark])
        return {**empty, "secondary_structure": runs, "secondary_residues": index}
    except (DeserializationError, InvalidFileError, ValueError, KeyError, IndexError):
        # A malformed optional annotation must not prevent inspection of the coordinates.
        return empty


def secondary_structure_runs(text: str) -> list[list[int | str]]:
    """Return inclusive atom-site row ranges, with code, source and segment boundary flags."""
    return secondary_structure_view(text)["secondary_structure"]


SECONDARY_STRUCTURE_LEGEND = """
<span><i aria-hidden="true"
  style="display:inline-block;width:.8em;height:.8em;background:#a23e78"></i> H · Helix</span>
<span><i aria-hidden="true"
  style="display:inline-block;width:.8em;height:.8em;background:#0072b2"></i> E · Sheet strand</span>
<span><i aria-hidden="true"
  style="display:inline-block;width:.8em;height:.8em;background:#687886"></i> C · Coil</span>
"""

ATOMIC_DETAIL_LEGEND = """
<span><i aria-hidden="true"
  style="display:inline-block;width:.8em;height:.8em;background:#ff8a6c"></i> H · Helix</span>
<span><i aria-hidden="true"
  style="display:inline-block;width:.8em;height:.8em;background:#50b9d6"></i> E · Sheet strand</span>
<span><i aria-hidden="true"
  style="display:inline-block;width:.8em;height:.8em;background:#2bbabe"></i> C · Coil</span>
"""

SECONDARY_STRUCTURE_NAVIGATOR = """
<div data-secondary-navigator hidden>
  <label>Inspect residue or component
    <input type="range" data-secondary-position min="0" max="0" value="0" step="1"></label>
  <span data-secondary-value></span>
</div>
"""

SECONDARY_STRUCTURE_SCRIPT = r"""
(function () {
  const records = new WeakMap();
  const components = new WeakMap();
  const groupsByModel = new WeakMap();
  const frameIndexes = new WeakMap();
  const componentKinds = new Map(Object.entries({
    ligand: "Ligand", ion: "Ion", water: "Water", modified: "Modified residue", hetero: "Hetero component"
  }));
  function displayId(text) {
    // Bound the canvas label texture and keep file-supplied control characters out of readouts.
    return text.slice(0, 40).replace(/[\x00-\x1f\x7f-\x9f\u202a-\u202e\u2066-\u2069]/g, "") +
      (text.length > 40 ? "…" : "");
  }
  const types = {
    H: {label: "Helix", color: 0xa23e78, ss: "h"},
    E: {label: "Sheet strand", color: 0x0072b2, ss: "s"},
    C: {label: "Coil", color: 0x687886, ss: "c"}
  };
  const atomicRibbons = {palette: {H: 0xff8a6c, E: 0x50b9d6, C: 0x2bbabe}, opacity: 1, scale: 1.15};
  const atomicColors = {C: 0xc6d6e3, N: 0x3989ff, O: 0xff4b4f, S: 0xffbd24};
  function paintAtomicLayer(viewer, selection, ribbon, highlight, opacity = 1) {
    function colorfunc(atom) {
      if (atom.elem === "C" && highlight?.has(atom)) return 0xffc144;
      return atomicColors[atom.elem] ?? window.$3Dmol.getColorFromStyle(atom, {colorscheme: "Jmol"}).getHex();
    }
    const detail = {stick: {radius: 0.21, colorfunc, opacity}, sphere: {radius: 0.47, colorfunc, opacity}};
    viewer.setStyle(selection, detail);
    if (ribbon) {
      // Slim only the atoms covered by a ribbon. Keep pins, ligands and isolated atoms
      // at full size, and preserve the original pick radius for inspection.
      viewer.setStyle({...selection, predicate: atom =>
        ribbon.atoms.has(atom) && !components.has(atom) && !highlight?.has(atom)}, {
        stick: {radius: 0.075, colorfunc, opacity}, sphere: {radius: 0.17, colorfunc, opacity},
        clicksphere: {radius: detail.sphere.radius}
      });
    }
    return detail;
  }
  function atomicBackground(viewer, stage, enabled) {
    stage.style.background = enabled ? "radial-gradient(ellipse, #263952, #070e1b)" : "";
    viewer.setBackgroundColor(enabled ? 0x070e1b : 0xffffff, enabled ? 0 : 1);
    viewer.setViewStyle(enabled ? {style: "ambientOcclusion", strength: 0.8} : {});
  }
  const sources = ["CIF annotation", "P-SEA estimate", "PDB annotation"];
  const states = new Map(Object.entries(types).map(([code, type]) => [
    code, sources.map(source => ({code, ...type, source}))
  ]));
  function apply(model, runs) {
    if (!Array.isArray(runs) || !runs.length) return;
    let end = -1;
    for (const run of runs) {
      if (!Array.isArray(run) || run.length !== 5) return;
      const [start, last, code, source, flags] = run;
      if (!Number.isSafeInteger(start) || !Number.isSafeInteger(last) || start <= end || last < start ||
          !states.has(code) || !Number.isInteger(source) || source < 0 || source >= sources.length ||
          !Number.isInteger(flags) || flags < 0 || flags > 3) return;
      end = last;
    }
    // The CIF reader keeps atom-site order and uses the zero-based row as serial,
    // even when some rows are skipped or have nonconsecutive deposited atom IDs.
    let position = 0;
    for (const atom of model.selectedAtoms({})) {
      const serial = atom.serial;
      while (position < runs.length && serial > runs[position][1]) position++;
      if (position === runs.length) break;
      const [start, , code, source, flags] = runs[position];
      if (!Number.isSafeInteger(serial) || serial < start) continue;
      const state = states.get(code)[source];
      records.set(atom, state);
      atom.ss = state.ss;
      atom.ssbegin = Boolean(flags & 1);
      atom.ssend = Boolean(flags & 2);
    }
  }
  function describe(atom) {
    const state = records.get(atom);
    const component = components.get(atom);
    const parts = [];
    if (state) parts.push(state.code + " · " + state.label + " (" + state.source + ")");
    if (component) parts.push(component.group.label + (component.het ? " (HETATM)" : ""));
    return parts.join(" · ");
  }
  // Match observed atom rows rather than author residue numbers, which can
  // repeat across chains, insertion codes, components and models.
  function validSpans(spans) {
    if (!Array.isArray(spans) || !spans.length || spans.length % 2) return false;
    let end = -1;
    for (let i = 0; i < spans.length; i += 2) {
      const first = spans[i], last = spans[i + 1];
      if (!Number.isSafeInteger(first) || !Number.isSafeInteger(last) || first <= end || first > last) return false;
      end = last;
    }
    return true;
  }
  function observedGroups(model, rows, isComponent, acceptAtom) {
    if (!Array.isArray(rows) || !rows.length) return [];
    const ranges = [], groups = [];
    for (const row of rows) {
      if (!Array.isArray(row) || row.length !== (isComponent ? 8 : 5)) continue;
      const [anchor, modelId, chain, number, spans, kind, name, hetSpans] = row;
      if (!Number.isSafeInteger(anchor) || typeof modelId !== "string" || typeof chain !== "string" ||
          !(isComponent ? typeof number === "string" : Number.isSafeInteger(number)) || !validSpans(spans)) continue;
      if (isComponent && (!componentKinds.has(kind) || typeof name !== "string" ||
          (hetSpans !== "all" && hetSpans !== "none" && !validSpans(hetSpans)))) continue;
      const group = {anchor, modelId, chain, number, members: [], atom: null};
      if (isComponent) Object.assign(group, {kind, name: displayId(name), number: displayId(number),
        label: componentKinds.get(kind), hetSpans});
      for (let i = 0; i < spans.length; i += 2) {
        ranges.push({first: spans[i], last: spans[i + 1], group});
      }
      groups.push(group);
    }
    ranges.sort((left, right) => left.first - right.first);
    if (ranges.some((r, i) => i > 0 && r.first <= ranges[i - 1].last)) return [];
    let i = 0;
    for (const atom of model.selectedAtoms({})) {
      if (!Number.isSafeInteger(atom.serial) || !acceptAtom(atom)) continue;
      while (i < ranges.length && atom.serial > ranges[i].last) i++;
      if (i === ranges.length) break;
      const {first, group} = ranges[i];
      if (atom.serial < first || (atom.lchain && atom.lchain !== group.chain) ||
          ![atom.x, atom.y, atom.z].every(Number.isFinite)) continue;
      group.members.push(atom);
      if (atom.serial === group.anchor || !group.atom) group.atom = atom;
    }
    return groups.filter(group => group.atom);
  }
  function applyComponents(model, rows) {
    const groups = observedGroups(model, rows, true, () => true);
    for (const group of groups) {
      const spans = group.hetSpans;
      let i = 0;
      for (const atom of group.members) {
        if (Array.isArray(spans)) while (i < spans.length && spans[i + 1] < atom.serial) i += 2;
        const het = spans === "all" || (Array.isArray(spans) && i < spans.length && spans[i] <= atom.serial);
        components.set(atom, {group, het});
      }
    }
    groupsByModel.set(model, groups);
  }
  function applyBonds(model, rows) {
    if (!Array.isArray(rows) || !rows.length) return;
    const atoms = new Map(model.selectedAtoms({}).map(atom => [atom.serial, atom]));
    function setBond(from, to, order) {
      const i = from.bonds.indexOf(to.index);
      if (!order) {
        if (i !== -1) {
          from.bonds.splice(i, 1);
          from.bondOrder.splice(i, 1);
        }
      } else if (i === -1) {
        from.bonds.push(to.index);
        from.bondOrder.push(order);
      } else from.bondOrder[i] = order;
    }
    for (const row of rows) {
      if (!Array.isArray(row) || row.length !== 3) continue;
      const [a, b, order] = row;
      if (a === b || !Number.isInteger(order) || order < 0 || order > 3) continue;
      const left = atoms.get(a), right = atoms.get(b);
      if (![left, right].every(atom => atom && Number.isInteger(atom.index) &&
          Array.isArray(atom.bonds) && Array.isArray(atom.bondOrder))) continue;
      setBond(left, right, order);
      setBond(right, left, order);
    }
  }
  function residues(model, rows, visibleAtoms) {
    const visible = visibleAtoms ? new Set(visibleAtoms) : null;
    const shown = observedGroups(model, rows, false, atom => records.has(atom) && (!visible || visible.has(atom)));
    const componentGroups = groupsByModel.get(model) || [];
    const protein = new Map();
    if (componentGroups.length) {
      for (const group of shown) for (const atom of group.members) {
        if (components.has(atom)) protein.set(atom, group);
      }
    }
    for (const component of componentGroups) {
      const members = visible ? component.members.filter(atom => visible.has(atom)) : component.members;
      if (!members.length) continue;
      // Modified residues may have protein assignments as well as HETATM records.
      // Keep one keyboard stop, including visible atoms without a backbone assignment.
      const common = members.find(atom => protein.has(atom));
      if (common) {
        const group = protein.get(common);
        for (const atom of members) if (!protein.has(atom)) group.members.push(atom);
      } else {
        const atom = members.includes(component.atom) ? component.atom : members[0];
        shown.push({...component, members, atom});
      }
    }
    const showModel = new Set(shown.map(group => group.modelId)).size > 1;
    return shown.map(({atom, members, modelId, chain, number, name, kind}) => {
      const parts = showModel ? ["Model " + displayId(modelId)] : [];
      if (chain) parts.push("Chain " + displayId(chain));
      parts.push(kind ? [name, number].filter(Boolean).join(" ") :
        (atom.resn ? atom.resn + " " : "") + "(label " + number + ")");
      parts.push(describe(atom));
      return {atom, members, text: parts.join(" · ")};
    });
  }
  function navigator(root, onInspect) {
    const position = root.querySelector("[data-secondary-position]");
    const value = root.querySelector("[data-secondary-value]");
    let entries = [];
    let positions = new WeakMap();
    function display(index) {
      const entry = entries[index - 1];
      position.value = String(index);
      value.textContent = entry ? entry.text : "Choose a residue or component";
      position.setAttribute("aria-valuetext", value.textContent);
    }
    function setEntries(next) {
      entries = next;
      positions = new WeakMap();
      entries.forEach((entry, i) => {
        for (const atom of entry.members || [entry.atom]) positions.set(atom, i + 1);
      });
      position.max = String(entries.length);
      position.disabled = !entries.length;
      root.hidden = !entries.length;
      display(0);
    }
    position.addEventListener("input", () => {
      const i = Number(position.value);
      if (!Number.isInteger(i) || i < 0 || i > entries.length || position.disabled) return;
      display(i);
      onInspect(entries[i - 1] || null);
    });
    return {
      setEntries, clear: () => setEntries([]), select: atom => display(positions.get(atom) || 0),
      selected: () => entries[Number(position.value) - 1]
    };
  }
  function applyView(model, payload) {
    apply(model, payload.secondary_structure);
    applyComponents(model, payload.component_residues);
    applyBonds(model, payload.component_bonds);
  }

  // Sweep a rounded profile along each continuous, visible protein trace. The
  // mesh lives outside the model so atom highlighting never breaks the ribbon.
  const add = (a, b) => ({x: a.x + b.x, y: a.y + b.y, z: a.z + b.z});
  const mul = (a, k) => ({x: a.x * k, y: a.y * k, z: a.z * k});
  const sub = (a, b) => add(a, mul(b, -1));
  const mix = (a, b, u) => add(mul(a, 1 - u), mul(b, u));
  const dot = (a, b) => a.x * b.x + a.y * b.y + a.z * b.z;
  const cross = (a, b) => ({
    x: a.y * b.z - a.z * b.y, y: a.z * b.x - a.x * b.z, z: a.x * b.y - a.y * b.x
  });
  function unit(v, fallback) {
    const length = Math.sqrt(dot(v, v));
    return length > 1e-6 ? mul(v, 1 / length) : fallback;
  }
  function perpendicular(v, axis) {
    return unit(sub(v, mul(axis, dot(v, axis))));
  }
  function traceFrames(trace) {
    const last = trace.length - 1;
    for (const [i, point] of trace.entries()) {
      const prev = trace[Math.max(i - 1, 0)].atom, next = trace[Math.min(i + 1, last)].atom;
      // Dampen the alternating pleat of a strand, preserving the helix radius.
      const smoothing = point.code === "E" ? 0.46 : point.code === "H" ? 0.10 : 0.25;
      point.center = i && i < last ? mix(point.atom, mix(prev, next, 0.5), smoothing) : point.atom;
      const bend = cross(sub(point.atom, prev), sub(next, point.atom));
      point.guide = unit(bend);
      if (point.code === "E") {
        const carbon = point.members.find(a => a.atom === "C");
        const oxygen = point.members.find(a => a.atom === "O");
        if (carbon && oxygen) point.guide = unit(sub(oxygen, carbon), point.guide);
      }
    }
    for (const [i, point] of trace.entries()) {
      const prev = trace[Math.max(0, i - 1)], next = trace[Math.min(last, i + 1)];
      const delta = sub(next.center, prev.center);
      const axis = unit(delta, unit(sub(next.atom, point.atom), {x: 1, y: 0, z: 0}));
      point.velocity = mul(delta, i && i < last ? (point.code === "H" ? 0.71 : 0.5) : 1);
      const guide = point.guide || prev.guide || next.guide;
      const carried = i && perpendicular(prev.width, axis);
      let width = guide && perpendicular(guide, axis);
      if (width && carried && dot(width, carried) < 0) width = mul(width, -1);
      point.width = width || carried || unit(cross(axis, Math.abs(axis.x) < 0.8
        ? {x: 1, y: 0, z: 0} : {x: 0, y: 1, z: 0}));
    }
  }
  function section(a, b, u, arrow, scale = 1) {
    // Cubic Hermite interpolation with a continuous tangent at each residue.
    const ease = u * u * (3 - 2 * u);
    const p = add(mix(a.center, b.center, ease),
      add(mul(a.velocity, u * (1 - u) ** 2), mul(b.velocity, u * u * (u - 1))));
    const t = unit(add(mul(sub(b.center, a.center), 6 * u * (1 - u)),
      add(mul(a.velocity, (1 - u) * (1 - 3 * u)), mul(b.velocity, u * (3 * u - 2)))),
      unit(sub(b.atom, a.atom)));
    const w = perpendicular(mix(a.width, b.width, u), t) || perpendicular(a.width, t) ||
      unit(cross(t, Math.abs(t.x) < 0.8 ? {x: 1, y: 0, z: 0} : {x: 0, y: 1, z: 0}));
    const n = cross(t, w);
    let width = a.radius + (b.radius - a.radius) * ease;
    if (arrow) {
      // Flare at the shoulder, then taper towards the C-terminal end.
      width = u < 0.2 ? a.radius + (1.95 - a.radius) * u / 0.2 : 1.95 + (b.radius - 1.95) * (u - 0.2) / 0.8;
    }
    const depth = Math.min(width, a.depth + (b.depth - a.depth) * ease);
    return {p, t, w, n, width: width * scale, depth: depth * scale};
  }
  // Across a broad, twisting ribbon a single pair of triangles forms a
  // visible crease in the depth buffer. Subdivide both long faces, keeping
  // the rounded edges and the same sampling pattern across loop transitions.
  function crossSection(sides, divisions) {
    const points = [];
    for (let i = 0; i < sides; i++) {
      const face = (i + 1) % (sides / 2) === sides / 4;
      const count = face ? divisions : 1;
      for (let j = 0; j < count; j++) {
        const theta = (i + 0.5 + j / count) * 2 * Math.PI / sides;
        const x = Math.cos(theta), y = Math.sin(theta);
        const offset = face ? Math.sign(y) * (1 - 2 * j / count) : Math.sign(x);
        points.push([x, y, offset]);
      }
    }
    return points;
  }
  const roundRim = crossSection(12, 1), wideRim = crossSection(16, 8), compactRim = crossSection(12, 4);
  function ring(frame, rim) {
    const {p, t, w, n, width, depth} = frame;
    const points = [], normals = [];
    for (const [x, y, offset] of rim) {
      const side = x * depth + offset * (width - depth);
      points.push(add(p, add(mul(w, side), mul(n, y * depth))));
      normals.push(add(mul(w, x), mul(n, y)));
    }
    return {points, normals, t};
  }
  // The cross-section alone gives the right normal for a straight extrusion.
  // A twisting or tapering strip also needs a component along the trace.
  // Project the normal perpendicular to the local longitudinal edge by
  // changing only that component. Keep the rim normal at a folded edge.
  function orient(before, current, after) {
    const {t, normals} = current;
    for (let i = 0; i < normals.length; i++) {
      const edge = sub(after.points[i], before.points[i]);
      const advance = dot(t, edge);
      if (advance <= 1e-6) continue;
      const normal = normals[i];
      normals[i] = unit(sub(normal, mul(t, dot(normal, edge) / advance)), normal);
    }
  }
  function addCap(mesh, ring, direction) {
    const start = mesh.vertexArr.length;
    mesh.vertexArr.push(...ring.points);
    for (let i = 0; i < ring.points.length; i++) mesh.normalArr.push(mul(ring.t, direction));
    for (let i = 1; i < ring.points.length - 1; i++) {
      const j = start + i;
      if (direction > 0) mesh.faceArr.push(start, j, j + 1);
      else mesh.faceArr.push(start, j + 1, j);
    }
  }
  function joinRing(mesh, ring) {
    const count = ring.points.length, start = mesh.vertexArr.length - count;
    mesh.vertexArr.push(...ring.points);
    mesh.normalArr.push(...ring.normals);
    for (let k = 0; k < count; k++) {
      const left = start + k, right = start + (k + 1) % count;
      mesh.faceArr.push(left, right, left + count, right, right + count, left + count);
    }
  }
  // A numeric palette can otherwise produce one draw per color on every
  // depth, light and export pass. Concatenate the completed, opaque
  // meshes. Separate vertices at a color boundary keep the same normals
  // and prevent the GPU from interpolating between different swatches.
  function flushRibbons(meshes, flush, opacity) {
    const cc = window.$3Dmol?.CC;
    if (meshes.size <= 3 || opacity < 1 || !cc?.color || [...meshes.keys()].some(c => !Number.isInteger(c))) {
      for (const [color, mesh] of meshes) flush(color, mesh);
      return;
    }
    let batch;
    for (const [color, mesh] of meshes) {
      meshes.delete(color);
      if (batch && batch.vertexArr.length + mesh.vertexArr.length > 64000) {
        flush(undefined, batch);
        batch = null;
      }
      batch ||= {vertexArr: [], normalArr: [], colorArr: [], faceArr: []};
      const offset = batch.vertexArr.length, paint = cc.color(color);
      for (let i = 0; i < mesh.vertexArr.length; i++) {
        batch.vertexArr.push(mesh.vertexArr[i]);
        batch.normalArr.push(mesh.normalArr[i]);
        batch.colorArr.push(paint);
      }
      for (const index of mesh.faceArr) batch.faceArr.push(index + offset);
    }
    if (batch) flush(undefined, batch);
  }
  function drawRibbons(viewer, model, data, options = {}) {
    if (!viewer.addShape || !viewer.removeShape) return null;
    const visible = options.visibleAtoms && new Set(options.visibleAtoms);
    const groups = options.groups || observedGroups(model, data.secondary_residues, false,
      atom => records.has(atom) && (!visible || visible.has(atom)));
    // The assignment covers the whole residue, including unobserved sites.
    // The residue index only covers finite coordinates with positive occupancy.
    const unobserved = new Set(options.visibleAtoms?.filter(atom => records.has(atom)));
    const traces = [];
    let trace = [];
    for (const group of groups) {
      for (const member of group.members) unobserved.delete(member);
      const {atom, modelId, chain, number} = group;
      // A navigator may use a side-chain atom as a fallback. Never use one
      // as a backbone coordinate, or substitute an unselected alternate.
      if (atom.serial !== group.anchor || atom.atom !== "CA" || (atom.elem && atom.elem !== "C")) continue;
      const prev = trace[trace.length - 1];
      if (prev) {
        const d = sub(atom, prev.atom), distance2 = dot(d, d);
        if (group.breakBefore || prev.modelId !== modelId || prev.chain !== chain || prev.number + 1 !== number ||
            distance2 < 2.5 ** 2 || distance2 > 4.5 ** 2) trace = [];
      }
      if (!trace.length) traces.push(trace);
      const assignment = records.get(atom);
      const code = options.backbone ? "C" : assignment?.code ?? ({h:"H",s:"E"})[atom.ss] ?? "C";
      const tint = options.color ? options.color(atom) :
        options.colorMode === "role" ? options.roleColor(atom) : options.palette?.[code] ?? assignment?.color;
      trace.push({...group, code, color: tint,
        radius: code === "H" ? 1.26 : code === "E" ? 1.14 : 0.31,
        depth: code === "H" ? 0.23 : code === "E" ? 0.19 : 0.31});
    }
    const shapes = [], atoms = new Set(), meshes = new Map();
    function remove() {
      while (shapes.length) viewer.removeShape(shapes.pop());
    }
    function flush(color, mesh) {
      const shape = viewer.addShape({color, opacity: options.opacity ?? 1});
      shapes.push(shape);
      shape.addCustom(mesh);
      // GLShape would otherwise repaint the per-vertex palette on attachment.
      if (mesh.colorArr) shape.color = undefined;
      shape.finalize();
    }
    // Keep each batch below the WebGL 16-bit index limit. Share draws across
    // chains of a color but never share faces between disconnected spans.
    try {
      for (const span of traces) {
        if (span.length < 2) continue;
        const broad = span.some(p => p.code === "H" || p.code === "E");
        const rim = !broad ? roundRim : groups.length > 1000 ? compactRim : wideRim;
        const steps = groups.length > 3000 ? 4 : groups.length > 1000 ? 6 : broad ? 16 : 10;
        traceFrames(span);
        for (const [i, point] of span.entries()) {
          for (const atom of point.members) atoms.add(atom);
          if (point.code === "E" && span[i + 1]?.code !== "E" && span[i - 1]?.code === "E") {
            point.tip = true;
            point.radius = 0.11;
          }
        }
        const sample = (a, b, u) => ring(section(a, b, u, b.tip, options.scale), rim);
        let current = sample(span[0], span[1], 0), before = current, lastMesh;
        for (let i = 1; i < span.length; i++) {
          const a = span[i - 1], b = span[i];
          for (let j = 1; j <= steps; j++) {
            const next = sample(a, b, j / steps);
            orient(before, current, next);
            if (lastMesh) joinRing(lastMesh, current);
            const color = b.tip || j <= steps / 2 ? a.color : b.color;
            let mesh = meshes.get(color);
            if (mesh && mesh.vertexArr.length > 60000) {
              flush(color, mesh);
              mesh = null;
            }
            if (!mesh) {
              mesh = {vertexArr: [], normalArr: [], faceArr: []};
              meshes.set(color, mesh);
            }
            // A material or index boundary duplicates the same ring, including
            // its normals. Only the end caps have a hard lighting seam.
            if (!lastMesh) addCap(mesh, current, -1);
            if (lastMesh !== mesh) {
              mesh.vertexArr.push(...current.points);
              mesh.normalArr.push(...current.normals);
            }
            before = current;
            current = next;
            lastMesh = mesh;
          }
        }
        orient(before, current, current);
        joinRing(lastMesh, current);
        addCap(lastMesh, current, 1);
      }
      flushRibbons(meshes, flush, options.opacity ?? 1);
    } catch (error) {
      remove();
      console.warn("Ribbon rendering unavailable. Showing atoms.", error);
      return null;
    }
    return shapes.length ? {atoms, unobserved, remove} : null;
  }

  function frameIndex(payload) {
    if (payload.coordinate_models === undefined && payload.coordinate_model_atoms === undefined) return null;
    if (frameIndexes.has(payload)) return frameIndexes.get(payload);
    const rows = payload.coordinate_models, table = payload.coordinate_model_atoms;
    const invalid = "The coordinate model index could not be read.";
    if (!Array.isArray(rows) || rows.length < 2 || typeof table?.header !== "string" || !table.header ||
        !Array.isArray(table.bodies) || table.bodies.length !== rows.length) throw new Error(invalid);
    const frames = new Map(), ranges = [];
    for (let i = 0; i < rows.length; i++) {
      if (!Array.isArray(rows[i]) || rows[i].length !== 2) throw new Error(invalid);
      const [id, spans] = rows[i];
      if (typeof id !== "string" || !id || frames.has(id) || !validSpans(spans) ||
          typeof table.bodies[i] !== "string" || !table.bodies[i]) throw new Error(invalid);
      frames.set(id, {spans, body: table.bodies[i]});
      for (let j = 0; j < spans.length; j += 2) ranges.push([spans[j], spans[j + 1]]);
    }
    ranges.sort((a, b) => a[0] - b[0]);
    let next = 0;
    for (const [first, last] of ranges) {
      if (first !== next || last >= Number.MAX_SAFE_INTEGER) throw new Error(invalid);
      next = last + 1;
    }
    frameIndexes.set(payload, frames);
    return frames;
  }

  function restoreSourceRows(atoms, spans) {
    // 3Dmol's atom.serial counts local CIF rows, including rows it skips. Bond
    // endpoints use atom.index and must keep their model-local numbering.
    let span = 0, offset = 0, previous = -1;
    for (const atom of atoms) {
      const local = atom.serial;
      if (!Number.isSafeInteger(local) || local <= previous) throw new Error("Invalid coordinate model atom order.");
      previous = local;
      while (span < spans.length) {
        const length = spans[span + 1] - spans[span] + 1;
        if (local - offset < length) break;
        offset += length;
        span += 2;
      }
      if (span >= spans.length) throw new Error("An atom is outside the selected coordinate model.");
      atom.serial = spans[span] + (local - offset);
    }
  }

  function addModel(viewer, payload, selectedId, options) {
    const frames = frameIndex(payload);
    const frame = frames ? frames.get(selectedId ?? frames.keys().next().value) : null;
    if (frames && !frame) throw new Error("The selected coordinate model is unavailable.");
    const cif = frame ? payload.coordinate_model_atoms.header + frame.body : payload.cif;
    const model = viewer.addModel(cif, "cif", options);
    try {
      if (frame) restoreSourceRows(model.selectedAtoms({}), frame.spans);
      applyView(model, payload);
    } catch (error) {
      viewer.removeModel(model);
      throw error;
    }
    return model;
  }

  window.rfSecondaryStructure = {
    apply, applyView, addModel, drawRibbons, displayId, paintAtomicLayer, atomicRibbons, atomicBackground,
    modelIds: payload => Array.from(frameIndex(payload)?.keys() || []),
    residues, navigator, describe, get: atom => records.get(atom) || null,
    component: atom => components.get(atom)?.group || null,
    addLabel(viewer, atom) {
      const state = records.get(atom);
      const component = components.get(atom)?.group;
      if ((!state && !component) || ![atom.x, atom.y, atom.z].every(Number.isFinite)) return null;
      const caption = translate => {
        const labels = [];
        if (state) labels.push(state.code + " · " + translate(state.label));
        if (component) labels.push(component.name + " · " + translate(component.label));
        return labels.join(" · ");
      };
      const style = {
        position: {x: atom.x, y: atom.y, z: atom.z}, alignment: "bottomLeft",
        fontSize: 13, fontColor: "white", backgroundColor: state ? state.color : 0x385565, backgroundOpacity: 0.92
      };
      if (window.StructureView?.previewLabel) return window.StructureView.previewLabel(viewer, caption, style);
      return viewer.addLabel(caption(value => value), style);
    }
  };
})();
"""
