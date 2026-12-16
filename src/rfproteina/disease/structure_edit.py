"""Export an atom preview as a separate copy of its coordinate source."""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

from rfproteina.disease.results_compare import looks_like_pdb

if TYPE_CHECKING:
    import gemmi


MAX_EDIT_BYTES = 1024 * 1024
_MAX_EDITS = 10_000
# Beyond this boundary Math.fround rounds to infinity in the viewer.
_FLOAT32_OVERFLOW = 2**128 - 2**103
_AXES = ("x", "y", "z")
_Coordinates = tuple[float, float, float]


@dataclass(frozen=True)
class _AtomEdit:
    original: _Coordinates
    position: _Coordinates

    def verify_source(self, source: _Coordinates) -> None:
        """Check the viewer's row mapping before changing any coordinate fields."""
        if not all(math.isfinite(value) for value in source):
            raise ValueError("An edited atom has no usable source coordinates.")
        # The browser and the structure parser can round the same decimal to adjacent doubles.
        if any(
            abs(value - old) > max(math.ulp(value), math.ulp(old))
            for value, old in zip(source, self.original, strict=True)
        ):
            raise ValueError("An edited atom does not match its source coordinates.")


def _coordinates(values: object) -> _Coordinates:
    if not isinstance(values, list) or len(values) != len(_AXES):
        raise ValueError("Each position needs three coordinates.")
    if any(type(value) not in (int, float) or not abs(value) < _FLOAT32_OVERFLOW for value in values):
        raise ValueError("Each coordinate must be a finite number in the viewer's range.")
    x, y, z = values
    return float(x), float(y), float(z)


@dataclass(frozen=True)
class _AddedAtom:
    element: str
    name: str
    chain: str
    seq: int
    comp: str
    position: _Coordinates


def _token(value: object, *, limit: int) -> str:
    if type(value) is not str or not value.isalnum() or not 1 <= len(value) <= limit:
        raise ValueError("An added atom has a name, element, chain or residue that cannot be written.")
    return value


def _edit_rows(records: object) -> dict[int, _AtomEdit]:
    if not isinstance(records, list):
        raise ValueError("Expected a list of atom edits.")
    if len(records) > _MAX_EDITS:
        raise ValueError(f"Provide between 1 and {_MAX_EDITS:,} atom edits.")
    edits = {}
    for record in records:
        if not isinstance(record, dict) or set(record) != {"row", "original", *_AXES}:
            raise ValueError("Each atom edit needs a source row, an original position and three edited coordinates.")
        row = record["row"]
        if type(row) is not int or row < 0 or row in edits:
            raise ValueError("Each source row must be a unique nonnegative integer.")
        edits[row] = _AtomEdit(_coordinates(record["original"]), _coordinates([record[axis] for axis in _AXES]))
    return edits


def _added_atoms(records: object) -> list[_AddedAtom]:
    if not isinstance(records, list):
        raise ValueError("Expected a list of added atoms.")
    if len(records) > _MAX_EDITS:
        raise ValueError(f"Provide between 1 and {_MAX_EDITS:,} added atoms.")
    added = []
    for record in records:
        if not isinstance(record, dict) or set(record) != {"element", "name", "chain", "seq", "comp", *_AXES}:
            raise ValueError("Each added atom needs an element, name, chain, residue, component and coordinates.")
        seq = record["seq"]
        if type(seq) is not int or not 1 <= seq <= 9999:
            raise ValueError("An added atom needs a residue number from 1 to 9999.")
        added.append(
            _AddedAtom(
                _token(record["element"], limit=2).upper(),
                _token(record["name"], limit=4),
                _token(record["chain"], limit=4),
                seq,
                _token(record["comp"], limit=3).upper(),
                _coordinates([record[axis] for axis in _AXES]),
            )
        )
    return added


def _changes(payload: object) -> tuple[dict[int, _AtomEdit], list[_AddedAtom]]:
    if not isinstance(payload, dict) or set(payload) - {"edits", "additions"}:
        raise ValueError("Expected a list of atom edits.")
    if "edits" not in payload and "additions" not in payload:
        raise ValueError("Expected a list of atom edits.")
    edits = _edit_rows(payload["edits"]) if "edits" in payload else {}
    additions = _added_atoms(payload["additions"]) if "additions" in payload else []
    if not edits and not additions:
        raise ValueError(f"Provide between 1 and {_MAX_EDITS:,} atom edits.")
    if len(edits) + len(additions) > _MAX_EDITS:
        raise ValueError(f"Provide between 1 and {_MAX_EDITS:,} atom edits.")
    return edits, additions


def export_atom_edits(
    source: bytes,
    payload: object,
    *,
    binder_chains: frozenset[str] | None = None,
) -> tuple[str, bytes]:
    """Return an edited copy of the source or of its registered binder chains."""
    edits, additions = _changes(payload)
    try:
        text = source.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise ValueError("The source structure is unreadable.") from error
    if looks_like_pdb(text):
        if binder_chains is not None:
            raise ValueError("Binder-only downloads require a generated mmCIF structure.")
        result = _edit_pdb(text, edits, additions).encode("utf-8")
        if source.startswith(b"\xef\xbb\xbf"):
            result = b"\xef\xbb\xbf" + result
        return "pdb", result
    return "cif", _edit_cif(text, edits, additions, binder_chains).encode("utf-8")


def _edit_cif(
    text: str,
    edits: dict[int, _AtomEdit],
    additions: list[_AddedAtom],
    binder_chains: frozenset[str] | None,
) -> str:
    import gemmi

    try:
        document = gemmi.cif.read_string(text)
        block = document.sole_block()
        table = block.find("_atom_site.", [f"Cartn_{axis}" for axis in _AXES])
    except (RuntimeError, ValueError) as error:
        raise ValueError("The source must have one readable mmCIF coordinate block.") from error
    if not table:
        raise ValueError("The source has no mmCIF coordinate table.")
    if edits and max(edits) >= len(table):
        raise ValueError("An edited atom is outside the source coordinate table.")
    retained = []
    if binder_chains is not None:
        labels = [gemmi.cif.as_string(value) for value in block.find_values("_atom_site.label_asym_id")]
        if len(labels) != len(table) or not binder_chains or not binder_chains.issubset(labels):
            raise ValueError("The registered binder chains are missing from the source structure.")
        if any(labels[index] not in binder_chains for index in edits):
            raise ValueError("A binder-only download requires every edited atom to be on a binder chain.")
        if any(atom.chain not in binder_chains for atom in additions):
            raise ValueError("A binder-only download requires every added atom to be on a binder chain.")
        retained = [index for index, label in enumerate(labels) if label in binder_chains]
    for index, edit in edits.items():
        row = table[index]
        x, y, z = map(gemmi.cif.as_number, row)
        edit.verify_source((x, y, z))
        for axis, (old, new) in enumerate(zip(edit.original, edit.position, strict=True)):
            if new != old:
                row[axis] = str(new)
    if additions:
        start = len(table)
        _append_cif_atoms(block, additions)
        if binder_chains is not None:
            retained.extend(range(start, start + len(additions)))
    if binder_chains is not None:
        return _binder_cif(block, retained, binder_chains)
    return document.as_string()


def _copy_cif_rows(target: gemmi.cif.Block, table: gemmi.cif.Table, indices: Iterable[int]) -> None:
    rows = iter(indices)
    first = next(rows, None)
    if first is None:
        return
    loop = target.init_loop("", list(table.tags))
    loop.add_row(list(table[first]))
    for index in rows:
        loop.add_row(list(table[index]))


def _copy_scoped_category(
    source: gemmi.cif.Block,
    target: gemmi.cif.Block,
    prefix: str,
    scope: dict[str, frozenset[str]],
) -> None:
    import gemmi

    table = source.find_mmcif_category(prefix)
    columns = {name: source.find_values(prefix + name) for name in scope}
    if not table or any(len(values) != len(table) for values in columns.values()):
        return
    selected = (
        index
        for index in range(len(table))
        if all(gemmi.cif.as_string(columns[name][index]) in allowed for name, allowed in scope.items())
    )
    _copy_cif_rows(target, table, selected)


def _binder_cif(source: gemmi.cif.Block, retained: Sequence[int], chains: frozenset[str]) -> str:
    """Write atom rows and metadata that can be assigned to the selected label chains."""
    import gemmi

    document = gemmi.cif.Document()
    target = document.add_new_block("edited_binder")
    atoms = source.find_mmcif_category("_atom_site.")
    _copy_cif_rows(target, atoms, retained)
    _copy_scoped_category(source, target, "_struct_asym.", {"id": chains})
    _copy_scoped_category(
        source,
        target,
        "_struct_conn.",
        {"ptnr1_label_asym_id": chains, "ptnr2_label_asym_id": chains},
    )

    entities = {gemmi.cif.as_string(value) for value in target.find_values("_struct_asym.entity_id")}
    entity_ids = source.find_values("_atom_site.label_entity_id")
    if len(entity_ids) == len(atoms):
        entities.update(gemmi.cif.as_string(entity_ids[index]) for index in retained)
    _copy_scoped_category(source, target, "_entity.", {"id": frozenset(entities - {""})})

    atom_ids = [gemmi.cif.as_string(value) for value in source.find_values("_atom_site.id")]
    if len(atom_ids) == len(atoms) and source.find_mmcif_category("_atom_site_anisotrop."):
        counts = Counter(atom_ids)
        unique = frozenset(atom_ids[index] for index in retained if counts[atom_ids[index]] == 1) - {""}
        _copy_scoped_category(source, target, "_atom_site_anisotrop.", {"id": unique})
    return document.as_string()


def _pdb_row_keys(structure: gemmi.Structure) -> list[tuple[int, int]]:
    # Match the model/chain/residue/atom order of Gemmi's display CIF.
    return [
        (model_index, atom.serial)
        for model_index, model in enumerate(structure, 1)
        for chain in model
        for residue in chain
        for atom in residue
    ]


def _coord(value: float) -> str:
    return f"{value:.3f}"


def _append_cif_atoms(block: gemmi.cif.Block, additions: list[_AddedAtom]) -> None:
    import gemmi

    try:
        loop = block.find_loop("_atom_site.Cartn_x").get_loop()
    except (RuntimeError, ValueError) as error:
        raise ValueError("Added atoms need an mmCIF coordinate loop.") from error
    tags = list(loop.tags)
    labels = [gemmi.cif.as_string(value) for value in block.find_values("_atom_site.label_asym_id")]
    entities = [gemmi.cif.as_string(value) for value in block.find_values("_atom_site.label_entity_id")]
    identifiers = [gemmi.cif.as_string(value) for value in block.find_values("_atom_site.id")]
    next_id = 1
    for value in identifiers:
        if value.isdigit():
            next_id = max(next_id, int(value) + 1)
    entity_for = {}
    if len(labels) == len(entities):
        for label, entity in zip(labels, entities, strict=True):
            entity_for.setdefault(label, entity)
    for atom in additions:
        values = {
            "_atom_site.group_PDB": "ATOM",
            "_atom_site.id": str(next_id),
            "_atom_site.type_symbol": atom.element,
            "_atom_site.label_atom_id": atom.name,
            "_atom_site.auth_atom_id": atom.name,
            "_atom_site.label_comp_id": atom.comp,
            "_atom_site.auth_comp_id": atom.comp,
            "_atom_site.label_asym_id": atom.chain,
            "_atom_site.auth_asym_id": atom.chain,
            "_atom_site.label_entity_id": entity_for.get(atom.chain, "."),
            "_atom_site.label_seq_id": str(atom.seq),
            "_atom_site.auth_seq_id": str(atom.seq),
            "_atom_site.pdbx_PDB_ins_code": "?",
            "_atom_site.Cartn_x": _coord(atom.position[0]),
            "_atom_site.Cartn_y": _coord(atom.position[1]),
            "_atom_site.Cartn_z": _coord(atom.position[2]),
            "_atom_site.occupancy": "1.00",
            "_atom_site.B_iso_or_equiv": "20.00",
            "_atom_site.pdbx_PDB_model_num": "1",
        }
        next_id += 1
        try:
            loop.add_row([values.get(tag, ".") for tag in tags])
        except (RuntimeError, ValueError) as error:
            raise ValueError("An added atom could not be written into the coordinate table.") from error


def _pdb_added_line(serial: int, atom: _AddedAtom) -> str:
    if len(atom.chain) != 1 or serial > 99999:
        raise ValueError("A PDB file can only add an atom on a one-character chain.")
    name = f" {atom.name:<3}" if len(atom.name) < 4 else atom.name[:4]
    x, y, z = (_coord(value) for value in atom.position)
    fields = (f"{float(value):8.3f}" for value in (x, y, z))
    rendered = "".join(fields)
    if len(rendered) != 24:
        raise ValueError("An added atom exceeds the PDB format's coordinate field width.")
    element = f"{atom.element:>2}"
    return (
        f"ATOM  {serial:5d} {name} {atom.comp:>3} {atom.chain}{atom.seq:4d}    "
        f"{rendered}  1.00 20.00          {element}\n"
    )


def _append_pdb_atoms(text: str, additions: list[_AddedAtom]) -> str:
    import gemmi

    try:
        keys = _pdb_row_keys(gemmi.read_pdb_string(text))
    except (RuntimeError, ValueError) as error:
        raise ValueError("The PDB coordinate records could not be read.") from error
    serial = max((key[1] for key in keys), default=0) + 1
    lines = [_pdb_added_line(serial + offset, atom) for offset, atom in enumerate(additions)]
    ending = text.endswith(("\n", "\r"))
    body = text.splitlines(keepends=True)
    insert = next((index for index, line in enumerate(body) if line.startswith("END")), len(body))
    body[insert:insert] = lines
    written = "".join(body)
    return written if ending or written.endswith("\n") else written + "\n"


def _edit_pdb(text: str, edits: dict[int, _AtomEdit], additions: list[_AddedAtom]) -> str:
    import gemmi
    from biotite.structure.io.pdb.hybrid36 import decode_hybrid36

    try:
        keys = _pdb_row_keys(gemmi.read_pdb_string(text))
    except (RuntimeError, ValueError) as error:
        raise ValueError("The PDB coordinate records could not be read.") from error
    if edits and max(edits) >= len(keys):
        raise ValueError("An edited atom is outside the source coordinate table.")
    key_counts = Counter(keys)
    changes = {keys[row]: edit for row, edit in edits.items()}
    ambiguous = "An edited atom could not be uniquely matched to its PDB coordinate record."
    if any(key_counts[key] != 1 for key in changes):
        raise ValueError(ambiguous)
    lines = text.splitlines(keepends=True)
    model = 0
    replaced = set()
    for index, line in enumerate(lines):
        if line.startswith("MODEL "):
            model += 1
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        try:
            serial = decode_hybrid36(line[6:11].strip())
        except ValueError:
            continue
        key = (model or 1, serial)
        if key not in changes:
            continue
        if key in replaced or len(line.rstrip("\r\n")) < 54:
            raise ValueError(ambiguous)
        edit = changes[key]
        source_fields = [line[i : i + 8] for i in (30, 38, 46)]
        try:
            x, y, z = map(float, source_fields)
        except ValueError as error:
            raise ValueError("An edited atom has no usable source coordinates.") from error
        edit.verify_source((x, y, z))
        fields = [
            field if new == old else f"{new:8.3f}"
            for field, old, new in zip(source_fields, edit.original, edit.position, strict=True)
        ]
        if any(len(field) != 8 for field in fields):
            raise ValueError("An edit exceeds the PDB format's coordinate field width.")
        lines[index] = line[:30] + "".join(fields) + line[54:]
        replaced.add(key)
    if edits and replaced != changes.keys():
        raise ValueError(ambiguous)
    written = "".join(lines)
    return _append_pdb_atoms(written, additions) if additions else written
