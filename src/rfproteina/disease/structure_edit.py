"""Export an atom preview as a separate copy of its coordinate source."""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

from rfproteina.disease.edited_structures import STRUCTURE_LIMIT, edited_bonds, read_edited_cif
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
    try:
        text = source.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise ValueError("The source structure is unreadable.") from error
    if isinstance(payload, dict) and payload.get("version") == 2:
        return "cif", _export_document(text, payload, binder_chains).encode()
    edits, additions = _changes(payload)
    if looks_like_pdb(text):
        if binder_chains is not None:
            raise ValueError("Binder-only downloads require a generated mmCIF structure.")
        result = _edit_pdb(text, edits, additions).encode("utf-8")
        if source.startswith(b"\xef\xbb\xbf"):
            result = b"\xef\xbb\xbf" + result
        return "pdb", result
    return "cif", _edit_cif(text, edits, additions, binder_chains).encode("utf-8")


def _export_document(text: str, payload: dict, chains: frozenset[str] | None) -> str:
    """Check the editor's complete table against the registered snapshot, never a client chain list.

    Stable atom-site IDs survive insertions and deletions. Compare every field on
    protected sites, including alt IDs and user annotations. Only take scoped
    coordinate and connectivity data from the editor for a binder download.
    """
    import gemmi

    if (
        set(payload) != {"version", "model", "cif"} or type(payload["version"]) is not int
        or not isinstance(payload["model"], str)
    ):
        raise ValueError("Expected a model and an edited mmCIF document.")
    model, content = payload["model"], payload["cif"]
    if not isinstance(content, str) or len(content.encode()) > STRUCTURE_LIMIT:
        raise ValueError("The edited copy exceeds the 12 MiB structure limit.")
    if looks_like_pdb(text):
        raise ValueError("Binder-only downloads require a generated mmCIF structure.")
    original = read_edited_cif(text).sole_block()
    result = read_edited_cif(content).sole_block()
    mutable = {"_atom_site.", "_atom_site_anisotrop.", "_human_bond.", "_struct_conn."}
    categories = set(original.get_mmcif_category_names()) | set(result.get_mmcif_category_names())
    if original.name != result.name or any(
        original.get_mmcif_category(name, raw=True) != result.get_mmcif_category(name, raw=True)
        for name in categories if name.lower() not in mutable
    ):
        raise ValueError("The saved structure metadata must be preserved.")
    original_sites = original.find_mmcif_category("_atom_site.")
    sites = result.find_mmcif_category("_atom_site.")
    columns = [tag.lower() for tag in original_sites.tags]
    if columns != [tag.lower() for tag in sites.tags] or "_atom_site.label_asym_id" not in columns:
        raise ValueError("The atom table does not match the saved structure.")
    index = columns.index("_atom_site.id")
    chain = columns.index("_atom_site.label_asym_id")
    model_tag = "_atom_site.pdbx_pdb_model_num"
    frame = columns.index(model_tag) if model_tag in columns else None

    def key(row: gemmi.cif.Table.Row) -> str:
        return gemmi.cif.as_string(row[index])

    def same_model(row: gemmi.cif.Table.Row) -> bool:
        return (gemmi.cif.as_string(row[frame]) or "1" if frame is not None else "1") == model

    def editable(row: gemmi.cif.Table.Row) -> bool:
        return same_model(row) and (chains is None or gemmi.cif.as_string(row[chain]) in chains)

    labels = {gemmi.cif.as_string(row[chain]) for row in original_sites}
    if chains is not None and (not chains or not chains.issubset(labels)):
        raise ValueError("The registered binder chains are missing from the source structure.")
    if not any(editable(row) for row in original_sites) or not any(editable(row) for row in sites):
        raise ValueError("A registered model must retain at least one atom.")

    def protected(table: gemmi.cif.Table) -> list[list[str]]:
        return [list(row) for row in table if not editable(row)]

    if protected(original_sites) != protected(sites):
        raise ValueError("Only atoms of the selected model and registered chains may change.")

    # An editable row can change its coordinates and identity. It cannot
    # relabel the source's alternate locations or change arbitrary annotations.
    fields = {
        "_atom_site." + name for name in (
            "cartn_x", "cartn_y", "cartn_z", "type_symbol", "label_atom_id", "auth_atom_id",
            "label_asym_id", "auth_asym_id", "label_comp_id", "auth_comp_id", "label_seq_id", "auth_seq_id",
        )
    }
    fixed = [i for i, name in enumerate(columns) if name not in fields and name != "_atom_site.label_entity_id"]
    entity = columns.index("_atom_site.label_entity_id") if "_atom_site.label_entity_id" in columns else None
    previous = {key(row): i for i, row in enumerate(original_sites)}
    by_chain: dict[str, set[str]] = {}
    if entity is not None:
        for row in original_sites:
            by_chain.setdefault(gemmi.cif.as_string(row[chain]), set()).add(gemmi.cif.as_string(row[entity]))
    for row in sites:
        if not editable(row):
            continue
        old = original_sites[previous[key(row)]] if key(row) in previous else None
        if old is not None and any(old[i] != row[i] for i in fixed):
            raise ValueError("The saved atom metadata must be preserved.")
        if entity is not None:
            label = gemmi.cif.as_string(row[chain])
            allowed = by_chain.get(label, {""})
            if gemmi.cif.as_string(row[entity]) not in allowed:
                raise ValueError("The entity does not belong to the selected chain.")

    def protected_bonds(block: gemmi.cif.Block) -> dict[tuple[str, str], int]:
        atoms = block.find_mmcif_category("_atom_site.")
        return {
            (key(atoms[a]), key(atoms[b])): order
            for a, b, order in edited_bonds(block)
            if not (editable(atoms[a]) and editable(atoms[b]))
            and key(atoms[a]) in kept and key(atoms[b]) in kept
        }

    kept = {key(row) for row in sites}
    if protected_bonds(original) != protected_bonds(result):
        raise ValueError("A bond lies outside the selected model or registered chains.")
    _check_protected_metadata(original, result, kept, {key(row) for row in sites if editable(row)}, chains, model)
    if chains is None:
        return content
    retained = [i for i, row in enumerate(sites) if gemmi.cif.as_string(row[chain]) in chains]
    return _binder_cif(result, retained, chains)


def _check_protected_metadata(
    original: gemmi.cif.Block, result: gemmi.cif.Block, kept: set[str], editable: set[str],
    chains: frozenset[str] | None, model: str,
) -> None:
    """Protect native connection and anisotropic records, including those in other frames."""
    import gemmi

    def tensors(block: gemmi.cif.Block, *, before: bool) -> dict[str, list[str]]:
        table = block.find_mmcif_category("_atom_site_anisotrop.")
        identifiers = block.find_values("_atom_site_anisotrop.id")
        return {
            site: list(row) for row, value in zip(table, identifiers, strict=True)
            if (site := gemmi.cif.as_string(value)) not in editable and (not before or site in kept)
        }

    # A single link can apply to every coordinate model. Editing one frame
    # splits that row and gives each copy a unique connection ID. Compare
    # the meaning of each protected link, including its order and metadata.
    frame_keys = {"pdbx_ptnr1_pdb_model_num", "pdbx_ptnr2_pdb_model_num"}
    models = {gemmi.cif.as_string(v) or "1" for v in original.find_values("_atom_site.pdbx_PDB_model_num")} or {"1"}
    shared: set[tuple[tuple[str, str], ...]] = set()

    def connections(block: gemmi.cif.Block) -> Counter:
        table = block.find_mmcif_category("_struct_conn.")
        records = Counter()
        if not table:
            return records
        fields = [name.split(".", 1)[1].lower() for name in table.tags]
        for row in table:
            data = {k: v for k, raw in zip(fields, row, strict=True) if (v := gemmi.cif.as_string(raw))}
            labels = {data.get(f"ptnr{i}_label_asym_id") for i in (1, 2)}
            frames = {data[k] for k in frame_keys if k in data}
            if (chains is not None and labels.isdisjoint(chains)) or len(frames) > 1:
                records[tuple(sorted(data.items()))] += 1
                continue
            signature = tuple(sorted((k, v) for k, v in data.items() if k not in frame_keys and k != "id"))
            if block is original and not frames:
                shared.add(signature)
            identifier = None if signature in shared else data.get("id")
            for other in (frames or models) - {model}:
                records[other, identifier, signature] += 1
        return records

    if tensors(original, before=True) != tensors(result, before=False) or connections(original) != connections(result):
        raise ValueError("The edit changes records outside the selected model or registered chains.")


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
    if len(atom_ids) == len(atoms):
        included = frozenset(atom_ids[index] for index in retained)
        _copy_scoped_category(source, target, "_human_bond.", {"atom_id_1": included, "atom_id_2": included})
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
