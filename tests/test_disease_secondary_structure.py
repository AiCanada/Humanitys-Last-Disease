"""Secondary-structure codes belong to observed CIF rows, even when author IDs collide."""

import gzip
import io
import math
from pathlib import Path

import pytest
from biotite.structure.io.pdbx import CIFFile

from rfproteina.disease.secondary_structure import secondary_structure_runs, secondary_structure_view

_ATOM_FIELDS = (
    "group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id "
    "label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy "
    "auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num"
).split()


def _atom(number, *, chain="P", model=1, name="CA", xyz=(1, 2, 3), alt=".", occupancy=1):
    # All chains deliberately reuse author chain A, author residue 99, and distinct
    # insertion codes. The deposited label numbering remains unique within a chain.
    return (
        "ATOM", "N" if name == "N" else "C", name, alt, "ALA", chain, "1", number,
        chr(ord("A") + number - 1), *xyz, occupancy, 99, "ALA", "A", name, model,
    )


def _cif(rows, *, conf=(), sheets=()):
    records = [
        "data_secondary", "_entry.id TEST", "loop_", "_entity.id", "_entity.type",
        "1 polymer", "2 polymer", "3 non-polymer", "#", "loop_", "_entity_poly.entity_id", "_entity_poly.type",
        "1 'polypeptide(L)'", "2 polyribonucleotide", "#", "loop_", "_struct_asym.id", "_struct_asym.entity_id",
        "P 1", "Q 1", "R 2", "L 3", "#",
    ]
    if conf:
        records.extend(["loop_", "_struct_conf.id", "_struct_conf.conf_type_id"])
        records.extend("_struct_conf." + name for name in
                       ("beg_label_asym_id", "beg_label_seq_id", "end_label_asym_id", "end_label_seq_id"))
        records.extend(f"conf{i} {kind} {chain} {start} {chain} {end}"
                       for i, (kind, chain, start, end) in enumerate(conf, 1))
        records.append("#")
    if sheets:
        records.extend(["loop_", "_struct_sheet_range.sheet_id", "_struct_sheet_range.id"])
        records.extend("_struct_sheet_range." + name for name in
                       ("beg_label_asym_id", "beg_label_seq_id", "end_label_asym_id", "end_label_seq_id"))
        records.extend(f"sheet {i} {chain} {start} {chain} {end}"
                       for i, (chain, start, end) in enumerate(sheets, 1))
        records.append("#")
    records.extend(["loop_", *("_atom_site." + field for field in _ATOM_FIELDS)])
    for i, row in enumerate(rows):
        # CIF row offsets differ from both author numbering and the atom-site IDs.
        records.append(" ".join(map(str, (row[0], 101 + i * 2, *row[1:]))))
    return "\n".join([*records, "#", ""])


def _codes(text):
    by_serial = {}
    previous = -1
    for first, last, code, source, _flags in secondary_structure_runs(text):
        assert previous < first <= last
        assert code in {"H", "E", "C"}
        assert source in {0, 1}
        by_serial.update((serial, (code, source)) for serial in range(first, last + 1))
        previous = last
    return by_serial


def test_4y0y_archive_labels_its_helix_and_strand_and_excludes_solvent():
    file = Path(__file__).parent / "fixtures/hotspot_preview/reference_interfaces/4Y0Y.cif.gz"
    with gzip.open(file, "rt", encoding="utf-8") as handle:
        text = handle.read()
    atoms = CIFFile.read(io.StringIO(text)).block["atom_site"]
    chain = atoms["label_asym_id"].as_array(str)
    seq = atoms["label_seq_id"].as_array(str)
    comp = atoms["label_comp_id"].as_array(str)
    codes = _codes(text)

    # 4Y0Y's helix AA1 spans label A38–42 (author E55–59). Its first
    # deposited beta strand spans A5–6. Include both boundaries and all atoms.
    for numbers, code in (({"38", "39", "40", "41", "42"}, "H"), ({"5", "6"}, "E")):
        rows = [i for i, (c, n) in enumerate(zip(chain, seq, strict=True)) if c == "A" and n in numbers]
        assert {seq[i] for i in rows} == numbers
        assert {codes[i] for i in rows} == {(code, 0)}
    water = {i for i, residue in enumerate(comp) if residue == "HOH"}
    assert water and water.isdisjoint(codes)


def test_deposited_conformations_follow_label_ids_and_leave_conflicts_unassigned():
    rows = [_atom(i, chain=chain) for chain in ("P", "Q") for i in range(1, 5)]
    text = _cif(
        rows,
        conf=[("HELX_RH_AL_P", "P", 1, 3), ("STRN_P", "Q", 1, 2), ("TURN_P", "Q", 3, 4)],
        sheets=[("P", 3, 4)],
    )
    assert _codes(text) == {
        0: ("H", 0), 1: ("H", 0), 3: ("E", 0), 4: ("E", 0), 5: ("E", 0), 6: ("C", 0), 7: ("C", 0),
    }


def test_nucleic_acids_and_free_amino_acid_ligands_receive_no_protein_code():
    rows = [
        _atom(1),
        ("ATOM", "P", "P", ".", "G", "R", 2, 1, "?", 3, 4, 5, 1, 99, "G", "A", "P", 1),
        ("HETATM", "C", "CA", ".", "ALA", "L", 3, ".", "?", 4, 5, 6, 1, 99, "ALA", "A", "CA", 1),
    ]
    text = _cif(rows, conf=[("HELX_P", "P", 1, 1), ("HELX_RH_A_N", "R", 1, 1)])
    assert _codes(text) == {0: ("H", 0)}


def _helix_xyz(i):
    angle = math.radians(i * 100)
    return round(2.3 * math.cos(angle), 4), round(2.3 * math.sin(angle), 4), 1.5 * i


def test_psea_uses_highest_occupancy_ca_and_keeps_models_independent():
    rows = []
    for i in range(1, 13):
        rows.extend((
            _atom(i, xyz=(8 * i, 0, 0), alt="A", occupancy=0.1),
            _atom(i, xyz=_helix_xyz(i), alt="B", occupancy=0.9),
        ))
    # Same residue IDs in a second model that has no C-alpha trace.
    rows.extend(_atom(i, model=2, name="N", xyz=_helix_xyz(i)) for i in range(1, 13))
    codes = _codes(_cif(rows))
    assert codes[11] == ("H", 1)
    assert not (set(range(24, 36)) & codes.keys())


@pytest.mark.parametrize("positions", [[1, 2, 3], [1, 2, 3, 7, 8, 9]])
def test_short_or_discontinuous_traces_do_not_acquire_a_coil_code(positions):
    rows = [_atom(i, xyz=_helix_xyz(offset)) for offset, i in enumerate(positions)]
    assert not _codes(_cif(rows))


@pytest.mark.parametrize("spacing", [0.0, 0.1, 3.8])
def test_collapsed_and_collinear_coordinates_cannot_establish_coil(spacing):
    rows = [_atom(i, xyz=(i * spacing, 0, 0)) for i in range(1, 13)]
    assert not _codes(_cif(rows))


def test_broken_sheet_loop_leaves_other_annotations_available():
    text = _cif([_atom(1), _atom(2)], conf=[("HELX_P", "P", 1, 1)], sheets=[("P", 2, 2)])
    text = text.replace("sheet 1 P 2 P 2", "sheet 1 P 2 P")
    assert _codes(text) == {0: ("H", 0)}


def test_wide_ranges_only_cover_observed_rows():
    distant = 1_000_000_000
    second = list(_atom(2))
    second[7] = distant
    text = _cif([_atom(1), second], sheets=[("P", 1, distant)])
    assert _codes(text) == {0: ("E", 0), 1: ("E", 0)}


def test_contradictory_atom_and_chain_entities_are_left_unassigned():
    inconsistent = list(_atom(2))
    inconsistent[6] = "2"
    text = _cif([_atom(1), inconsistent], conf=[("HELX_P", "P", 1, 2)])
    assert _codes(text) == {0: ("H", 0)}


@pytest.mark.parametrize("with_polymer_table", [True, False])
def test_explicit_nonpolymer_entity_cannot_receive_a_protein_annotation(with_polymer_table):
    ligand = list(_atom(1, chain="L"))
    ligand[6] = "3"
    text = _cif([_atom(1), ligand], conf=[("HELX_P", "P", 1, 1), ("HELX_P", "L", 1, 1)])
    if with_polymer_table:
        text = text.replace("2 polyribonucleotide", "2 polyribonucleotide\n3 'polypeptide(L)'")
    else:
        text = text.replace("_entity_poly.", "_unused.")
    assert _codes(text) == {0: ("H", 0)}


@pytest.mark.parametrize("protein_first", [True, False])
@pytest.mark.parametrize("conflict", ["polymer type", "chain entity"])
def test_ambiguous_identity_is_order_independent_and_local_to_affected_chain(conflict, protein_first):
    dubious = list(_atom(1, chain="R"))
    if conflict == "polymer type":
        dubious[6] = "2"
        original, alternate = "2 polyribonucleotide", "2 'polypeptide(L)'"
    else:
        original, alternate = "R 2", "R 1"
    text = _cif([_atom(1), dubious], conf=[("HELX_P", "P", 1, 1), ("HELX_P", "R", 1, 1)])
    entries = (alternate, original) if protein_first else (original, alternate)
    text = text.replace(original + "\n", "\n".join(entries) + "\n", 1)
    assert _codes(text) == {0: ("H", 0)}


def test_sparse_grid_preserves_handedness_and_keeps_evidence_if_estimation_cannot_fit(monkeypatch):
    from rfproteina.disease import secondary_structure

    rows = []
    for i in range(1, 25):
        x, y, z = _helix_xyz(i)
        # Turn the helix axis onto the space diagonal with a proper rotation.
        coords = (x / math.sqrt(2) + y / math.sqrt(6) + z / math.sqrt(3),
                  -x / math.sqrt(2) + y / math.sqrt(6) + z / math.sqrt(3),
                  -2 * y / math.sqrt(6) + z / math.sqrt(3))
        rows.append(_atom(i, xyz=coords))
    text = _cif(rows, conf=[("HELX_P", "P", 1, 1)])
    expected = _codes(text)
    assert expected[10] == ("H", 1)
    monkeypatch.setattr(secondary_structure, "_MAX_PSEA_GRID_CELLS", 30)
    assert _codes(text) == expected
    monkeypatch.setattr(secondary_structure, "_MAX_PSEA_GRID_CELLS", 1)
    assert _codes(text) == {0: ("H", 0)}


def test_archive_residue_index_uses_one_observed_atom_of_each_assigned_residue():
    archive = Path(__file__).parent / "fixtures/hotspot_preview/reference_interfaces/4Y0Y.cif.gz"
    with gzip.open(archive, "rt", encoding="utf-8") as handle:
        text = handle.read()
    view = secondary_structure_view(text)
    assert view["secondary_structure"] == secondary_structure_runs(text)
    assigned_rows = {row for first, last, *_ in view["secondary_structure"] for row in range(first, last + 1)}
    atoms = CIFFile.read(io.StringIO(text)).block["atom_site"]
    model, chain, seq, atom = (atoms[name].as_array(str) for name in (
        "pdbx_PDB_model_num", "label_asym_id", "label_seq_id", "label_atom_id",
    ))
    x, y, z, occupancy = (atoms[name].as_array(float) for name in (
        "Cartn_x", "Cartn_y", "Cartn_z", "occupancy",
    ))
    expected = {}
    for row in assigned_rows:
        if occupancy[row] > 0 and all(map(math.isfinite, (x[row], y[row], z[row]))):
            expected.setdefault((model[row], chain[row], int(seq[row])), set()).add(row)
    entries = view["secondary_residues"]
    assert expected and len(entries) == len(expected)
    assert {(m, c, n) for _, m, c, n, _ in entries} == expected.keys()
    for representative, m, c, n, spans in entries:
        observed = expected[m, c, n]
        assert representative in observed
        if any(atom[i] == "CA" for i in observed):
            assert atom[representative] == "CA"
        members = [row for first, last in zip(spans[::2], spans[1::2], strict=True) for row in range(first, last + 1)]
        assert members == sorted(observed)


def test_residue_index_keeps_models_separate_and_uses_valid_representatives():
    rows = [
        _atom(1, name="N"),                                  # P1 has several conformers
        _atom(1, alt="B", occupancy=0.3),
        _atom(1, chain="Q"),
        _atom(1, model=2),
        _atom(1, alt="A", occupancy=0.7),
        _atom(1, alt="C", occupancy=1, xyz=("nan", 0, 0)),
        _atom(2, xyz=("?", 0, 0)),                          # use the observed N on P2
        _atom(2, name="N"),
        _atom(3, xyz=(0, "?", 0)),                          # P3 has no finite coordinate
        _atom(4),                                           # conflicting assignments on P4
        _atom(5),                                           # P5 lacks an assignment
        _atom(2, name="CB", occupancy=0),
    ]
    text = _cif(rows, conf=[("HELX_P", "P", 1, 4), ("TURN_P", "Q", 1, 1)], sheets=[("P", 4, 4)])
    entries = secondary_structure_view(text)["secondary_residues"]
    assert len(entries) == 4
    assert {(m, c, n): (representative, spans) for representative, m, c, n, spans in entries} == {
        ("1", "P", 1): (4, [0, 1, 4, 4]), ("1", "P", 2): (7, [7, 7]),
        ("1", "Q", 1): (2, [2, 2]), ("2", "P", 1): (3, [3, 3]),
    }


@pytest.mark.parametrize("text", ["data_empty\n", _cif([_atom(1), _atom(2)])])
def test_residue_index_is_empty_when_coordinates_have_no_assignments(text):
    assert secondary_structure_view(text) == {"secondary_structure": [], "secondary_residues": []}


def _component_atom(comp, atom, element, number, *, insertion="?", model=1, occupancy=1):
    chain, entity = {"HOH": ("W", 4), "ZN": ("Z", 5)}.get(comp, ("L", 3))
    return (
        "HETATM", element, atom, ".", comp, chain, entity, ".", insertion,
        4, 5, 6, occupancy, number, comp, "A", atom, model,
    )


def _assert_model_tables(view, original):
    table = CIFFile.read(io.StringIO(original)).block["atom_site"]
    tables = view["coordinate_model_atoms"]
    for (_model, spans), body in zip(view["coordinate_models"], tables["bodies"], strict=True):
        rows = [i for first, last in zip(spans[::2], spans[1::2], strict=True) for i in range(first, last + 1)]
        frame = CIFFile.read(io.StringIO(tables["header"] + body)).block["atom_site"]
        assert set(frame) == set(table)
        for field in table:
            assert frame[field].as_array(str).tolist() == table[field].as_array(str)[rows].tolist()


def test_coordinate_models_cover_interleaved_rows_without_requiring_structure_assignments():
    text = _cif([
        _atom(1, model=8, xyz=("1.0000012345", 2, 3)), _component_atom("GOL", "O1", "O", 2, model=8),
        _atom(1, model=3, occupancy=0), _atom(1, model=8, alt="B"),
        _atom(1, model=11), _component_atom("HOH", "O", "O", 5, model=3),
    ])
    text = text.replace("_entry.id TEST", "_entry.id TEST\n_cell.length_a 111.1")
    expected = [["8", [0, 1, 3, 3]], ["3", [2, 2, 5, 5]], ["11", [4, 4]]]
    for require_coordinates in (False, True):
        view = secondary_structure_view(text, require_coordinates=require_coordinates)
        assert view["coordinate_models"] == expected
        assert "cif" not in view
        _assert_model_tables(view, text)
        payload = view["coordinate_model_atoms"]
        for body in payload["bodies"]:
            cell = CIFFile.read(io.StringIO(payload["header"] + body)).block["cell"]
            assert cell["length_a"].as_item() == "111.1"


def test_implicit_cif_model_uses_the_same_identifier_as_the_annotation_index():
    text = _cif([_atom(1, model="?"), _atom(2, model=1), _atom(1, model=2), _atom(3, model=".")])
    assert secondary_structure_view(text)["coordinate_models"] == [["1", [0, 1, 3, 3]], ["2", [2, 2]]]


def test_cif_components_keep_exact_observed_rows_and_distinct_author_insertions_and_models():
    rows = [
        _atom(1),
        _component_atom("GOL", "C1", "C", 101),
        _component_atom("GOL", "C1", "C", 101, insertion="A"),
        _component_atom("GOL", "O1", "O", 101),
        _component_atom("GOL", "O2", "O", 101, occupancy=0),
        _component_atom("HOH", "O", "O", 102),
        _component_atom("ZN", "ZN", "Zn", 103),
        _component_atom("GOL", "C1", "C", 101, model=2),
    ]
    text = _cif(rows, conf=[("HELX_P", "P", 1, 1)])
    text = text.replace("3 non-polymer", "3 non-polymer\n4 water\n5 non-polymer").replace("L 3", "L 3\nW 4\nZ 5", 1)
    view = secondary_structure_view(text)
    assert _codes(text) == {0: ("H", 0)}
    actual = {}
    for anchor, model, chain, auth, spans, kind, component, het in view["component_residues"]:
        observed = [i for first, last in zip(spans[::2], spans[1::2], strict=True) for i in range(first, last + 1)]
        assert anchor in observed and het == "all"
        actual[model, chain, auth, component] = (kind, observed)
    assert actual == {
        ("1", "L", "101", "GOL"): ("ligand", [1, 3]),
        ("1", "L", "101A", "GOL"): ("ligand", [2]),
        ("1", "W", "102", "HOH"): ("water", [5]),
        ("1", "Z", "103", "ZN"): ("ion", [6]),
        ("2", "L", "101", "GOL"): ("ligand", [7]),
    }


def test_ligand_only_cif_without_label_sequence_column_remains_inspectable():
    text = _cif([_component_atom("GOL", "C1", "C", 15), _component_atom("GOL", "O1", "O", 15)])
    text = text.replace("_atom_site.label_seq_id", "_atom_site.unused_seq_id")
    view = secondary_structure_view(text)
    assert view["secondary_structure"] == []
    assert view["secondary_residues"] == []
    [component] = view["component_residues"]
    anchor, model, chain, auth, spans, kind, name, het = component
    assert anchor in (0, 1)
    assert (model, chain, auth, spans, kind, name, het) == ("1", "L", "15", [0, 1], "ligand", "GOL", "all")


def _pdb_atom(serial, comp, number, *, atom="CA", element="C", record="ATOM", insertion=" ", xyz=(1, 2, 3)):
    field = (" " + atom if len(element) == 1 else atom).ljust(4)
    x, y, z = xyz
    return (
        f"{record:<6}{serial:5d} {field} {comp:>3s} A{number:4d}{insertion}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{20.0:6.2f}          {element:>2s}"
    )


def test_pdb_deposited_ranges_use_author_insertions_and_modified_polymer_identity():
    pdb = "\n".join([
        "HEADER    SECONDARY STRUCTURE DISPLAY",
        "SEQRES   1 A    6  ALA ALA MSE GLY VAL SER",
        "MODRES TEST MSE A   11  MET  SELENOMETHIONINE",
        "HELIX    1  H1 ALA A   10A MSE A   11  1                                   2",
        "SHEET    1  S1 1 GLY A  12  VAL A  13  0",
        _pdb_atom(5, "ALA", 10),
        _pdb_atom(7, "ALA", 10, insertion="A"),
        _pdb_atom(11, "MSE", 11, record="HETATM"),
        _pdb_atom(15, "GLY", 12),
        _pdb_atom(19, "VAL", 13),
        _pdb_atom(25, "SER", 14),
        "TER",
        _pdb_atom(33, "GOL", 201, record="HETATM", atom="C1"),
        _pdb_atom(35, "GOL", 201, record="HETATM", atom="O1", element="O"),
        _pdb_atom(71, "HOH", 202, record="HETATM", atom="O", element="O"),
        _pdb_atom(77, "ZN", 203, record="HETATM", atom="ZN", element="ZN"),
        "END", "",
    ])
    view = secondary_structure_view(pdb)
    table = CIFFile.read(io.StringIO(view["cif"])).block["atom_site"]
    auth, insertion, name = (table[key].as_array(str) for key in ("auth_seq_id", "pdbx_PDB_ins_code", "label_comp_id"))
    codes = {}
    for first, last, code, source, _ in view["secondary_structure"]:
        for row in range(first, last + 1):
            codes[auth[row], insertion[row].strip("?."), name[row]] = code, source
    assert codes == {
        ("10", "A", "ALA"): ("H", 2), ("11", "", "MSE"): ("H", 2),
        ("12", "", "GLY"): ("E", 2), ("13", "", "VAL"): ("E", 2),
    }
    categories = {}
    for anchor, model, _, _, spans, kind, component, het in view["component_residues"]:
        rows = [i for first, last in zip(spans[::2], spans[1::2], strict=True) for i in range(first, last + 1)]
        assert anchor in rows and model == "1" and het == "all"
        assert {name[row] for row in rows} == {component}
        categories[component] = kind
    assert categories == {"GOL": "ligand", "MSE": "modified", "HOH": "water", "ZN": "ion"}


def test_pdb_coordinates_without_deposited_ranges_keep_psea_provenance():
    text = "\n".join([
        *(_pdb_atom(i, "ALA", i, xyz=_helix_xyz(i)) for i in range(1, 13)),
        "TER", "END", "",
    ])
    view = secondary_structure_view(text)
    by_row = {row: (code, source) for start, end, code, source, _ in view["secondary_structure"]
              for row in range(start, end + 1)}
    assert by_row[5] == ("H", 1)
    assert ("C", 1) in by_row.values()


def test_pdb_conect_is_model_scoped_and_reciprocal_records_preserve_bond_order():
    atoms = [
        _pdb_atom(33, "GOL", 1, record="HETATM", atom="C1"),
        _pdb_atom(35, "GOL", 1, record="HETATM", atom="O1", element="O"),
        _pdb_atom(37, "GOL", 1, record="HETATM", atom="C2"),
    ]
    text = "\n".join([
        "MODEL        1", *atoms, "CONECT   33   37", "ENDMDL",
        "MODEL        2", *atoms, "ENDMDL",
        "CONECT   33   35   35", "CONECT   35   33   33",
        "CONECT   33  909", "END", "",
    ])
    assert secondary_structure_view(text)["component_bonds"] == [[0, 1, 2], [0, 2, 1], [3, 4, 2]]


def test_pdb_model_membership_uses_deposited_numbers_and_display_rows():
    atoms = [_pdb_atom(37, "ALA", 1), _pdb_atom(51, "GOL", 7, record="HETATM", atom="C1")]
    text = "\n".join(["MODEL        4", *atoms, "ENDMDL", "MODEL       19", *atoms, "ENDMDL", "END", ""])
    view = secondary_structure_view(text, require_coordinates=True)
    assert view["coordinate_models"] == [["4", [0, 1]], ["19", [2, 3]]]
    table = CIFFile.read(io.StringIO(view["cif"])).block["atom_site"]
    assert table["pdbx_PDB_model_num"].as_array(str).tolist() == ["4", "4", "19", "19"]
    _assert_model_tables(view, view["cif"])


@pytest.mark.parametrize("x_field", ["        ", "     NaN", "     inf", "  broken"])
def test_pdb_malformed_coordinates_do_not_become_atoms_at_the_origin(x_field):
    first = _pdb_atom(1, "ALA", 1)
    second = _pdb_atom(2, "GOL", 5, record="HETATM", atom="C1")
    text = "\n".join((first, second[:30] + x_field + second[38:], "END", ""))
    with pytest.raises(ValueError, match="coordinates"):
        secondary_structure_view(text)


def test_archived_components_agree_with_atom_record_and_residue_chemistry():
    file = Path(__file__).parent / "fixtures/hotspot_preview/reference_interfaces/4Y0Y.cif.gz"
    with gzip.open(file, "rt", encoding="utf-8") as handle:
        text = handle.read()
    view = secondary_structure_view(text)
    atoms = CIFFile.read(io.StringIO(text)).block["atom_site"]
    group, comp = (atoms[name].as_array(str) for name in ("group_PDB", "label_comp_id"))
    occupancy = atoms["occupancy"].as_array(float)
    deposited = {i for i, record in enumerate(group) if record == "HETATM" and occupancy[i] > 0}
    indexed = set()
    for anchor, _, _, _, spans, kind, name, het in view["component_residues"]:
        rows = {i for start, end in zip(spans[::2], spans[1::2], strict=True) for i in range(start, end + 1)}
        assert het == "all" and anchor in rows and indexed.isdisjoint(rows)
        assert {comp[i] for i in rows} == {name}
        assert kind == {"CA": "ion", "GOL": "ligand", "SO4": "ligand", "HOH": "water"}[name]
        indexed.update(rows)
    assert indexed == deposited


def test_cif_hetero_record_flags_follow_each_atom_in_a_component():
    glycerol = _component_atom("GOL", "C1", "C", 1)
    second = _component_atom("GOL", "O1", "O", 1)
    third = _component_atom("GOL", "C1", "C", 2)
    text = _cif([("ATOM", *glycerol[1:]), second, ("ATOM", *third[1:])])
    entries = secondary_structure_view(text)["component_residues"]
    assert [(auth, spans, kind, het) for _, _, _, auth, spans, kind, _, het in entries] == [
        ("1", [0, 1], "ligand", [1, 1]), ("2", [2, 2], "ligand", "none"),
    ]


def test_uploaded_uppercase_cif_preserves_quoted_values_row_order_and_deposited_source():
    import gemmi

    rows = [_atom(1), _component_atom("GOL", "C1", "C", 101), _atom(2)]
    ordinary = _cif(rows, conf=[("HELX_P", "P", 1, 2)])
    extra = "_entry.details\n;This is mixed Case.\nLOOP_ and _ATOM_SITE.CARTN_X are data here.\n;\n"
    ordinary = ordinary.replace("_entry.id TEST", "_entry.id 'Test entry'\n" + extra)
    original = "\n".join(
        line.upper() if line == "loop_" or line.startswith(("_atom_site.", "_struct_conf."))
        else line.replace("data_secondary", "DaTa_secondary") for line in ordinary.split("\n")
    )
    view = secondary_structure_view(original, require_coordinates=True)
    expected = secondary_structure_view(ordinary)
    for key in ("secondary_structure", "secondary_residues", "component_residues"):
        assert view[key] == expected[key]
    block = gemmi.cif.read_string(view["cif"]).sole_block()
    assert list(block.find_values("_atom_site.label_comp_id")) == ["ALA", "GOL", "ALA"]
    source = gemmi.cif.read_string(original).sole_block()
    for tag in ("_entry.details", "_entry.id"):
        assert block.find_value(tag) == source.find_value(tag)
    assert "cif" not in secondary_structure_view(_cif(rows), require_coordinates=True)


def test_pdb_atom_and_hetatm_within_one_modified_residue_keep_original_records():
    pdb = "\n".join((
        _pdb_atom(11, "MSE", 5, atom="N", element="N"),
        _pdb_atom(13, "MSE", 5, record="HETATM", atom="SE", element="SE"),
        "TER", "END", "",
    ))
    view = secondary_structure_view(pdb)
    atoms = CIFFile.read(io.StringIO(view["cif"])).block["atom_site"]
    assert list(atoms["group_PDB"].as_array(str)) == ["ATOM", "HETATM"]
    [component] = view["component_residues"]
    assert component[4:] == [[0, 1], "modified", "MSE", [1, 1]]
