"""File-format checks only. The minimal atom rows are parser fixtures."""

from pathlib import Path

import gemmi
import pytest

from rfproteina.disease.dssp_input import sequence_index

_CIF = """data_test_generated.cif
_entry.id test_generated.cif
_entity.id 0
_entity.type polymer
_entity_poly.type polypeptide(L)
_entity_poly.entity_id 0
_entity_poly.pdbx_strand_id A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.hetero
_entity_poly_seq.mon_id
_entity_poly_seq.num
0 n GLY 1
0 n ALA 2
loop_
_atom_site.id
_atom_site.group_PDB
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_comp_id
_atom_site.label_seq_id
_atom_site.label_atom_id
_atom_site.auth_asym_id
_atom_site.auth_comp_id
_atom_site.auth_seq_id
_atom_site.auth_atom_id
_atom_site.label_alt_id
_atom_site.pdbx_PDB_ins_code
_atom_site.pdbx_PDB_model_num
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
1 ATOM A 0 GLY 1 N A GLY 1 N . . 1 0 0 0
2 ATOM A 0 GLY 1 C A GLY 1 C . . 1 0 0 0
3 ATOM A 0 ALA 2 N A ALA 2 N . . 1 0 0 0"""


def test_index_preserves_input_and_maps_each_position_once(tmp_path: Path) -> None:
    path = tmp_path / "structure.cif"
    original = _CIF.replace("\n", "\r\n").encode()
    path.write_bytes(original)
    suffix = sequence_index(path)
    assert suffix and path.read_bytes() == original
    assert suffix == sequence_index(path)
    assert b"_atom_site" not in suffix
    block = gemmi.cif.read_string((original + suffix).decode()).sole_block()
    scheme = block.find_mmcif_category("_pdbx_poly_seq_scheme.")
    assert [list(row) for row in scheme] == [
        "A 0 1 GLY 1 1 1 GLY GLY A . n".split(),
        "A 0 2 ALA 2 2 2 ALA ALA A . n".split(),
    ]
    assert len(block.find_mmcif_category("_atom_site.")) == 3
    path.write_bytes(original + suffix)
    assert sequence_index(path) is None


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("_generated.cif", ".cif"),
        ("_entry.id test_generated.cif", "_entry.id other_generated.cif"),
        ("_entity_poly.entity_id 0", "_entity_poly.entity_id 1"),
        ("polypeptide(L)", "other"),
        ("strand_id A", "strand_id 'A B'"),
        ("0 n ALA 2", "0 n ALA 2\n0 n ALA 2"),
        ("0 n ALA 2", "0 n ALA 2\n0 n GLY 3"),
        ("0 n ALA 2", "0 n GLY 2"),
        ("0 n ALA 2", "0 y ALA 2"),
        ("0 n ALA 2", "1 n ALA 2"),
        ("ALA 2", "ALA 0"),
        ("ALA 2", "ALA 3"),
        ("ALA", "UNK"),
        ("3 ATOM A", "3 ATOM B"),
        ("3 ATOM A 0", "3 ATOM A 1"),
        ("3 ATOM", "3 HETATM"),
        ("N A ALA", "N B ALA"),
        ("N A ALA 2", "N A ALA 1"),
        ("N A ALA 2", "N A GLY 2"),
        ("C A GLY 1 C", "N A GLY 1 N"),
        ("C . . 1", "C . . 2"),
        ("C . . 1", "C . B 1"),
        ("C . . 1", "C B . 1"),
        ("C . . 1 0", "C . . 1 ?"),
        ("_atom_site.auth_atom_id", "_atom_site.missing"),
    ],
)
def test_ambiguous_or_inconsistent_mapping(tmp_path: Path, old: str, new: str) -> None:
    path = tmp_path / "test_generated.cif"
    assert old in _CIF
    path.write_text(_CIF.replace(old, new))
    assert sequence_index(path) is None


def test_existing_partial_scheme_and_unreadable_inputs(tmp_path: Path) -> None:
    path = tmp_path / "test_generated.cif"
    assert sequence_index(path) is None
    for content in [
        b"\xff",
        b"HEADER",
        b"",
        _CIF[:-1].encode(),
        (_CIF + "\ndata_other\n_entry.id other").encode(),
        (_CIF + "\n_PDBX_POLY_SEQ_SCHEME.asym_id A").encode(),
    ]:
        path.write_bytes(content)
        assert sequence_index(path) is None
        assert path.read_bytes() == content
    pdb = path.with_suffix(".pdb")
    pdb.write_text(_CIF)
    assert sequence_index(pdb) is None
