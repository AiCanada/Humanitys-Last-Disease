"""Regression coverage for the inferred 21.49 Å peptide link in 3IO4."""

import numpy as np
import pytest
from atomworks.ml.conditions import C_SEQ

from rfproteina.conditions import C_HOT
from rfproteina.conditions_reporting import check_index_group_res_id_gaps
from rfproteina.inference_utils.condition_spec import build_annotated_atom_array_from_condition_spec
from rfproteina.transforms.invariants import check_bond_length_violations


def _peptide(tmp_path, *, gap=2, separation=21.49, explicit=False):
    """Four glycines, with independently configurable geometry and author numbering at 2-3."""
    path = tmp_path / "peptide.cif"
    fields = (
        "group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id "
        "label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id "
        "auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num"
    )
    rows = [
        "data_peptide",
        "_entity.id 1",
        "_entity.type polymer",
        "_entity_poly.entity_id 1",
        "_entity_poly.type 'polypeptide(L)'",
        "loop_",
        "_entity_poly_seq.entity_id",
        "_entity_poly_seq.num",
        "_entity_poly_seq.mon_id",
        "_entity_poly_seq.hetero",
    ]
    rows.extend(f"1 {i} GLY n" for i in range(1, 5))
    rows.append("loop_")
    rows.extend(f"_atom_site.{field}" for field in fields.split())
    for i in range(1, 5):
        author = 394 + i + (gap if i > 2 else 0)
        start = (i - 1) * 4.2 + (separation - 1.3 if i > 2 else 0)
        for j, (atom, x, y) in enumerate([("N", 0, 0), ("CA", 1.45, 0.3), ("C", 2.9, 0), ("O", 3.1, 1.2)]):
            rows.append(
                f"ATOM {4 * i + j} {atom[0]} {atom} . GLY A 1 {i} ? {start + x} {y} 0 1 10 {author} GLY A {atom} 1"
            )
    if explicit:
        rows.extend(
            ["_struct_conn.id covale1", "_struct_conn.conn_type_id covale", "_struct_conn.pdbx_value_order sing"]
        )
        for partner, seq, atom in [(1, 3, "N"), (2, 2, "C")]:
            for field, value in [("asym", "A"), ("comp", "GLY"), ("seq", seq), ("atom", atom)]:
                rows.append(f"_struct_conn.ptnr{partner}_label_{field}_id {value}")
    path.write_text("\n".join(rows) + "\n")
    return path.name


def test_author_gap_survives_contig_and_final_bond_inference(tmp_path):
    spec = {
        "input": _peptide(tmp_path),
        "contig": "8-12, /0, A1-4",
        "conditions": {
            "C_SEQ": {True: [{"select": "sel('A')"}]},
            "C_CRDGRP": {1: [{"select": "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"}]},
            "C_HOT": {True: [{"select": "sel('A/*/3/CA')"}]},
        },
    }
    arr = build_annotated_atom_array_from_condition_spec(spec, spec_dir=tmp_path, validate=True)["atom_array"]
    target = arr.chain_id == "A"
    np.testing.assert_array_equal(arr.res_id[target & (arr.atom_name == "CA")], [1, 2, 5, 6])
    assert C_SEQ.mask(arr)[target].all()
    np.testing.assert_array_equal(C_HOT.mask(arr), target & (arr.res_id == 5) & (arr.atom_name == "CA"))
    i, j = arr.bonds.as_array()[:, :2].T
    links = target[i] & target[j] & (arr.res_id[i] != arr.res_id[j])
    assert set(zip(arr.res_id[i[links]], arr.res_id[j[links]], strict=True)) == {(1, 2), (5, 6)}
    assert not check_bond_length_violations(arr)
    assert not check_index_group_res_id_gaps(arr)
    arr.res_id[arr.res_id >= 5] += 1
    assert check_index_group_res_id_gaps(arr)


@pytest.mark.parametrize("kwargs", [{"gap": 0}, {"explicit": True}, {"separation": 2.5}])
def test_unconfirmed_or_explicit_long_bond_still_fails(tmp_path, kwargs):
    spec = {"input": _peptide(tmp_path, **kwargs), "contig": "A1-4"}
    arr = build_annotated_atom_array_from_condition_spec(spec, spec_dir=tmp_path)["atom_array"]
    (error,) = check_bond_length_violations(arr)
    assert "GLY2:C" in error.message and "GLY3:N" in error.message


@pytest.mark.parametrize("contig, separation, expected", [("A1-4", 1.3, [1, 2, 3, 4]), ("A3-4", 21.49, [1, 2])])
def test_no_gap_at_valid_bond_or_trimmed_boundary(tmp_path, contig, separation, expected):
    spec = {"input": _peptide(tmp_path, separation=separation), "contig": contig}
    arr = build_annotated_atom_array_from_condition_spec(spec, spec_dir=tmp_path)["atom_array"]
    np.testing.assert_array_equal(arr.res_id[arr.atom_name == "CA"], expected)
    assert not check_bond_length_violations(arr)
