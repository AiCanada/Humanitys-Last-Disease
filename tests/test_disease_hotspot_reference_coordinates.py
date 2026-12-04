"""Coordinate evidence for the two deposited protein complexes."""

import gzip
import hashlib
import io
import json
from dataclasses import replace
from pathlib import Path

import pytest
from biotite.structure.io.pdbx import CIFFile

from rfproteina.disease.hotspot_reference_coordinates import verify_deposited_contacts
from rfproteina.disease.hotspot_references import _HSPA1A, _TRYPSIN

_FIXTURES = Path(__file__).parent / "fixtures" / "hotspot_preview" / "reference_interfaces"


def _load(reference):
    raw = gzip.decompress((_FIXTURES / f"{reference.reference_entry}.cif.gz").read_bytes())
    return CIFFile.read(io.StringIO(raw.decode())), hashlib.sha256(raw).hexdigest()


def _change(cif, category, column, index, value):
    table = cif.block[category]
    values = table[column].as_array(str).tolist()
    values[index] = value
    table[column] = values


_COPY_D = replace(_HSPA1A, reference_chain="D", reference_author_chain="D", reference_partner_chain="B",
                  reference_partner_author_chain="B")


@pytest.mark.parametrize(("reference", "assembly", "measurements"), [
    (_HSPA1A, "1", [(2.739,), (2.665,), (2.823,)]),
    (_COPY_D, "2", [(2.570,), (2.669,), (2.685,)]),
    (_TRYPSIN, "1", [(2.730, 2.809), (2.815, 2.900)]),
])
def test_measured_atoms_and_distances(reference, assembly, measurements):
    cif, sha = _load(reference)
    rows = verify_deposited_contacts(cif, reference, sha256=sha)
    assert json.loads(json.dumps(rows, allow_nan=False)) == list(rows)
    assert [tuple(row["distances_angstrom"].values()) for row in rows] == measurements
    for row, contact in zip(rows, reference.contacts, strict=True):
        assert row["assembly_id"] == assembly and row["model"] == 1
        assert row["target"]["label_asym_id"] == reference.reference_chain
        assert row["partner"]["auth_asym_id"] == reference.reference_partner_author_chain
        assert row["target"]["label_seq_id"] == contact.reference_label
        assert row["target"]["auth_seq_id"] == contact.reference_author
        assert row["target"]["atom_id"] == contact.atom
        assert row["target"]["alt_id"] is None and row["target"]["occupancy"] == 1.0
        if contact.water:
            assert list(row["distances_angstrom"]) == ["target_water", "water_partner"]
            assert (row["water"]["label_asym_id"], row["water"]["comp_id"]) == ("O", "HOH")
            assert row["water"]["auth_seq_id"] == int(contact.water.split()[1])
        else:
            assert list(row["distances_angstrom"]) == ["target_partner"]
            assert "water" not in row


@pytest.mark.parametrize(("atom_site_id", "column", "bad_value", "reason"), [
    ("4735", "auth_seq_id", "445", "missing"),         # Required water removed
    ("4802", "Cartn_x", "20.797", "distances"),       # Only one water leg now agrees
    ("2728", "Cartn_z", "nan", "Invalid observation"),
    ("3838", "occupancy", "0.0", "Invalid observation"),
    ("3838", "auth_asym_id", "E", "Conflicting identifiers"),
    ("3838", "label_entity_id", "1", "Conflicting identifiers"),
    ("4735", "pdbx_PDB_model_num", "2", "missing"),
])
def test_unusable_atom_invalidates_whole_contact_set(atom_site_id, column, bad_value, reason):
    cif, sha = _load(_TRYPSIN)
    ids = cif.block["atom_site"]["id"].as_array(str).tolist()
    _change(cif, "atom_site", column, ids.index(atom_site_id), bad_value)
    with pytest.raises(ValueError, match=reason):
        verify_deposited_contacts(cif, _TRYPSIN, sha256=sha)


def test_incompatible_alternate_conformers():
    cif, sha = _load(_TRYPSIN)
    ids = cif.block["atom_site"]["id"].as_array(str).tolist()
    _change(cif, "atom_site", "label_alt_id", ids.index("4735"), "A")
    _change(cif, "atom_site", "label_alt_id", ids.index("3838"), "B")
    with pytest.raises(ValueError, match="conformers"):
        verify_deposited_contacts(cif, _TRYPSIN, sha256=sha)


def test_reference_digest_pair_and_assembly_are_required():
    cif, sha = _load(_HSPA1A)
    with pytest.raises(ValueError, match="reviewed experimental complex"):
        verify_deposited_contacts(cif, _HSPA1A, sha256="0" * 64)
    with pytest.raises(ValueError, match="reviewed experimental complex"):
        verify_deposited_contacts(cif, replace(_HSPA1A, reference_partner_chain="B"), sha256=sha)
    _change(cif, "pdbx_struct_assembly_gen", "asym_id_list", 1, "B,F,H,J")
    with pytest.raises(ValueError, match="biological assembly"):
        verify_deposited_contacts(cif, _COPY_D, sha256=sha)


def test_deposited_partner_accession_is_checked():
    cif, sha = _load(_TRYPSIN)
    _change(cif, "struct_ref", "pdbx_db_accession", 1, "P00760")
    with pytest.raises(ValueError, match="UniProt"):
        verify_deposited_contacts(cif, _TRYPSIN, sha256=sha)
