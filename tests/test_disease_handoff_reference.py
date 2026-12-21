"""Public reference metadata is optional and stays separate from model evidence."""

import hashlib
import json
from contextlib import nullcontext
from unittest.mock import patch

import pytest

from rfproteina.disease import handoff_reference as reference

SOURCE = """data_test
_entry.id 1ABC
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
loop_
_entity_poly.entity_id
_entity_poly.pdbx_seq_one_letter_code_can
1 ACDE
"""
INTERFACE = {
    "blocker": "target_interface_intended_reference_unmapped",
    "intended_accession": "P24394",
    "source_decoded_sha256": hashlib.sha256(SOURCE.encode()).hexdigest(),
    "chains": [{"chain": "A", "author_chain": "X", "segments": [{"accession": "Q53EP8"}]}],
}


def public_entry():
    return {
        "rcsb_polymer_entity_container_identifiers": {
            "entry_id": "1ABC", "entity_id": "1", "asym_ids": ["A"], "auth_asym_ids": ["X"],
        },
        "entity_poly": {"pdbx_seq_one_letter_code_can": "ACDE"},
        "rcsb_polymer_entity_align": [{
            "provenance_source": "SIFTS", "reference_database_name": "UniProt",
            "reference_database_accession": "P24394",
            "aligned_regions": [{"entity_beg_seq_id": 1, "length": 4, "ref_beg_seq_id": 3}],
        }],
    }


def lookup(payload):
    with patch.object(reference, "_read", return_value=(payload, "a" * 64, "2026-01-01T00:00:00Z")) as read:
        result = reference.lookup(SOURCE, "1abc", INTERFACE)
    read.assert_called_once_with("1ABC", "1")
    return result


def test_exact_reference_is_context_only_and_conflicts_are_preserved():
    result = lookup(public_entry())
    assert result["status"] == "alternate_mapping"
    assert result["scope"] == "deposited_target_only"
    assert result["source_decoded_sha256"] == INTERFACE["source_decoded_sha256"]
    assert result["response_sha256"] == "a" * 64
    assert result["deposited_accessions"] == ["Q53EP8"]
    assert result["sifts_accession"] == "P24394"
    assert result["regions"] == [{"entity_begin": 1, "entity_end": 4, "reference_begin": 3}]
    assert {"qualification_status", "measurements", "verdict", "heavy_atom_pairs"}.isdisjoint(result)


def test_local_resolution_and_ambiguous_or_non_public_inputs_never_leave_machine():
    with patch.object(reference, "_read") as read:
        for source, entry, changes in (
            (SOURCE, "1ABC", {"blocker": ""}),
            (SOURCE, "1ABC", {"blocker": "target_interface_carrier_only"}),
            (SOURCE, "1ABC", {"chains": INTERFACE["chains"] * 2}),
            (SOURCE, "1ABC", {"chains": [{}]}),
            (SOURCE, "1ABC", {"intended_accession": "Q53EP8"}),
            (SOURCE, "1ABC", {"intended_accession": "unknown"}),
            (SOURCE, "1ABC/2", {}),
            (SOURCE, "2ABC", {}),
            (SOURCE.replace("A 1", "A 1\nA 2"), "1ABC", {}),
            (SOURCE.replace("A 1", "A private"), "1ABC", {}),
            (SOURCE.replace("ACDE", "?"), "1ABC", {}),
            ("invalid", "1ABC", {}),
        ):
            assert not reference.lookup(source, entry, {**INTERFACE, **changes})
        read.assert_not_called()


@pytest.mark.parametrize("change", [
    {"entry_id": "2ABC"}, {"entity_id": "2"}, {"asym_ids": ["Z"]},
    {"auth_asym_ids": ["Y"]}, {"asym_ids": "ABC"},
    {"asym_ids": ["A", "B"], "auth_asym_ids": ["Y", "X"]},
    {"asym_ids": ["A", "A"], "auth_asym_ids": ["X", "Y"]},
])
def test_mismatched_public_entity_rejected(change):
    payload = public_entry()
    payload["rcsb_polymer_entity_container_identifiers"].update(change)
    assert lookup(payload)["status"] == "entity_mismatch"


def test_sequence_mismatch_or_unavailable_service_cannot_supply_a_mapping():
    payload = public_entry()
    payload["entity_poly"]["pdbx_seq_one_letter_code_can"] = "ACDF"
    assert lookup(payload)["status"] == "entity_mismatch"
    with patch.object(reference, "_read", side_effect=TimeoutError):
        result = reference.lookup(SOURCE, "1ABC", INTERFACE)
    assert result["status"] == "unavailable"
    assert "sifts_accession" not in result
    assert lookup({})["status"] == "unavailable"


@pytest.mark.parametrize("change", [
    {"length": True}, {"length": -1}, {"length": 5}, {"entity_beg_seq_id": 0}, {"ref_beg_seq_id": 0},
])
def test_malformed_regions_never_count_as_alignments(change):
    payload = public_entry()
    payload["rcsb_polymer_entity_align"][0]["aligned_regions"][0].update(change)
    assert lookup(payload)["status"] == "no_exact_alignment"


def test_ambiguous_overlapping_and_foreign_alignments_are_rejected():
    payload = public_entry()
    rows = payload["rcsb_polymer_entity_align"]
    rows.append(rows[0])
    assert lookup(payload)["status"] == "no_exact_alignment"
    rows.pop()
    regions = rows[0]["aligned_regions"]
    regions[0]["length"] = 2
    regions.append({"entity_beg_seq_id": 3, "ref_beg_seq_id": 4, "length": 2})
    assert lookup(payload)["status"] == "no_exact_alignment"
    regions[-1].update(entity_beg_seq_id=2, ref_beg_seq_id=5)
    assert lookup(payload)["status"] == "no_exact_alignment"
    regions.pop()
    rows[0].update(reference_database_accession="Q53EP8")
    assert lookup(payload)["status"] == "no_exact_alignment"


def test_network_boundary_is_a_bounded_get_with_public_identifiers_only():
    raw = json.dumps(public_entry()).encode()
    with patch.object(reference, "slot", return_value=nullcontext()), patch.object(reference, "HTTPSConnection") as conn:
        response = conn.return_value.getresponse.return_value
        response.status = 200
        response.read.return_value = raw
        read = reference._read.__wrapped__
        for entry, entity in (("../1ABC", "1"), ("1ABC", "1?data"), ("1ABC", "private")):
            with pytest.raises(ValueError):
                read(entry, entity)
        conn.assert_not_called()
        payload, digest, _ = read("1ABC", "1")
        assert payload == public_entry() and digest == hashlib.sha256(raw).hexdigest()
        conn.assert_called_once_with("data.rcsb.org", timeout=6)
        conn.return_value.request.assert_called_once_with(
            "GET", "/rest/v1/core/polymer_entity/1ABC/1",
            headers={"Accept": "application/json", "User-Agent": reference.USER_AGENT},
        )
        response.read.assert_called_once_with(reference._LIMIT + 1)
        conn.return_value.close.assert_called_once()
        response.status = 302
        with pytest.raises(OSError):
            read("1ABC", "1")
        response.status = 200
        response.read.return_value = b"x" * (reference._LIMIT + 1)
        with pytest.raises(ValueError):
            read("1ABC", "1")
