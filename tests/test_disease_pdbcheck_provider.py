"""PDBCheck's native inter-chain contact counts on exact generated coordinates."""

from __future__ import annotations

import hashlib

import pytest

from rfproteina.disease import pdbcheck_screen as screen


def _cif(rows, connections=""):
    header = """data_design
loop_
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.label_alt_id
_atom_site.occupancy
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
"""
    return (header + "\n".join(f"{i} {line}" for i, line in enumerate(rows, 1)) + "\n" + connections).encode()


def _atom(chain, residue, name, element, x, *, comp="ALA", alt=".", occ=1, model=1, label=None, insertion="?"):
    return f"{element} {name} {comp} {label or chain} {residue} {chain} {residue} {insertion} {alt} {occ} {x} 0 0 {model}"


@pytest.fixture(autouse=True)
def _native_runtime():
    pytest.importorskip("pdbcheck")
    assert screen.asset_available()


def test_native_categories_preserve_chain_identity_and_coordinate_precision():
    rows = []
    for residue, (element_a, name_a, element_b, name_b, distance) in enumerate((
        ("C", "CA", "N", "N", 2.1999),
        ("N", "N", "O", "O", 2.1),
        ("N", "N", "O", "O", 2.5),
        ("C", "CA", "N", "N", 2.9),
    ), 1):
        x = residue * 20
        rows.extend((_atom("long_A", residue, name_a, element_a, x),
                     _atom("long_B", residue, name_b, element_b, x + distance)))
    raw = _cif(rows)
    structure = screen._structure(raw)
    assert {atom.chain for atom in structure.atoms} == {"long_A", "long_B"}
    assert screen.measure(raw) == {
        "steric": 1, "tight": 1, "polar": 1, "carbon": 1, "eligible_atoms": 8, "eligible_chains": 2,
    }


def test_declared_interchain_covalent_link_and_exclusions():
    raw = _cif([
        _atom("author_A", 17, "CA", "C", 0, label="L1", insertion="J"),
        _atom("author_B", 2, "N", "N", 1.2, label="L2"),
        _atom("author_A", 18, "O", "O", 20, label="L1"),
        _atom("author_B", 3, "O", "O", 30, label="L2"),
        _atom("author_B", 3, "O", "O", 0.1, label="L2", alt="B"),
        _atom("author_B", 3, "H", "H", 0.1, label="L2"),
        _atom("author_B", 4, "CA", "C", 0.1, label="L2", occ=0),
        _atom("author_B", 5, "O", "O", 0.1, label="L2", comp="HOH"),
    ], """loop_
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
covale L1 17 CA L2 2 N
""")
    structure = screen._structure(raw)
    assert (("author_A", "17J", "CA"), ("author_B", "2", "N")) in structure.links
    assert screen.measure(raw) == {
        "steric": 0, "tight": 0, "polar": 0, "carbon": 0, "eligible_atoms": 4, "eligible_chains": 2,
    }


def test_missing_author_chain_does_not_invent_an_interchain_contact():
    raw = _cif([
        _atom("author_A", 1, "CA", "C", 0, label="L1"),
        _atom("?", 1, "N", "N", 1, label="L1"),
    ])
    structure = screen._structure(raw)
    assert {atom.chain for atom in structure.atoms} == {"author_A"}
    with pytest.raises(screen.InputError, match="pdbcheck_no_eligible_contacts"):
        screen.measure(raw)


def test_ambiguous_author_residue_collision_is_untested():
    raw = _cif([
        _atom("author_A", 1, "CA", "C", 0, label="L1"),
        _atom("author_A", 1, "N", "N", 1, label="L2"),
        _atom("author_B", 1, "CA", "C", 2, label="L3"),
    ])
    with pytest.raises(screen.InputError, match="pdbcheck_unsupported_model"):
        screen.measure(raw)


@pytest.mark.parametrize(("rows", "blocker"), [
    ([_atom("A", 1, "CA", "C", 0), _atom("A", 2, "O", "O", 1)], "pdbcheck_no_eligible_contacts"),
    ([_atom("A", 1, "CA", "C", 0), _atom("B", 1, "P", "P", 1)], "pdbcheck_unsupported_model"),
    ([_atom("?", 1, "CA", "C", 0, label="A"), _atom("A", 2, "N", "N", 1, label="B")], "pdbcheck_unsupported_model"),
    ([_atom("A", 1, "CA", "C", 0), _atom("B", 1, "CA", "C", 1, model=2)], "pdbcheck_unsupported_model"),
    ([_atom("A", 1, "CA", "C", 0), _atom("B", 1, "CA", "C", "nan")], "pdbcheck_structure_invalid"),
])
def test_unavailable_measurements_do_not_produce_vacuous_zero(rows, blocker):
    with pytest.raises(screen.InputError, match=blocker):
        screen.measure(_cif(rows))


def test_bounded_native_pair_materialization(monkeypatch):
    raw = _cif([_atom("A", 1, "CA", "C", 0), _atom("B", 1, "CA", "C", 1)])
    monkeypatch.setattr(screen, "MAX_LOCAL_PAIRS", 0)
    with pytest.raises(screen.InputError, match="pdbcheck_pair_limit"):
        screen.measure(raw)


def test_exact_candidate_scope_reports_source_digest_and_partial_run(tmp_path):
    samples = tmp_path / "inference_samples"
    samples.mkdir()
    raw = _cif([_atom("A", 1, "CA", "C", 0), _atom("B", 1, "CA", "C", 1)])
    (samples / "binder_0_generated.cif").write_bytes(raw)
    (samples / "binder_1_generated.cif").write_bytes(_cif([_atom("A", 1, "CA", "C", 0)]))
    report = screen.screen_run(tmp_path)
    assert (report["status"], report["attempted"], report["reported"], report["complete"]) == ("partial", 2, 1, 1)
    measured, missing = report["samples"]
    assert measured["candidate_id"] == "binder_0" and measured["steric"] == 1
    assert measured["input_sha256"] == hashlib.sha256(raw).hexdigest()
    assert missing["candidate_id"] == "binder_1" and missing["blocker"] == "pdbcheck_no_eligible_contacts"
    single = screen.screen_run(tmp_path, candidate="binder_0")
    assert single["scope"] == "candidate" and single["status"] == "reported" and single["samples"] == [measured]


def test_ambiguous_exact_selection_retains_a_specific_top_level_blocker(tmp_path):
    samples = tmp_path / "inference_samples"
    nested = samples / "other"
    nested.mkdir(parents=True)
    raw = _cif([_atom("A", 1, "CA", "C", 0), _atom("B", 1, "CA", "C", 1)])
    for directory in (samples, nested):
        (directory / "binder_0_generated.cif").write_bytes(raw)
    result = screen.screen_run(tmp_path, candidate="binder_0")
    assert result["blocker"] == "pdbcheck_candidate_ambiguous"
    assert result["scope"] == "candidate" and result["attempted"] == 0 and result["samples"] == []


def test_only_exact_path_key_and_inventory_id_can_select_a_repeated_name(tmp_path):
    from rfproteina.disease import molprobity_inputs, screen_panel

    samples = tmp_path / "inference_samples"
    nested = samples / "child" / "inference_samples"
    nested.mkdir(parents=True)
    for index, folder in enumerate((samples, nested)):
        raw = _cif([_atom("A", 1, "CA", "C", 0), _atom("B", 1, "CA", "C", index + 1)])
        (folder / "binder_0_generated.cif").write_bytes(raw)
    candidates = screen_panel.candidates_for(tmp_path)
    parent = next(c for c in candidates if c.example_id == "binder_0")
    child = next(c for c in candidates if c.key != parent.key)
    resolve = molprobity_inputs.resolve_inputs
    assert resolve(tmp_path, "binder_0")[0][0].blocker == "molprobity_candidate_ambiguous"
    assert resolve(tmp_path, "binder_0", candidate_key=child.key) == ([], "molprobity_candidate_not_found")
    assert resolve(tmp_path, None, candidate_key=parent.key) == ([], "molprobity_candidate_not_found")
    for c in candidates:
        rows, reason = resolve(tmp_path, c.example_id, candidate_key=c.key)
        assert not reason and len(rows) == 1 and not rows[0].blocker
        assert rows[0].path == c.structure.files[0]
    (samples / "binder_0_generated.cif").unlink()
    assert resolve(tmp_path, "binder_0", candidate_key=parent.key) == ([], "molprobity_candidate_not_found")


@pytest.mark.parametrize("scope", ["candidate", "run"])
@pytest.mark.parametrize("nested", [None, [{"candidate_id": "one", "status": "reported", "steric": 0}]])
def test_handoff_uses_only_validated_contact_fields(scope, nested):
    from rfproteina.disease.handoff_evidence import _structure_observations

    sample = {
        "candidate_id": "one", "status": "reported", "input_sha256": "a" * 64,
        "steric": 1, "tight": 0, "polar": 0, "carbon": 0, "eligible_atoms": 4, "eligible_chains": 2,
        "samples": nested,
    }
    report = {
        "method": screen.METHOD, "model_scope": screen.MODEL_SCOPE, "provider": screen.PROVIDER,
        "scope": scope, "attempted": 1, "reported": 1, "complete": 1, "status": "reported", "samples": [sample],
    }
    observations = _structure_observations("pdbcheck", "screen.json", report, {"one"}, locator="/test")
    observation, = [row for row in observations if row.example == "one"]
    assert observation.context["pdbcheck_measurement"] is True
    assert observation.context["input_sha256"] == "a" * 64
    current = observation.record["samples"][0] if scope == "candidate" else observation.record
    assert "samples" not in current and current["steric"] == 1
    invalid = _structure_observations("pdbcheck", "screen.json", {**report, "complete": 0}, {"one"}, locator="/test")
    assert len(invalid) == 1 and not invalid[0].example and invalid[0].record["status"] == "untested"


def test_native_measurement_contract_rejects_impossible_counts():
    valid = {"steric": 0, "tight": 0, "polar": 0, "carbon": 0, "eligible_atoms": 4, "eligible_chains": 2}
    assert screen.validate_measurement(valid) == valid
    assert screen.validate_measurement({**valid, "steric": 5}) == {}
    assert screen.validate_measurement({**valid, "tight": False}) == {}
    assert screen.validate_measurement({**valid, "eligible_chains": 1}) == {}
