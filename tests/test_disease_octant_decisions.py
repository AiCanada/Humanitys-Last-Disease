"""Octant table and receipt tests with opaque tokens in place of chemical structures."""

import csv
import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import (
    ligand_alerts,
    mcp_api,
    octant,
    screen_assays,
    screen_decisions,
    screen_panel,
    screen_selection,
    tables,
)

METHOD = "octant"
TOKEN = "fixture-only-token"
KEY = "AAAAAAAAAAAAAA-BBBBBBBBBB-C"
OTHER_KEY = "AAAAAAAAAAAAAA-DDDDDDDDDD-C"
AXIS = octant.OCTANT_AXIS


def _entry(value=5.0, **overrides):
    return {
        "inchikey": KEY, "smiles": TOKEN, "panel_axis": AXIS, "accession": octant.OCTANT_ACCESSION,
        "affinity_nanomolar": format(octant.pic50_to_nm(value), ".6g"), "assay": "IC50", "relation": "=", "chains": 1,
        "curation": octant.OCTANT_CURATION, "source": octant._source("fixture", value, "", ""), **overrides,
    }


def _prepare(directory, monkeypatch, *entries, scope="candidate_table", name="sample"):
    # Exercise the real reader and picker while keeping the fixture independent of any molecular identity.
    chem = pytest.importorskip("rdkit.Chem")
    monkeypatch.setattr(ligand_alerts, "parse_molecule", lambda token, *, nominated: token)
    monkeypatch.setattr(chem, "MolToSmiles", lambda token: token)
    monkeypatch.setattr(chem, "GetMolFrags", lambda token: ((0,),))
    monkeypatch.setattr(octant, "_inchikey", {TOKEN: KEY, "different-token": OTHER_KEY}.__getitem__)
    (directory / "generation.json").write_text('{"binder_kind":"ligand"}')
    if scope == "candidate_table":
        (directory / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\n{name}\t{TOKEN}\n")
    else:
        (directory / "ligand_smiles.txt").write_text(f"{TOKEN}\n")
    path = directory / octant.SUBSET_FILE
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=tables.PANEL_SUBSET_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(entries or [_entry()])
    monkeypatch.setattr(octant, "installed_subset", lambda: path)


def _no_binary(report, **kwargs):
    rows = screen_decisions.evaluate(METHOD, report, **kwargs)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize(("scope", "name"), [("candidate_table", "sample"), ("run_ligand", "run_ligand")])
@pytest.mark.parametrize(("value", "expected"), [(5.0, "fail"), (4.0, "pass")])
def test_exact_lookup_replays_only_for_the_selected_scope(tmp_path, monkeypatch, scope, name, value, expected):
    _prepare(tmp_path, monkeypatch, _entry(value), scope=scope)
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert choice.recommended and choice.method.operation == "native_result_reader"
    report = screen_assays.measure(tmp_path, METHOD, None)
    assert report["method"] == METHOD and report["status"] == "reported" and report["scope"] == scope
    assert report["attempted"] == report["measured"] == 1
    sample, = report["samples"]
    assert sample["provider_method"] == octant.OCTANT_METHOD and sample["candidate_id"] == name
    assert sample["inchikey_sha256"] == hashlib.sha256(KEY.encode("ascii")).hexdigest()
    assert report["lookup_sha256"] == screen_assays.lookup_digest(METHOD, scope, [sample])
    assert set(sample["axes"]) == {AXIS}
    reading = sample["axes"][AXIS]
    assert reading["value_nm"] == octant.pic50_to_nm(value) and reading["source"] == octant.OCTANT_CURATION
    if value == 5.0:
        assert reading["value_nm"] == reading["panel_cut_nm"]
    rows = screen_decisions.evaluate(METHOD, report)
    row, = rows
    assert row["candidate_id"] == name and row["endpoint"] == f"{AXIS} IC50 · OpenADMET Octant"
    assert row["decision"] == expected and row["basis"] == "program"
    assert screen_decisions.replay(METHOD, report, rows) == rows
    _no_binary(report, example="other")
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    if scope == "candidate_table":
        candidate, = screen_panel.candidates_for(tmp_path)
        selector = candidate.key
        named = screen_assays.measure(tmp_path, METHOD, name)
        assert screen_decisions.evaluate(METHOD, named, example=name) == rows
    else:
        selector = None
        _no_binary(report, example=name)
        assert screen_assays.measure(tmp_path, METHOD, name)["status"] == "untested"
    result, = screen_panel.run(tmp_path, selector, "explicit", [METHOD])
    assert result["candidate_decisions"] == rows
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    original = deepcopy(selection)
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    assert selection == original
    for view in (public, public["record"]):
        assert screen_decisions.recorded(view) == {METHOD: rows}
        assert view["method_selection"]["prepared_measurements"][METHOD] == result["measurement"]
    for item in (public, result):
        text = json.dumps(item)
        assert TOKEN not in text and KEY not in text


@pytest.mark.parametrize("mismatch", [
    {"inchikey": OTHER_KEY}, {"panel_axis": "other"}, {"accession": "other"},
    {"assay": "other"}, {"relation": ">"}, {"curation": "other"}, {"affinity_nanomolar": "NaN"},
    {"affinity_nanomolar": 0},
])
def test_ineligible_table_row_does_not_recommend_or_decide(tmp_path, monkeypatch, mismatch):
    _prepare(tmp_path, monkeypatch, _entry(**mismatch))
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert not choice.recommended
    _no_binary(screen_assays.measure(tmp_path, METHOD, None))


@pytest.mark.parametrize("conflict", [
    {"source": "foreign"}, {"smiles": "different-token"}, {"affinity_nanomolar": "unreadable"},
    {"source": octant._source("fixture", 4.0, "", "")},
])
@pytest.mark.parametrize("include_valid", [False, True])
def test_invalid_provenance_is_not_rescued_by_a_second_matching_row(tmp_path, monkeypatch, conflict, include_valid):
    entries = [_entry()] if include_valid else []
    entries.append(_entry(**conflict))
    _prepare(tmp_path, monkeypatch, *entries)
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert not choice.recommended
    _no_binary(screen_assays.measure(tmp_path, METHOD, None))


def test_invalid_candidate_id_cannot_select_a_lookup(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, name="bad id")
    for example in (None, "bad id"):
        choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True}, example=example)
        assert not choice.recommended
        _no_binary(screen_assays.measure(tmp_path, METHOD, example), example=example)


def test_public_projection_drops_a_decision_if_the_candidate_is_masked(tmp_path, monkeypatch):
    name = "A" * 10
    _prepare(tmp_path, monkeypatch, name=name)
    report = screen_assays.measure(tmp_path, METHOD, None)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["candidate_id"] == name
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    assert name not in json.dumps(public)
    for view in (public, public["record"]):
        assert METHOD not in view["method_selection"].get("candidate_decisions", {})
        assert not screen_decisions.recorded(view)
    candidate, = screen_panel.candidates_for(tmp_path)
    result, = screen_panel.run(tmp_path, candidate.key, "explicit", [METHOD])
    assert not result.get("candidate_decisions") and name not in json.dumps(result)


@pytest.mark.parametrize(("section", "field", "value"), [
    ("report", "scope", None), ("report", "scope", "run_ligand"), ("report", "lookup_sha256", None),
    ("report", "lookup_sha256", "0" * 64), ("report", "candidate_scope_unverified", True),
    ("report", "attempted", True), ("report", "measured", 0), ("report", "status", "partial"),
    ("sample", "candidate_id", None), ("sample", "candidate_id", "bad/id"),
    ("sample", "inchikey_sha256", None), ("sample", "inchikey_sha256", "invalid"),
    ("sample", "unit", "uM"), ("sample", "provider_method", "other"),
    ("axis", "axis", "other"), ("axis", "unit", "uM"), ("axis", "standard_type", "other"),
    ("axis", "target", "other"), ("axis", "source", "other"), ("axis", "relation", ">"),
    ("axis", "value_nm", True), ("axis", "value_nm", 0), ("axis", "value_nm", "10000"),
    ("axis", "n_values", True), ("axis", "n_values", 0), ("axis", "panel_cut_nm", 1),
    ("axis", "threshold_source", "other"),
])
def test_malformed_or_unattributed_lookup_cannot_replay(tmp_path, monkeypatch, section, field, value):
    _prepare(tmp_path, monkeypatch)
    report = screen_assays.measure(tmp_path, METHOD, None)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "fail"
    sample, = report["samples"]
    target = {"report": report, "sample": sample, "axis": sample["axes"][AXIS]}[section]
    if value is None:
        del target[field]
    else:
        target[field] = value
    if section != "report" or (field == "scope" and value is not None):
        # Malformed fields must fail independently of the receipt integrity check.
        report["lookup_sha256"] = screen_assays.lookup_digest(METHOD, report["scope"], report["samples"])
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)


def test_stale_lookup_digest_cannot_move_a_result_to_another_nomination(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch)
    report = screen_assays.measure(tmp_path, METHOD, None)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "fail"
    for change in ({"candidate_id": "another"}, {"inchikey_sha256": "0" * 64}):
        changed = deepcopy(report)
        changed["samples"][0].update(change)
        _no_binary(changed)
        assert not screen_decisions.replay(METHOD, changed, rows)


def test_old_subset_rounding_cannot_flip_the_program_decision(tmp_path, monkeypatch):
    p = 4.99999999
    rounded = _entry(p)
    assert float(rounded["affinity_nanomolar"]) == octant.panel_cut(AXIS) < octant.pic50_to_nm(p)
    _prepare(tmp_path, monkeypatch, rounded)
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert choice.applicable and not choice.recommended
    measurement = screen_assays.measure(tmp_path, METHOD, None)
    assert measurement["samples"][0]["axes"][AXIS]["value_nm"] == octant.panel_cut(AXIS)
    _no_binary(measurement)
    _prepare(tmp_path, monkeypatch, _entry(p, affinity_nanomolar=repr(octant.pic50_to_nm(p))))
    decision, = screen_decisions.evaluate(METHOD, screen_assays.measure(tmp_path, METHOD, None))
    assert decision["decision"] == "pass"


def test_duplicate_original_columns_are_ambiguous(tmp_path):
    source = tmp_path / "inhibition.tsv"
    source.write_text("ocnt_batch\tstandardized_smiles\tCYP3A4_pIC50\tCYP3A4_pIC50\n")
    result = octant.octant_cyp3a4_subset(source, tmp_path)
    assert result.blocker == "octant_inhibition_duplicate_columns" and result.rows == 0
