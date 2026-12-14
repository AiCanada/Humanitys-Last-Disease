"""Offline recorded-evidence tests using synthetic page rows and opaque identity tokens."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import (
    chembl_panel,
    combinations,
    mcp_api,
    screen_decisions,
    screen_inventory,
    screen_panel,
    screen_selection,
)

METHOD = "chembl_panel"
TOKEN = "private-fixture-token"
CUT = combinations.panel_cut("bsep")


@pytest.fixture
def run(tmp_path, monkeypatch):
    def identity(text):
        return hashlib.sha256(text.encode()).hexdigest() if text else None

    monkeypatch.setattr(chembl_panel, "_identity", identity)
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\nsample\t{TOKEN}\n")
    return tmp_path


def _activity(index=1, nm=CUT, **changes):
    return {
        "activity_id": index, "molecule_chembl_id": "CHEMBL70001", "canonical_smiles": TOKEN,
        "target_chembl_id": "CHEMBL6020", "target_organism": "Homo sapiens", "target_tax_id": "9606",
        "document_chembl_id": "CHEMBL70002", "assay_chembl_id": "CHEMBL70003",
        "assay_variant_mutation": None, "assay_variant_accession": None, "standard_type": "IC50",
        "standard_relation": "=", "standard_units": "nM", "standard_value": str(nm),
        "standard_upper_value": None, "standard_flag": 1, "potential_duplicate": 0,
        "data_validity_comment": None, **changes,
    }


def _page(directory, *activities, **meta):
    page = {
        "page_meta": {"limit": 1000, "total_count": len(activities), "offset": 0,
                      "next": None, "previous": None, **meta},
        "activities": activities,
    }
    (directory / "chembl_activities.json").write_text(json.dumps(page))


def _choice(directory, example="sample"):
    choice, = screen_selection.plan(directory, "ligand", example=example, available={METHOD: True})
    assert choice.method.operation == "recorded_evidence"
    return choice


def _no_binary(report, example="sample"):
    rows = screen_decisions.evaluate(METHOD, report, example=example)
    assert all(r["decision"] == "undecided" and r["basis"] == "none" for r in rows)


def _check_manual(directory, example="sample"):
    assert not _choice(directory, example).recommended
    evidence = screen_inventory.Evidence(directory, example, kind="ligand")
    report = evidence.coverage(screen_inventory.BY_KEY[METHOD], include_values=True)
    _no_binary(report, example)


@pytest.mark.parametrize(("nm", "expected"), [(CUT, "fail"), (CUT + 1, "pass")])
def test_named_exact_record_survives_picker_cli_and_redaction(run, nm, expected):
    _page(run, _activity(nm=nm))
    assert _choice(run).recommended
    candidate, = screen_panel.candidates_for(run)
    result, = screen_panel.run(run, candidate.key, "explicit", [METHOD])
    report = result["measurement"]
    assert result["status"] == report["status"] == "recorded"
    observation, = report["observations"]
    assert observation["candidate_id"] == "sample" and observation["value"] == nm and observation["unit"] == "nM"
    rows = result["candidate_decisions"]
    decision, = rows
    assert decision["candidate_id"] == "sample" and decision["basis"] == "program"
    assert decision["decision"] == expected
    assert screen_decisions.replay(METHOD, report, rows, example="sample") == rows
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "sample",
        "recorded_evidence": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    for view in (public, public["record"]):
        assert screen_decisions.recorded(view) == {METHOD: rows}
    for item in (result, public):
        assert TOKEN not in json.dumps(item) and "canonical_smiles" not in json.dumps(item)
    changed = deepcopy(report)
    changed["observations"][0]["value"] = nm + 5
    _no_binary(changed)
    assert not screen_decisions.replay(METHOD, changed, rows)


def test_assays_retain_separate_groups_and_conflicting_decisions(run):
    from rfproteina.disease.generation_screen_results import _token

    _page(run, _activity(), _activity(2, CUT + 1, assay_chembl_id="CHEMBL70004"))
    assert _choice(run).recommended
    candidate, = screen_panel.candidates_for(run)
    result, = screen_panel.run(run, candidate.key, "explicit", [METHOD])
    rows = result["candidate_decisions"]
    assert len(rows) == len({r["endpoint"] for r in rows}) == 2
    assert all(_token(r["endpoint"]) == r["endpoint"] for r in rows)
    assert {(r["basis"], r["decision"]) for r in rows} == {("program", "pass"), ("program", "fail")}
    assert not screen_decisions.replay(METHOD, result["measurement"], rows[:1], example="sample")
    altered = deepcopy(result["measurement"])
    altered["observations"][1]["molecule_chembl_id"] = "CHEMBL9876"
    altered["review_sha256"] = chembl_panel._digest(altered)
    _no_binary(altered)


@pytest.mark.parametrize("slot", ["prepared_measurements", "structure_measurements", "recorded_evidence"])
def test_public_views_drop_unrecognized_chembl_payloads(run, slot):
    _page(run, _activity())
    report = chembl_panel.review(run, "sample")
    rows = screen_decisions.evaluate(METHOD, report, example="sample")
    report["observations"][0]["canonical_smiles"] = TOKEN
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "sample",
        slot: {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    assert TOKEN not in json.dumps(public) and "canonical_smiles" not in json.dumps(public)
    for view in (public, public["record"]):
        assert not screen_decisions.recorded(view)


@pytest.mark.parametrize("field", ["assay_variant_accession", "assay_variant_mutation", "standard_upper_value"])
def test_absent_variant_or_range_metadata_cannot_decide(run, field):
    activity = _activity()
    del activity[field]
    _page(run, activity)
    _check_manual(run)
    _page(run, {**activity, field: False})
    _check_manual(run)


@pytest.mark.parametrize("changes", [
    {"standard_units": "uM"}, {"standard_relation": ">"}, {"standard_upper_value": "20000"},
    {"standard_value": "NaN"}, {"standard_flag": 0}, {"potential_duplicate": 1},
    {"data_validity_comment": "Potential transcription error"}, {"assay_variant_mutation": "variant"},
    {"target_tax_id": "0"}, {"canonical_smiles": "other-token"}, {"activity_id": True}, {"activity_id": 0},
    {"assay_chembl_id": "invalid"}, {"document_chembl_id": None}, {"molecule_chembl_id": "invalid"},
])
def test_rows_without_an_attributed_exact_reading_do_not_decide(run, changes):
    _page(run, _activity(**changes))
    _check_manual(run)


@pytest.mark.parametrize("meta", [{"total_count": 2}, {"offset": 1}, {"next": "another-page"}])
def test_incomplete_or_paginated_results_do_not_decide(run, meta):
    _page(run, _activity(), **meta)
    _check_manual(run)


def test_duplicate_activity_id_cannot_count_as_a_second_measurement(run):
    _page(run, _activity(), _activity(assay_chembl_id="CHEMBL70004"))
    _check_manual(run)


def test_bound_without_a_graph_is_counted_but_never_attributed(run):
    missing = _activity(2, CUT + 1, molecule_chembl_id="CHEMBL70004", canonical_smiles=None)
    _page(run, _activity(), {**missing, "standard_relation": ">"})
    assert _choice(run).recommended
    report = chembl_panel.review(run, "sample")
    assert report["unassigned_bounds"] == 1 and report["bounded_excluded"] == 0
    assert report["observations"][0]["readings"] == [{"activity_id": 1, "value_nm": CUT, "flags": []}]
    _page(run, _activity(), missing)
    _check_manual(run)


def test_public_views_drop_decision_if_nomination_is_masked(run):
    name = "A" * 10
    (run / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\n{name}\t{TOKEN}\n")
    _page(run, _activity())
    report = chembl_panel.review(run, name)
    rows = screen_decisions.evaluate(METHOD, report, example=name)
    assert rows[0]["decision"] == "fail"
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": name,
        "recorded_evidence": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    assert name not in json.dumps(public)
    for view in (public, public["record"]):
        assert METHOD not in view["method_selection"].get("candidate_decisions", {})
        assert not screen_decisions.recorded(view)
    candidate, = screen_panel.candidates_for(run)
    result, = screen_panel.run(run, candidate.key, "explicit", [METHOD])
    assert not result.get("candidate_decisions") and name not in json.dumps(result)


def test_invalid_candidate_name_does_not_license_a_review(run):
    (run / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\nbad id\t{TOKEN}\n")
    _page(run, _activity())
    _check_manual(run, "bad id")


def test_generic_attachments_are_descriptive_and_cannot_mix_with_a_native_page(run):
    observation = {"candidate_id": "sample", "endpoint": "bsep IC50", "unit": "nM", "value": CUT + 1}
    (run / screen_inventory.ATTACHMENT).write_text(json.dumps({METHOD: [observation]}))
    candidate, = screen_panel.candidates_for(run)
    legacy, = screen_panel.run(run, candidate.key, "explicit", [METHOD])
    assert legacy["status"] == "recorded"
    assert legacy["measurement"]["observations"][0]["value"] == CUT + 1
    _no_binary(legacy["measurement"])
    _page(run, _activity())
    _check_manual(run)
