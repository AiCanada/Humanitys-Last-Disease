"""ESP-Sim decision and redaction contracts using controlled, offline report fixtures."""

from copy import deepcopy

import pytest

from rfproteina.disease import espsim, mcp_api, screen_board, screen_panel, screen_selection
from rfproteina.disease import screen_decisions as sd

METHOD = espsim.METHOD_ID
ENDPOINT = "electrostatic_agreement"
CANDIDATE = "pose_a"
REFERENCE = "pose_ref"
CANDIDATE_HASH = "12" * 32
REFERENCE_HASH = "34" * 32


def _pair():
    return {
        **espsim._base(), "candidate_id": CANDIDATE, "reference_id": REFERENCE,
        "candidate_sha256": CANDIDATE_HASH, "reference_sha256": REFERENCE_HASH,
    }


def _report(carbo=0.25, shape=0.75):
    return {**_pair(), "status": "complete", "shape_tanimoto": shape, "electrostatic_carbo": carbo}


def _saved(report, rows, example=None):
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    if example is not None:
        selection["candidate_id"] = example
    return {"method_selection": selection}


@pytest.mark.parametrize(("carbo", "decision"), [
    (1.0, "pass"), (0.000001, "pass"), (-1.0, "fail"), (-0.000001, "fail"),
    (0.0, "undecided"), (-0.0, "undecided"),
])
@pytest.mark.parametrize("shape", [0.0, 1.0])
def test_only_the_signed_carbo_score_controls_the_single_decision(carbo, decision, shape):
    report = _report(carbo, shape)
    original = deepcopy(report)
    assert espsim.report_view(report) == report
    rows = sd.evaluate(METHOD, report, example=CANDIDATE)
    row, = rows
    assert (row["candidate_id"], row["endpoint"], row["decision"]) == (CANDIDATE, ENDPOINT, decision)
    assert row["basis"] == ("none" if decision == "undecided" else "approved")
    assert not sd.evaluate(METHOD, report, example=REFERENCE)
    saved = _saved(report, rows, CANDIDATE)
    assert decision in sd.format_lines(saved)[0]
    html = screen_board.catalogue_snapshot_html(saved)
    assert "ESP-Sim checks electrostatic agreement" in html
    assert f'data-decision="{decision}"' in html
    public = mcp_api._verdict(saved, include_record=True)
    for view in (saved, public, public["record"]):
        assert sd.recorded(view) == {METHOD: rows}
        assert sd.cli_measurement(view, METHOD) == original
    assert report == original


@pytest.mark.parametrize("shape", [0.0, 1.0])
def test_shape_only_is_partial_with_no_electrostatic_verdict(shape):
    report = {**_pair(), "status": "partial", "shape_tanimoto": shape, "blocker": "espsim_charge_unavailable"}
    assert espsim.report_view(report) == report
    row, = sd.evaluate(METHOD, report)
    assert (row["endpoint"], row["decision"], row["basis"]) == (ENDPOINT, "undecided", "none")
    assert sd.recorded(_saved(report, [row])) == {METHOD: [row]}
    for change in ({"electrostatic_carbo": 0.0}, {"electrostatic_carbo": None},
                   {"blocker": "espsim_timeout"}, {"status": "complete"}, {"status": "untested"}):
        assert not sd.evaluate(METHOD, {**report, **change})


@pytest.mark.parametrize("blocker", [
    "espsim_timeout", "espsim_runtime_unavailable", "espsim_provider_failure", "espsim_invalid_report",
])
def test_attributed_untested_pair_remains_undecided_without_inventing_a_score(blocker):
    report = {**_pair(), "blocker": blocker}
    assert espsim.report_view(report) == report
    row, = sd.evaluate(METHOD, report, example=CANDIDATE)
    assert (row["endpoint"], row["decision"], row["basis"]) == (ENDPOINT, "undecided", "none")
    assert sd.recorded(_saved(report, [row], CANDIDATE)) == {METHOD: [row]}
    assert not sd.evaluate(METHOD, {**espsim._base(), "blocker": blocker})
    assert not sd.evaluate(METHOD, {**report, "shape_tanimoto": 0.0})
    assert not sd.evaluate(METHOD, {**report, "electrostatic_carbo": -1})


@pytest.mark.parametrize(("field", "value"), [
    ("method", "other"), ("endpoint", "other"), ("release", "0.0.0"), ("source_sha256", "0" * 64),
    ("scope", "unverified_frame"), ("charge_model", "other"), ("shape_method", "other"),
    ("electrostatic_method", "other"), ("corpus_provenance", {}), ("status", "partial"),
    ("candidate_id", REFERENCE), ("reference_id", CANDIDATE), ("candidate_id", "../pose"),
    ("reference_id", "unsafe name"), ("candidate_sha256", REFERENCE_HASH), ("reference_sha256", CANDIDATE_HASH),
    ("candidate_sha256", "f" * 63), ("reference_sha256", "F" * 64), ("candidate_scope_unverified", True),
    ("candidate_id_withheld", True), ("reference_id_withheld", True), ("input_warning", "conflict"),
    ("blocker", "espsim_charge_unavailable"), ("shape_tanimoto", True), ("shape_tanimoto", -0.001),
    ("shape_tanimoto", 1.001), ("shape_tanimoto", float("nan")), ("electrostatic_carbo", False),
    ("electrostatic_carbo", "0.5"), ("electrostatic_carbo", float("inf")), ("electrostatic_carbo", -1.001),
    ("electrostatic_carbo", 1.001), ("electrostatic_carbo", float("nan")),
])
def test_inconsistent_pair_or_invalid_scale_cannot_authorize_an_outcome(field, value):
    report = _report()
    rows = sd.evaluate(METHOD, report)
    damaged = {**report, field: value}
    assert not sd.evaluate(METHOD, damaged)
    assert not sd.recorded(_saved(damaged, rows))


@pytest.mark.parametrize("field", [
    "candidate_id", "reference_id", "candidate_sha256", "reference_sha256", "corpus_provenance",
    "shape_tanimoto", "electrostatic_carbo",
])
def test_missing_attribution_or_missing_measurement_invalidates_complete_receipt(field):
    report = _report()
    del report[field]
    assert not sd.evaluate(METHOD, report)


@pytest.mark.parametrize("change", [
    {"electrostatic_carbo": 0.375}, {"electrostatic_carbo": -0.25}, {"shape_tanimoto": 0.625},
    {"reference_id": "different_ref"}, {"candidate_sha256": "56" * 32}, {"reference_sha256": "78" * 32},
    {"candidate_sha256": REFERENCE_HASH, "reference_sha256": CANDIDATE_HASH},
])
def test_replay_binds_both_pose_hashes_and_measurements_even_for_same_sign(change):
    report = _report()
    rows = sd.evaluate(METHOD, report)
    revised = {**report, **change}
    assert sd.evaluate(METHOD, revised)
    assert not sd.replay(METHOD, revised, rows)
    assert not sd.recorded(_saved(revised, rows))
    public = mcp_api._verdict(_saved(revised, rows), include_record=True)
    for view in (public, public["record"]):
        assert METHOD not in view["method_selection"].get("candidate_decisions", {})


def test_recorded_decision_requires_a_single_matching_attempt_and_an_unedited_verdict():
    report = _report()
    rows = sd.evaluate(METHOD, report)
    row, = rows
    assert not sd.recorded(_saved(report, rows, REFERENCE))
    assert not sd.recorded(_saved(report, []))
    for change in ({"reason": "edited"}, {"decision": "fail"}, {"basis": "native"}, {"endpoint": "shape"}):
        assert not sd.recorded(_saved(report, [{**row, **change}]))
    for change in (
        {"selected": []}, {"attempted": [METHOD, METHOD]}, {"skipped": {METHOD: "skipped"}},
        {"recorded_evidence": {METHOD: report}},
    ):
        saved = _saved(report, rows)
        saved["method_selection"].update(change)
        assert not sd.recorded(saved)


@pytest.mark.parametrize("change", [
    {}, {"candidate_id": "ACDEFGHIKLMNPQRST"}, {"reference_id": "ACDEFGHIKLMNPQRST"},
    {"candidate_scope_unverified": True}, {"corpus_provenance": {}},
])
def test_panel_and_mcp_cannot_rescue_a_contradiction_or_withheld_id(tmp_path, monkeypatch, change):
    report = {**_report(), **change}
    original = deepcopy(report)
    method = next(m for m in screen_selection.METHODS if m.key == METHOD)
    choice = screen_selection.Choice(method, True, True, True, "Controlled pose comparison")
    monkeypatch.setattr(screen_selection, "execution_plan", lambda *a, **kw: ((choice,), (METHOD,)))
    monkeypatch.setattr(espsim, "screen_run", lambda *a, **kw: report)
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    panel, = screen_panel.run(tmp_path, None, "recommended")
    # A projected receipt can drop a warning or restore known provenance fields.
    # Try replaying a saved decision from that apparently clean version.
    rows = sd.evaluate(METHOD, espsim.report_view(report))
    assert rows
    expected = [] if change else rows
    assert panel.get("candidate_decisions", []) == expected
    public = mcp_api._verdict(_saved(report, rows), include_record=True)
    for view in (public, public["record"]):
        assert view["method_selection"].get("candidate_decisions", {}).get(METHOD, []) == expected
        for field in ("candidate_id", "reference_id"):
            if field in change:
                visible = sd.cli_measurement(view, METHOD)
                assert field not in visible and visible[f"{field}_withheld"] is True
                assert change[field] not in repr(view)
    assert original == report
