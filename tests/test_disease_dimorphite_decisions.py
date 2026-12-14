"""Report-level tests of state enumeration. These fixtures are never counted in screening evidence."""

from copy import deepcopy

import pytest

from rfproteina.disease import dimorphite as dm
from rfproteina.disease import mcp_api, screen_board, screen_panel
from rfproteina.disease import screen_decisions as sd

pytest.importorskip("rdkit")
METHOD = dm.METHOD_ID


def _complete(name="first", parent="CN"):
    return {
        "candidate_id": name, "input_smiles": parent, "status": "complete",
        "states": [{"smiles": parent, "formal_charge": 0}],
    }


def _blocked(name="second", parent="CCC", blocker="no_recognized_sites"):
    return {"candidate_id": name, "input_smiles": parent, "status": "untested", "blocker": blocker, "states": []}


def _report(*rows, scope="candidate_table"):
    return dm._finish(dict(dm._record(), ph_min=6.8, ph_max=7.4, input_scope=scope), list(rows))


def _saved(report, decisions, example=None):
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: decisions},
    }
    if example:
        selection["candidate_id"] = example
    return {"method_selection": selection}


@pytest.mark.parametrize("sample", [_complete(), _blocked()])
def test_individual_observation_is_retained_in_both_saved_views(sample):
    report = _report(sample)
    original = deepcopy(report)
    name = sample["candidate_id"]
    decisions = sd.evaluate(METHOD, report, example=name)
    result, = decisions
    assert result["candidate_id"] == name
    assert (result["endpoint"], result["basis"]) == ("dimorphite_state_availability", "approved")
    assert "pH 6.8 to 7.4" in result["reason"]
    if sample["status"] == "complete":
        assert result["decision"] == "pass" and "Formal charge 0." in result["reason"]
        assert "1 validated state" in result["reason"]
        assert report["status"] == "complete"
    else:
        assert result["decision"] == "fail"
        assert "No recognized" in result["reason"]
        assert report["status"] == "untested" and report["blocker"] == "dimorphite_no_states"
    saved = _saved(report, decisions, name)
    public = mcp_api._verdict(saved, include_record=True)
    for view in (saved, public, public["record"]):
        assert sd.recorded(view) == {METHOD: decisions}
        assert sd.cli_measurement(view, METHOD) == original
    assert report == original
    assert not sd.evaluate(METHOD, report, example="other")
    assert not sd.recorded(_saved(report, decisions, "other"))
    assert not sd.replay(METHOD, dict(report, ph_min=6.7), decisions)
    assert not sd.replay(METHOD, report, [dict(result, reason="Unverified result")])
    assert not sd.recorded(_saved(report, []))


@pytest.mark.parametrize("blocker", [
    "dimorphite_provider_failure", "dimorphite_worker_timeout", "dimorphite_runtime_unavailable",
    "dimorphite_invalid_report", "variant_budget_exceeded", "dimorphite_variant_rejected",
    "dimorphite_no_states", "dimorphite_unsupported_molecule",
])
def test_no_binary_outcome_from_service_input_or_validation_errors(blocker):
    parent = "" if blocker == "dimorphite_unsupported_molecule" else "CCN"
    report = _report(_blocked("case", parent, blocker))
    decision, = sd.evaluate(METHOD, report)
    assert (decision["decision"], decision["basis"]) == ("undecided", "none")
    assert blocker in decision["reason"]
    assert not sd.evaluate(METHOD, dict(dm._record(), blocker=blocker))


@pytest.mark.parametrize("change", [
    {"method": "other"}, {"release": "other"}, {"endpoint": "other"}, {"rules_sha256": "0" * 64},
    {"max_variants": 31}, {"precision": 1}, {"ph_min": True}, {"ph_max": 2}, {"ph_max": float("nan")},
    {"candidate_scope_unverified": True}, {"input_warning": "scope"}, {"input_scope": "run_ligand"},
    {"status": "complete"}, {"blocker": "dimorphite_worker_timeout"}, {"candidate_id": "other"},
])
def test_saved_absence_needs_original_attribution_and_settings(change):
    report = _report(_blocked())
    assert not sd.evaluate(METHOD, {**report, **change})
    assert not sd.recorded(_saved({**report, **change}, sd.evaluate(METHOD, report)))


def test_normalization_cannot_rescue_conflicting_or_incomplete_rows():
    blocked = _blocked()
    complete = _complete()
    for row in (
        dict(blocked, input_smiles=""), dict(blocked, input_smiles="C(C)C"), dict(blocked, states=complete["states"]),
        dict(blocked, structure_fields_withheld=True), dict(complete, states=[]),
        dict(complete, states=[{"smiles": "CN", "formal_charge": False}]),
        dict(complete, states=[{"smiles": "CN", "formal_charge": 1}]),
        dict(complete, states=[{"smiles": "CCN", "formal_charge": 0}]),
    ):
        assert not sd.evaluate(METHOD, _report(row))
    assert not sd.evaluate(METHOD, _report(blocked, blocked))
    assert not sd.evaluate(METHOD, _report(complete, dict(blocked, input_smiles="CN")))
    assert not sd.evaluate(METHOD, _report(complete, blocked), example="first")
    assert len(sd.evaluate(METHOD, _report(complete, _complete("alias")))) == 2
    run = _report(_blocked("run_ligand"), scope="run_ligand")
    assert len(sd.evaluate(METHOD, run)) == 1
    assert not sd.evaluate(METHOD, run, example="run_ligand")


def test_ambiguous_preflight_nominations_cannot_take_a_valid_neighbours_result():
    dupe = _blocked("duplicate", "", "duplicate_candidate_nomination")
    unnamed = _blocked("", "", "invalid_candidate_id")
    report = _report(_complete(), dupe, dupe, unnamed, _blocked())
    rows = sd.evaluate(METHOD, report)
    assert [r["candidate_id"] for r in rows] == ["first", "second"]
    assert sd.recorded(_saved(report, rows)) == {METHOD: rows}
    assert not sd.evaluate(METHOD, _report(dupe, dupe), example="duplicate")


@pytest.mark.parametrize("sample", [_blocked(parent="C" * 40), _complete(parent="C" * 40)])
def test_redacted_structures_do_not_leave_stale_decisions(sample):
    report = _report(sample)
    rows = sd.evaluate(METHOD, report)
    assert rows
    visible = screen_panel._redact_fresh_assay(METHOD, report)
    assert visible["molecules"][0]["structure_fields_withheld"]
    assert not sd.evaluate(METHOD, visible)
    public = mcp_api._verdict(_saved(report, rows), include_record=True)
    for view in (public, public["record"]):
        assert METHOD not in view["method_selection"].get("candidate_decisions", {})
        assert not sd.recorded(view)


def test_observations_are_visible_even_when_all_native_statuses_are_untested():
    report = _report(_blocked(), _blocked("third", "CCN", "dimorphite_invalid_report"))
    rows = sd.evaluate(METHOD, report)
    assert len(rows) == 2
    snapshot = screen_board.catalogue_snapshot_html(_saved(report, rows))
    assert "No recognized ionizable sites" in snapshot
    assert "dimorphite_invalid_report" in snapshot
    assert [r["decision"] for r in rows] == ["fail", "undecided"]
    assert "Dimorphite-DL state availability · 0/2, 0.0%" in snapshot


def test_mixed_batch_keeps_neutral_and_charged_states_and_counts_undecided_once():
    multi = _complete()
    multi["states"].append({"smiles": "C[NH3+]", "formal_charge": 1})
    report = _report(multi, _blocked(), _blocked("third", "CCN", "variant_budget_exceeded"))
    rows = sd.evaluate(METHOD, report)
    assert [row["decision"] for row in rows] == ["pass", "fail", "undecided"]
    assert "2 validated states" in rows[0]["reason"] and "Formal charges 0, 1." in rows[0]["reason"]
    assert sd.prediction_coverage(METHOD, rows) == {"dimorphite_state_availability": "1/3, 33.3%"}
    assert not sd.prediction_coverage(METHOD, rows[:1])
    assert "state availability 1/3, 33.3%" in sd.format_lines(_saved(report, rows))[0]
    assert "Dimorphite-DL state availability · 1/3, 33.3%" in screen_board.catalogue_snapshot_html(_saved(report, rows))
    assert not sd.replay(METHOD, report, [dict(row, decision="pass") for row in rows])
    assert not sd.replay(METHOD, report, [dict(row, basis="none", decision="undecided") for row in rows])
