"""Native geometry goal reporting, independent of the primary screening verdict."""

import json
from copy import deepcopy

import jsonschema
import pytest

from rfproteina.disease import mcp_api, screen_decisions, screen_panel, screen_selection
from rfproteina.disease import molprobity_geometry as mp
from tests.helpers.disease import load_mcp_server

METHOD = mp.METHOD_ID


def _metric(n, favored, outliers):
    return {"status": "reported", "evaluated": n, "favored": favored, "outliers": outliers,
            "allowed": n - favored - outliers, "outlier_percent": 100 * outliers / n}


def _receipt(candidate=None):
    metrics = {
        "ramachandran": _metric(500, 490, 1),
        "rotamers": _metric(1000, 980, 3),
        "clashscore": {"status": "reported", "atoms": 2000, "serious_clashes": 0, "clashes_per_1000_atoms": 0.0},
    }
    return {"method": mp.METHOD, "model_scope": mp.MODEL_SCOPE, "provider": mp.PROVIDER.copy(),
            "scope": "candidate" if candidate else "run", "status": "reported",
            "attempted": 1, "reported": 1, "complete": 1, "samples": [
                {"candidate_id": candidate or "first", "status": "reported", "input_sha256": "d" * 64, "metrics": metrics}
            ]}


def _states(report):
    return {r["endpoint"]: r["decision"] for r in screen_decisions.evaluate(METHOD, report)}


def test_cctbx_strict_goals_and_separate_denominators():
    report = _receipt()
    assert _states(report) == {
        "ramachandran_favored": "fail", "ramachandran_outliers": "fail",
        "rotamers_favored": "fail", "rotamers_outliers": "fail", "clashscore": "undecided",
    }
    metrics = report["samples"][0]["metrics"]
    metrics["ramachandran"] = _metric(501, 491, 1)
    metrics["rotamers"] = _metric(1001, 981, 3)
    assert _states(report) == {
        "ramachandran_favored": "pass", "ramachandran_outliers": "pass",
        "rotamers_favored": "pass", "rotamers_outliers": "pass", "clashscore": "undecided",
    }
    metrics["ramachandran"] = _metric(80, 75, 0)
    metrics["rotamers"] = _metric(110, 109, 1)
    assert _states(report) == {
        "ramachandran_favored": "fail", "ramachandran_outliers": "pass",
        "rotamers_favored": "pass", "rotamers_outliers": "fail", "clashscore": "undecided",
    }


@pytest.mark.parametrize("damage", [
    {"provider": {**mp.PROVIDER, "cctbx_base": "legacy"}}, {"provider": None}, {"scope": "candidate"},
    {"model_scope": "chain"}, {"method": METHOD}, {"complete": False}, {"attempted": True}, {"reported": 2},
    {"candidate_id": "other"}, {"example_id": "other"},
    {"status": "partial"}, {"blocker": "no_measurements"}, {"candidate_scope_unverified": True},
])
def test_bad_envelope_cannot_acquire_geometry_goals(damage):
    assert not screen_decisions.evaluate(METHOD, {**_receipt(), **damage})


@pytest.mark.parametrize("damage", [
    {"evaluated": 0}, {"outliers": True}, {"favored": -1}, {"allowed": 2}, {"outlier_percent": 0},
    {"blocker": "molprobity_structure_invalid"}, {"status": "unknown"},
])
def test_contradictory_or_empty_torsion_data_never_pass(damage):
    report = _receipt()
    report["samples"][0]["metrics"]["ramachandran"].update(damage)
    assert not screen_decisions.evaluate(METHOD, report)


def test_missing_component_and_unreadable_model_stay_separate():
    report = _receipt()
    report.update(status="partial", attempted=2, complete=0)
    sample, = report["samples"]
    sample["status"] = "partial"
    sample["metrics"]["rotamers"] = {"status": "untested", "blocker": "molprobity_no_eligible_residues"}
    report["samples"].append({"candidate_id": "second", "status": "untested", "blocker": "molprobity_structure_invalid"})
    rows = screen_decisions.evaluate(METHOD, report)
    assert [(r["candidate_id"], r.get("endpoint"), r["decision"]) for r in rows] == [
        ("first", "ramachandran_favored", "fail"), ("first", "ramachandran_outliers", "fail"),
        ("first", "rotamers", "undecided"), ("first", "clashscore", "undecided"), ("second", None, "undecided"),
    ]
    report["samples"][1]["candidate_id"] = "first"
    assert not screen_decisions.evaluate(METHOD, report)


def test_scope_and_missing_digest_rejected():
    report = _receipt("first")
    assert screen_decisions.evaluate(METHOD, report, example="first")
    assert not screen_decisions.evaluate(METHOD, report, example="second")
    assert not screen_decisions.evaluate(METHOD, report)
    report["samples"][0]["input_sha256"] = "missing"
    assert not screen_decisions.evaluate(METHOD, report, example="first")


@pytest.mark.parametrize("damage", ["digest", "reported", "name", "boolean_rate", "early_blocker", "missing_metrics"])
def test_partial_run_does_not_hide_inconsistent_measurements(damage):
    report = _receipt()
    report.update(status="partial", attempted=2)
    first, = report["samples"]
    other = {"candidate_id": "second", "status": "untested", "blocker": "molprobity_no_measurements",
             "input_sha256": "a" * 64, "metrics": {
                 key: {"status": "untested", "blocker": "molprobity_metric_failed"} for key in mp.METRICS
             }}
    report["samples"].append(other)
    assert len(screen_decisions.evaluate(METHOD, report)) == 6
    if damage == "digest":
        other["input_sha256"] = "invalid"
    elif damage == "reported":
        other["metrics"]["ramachandran"] = _metric(10, 10, 0)
    elif damage == "name":
        first["example_id"] = "another"
    elif damage == "boolean_rate":
        first["metrics"]["clashscore"]["clashes_per_1000_atoms"] = False
    elif damage == "missing_metrics":
        del other["metrics"], other["input_sha256"]
        assert len(screen_decisions.evaluate(METHOD, {
            **report, "samples": [first, {**other, "blocker": "molprobity_candidate_not_found"}],
        })) == 6
    else:
        other["blocker"] = "molprobity_candidate_not_found"
    assert not screen_decisions.evaluate(METHOD, report)


def test_decisions_cannot_survive_removal_of_candidate_identity_by_projection():
    raw = _receipt()
    raw["samples"][0]["candidate_id"] = "ACDEFGHIKLMNPQRSTVWYACDEFGHI"
    selection = {"selected": [METHOD], "attempted": [METHOD], "skipped": {}}
    screen = {METHOD: raw, "method_selection": selection}
    selection["candidate_decisions"] = screen_decisions.from_screen(screen)
    assert selection["candidate_decisions"][METHOD]
    view = mcp_api._verdict(screen, include_record=True)
    for item in (view, view["record"]):
        assert "candidate_decisions" not in item["method_selection"]
        assert item[METHOD]["status"] == "untested"


def test_saved_cli_and_mcp_only_show_current_verified_goals():
    raw = _receipt()
    original = deepcopy(raw)
    selection = {"selected": [METHOD], "attempted": [METHOD], "skipped": {}}
    screen = {METHOD: raw, "method_selection": selection}
    assert not screen_decisions.recorded(screen)
    decisions = screen_decisions.from_screen(screen)
    assert len(decisions[METHOD]) == 5
    selection["candidate_decisions"] = decisions
    saved = json.loads(json.dumps(screen))
    assert screen_decisions.recorded(saved) == decisions
    assert len(screen_decisions.format_lines(saved)) == 5
    view = mcp_api._verdict(saved, include_record=True)
    assert view["method_selection"]["candidate_decisions"] == decisions
    assert view["record"]["method_selection"]["candidate_decisions"] == decisions
    assert raw == original
    saved["method_selection"]["candidate_decisions"][METHOD][0]["decision"] = "pass"
    assert not screen_decisions.recorded(saved)
    assert "candidate_decisions" not in mcp_api._verdict(saved, include_record=False)["method_selection"]


def test_picker_cannot_normalize_bad_native_counts_into_a_pass(tmp_path, monkeypatch):
    (tmp_path / "generation.json").write_text('{"binder_kind":"protein"}')
    samples = tmp_path / "inference_samples"
    samples.mkdir()
    (samples / "first_generated.cif").write_text("data_example\n")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    monkeypatch.setattr(screen_selection, "installations", lambda keys: dict.fromkeys(keys, True))
    candidate, = screen_panel.candidates_for(tmp_path)
    report = _receipt(candidate.example_id)
    monkeypatch.setattr(mp, "screen_run", lambda *_args, **_kwargs: report)
    args = {"directory": str(tmp_path), "candidate_id": candidate.key, "methods": [METHOD]}
    live = mcp_api.call_tool("run_selected_screens", args)
    schema, = (s["outputSchema"] for s in load_mcp_server()._TOOLS if s["name"] == "run_selected_screens")
    jsonschema.validate(live, schema)
    assert live["results"][0]["candidate_decisions"] == screen_decisions.evaluate(
        METHOD, report, example=candidate.example_id
    )
    report["complete"] = 0
    assert "candidate_decisions" not in mcp_api.call_tool("run_selected_screens", args)["results"][0]
