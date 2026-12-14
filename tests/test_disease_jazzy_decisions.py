"""Availability and replay of synthetic Jazzy receipts without running a provider."""

from copy import deepcopy

import pytest

from rfproteina.disease import jazzy, mcp_api
from rfproteina.disease import screen_decisions as sd

METHOD = "jazzy"
GEOMETRY = "jazzy_geometry_unavailable"
FIELDS = (
    "hydration_kj_mol", "apolar_kj_mol", "polar_kj_mol", "interaction_kj_mol",
    "ch_donor_strength", "xh_donor_strength", "acceptor_strength",
)


def _prediction(name="first"):
    return {
        "candidate_id": name, "candidate_sha256": "1" * 64, "status": "predicted",
        **dict.fromkeys(FIELDS, 0.0),
    }


def _blocked(name="second", blocker=GEOMETRY, digit="2"):
    row = {"candidate_id": name, "status": "untested", "blocker": blocker}
    if blocker != "jazzy_unsupported_candidate":
        row["candidate_sha256"] = digit * 64
    return row


def _report(*rows):
    report = {**jazzy._base(), "scope": "candidate_table", "candidates": list(rows)}
    returned = sum(row["status"] == "predicted" for row in rows)
    if returned:
        report["status"] = "complete" if returned == len(rows) else "partial"
    else:
        report["blocker"] = "jazzy_no_usable_results"
    return report


def _no_binary(report):
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in sd.evaluate(METHOD, report))


def _check_saved(report, rows, example=None):
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    if example is not None:
        selection["candidate_id"] = example
    saved = {"method_selection": selection}
    original = deepcopy(saved)
    assert sd.replay(METHOD, report, rows, example=example) == rows
    assert sd.recorded(saved) == {METHOD: rows}
    public = mcp_api._verdict(saved, include_record=True)
    for view in (public, public["record"]):
        assert sd.recorded(view) == {METHOD: rows}
        receipt = view["method_selection"]["prepared_measurements"][METHOD]
        for key in ("method", "scope", "status", "candidates"):
            assert receipt[key] == report[key]
        assert receipt.get("blocker") == report.get("blocker")
    assert saved == original


@pytest.mark.parametrize(("sample", "decision"), [(_prediction(), "pass"), (_blocked(), "fail")])
def test_single_named_result_preserves_native_status_and_digest(sample, decision):
    report = _report(sample)
    name = sample["candidate_id"]
    rows = sd.evaluate(METHOD, report, example=name)
    result, = rows
    assert (result["candidate_id"], result["endpoint"], result["decision"], result["basis"]) == (
        name, "jazzy_availability", decision, "approved",
    )
    if decision == "fail":
        assert report["status"] == "untested" and report["blocker"] == "jazzy_no_usable_results"
    _check_saved(report, rows, name)
    assert not sd.evaluate(METHOD, report, example="other")
    assert not sd.replay(METHOD, report, rows, example="other")


def test_partial_report_separates_geometric_nonanswer_from_errors_and_exclusions():
    sample = dict(_prediction(), hydration_kj_mol=-1.25, apolar_kj_mol=0.75, polar_kj_mol=-2.0,
                  xh_donor_strength=1.0, acceptor_strength=2.0)
    report = _report(
        sample, _blocked(), _blocked("third", "jazzy_calculation_failed", "3"),
        _blocked("fourth", "jazzy_unsupported_candidate"),
        _blocked("fifth", "jazzy_worker_unsupported_candidate", "5"),
    )
    assert report["status"] == "partial"
    rows = sd.evaluate(METHOD, report)
    assert len(rows) == 5
    assert {row["candidate_id"]: (row["decision"], row["basis"]) for row in rows} == {
        "first": ("pass", "approved"), "second": ("fail", "approved"),
        "third": ("undecided", "none"), "fourth": ("undecided", "none"), "fifth": ("undecided", "none"),
    }
    _check_saved(report, rows)


@pytest.mark.parametrize("blocker", [
    GEOMETRY, "jazzy_no_usable_results", "jazzy_timeout", "jazzy_runtime_unavailable",
    "jazzy_invalid_report", "jazzy_provider_failure", "jazzy_no_candidates",
])
def test_global_blockers_cannot_establish_a_candidate_failure(blocker):
    _no_binary({**jazzy._base(), "scope": "candidate_table", "blocker": blocker})


@pytest.mark.parametrize("field", FIELDS)
def test_each_native_measurement_is_required(field):
    sample = _prediction()
    del sample[field]
    _no_binary(_report(sample))


@pytest.mark.parametrize(("key", "value"), [
    ("hydration_kj_mol", 1.0), ("apolar_kj_mol", False), ("interaction_kj_mol", float("nan")),
    ("polar_kj_mol", "0"), ("ch_donor_strength", -0.01), ("acceptor_strength", float("inf")),
    ("candidate_id", "bad/name"), ("candidate_sha256", "x" * 64), ("blocker", GEOMETRY),
    ("example_id", "other"), ("candidate_scope_unverified", True),
])
def test_corrupt_or_contradictory_predictions_are_unusable(key, value):
    _no_binary(_report({**_prediction(), key: value}))


@pytest.mark.parametrize(("key", "value"), [
    ("method", METHOD), ("endpoint", "other"), ("runtime_versions", {}), ("release", None),
    ("scope", "run_ligand"), ("scope", None), ("status", "partial"), ("blocker", "jazzy_timeout"),
    ("candidate_scope_unverified", True),
])
def test_invalid_report_cannot_replay_a_saved_result(key, value):
    report = _report(_prediction())
    rows = sd.evaluate(METHOD, report)
    report[key] = value
    _no_binary(report)
    assert not sd.replay(METHOD, report, rows)


def test_untested_geometry_needs_a_digest_and_consistent_status():
    report = _report(_blocked())
    rows = sd.evaluate(METHOD, report)
    for changed in (
        {**report, "blocker": "jazzy_timeout"}, {**report, "status": "complete"},
        _report({**_blocked(), "candidate_sha256": "f" * 63}),
        _report({**_blocked(), "hydration_kj_mol": 0.0}),
        _report(_blocked(blocker="jazzy_calculation_failed")),
        _report(_blocked(blocker="jazzy_worker_unsupported_candidate")),
    ):
        _no_binary(changed)
        assert not sd.replay(METHOD, changed, rows)
    del report["candidates"][0]["candidate_sha256"]
    _no_binary(report)
    assert not sd.replay(METHOD, report, rows)


def test_worker_and_preflight_exclusions_keep_distinct_digest_requirements():
    worker = _blocked(blocker="jazzy_worker_unsupported_candidate")
    preflight = _blocked(blocker="jazzy_unsupported_candidate")
    for excluded in (worker, preflight):
        report = _report(excluded)
        result, = sd.evaluate(METHOD, report)
        assert (result["decision"], result["basis"]) == ("undecided", "none")
        _check_saved(report, [result])
    preflight["candidate_sha256"] = worker.pop("candidate_sha256")
    for invalid in (worker, preflight):
        assert jazzy.report_view(_report(invalid))["blocker"] == "jazzy_invalid_report"


def test_duplicate_ids_and_mismatched_scope_cannot_borrow_a_result():
    _no_binary(_report(_prediction(), _blocked("first")))
    report = {**_report(_prediction("run_ligand")), "scope": "run_ligand"}
    result, = sd.evaluate(METHOD, report)
    assert result["decision"] == "pass" and result["candidate_id"] == "run_ligand"
    assert not sd.evaluate(METHOD, report, example="run_ligand")
    assert not sd.replay(METHOD, report, [result], example="run_ligand")


@pytest.mark.parametrize("outcome", ["unsupported", "error", "geometry"])
def test_worker_distinguishes_rejected_input_and_errors_from_no_geometry(monkeypatch, outcome):
    import sys
    from types import ModuleType

    from rfproteina.disease import jazzy_worker

    exceptions = ModuleType("jazzy.exception")
    exceptions.KallistoError = exceptions.NegativeLonePairsError = ValueError
    monkeypatch.setitem(sys.modules, "jazzy.exception", exceptions)

    def prepare(_):
        if outcome == "unsupported":
            raise jazzy_worker._UnsupportedCandidateError
        if outcome == "error":
            raise RuntimeError
        return None

    monkeypatch.setattr(jazzy_worker, "_geometry", prepare)
    reason = {"unsupported": "jazzy_worker_unsupported_candidate", "error": "jazzy_calculation_failed",
              "geometry": GEOMETRY}[outcome]
    assert jazzy_worker._row("unused") == {"blocker": reason}
    row, = sd.evaluate(METHOD, _report(_blocked(blocker=reason)))
    assert row["decision"] == ("fail" if outcome == "geometry" else "undecided")
