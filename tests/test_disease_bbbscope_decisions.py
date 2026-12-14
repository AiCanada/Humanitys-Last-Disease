"""Prediction availability from synthetic BBBScope receipts. No worker or input files are needed."""

from copy import deepcopy

import pytest

from rfproteina.disease import (
    catalogue_history,
    corpus_provenance,
    local_screens,
    mcp_api,
    screen_board,
    screen_decisions,
)

METHOD = "bbbscope"
PROVIDER = local_screens.BY_KEY[METHOD]
NEGATIVE = "BBB\u2212"
NO_ANSWER = "The native tool could not evaluate this input."


def _prediction(name="first", *, label="BBB+", probability=0.8, scope="In scope", similarity=0.625):
    return {
        "method": METHOD, "candidate_id": name, "status": "reported",
        "values": {
            "classification": label, "probability": probability, "scope": scope, "similarity": similarity,
            "nearest_label": NEGATIVE if label == "BBB+" else "BBB+",
        },
    }


def _blocked(name, reason):
    return {"method": METHOD, "candidate_id": name, "status": "untested", "blocker": reason}


def _report(*samples):
    attempted = len(samples)
    reported = sum(row["status"] == "reported" for row in samples)
    report = {
        "method": METHOD, "model": PROVIDER.model, "operation": PROVIDER.operation, "revision": PROVIDER.revision,
        "assets_sha256": "1" * 64, "manifest_sha256": "2" * 64,
        "limitation": PROVIDER.limitation, "corpus_provenance": corpus_provenance.declare(METHOD),
        "attempted": attempted, "reported": reported, "samples": list(samples),
        "status": "reported" if reported == attempted else "partial" if reported else "untested",
    }
    if reported < attempted:
        report["blocker"] = f"{attempted - reported} of {attempted} candidates could not be evaluated."
    return report


def _no_binary(report):
    rows = screen_decisions.evaluate(METHOD, report)
    assert all(r["decision"] == "undecided" and r["basis"] == "none" for r in rows)


@pytest.mark.parametrize(("label", "probability"), [("BBB+", 0.8), (NEGATIVE, 0.2)])
@pytest.mark.parametrize(("scope", "similarity"), [("Out of scope", 0.1), ("Edge of scope", 0.4), ("In scope", 0.7)])
def test_a_returned_class_passes_regardless_of_label_or_scope(label, probability, scope, similarity):
    sample = _prediction(label=label, probability=probability, scope=scope, similarity=similarity)
    report = {**_report(sample), "candidate_id": "first"}
    original = deepcopy(report)
    rows = screen_decisions.evaluate(METHOD, report, example="first")
    row, = rows
    assert report == original
    assert (row["candidate_id"], row["endpoint"], row["decision"], row["basis"]) == (
        "first", "bbb_prediction", "pass", "approved",
    )
    reason = row["reason"]
    assert label in reason.replace("P(BBB+)", "") and scope in reason
    assert "P(BBB+)" in reason and f"{probability:.3f}" in reason and f"{similarity:.3f}" in reason
    assert screen_decisions.replay(METHOD, report, rows, example="first") == rows
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    assert not screen_decisions.evaluate(METHOD, report, example="other")
    sample["values"]["probability"] = 0.9 if label == "BBB+" else 0.1
    assert not screen_decisions.replay(METHOD, report, rows, example="first")


@pytest.mark.parametrize("label", ["BBB+", NEGATIVE])
@pytest.mark.parametrize(("scope", "similarity"), [
    ("Out of scope", 0.3), ("Edge of scope", 0.3), ("Edge of scope", 0.5), ("In scope", 0.5),
])
def test_display_rounding_preserves_the_pre_rounding_label_and_scope(label, scope, similarity):
    sample = _prediction(label=label, probability=0.5, scope=scope, similarity=similarity)
    row, = screen_decisions.evaluate(METHOD, _report(sample))
    assert row["decision"] == "pass" and label in row["reason"].replace("P(BBB+)", "")
    assert scope in row["reason"] and "0.500" in row["reason"] and f"{similarity:.3f}" in row["reason"]


def test_partial_worker_nonanswer_fails_and_survives_saved_replay(tmp_path):
    report = _report(_prediction(), _blocked("second", NO_ANSWER), _blocked("third", "invalid_nominated_smiles"))
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 3
    outcomes = {row["candidate_id"]: row for row in rows}
    assert {name: (row["decision"], row["basis"]) for name, row in outcomes.items()} == {
        "first": ("pass", "approved"), "second": ("fail", "approved"), "third": ("undecided", "none"),
    }
    assert outcomes["first"]["endpoint"] == outcomes["second"]["endpoint"] == "bbb_prediction"
    assert screen_decisions.replay(METHOD, report, rows) == rows
    assert not screen_decisions.replay(METHOD, report, rows[:2])
    outcome = {"id": METHOD, "status": "partial", "measurement": report, "candidate_decisions": rows}
    catalogue_history.save(tmp_path, None, [outcome])
    saved, = catalogue_history.latest(tmp_path, None)
    assert saved["candidate_decisions"] == rows
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    for view in (public, public["record"]):
        assert screen_decisions.recorded(view) == {METHOD: rows}
        line, = screen_decisions.format_lines(view)
        assert "1 pass, 1 fail, 1 undecided" in line and "prediction coverage 1/3, 33.3%" in line
    html = screen_board.candidate_decisions_html(METHOD, rows)
    assert "BBBScope prediction coverage · 1/3, 33.3%" in html
    assert "P(BBB+)" in html and "In scope" in html
    assert "prediction coverage" not in screen_board.candidate_decisions_html(METHOD, rows, "first")
    report["samples"][1]["blocker"] = "invalid_nominated_smiles"
    assert not screen_decisions.replay(METHOD, report, rows)
    assert not screen_decisions.recorded({"method_selection": selection})


@pytest.mark.parametrize("reason", [
    "invalid_candidate_id", "duplicate_candidate_nomination", "invalid_nominated_smiles",
    "The provider returned invalid measurement fields.", NO_ANSWER.rstrip("."),
    PROVIDER.requirement, "BBBScope could not process this selection.",
])
def test_input_and_execution_problems_never_count_as_native_failures(reason):
    report = _report(_prediction(), _blocked("other", reason))
    rows = screen_decisions.evaluate(METHOD, report)
    assert not any(row["decision"] == "fail" for row in rows)
    _no_binary({"method": METHOD, "status": "untested", "blocker": reason})


def test_unsupported_drawing_fails_availability_only_in_an_attributable_completed_batch():
    blocked = _blocked("second", "unsupported_ligand")
    single = _report(blocked)
    _no_binary(single)
    _no_binary({"method": METHOD, "status": "untested", "blocker": "unsupported_ligand"})
    report = _report(_prediction(), blocked)
    original = deepcopy(report)
    passed, failed = screen_decisions.evaluate(METHOD, report)
    assert report == original and blocked["status"] == "untested" and "values" not in blocked
    assert passed["decision"] == "pass" and failed["decision"] == "fail"
    assert failed["basis"] == "approved" and failed["endpoint"] == "bbb_prediction"
    assert "unsupported_ligand" in failed["reason"] and "before BBBScope ran" in failed["reason"]
    assert screen_decisions.replay(METHOD, report, [passed, failed]) == [passed, failed]
    assert not screen_decisions.replay(METHOD, report, [passed, failed], example="second")
    blocked["blocker"] = NO_ANSWER
    assert not screen_decisions.replay(METHOD, report, [passed, failed])
    blocked["blocker"] = "invalid_nominated_smiles"
    assert screen_decisions.evaluate(METHOD, report)[1]["decision"] == "undecided"


@pytest.mark.parametrize("damage", [
    {"classification": NEGATIVE, "probability": 0.501}, {"classification": "BBB+", "probability": 0.499},
    {"scope": "Out of scope", "similarity": 0.301}, {"scope": "Edge of scope", "similarity": 0.299},
    {"scope": "Edge of scope", "similarity": 0.501}, {"scope": "In scope", "similarity": 0.499},
    {"classification": "other"}, {"scope": "unknown"}, {"nearest_label": None},
    {"probability": True}, {"similarity": "0.625"}, {"probability": float("nan")},
    {"similarity": float("inf")}, {"probability": 1.001}, {"similarity": -0.01},
])
def test_malformed_predictions_are_neither_answers_nor_worker_nonanswers(damage):
    sample = _prediction()
    report = _report(sample)
    rows = screen_decisions.evaluate(METHOD, report)
    sample["values"].update(damage)
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)


@pytest.mark.parametrize("damage", [
    {"method": "other"}, {"model": "other"}, {"revision": "a" * 40}, {"operation": "recorded_evidence"},
    {"assets_sha256": "bad"}, {"manifest_sha256": "2" * 63}, {"corpus_provenance": {}},
    {"attempted": 1}, {"reported": True}, {"status": "reported"}, {"candidate_id": "other"},
])
def test_inconsistent_receipts_cannot_authorize_a_partial_failure(damage):
    report = _report(_prediction(), _blocked("second", NO_ANSWER))
    _no_binary({**report, **damage})


def test_worker_nonanswer_must_have_no_measurement_and_an_unambiguous_identity():
    report = _report(_prediction(), {**_blocked("second", NO_ANSWER), "values": {}})
    _no_binary(report)
    _no_binary(_report(_prediction(), _blocked("first", NO_ANSWER)))


def test_no_prediction_requires_a_valid_per_candidate_provider_response():
    report = {**_report(_blocked("one", NO_ANSWER)), "candidate_id": "one"}
    row, = screen_decisions.evaluate(METHOD, report, example="one")
    assert row["decision"] == "fail" and row["basis"] == "approved"
    assert "no prediction" in row["reason"]
    assert not screen_decisions.replay(METHOD, report, [row], example="two")
    _no_binary({**report, "blocker": "BBBScope could not process this selection."})
    _no_binary({**report, "candidate_scope_unverified": True})
    _no_binary(_report({**_prediction(), "blocker": NO_ANSWER}))
    _no_binary(_report({**_prediction(), "unsupported": True}))
    _no_binary(_report(_prediction(probability=0.5001)))
    _no_binary(_report(_prediction(similarity=0.6455)))
