"""Exercise DELPHI receipt parsing, projection and replay without model inputs or inference."""

from __future__ import annotations

import json
import math
from copy import deepcopy

import pytest

from rfproteina.disease import corpus_provenance, delphi_psr, mcp_api, screen_decisions

KEY = delphi_psr.METHOD_ID
SCORE = delphi_psr.VALUE_FIELD


def _receipt(*scores, scope="run"):
    pairs = [
        {"candidate_id": f"row-{i}", "status": "predicted", SCORE: score}
        for i, score in enumerate(scores, 1)
    ]
    return {
        "method": delphi_psr.METHOD, "endpoint": delphi_psr.ENDPOINT, "unit": delphi_psr.UNIT,
        "scope": scope, "status": "predicted", "attempted": len(pairs), "predicted": len(pairs),
        "pairs": pairs, "input_sha256": "12" * 32,
        "provider": {
            "device": "cpu", "release": delphi_psr.RELEASE, "checkpoint_sha256": delphi_psr.CHECKPOINT_SHA256,
            "torch": "2.8.0+cpu", "anarcii": "2.0.3",
        },
        "corpus_provenance": corpus_provenance.declare(delphi_psr.METHOD, against=delphi_psr.ENDPOINT),
    }


def _screen(report, rows=None, *, example=None):
    selection = {"selected": [KEY], "attempted": [KEY]}
    if rows is not None:
        selection["candidate_decisions"] = {KEY: rows}
    if example is not None:
        selection["candidate_id"] = example
    return {"call": "untested", KEY: report, "method_selection": selection}


def _assert_unclassified(report, *, example=None):
    rows = screen_decisions.evaluate(KEY, report, example=example)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize(("score", "expected"), [
    (0.0, "fail"), (math.nextafter(0.5, 0.0), "fail"),
    (0.5, "fail"), (math.nextafter(0.5, 1.0), "fail"), (0.8, "fail"),
    (math.nextafter(0.85, 0.0), "fail"), (0.85, "pass"), (math.nextafter(0.85, 1.0), "pass"), (1.0, "pass"),
])
def test_candidate_class_uses_unrounded_probability_and_preserves_the_run_call(score, expected):
    report = _receipt(score, scope="candidate")
    rows = screen_decisions.evaluate(KEY, report, example="row-1")
    row, = rows
    assert (row["candidate_id"], row["endpoint"], row["decision"], row["basis"]) == (
        "row-1", "psr_filter", expected, "approved",
    )
    assert repr(float(score)) in row["reason"] and "0.85" in row["reason"] and "model" in row["reason"].lower()
    assert "project" in row["reason"].lower()
    saved = _screen(report, rows, example="row-1")
    public = mcp_api._verdict(saved, include_record=True)
    for view in (saved, public, public["record"]):
        assert view["call"] == "untested"
        assert view[KEY]["pairs"][0][SCORE] == score
        assert screen_decisions.recorded(view) == {KEY: rows}
        line, = screen_decisions.format_lines(view)
        assert "psr_filter" in line and expected in line


def test_run_coverage_and_partial_disclosure_preserve_candidate_identity():
    report = _receipt(0.9, 0.1)
    rows = screen_decisions.evaluate(KEY, report)
    assert [(r["candidate_id"], r["decision"]) for r in rows] == [("row-1", "pass"), ("row-2", "fail")]
    assert screen_decisions.from_screen(_screen(report)) == {KEY: rows}
    assert screen_decisions.replay(KEY, report, rows) == rows
    assert not screen_decisions.replay(KEY, report, rows[:1])
    report["pairs"].append({"candidate_id": "row-3", "status": "untested", "blocker": "delphi_domain_incomplete"})
    report.update(attempted=3, status="partial")
    partial = screen_decisions.evaluate(KEY, report)
    assert [(r["candidate_id"], r["decision"]) for r in partial if r["decision"] != "undecided"] == [
        ("row-1", "pass"), ("row-2", "fail"),
    ]
    public = mcp_api._verdict(_screen(report, partial), include_record=True)
    for view in (public, public["record"]):
        assert view[KEY]["attempted"] == 3 and view[KEY]["predicted"] == 2
        assert view[KEY]["pairs"][2] == report["pairs"][2]
        assert screen_decisions.recorded(view) == {KEY: partial}


def test_scope_and_duplicate_candidates_cannot_be_reassigned():
    one = _receipt(0.95, scope="candidate")
    _assert_unclassified(one)
    _assert_unclassified(one, example="row-2")
    _assert_unclassified(_receipt(0.95), example="row-1")
    _assert_unclassified(_receipt(0.95, 0.05, scope="candidate"), example="row-1")
    duplicate = _receipt(0.95, 0.05)
    duplicate["pairs"][1]["candidate_id"] = "row-1"
    _assert_unclassified(duplicate)
    _assert_unclassified(_receipt(*([0.8] * 65)))


@pytest.mark.parametrize(("section", "field", "value"), [
    ("report", "method", KEY), ("report", "unit", "%"), ("report", "endpoint", "other"),
    ("report", "scope", "other"), ("report", "candidate_scope_unverified", True),
    ("report", "input_sha256", "12" * 32 + "\n"), ("report", "input_sha256", None),
    ("report", "corpus_provenance", {}), ("report", "provider", None), ("report", "blocker", "delphi_no_predictions"),
    ("report", "attempted", True), ("report", "predicted", 1.0), ("report", "attempted", 2),
    ("report", "predicted", 0), ("report", "status", "partial"), ("report", "pairs", [None]),
    ("provider", "device", "cuda"), ("provider", "release", "other"), ("provider", "checkpoint_sha256", "0" * 64),
    ("provider", "torch", None), ("provider", "anarcii", "unverified"),
    ("pair", "candidate_id", ""), ("pair", "candidate_id", "bad/path"), ("pair", "candidate_id", ["row-1"]),
    ("pair", "status", "untested"), ("pair", "blocker", "delphi_inference_failed"),
    ("pair", SCORE, True), ("pair", SCORE, False), ("pair", SCORE, "0.9"), ("pair", SCORE, None),
    ("pair", SCORE, -0.01), ("pair", SCORE, 1.01), ("pair", SCORE, float("nan")), ("pair", SCORE, float("inf")),
])
def test_invalid_raw_receipts_cannot_gain_a_class_through_projection(section, field, value):
    report = _receipt(0.9)
    saved = screen_decisions.evaluate(KEY, report)
    assert saved
    parts = {"report": report, "provider": report["provider"], "pair": report["pairs"][0]}
    parts[section][field] = value
    _assert_unclassified(report)
    screen = _screen(report, saved)
    assert not screen_decisions.recorded(screen)
    projected = mcp_api._verdict(screen, include_record=True)
    for view in (projected, projected["record"]):
        assert KEY not in view["method_selection"].get("candidate_decisions", {})


def test_unsupported_or_missing_readings_are_never_a_failed_class():
    report = _receipt(0.1)
    report["pairs"] = [{"candidate_id": "row-1", "status": "untested", "blocker": "delphi_inference_failed"}]
    report.update(status="untested", blocker="delphi_no_predictions", predicted=0)
    del report["provider"]
    _assert_unclassified(report)
    _assert_unclassified({"status": "untested", "blocker": "delphi_pairs_missing"})
    report = _receipt(0.1)
    del report["pairs"][0][SCORE]
    _assert_unclassified(report)


def test_changed_input_score_or_saved_class_is_rejected_even_within_one_class():
    report = _receipt(0.9)
    rows = screen_decisions.evaluate(KEY, report)
    assert rows and rows[0]["decision"] == "pass"
    changed = deepcopy(report)
    changed["input_sha256"] = "34" * 32
    for altered in (changed, _receipt(math.nextafter(0.9, 1.0)), _receipt(0.2)):
        assert not screen_decisions.replay(KEY, altered, rows)
    for edit in ({"decision": "fail"}, {"candidate_id": "row-2"}, {"endpoint": "other"}, {"basis": "published"}):
        assert not screen_decisions.recorded(_screen(report, [{**rows[0], **edit}]))


@pytest.mark.parametrize("score", [0.7, 0.9])
def test_earlier_half_threshold_is_never_presented_as_a_current_project_result(score):
    report = _receipt(score)
    current, = screen_decisions.evaluate(KEY, report)
    old_reason = current["reason"].replace("The project requires a score of at least 0.85.",
                                           "Scores at or above 0.5 pass.")
    old = dict(current, basis="published", decision="pass", reason=old_reason)
    screen = _screen(report, [old])
    before = deepcopy(screen)
    public = mcp_api._verdict(screen, include_record=True)
    for view in (screen, public, public["record"]):
        assert not screen_decisions.recorded(view)
        assert view[KEY]["pairs"][0][SCORE] == score
    assert screen == before


def test_prior_receipts_do_not_acquire_new_decisions_on_read():
    screen = _screen(_receipt(0.9))
    before = deepcopy(screen)
    projected = mcp_api._verdict(screen, include_record=True)
    for view in (screen, projected, projected["record"]):
        assert "candidate_decisions" not in view["method_selection"]
        assert not screen_decisions.recorded(view)
        assert not screen_decisions.format_lines(view)
    assert screen == before


def test_withheld_candidate_drops_the_saved_class_from_both_public_views(monkeypatch):
    report = _receipt(0.9)
    saved = screen_decisions.evaluate(KEY, report)
    assert saved
    redact = mcp_api._redact

    def withhold(value):
        return "[omitted]" if value == "row-1" else redact(value)

    monkeypatch.setattr(mcp_api, "_redact", withhold)
    projected = mcp_api._verdict(_screen(report, saved), include_record=True)
    assert "row-1" not in json.dumps(projected)
    for view in (projected, projected["record"]):
        assert KEY not in view["method_selection"].get("candidate_decisions", {})
        assert not screen_decisions.recorded(view)
