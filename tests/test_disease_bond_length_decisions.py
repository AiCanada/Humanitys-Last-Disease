"""File-quality decisions from synthetic archived bond-length dictionaries only."""

import pytest

from rfproteina.disease import screen_decisions

METHOD = "bond_length"
FRACTION = "bond_length.frac_unreasonable"


def _report(*samples):
    measured = sum("blocker" not in row for row in samples)
    return {
        "method": METHOD, "samples": list(samples), "attempted": len(samples), "measured": measured,
        "status": "reported" if measured == len(samples) else "partial" if measured else "untested",
    }


def _no_binary(report, *, example=None):
    rows = screen_decisions.evaluate(METHOD, report, example=example)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize(("value", "expected"), [(0.0, "pass"), (1e-15, "fail"), (0.125, "fail"), (1.0, "fail")])
def test_approved_check_uses_the_unrounded_global_fraction(value, expected):
    report = _report({"example_id": "first", FRACTION: value})
    rows = screen_decisions.evaluate(METHOD, report, example="first")
    row, = rows
    assert (row["candidate_id"], row["endpoint"], row["basis"], row["decision"]) == (
        "first", "overlong_bonds", "approved", expected,
    )
    assert str(value) in row["reason"]
    assert screen_decisions.replay(METHOD, report, rows, example="first") == rows
    _no_binary(report, example="other")
    assert not screen_decisions.replay(METHOD, report, rows, example="other")


@pytest.mark.parametrize("fields", [
    {}, {"frac_unreasonable": 0.0}, {"bond_length.protein.frac_unreasonable": 0.0},
    {"bond_length.frac_unreasonable.ligand": 1.0}, {FRACTION: None}, {FRACTION: "0.0"},
    {FRACTION: False}, {FRACTION: True}, {FRACTION: -0.001}, {FRACTION: 1.001},
    {FRACTION: float("nan")}, {FRACTION: float("inf")}, {FRACTION: float("-inf")},
])
def test_missing_malformed_or_category_only_observations_remain_undecided(fields):
    report = _report({"example_id": "first", **fields})
    row, = screen_decisions.evaluate(METHOD, report)
    assert row["candidate_id"] == "first" and row["decision"] == "undecided" and row["basis"] == "none"


def test_partial_receipt_preserves_the_blocker_and_separate_measurements():
    report = _report(
        {"example_id": "first", FRACTION: 0.0},
        {"example_id": "missing", "blocker": "required_structure_or_measurement_unavailable"},
        {"example_id": "last", FRACTION: 0.25},
    )
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 3
    assert {r["candidate_id"]: (r["decision"], r["basis"]) for r in rows} == {
        "first": ("pass", "approved"), "missing": ("undecided", "none"), "last": ("fail", "approved"),
    }
    assert screen_decisions.replay(METHOD, report, rows) == rows
    assert not screen_decisions.replay(METHOD, report, rows[:2])
    _no_binary(report, example="first")


@pytest.mark.parametrize("damage", [
    {"method": "other"}, {"candidate_scope_unverified": True}, {"candidate_id": "other"},
    {"attempted": True}, {"attempted": 2}, {"measured": 0}, {"measured": True},
    {"status": "partial"}, {"status": "untested"}, {"blocker": "unavailable"},
])
def test_inconsistent_receipts_cannot_authorize_a_decision(damage):
    report = _report({"example_id": "first", FRACTION: 0.0})
    _no_binary({**report, **damage})


def test_duplicate_or_conflicting_identities_cannot_be_scored():
    first = {"example_id": "first", FRACTION: 0.0}
    _no_binary(_report(first, {**first, FRACTION: 1.0}))
    _no_binary(_report({**first, "candidate_id": "other"}))
    _no_binary(_report({**first, "method": "other"}))


def test_a_changed_positive_fraction_cannot_replay_the_original_failure():
    sample = {"example_id": "first", FRACTION: 0.125}
    report = _report(sample)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "fail"
    record = {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "first",
        "structure_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }}
    assert screen_decisions.recorded(record) == {METHOD: rows}
    sample[FRACTION] = 0.1250000001
    current, = screen_decisions.evaluate(METHOD, report)
    assert current["decision"] == "fail" and str(sample[FRACTION]) in current["reason"]
    assert not screen_decisions.replay(METHOD, report, rows)
    assert not screen_decisions.recorded(record)


def test_file_verdict_survives_public_display_only_when_the_evidence_matches():
    from rfproteina.disease import mcp_api, screen_board

    report = _report({"example_id": "keep", FRACTION: 0.0}, {"example_id": "flag", FRACTION: 1e-12})
    record = {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "structure_measurements": {METHOD: report},
    }}
    fresh = screen_decisions.from_screen(record)
    assert [row["decision"] for row in fresh[METHOD]] == ["pass", "fail"]
    record["method_selection"]["candidate_decisions"] = fresh
    public = mcp_api._verdict(record, include_record=False)
    assert screen_decisions.recorded(public) == fresh
    html = screen_board.candidate_decisions_html(METHOD, fresh[METHOD], saved=True)
    assert "1e-12" in html and "element-specific limit" in html
    assert "1 pass, 1 fail" in screen_decisions.format_lines(record)[0]
    report["samples"][1][FRACTION] = 0.0
    assert not screen_decisions.recorded(mcp_api._verdict(record, include_record=False))


def test_old_descriptive_receipt_is_not_relabelled_by_replay():
    report = _report({"example_id": "original", FRACTION: 0.0})
    old = [{"candidate_id": "original", "decision": "undecided", "basis": "none", "reason": "Needs criteria"}]
    assert screen_decisions.evaluate(METHOD, report)[0]["decision"] == "pass"
    assert not screen_decisions.replay(METHOD, report, old)
