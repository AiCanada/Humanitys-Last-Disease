"""Compare synthetic scalar Protein-Sol receipts without structures, sequences or a predictor."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import screen_decisions, solubility

KEY = "protein_sol"
ENDPOINT = "protein_sol_population"


def _sample(name="sample_a", score=0.625, population=0.555, *, by_digest=False):
    digest = hashlib.sha256(name.encode("ascii")).hexdigest()
    return {
        "example_id": name,
        "score": score,
        "population_scaled_sol": population,
        "predicted_percent_sol": 41.125,
        "predicted_pI": 5.75,
        "method": solubility.PROTEIN_SOL_METHOD,
        "sequence_sha256": digest,
        "input_id": f"sha256:{digest}" if by_digest else name,
        "unit": "scaled-sol",
    }


def _report(*samples):
    return {"source": solubility._PROTEIN_SOL_SOURCE, "samples": list(samples)}


def _no_call(report, example=None):
    rows = screen_decisions.evaluate(KEY, report, example=example)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize("by_digest", [False, True])
@pytest.mark.parametrize(("score", "population", "expected"), [
    (0.25, 0.2, "pass"), (0.625, 0.75, "fail"), (1.0, 0.0, "pass"), (0.0, 1.0, "fail"),
])
def test_compare_only_the_two_native_scaled_values(score, population, expected, by_digest):
    sample = _sample(score=score, population=population, by_digest=by_digest)
    report = _report(sample)
    original = deepcopy(report)
    rows = screen_decisions.evaluate(KEY, report, example="sample_a")
    row, = rows
    assert row["candidate_id"] == "sample_a" and row["endpoint"] == ENDPOINT
    assert row["decision"] == expected and row["basis"] == "approved"
    assert screen_decisions.replay(KEY, report, rows, example="sample_a") == rows
    assert report == original


def test_filter_by_candidate_and_keep_each_population_reference():
    report = _report(_sample("sample_a", 0.5, 0.45), _sample("sample_b", 0.5, 0.55, by_digest=True))
    rows = screen_decisions.evaluate(KEY, report)
    assert [(row["candidate_id"], row["decision"]) for row in rows] == [("sample_a", "pass"), ("sample_b", "fail")]
    for row in rows:
        assert screen_decisions.evaluate(KEY, report, example=row["candidate_id"]) == [row]
    assert not screen_decisions.evaluate(KEY, report, example="absent")
    assert not screen_decisions.replay(KEY, report, rows, example="sample_a")
    assert not screen_decisions.replay(KEY, report, rows[:1], example="sample_b")


@pytest.mark.parametrize("value", [0.0, 0.446, 1.0])
def test_equal_scaled_scores_do_not_choose_a_direction(value):
    _no_call(_report(_sample(score=value, population=value)))


@pytest.mark.parametrize("field", list(_sample()))
def test_missing_native_field_cannot_authorize_a_verdict(field):
    sample = _sample()
    del sample[field]
    _no_call(_report(sample))


@pytest.mark.parametrize(("field", "upper"), [
    ("score", 1), ("population_scaled_sol", 1), ("predicted_percent_sol", 100), ("predicted_pI", 14),
])
def test_all_native_measurements_must_be_finite_numbers_in_range(field, upper):
    for value in (True, False, "0.5", None, -0.001, upper + 0.001, float("nan"), float("inf"), -float("inf")):
        _no_call(_report({**_sample(), field: value}))


@pytest.mark.parametrize("changes", [
    {"sequence_sha256": "a" * 63}, {"sequence_sha256": "g" * 64}, {"sequence_sha256": "A" * 64},
    {"input_id": "sample_b"}, {"input_id": "sha256:" + "b" * 64}, {"input_id": "b" * 64},
    {"input_id": " sample_a"}, {"example_id": ""}, {"example_id": "sample_b"},
    {"unit": "percent-sol"}, {"method": "unverified"}, {"blocker": "protein_sol_input_unverified"},
])
def test_non_native_or_contradictory_member_cannot_replay(changes):
    report = _report(_sample())
    rows = screen_decisions.evaluate(KEY, report)
    assert rows[0]["decision"] == "pass"
    report["samples"][0].update(changes)
    _no_call(report)
    assert not screen_decisions.replay(KEY, report, rows)


def test_ambiguous_identity_and_invalid_report_evidence():
    duplicate = _report(_sample(), _sample(score=0.1))
    _no_call(duplicate)
    _no_call(duplicate, "sample_a")
    _no_call(_report({"example_id": "sample_a", "blocker": "protein_sol_sample_missing"}))
    _no_call({"samples": [_sample()]})
    for changes in ({"source": "other"}, {"blocker": "protein_sol_report_invalid"},
                    {"candidate_scope_unverified": True}, {"samples": []}, {"samples": None}):
        _no_call({**_report(_sample()), **changes})


def test_recorded_decisions_require_matching_saved_measurements_and_scope():
    report = _report(_sample())
    rows = screen_decisions.evaluate(KEY, report)
    assert rows[0]["decision"] == "pass"
    selection = {"selected": [KEY], "attempted": [KEY], "candidate_decisions": {KEY: rows}}
    record = {KEY: report, "method_selection": selection}
    assert screen_decisions.recorded(json.loads(json.dumps(record))) == {KEY: rows}
    selection["candidate_id"] = "sample_b"
    assert not screen_decisions.recorded(record)
    selection["candidate_id"] = "sample_a"
    assert screen_decisions.recorded(record) == {KEY: rows}
    for changes in ({"decision": "fail"}, {"endpoint": "other"}, {"reason": "edited"}):
        selection["candidate_decisions"] = {KEY: [{**rows[0], **changes}]}
        assert not screen_decisions.recorded(record)
    selection["candidate_decisions"] = {KEY: rows}
    del record[KEY]
    assert not screen_decisions.recorded(record)


@pytest.mark.parametrize("changes", [
    {"score": 0.6}, {"population_scaled_sol": 0.5}, {"predicted_percent_sol": 42.125},
    {"predicted_pI": 6.0}, {"sequence_sha256": "c" * 64},
])
def test_changed_evidence_invalidates_replay_even_if_direction_is_unchanged(changes):
    report = _report(_sample())
    rows = screen_decisions.evaluate(KEY, report)
    assert rows[0]["decision"] == "pass"
    report["samples"][0].update(changes)
    assert not screen_decisions.replay(KEY, report, rows)
