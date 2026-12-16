"""Cross-plate ranking checks on controlled numeric arrays using the installed copairs."""

import hashlib
import json
import math

import pytest

from rfproteina.disease import catalogue_methods, screen_decisions
from tests.test_disease_catalogue_assays import _write

pytest.importorskip("copairs")
METHOD = "copairs"
ENDPOINT = "perfect_replicate_retrieval"
HEADERS = "candidate_id condition_id plate_id well_id area texture"
PERFECT = [
    ("A", "c", "p1", "A01", 1, 0), ("A", "c", "p2", "A01", 1, 0),
    ("B", "c", "p1", "B01", 0, 1), ("B", "c", "p2", "B01", 0, 1),
]


def _run(directory, rows):
    _write(directory / "profiles.tsv", HEADERS, rows)
    (directory / "copairs.json").write_text(json.dumps({
        "candidate_id": "A", "profiles_file": "profiles.tsv", "condition_id": "c",
        "feature_columns": ["area", "texture"],
    }))
    return catalogue_methods.BY_KEY[METHOD].run(directory, "A")


def _saved(report, decisions, candidate="A"):
    return {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": candidate,
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: decisions},
    }}


def _no_verdict(report):
    decisions = screen_decisions.evaluate(METHOD, report, example="A")
    assert all((row["decision"], row["basis"]) == ("undecided", "none") for row in decisions)


@pytest.mark.parametrize(("rows", "mean", "perfect", "expected"), [
    (PERFECT, 1.0, 2, "pass"),
    # Only the first A well ranks a comparison above its repeat.
    ([(*PERFECT[0][:4], 1, 1), PERFECT[1], PERFECT[2], (*PERFECT[3][:4], 1, 1)], 0.75, 1, "fail"),
    ([PERFECT[0], (*PERFECT[1][:4], 0, 1), PERFECT[2], (*PERFECT[3][:4], 1, 0)], 0.5, 0, "fail"),
])
def test_every_well_requires_perfect_cross_plate_retrieval(tmp_path, rows, mean, perfect, expected):
    report = _run(tmp_path, rows + [("B", "other", "p2", "B01", 1, 0)])
    assert report["status"] == "reported" and report["tool_version"] == "0.6.0"
    digest = hashlib.sha256((tmp_path / "profiles.tsv").read_bytes()).hexdigest()
    assert report["profiles_sha256"] == report["input_sha256"]["profiles_file"] == digest
    assert report["candidate_profiles"] == report["scored_candidate_profiles"] == report["comparison_profiles"] == 2
    assert report["mean_average_precision"] == mean
    assert report["perfect_profiles"] == perfect and report["tied_profiles"] == 0
    assert report["profile_average_precisions"] == [0.5] * (2 - perfect) + [1.0] * perfect
    decisions = screen_decisions.evaluate(METHOD, report, example="A")
    row, = decisions
    assert (row["endpoint"], row["candidate_id"]) == (ENDPOINT, "A")
    assert (row["decision"], row["basis"]) == (expected, "approved")
    assert screen_decisions.replay(METHOD, report, decisions, example="A") == decisions
    assert screen_decisions.recorded(_saved(report, decisions)) == {METHOD: decisions}
    assert not screen_decisions.recorded(_saved(report, decisions, "B"))
    assert not screen_decisions.evaluate(METHOD, report, example="B")


def test_tied_cross_label_similarity_cannot_pass_even_when_native_map_is_one(tmp_path):
    # The second plate's comparison is collinear with its A profile. Native AP puts positives first in ties.
    report = _run(tmp_path, PERFECT[:3] + [(*PERFECT[3][:4], 2, 0)])
    assert report["status"] == "reported" and report["mean_average_precision"] == 1.0
    assert report["tied_profiles"] == 1
    _no_verdict(report)


def test_tie_below_the_first_position_cannot_be_called_a_failure(tmp_path):
    rows = [PERFECT[0], (*PERFECT[1][:4], 1, 2), PERFECT[2], (*PERFECT[3][:4], 1, 2),
            ("C", "c", "p2", "C01", 1, 0)]
    report = _run(tmp_path, rows)
    assert report["status"] == "reported" and report["mean_average_precision"] < 1.0
    assert report["tied_profiles"] == 1
    _no_verdict(report)


def test_partial_coverage_keeps_the_score_without_passing_the_missing_well(tmp_path):
    report = _run(tmp_path, PERFECT[:3])
    assert report["status"] == "partial" and report["scored_candidate_profiles"] == 1
    assert report["candidate_profiles"] == 2 and report["mean_average_precision"] == 1.0
    _no_verdict(report)


def test_ties_between_repeats_alone_do_not_prevent_perfect_retrieval(tmp_path):
    report = _run(tmp_path, PERFECT + [("A", "c", "p3", "A01", 1, 0)])
    assert report["perfect_profiles"] == 3 and report["tied_profiles"] == 0
    decision, = screen_decisions.evaluate(METHOD, report, example="A")
    assert decision["decision"] == "pass"


@pytest.mark.parametrize("rows", [
    pytest.param([PERFECT[0], ("A", "c", "p1", "A02", 1, 0), PERFECT[2]], id="same-plate-only"),
    pytest.param([PERFECT[0], (*PERFECT[1][:4], 1, 1)], id="no-comparisons"),
    pytest.param([(*r[:4], 1, 0) for r in PERFECT], id="identical-directions"),
])
def test_unusable_comparisons_remain_untested(tmp_path, rows):
    report = _run(tmp_path, rows)
    assert report["status"] == "untested" and report["blocker"]
    _no_verdict(report)


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    return _run(tmp_path_factory.mktemp("copairs"), PERFECT)


@pytest.mark.parametrize("changes", [
    {"tool_version": "0.5.0"}, {"operation": "native_result_reader"}, {"method": "other"},
    {"candidate_scope_unverified": True}, {"condition_id": ""}, {"distance": "euclidean"},
    {"manifest_sha256": "bad"}, {"profiles_sha256": "a" * 64}, {"input_sha256": {}},
    {"mean_average_precision": True}, {"mean_average_precision": math.nan}, {"mean_average_precision": 1.01},
    {"mean_average_precision": -0.1}, {"mean_average_precision": math.nextafter(1.0, 0.0)},
    {"profile_average_precisions": [True, 1.0]}, {"profile_average_precisions": [1.0]},
    {"profile_average_precisions": [0.5, 1.0]}, {"profile_average_precisions": [1.0, math.nan]},
    {"perfect_profiles": 1}, {"perfect_profiles": 3}, {"perfect_profiles": True},
    {"tied_profiles": -1}, {"tied_profiles": False}, {"tied_profiles": 3},
    {"candidate_profiles": 1}, {"comparison_profiles": 0}, {"scored_candidate_profiles": 1},
])
def test_unverified_or_contradictory_records_are_not_decisive(verified, changes):
    saved = screen_decisions.evaluate(METHOD, verified)
    report = {**verified, **changes}
    _no_verdict(report)
    assert not screen_decisions.replay(METHOD, report, saved)


def test_same_outcome_does_not_authorize_another_profile_table_or_edited_decision(tmp_path, verified):
    saved = screen_decisions.evaluate(METHOD, verified)
    changed = _run(tmp_path, PERFECT[:3] + [(*PERFECT[3][:4], 0, 2)])
    assert changed["profiles_sha256"] != verified["profiles_sha256"]
    current, = screen_decisions.evaluate(METHOD, changed)
    assert current["decision"] == saved[0]["decision"] == "pass"
    assert not screen_decisions.replay(METHOD, changed, saved)
    assert not screen_decisions.recorded(_saved(changed, saved))
    assert not screen_decisions.recorded(_saved(verified, [{**saved[0], "decision": "fail"}]))
