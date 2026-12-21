"""Only consistent, individually reviewed local measurements can meet a documented criterion."""

from __future__ import annotations

import pytest

from rfproteina.disease.handoff_qualification import reconcile_experiment


@pytest.fixture
def records():
    fields = {
        "target": "example", "entry_id": "TEST", "target_chain": "T", "decoded_design_sha256": "a" * 64,
        "method": "fixture", "assay_id": "test-1", "protocol_id": "p1", "endpoint": "score", "unit": "units",
    }
    measured = {"status": "measured", "controls_status": "pass", "value": 5, **fields}
    review = {"review_id": "r1", "operator": "<=", "threshold": 5, "decision": "pass", **fields}
    return {
        "document": {"schema_version": 1, "experimental_validation_sha256": "b" * 64, "reviews": {"one": review}},
        "measurement": {"record": measured, "scope": "candidate"},
        "validation_sha256": "b" * 64, "example": "one", "decoded_design_sha256": "a" * 64,
        "target": "example", "entry": "TEST", "chain": "T",
    }


@pytest.mark.parametrize(("comparison", "decision"), [("<=", "pass"), (">=", "pass"), (">", "fail"), ("<", "fail")])
def test_review_equality_and_exact_scope(records, comparison, decision):
    doc = records["document"]
    doc["reviews"]["two"] = {"unrelated": "unselected"}
    doc["reviews"]["one"].update(operator=comparison, decision=decision, comments="private")
    result = reconcile_experiment(**records)
    assert result.status == decision
    assert result.blocker == ("experimental_criterion_failed" if decision == "fail" else "")
    assert result.record["review_id"] == "r1"
    assert result.record["experimental_validation_sha256"] == records["validation_sha256"]
    assert "unrelated" not in result.record and "comments" not in result.record


@pytest.mark.parametrize("field", ["example_id", "candidate_id", "method", "unit", "assay_id", "protocol_id",
                                   "endpoint", "decoded_design_sha256", "target", "entry_id", "target_chain"])
def test_foreign_measurement_never_qualifies(records, field):
    records["measurement"]["record"][field] = "other"
    result = reconcile_experiment(**records)
    assert result.status == "unresolved" and result.blocker == "experimental_review_identity_mismatch"
    assert not result.record


@pytest.mark.parametrize("number", [None, [], 10**400, True, False, "5", float("nan"), float("inf")])
def test_numeric_criterion_is_strict(records, number):
    review = records["document"]["reviews"]["one"]
    review["threshold"] = number
    assert reconcile_experiment(**records).blocker == "experimental_review_invalid"
    review["threshold"] = 5
    records["measurement"]["record"]["value"] = number
    assert reconcile_experiment(**records).blocker == "experimental_review_invalid"


def test_status_words_stale_or_conflicting_reviews_are_insufficient(records):
    assert reconcile_experiment(**{**records, "document": None}).status == "not_recorded"
    assert reconcile_experiment(**{**records, "example": "other"}).status == "not_recorded"
    assert reconcile_experiment(**{**records, "validation_sha256": "c" * 64}).blocker == (
        "experimental_review_source_mismatch"
    )
    for scope in ("research_trace", "run", "none"):
        assert reconcile_experiment(**{**records, "measurement": {**records["measurement"], "scope": scope}}).status == (
            "unresolved"
        )
    for key, value in (("status", "pass"), ("controls_status", "fail"), ("controls_status", None)):
        measurement = {**records["measurement"], "record": {**records["measurement"]["record"], key: value}}
        assert reconcile_experiment(**{**records, "measurement": measurement}).status == "unresolved"
    doc = records["document"]
    doc["reviews"]["one"]["decision"] = "fail"
    assert reconcile_experiment(**records).blocker == "experimental_review_decision_mismatch"
    doc["reviews"]["one"]["operator"] = "approx"
    assert reconcile_experiment(**records).blocker == "experimental_review_invalid"
    doc["schema_version"] = True
    assert reconcile_experiment(**records).blocker == "experimental_review_invalid"
