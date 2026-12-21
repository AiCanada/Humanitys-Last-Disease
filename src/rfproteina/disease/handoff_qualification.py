"""Reconcile a saved candidate measurement with its documented review.

This verifies consistency of local evidence. It does not authenticate the
reviewer, certify an experiment or supply an acceptance threshold.
"""

from __future__ import annotations

import operator
import sys
from dataclasses import dataclass, field

REVIEW_FILE = "experimental_qualification.json"
_COMPARISONS = {"<": operator.lt, "<=": operator.le, ">": operator.gt, ">=": operator.ge}
_ASSAY_FIELDS = ("assay_id", "protocol_id", "method", "endpoint", "unit")


@dataclass(frozen=True)
class ExperimentalReview:
    status: str = "not_recorded"
    blocker: str = ""
    record: dict = field(default_factory=dict)


def _identifier(value: object) -> bool:
    return isinstance(value, str) and value.isprintable() and value == value.strip() and 0 < len(value) <= 256


def _number(value: object) -> bool:
    # Bools are not measurements. Avoid float conversion of oversized JSON integers.
    return type(value) in {int, float} and abs(value) <= sys.float_info.max


def reconcile_experiment(
    document: dict | None, measurement: dict, *, example: str, validation_sha256: str,
    decoded_design_sha256: str, target: str, entry: str, chain: str,
) -> ExperimentalReview:
    """Only a matching individual review may qualify an individual measurement."""
    if document is None:
        return ExperimentalReview()
    reviews = document.get("reviews")
    invalid = ExperimentalReview("unresolved", blocker="experimental_review_invalid")
    if (type(document.get("schema_version")) is not int or document["schema_version"] != 1
            or not isinstance(reviews, dict) or not reviews):
        return invalid
    if not example or example not in reviews:
        return ExperimentalReview()
    if not validation_sha256 or document.get("experimental_validation_sha256") != validation_sha256:
        return ExperimentalReview("unresolved", blocker="experimental_review_source_mismatch")
    review = reviews[example]
    result = measurement.get("record")
    if (not isinstance(review, dict) or not isinstance(result, dict)
            or measurement.get("scope") != "candidate" or result.get("status") != "measured"
            or result.get("controls_status") != "pass" or not _identifier(review.get("review_id"))):
        return invalid
    identity = {"decoded_design_sha256": decoded_design_sha256, "target": target,
                "entry_id": entry, "target_chain": chain}
    if (any(not _identifier(value) or review.get(key) != value or result.get(key) != value
            for key, value in identity.items())
            or any(row.get(key, example) != example for row in (review, result)
                   for key in ("example_id", "candidate_id"))
            or any(not _identifier(review.get(key)) or result.get(key) != review[key] for key in _ASSAY_FIELDS)):
        return ExperimentalReview("unresolved", blocker="experimental_review_identity_mismatch")
    comparison = review.get("operator")
    value, threshold = result.get("value"), review.get("threshold")
    if (not _number(value) or not _number(threshold) or not isinstance(comparison, str)
            or comparison not in _COMPARISONS or review.get("decision") not in ("pass", "fail")):
        return invalid
    decision = "pass" if _COMPARISONS[comparison](value, threshold) else "fail"
    if review["decision"] != decision:
        return ExperimentalReview("unresolved", blocker="experimental_review_decision_mismatch")
    # Do not re-export other candidates, arbitrary annotations or reviewer details.
    fields = ("review_id", *identity, *_ASSAY_FIELDS, "operator", "threshold", "decision")
    record = {key: review[key] for key in fields}
    record["experimental_validation_sha256"] = validation_sha256
    return ExperimentalReview(decision, blocker="experimental_criterion_failed" if decision == "fail" else "",
                              record=record)
