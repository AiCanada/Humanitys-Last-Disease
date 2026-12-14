"""Boundary and attribution checks for the US-align protein comparison. Fixtures are not scientific evidence."""

from copy import deepcopy

import pytest

from rfproteina.disease import catalogue_reference, screen_decisions


def _receipt():
    header = "#PDBchain1\tPDBchain2\tTM1\tTM2\tRMSD\tID1\tID2\tIDali\tL1\tL2\tLali\n"
    output = "test.pdb:A\tcomparison.pdb:B\t0.8100\t0.4050\t1.75\t1.0\t0.5\t1.0\t20\t40\t18\n"
    return {
        "method": "usalign", "status": "reported", "operation": "compute",
        "candidate_id": "example", "reference_id": "comparison", "query_chain": "A", "reference_chain": "B",
        "query_sha256": "1" * 64, "reference_sha256": "2" * 64,
        "manifest_sha256": "3" * 64, "input_sha256": {"structure": "1" * 64, "reference": "2" * 64},
        **catalogue_reference._alignment(header + output, "A", "B"),
    }


def test_the_higher_score_cannot_replace_the_reference_score():
    report = _receipt()
    original = deepcopy(report)
    row, = screen_decisions.evaluate("usalign", report, example="example")
    assert row["decision"] == "fail" and row["basis"] == "published" and row["endpoint"] == "reference_tm_score"
    assert "0.405" in row["reason"] and "18/40" in row["reason"]
    assert report == original
    assert not screen_decisions.evaluate("usalign", report, example="different")
    for field, value in (("reference_tm_score", 0.406), ("query_tm_score", 0.82)):
        assert not screen_decisions.replay("usalign", {**report, field: value}, [row])


@pytest.mark.parametrize("change", [
    {"method": "other"}, {"status": "partial"}, {"operation": "recorded_evidence"}, {"blocker": "unavailable"},
    {"candidate_scope_unverified": True}, {"example_id": "unrelated"}, {"reference_id": ""}, {"reference_id": "../ref"},
    {"query_chain": ""}, {"reference_chain": "A,B"}, {"reference_sha256": "1" * 64}, {"manifest_sha256": "bad"},
    {"input_sha256": None}, {"input_sha256": {"structure": "1" * 64, "reference": "2" * 64, "foreign": "0" * 64}},
    {"aligned_length": 0}, {"aligned_length": 21}, {"aligned_length": True}, {"query_length": 20.0},
    {"reference_length": 0}, {"query_coverage": True}, {"reference_coverage": 0.9},
    {"query_tm_score": float("nan")}, {"reference_tm_score": float("inf")}, {"reference_tm_score": -0.01},
    {"query_tm_score": True}, {"reference_tm_score": False}, {"query_tm_score": 1.01},
    {"reference_tm_score": 0.6}, {"rmsd_angstrom": -0.001}, {"rmsd_angstrom": True},
])
def test_missing_contradictory_or_unattributed_scores_cannot_decide(change):
    assert screen_decisions.evaluate("usalign", {**_receipt(), **change}) == []


def test_rounding_of_compact_score_is_allowed_at_coverage_limit():
    report = {**_receipt(), "reference_length": 27, "reference_coverage": 18 / 27, "reference_tm_score": 0.6667}
    decision, = screen_decisions.evaluate("usalign", report)
    assert decision["decision"] == "pass"
    assert not screen_decisions.evaluate("usalign", {**report, "reference_tm_score": 0.6668})


def test_same_file_different_chain_is_distinct_from_self_comparison():
    report = _receipt()
    report["input_sha256"]["reference"] = report["reference_sha256"] = report["query_sha256"]
    independent, = screen_decisions.evaluate("usalign", report)
    assert independent["decision"] == "fail"
    report.update(reference_chain="A", query_tm_score=1.0, reference_tm_score=1.0, aligned_length=20,
                  reference_length=20, query_coverage=1.0, reference_coverage=1.0, rmsd_angstrom=0.0)
    row, = screen_decisions.evaluate("usalign", report)
    assert row["decision"] == "undecided" and row["basis"] == "none"
