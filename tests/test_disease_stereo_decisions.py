"""Replay recorded stereochemistry comparisons using only metric tables and attachment fixtures."""

import json

import pytest

from rfproteina.disease import screen_decisions, screen_inventory

METHOD = "stereochemistry"
TETRA = "tetrahedral_percent_correct_chirality"
NON_TETRA = "non_tetrahedral_percent_correct_chirality"
DOUBLE = "double_bond_percent_correct_stereochemistry"
PREFIX = "chiral_accuracy."


def _coverage(directory, *, metrics="", attached=(), example="sample", candidates=("sample",)):
    # Only filenames are needed for the inventory's independent candidate identity check.
    if candidates:
        samples = directory / "inference_samples"
        samples.mkdir()
        for name in candidates:
            (samples / f"{name}_generated.cif").write_text("data_stub\n")
    if metrics:
        folder = directory / "inference_metrics"
        folder.mkdir()
        (folder / "per_example_metrics.csv").write_text(metrics)
    if attached:
        (directory / screen_inventory.ATTACHMENT).write_text(json.dumps({METHOD: attached}))
    evidence = screen_inventory.Evidence(directory, example)
    receipt = evidence.coverage(screen_inventory.BY_KEY[METHOD], include_values=True)
    assert receipt["status"] == "recorded" and receipt["observations"]
    return receipt


def _entry(endpoint, value, unit):
    return {"candidate_id": "sample", "endpoint": endpoint, "value": value, "unit": unit}


def _no_binary(receipt, *, example="sample"):
    rows = screen_decisions.evaluate(METHOD, receipt, example=example)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


def test_published_fraction_columns_keep_each_candidate_and_category_separate(tmp_path):
    receipt = _coverage(
        tmp_path, candidates=("sample", "other"), example=None,
        metrics=(f"example_id,{PREFIX}{TETRA},{PREFIX}{NON_TETRA},{PREFIX}{DOUBLE}\n"
                 "sample,1,0,0.999999\nother,0,1,0.5\n"),
    )
    assert receipt["metric_cells"] == 6 and receipt["attached_observations"] == 0
    assert all(r["source"] == "published_metrics" and "unit" not in r for r in receipt["observations"])
    rows = screen_decisions.evaluate(METHOD, receipt)
    assert len(rows) == 6
    assert {(row["candidate_id"], row["endpoint"]): row["decision"] for row in rows} == {
        ("sample", TETRA): "pass", ("sample", NON_TETRA): "fail", ("sample", DOUBLE): "undecided",
        ("other", TETRA): "fail", ("other", NON_TETRA): "pass", ("other", DOUBLE): "undecided",
    }


@pytest.mark.parametrize("prefix", ["", PREFIX])
@pytest.mark.parametrize(("unit", "full", "partial"), [("fraction", 1, 0.5), ("%", 100, 1), ("percent", 100, 99.99)])
def test_attachment_uses_its_explicit_scale_and_removes_only_the_metric_prefix(tmp_path, prefix, unit, full, partial):
    receipt = _coverage(tmp_path, attached=[
        _entry(prefix + DOUBLE, full, unit), _entry(prefix + TETRA, 0, unit), _entry(prefix + NON_TETRA, partial, unit),
    ])
    assert receipt["attached_observations"] == 3 and receipt["metric_cells"] == 0
    rows = screen_decisions.evaluate(METHOD, receipt, example="sample")
    assert len(rows) == 3 and all(row["candidate_id"] == "sample" for row in rows)
    assert {row["endpoint"]: row["decision"] for row in rows} == {
        DOUBLE: "pass", TETRA: "fail", NON_TETRA: "undecided",
    }


@pytest.mark.parametrize("source", ["published_metrics", screen_inventory.ATTACHMENT])
def test_duplicate_category_cannot_supply_a_decision_even_with_consistent_counters(tmp_path, source):
    attached = [_entry(TETRA, 100, "percent")]
    metrics = ""
    if source == "published_metrics":
        metrics = f"example_id,{PREFIX}{TETRA}\nsample,0\n"
    else:
        attached.append(_entry(PREFIX + TETRA, 1, "fraction"))
    receipt = _coverage(tmp_path, metrics=metrics, attached=attached)
    assert len(receipt["observations"]) == 2
    _no_binary(receipt)


@pytest.mark.parametrize(("endpoint", "value"), [(TETRA, 100), (DOUBLE, -1), ("unknown", 1)])
def test_published_metrics_reject_percent_scale_or_unknown_columns(tmp_path, endpoint, value):
    receipt = _coverage(tmp_path, metrics=f"example_id,{PREFIX}{endpoint}\nsample,{value}\n")
    _no_binary(receipt)


@pytest.mark.parametrize("patch", [
    {"unit": ""}, {"unit": "score"}, {"unit": None}, {"value": 100}, {"value": -0.001},
    {"value": True}, {"value": "bad"}, {"value": None}, {"value": float("nan")}, {"value": float("inf")},
    {"endpoint": "unrecognized"}, {"endpoint": PREFIX + PREFIX + TETRA}, {"source": "screen.json"},
])
def test_malformed_saved_observation_cannot_become_a_verdict(tmp_path, patch):
    receipt = _coverage(tmp_path, attached=[_entry(TETRA, 1, "fraction")])
    receipt["observations"][0].update(patch)
    _no_binary(receipt)


def test_missing_attachment_unit_cannot_inherit_the_native_fraction_scale(tmp_path):
    receipt = _coverage(tmp_path, attached=[_entry(PREFIX + DOUBLE, 1, "percent")])
    del receipt["observations"][0]["unit"]
    _no_binary(receipt)


@pytest.mark.parametrize("patch", [
    {"metric_cells": 0}, {"metric_cells": True}, {"attached_observations": 1},
    {"metric_cells": 0, "attached_observations": 1},
    {"sample_observations": 1}, {"omitted_observations": 1, "metric_cells": 2},
    {"observations": []}, {"status": "untested"}, {"method": "different"},
])
def test_incomplete_or_inconsistent_receipt_cannot_be_scored(tmp_path, patch):
    receipt = _coverage(tmp_path, metrics=f"example_id,{PREFIX}{TETRA}\nsample,1\n")
    _no_binary({**receipt, **patch})


def test_unverified_candidate_cannot_supply_a_decision(tmp_path):
    receipt = _coverage(tmp_path, candidates=(), attached=[_entry(DOUBLE, 0, "fraction")])
    assert receipt["candidate_scope_unverified"] is True
    _no_binary(receipt)


def test_replay_requires_matching_scope_and_unchanged_measurement(tmp_path):
    receipt = _coverage(tmp_path, metrics=f"example_id,{PREFIX}{TETRA}\nsample,1\n")
    _no_binary(receipt, example="other")
    rows = screen_decisions.evaluate(METHOD, receipt, example="sample")
    assert len(rows) == 1 and rows[0]["decision"] == "pass"
    assert screen_decisions.replay(METHOD, receipt, rows, example="sample") == rows
    assert not screen_decisions.replay(METHOD, receipt, rows, example="other")
    receipt["observations"][0]["value"] = 0.0
    assert not screen_decisions.replay(METHOD, receipt, rows, example="sample")
    current, = screen_decisions.evaluate(METHOD, receipt, example="sample")
    assert current["decision"] == "fail"
