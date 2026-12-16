"""Review recorded CCD bond errors using file fixtures only."""

import csv
import json

import pytest

from rfproteina.disease import screen_decisions, screen_inventory, screen_selection

METHOD = "ccd_geometry"
PREFIX = "internal_residue_bond."
ORGANIC = "organic_organic"
MIXED = "metal_organic"
METAL = "metal_metal"


def _group(group, mean, measured, total):
    values = {"mean_rel_error": mean, "measured_bonds": measured, "total_bonds": total}
    return {f"{PREFIX}{group}_{field}": value for field, value in values.items() if value is not None}


def _review(directory, *records, verified=True, attached=False):
    if verified:
        folder = directory / "inference_samples"
        folder.mkdir()
        (folder / "sample_generated.cif").write_text("data_placeholder\n")
    if records:
        folder = directory / "inference_metrics"
        folder.mkdir()
        with (folder / "per_example_metrics.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["example_id", *records[0]])
            writer.writeheader()
            writer.writerows({"example_id": "sample", **record} for record in records)
    if attached:
        row = {"candidate_id": "sample", "endpoint": "reading", "unit": "score", "value": 1}
        (directory / screen_inventory.ATTACHMENT).write_text(json.dumps({METHOD: [row]}))
    choice, = screen_selection.plan(directory, "ligand", available={METHOD: True})
    evidence = screen_inventory.Evidence(directory, None, kind="ligand")
    report = evidence.coverage(screen_inventory.BY_KEY[METHOD], include_values=True)
    assert report["status"] == "recorded" and report["observations"]
    decisions = screen_decisions.evaluate(METHOD, report)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in decisions)
    return choice, decisions


def test_complete_native_groups_have_separate_readings_without_a_threshold(tmp_path):
    record = _group(ORGANIC, 0.0, 2, 2) | _group(MIXED, 0.04, 3, 3) | _group(METAL, 0.2, 1, 1)
    choice, rows = _review(tmp_path, record)
    assert choice.recommended and len(rows) == 3
    assert {r["candidate_id"] for r in rows} == {"sample"}
    reasons = {r["endpoint"]: r["reason"] for r in rows}
    for group, counts in ((ORGANIC, "2/2"), (MIXED, "3/3"), (METAL, "1/1")):
        assert counts in reasons[f"{group}_mean_rel_error"]


@pytest.mark.parametrize(("mean", "forged"), [(0.0, "pass"), (0.03291573971805894, "fail")])
def test_complete_bond_measurement_cannot_replay_a_candidate_verdict(tmp_path, mean, forged):
    choice, rows = _review(tmp_path, _group(ORGANIC, mean, 11, 11))
    assert choice.recommended and len(rows) == 1
    evidence = screen_inventory.Evidence(tmp_path, "sample", kind="ligand")
    report = evidence.coverage(screen_inventory.BY_KEY[METHOD], include_values=True)
    assert screen_decisions.replay(METHOD, report, rows, example="sample") == rows
    saved = [{**rows[0], "basis": "approved", "decision": forged}]
    assert screen_decisions.replay(METHOD, report, saved, example="sample") == []
    assert screen_decisions.replay(METHOD, report, rows, example="other") == []


def test_groups_without_bonds_do_not_add_measurements(tmp_path):
    record = _group(ORGANIC, 0.04, 2, 2) | _group(MIXED, None, 0, 0) | _group(METAL, None, 0, 0)
    choice, rows = _review(tmp_path, record)
    assert choice.recommended
    row, = rows
    assert row["endpoint"] == f"{ORGANIC}_mean_rel_error" and "2/2" in row["reason"]


@pytest.mark.parametrize(("mean", "measured", "total"), [
    (0.04, 1, 2), (None, 0, 2), (None, 0, 0), (0.0, 0, 0), (0.0, 0, 1),
    (0.1, 3, 2), (0.1, -1, 2), (0.1, 1.5, 1.5), (None, 2, 2),
    (0.1, None, None), (0.1, None, 2), (0.1, 2, None), (-0.1, 2, 2), ("NaN", 2, 2), ("inf", 2, 2),
])
def test_incomplete_or_invalid_native_groups_are_not_recommended(tmp_path, mean, measured, total):
    choice, _ = _review(tmp_path, _group(ORGANIC, mean, measured, total))
    assert not choice.recommended


def test_complete_group_cannot_hide_a_partially_measured_group(tmp_path):
    choice, _ = _review(tmp_path, _group(ORGANIC, 0, 2, 2) | _group(MIXED, 0.04, 1, 2))
    assert not choice.recommended


@pytest.mark.parametrize("issue", ["duplicate", "unknown_group", "unverified", "mixed_source"])
def test_native_observations_require_unique_attributed_groups(tmp_path, issue):
    record = _group("unknown" if issue == "unknown_group" else ORGANIC, 0, 2, 2)
    records = [record, record] if issue == "duplicate" else [record]
    choice, _ = _review(tmp_path, *records, verified=issue != "unverified", attached=issue == "mixed_source")
    assert not choice.recommended


def test_attachment_only_keeps_general_observation_review(tmp_path):
    choice, rows = _review(tmp_path, attached=True)
    assert choice.recommended
    row, = rows
    assert row["candidate_id"] == "sample" and "endpoint" not in row


@pytest.mark.parametrize(("empty_mean", "recommended"), [("NaN", True), ("", True), ("inf", False), ("bad", False)])
def test_empty_native_groups_only_allow_missing_means(tmp_path, empty_mean, recommended):
    record = _group(ORGANIC, 0.01, 2, 2) | _group(MIXED, empty_mean, 0, 0) | _group(METAL, "NaN", 0, 0)
    choice, _ = _review(tmp_path, record)
    assert choice.recommended is recommended


def test_duplicate_csv_header_does_not_recover_the_last_mean(tmp_path):
    record = _group(ORGANIC, 0.01, 2, 2)
    _review(tmp_path, record)
    path = tmp_path / "inference_metrics/per_example_metrics.csv"
    header, row = path.read_text().splitlines()
    path.write_text(f"{header},{PREFIX}{ORGANIC}_mean_rel_error\n{row},0.1\n")
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert not choice.recommended


def test_separate_rows_cannot_supply_each_others_missing_cells(tmp_path):
    choice, rows = _review(tmp_path, _group(ORGANIC, "", 2, 2), _group(ORGANIC, 0.01, "", ""))
    assert not choice.recommended and not rows


@pytest.mark.parametrize("empty_record", [True, False])
def test_each_selected_candidate_needs_its_own_populated_group(tmp_path, empty_record):
    _review(tmp_path, _group(ORGANIC, 0.01, 2, 2))
    (tmp_path / "inference_samples/other_generated.cif").write_text("data_other\n")
    if empty_record:
        with (tmp_path / "inference_metrics/per_example_metrics.csv").open("a") as stream:
            stream.write("other,NaN,0,0\n")
    all_candidates, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    one, = screen_selection.plan(tmp_path, "ligand", example="sample", available={METHOD: True})
    assert not all_candidates.recommended and one.recommended
