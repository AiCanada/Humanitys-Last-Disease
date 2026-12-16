"""Integrity checks for numeric Vanderbilt tables and the returned per-well rate frames."""

import hashlib
import json
import math

import pytest

from rfproteina.disease import catalogue_methods, screen_decisions, screen_selection
from tests.test_disease_catalogue_assays import _write

PROVIDER = catalogue_methods.BY_KEY["thunor"]
HEADERS = "upid well cell.line drug1 drug1.conc drug1.units time cell.count"
TIMES = (2, 7, 12, 17, 22)


def _rows():
    # The treated series is linear on a log2 scale only after its first observation.
    rows = []
    for well, label, dose, counts in (
        ("A1", "A", 1e-6, (10, 160, 80, 40, 20)),
        ("A2", "A", 1e-6, (20, 320, 160, 80, 40)),
        ("B1", "", 0, (10, 20, 40, 80, 160)),
        ("P24", "", 0, (20, 40, 80, 160, 320)),
    ):
        rows.extend(("p1", well, "cells", label, dose, "M", t, value) for t, value in zip(TIMES, counts, strict=True))
    return rows


def _table(tmp_path):
    (tmp_path / "inference_samples").mkdir()
    (tmp_path / "inference_samples" / "A_generated.cif").write_text("data_fixture\n")
    (tmp_path / "thunor.json").write_text(json.dumps({
        "candidate_id": "A", "plate_id": "p1", "cell_line": "cells",
        "concentration_molar": 1e-6, "counts_file": "counts.tsv",
    }))
    path = tmp_path / "counts.tsv"
    _write(path, HEADERS, _rows())
    return path


@pytest.fixture
def table(tmp_path):
    return _table(tmp_path)


def _recommended(directory):
    choice, = screen_selection.plan(directory, "ligand", example="A", available={"thunor": True})
    return choice.recommended


def test_order_invariance_uses_numeric_time_for_every_selected_well(table):
    pytest.importorskip("thunor")
    assert _recommended(table.parent)
    original = PROVIDER.run(table.parent, "A")
    assert original["status"] == "reported"
    assert original["treated_median_doublings_per_hour"] == pytest.approx(-1 / 5)
    assert original["control_median_doublings_per_hour"] == pytest.approx(1 / 5)
    assert original["timepoints_per_well_range"] == [5, 5]

    # Put the first observation last and interleave the wells. Sorting text would put 12 before 2.
    _write(table, HEADERS, sorted(_rows(), key=lambda row: -row[6]))
    shuffled = PROVIDER.run(table.parent, "A")
    assert shuffled["status"] == "reported"
    for group in ("treated", "control"):
        assert shuffled[f"{group}_wells"] == shuffled[f"{group}_fitted_wells"] == 2
        key = f"{group}_median_doublings_per_hour"
        assert shuffled[key] == pytest.approx(original[key])
    saved = screen_decisions.evaluate("thunor", original, example="A")
    current, = screen_decisions.evaluate("thunor", shuffled, example="A")
    assert current["decision"] == saved[0]["decision"] == "pass"
    assert original["counts_sha256"] != shuffled["counts_sha256"]
    assert not screen_decisions.replay("thunor", shuffled, saved, example="A")


@pytest.mark.parametrize("well", ["Q1", "AA1", "A25"])
def test_preview_rejects_wells_outside_the_native_plate(table, well):
    assert _recommended(table.parent)
    rows = [(plate, well if name == "A1" else name, *values) for plate, name, *values in _rows()]
    _write(table, HEADERS, rows)
    assert not _recommended(table.parent)


@pytest.mark.parametrize("time", [2.0, 2.00000000001])
def test_preview_rejects_duplicate_times_at_native_microsecond_precision(table, time):
    assert _recommended(table.parent)
    rows = _rows()
    rows.append(("p1", "a01", "cells", "A", 1e-6, "M", time, 11))
    _write(table, HEADERS, rows)
    assert not _recommended(table.parent)


@pytest.mark.parametrize(("headers", "values"), [
    ("time.units", ("minutes",)),
    ("drug2", ("other",)),
    ("drug2 drug2.conc", ("other", "")),
])
def test_preview_rejects_contradictory_units_and_ambiguous_extra_treatment(table, headers, values):
    assert _recommended(table.parent)
    _write(table, f"{HEADERS} {headers}", [(*row, *values) for row in _rows()])
    assert not _recommended(table.parent)


def _run_with_changed_frame(table, monkeypatch, group, change):
    dip = pytest.importorskip("thunor.dip")
    native = dip.dip_rates
    modified = []

    def altered(*args, **kwargs):
        controls, treated = native(*args, **kwargs)
        frames = {"control": controls, "treated": treated}
        frame = frames[group]
        assert len(frame) == 2 and frame["dip_rate"].notna().all()
        other = frames["control" if group == "treated" else "treated"]
        frames[group] = change(frame.copy(), other)
        modified.append(group)
        return frames["control"], frames["treated"]

    monkeypatch.setattr(dip, "dip_rates", altered)
    report = PROVIDER.run(table.parent, "A")
    assert modified == [group]
    return report


@pytest.mark.parametrize("group", ["treated", "control"])
@pytest.mark.parametrize("damage", ["missing", "nan", "all_missing", "all_nan"])
def test_missing_rates_cannot_be_reported_as_complete(table, monkeypatch, group, damage):
    def drop_rates(frame, _other):
        if damage == "missing":
            return frame.iloc[1:]
        if damage == "all_missing":
            return frame.iloc[:0]
        if damage == "all_nan":
            frame["dip_rate"] = math.nan
        else:
            frame.iat[0, frame.columns.get_loc("dip_rate")] = math.nan
        return frame

    report = _run_with_changed_frame(table, monkeypatch, group, drop_rates)
    decisions = screen_decisions.evaluate("thunor", report, example="A")
    if damage.startswith("all_"):
        assert report["status"] == "untested"
        assert f"{group}_median_doublings_per_hour" not in report
        assert all(row["decision"] == "undecided" for row in decisions)
    else:
        assert report["status"] == "partial"
        assert report[f"{group}_wells"] == 2 and report[f"{group}_fitted_wells"] == 1
        expected = -1 / 5 if group == "treated" else 1 / 5
        assert report[f"{group}_median_doublings_per_hour"] == pytest.approx(expected)
        row, = decisions
        assert (row["decision"], row["basis"]) == ("undecided", "none")
        assert row["endpoint"] == "slower_than_matched_control"
        assert screen_decisions.replay("thunor", report, decisions, example="A") == decisions
        assert not screen_decisions.evaluate("thunor", {**report, "status": "reported"}, example="A")


@pytest.mark.parametrize("group", ["treated", "control"])
@pytest.mark.parametrize("damage", ["duplicate", "foreign", "other_group", "cell_line", "plate"])
def test_matching_counts_cannot_hide_misattributed_wells(table, monkeypatch, group, damage):
    def reassign(frame, other):
        if damage == "duplicate":
            return frame.iloc[[0, 0]]
        rows = frame.reset_index()
        if damage == "foreign":
            rows.at[0, "well_id"] = "p1__100"
        elif damage == "other_group":
            rows.at[0, "well_id"] = other.index.get_level_values("well_id")[0]
        else:
            rows.at[0, damage] = "other"
        return rows.set_index(list(frame.index.names))

    report = _run_with_changed_frame(table, monkeypatch, group, reassign)
    assert report["status"] == "untested"
    assert f"{group}_median_doublings_per_hour" not in report


def _comparison(table, treated_end):
    # Two points use the same native fit for both groups, allowing an exact tie.
    pytest.importorskip("thunor")
    rows = []
    for plate, well, line, label, dose, unit, time, _ in _rows():
        if time in TIMES[:2]:
            end = treated_end if label else 32
            rows.append((plate, well, line, label, dose, unit, time, 16 if time == TIMES[0] else end))
    _write(table, HEADERS, rows)
    report = PROVIDER.run(table.parent, "A")
    assert report["status"] == "reported" and report["two_timepoint_wells"] == 4
    checksum = hashlib.sha256(table.read_bytes()).hexdigest()
    assert report["counts_sha256"] == report["input_sha256"]["counts_file"] == checksum
    assert report["treated_median_doublings_per_hour"] == pytest.approx(math.log2(treated_end / 16) / 5)
    assert report["control_median_doublings_per_hour"] == pytest.approx(1 / 5)
    return report


@pytest.mark.parametrize(("end", "expected", "basis"), [
    (24, "pass", "approved"), (32, "undecided", "none"), (64, "fail", "approved"),
])
def test_complete_rates_compare_only_the_two_matched_medians(table, end, expected, basis):
    report = _comparison(table, end)
    saved = screen_decisions.evaluate("thunor", report, example="A")
    row, = saved
    assert (row["candidate_id"], row["endpoint"]) == ("A", "slower_than_matched_control")
    assert (row["decision"], row["basis"]) == (expected, basis)
    assert screen_decisions.replay("thunor", report, saved, example="A") == saved
    assert not screen_decisions.evaluate("thunor", report, example="B")
    assert not screen_decisions.replay("thunor", report, saved, example="B")
    assert not screen_decisions.replay("thunor", report, [{**row, "reason": "edited"}], example="A")


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    return _comparison(_table(tmp_path_factory.mktemp("thunor")), 16)


@pytest.mark.parametrize("changes", [
    {"method": "other"}, {"operation": "native_result_reader"}, {"tool_version": "0.3.2"},
    {"candidate_id": "B"}, {"example_id": "B"}, {"candidate_scope_unverified": True},
    {"manifest_sha256": "bad"}, {"counts_sha256": "a" * 64}, {"input_sha256": {}},
    {"plate_id": ""}, {"cell_line": None}, {"concentration_molar": True}, {"control_label": 0},
    {"treated_wells": 1}, {"control_fitted_wells": 1}, {"timepoints_per_well_range": [2, 3]},
    {"two_timepoint_wells": 3}, {"treated_timepoints": {"A1": 1, "A2": 2}},
    {"treated_timepoints": {"A1": 2, "B1": 2}, "treated_well_rates": {"A1": 0, "B1": 0}},
    {"control_well_rates": {"B1": 0.2, "A1": 0.2}},
    {"treated_well_rates": {"A1": False, "A2": 0}}, {"treated_well_rates": {"A1": math.nan, "A2": 0}},
    {"treated_well_rates": {"A1": 0.01, "A2": 0}}, {"control_median_doublings_per_hour": math.inf},
    {"treated_median_doublings_per_hour": False}, {"treated_median_doublings_per_hour": 0.01},
])
def test_inconsistent_measurements_cannot_decide_or_replay(verified, changes):
    saved = screen_decisions.evaluate("thunor", verified, example="A")
    assert saved[0]["decision"] == "pass"
    changed = {**verified, **changes}
    rows = screen_decisions.evaluate("thunor", changed, example="A")
    assert all((row["decision"], row["basis"]) == ("undecided", "none") for row in rows)
    assert not screen_decisions.replay("thunor", changed, saved, example="A")


@pytest.mark.parametrize("changes", [
    {"manifest_sha256": "b" * 64}, {"plate_id": "p2"}, {"cell_line": "other"},
    {"concentration_molar": 2e-6}, {"treated_well_rates": {"A1": -0.125, "A2": 0.125}},
    {"treated_well_rates": {"A1": 0.125, "A2": 0.125}, "treated_median_doublings_per_hour": 0.125},
])
def test_changed_condition_or_well_rates_invalidate_replay_even_with_same_outcome(verified, changes):
    saved = screen_decisions.evaluate("thunor", verified, example="A")
    changed = {**verified, **changes}
    current, = screen_decisions.evaluate("thunor", changed, example="A")
    assert current["decision"] == saved[0]["decision"] == "pass"
    assert not screen_decisions.replay("thunor", changed, saved, example="A")
