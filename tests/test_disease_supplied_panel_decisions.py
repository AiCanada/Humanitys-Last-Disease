"""Synthetic panel table fixtures for the existing reader and saved decision paths."""

import csv
from copy import deepcopy

import pytest

from rfproteina.disease import screen_assays, screen_decisions, screen_selection

METHOD = "toxicology_table"
IDENTITY = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
OTHER = "AAAAAAAAAAAAAA-BBBBBBBBBB-C"


def _reading(value, assay="a", *, unit="nM", source="study", endpoint="IC50", identity=IDENTITY):
    return ("herg", value, unit, endpoint, assay, source, identity)


def _panel(directory, *rows, nomination="candidate_table"):
    if nomination == "run_ligand":
        (directory / "ligand_smiles.txt").write_text("CCO\n")
    elif nomination is not None:
        table = "candidate_id\tsmiles\nsample\tCCO\n"
        if nomination == "multiple":
            table += "second\tCCO\n"
        (directory / "ligand_candidates.tsv").write_text(table)
    with (directory / "toxicology.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow((
            "protein", "standard_value", "standard_units", "standard_type", "assay_id", "source", "inchikey",
        ))
        writer.writerows(rows)
    return screen_assays.supplied_panel(directory)


def _no_binary(report):
    rows = screen_decisions.evaluate(METHOD, report)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize(("nomination", "name"), [("candidate_table", "sample"), ("run_ligand", "run_ligand")])
@pytest.mark.parametrize(("value", "expected"), [(120, "fail"), (20000, "pass"), (10000, "fail"), (">10000", "pass")])
def test_single_attributed_reading_stays_run_level(tmp_path, nomination, name, value, expected):
    report = _panel(tmp_path, _reading(value), nomination=nomination)
    assert report["status"] == "reported" and report["attributed_assays"] is True
    assert report["candidate_id"] == name
    rows = screen_decisions.evaluate(METHOD, report)
    row, = rows
    assert row["candidate_id"] == name and row["endpoint"].startswith("herg")
    assert row["basis"] == "program" and row["decision"] == expected
    assert screen_decisions.replay(METHOD, report, rows) == rows
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert choice.recommended
    for example in (name, "other"):
        scoped, = screen_selection.plan(tmp_path, "ligand", example=example, available={METHOD: True})
        assert not scoped.applicable and not scoped.recommended
        assert not screen_decisions.evaluate(METHOD, report, example=example)
        assert not screen_decisions.replay(METHOD, report, rows, example=example)


def test_separate_assays_do_not_acquire_an_axis_summary_decision(tmp_path):
    report = _panel(tmp_path, _reading(120), _reading(240), _reading(20000, "b"))
    assert report["measured_axes"] == 1
    assert len(report["axes"]["herg"]["opinions"]) == 2
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == len({r["endpoint"] for r in rows}) == 2
    assert all(r["endpoint"].startswith("herg") and r["candidate_id"] == "sample" for r in rows)
    assert {(r["decision"], r["basis"]) for r in rows} == {("pass", "program"), ("fail", "program")}
    assert screen_decisions.replay(METHOD, report, rows) == rows
    assert not screen_decisions.replay(METHOD, report, rows[:1])


@pytest.mark.parametrize("readings", [
    [_reading(-1)], [_reading(">=10000")], [_reading("inconclusive")], [_reading(120, unit="uM")],
    [_reading(120, source="")], [_reading(120, endpoint="")], [_reading(120, identity="")],
    [_reading(120, identity=OTHER)], [_reading(120), _reading(20000, "b", identity=OTHER)],
])
def test_blocked_or_unattributed_readings_have_no_program_decision(tmp_path, readings):
    _no_binary(_panel(tmp_path, *readings))


@pytest.mark.parametrize("nomination", [None, "multiple"])
def test_imported_table_alone_cannot_choose_a_nomination(tmp_path, nomination):
    _no_binary(_panel(tmp_path, _reading(120), nomination=nomination))


@pytest.mark.parametrize(("field", "invalid"), [
    ("state", "clear"), ("threshold", 1), ("threshold_source", "foreign"), ("units", "uM"),
    ("blocker", "reading_not_nm"), ("measurement", -1), ("assay_source", None), ("endpoint", None),
])
def test_changed_or_incomplete_reading_cannot_replay(tmp_path, field, invalid):
    report = _panel(tmp_path, _reading(120))
    original = screen_decisions.evaluate(METHOD, report)
    assert len(original) == 1 and original[0]["decision"] == "fail"
    edited = deepcopy(report)
    reading = edited["axes"]["herg"]
    if invalid is None:
        del reading[field]
    else:
        reading[field] = invalid
    _no_binary(edited)
    assert not screen_decisions.replay(METHOD, edited, original)


@pytest.mark.parametrize("damage", [
    {"candidate_id": "other"}, {"candidate_scope_unverified": True}, {"status": "untested"},
    {"attributed_assays": False}, {"method": "other"},
])
def test_unverified_run_receipts_cannot_replay(tmp_path, damage):
    report = _panel(tmp_path, _reading(20000), nomination="run_ligand")
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "pass"
    altered = {**report, **damage}
    _no_binary(altered)
    assert not screen_decisions.replay(METHOD, altered, rows)


def test_saved_cli_requires_a_matching_prepared_receipt_and_the_original_candidate(tmp_path):
    report = _panel(tmp_path, _reading(120))
    decisions = screen_decisions.evaluate(METHOD, report)
    assert len(decisions) == 1 and decisions[0]["candidate_id"] == "sample"
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: decisions},
    }
    saved = {"method_selection": selection}
    assert screen_decisions.recorded(saved) == {METHOD: decisions}
    decisions[0]["candidate_id"] = "other"
    assert not screen_decisions.recorded(saved)
    decisions[0]["candidate_id"] = "sample"
    del report["candidate_id"]
    assert not screen_decisions.recorded(saved)
    _no_binary(report)


def test_retained_negative_number_is_not_a_measured_axis(tmp_path):
    report = _panel(tmp_path, _reading(-1))
    assert report["axes"]["herg"]["blocker"] == "reading_not_nm"
    assert report["status"] == "untested" and report["measured_axes"] == 0
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert not choice.applicable and not choice.recommended
    mixed = _panel(tmp_path, _reading(1), _reading(-1, "b"))
    assert mixed["status"] == "partial"
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert not choice.recommended
    _no_binary(mixed)


def test_public_panel_replays_without_exposing_compound_key(tmp_path):
    from rfproteina.disease import mcp_api, screen_panel

    report = _panel(tmp_path, _reading(120), _reading(">10000", "b"))
    original = deepcopy(report)
    rows = screen_decisions.evaluate(METHOD, report)
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    view = mcp_api._method_selection_view(selection, {"method_selection": selection})
    projected = view["prepared_measurements"][METHOD]
    assert report == original and IDENTITY not in str(view)
    assert projected == screen_panel._redact_fresh_assay(METHOD, report)
    assert screen_decisions.recorded({"method_selection": view}) == {METHOD: rows}
    projected["axes"]["herg"]["opinions"][0]["inchikey_sha256"] = "0" * 64
    assert not screen_decisions.recorded({"method_selection": view})


def test_digest_alone_does_not_validate_contradictory_panel(tmp_path):
    from rfproteina.disease import toxicology

    report = _panel(tmp_path, _reading(120), _reading(">10000", "b"))
    report["axes"]["herg"]["opinions"][1]["qualifier"] = ">="
    report["panel_sha256"] = toxicology.panel_digest(report["scope"], report["candidate_id"], report["axes"])
    assert screen_decisions.evaluate(METHOD, report) == []


def test_anonymous_table_cannot_become_a_candidate_measurement(tmp_path):
    _panel(tmp_path, _reading(120))
    with pytest.raises(ValueError, match="whole run"):
        screen_assays.measure(tmp_path, METHOD, "sample")
