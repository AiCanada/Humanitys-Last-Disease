"""Measurement-only clash display and replay from synthetic saved dictionaries."""

from copy import deepcopy

import pytest

from rfproteina.disease import generation_screen_results, screen_board, screen_decisions

METHOD = "clashes"
OVERALL = "frac_atoms_clashing_1p5A"
CATEGORY = "frac_atoms_clashing_intra_residue_polymer_1p5A"
OTHER = "frac_atoms_clashing_inter_residue_polymer_ligand_1p5A"


def _report(*samples):
    measured = sum("blocker" not in row for row in samples)
    return {
        "method": METHOD, "attempted": len(samples), "measured": measured, "samples": list(samples),
        "status": "reported" if measured == len(samples) else "partial" if measured else "untested",
    }


def _saved(report, rows):
    return {
        "samples": [{"example_id": row["example_id"]} for row in report["samples"]],
        "method_selection": {
            "mode": "recommended", "selected": [METHOD], "attempted": [METHOD], "skipped": {},
            "structure_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
        },
    }


def _no_binary(report):
    rows = screen_decisions.evaluate(METHOD, report)
    assert all(r["decision"] == "undecided" and r["basis"] == "none" for r in rows)


@pytest.mark.parametrize("value", [0.0, 1e-14, 0.123456789012345, 1.0])
def test_overall_fraction_is_measurement_only_and_retains_the_archived_decision(value):
    report = _report({"example_id": "first", OVERALL: value})
    archived = [{"candidate_id": "first", "decision": "undecided", "basis": "none", "reason": "Needs criteria"}]
    assert screen_decisions.clash_fractions(report) == {"first": value}
    assert screen_decisions.evaluate(METHOD, report, example="first") == archived
    assert screen_decisions.replay(METHOD, report, archived) == archived
    assert not screen_decisions.replay(METHOD, report, archived, example="other")
    screen = _saved(report, archived)
    original = deepcopy(screen)
    board = screen_board.catalogue_snapshot_html(screen, "first")
    lines = "\n".join(screen_decisions.format_lines(screen))
    reading, = [row for row in generation_screen_results.screen_readings(screen, None)
                if row.method == "Candidate verdict / clashes"]
    for text in (board, lines, " ".join(reading.details)):
        assert "Measurement only" in text and str(value) in text
    assert screen == original and screen_decisions.recorded(screen) == {METHOD: archived}


@pytest.mark.parametrize("verdict", ["pass", "fail"])
def test_forged_binary_decisions_are_never_replayed(verdict):
    report = _report({"example_id": "first", OVERALL: 0.0 if verdict == "pass" else 0.2})
    forged = [{"candidate_id": "first", "decision": verdict, "basis": "approved", "reason": "Needs criteria"}]
    assert not screen_decisions.replay(METHOD, report, forged)
    screen = _saved(report, forged)
    assert not screen_decisions.recorded(screen)
    assert "data-candidate-decisions" not in screen_board.catalogue_snapshot_html(screen)
    assert not screen_decisions.format_lines(screen)


@pytest.mark.parametrize("fields", [
    {}, {CATEGORY: 0.0}, {"frac_atoms_clashing_2p0A": 0.0}, {OVERALL: None}, {OVERALL: False},
    {OVERALL: "0.0"}, {OVERALL: float("nan")}, {OVERALL: float("inf")}, {OVERALL: -0.01}, {OVERALL: 1.01},
    {OVERALL: 0.125, CATEGORY: 0.126}, {OVERALL: 0.125, CATEGORY: True}, {OVERALL: 0.125, CATEGORY: -0.1},
    {OVERALL: 0.125, CATEGORY: float("nan")}, {OVERALL: 0.125, OTHER: "0.1"},
    {OVERALL: 0.125, "example_id": ""}, {OVERALL: 0.125, "candidate_id": "other"},
    {OVERALL: 0.125, "method": "other"}, {OVERALL: 0.125, "candidate_scope_unverified": True},
])
def test_missing_or_invalid_values_and_attribution_do_not_supply_a_measurement(fields):
    report = _report({"example_id": "first", **fields})
    assert not screen_decisions.clash_fractions(report)
    _no_binary(report)


@pytest.mark.parametrize("damage", [
    {"method": "other"}, {"candidate_scope_unverified": True}, {"candidate_id": "other"},
    {"attempted": True}, {"attempted": 2}, {"measured": True}, {"measured": 0},
    {"status": "partial"}, {"status": "untested"}, {"blocker": "missing"},
])
def test_inconsistent_envelopes_cannot_certify_a_measurement(damage):
    report = {**_report({"example_id": "first", OVERALL: 0.1}), **damage}
    assert not screen_decisions.clash_fractions(report)
    _no_binary(report)


def test_a_partial_record_keeps_good_rows_without_summing_categories_or_using_blocked_values():
    report = _report(
        {"example_id": "first", OVERALL: 0.2, CATEGORY: 0.2, OTHER: 0.1},
        {"example_id": "missing", "blocker": "required_structure_or_measurement_unavailable"},
        {"example_id": "last", OVERALL: 0.0},
    )
    assert screen_decisions.clash_fractions(report) == {"first": 0.2, "last": 0.0}
    _no_binary(report)


def test_all_categories_together_must_account_for_the_overall_fraction():
    sample = {
        "example_id": "first", OVERALL: 0.2, CATEGORY: 0.1, OTHER: 0.05,
        "frac_atoms_clashing_intra_residue_ligand_1p5A": 0.0,
        "frac_atoms_clashing_inter_residue_polymer_polymer_1p5A": 0.0,
        "frac_atoms_clashing_inter_residue_ligand_ligand_1p5A": 0.0,
    }
    assert not screen_decisions.clash_fractions(_report(sample))
    sample[OTHER] = 0.15
    assert screen_decisions.clash_fractions(_report(sample)) == {"first": 0.2}


def test_duplicate_ids_are_omitted_without_suppressing_a_separate_candidate():
    report = _report(
        {"example_id": "duplicate", OVERALL: 0.0},
        {"example_id": "duplicate", OVERALL: 0.1},
        {"example_id": "unique", OVERALL: 0.25},
    )
    assert screen_decisions.clash_fractions(report) == {"unique": 0.25}
    _no_binary(report)
