"""Numerical and saved-receipt contracts. Public archived controls are checked separately."""

from __future__ import annotations

import hashlib
import math
import statistics
from copy import deepcopy

import pytest

from rfproteina.disease import mcp_api, openfe_results, screen_decisions


def _digest(value):
    return hashlib.sha256(value.encode()).hexdigest()


def _report(complex_values=(1.0, 3.0), solvent_values=(0.0, 2.0), candidate="second"):
    legs = {}
    for phase, readings in (("complex", complex_values), ("solvent", solvent_values)):
        rows = [
            {"repeat_id": str(i), "unit_id": f"unit-{phase}-{i}", "source_unit": f"source-{phase}-{i}",
             "result_sha256": _digest(f"result-{phase}-{i}"), "estimate": v, "mbar_uncertainty": 0.1,
             "failed_attempts_for_unit": 0} for i, v in enumerate(readings)
        ]
        legs[phase] = {
            "mean": statistics.mean(readings), "context_sha256": _digest(phase), "repeats": rows,
            "sample_sd": statistics.stdev(readings) if len(readings) > 1 else None,
        }
    spreads = [leg["sample_sd"] for leg in legs.values()]
    return {
        "method": "openfe", "status": "reported", "candidate_id": candidate,
        "result": {
            "method": "openfe_completed_rbfe", "edge": {"ligand_a": "first", "ligand_b": candidate},
            "units": "kcal/mol", "ddg_b_minus_a": legs["complex"]["mean"] - legs["solvent"]["mean"],
            "uncertainty": None if None in spreads else math.hypot(*spreads),
            "uncertainty_basis": "quadrature of per-leg sample SDs across independent repeats", "legs": legs,
        },
    }


@pytest.mark.parametrize(("left", "right", "counts", "verdict"), [
    ((0.01, 0.02), (-1.0, 0.0), (0, 4, 0), "pass"),
    ((-3.0, -2.0), (-1.0, 0.0), (4, 0, 0), "pass"),
    ((1.0, 3.0), (0.0, 2.0), (1, 3, 0), "fail"),  # Matching ID pairs alone would pass.
    ((2.0, -1.0), (0.0, 1.0), (2, 2, 0), "fail"),
    ((-0.1, 0.0, 0.1), (0.0, 1.0), (4, 1, 1), "undecided"),
    ((0.0, -0.0), (0.0, 0.0), (0, 0, 4), "undecided"),
    ((0.0,), (1.0, 2.0), (2, 0, 0), "undecided"),
    ((-1.0, 2.0), (0.0,), (1, 1, 0), "undecided"),
    ((0.0001, 0.0002), (0.0, 0.0), (0, 4, 0), "pass"),
])
def test_all_cross_leg_signs(left, right, counts, verdict):
    report = _report(left, right)
    initial = deepcopy(report)
    assert openfe_results.repeat_counts(report["result"]) == counts
    rows = screen_decisions.evaluate("openfe", report)
    row, = rows
    assert row["decision"] == verdict and row["endpoint"] == "openfe_repeat_direction"
    assert row["basis"] == ("none" if verdict == "undecided" else "approved")
    detail = screen_decisions.display_reason("openfe", row)
    assert f"{counts[0]} negative, {counts[1]} positive, {counts[2]} tied" in detail
    assert "uncertainty" in detail and "Input SHA" not in detail
    assert screen_decisions.replay("openfe", report, rows, example="second") == rows
    assert not screen_decisions.replay("openfe", report, rows, example="other")
    assert report == initial


@pytest.mark.parametrize(("path", "value"), [
    (("method",), "pmx"), (("status",), "partial"), (("candidate_id",), "unknown"), (("blocker",), "invalid"),
    (("result", "edge", "ligand_a"), "second"), (("result", "edge", "ligand_a"), ["invalid"]),
    (("result", "method"), "other"), (("result", "units"), "kJ/mol"), (("result", "ddg_b_minus_a"), True),
    (("result", "uncertainty"), None), (("result", "uncertainty_basis"), "standard error"),
    (("result", "legs", "complex", "repeats"), []), (("result", "legs", "solvent"), None),
    (("result", "legs", "complex", "sample_sd"), -1), (("result", "legs", "complex", "mean"), 2.5),
    (("result", "legs", "complex", "context_sha256"), "invalid"),
    (("result", "legs", "complex", "repeats", 0, "estimate"), True),
    (("result", "legs", "complex", "repeats", 0, "estimate"), float("nan")),
    (("result", "legs", "complex", "repeats", 0, "estimate"), float("inf")),
    (("result", "legs", "complex", "repeats", 0, "estimate"), 1.00001),
    (("result", "legs", "complex", "repeats", 0, "mbar_uncertainty"), -1.0),
    (("result", "legs", "complex", "repeats", 0, "result_sha256"), None),
    (("result", "legs", "complex", "repeats", 0, "repeat_id"), "1"),
    (("result", "legs", "complex", "repeats", 0, "unit_id"), "unit-solvent-1"),
    (("result", "legs", "complex", "repeats", 0, "source_unit"), "source-solvent-1"),
    (("result", "legs", "complex", "repeats", 0, "failed_attempts_for_unit"), False),
])
def test_unverified_repeats_cannot_decide(path, value):
    report = _report()
    original = screen_decisions.evaluate("openfe", report)
    assert original[0]["decision"] == "fail"
    at = report
    for name in path[:-1]:
        at = at[name]
    at[path[-1]] = value
    assert not screen_decisions.replay("openfe", report, original)
    assert all(r["decision"] == "undecided" for r in screen_decisions.evaluate("openfe", report))


def _screen(report):
    return {"method_selection": {
        "selected": ["openfe"], "attempted": ["openfe"], "prepared_measurements": {"openfe": report},
        "candidate_decisions": {"openfe": screen_decisions.evaluate("openfe", report)},
    }}


def test_replay_binds_the_original_edge_and_every_repeat():
    report = _report()
    doc = _screen(report)
    selection = doc["method_selection"]
    assert screen_decisions.recorded(doc) == selection["candidate_decisions"]
    assert mcp_api._method_selection_view(selection, doc)["candidate_decisions"] == selection["candidate_decisions"]
    for change in ("hash", "source", "edge", "label", "duplicate_slot", "no_prior_decision"):
        edited = deepcopy(doc)
        saved = edited["method_selection"]
        result = saved["prepared_measurements"]["openfe"]["result"]
        repeat = result["legs"]["complex"]["repeats"][0]
        if change == "hash":
            repeat["result_sha256"] = _digest("other")
        elif change == "source":
            repeat["source_unit"] = "different"
        elif change == "edge":
            result["edge"]["ligand_a"] = "other"
        elif change == "label":
            saved["candidate_decisions"]["openfe"][0]["decision"] = "pass"
        elif change == "duplicate_slot":
            saved["recorded_evidence"] = saved["prepared_measurements"]
        else:
            del saved["candidate_decisions"]
        assert not screen_decisions.recorded(edited)
        assert not mcp_api._method_selection_view(saved, edited).get("candidate_decisions")


def test_redaction_cannot_retain_an_unverifiable_label():
    doc = _screen(_report(candidate="A" * 60))
    assert screen_decisions.recorded(doc)["openfe"][0]["decision"] == "fail"
    assert not mcp_api._method_selection_view(doc["method_selection"], doc).get("candidate_decisions")
