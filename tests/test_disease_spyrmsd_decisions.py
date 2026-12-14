"""sPyRMSD decision replay from abstract report fields only."""

import json
from copy import deepcopy

import pytest

from rfproteina.disease import corpus_provenance, mcp_api, screen_decisions, spyrmsd_pose

METHOD = "spyrmsd"


def _report(value=2.0, *, name="first"):
    return {
        "method": METHOD, "endpoint": spyrmsd_pose.ENDPOINT, "unit": spyrmsd_pose.UNIT,
        "status": "reported", "scope": "generated_candidates", "attempted": 1, "measured": 1,
        "corpus_provenance": corpus_provenance.declare(METHOD, against=spyrmsd_pose.ENDPOINT),
        "provider": {
            "spyrmsd": "0.9.0", "backend": "rustworkx", "rdkit": "2025.03.1",
            "atom_selection": "heavy", "center": False, "minimize": False,
        },
        "samples": [{
            "candidate_id": name, "method": METHOD, "status": "reported", "rmsd_angstrom": value,
            "experimental_reference_id": "reference-1", "receptor_frame_id": "frame-1",
            "pose_sha256": "1" * 64, "reference_sha256": "2" * 64, "heavy_atoms": 12,
        }],
    }


def _no_binary(report, **kwargs):
    rows = screen_decisions.evaluate(METHOD, report, **kwargs)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize(("value", "expected"), [(0.0, "pass"), (2.0, "pass"), (2.000001, "fail")])
def test_published_boundary_is_inclusive_and_scoped(value, expected):
    report = _report(value)
    rows = screen_decisions.evaluate(METHOD, report, example="first")
    row, = rows
    assert row["candidate_id"] == "first" and row["basis"] == "published" and row["decision"] == expected
    assert screen_decisions.replay(METHOD, report, rows, example="first") == rows
    _no_binary(report, example="other")
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    report["samples"][0]["rmsd_angstrom"] = 3.0 if expected == "pass" else 1.0
    assert not screen_decisions.replay(METHOD, report, rows)


def test_controls_are_separate_and_duplicate_candidates_are_ambiguous():
    report = _report()
    second, = _report(3.0, name="second")["samples"]
    second.update(pose_sha256="3" * 64, reference_sha256="4" * 64, experimental_reference_id="reference-2")
    report["samples"].append(second)
    report.update(attempted=2, measured=2)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 2
    assert {r["candidate_id"]: r["decision"] for r in rows} == {"first": "pass", "second": "fail"}
    assert not screen_decisions.replay(METHOD, report, rows[:1])
    second["candidate_id"] = "first"
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)


def test_identical_bytes_and_incomplete_controls_cannot_supply_a_pass():
    report = _report(0.0)
    report["samples"][0]["pose_sha256"] = report["samples"][0]["reference_sha256"]
    row, = screen_decisions.evaluate(METHOD, report)
    assert row["decision"] == "undecided"
    report = _report()
    report["samples"].append({"candidate_id": "other", "method": METHOD, "status": "untested",
                              "blocker": "receptor_frame_mismatch"})
    report.update(attempted=2, status="partial")
    decision, = screen_decisions.evaluate(METHOD, report)
    assert decision["candidate_id"] == "first" and decision["decision"] == "pass"
    report["samples"][1]["rmsd_angstrom"] = 1
    _no_binary(report)


@pytest.mark.parametrize(("part", "field", "value"), [
    ("report", "method", "other"), ("report", "endpoint", "other"), ("report", "unit", "nm"),
    ("report", "scope", "standalone_controls"), ("report", "scope", None), ("report", "status", "partial"),
    ("report", "candidate_scope_unverified", True), ("report", "attempted", True), ("report", "attempted", 2),
    ("report", "measured", 0), ("report", "measured", True), ("report", "corpus_provenance", None),
    ("report", "corpus_provenance", {}), ("report", "provider", None), ("report", "samples", [None]),
    ("provider", "spyrmsd", "0.8.0"), ("provider", "rdkit", None), ("provider", "backend", None),
    ("provider", "atom_selection", "all"), ("provider", "center", True), ("provider", "minimize", True),
    ("provider", "center", 0), ("provider", "minimize", None),
    ("sample", "status", "untested"), ("sample", "method", "other"), ("sample", "candidate_id", None),
    ("sample", "candidate_id", "invalid/id"), ("sample", "blocker", "unavailable"),
    ("sample", "experimental_reference_id", None), ("sample", "experimental_reference_id", "unknown"),
    ("sample", "receptor_frame_id", "unspecified"), ("sample", "receptor_frame_id", "invalid/id"),
    ("sample", "pose_sha256", None), ("sample", "pose_sha256", "x" * 64),
    ("sample", "reference_sha256", "2" * 63), ("sample", "reference_sha256", None),
    ("sample", "heavy_atoms", True), ("sample", "heavy_atoms", 0), ("sample", "heavy_atoms", 257),
    ("sample", "rmsd_angstrom", True), ("sample", "rmsd_angstrom", "2.0"), ("sample", "rmsd_angstrom", -1.0),
    ("sample", "rmsd_angstrom", float("nan")), ("sample", "rmsd_angstrom", float("inf")),
])
def test_incomplete_or_inconsistent_control_cannot_decide_or_replay(part, field, value):
    report = _report()
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "pass"
    target = {"report": report, "provider": report["provider"], "sample": report["samples"][0]}[part]
    if value is None:
        del target[field]
    else:
        target[field] = value
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)


@pytest.mark.parametrize("masked", [False, True])
def test_public_replay_requires_the_candidate_to_survive_redaction(masked):
    name = "A" * 10 if masked else "first"
    report = _report(name=name)
    rows = screen_decisions.evaluate(METHOD, report, example=name)
    assert len(rows) == 1 and rows[0]["decision"] == "pass"
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": name,
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }
    original = deepcopy(selection)
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    assert selection == original
    for view in (public, public["record"]):
        if masked:
            assert name not in json.dumps(view)
            assert METHOD not in view["method_selection"].get("candidate_decisions", {})
            assert not screen_decisions.recorded(view)
        else:
            assert screen_decisions.recorded(view) == {METHOD: rows}
