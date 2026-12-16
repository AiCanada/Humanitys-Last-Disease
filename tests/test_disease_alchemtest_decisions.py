"""AlchemTest review contracts. Temporary unit fixtures never count as benchmark evidence."""

from __future__ import annotations

import hashlib
import json
from copy import deepcopy
from dataclasses import replace

import pytest

from rfproteina.disease import alchemtest_review as review
from rfproteina.disease import screen_decisions, screen_inventory, screen_selection

KEY = "alchemlyb"
DELTA = "delta_g_final_minus_initial"


def _prepare(root, monkeypatch, delta=5.0, *, names=("ethanol",)):
    archive = {"revision": review.REVISION, "benchmarks": {}}
    rows = []
    for name in names:
        path = root / "inference_samples" / f"{name}_generated.cif"
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(f"data_{name}\n".encode())
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        stages = {"Coulomb": {DELTA: delta, "standard_error": 0.04},
                  "VDW": {DELTA: -0.5, "standard_error": 0.06}}
        ref = replace(review.REFERENCES[name], structure_sha256=digest, stages_sha256=review._digest(stages))
        monkeypatch.setitem(review.REFERENCES, name, ref)
        archive["benchmarks"][name] = {"inchikey": ref.inchikey, "structure_sha256": digest, "stages": stages}
        for stage, values in stages.items():
            rows.extend({"candidate_id": name, "endpoint": f"{stage} {k}", "value": v, "unit": "kcal/mol"}
                        for k, v in values.items())
    (root / review.ARCHIVE).write_text(json.dumps(archive))
    (root / screen_inventory.ATTACHMENT).write_text(json.dumps({KEY: rows}))
    return archive, rows


def _report(root, example=None):
    evidence = screen_inventory.Evidence(root, example, kind="ligand")
    return evidence.coverage(screen_inventory.BY_KEY[KEY], include_values=True)


def _recommended(root):
    choice, = screen_selection.plan(root, "ligand", available={KEY: True})
    return choice.recommended


@pytest.mark.parametrize(("delta", "expected"), [
    (4.799999999999999, "fail"), (4.8, "undecided"), (4.800000000000001, "pass"),
    (5, "pass"), (6.199999999999999, "pass"), (6.2, "undecided"), (6.200000000000001, "fail"),
])
def test_comparison_uses_both_stages_before_rounding(tmp_path, monkeypatch, delta, expected):
    _prepare(tmp_path, monkeypatch, delta)
    report = _report(tmp_path)
    assert report == _report(tmp_path, "ethanol") and _recommended(tmp_path)
    decisions = screen_decisions.evaluate(KEY, report)
    row, = decisions
    assert row["decision"] == expected and row["endpoint"] == review.ENDPOINT
    assert row["basis"] == ("none" if expected == "undecided" else "approved")
    assert "[-5.60, -4.40]" in row["reason"]
    if delta == 5:
        assert "[-4.60000, -4.40000]" in row["reason"]
    assert screen_decisions.replay(KEY, report, decisions, example="ethanol") == decisions
    assert not screen_decisions.replay(KEY, report, decisions, example="benzene")
    assert not screen_decisions.replay(KEY, report, [dict(row, reason="changed")])


def test_touch_does_not_hide_other_benchmark_or_depend_on_object_order(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, 4.8, names=("ethanol", "benzene"))
    report = _report(tmp_path)
    rows = screen_decisions.evaluate(KEY, report)
    assert [(r["candidate_id"], r["decision"]) for r in rows] == [("benzene", "fail"), ("ethanol", "undecided")]
    assert screen_decisions.replay(KEY, json.loads(json.dumps(report, sort_keys=True)), rows) == rows
    assert not screen_decisions.replay(KEY, report, rows, example="benzene")
    assert screen_decisions.evaluate(KEY, _report(tmp_path, "ethanol"), example="ethanol") == rows[1:]


def test_replay_requires_unique_recorded_evidence(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch)
    report = _report(tmp_path)
    rows = screen_decisions.evaluate(KEY, report)
    selection = {"selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
                 "candidate_decisions": {KEY: rows}}
    screen = {"method_selection": selection}
    assert screen_decisions.recorded(screen) == {KEY: rows}
    selection["prepared_measurements"] = {KEY: report}
    assert not screen_decisions.recorded(screen)
    del selection["prepared_measurements"], selection["recorded_evidence"]
    screen[KEY] = report
    assert not screen_decisions.recorded(screen)


@pytest.mark.parametrize("fault", [
    "revision", "identity", "structure", "missing_stage", "stage", "changed_pair", "duplicate_key",
    "missing_value", "duplicate_row", "string", "unit", "unexpected", "unknown_case", "absent_structure",
])
def test_invalid_benchmark_cannot_recommend_or_score(tmp_path, monkeypatch, fault):
    archive, rows = _prepare(tmp_path, monkeypatch)
    case = archive["benchmarks"]["ethanol"]
    path = tmp_path / "inference_samples" / "ethanol_generated.cif"
    if fault == "revision":
        archive["revision"] = "other"
    elif fault == "identity":
        case["inchikey"] = review.REFERENCES["benzene"].inchikey
    elif fault == "structure":
        path.write_bytes(b"data_changed\n")
    elif fault == "absent_structure":
        path.unlink()
    elif fault == "missing_stage":
        del case["stages"]["VDW"]
    elif fault in ("stage", "changed_pair"):
        case["stages"]["Coulomb"][DELTA] = 1.5
        if fault == "changed_pair":
            rows[0]["value"] = 1.5
    elif fault == "missing_value":
        rows.pop()
    elif fault == "duplicate_row":
        rows.append(rows[0])
    elif fault == "string":
        rows[0]["value"] = "5.0"
    elif fault == "unit":
        rows[0]["unit"] = "kJ/mol"
    elif fault == "unexpected":
        case["decision"] = "pass"
    elif fault == "unknown_case":
        archive["benchmarks"]["unknown"] = case
    raw = json.dumps(archive)
    if fault == "duplicate_key":
        raw = '{"revision": "other",' + raw[1:]
    (tmp_path / review.ARCHIVE).write_text(raw)
    (tmp_path / screen_inventory.ATTACHMENT).write_text(json.dumps({KEY: rows}))
    report = _report(tmp_path)
    assert "alchemtest" not in report
    assert not _recommended(tmp_path)
    assert all(r["decision"] == "undecided" for r in screen_decisions.evaluate(KEY, report))


def test_ordinary_readings_and_changed_history_do_not_inherit_check(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch)
    original = _report(tmp_path)
    rows = screen_decisions.evaluate(KEY, original)
    assert rows[0]["decision"] == "pass"
    for field, value in (("attached_observations", 3), ("sample_observations", False), ("omitted_observations", 1),
                         ("alchemtest", None), ("observations", []), ("export_blocker", "incomplete")):
        assert not screen_decisions.replay(KEY, {**original, field: value}, rows)
    edited = deepcopy(original)
    edited["alchemtest"]["ethanol"]["stages"]["VDW"]["standard_error"] = 0.05
    assert not screen_decisions.replay(KEY, edited, rows)
    (tmp_path / review.ARCHIVE).unlink()
    ordinary = _report(tmp_path)
    assert ordinary["observations"] == original["observations"] and _recommended(tmp_path)
    assert not screen_decisions.replay(KEY, ordinary, rows)
    assert all(r["decision"] == "undecided" for r in screen_decisions.evaluate(KEY, ordinary))
