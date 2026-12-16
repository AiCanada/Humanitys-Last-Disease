"""Contract tests for the saved BayeshERG flag. Fixtures here do not count as observed predictions."""

from __future__ import annotations

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import bayesherg_review as review
from rfproteina.disease import ligand_safety, mcp_api, screen_decisions, screen_inventory, screen_selection

KEY = "bayesherg"


def _prepare(root, p=0.25, name="sample"):
    structure = root / "inference_samples" / f"{name}_generated.cif"
    structure.parent.mkdir(exist_ok=True)
    structure.write_bytes(b"data_example\n")
    values = {"herg_prob": p, "aleatoric": p * (1 - p), "epistemic": 0.0}
    result = {
        "source_sha256": ligand_safety._BAYESHERG_SOURCE_SHA256,
        "release": review._RELEASE,
        "model_weights_sha256": ligand_safety._BAYESHERG_WEIGHTS_SHA256,
        "samples_per_prediction": 30,
        "seeds": "upstream stochastic default",
        "reference_compounds": {name: "test reference"},
        "observations": {name: {"method": ligand_safety.BAYESHERG_METHOD, "herg_prob": p,
                                "uncertainty_variances": {"aleatoric": values["aleatoric"], "epistemic": 0.0}}},
    }
    archive = {"method": "bayesherg-live", "device": "CPU, CUDA hidden", "result": result}
    source = json.dumps(archive).encode()
    (root / review.ARCHIVE).write_bytes(source)
    rows = [
        {"candidate_id": name, "endpoint": k, "unit": "probability" if k == "herg_prob" else "probability_squared",
         "value": v, "source_sha256": hashlib.sha256(source).hexdigest(),
         "structure_sha256": hashlib.sha256(structure.read_bytes()).hexdigest()}
        for k, v in values.items()
    ]
    (root / screen_inventory.ATTACHMENT).write_text(json.dumps({KEY: rows}))
    return rows


def _report(root, example=None):
    evidence = screen_inventory.Evidence(root, example, kind="ligand")
    return evidence.coverage(screen_inventory.BY_KEY[KEY], include_values=True)


def _recommended(root):
    choice, = screen_selection.plan(root, "ligand", available={KEY: True})
    return choice.recommended


def _screen(report, decisions):
    return {"method_selection": {"selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
                                 "candidate_decisions": {KEY: decisions}}}


@pytest.mark.parametrize(("p", "expected"), [
    (0, "pass"), (0.49999999999999994, "pass"), (0.5, "undecided"), (0.5000000000000001, "fail"), (1, "fail"),
])
def test_saved_flag(tmp_path, p, expected):
    _prepare(tmp_path, p)
    report = _report(tmp_path)
    assert report == _report(tmp_path, "sample") and _recommended(tmp_path)
    decisions = screen_decisions.evaluate(KEY, report)
    decision, = decisions
    assert decision["decision"] == expected and decision["endpoint"] == "herg_model_flag"
    assert decision["basis"] == ("none" if expected == "undecided" else "approved")
    detail = screen_decisions.display_reason(KEY, decision)
    assert str(float(p)) in detail and "0.5" in detail and "aleatoric" in detail and "epistemic" in detail
    assert "SHA-256" not in detail
    assert screen_decisions.replay(KEY, report, decisions, example="sample") == decisions
    assert not screen_decisions.replay(KEY, report, decisions, example="other")
    assert not screen_decisions.replay(KEY, report, [dict(decision, reason="edited")])
    doc = _screen(report, decisions)
    assert screen_decisions.recorded(doc) == {KEY: decisions}
    doc["method_selection"]["prepared_measurements"] = {KEY: report}
    assert not screen_decisions.recorded(doc)
    del doc["method_selection"]["recorded_evidence"]
    assert not screen_decisions.from_screen(doc)


@pytest.mark.parametrize("fault", [
    "wrong_unit", "string", "boolean", "missing", "duplicate", "edited", "file_changed", "hash", "source",
    "archive_missing", "producer", "checkpoint", "draws", "reference", "variances", "duplicate_key", "endpoint",
])
def test_bad_source_or_attachment_stays_unscored(tmp_path, fault):
    rows = _prepare(tmp_path)
    path = tmp_path / review.ARCHIVE
    if fault == "wrong_unit":
        rows[0]["unit"] = "nM"
    elif fault == "string":
        rows[0]["value"] = "0.25"
    elif fault == "boolean":
        rows[-1]["value"] = False
    elif fault == "missing":
        rows.pop()
    elif fault == "duplicate":
        rows.append(rows[0])
    elif fault == "endpoint":
        rows[0]["endpoint"] = "blocker"
    elif fault == "edited":
        rows[0]["value"] = 0.75  # Same uncertainty sum, different model flag.
    elif fault == "file_changed":
        (tmp_path / "inference_samples" / "sample_generated.cif").write_bytes(b"data_changed\n")
    elif fault == "hash":
        rows[0]["structure_sha256"] = "f" * 64
    elif fault == "source":
        rows[0]["source_sha256"] = "0" * 64
    elif fault == "archive_missing":
        path.unlink()
    else:
        archive = json.loads(path.read_bytes())
        result = archive["result"]
        if fault == "producer":
            result["source_sha256"]["main.py"] = "0" * 64
        elif fault == "checkpoint":
            result["model_weights_sha256"] = "0" * 64
        elif fault == "draws":
            result["samples_per_prediction"] = 29
        elif fault == "reference":
            result["reference_compounds"] = {}
        elif fault == "variances":
            result["observations"]["sample"]["uncertainty_variances"]["epistemic"] = 0.2
            rows[2]["value"] = 0.2
        else:
            assert fault == "duplicate_key"
        source = json.dumps(archive)
        if fault == "duplicate_key":
            source = '{"method":"other",' + source[1:]
        path.write_bytes(source.encode())
        for row in rows:
            row["source_sha256"] = hashlib.sha256(source.encode()).hexdigest()
    (tmp_path / screen_inventory.ATTACHMENT).write_text(json.dumps({KEY: rows}))
    report = _report(tmp_path)
    assert report["export_blocker"] and not _recommended(tmp_path)
    assert all(d["decision"] == "undecided" for d in screen_decisions.evaluate(KEY, report))


def test_unverified_readings_and_stale_decisions(tmp_path):
    _prepare(tmp_path)
    report = _report(tmp_path)
    decisions = screen_decisions.evaluate(KEY, report)
    assert decisions[0]["decision"] == "pass"
    for change in ({"attached_observations": 2}, {"metric_cells": False}, {"omitted_observations": 1},
                   {"candidate_scope_unverified": True}, {"status": "failed"}, {"provider": {}},
                   {"structure_sha256": {"sample": "f" * 64}}, {"source_sha256": "0" * 64}, {"blocker": "invalid"}):
        altered = {**report, **change}
        assert not screen_decisions.replay(KEY, altered, decisions)
        assert not any(d["decision"] != "undecided" for d in screen_decisions.evaluate(KEY, altered))
    for value in (0.75, 0.26, None, False, float("nan"), float("inf"), -0.1, 1.5):
        altered = deepcopy(report)
        altered["observations"][0]["value"] = value
        assert not screen_decisions.replay(KEY, altered, decisions)
        assert not review.readings(altered, None)
    generic = {k: v for k, v in report.items()
               if k not in {"provider", "source_sha256", "structure_sha256", "review_sha256"}}
    assert screen_decisions.evaluate(KEY, generic)[0]["decision"] == "undecided"
    assert not screen_decisions.replay(KEY, generic, decisions)


def test_redacted_candidate_cannot_retain_decision(tmp_path):
    _prepare(tmp_path, name="A" * 60)
    report = _report(tmp_path)
    decisions = screen_decisions.evaluate(KEY, report)
    assert decisions[0]["decision"] == "pass"
    doc = _screen(report, decisions)
    assert screen_decisions.recorded(doc)
    assert not mcp_api._method_selection_view(doc["method_selection"], doc).get("candidate_decisions")
