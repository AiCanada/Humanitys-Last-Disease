"""Receipt-only tests for the separate Caco-2 readings. No model is run here."""

from __future__ import annotations

import json
from copy import deepcopy

import pytest

from rfproteina.disease import ligand_caco2 as model
from rfproteina.disease import mcp_api
from rfproteina.disease import screen_decisions as sd

KEY = model.METHOD_ID


def _report(scores=(-0.125, 0.0), name="A1"):
    cid = "smiles_sha256_" + "a" * 64
    compound, count = model._compound(cid, scores, None)
    return {
        **model._report("candidate_table"), "inputs": [{"candidate_id": name, "compound_id": cid}],
        "provider": {"release": model.RELEASE, "checkpoint_sha256": model.CHECKPOINT_SHA256,
                     "device": "cpu", "chemprop": "2.3.1", "rdkit": "2025.9.6", "torch": "2.14.1+cu132"},
        "status": compound["status"], "attempted": 1, "unique_compounds": 1, "unique_predicted": int(count > 0),
        "unique_complete": int(count == 2), "compounds": [compound],
    }


def _saved(report, rows):
    return {KEY: report, "method_selection": {
        "selected": [KEY], "attempted": [KEY], "candidate_decisions": {KEY: rows},
    }}


def test_negative_and_zero_remain_distinct_native_measurements_across_replay():
    report = _report()
    rows = sd.evaluate(KEY, report, example="A1")
    assert [(row["candidate_id"], row["endpoint"], row["decision"], row["basis"]) for row in rows] == [
        ("A1", "Caco2ER", "undecided", "none"), ("A1", "Caco2Papp", "undecided", "none"),
    ]
    assert [sd.display_reason(KEY, row) for row in rows] == [
        "Measurement only. Caco2ER native model score -0.125.",
        "Measurement only. Caco2Papp native model score 0.0.",
    ]
    assert not sd.evaluate(KEY, report, example="B1")
    saved = _saved(report, rows)
    assert sd.recorded(saved) == {KEY: rows}
    assert all("SHA-256" not in line for line in sd.format_lines(saved))
    visible = mcp_api._verdict(saved, include_record=True)
    for view in (visible, visible["record"]):
        assert sd.recorded(view) == {KEY: rows}
    forged = [dict(rows[0], decision="fail", basis="approved"), rows[1]]
    assert not sd.recorded(_saved(report, forged))


def test_shared_compound_and_partial_coverage_keep_missing_scores_unavailable():
    report = _report((0.55, "missing_provider_row"))
    report["inputs"].append(dict(report["inputs"][0], candidate_id="alias"))
    report["inputs"].append({"candidate_id": "unsupported", "blocker": "unsupported_caco2_structure"})
    report["attempted"] = 3
    rows = sd.evaluate(KEY, report)
    assert [row["candidate_id"] for row in rows] == ["A1", "A1", "alias", "alias"]
    assert all(row["decision"] == "undecided" for row in rows)
    for good, missing in (rows[:2], rows[2:]):
        assert "0.55" in good["reason"] and good["endpoint"] == "Caco2ER"
        assert "missing_provider_row" in missing["reason"] and missing["endpoint"] == "Caco2Papp"
    assert not sd.evaluate(KEY, report, example="A1")
    assert not sd.evaluate(KEY, _report(("invalid_provider_result", "invalid_provider_result")))


@pytest.mark.parametrize("blocker", ["caco2_checkpoint_invalid", "provider_timeout", "no_candidates"])
def test_global_failure_cannot_be_attached_to_a_single_missing_head(blocker):
    report = _report((0.55, "missing_provider_row"))
    report["compounds"][0]["heads"]["apparent_permeability"]["blocker"] = blocker
    assert not sd.evaluate(KEY, report)


@pytest.mark.parametrize(("section", "key", "value"), [
    ("report", "method", KEY), ("report", "scale", "ratio"), ("report", "scope", "standalone"),
    ("report", "corpus_provenance", {}), ("report", "attempted", True), ("report", "unique_predicted", 1.0),
    ("report", "unique_compounds", 2), ("report", "unique_complete", False), ("report", "status", "partial"),
    ("report", "candidate_scope_unverified", True), ("report", "unit", "cm/s"),
    ("report", "blocker", "provider_timeout"), ("provider", "device", "gpu"),
    ("provider", "chemprop", "2.1.0"), ("provider", "checkpoint_sha256", "0" * 64),
    ("provider", "release", "missing"), ("provider", "torch", None), ("provider", "rdkit", "bad"),
    ("compound", "method", "unknown"), ("compound", "compound_id", "smiles_sha256_" + "1" * 64),
    ("compound", "status", "partial"), ("heads", "extra", {}), ("head", "scale", "other"),
    ("head", "model_score", False), ("head", "model_score", float("nan")), ("head", "model_score", float("inf")),
    ("head", "blocker", "invalid_provider_result"), ("head", "endpoint", "Caco2Papp"), ("head", "unit", "cm/s"),
])
def test_inconsistent_receipts_cannot_supply_readings(section, key, value):
    report = _report()
    rows = sd.evaluate(KEY, report)
    compound = report["compounds"][0]
    parts = {"report": report, "provider": report["provider"], "compound": compound,
             "heads": compound["heads"], "head": compound["heads"]["efflux_ratio"]}
    parts[section][key] = value
    assert not sd.evaluate(KEY, report)
    assert not sd.recorded(_saved(report, rows))


def test_replay_detects_new_input_identity_or_a_change_to_either_score():
    report = _report()
    rows = sd.evaluate(KEY, report)
    changed = deepcopy(report)
    new_id = "smiles_sha256_" + "a" * 63 + "1"
    changed["inputs"][0]["compound_id"] = changed["compounds"][0]["compound_id"] = new_id
    for other in (changed, _report((-0.12500000001, 0.0)), _report((-0.125, -0.0))):
        assert sd.evaluate(KEY, other)
        assert not sd.replay(KEY, other, rows)
    for field in report["provider"]:
        other = deepcopy(report)
        del other["provider"][field]
        assert not sd.evaluate(KEY, other)


def test_run_scope_and_masked_candidates_cannot_be_misassigned():
    run = dict(_report(name="run_ligand"), scope="run_ligand")
    assert len(sd.evaluate(KEY, run)) == 2 and not sd.evaluate(KEY, run, example="run_ligand")
    assert not sd.evaluate(KEY, dict(_report(), scope="run_ligand"))
    name = "A" * 25
    report = _report(name=name)
    rows = sd.evaluate(KEY, report)
    assert len(rows) == 2
    projected = mcp_api._verdict(_saved(report, rows), include_record=True)
    assert name not in json.dumps(projected)
    for view in (projected, projected["record"]):
        assert "candidate_decisions" not in view["method_selection"]
