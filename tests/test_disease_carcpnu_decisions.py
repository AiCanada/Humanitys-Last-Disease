"""Archived CarcPNU receipt checks using synthetic fields only."""

from copy import deepcopy

import pytest

from rfproteina.disease import catalogue_history, local_screen_readings, local_screens, mcp_api, screen_decisions

METHOD = "carcpnu"
PROVIDER = local_screens.BY_KEY[METHOD]
ORGANS = ("liver", "lung", "stomach", "breast")
SEEDS = ("42", "43", "44", "45", "46")


def _report(graphs=(0.25,) * 5, fingerprint=0.5):
    seed_scores = {}
    for seed, graph in zip(SEEDS, graphs, strict=True):
        row = {}
        for organ in ORGANS:
            row[f"{organ}_graph"] = graph
            row[f"{organ}_score"] = 0.25 * graph + 0.75 * fingerprint
        seed_scores[seed] = row
    values = {"seed_scores": seed_scores}
    for organ in ORGANS:
        values[f"{organ}_fingerprint"] = fingerprint
        values[f"{organ}_graph"] = sum(graphs) / len(SEEDS)
        values[f"{organ}_score"] = 0.25 * values[f"{organ}_graph"] + 0.75 * fingerprint
    return {
        "method": METHOD, "model": PROVIDER.model, "revision": PROVIDER.revision, "operation": PROVIDER.operation,
        "assets_sha256": "1" * 64, "manifest_sha256": "2" * 64, "attempted": 1, "reported": 1,
        "status": "reported", "candidate_id": "first",
        "samples": [{"candidate_id": "first", "method": METHOD, "status": "reported", "values": values}],
    }


@pytest.mark.parametrize(("graph", "expected"), [(0.25, "pass"), (0.75, "fail")])
def test_every_organ_and_seed_has_its_own_published_decision(graph, expected):
    report = _report((graph,) * 5)
    assert local_screen_readings.valid_record(METHOD, report)
    rows = screen_decisions.evaluate(METHOD, report, example="first")
    assert len(rows) == 20
    assert {r["endpoint"] for r in rows} == {f"{organ} seed {seed}" for organ in ORGANS for seed in SEEDS}
    assert all(r["candidate_id"] == "first" and r["basis"] == "published" and r["decision"] == expected for r in rows)
    assert screen_decisions.replay(METHOD, report, rows, example="first") == rows
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    assert not screen_decisions.replay(METHOD, report, rows[:-1])
    changed = deepcopy(rows)
    changed[0]["decision"] = "pass" if expected == "fail" else "fail"
    assert not screen_decisions.replay(METHOD, report, changed)


@pytest.mark.parametrize(("score", "expected"), [(0.449999, "pass"), (0.45, "fail"), (0.450001, "fail")])
def test_operating_point_includes_equality(score, expected):
    report = _report((score,) * 5, fingerprint=score)
    values = report["samples"][0]["values"]
    assert all(row["liver_score"] == score for row in values["seed_scores"].values())
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 20 and all(row["decision"] == expected for row in rows)


def test_disagreement_survives_history_and_both_saved_cli_views(tmp_path, monkeypatch):
    report = _report((0.25, 0.75, 0.25, 0.75, 0.25))
    values = report["samples"][0]["values"]
    values["lung_fingerprint"] = 0.75
    for row in values["seed_scores"].values():
        row["lung_score"] = 0.25 * row["lung_graph"] + 0.75 * values["lung_fingerprint"]
    values["lung_score"] = 0.25 * values["lung_graph"] + 0.75 * values["lung_fingerprint"]
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 20
    assert {r["endpoint"]: r["decision"] for r in rows} == {
        f"{organ} seed {seed}": "fail" if organ == "lung" or seed in ("43", "45") else "pass"
        for organ in ORGANS for seed in SEEDS
    }
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "inference_samples").mkdir()
    scope = "a" * 24
    outcome = {"id": METHOD, "status": "reported", "measurement": report, "candidate_decisions": rows}
    catalogue_history.save(tmp_path, scope, [outcome])
    saved, = catalogue_history.latest(tmp_path, scope)
    args = {"directory": str(tmp_path), "candidate_id": scope}
    history, = mcp_api.call_tool("read_screening_history", args)["results"]
    for result in (saved, history):
        assert result["candidate_decisions"] == rows
        assert result["measurement"]["samples"][0]["values"] == values
    choice = {
        "mode": "explicit", "selected": [METHOD], "attempted": [METHOD], "skipped": {}, "candidate_id": "first",
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }
    public = mcp_api._verdict({"method_selection": choice}, include_record=True)
    for view in (public, public["record"]):
        assert screen_decisions.recorded(view) == {METHOD: rows}
        assert view["method_selection"]["prepared_measurements"][METHOD]["samples"][0]["values"] == values


def test_average_only_receipts_remain_readable_without_seed_verdicts(tmp_path):
    report = _report()
    original = screen_decisions.evaluate(METHOD, report)
    values = report["samples"][0]["values"]
    del values["seed_scores"]
    assert len(values) == 12 and set(values) == set(PROVIDER.fields)
    assert local_screen_readings.valid_record(METHOD, report)
    row, = screen_decisions.evaluate(METHOD, report)
    assert row["decision"] == "undecided" and row["basis"] == "none"
    assert not screen_decisions.replay(METHOD, report, original)
    outcome = {"id": METHOD, "status": "reported", "measurement": report, "candidate_decisions": original}
    catalogue_history.save(tmp_path, "b" * 24, [outcome])
    saved, = catalogue_history.latest(tmp_path, "b" * 24)
    assert saved["measurement"]["samples"][0]["values"] == values
    assert "candidate_decisions" not in saved


@pytest.mark.parametrize(("section", "field", "value"), [
    ("values", "seed_scores", []), ("values", "extra", 0.25),
    ("values", "liver_score", 0.75), ("values", "stomach_graph", 0.75),
    ("values", "lung_fingerprint", 0.25), ("values", "breast_fingerprint", None),
    ("seeds", "42", None), ("seeds", "42", []), ("seeds", "47", {}),
    ("seed", "liver_score", None), ("seed", "lung_graph", None), ("seed", "unknown", 0.25),
    ("seed", "lung_score", 0.25), ("seed", "breast_graph", True), ("seed", "stomach_graph", "0.25"),
    ("seed", "liver_graph", -1), ("seed", "lung_score", 2), ("seed", "breast_score", float("nan")),
    ("seed", "lung_graph", float("inf")), ("seed", "liver_score", {}),
])
def test_inconsistent_seed_records_cannot_decide_or_replay(section, field, value):
    report = _report()
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 20
    values = report["samples"][0]["values"]
    seeds = values["seed_scores"]
    target = {"values": values, "seeds": seeds, "seed": seeds["43"]}[section]
    if value is None:
        del target[field]
    else:
        target[field] = value
    assert not local_screen_readings.valid_record(METHOD, report)
    assert not screen_decisions.evaluate(METHOD, report)
    assert not screen_decisions.replay(METHOD, report, rows)


def test_correct_average_cannot_certify_misassigned_seed_scores():
    report = _report((0.25, 0.75, 0.25, 0.75, 0.25))
    rows = screen_decisions.evaluate(METHOD, report)
    seeds = report["samples"][0]["values"]["seed_scores"]
    first, second = seeds["42"], seeds["43"]
    first["liver_score"], second["liver_score"] = second["liver_score"], first["liver_score"]
    assert not screen_decisions.evaluate(METHOD, report)
    assert not screen_decisions.replay(METHOD, report, rows)
