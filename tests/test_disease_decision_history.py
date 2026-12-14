"""Decision replay checks on receipt fixtures only. No model or candidate files are needed."""

import json

import jsonschema
import pytest

from rfproteina.disease import catalogue_history, local_screens, mcp_api, screen_decisions, screen_panel
from tests.helpers.disease import load_mcp_server

METHOD = "lilly_medchem_rules"


def _outcome(*, scoped=False, endpoints=False):
    key = "liability_predictor" if endpoints else METHOD
    provider = local_screens.BY_KEY[key]
    values = {"outcome": "okmedchem", "demerits": 0, "alerts": ""}
    if endpoints:
        values = {}
        for name in local_screens.INTERFERENCE:
            values[name + "_call"] = "Non-aggregator" if name in ("ampc", "cruzain") else "No Interference"
            values[name + "_confidence_percent"] = 75
    measurement = {
        "method": key, "model": provider.model, "revision": provider.revision,
        "assets_sha256": "1" * 64, "manifest_sha256": "2" * 64, "operation": provider.operation,
        "attempted": 1, "reported": 1, "status": "reported",
        "samples": [{"candidate_id": "first", "method": key, "status": "reported", "values": values}],
    }
    if scoped:
        measurement["candidate_id"] = "first"
    decisions = screen_decisions.evaluate(key, measurement, example=measurement.get("candidate_id"))
    assert decisions
    return {"id": key, "status": "reported", "measurement": measurement, "candidate_decisions": decisions}


def _cli_record(outcome):
    key = outcome["id"]
    return {"method_selection": {
        "mode": "explicit", "selected": [key], "attempted": [key], "skipped": {},
        "candidate_id": "first", "prepared_measurements": {key: outcome["measurement"]},
        "candidate_decisions": {key: outcome["candidate_decisions"]},
    }}


@pytest.mark.parametrize(("score", "label"), [(0.49999999, "pass"), (0.5, "fail"), (0.50000001, "fail")])
def test_corrected_amesformer_class_at_published_operating_point(tmp_path, score, label):
    key = "amesformer"
    outcome = _outcome()
    outcome["id"] = key
    report = outcome["measurement"]
    report.update(method=key, revision=local_screens.BY_KEY[key].revision, model=local_screens.BY_KEY[key].model)
    report["samples"][0].update(method=key, values={"ames_probability": score})
    rows = screen_decisions.evaluate(key, report)
    row, = rows
    assert row["decision"] == label and row["basis"] == "published" and "0.5" in row["reason"]
    outcome["candidate_decisions"] = rows
    catalogue_history.save(tmp_path, None, [outcome])
    saved, = catalogue_history.latest(tmp_path, None)
    assert saved["measurement"]["samples"][0]["values"] == {"ames_probability": score}
    assert saved["candidate_decisions"] == rows
    assert not screen_decisions.replay(key, {**report, "revision": "b" * 40}, rows)
    assert not screen_decisions.replay(key, {**report, "model": "legacy"}, rows)
    report["samples"][0]["values"]["ames_probability"] = 1 if label == "pass" else 0
    assert not screen_decisions.replay(key, report, rows)
    for invalid in (1.5, -1, float("nan"), True, None, "0.5"):
        report["samples"][0]["values"]["ames_probability"] = invalid
        assert not screen_decisions.evaluate(key, report)


@pytest.mark.parametrize(("key", "values", "reason"), [
    ("aiki_sol", dict.fromkeys(local_screens.BY_KEY["aiki_sol"].fields, 0.99), "protocol"),
    ("metapredict", {"length": 2, "disorder": [0, 1]}, "whole-chain"),
    ("picalculax", {"isoelectric_point": 7.0}, "isoelectric point range"),
])
def test_measurement_only_methods_explain_the_missing_rule(key, values, reason):
    provider = local_screens.BY_KEY[key]
    report = _outcome()["measurement"]
    report.update(method=key, revision=provider.revision, model=provider.model)
    report["samples"][0].update(method=key, values=values)
    decision, = screen_decisions.evaluate(key, report)
    assert decision["decision"] == "undecided" and reason in decision["reason"]


def test_carcpnu_preserves_continuous_organ_scores_without_using_per_seed_threshold():
    provider = local_screens.BY_KEY["carcpnu"]
    report = _outcome()["measurement"]
    report.update(method=provider.key, revision=provider.revision, model=provider.model)
    for value in (0.1, 0.45, 0.5, 0.9):
        report["samples"][0].update(method=provider.key, values=dict.fromkeys(provider.fields, value))
        decision, = screen_decisions.evaluate(provider.key, report)
        assert decision["decision"] == "undecided" and "five-seed average" in decision["reason"]
        assert report["samples"][0]["values"] == dict.fromkeys(provider.fields, value)


@pytest.mark.parametrize("scoped", [True, False])
def test_history_replays_valid_scoped_decisions_only(tmp_path, monkeypatch, scoped):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "inference_samples").mkdir()
    scope = "c" * 24 if scoped else None
    args = {"directory": str(tmp_path)}
    if scoped:
        args["candidate_id"] = scope
    outcome = _outcome(scoped=scoped)
    catalogue_history.save(tmp_path, scope, [outcome])
    saved, = catalogue_history.latest(tmp_path, scope)
    reply = mcp_api.call_tool("read_screening_history", args)
    schema, = (entry["outputSchema"] for entry in load_mcp_server()._TOOLS if entry["name"] == "read_screening_history")
    jsonschema.validate(reply, schema)
    public, = reply["results"]
    assert public["candidate_decisions"] == saved["candidate_decisions"] == outcome["candidate_decisions"]
    assert public["candidate_decisions"][0]["decision"] == "pass"
    assert not catalogue_history.latest(tmp_path, None if scoped else "c" * 24)
    del outcome["candidate_decisions"]
    catalogue_history.save(tmp_path, scope, [outcome])
    legacy, = mcp_api.call_tool("read_screening_history", args)["results"]
    assert "candidate_decisions" not in legacy and legacy["measurement"]["samples"] == public["measurement"]["samples"]


@pytest.mark.parametrize("damage", ["verdict", "reason", "scope", "measurement", "receipt"])
def test_tampered_history_cannot_replay_a_decision(tmp_path, monkeypatch, damage):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "inference_samples").mkdir()
    scope = "b" * 24
    catalogue_history.save(tmp_path, scope, [_outcome(scoped=True)])
    receipt, = (tmp_path / "screen_picker_history").glob("*.json")
    doc = json.loads(receipt.read_text())
    row, = doc["results"]
    measurement = row["measurement"]
    if damage == "verdict":
        row["candidate_decisions"][0]["decision"] = "fail"
    elif damage == "reason":
        row["candidate_decisions"][0]["reason"] = "untrusted-note"
    elif damage == "scope":
        del measurement["candidate_id"]
    elif damage == "measurement":
        measurement["samples"][0]["values"]["outcome"] = "bad0"
    else:
        del measurement["assets_sha256"]
    receipt.write_text(json.dumps(doc))
    saved, = catalogue_history.latest(tmp_path, scope)
    args = {"directory": str(tmp_path), "candidate_id": scope}
    public, = mcp_api.call_tool("read_screening_history", args)["results"]
    for result in (saved, public):
        assert "candidate_decisions" not in result and "untrusted-note" not in repr(result)


def test_independent_endpoints_survive_history_and_both_mcp_views(tmp_path):
    outcome = _outcome(scoped=True, endpoints=True)
    catalogue_history.save(tmp_path, "a" * 24, [outcome])
    saved, = catalogue_history.latest(tmp_path, "a" * 24)
    decisions = saved["candidate_decisions"]
    assert {row["endpoint"] for row in decisions} == set(local_screens.INTERFERENCE)
    record = _cli_record(outcome)
    public = mcp_api._verdict(record, include_record=True)
    schema = load_mcp_server()._VERDICT_SCHEMA["properties"]["method_selection"]
    for view in (public, public["record"]):
        jsonschema.validate(view["method_selection"], schema)
        assert view["method_selection"]["candidate_decisions"] == {outcome["id"]: decisions}


def test_live_and_history_schemas_keep_endpoints_but_reject_other_fields(tmp_path, monkeypatch):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "inference_samples").mkdir()
    outcome = _outcome(endpoints=True)
    monkeypatch.setattr(screen_panel, "run", lambda *_args, **_kwargs: [outcome])
    schemas = {entry["name"]: entry["outputSchema"] for entry in load_mcp_server()._TOOLS}
    args = {"directory": str(tmp_path)}
    live = mcp_api.call_tool("run_selected_screens", {**args, "methods": [outcome["id"]], "save_history": True})
    saved = mcp_api.call_tool("read_screening_history", args)
    for tool, response in (("run_selected_screens", live), ("read_screening_history", saved)):
        jsonschema.validate(response, schemas[tool])
        decisions = response["results"][0]["candidate_decisions"]
        assert len(decisions) == 6
        decisions[0]["raw_input"] = "untrusted-note"
        with pytest.raises(jsonschema.ValidationError):
            jsonschema.validate(response, schemas[tool])


@pytest.mark.parametrize("damage", ["foreign", "malformed", "missing", "other_scope"])
def test_saved_cli_views_withhold_unsupported_claims(damage):
    record = _cli_record(_outcome(scoped=True))
    selection = record["method_selection"]
    record["candidate_decisions"] = {"forged": "untrusted-note"}
    if damage == "foreign":
        selection["candidate_decisions"][METHOD][0]["candidate_id"] = "foreign"
    elif damage == "malformed":
        selection["candidate_decisions"] = ["untrusted-note"]
    elif damage == "missing":
        del selection["prepared_measurements"]
    else:
        selection["candidate_id"] = "other"
    public = mcp_api._verdict(record, include_record=True)
    for view in (public, public["record"]):
        assert "candidate_decisions" not in view
        assert "candidate_decisions" not in view["method_selection"]
        assert "untrusted-note" not in repr(view)
