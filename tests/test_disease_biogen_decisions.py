"""Biogen lookup receipts retain measured values and bounds without assigning a pass or fail."""

import hashlib
import json
import math

import jsonschema
import pytest

from rfproteina.disease import catalogue_chemistry, catalogue_history, mcp_api, screen_panel, screen_selection
from rfproteina.disease import screen_decisions as sd
from tests.helpers.disease import load_mcp_server

METHOD = "biogen_solubility"
ENDPOINT = "solubility_ph68"
VALUE = "log10_solubility"
UNIT = "log10(ug/mL)"


def _release(monkeypatch, field):
    # Substitute the digest of a controlled format fixture only for this test.
    data = f"Internal ID,SMILES,{catalogue_chemistry._BIOGEN_FIELD}\nMol1,CCO,{field}\n".encode()
    monkeypatch.setattr(catalogue_chemistry, "_BIOGEN_SHA256", hashlib.sha256(data).hexdigest())
    return data


def _receipt(monkeypatch, relation="<", value=-0.2345678901234567):
    data = _release(monkeypatch, str(value) if relation == "=" else f"{relation}{value}")
    digest = hashlib.sha256(data).hexdigest()
    return {
        "method": METHOD, "candidate_id": "sample", "operation": "native_result_reader", "status": "reported",
        "manifest_sha256": "a" * 64, "reference_sha256": digest, "internal_id": "Mol1",
        "input_sha256": {"dataset_file": digest, "ligand_candidates.tsv": "b" * 64},
        "solubility_ph": 6.8, "unit": UNIT, "relation": relation, VALUE: value,
    }


def _saved(report, rows):
    return {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "sample",
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }}


@pytest.mark.parametrize(("relation", "value"), [
    ("=", 0.0), ("=", -0.0), ("=", -2.123456789012345), ("<", -0.2345678901234567),
    ("<=", 0.0), (">", 1.0000000000000002), (">=", -0.1),
])
def test_native_scale_and_bounds_survive_both_cli_projections(monkeypatch, relation, value):
    report = _receipt(monkeypatch, relation, value)
    rows = sd.evaluate(METHOD, report, example="sample")
    row, = rows
    assert (row["candidate_id"], row["endpoint"]) == ("sample", ENDPOINT)
    assert (row["decision"], row["basis"]) == ("undecided", "none")
    reading = f"{relation} {value} {UNIT}"
    assert reading in row["reason"]
    assert reading in sd.display_reason(METHOD, row) and "SHA-256" not in sd.display_reason(METHOD, row)
    assert not sd.evaluate(METHOD, report, example="other")
    saved = _saved(report, rows)
    public = mcp_api._verdict(saved, include_record=True)
    for view in (saved, public, public["record"]):
        assert sd.recorded(view) == {METHOD: rows}
        measurement = sd.cli_measurement(view, METHOD)
        assert all(measurement[key] == expected for key, expected in report.items())
        assert str(measurement[VALUE]) == str(value)


@pytest.mark.parametrize("changes", [
    {"method": "other"}, {"operation": "compute"}, {"status": "partial"}, {"status": "untested"},
    {"blocker": "missing observation"}, {"candidate_scope_unverified": True}, {"candidate_id": None},
    {"example_id": "other"}, {"candidate_id": "[sequence omitted]"}, {"internal_id": "Mol0"},
    {"internal_id": "Mol01"}, {"internal_id": "Mol3522"}, {"internal_id": None},
    {"solubility_ph": 7.4}, {"unit": "ug/mL"},
    {"relation": "~"}, {"relation": None}, {VALUE: None}, {VALUE: True}, {VALUE: "0.1"},
    {VALUE: math.inf}, {VALUE: math.nan}, {VALUE: 2**64}, {"manifest_sha256": "wrong"}, {"reference_sha256": "d" * 64},
    {"input_sha256": {"ligand_candidates.tsv": "b" * 64}},
    {"reference_sha256": "d" * 64, "input_sha256": {"dataset_file": "d" * 64, "ligand_candidates.tsv": "b" * 64}},
])
def test_incomplete_or_unverified_results_have_no_decision(monkeypatch, changes):
    report = _receipt(monkeypatch)
    saved = sd.evaluate(METHOD, report)
    report.update(changes)
    assert not sd.evaluate(METHOD, report)
    assert not sd.replay(METHOD, report, saved)


@pytest.mark.parametrize("missing", [VALUE, "relation", "internal_id", "reference_sha256", "manifest_sha256"])
def test_missing_fields_cannot_be_filled_from_a_saved_decision(monkeypatch, missing):
    report = _receipt(monkeypatch)
    saved = _saved(report, sd.evaluate(METHOD, report))
    del report[missing]
    assert not sd.evaluate(METHOD, report)
    assert "candidate_decisions" not in mcp_api._verdict(saved, include_record=False)["method_selection"]


@pytest.mark.parametrize("field", [VALUE, "relation", "internal_id", "manifest_sha256", "ligand_candidates.tsv"])
def test_replay_rejects_changed_values_bounds_and_source_identities(monkeypatch, field):
    report = _receipt(monkeypatch)
    rows = sd.evaluate(METHOD, report)
    if field == "ligand_candidates.tsv":
        report["input_sha256"][field] = "e" * 64
    else:
        report[field] = {
            VALUE: math.nextafter(report[VALUE], 0.0), "relation": "<=", "internal_id": "Mol2",
            "manifest_sha256": "d" * 64,
        }[field]
    assert not sd.replay(METHOD, report, rows)
    saved = _saved(report, rows)
    assert not sd.recorded(saved)
    public = mcp_api._verdict(saved, include_record=True)
    for view in (public, public["record"]):
        assert "candidate_decisions" not in view["method_selection"]


@pytest.mark.parametrize("slot", ["structure_measurements", "recorded_evidence"])
def test_ambiguous_copies_are_excluded_from_both_cli_views(monkeypatch, slot):
    report = _receipt(monkeypatch)
    saved = _saved(report, sd.evaluate(METHOD, report))
    saved["method_selection"][slot] = {METHOD: report}
    public = mcp_api._verdict(saved, include_record=True)
    for view in (public, public["record"]):
        selection = view["method_selection"]
        assert METHOD not in selection.get(slot, {})
        assert "candidate_decisions" not in selection


def test_cli_never_issues_a_decision_from_an_edited_label_or_older_receipt(monkeypatch):
    report = _receipt(monkeypatch)
    rows = sd.evaluate(METHOD, report)
    saved = _saved(report, rows)
    rows[0].update(decision="fail", basis="approved")
    assert not sd.recorded(saved)
    assert "candidate_decisions" not in mcp_api._verdict(saved, include_record=False)["method_selection"]
    del saved["method_selection"]["candidate_decisions"]
    assert not sd.recorded(saved)
    assert "candidate_decisions" not in mcp_api._verdict(saved, include_record=False)["method_selection"]


def _prepare(tmp_path, monkeypatch, field):
    pytest.importorskip("rdkit.Chem")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    (tmp_path / "release.csv").write_bytes(_release(monkeypatch, field))
    (tmp_path / f"{METHOD}.json").write_text(json.dumps({
        "candidate_id": "sample", "dataset_file": "release.csv", "compound_id": "Mol1",
    }))


@pytest.mark.parametrize(("field", "relation", "value", "scoped"), [
    ("0", "=", 0.0, False), ("<=-0.2345678901234567", "<=", -0.2345678901234567, True),
])
def test_picker_history_and_public_replay_preserve_only_the_measurement(
    tmp_path, monkeypatch, field, relation, value, scoped,
):
    _prepare(tmp_path, monkeypatch, field)
    candidate, = screen_panel.candidates_for(tmp_path)
    scope = candidate.key if scoped else None
    choices = screen_selection.plan(tmp_path, "ligand", available=screen_selection.installations({METHOD}),
                                    example="sample" if scoped else None)
    assert screen_selection.select(choices, "recommended") == (METHOD,)
    result, = screen_panel.run(tmp_path, scope, "explicit", [METHOD])
    assert result["status"] == "reported"
    row, = result["candidate_decisions"]
    assert (row["endpoint"], row["decision"], row["basis"]) == (ENDPOINT, "undecided", "none")
    catalogue_history.save(tmp_path, scope, [result])
    assert catalogue_history.latest(tmp_path, scope)[0]["candidate_decisions"] == [row]
    args = {"directory": str(tmp_path)}
    if scoped:
        args["candidate_id"] = scope
    reply = mcp_api.call_tool("read_screening_history", args)
    schema, = (entry["outputSchema"] for entry in load_mcp_server()._TOOLS if entry["name"] == "read_screening_history")
    jsonschema.validate(reply, schema)
    public, = reply["results"]
    assert public["candidate_decisions"] == [row]
    measurement = public["measurement"]
    assert (measurement[VALUE], measurement["relation"], measurement["unit"]) == (value, relation, UNIT)
    assert measurement["internal_id"] == "Mol1" and measurement["candidate_id"] == "sample"
    assert sd.replay(METHOD, measurement, [row]) == [row]

    path, = (tmp_path / "screen_picker_history").glob("*.json")
    data = json.loads(path.read_text())
    saved, = data["results"]
    if scoped:
        saved["measurement"]["candidate_id"] = "other"
        saved["candidate_decisions"] = sd.evaluate(METHOD, saved["measurement"])
        assert saved["candidate_decisions"]
    else:
        saved["candidate_decisions"][0].update(decision="pass", basis="approved")
    path.write_text(json.dumps(data))
    assert "candidate_decisions" not in catalogue_history.latest(tmp_path, scope)[0]
    assert "candidate_decisions" not in mcp_api.call_tool("read_screening_history", args)["results"][0]


def test_blank_measurements_are_excluded_and_remain_untested(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, "")
    choices = screen_selection.plan(tmp_path, "ligand", available=screen_selection.installations({METHOD}))
    assert METHOD not in screen_selection.select(choices, "recommended")
    result, = screen_panel.run(tmp_path, None, "explicit", [METHOD])
    assert result["status"] == "untested"
    assert "did not report solubility" in result["measurement"]["blocker"]
    assert "candidate_decisions" not in result
    catalogue_history.save(tmp_path, None, [result])
    saved, = catalogue_history.latest(tmp_path, None)
    assert saved["status"] == "untested" and "candidate_decisions" not in saved
