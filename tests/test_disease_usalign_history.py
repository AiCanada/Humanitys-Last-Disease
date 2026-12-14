"""US-align receipt plumbing with a stub provider. No native alignments or model inputs."""

import json
from copy import deepcopy

import jsonschema
import pytest

from rfproteina.disease import (
    catalogue_history,
    catalogue_reference,
    mcp_api,
    screen,
    screen_decisions,
    screen_panel,
    screen_selection,
)
from rfproteina.disease.catalogue_screen import CatalogueScreen
from tests.helpers.disease import load_mcp_server

METHOD = "usalign"
PRIVATE = "private provider output"


def _receipt(*, at_boundary=False):
    # Repeated hex characters also exercise the digest exemption from sequence redaction.
    return {
        "method": METHOD, "operation": "compute", "status": "reported", "candidate_id": "sample",
        "manifest_sha256": "c" * 64, "input_sha256": {"structure": "a" * 64, "reference": "d" * 64},
        "query_sha256": "a" * 64, "reference_sha256": "d" * 64,
        "query_chain": "A", "reference_chain": "B", "reference_id": "control",
        "query_tm_score": 0.25 if at_boundary else 0.5, "reference_tm_score": 0.5 if at_boundary else 0.25,
        "query_length": 160 if at_boundary else 80, "reference_length": 80 if at_boundary else 160,
        "query_coverage": 0.45 if at_boundary else 0.9, "reference_coverage": 0.9 if at_boundary else 0.45,
        "aligned_length": 72, "rmsd_angstrom": 1.75,
    }


def _decisions(report, expected="fail"):
    rows = screen_decisions.evaluate(METHOD, report)
    row, = rows
    assert row["endpoint"] == "reference_tm_score" and row["decision"] == expected
    assert row["basis"] == "published" and row["candidate_id"] == "sample"
    return rows


@pytest.fixture
def candidate(tmp_path, monkeypatch):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "generation.json").write_text('{"binder_kind":"protein"}')
    samples = tmp_path / "inference_samples"
    samples.mkdir()
    (samples / "sample_generated.cif").write_text("data_stub\n")
    (tmp_path / "ref.cif").write_text("data_reference_stub\n")
    (tmp_path / "usalign.json").write_text(json.dumps({
        "candidate_id": "sample", "structure": "inference_samples/sample_generated.cif",
        "reference": "ref.cif", "reference_id": "control", "query_chain": "A", "reference_chain": "B",
    }))
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {METHOD: True})
    monkeypatch.setattr(catalogue_reference, "_check_alignment_coordinates", lambda *args, **kwargs: None)
    monkeypatch.setattr(catalogue_reference, "_command", lambda *args: pytest.fail("native command called"))
    item, = screen_panel.candidates_for(tmp_path)
    assert item.example_id == "sample"
    return item


@pytest.mark.parametrize("scoped", [False, True])
@pytest.mark.parametrize(("at_boundary", "decision"), [(False, "fail"), (True, "pass")])
def test_picker_cli_and_history_keep_both_normalizations(
    tmp_path, monkeypatch, candidate, scoped, at_boundary, decision,
):
    scope, example = (candidate.key, candidate.example_id) if scoped else (None, None)
    args = {"directory": str(tmp_path)}
    if scoped:
        args["candidate_id"] = scope
    calls = []
    report = _receipt(at_boundary=at_boundary)

    def stub(self, directory, candidate_id):
        assert self.key == METHOD and directory == tmp_path and candidate_id == example
        calls.append(candidate_id)
        return deepcopy(report)

    monkeypatch.setattr(CatalogueScreen, "run", stub)
    monkeypatch.setattr(screen, "_sample_measurements", lambda *args, **kwargs: ([], [], []))
    monkeypatch.setattr(screen, "_apply_sequence_liability", lambda *args, **kwargs: (None, None))
    monkeypatch.setattr(screen, "_mhc_class_i_block", lambda *args, **kwargs: None)
    expected = _decisions(report, decision)
    server = load_mcp_server()
    schemas = {tool["name"]: tool["outputSchema"] for tool in server._TOOLS}
    plan = mcp_api.call_tool("plan_screening", args)
    assert [m["id"] for m in plan["methods"] if m["recommended"]] == [METHOD]
    live = mcp_api.call_tool("run_selected_screens", {**args, "methods": [METHOD], "save_history": True})
    saved = mcp_api.call_tool("read_screening_history", args)
    assert saved["results"][0]["recorded_at"] == live["history_recorded_at"]
    assert not catalogue_history.latest(tmp_path, None if scoped else candidate.key)
    for tool, response in (("run_selected_screens", live), ("read_screening_history", saved)):
        jsonschema.validate(response, schemas[tool])
        result, = response["results"]
        assert result["candidate_decisions"] == expected
        assert report.items() <= result["measurement"].items()

    screen.screen_generation(tmp_path, binder_kind="protein", target_id="", screen_methods=[METHOD],
                             screen_candidate=example)
    record = json.loads((tmp_path / "screen.json").read_text())
    assert screen_decisions.recorded(record) == {METHOD: expected}
    assert screen_decisions.cli_measurement(record, METHOD) == report
    line, = screen_decisions.format_lines(record)
    assert "reference_tm_score" in line and "query_tm_score" not in line
    record["method_selection"]["prepared_measurements"][METHOD]["raw_output"] = PRIVATE
    reply = mcp_api._verdict(record, include_record=True)
    assert PRIVATE not in repr(reply)
    for view in (reply, reply["record"]):
        selection = view["method_selection"]
        jsonschema.validate(selection, server._VERDICT_SCHEMA["properties"]["method_selection"])
        assert selection["candidate_decisions"] == {METHOD: expected}
        assert report.items() <= selection["prepared_measurements"][METHOD].items()
    assert calls == [example, example]


@pytest.mark.parametrize("damage", ["edited", "missing", "scope", "digest", "legacy"])
def test_reopening_history_cannot_recreate_or_reassign_a_decision(tmp_path, candidate, damage):
    report = _receipt()
    row = {"id": METHOD, "status": "reported", "measurement": report, "candidate_decisions": _decisions(report)}
    catalogue_history.save(tmp_path, candidate.key, [row])
    path, = (tmp_path / "screen_picker_history").glob("*.json")
    payload = json.loads(path.read_text())
    stored, = payload["results"]
    measurement = stored["measurement"]
    if damage == "edited":
        measurement["reference_tm_score"] = 0.5
    elif damage == "missing":
        stored["candidate_decisions"].pop()
    elif damage == "scope":
        measurement["candidate_id"] = "another"
        for decision in stored["candidate_decisions"]:
            decision["candidate_id"] = "another"
    elif damage == "digest":
        measurement["query_sha256"] = measurement["reference_sha256"]
    else:
        del stored["candidate_decisions"]
    measurement["raw_output"] = PRIVATE
    path.write_text(json.dumps(payload))
    reopened, = catalogue_history.latest(tmp_path, candidate.key)
    assert "candidate_decisions" not in reopened
    args = {"directory": str(tmp_path), "candidate_id": candidate.key}
    response = mcp_api.call_tool("read_screening_history", args)
    assert PRIVATE not in repr(response)
    assert "candidate_decisions" not in response["results"][0]


@pytest.mark.parametrize("damage", ["duplicate", "foreign", "extra_field", "candidate_id", "reference_id"])
def test_saved_mcp_requires_one_trusted_slot_and_visible_identity(damage):
    report = _receipt()
    decisions = _decisions(report)
    selection = {"selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
                 "candidate_decisions": {METHOD: decisions}}
    hidden = "ACDEFGHIKLMNPQRSTVWYACDEFGHI"
    if damage == "duplicate":
        selection["structure_measurements"] = deepcopy(selection["prepared_measurements"])
    elif damage == "foreign":
        selection["recorded_evidence"] = selection.pop("prepared_measurements")
    elif damage == "extra_field":
        decisions[0]["provider_output"] = PRIVATE
    else:
        report[damage] = hidden
        if damage == "candidate_id":
            for row in decisions:
                row["candidate_id"] = hidden
    reply = mcp_api._verdict({"method_selection": selection}, include_record=True)
    assert hidden not in repr(reply) and PRIVATE not in repr(reply)
    for view in (reply, reply["record"]):
        assert "candidate_decisions" not in view["method_selection"]
