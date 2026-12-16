"""Catalogue nominations must survive the same selection and attribution paths as the browser."""

import hashlib
import json
from dataclasses import replace

import jsonschema
import pytest

from rfproteina.disease import catalogue_history, catalogue_methods, mcp_api, screen, screen_panel, screen_selection, ui
from rfproteina.disease.catalogue_screen import InputError, local_file
from tests.helpers.disease import load_mcp_server

EXPECTED = {
    "tcplfit2", "chembl_structure_check", "biogen_solubility", "usalign", "msbuddy",
    "pknca", "dssp4", "copairs", "thunor", "pybmds", "tox21_interference", "cellgemma",
}
LIGAND_PROVIDERS = {"bbbscope", "liability_predictor", "amesformer",
                    "carcpnu", "lilly_medchem_rules"}
CHAIN_PROVIDERS = {"metapredict", "aiki_sol", "picalculax"}


def test_catalogue_methods_have_optional_cards_with_distinct_inputs_and_operations(tmp_path):
    expected = EXPECTED | LIGAND_PROVIDERS | CHAIN_PROVIDERS
    assert set(catalogue_methods.BY_KEY) == expected
    assert set(catalogue_methods.HISTORY_BY_KEY) == expected | {"flps", "ocular_toxicity_qsar"}
    choices = screen_selection.plan(tmp_path, "ligand", available=dict.fromkeys(expected, True))
    assert {c.method.key for c in choices} == expected
    page = ui._scientific_screen_panel(choices, None, [])
    for choice in choices:
        key = choice.method.key
        if key in LIGAND_PROVIDERS:
            assert choice.method.inputs == ("ligand_candidates.tsv", "ligand_smiles.txt")
        elif key in CHAIN_PROVIDERS:
            assert choice.method.inputs == ("inference_samples", "inference_metrics")
        else:
            assert choice.method.inputs == (("ligand_candidates.tsv",) if key == "tox21_interference" else (f"{key}.json",))
        assert not choice.applicable and not choice.recommended
        assert f'id="screen-performance-{key}"' in page
        assert choice.performance["source"].startswith("https://")
        assert choice.method.operation == (
            "native_result_reader" if key in {"tcplfit2", "msbuddy", "pknca", "biogen_solubility", "tox21_interference"}
            else "compute"
        )


@pytest.fixture
def exposure_run(tmp_path):
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\none\tCCO\ntwo\tCO\n")
    (tmp_path / "exposure.csv").write_text(
        "Analyte,Subject,start,end,PPTESTCD,PPORRES,PPORRESU\none,S1,0,8,cmax,7,ng/mL\n"
    )
    (tmp_path / "pknca.json").write_text(json.dumps({
        "candidate_id": "one", "analyte": "one", "pknca_version": "0.12.1",
        "time_unit": "h", "results": "exposure.csv",
    }))
    return tmp_path


def test_mcp_catalogue_receipt_round_trip(exposure_run, monkeypatch):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(exposure_run))
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"pknca": True, "cellgemma": False})
    schemas = {tool["name"]: tool["outputSchema"] for tool in load_mcp_server()._TOOLS}
    scope = {"directory": str(exposure_run)}
    plan = mcp_api.call_tool("plan_screening", scope)
    jsonschema.validate(plan, schemas["plan_screening"])
    choices = {item["id"]: item for item in plan["methods"]}
    assert choices["pknca"]["attribution"]["licence"] == "AGPL-3"
    assert choices["cellgemma"]["attribution"]["licence"] == "Apache-2.0"
    scope["candidate_id"] = next(row["id"] for row in plan["candidates"] if row["label"] == "one")
    args = {**scope, "methods": ["pknca"]}
    default = mcp_api.call_tool("run_selected_screens", args)
    assert "history_recorded_at" not in default
    assert mcp_api.call_tool("read_screening_history", scope)["results"] == []

    response = mcp_api.call_tool("run_selected_screens", {**args, "save_history": True, "include_performance": True})
    jsonschema.validate(response, schemas["run_selected_screens"])
    monkeypatch.setattr(screen_panel, "run", lambda *a, **kw: pytest.fail("receipt replay called a provider"))
    history = mcp_api.call_tool("read_screening_history", scope)
    jsonschema.validate(history, schemas["read_screening_history"])
    row, = history["results"]
    assert row["id"] == "pknca" and row["recorded_at"] == response["history_recorded_at"]
    assert row["measurement"]["records"][0]["value"] == 7
    assert row["measurement"]["records"][0]["unit"] == "ng/mL"
    assert row["performance"]["interpretation"] == response["results"][0]["performance"]["interpretation"]
    assert mcp_api.call_tool("read_screening_history", {"directory": str(exposure_run)})["results"] == []


def test_history_save_error_returns_completed_results(exposure_run, monkeypatch):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(exposure_run))
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"pknca": True})
    scope = {"directory": str(exposure_run)}
    nothing = mcp_api.call_tool("run_selected_screens", {**scope, "methods": [], "save_history": True})
    assert nothing["history_recorded_at"] is None
    assert not (exposure_run / "screen_picker_history").exists()
    with pytest.raises(ValueError, match="save_history must be a boolean"):
        mcp_api.call_tool("run_selected_screens", {**scope, "methods": [], "save_history": "yes"})

    (exposure_run / "screen_picker_history").write_text("reserved")
    reply = mcp_api.call_tool("run_selected_screens", {**scope, "methods": ["pknca"], "save_history": True})
    assert reply["history_error"] and "history_recorded_at" not in reply
    assert reply["results"][0]["measurement"]["records"][0]["value"] == 7
    assert (exposure_run / "screen_picker_history").read_text() == "reserved"


def test_exposure_is_scoped_in_picker_and_persisted_in_cli(exposure_run, monkeypatch):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(exposure_run))
    args = {"directory": str(exposure_run)}
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"pknca": True})
    plan = mcp_api.call_tool("plan_screening", args)
    ids = {row["label"]: row["id"] for row in plan["candidates"]}
    result, = mcp_api.call_tool("run_selected_screens", {**args, "candidate_id": ids["one"], "methods": ["pknca"]})[
        "results"
    ]
    assert result["status"] == "reported"
    measurement = result["measurement"]
    assert measurement["records"][0]["value"] == 7
    assert measurement["records"][0]["unit"] == "ng/mL"
    assert measurement["input_sha256"]["results"] == hashlib.sha256((exposure_run / "exposure.csv").read_bytes()).hexdigest()
    other, = mcp_api.call_tool("run_selected_screens", {**args, "candidate_id": ids["two"], "methods": ["pknca"]})[
        "results"
    ]
    assert other["status"] == "inapplicable" and "different candidate" in other["reason"]
    saved = screen.screen_generation(exposure_run, binder_kind="ligand", target_id="", screen_methods=["pknca"])
    assert saved["method_selection"]["prepared_measurements"]["pknca"]["records"] == measurement["records"]


def test_changed_input_never_receives_a_measurement_receipt(exposure_run):
    def changing_reader(directory, _manifest):
        (directory / "exposure.csv").write_text("different input\n")
        return {"status": "reported"}

    method = replace(catalogue_methods.BY_KEY["pknca"], measure=changing_reader)
    result = method.run(exposure_run, "one")
    assert result["status"] == "untested" and "changed" in result["blocker"]


def test_browser_run_restores_actual_candidate_measurement_after_reopening(exposure_run, monkeypatch):
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"pknca": True})
    run = exposure_run
    original_verdict = '{"call": "insufficient_evidence"}'
    (run / "screen.json").write_text(original_verdict)
    scopes = {candidate.label: candidate.key for candidate in screen_panel.candidates_for(run)}
    first = ui.BrowserSession()
    first.note_validation_runs([run], standalone=True)
    candidate = f"{ui.VALIDATION_CANDIDATE_FIELD}={scopes['one']}"
    first.run_results_action(ui.VALIDATION_SCOPE_ACTION, [candidate])
    message = first.run_results_action(ui.SCREENING_ACTION, [candidate, f"{ui.SCREENING_FIELD}=pknca"])
    assert "saved" in message and "1 screening result" in message
    recorded_at = catalogue_history.latest(run, scopes["one"])[0]["recorded_at"]
    assert f"<time>{recorded_at}</time>" in first.done_page()
    assert first.run_results_action(ui.SCREENING_ACTION, [candidate]) == "No scientific screens selected."
    (run / "exposure.csv").write_text(
        "Analyte,Subject,start,end,PPTESTCD,PPORRES,PPORRESU\none,S1,0,8,cmax,99,ng/mL\n"
    )
    monkeypatch.setattr(screen_panel, "run", lambda *a, **k: pytest.fail("reopening reran the provider"))
    reopened = ui.BrowserSession()
    reopened.note_validation_runs([run], standalone=True)
    assert "7 ng/mL" not in reopened.done_page()
    reopened.run_results_action(ui.VALIDATION_SCOPE_ACTION, [f"{ui.VALIDATION_CANDIDATE_FIELD}={scopes['two']}"])
    assert "7 ng/mL" not in reopened.done_page()
    reopened.run_results_action(ui.VALIDATION_SCOPE_ACTION, [candidate])
    page = reopened.done_page()
    assert "7 ng/mL" in page and "99 ng/mL" not in page
    assert f"<time>{recorded_at}</time>" in page
    assert "Validation evidence at execution" in page
    assert (run / "screen.json").read_text() == original_verdict


def test_changing_runs_during_screening_keeps_history_with_the_original_run(exposure_run, monkeypatch):
    other_run = exposure_run / "other"
    other_run.mkdir()
    session = ui.BrowserSession()
    session.note_validation_runs([exposure_run])
    execute = screen_panel.run

    def switch_before_return(*args, **kwargs):
        result = execute(*args, **kwargs)
        session.note_validation_runs([other_run])
        return result

    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"pknca": True})
    monkeypatch.setattr(screen_panel, "run", switch_before_return)
    outcome = session.run_results_action(ui.SCREENING_ACTION, [f"{ui.SCREENING_FIELD}=pknca"])
    assert "previous selection" in outcome and "saved" in outcome
    restored, = catalogue_history.latest(exposure_run, None)
    assert restored["measurement"]["records"][0]["value"] == 7
    assert catalogue_history.latest(other_run, None) == []
    assert "7 ng/mL" not in session.done_page()


def test_browser_keeps_the_result_when_history_cannot_be_written(exposure_run, monkeypatch):
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"pknca": True})

    def read_only(*args):
        raise PermissionError("read-only run")

    monkeypatch.setattr(catalogue_history, "save", read_only)
    session = ui.BrowserSession()
    session.note_validation_runs([exposure_run])
    outcome = session.run_results_action(ui.SCREENING_ACTION, [f"{ui.SCREENING_FIELD}=pknca"])
    assert "could not be saved" in outcome
    assert "7 ng/mL" in session.done_page()


@pytest.mark.parametrize("unsafe", ["../outside", "a/../../outside", r"C:\outside.csv", r"..\outside", "/outside"])
def test_manifest_data_files_stay_inside_the_run(tmp_path, unsafe):
    with pytest.raises(InputError):
        local_file(tmp_path, unsafe)
