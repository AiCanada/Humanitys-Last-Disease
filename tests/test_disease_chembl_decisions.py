"""File-curation decisions on controlled receipts and temporary MOL format fixtures."""

import json

import jsonschema
import pytest

from rfproteina.disease import catalogue_history, mcp_api, screen_decisions, screen_panel, screen_selection
from tests.helpers.disease import load_mcp_server

METHOD = "chembl_structure_check"


def _receipt(*penalties):
    return {
        "method": METHOD, "candidate_id": "sample", "operation": "compute", "status": "reported",
        "package_version": "1.2.4", "molfile_format": "V2000", "manifest_sha256": "a" * 64,
        "input_sha256": {"mol_file": "b" * 64, "ligand_candidates.tsv": "c" * 64},
        "molfile_sha256": "b" * 64, "issue_count": len(penalties), "highest_penalty": max(penalties, default=0),
        "issues": [{"penalty": score, "finding": f"issue {i}"} for i, score in enumerate(penalties)],
    }


@pytest.mark.parametrize(("penalties", "decision"), [
    ([], "pass"), ([2, 5, 2], "pass"), ([6, 2], "fail"), ([5, 7], "fail"),
])
def test_filing_limit_uses_highest_penalty_only(penalties, decision):
    report = _receipt(*penalties)
    rows = screen_decisions.evaluate(METHOD, report, example="sample")
    row, = rows
    assert row["endpoint"] == "molfile_curation" and row["basis"] == "published"
    assert row["decision"] == decision and str(report["highest_penalty"]) in row["reason"]
    assert screen_decisions.evaluate(METHOD, report, example="other") == []
    assert screen_decisions.replay(METHOD, report, [{**row, "decision": "undecided", "basis": "none"}]) == []
    screen = {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }}
    assert screen_decisions.recorded(screen) == {METHOD: rows}
    assert "molfile_curation" in screen_decisions.format_lines(screen)[0]
    del screen["method_selection"]["candidate_decisions"]
    assert not screen_decisions.recorded(screen)


@pytest.mark.parametrize("changes", [
    {"highest_penalty": 0}, {"highest_penalty": 5.0}, {"issues": []}, {"issue_count": True},
    {"issues": [{"penalty": 5, "finding": " "}]}, {"issues": [{"penalty": 5, "finding": "molecule has 3D coordinates"}]},
    {"issues": [{"penalty": 5, "finding": "V3000 mol file"}]}, {"molfile_format": "V3000"},
    {"highest_penalty": 3, "issues": [{"penalty": 3, "finding": "other"}]},
    {"package_version": "unknown"}, {"manifest_sha256": "wrong"}, {"molfile_format": None},
    {"molfile_sha256": "e" * 64}, {"input_sha256": {"mol_file": "b" * 64}}, {"issues": [None]},
])
def test_unverified_file_or_inconsistent_result_stays_undecided(changes):
    report = _receipt(5)
    saved = screen_decisions.evaluate(METHOD, report)
    report.update(changes)
    row, = screen_decisions.evaluate(METHOD, report)
    assert row["decision"] == "undecided" and row["basis"] == "none"
    assert not screen_decisions.replay(METHOD, report, saved)


@pytest.mark.parametrize("changes", [
    {"method": "other"}, {"blocker": "unsupported"}, {"status": "partial"}, {"operation": "recorded"},
    {"candidate_id": None}, {"candidate_scope_unverified": True},
])
def test_unattributed_results_never_pass(changes):
    assert not screen_decisions.evaluate(METHOD, {**_receipt(), **changes})


@pytest.mark.parametrize("scoped", [True, False])
@pytest.mark.parametrize("three_d", [True, False])
def test_real_checker_picker_history_and_projection(tmp_path, monkeypatch, scoped, three_d):
    pytest.importorskip("chembl_structure_pipeline")
    from rdkit import Chem
    from rdkit.Chem import rdDepictor

    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    molecule = Chem.MolFromSmiles("CCO")
    rdDepictor.Compute2DCoords(molecule)
    if three_d:
        conformer = molecule.GetConformer()
        conformer.Set3D(True)
        conformer.SetAtomPosition(0, (0.0, 0.0, 1.0))
    (tmp_path / "original.mol").write_text(Chem.MolToMolBlock(molecule))
    (tmp_path / f"{METHOD}.json").write_text(json.dumps({"candidate_id": "sample", "mol_file": "original.mol"}))
    candidate, = screen_panel.candidates_for(tmp_path)
    scope = candidate.key if scoped else None
    choices = screen_selection.plan(tmp_path, "ligand", available=screen_selection.installations({METHOD}),
                                    example="sample" if scoped else None)
    assert screen_selection.select(choices, "recommended") == (METHOD,)
    result, = screen_panel.run(tmp_path, scope, "explicit", [METHOD])
    assert result["status"] == "reported"
    decision, = result["candidate_decisions"]
    assert decision["decision"] == ("fail" if three_d else "pass")
    assert ("3D coordinates" in decision["reason"]) is three_d
    catalogue_history.save(tmp_path, scope, [result])
    args = {"directory": str(tmp_path)}
    if scoped:
        args["candidate_id"] = scope
    reply = mcp_api.call_tool("read_screening_history", args)
    schema, = (entry["outputSchema"] for entry in load_mcp_server()._TOOLS if entry["name"] == "read_screening_history")
    jsonschema.validate(reply, schema)
    public, = reply["results"]
    assert public["candidate_decisions"] == [decision]
    assert public["measurement"]["highest_penalty"] == (6 if three_d else 0)
    assert public["measurement"]["molfile_format"] == "V2000"
    path, = (tmp_path / "screen_picker_history").glob("*.json")
    data = json.loads(path.read_text())
    row, = data["results"]
    if scoped:
        row["candidate_decisions"][0]["candidate_id"] = row["measurement"]["candidate_id"] = "wrong"
    else:
        row["candidate_decisions"][0]["decision"] = "pass" if three_d else "fail"
    path.write_text(json.dumps(data))
    assert "candidate_decisions" not in catalogue_history.latest(tmp_path, scope)[0]
    assert "candidate_decisions" not in mcp_api.call_tool("read_screening_history", args)["results"][0]
