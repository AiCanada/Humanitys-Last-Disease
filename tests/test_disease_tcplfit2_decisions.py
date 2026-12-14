"""Controlled concRespCore tables exercise the local reader and saved source calls."""

import csv
import json
import math

import jsonschema
import pytest

from rfproteina.disease import catalogue_history, catalogue_methods, mcp_api, screen_panel, screen_selection
from rfproteina.disease import screen_decisions as sd
from tests.helpers.disease import load_mcp_server

METHOD = "tcplfit2"
ASSAY = "TOX21_ERa_BLA_Agonist_ratio"
ENDPOINT = "source_activity"


def _receipt(tmp_path, *, assay=ASSAY, hitb="1", hitcall=0.65, fit="hill", ac50="1.5", name="sample"):
    columns = "name assay fit_method cutoff n_gt_cutoff hitcall ac50 conc resp rmse top_over_cutoff errfun".split()
    values = [name, assay, fit, 1, 3, hitcall, ac50, "1|1|2|2", "0|2|2|2", 0.1, 2, "dt4"]
    if hitb is not None:
        columns.append("hitb")
        values.append(hitb)
    with (tmp_path / "curves.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(columns)
        writer.writerow(values)
    (tmp_path / "tcplfit2.json").write_text(json.dumps({
        "candidate_id": name, "assay_id": assay, "result_file": "curves.tsv", "concentration_unit": "uM",
    }))
    return catalogue_methods.BY_KEY[METHOD].run(tmp_path, name)


def _saved(report, rows):
    return {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": report["candidate_id"],
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }}


@pytest.mark.parametrize(("hitb", "call", "expected"), [("0.0", "inactive", "pass"), ("1", "active", "fail")])
@pytest.mark.parametrize(("score", "ac50"), [(0.65, 1.5), (0.0, "NA"), (1.0, 25.0)])
def test_only_the_supplied_binary_call_sets_the_target_assay_decision(tmp_path, hitb, call, expected, score, ac50):
    report = _receipt(tmp_path, hitb=hitb, hitcall=score, ac50=ac50)
    assert report["status"] == "reported" and report["source_activity_call"] == call
    # Over-cutoff replicates can outnumber the distinct concentrations.
    assert (report["observations_over_cutoff"], report["distinct_concentrations"]) == (3, 2)
    rows = sd.evaluate(METHOD, report, example="sample")
    row, = rows
    assert (row["candidate_id"], row["endpoint"]) == ("sample", ENDPOINT)
    assert (row["decision"], row["basis"]) == (expected, "approved")
    saved = _saved(report, rows)
    public = mcp_api._verdict(saved, include_record=True)
    for view in (saved, public, public["record"]):
        assert sd.recorded(view) == {METHOD: rows}
        receipt = sd.cli_measurement(view, METHOD)
        assert receipt["assay_id"] == ASSAY and receipt["source_activity_call"] == call
        assert sd.replay(METHOD, receipt, rows) == rows


@pytest.mark.parametrize(("hitb", "score"), [(None, 1.0), ("", 0.0), ("NA", 0.9), ("NaN", 0.5)])
def test_no_continuous_score_substitutes_for_an_absent_source_call(tmp_path, hitb, score):
    report = _receipt(tmp_path, hitb=hitb, hitcall=score)
    assert report["status"] == "reported" and report["source_activity_call"] == "unknown"
    row, = sd.evaluate(METHOD, report)
    assert (row["endpoint"], row["decision"], row["basis"]) == (ENDPOINT, "undecided", "none")
    assert sd.replay(METHOD, report, [row]) == [row]


@pytest.mark.parametrize(("hitb", "call"), [("0.0", "inactive"), ("1", "active")])
def test_another_assay_retains_its_call_without_inheriting_the_target_rule(tmp_path, hitb, call):
    report = _receipt(tmp_path, hitb=hitb, assay=ASSAY + "_other")
    assert report["source_activity_call"] == call
    row, = sd.evaluate(METHOD, report)
    assert (row["endpoint"], row["decision"], row["basis"]) == (ENDPOINT, "undecided", "none")
    public = mcp_api._verdict(_saved(report, [row]), include_record=False)
    measurement = sd.cli_measurement(public, METHOD)
    assert measurement["assay_id"] == ASSAY + "_other" and measurement["source_activity_call"] == call
    assert sd.recorded(public) == {METHOD: [row]}


def test_untested_fit_and_invalid_hitb_never_issue_a_verdict(tmp_path):
    failed = _receipt(tmp_path, fit="none", hitb="0", ac50="NA")
    assert failed["status"] == "untested" and failed["source_activity_call"] == "inactive"
    assert not sd.evaluate(METHOD, failed)
    invalid = _receipt(tmp_path, hitb="0.65")
    assert invalid["status"] == "untested" and "hitb" in invalid["blocker"]
    assert not sd.evaluate(METHOD, invalid)


@pytest.mark.parametrize("changes", [
    {"method": "other"}, {"operation": "compute"}, {"status": "partial"}, {"blocker": "invalid fit"},
    {"candidate_id": None}, {"example_id": "other"}, {"candidate_scope_unverified": True},
    {"assay_id": ""}, {"source_activity_call": "positive"}, {"source_activity_call": 1},
    {"manifest_sha256": "invalid"}, {"input_sha256": {"result_file": "bad"}},
    {"input_sha256": {"other": "b" * 64}}, {"fit_method": "none"}, {"concentration_unit": "mg/mL"},
    {"hitcall": math.inf}, {"hitcall": True}, {"hitcall": -0.01}, {"hitcall": 1.01},
    {"observations": 1}, {"distinct_concentrations": 1}, {"distinct_concentrations": 5},
    {"observations_over_cutoff": -1}, {"observations_over_cutoff": 5}, {"observations_over_cutoff": True},
    {"concentration_range": [-1, 2]}, {"concentration_range": [2, 1]}, {"concentration_range": [1, 1]},
    {"response_range": [2, 0]}, {"response_range": [0, math.nan]}, {"response_cutoff": True},
    {"ac50": -0.1}, {"ac50": math.nan}, {"ac50": False},
])
def test_malformed_receipts_never_issue_or_replay_a_label(tmp_path, changes):
    report = _receipt(tmp_path)
    original = sd.evaluate(METHOD, report)
    report.update(changes)
    assert not sd.evaluate(METHOD, report)
    assert not sd.replay(METHOD, report, original)


@pytest.mark.parametrize("changes", [
    {"assay_id": "other"}, {"candidate_id": "other"}, {"manifest_sha256": "a" * 64},
    {"input_sha256": {"result_file": "b" * 64}}, {"hitcall": math.nextafter(0.65, 1.0)},
    {"source_activity_call": "inactive"}, {"ac50": 1.6}, {"concentration_unit": "nM"},
])
def test_changed_source_or_measurement_cannot_replay_a_saved_label(tmp_path, changes):
    report = _receipt(tmp_path)
    rows = sd.evaluate(METHOD, report)
    assert rows and not sd.evaluate(METHOD, report, example="other")
    report.update(changes)
    assert not sd.replay(METHOD, report, rows)
    saved = _saved(report, rows)
    assert not sd.recorded(saved)
    public = mcp_api._verdict(saved, include_record=True)
    for view in (public, public["record"]):
        assert "candidate_decisions" not in view["method_selection"]


@pytest.mark.parametrize("field", ["assay", "name"])
def test_public_projection_withholds_decisions_for_redacted_identifiers(tmp_path, field):
    private = "ACDEFGHIK"
    report = _receipt(tmp_path, **{field: private})
    saved = _saved(report, sd.evaluate(METHOD, report))
    public = mcp_api._verdict(saved, include_record=True)
    assert private not in json.dumps(public)
    for view in (public, public["record"]):
        assert "candidate_decisions" not in view["method_selection"]


@pytest.mark.parametrize("scoped", [False, True])
def test_picker_and_public_history_keep_assay_and_call_together(tmp_path, monkeypatch, scoped):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    report = _receipt(tmp_path, hitb="0" if scoped else None)
    candidate, = screen_panel.candidates_for(tmp_path)
    scope = candidate.key if scoped else None
    choices = screen_selection.plan(tmp_path, "ligand", available=screen_selection.installations({METHOD}),
                                    example="sample" if scoped else None)
    assert screen_selection.select(choices, "recommended") == (METHOD,)
    result, = screen_panel.run(tmp_path, scope, "explicit", [METHOD])
    assert result["status"] == "reported"
    row, = result["candidate_decisions"]
    assert sd.replay(METHOD, report, [row]) == [row]
    catalogue_history.save(tmp_path, scope, [result])
    args = {"directory": str(tmp_path)}
    if scoped:
        args["candidate_id"] = scope
    reply = mcp_api.call_tool("read_screening_history", args)
    schema, = (entry["outputSchema"] for entry in load_mcp_server()._TOOLS if entry["name"] == "read_screening_history")
    jsonschema.validate(reply, schema)
    public, = reply["results"]
    assert public["candidate_decisions"] == [row]
    measurement = public["measurement"]
    assert measurement["assay_id"] == ASSAY and measurement["source_activity_call"] == report["source_activity_call"]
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
