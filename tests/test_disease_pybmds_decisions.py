"""Keep the logistic goodness-of-fit decision separate from benchmark-dose estimates."""

import json
import math
from copy import deepcopy

import jsonschema
import pytest

from rfproteina.disease import catalogue_history, catalogue_methods, mcp_api, screen_panel, screen_selection
from rfproteina.disease import screen_decisions as sd
from rfproteina.disease.catalogue_screen import InputError
from tests.helpers.disease import load_mcp_server
from tests.test_disease_catalogue_reference import _dose_data, _run

METHOD = "pybmds"
ENDPOINT = "logistic_goodness_of_fit"
P_VALUE = "goodness_of_fit_p_value"
DF = "goodness_of_fit_df"


@pytest.fixture(scope="module")
def native_fit(tmp_path_factory):
    pytest.importorskip("pybmds")
    directory = tmp_path_factory.mktemp("pybmds")
    _dose_data(directory)
    report = _run(directory, METHOD)
    assert report["status"] == "reported"
    assert report["bmd"] == pytest.approx(44.884135, rel=0.001)
    assert report["dataset_sha256"] == report["input_sha256"]["dataset"]
    assert type(report[DF]) in (int, float) and 0 < report[DF] < math.inf
    assert 0 <= report[P_VALUE] <= 1
    return report


def _saved(report, rows, candidate="sample"):
    return {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": candidate,
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }}


@pytest.mark.parametrize(("p_value", "expected"), [
    (0.0, "fail"), (math.nextafter(0.1, 0.0), "fail"), (0.1, "pass"),
    (math.nextafter(0.1, 1.0), "pass"), (1.0, "pass"),
])
def test_only_the_unrounded_fit_diagnostic_controls_acceptance(native_fit, p_value, expected):
    # Boundary controls on copies of the receipt. The original provider result stays intact.
    report = {**native_fit, P_VALUE: p_value}
    row, = sd.evaluate(METHOD, report, example="sample")
    assert (row["candidate_id"], row["endpoint"]) == ("sample", ENDPOINT)
    assert (row["decision"], row["basis"]) == (expected, "approved")
    assert sd.replay(METHOD, report, [row]) == [row]


@pytest.mark.parametrize("changes", [
    {"method": "other"}, {"model": "other"}, {"operation": "native_result_reader"},
    {"provider_version": "unknown"}, {"status": "partial"}, {"status": "untested"}, {"blocker": "incomplete"},
    {"candidate_id": ""}, {"candidate_scope_unverified": True}, {"example_id": "other"},
    {"manifest_sha256": "invalid"}, {"dataset_sha256": "0" * 64}, {"input_sha256": {}},
    {"endpoint": ""}, {"dose_unit": ""}, {"one_sided_confidence": 0.9}, {"benchmark_extra_risk": 0.05},
    {P_VALUE: True}, {P_VALUE: -0.01}, {P_VALUE: 1.01}, {P_VALUE: "0.1"}, {P_VALUE: math.nan},
    {P_VALUE: math.inf}, {DF: 0}, {DF: -1}, {DF: True}, {DF: None}, {DF: math.inf}, {DF: math.nan},
    {"bmdl": 0}, {"bmd": True}, {"bmd": math.nan}, {"bmdu": math.inf}, {"bmdu": 1},
    {"observed_doses": [0, 25, 25, 125, 200]}, {"sample_counts": [20, 20]},
    {"observed_incidences": [0, 1, 7, 15, 21]}, {"observed_incidences": [0] * 5},
])
def test_invalid_or_unattributed_fits_cannot_issue_or_replay_a_verdict(native_fit, changes):
    rows = sd.evaluate(METHOD, native_fit)
    changed = {**native_fit, **changes}
    assert all(row["decision"] == "undecided" for row in sd.evaluate(METHOD, changed))
    assert not sd.replay(METHOD, changed, rows)


@pytest.mark.parametrize("field", [DF, P_VALUE, "provider_version", "bmdl", "bmd", "bmdu", "dataset_sha256"])
def test_missing_diagnostics_or_provenance_never_inherit_a_saved_label(native_fit, field):
    report = deepcopy(native_fit)
    rows = sd.evaluate(METHOD, report)
    del report[field]
    assert all(row["decision"] == "undecided" for row in sd.evaluate(METHOD, report))
    assert not sd.recorded(_saved(report, rows))


def test_saved_fit_requires_the_original_candidate_measurements_and_label(native_fit):
    rows = sd.evaluate(METHOD, native_fit)
    row, = rows
    assert row["decision"] == ("pass" if native_fit[P_VALUE] >= 0.1 else "fail")
    assert not sd.evaluate(METHOD, native_fit, example="other")
    assert not sd.recorded(_saved(native_fit, rows, "other"))
    assert sd.recorded(_saved(native_fit, rows)) == {METHOD: rows}
    for changes in (
        {"candidate_id": "other"}, {"manifest_sha256": "a" * 64},
        {"dataset_sha256": "b" * 64, "input_sha256": {"dataset": "b" * 64}},
        {"endpoint": "Other assay"}, {"dose_unit": "other"},
        {"bmd": math.nextafter(native_fit["bmd"], native_fit["bmdu"])},
        {P_VALUE: math.nextafter(native_fit[P_VALUE], 0.1)},
    ):
        assert not sd.replay(METHOD, {**native_fit, **changes}, rows)
    edited = [{**row, "decision": "fail" if row["decision"] == "pass" else "pass"}]
    assert not sd.recorded(_saved(native_fit, edited))
    legacy = _saved(native_fit, rows)
    del legacy["method_selection"]["candidate_decisions"]
    assert not sd.recorded(legacy)


def _plan(directory):
    choice, = screen_selection.plan(directory, "ligand", available={METHOD: True}, example="sample")
    return choice


@pytest.mark.parametrize("invalid", ["duplicate_candidate", "duplicate_measurements", "deeply_nested"])
def test_malformed_assay_json_is_rejected_before_auto_selection(tmp_path, invalid):
    _dose_data(tmp_path)
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    assert _plan(tmp_path).recommended
    path = tmp_path / "assay.json"
    original = path.read_text(encoding="utf-8")
    # The final value alone would pass validation if duplicate keys were silently discarded.
    prefix = {
        "duplicate_candidate": '"candidate_id":"other"',
        "duplicate_measurements": '"incidences":[]',
        "deeply_nested": '"extra":' + "[" * 3000 + "0" + "]" * 3000,
    }[invalid]
    path.write_text("{" + prefix + "," + original[1:], encoding="utf-8")
    assert not _plan(tmp_path).recommended
    with pytest.raises(InputError):
        catalogue_methods.BY_KEY[METHOD].inputs(tmp_path, "sample")


def test_native_picker_history_and_public_replay_are_scoped_to_the_fitted_assay(tmp_path, monkeypatch):
    pytest.importorskip("pybmds")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    _dose_data(tmp_path)
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    candidate, = screen_panel.candidates_for(tmp_path)
    assert screen_selection.select([_plan(tmp_path)], "recommended") == (METHOD,)
    result, = screen_panel.run(tmp_path, candidate.key, "explicit", [METHOD])
    report = result["measurement"]
    assert result["status"] == "reported" and report[DF] > 0
    rows = result["candidate_decisions"]
    row, = rows
    assert row["endpoint"] == ENDPOINT and row["basis"] == "approved"
    assert row["decision"] == ("pass" if report[P_VALUE] >= 0.1 else "fail")
    public = mcp_api._verdict(_saved(report, rows), include_record=True)
    for view in (public, public["record"]):
        assert sd.recorded(view) == {METHOD: rows}

    catalogue_history.save(tmp_path, candidate.key, [result])
    assert not catalogue_history.latest(tmp_path, None)
    args = {"directory": str(tmp_path), "candidate_id": candidate.key}
    reply = mcp_api.call_tool("read_screening_history", args)
    schema, = (entry["outputSchema"] for entry in load_mcp_server()._TOOLS if entry["name"] == "read_screening_history")
    jsonschema.validate(reply, schema)
    restored, = reply["results"]
    assert restored["candidate_decisions"] == rows
    measurement = restored["measurement"]
    for field in (P_VALUE, DF, "endpoint", "dose_unit", "bmd", "bmdl", "bmdu", "dataset_sha256"):
        assert measurement[field] == report[field]
    assert sd.replay(METHOD, measurement, rows, example="sample") == rows

    path, = (tmp_path / "screen_picker_history").glob("*.json")
    payload = json.loads(path.read_text())
    saved, = payload["results"]
    saved["measurement"]["candidate_id"] = "other"
    saved["candidate_decisions"] = sd.evaluate(METHOD, saved["measurement"])
    assert saved["candidate_decisions"]
    path.write_text(json.dumps(payload))
    assert "candidate_decisions" not in catalogue_history.latest(tmp_path, candidate.key)[0]
    assert "candidate_decisions" not in mcp_api.call_tool("read_screening_history", args)["results"][0]
