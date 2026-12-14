"""Controlled msbuddy summary receipts for the published top-formula confidence check."""

import json
import math

import jsonschema
import pytest

from rfproteina.disease import catalogue_history, mcp_api, screen_decisions, screen_panel, screen_selection
from tests.helpers.disease import load_mcp_server

METHOD = "msbuddy"
ENDPOINT = "top_formula_confidence"
FDR = "top_formula_estimated_fdr"


def _receipt():
    return {
        "method": METHOD, "candidate_id": "sample", "operation": "native_result_reader", "status": "reported",
        "manifest_sha256": "a" * 64, "summary_sha256": "b" * 64,
        "input_sha256": {"summary_file": "b" * 64, "ligand_candidates.tsv": "c" * 64},
        "producer_version_supplied": "1.4.1", "precursor_mz": 47.0491, "adduct": "[M+H]+",
        "ranked_formulas": ["CH3O2", "C2H6O"], "nominated_formula": "C2H6O", "nominated_formula_rank": 2,
        FDR: 0.05,
    }


@pytest.mark.parametrize("release", ["1.4.0", "1.4.1"])
@pytest.mark.parametrize(("fdr", "expected"), [
    (0.0, "pass"), (math.nextafter(0.05, 0.0), "pass"), (0.05, "pass"),
    (math.nextafter(0.05, 1.0), "fail"), (1.0, "fail"),
])
@pytest.mark.parametrize(("nomination", "rank"), [("CH3O2", 1), ("C2H6O", 2), ("C2H7N", None)])
def test_published_limit_applies_to_top_formula_at_any_nomination_rank(release, fdr, expected, nomination, rank):
    report = {
        **_receipt(), "producer_version_supplied": release, FDR: fdr,
        "nominated_formula": nomination, "nominated_formula_rank": rank,
    }
    row, = screen_decisions.evaluate(METHOD, report, example="sample")
    assert row["candidate_id"] == "sample" and row["endpoint"] == ENDPOINT
    assert (row["decision"], row["basis"]) == (expected, "published")
    reason = screen_decisions.display_reason(METHOD, row)
    assert "CH3O2" in reason and str(fdr) in reason and "SHA-256" not in reason
    assert screen_decisions.replay(METHOD, report, [row]) == [row]


@pytest.mark.parametrize("release", ["1.3.0", "1.4", "1.4.2", "2.0.0", "1.4.0", "1.4.1"])
def test_other_releases_or_absent_estimate_are_measurements_only(release):
    report = {**_receipt(), "producer_version_supplied": release}
    if release in ("1.4.0", "1.4.1"):
        del report[FDR]
    row, = screen_decisions.evaluate(METHOD, report)
    assert (row["endpoint"], row["decision"], row["basis"]) == (ENDPOINT, "undecided", "none")


@pytest.mark.parametrize("changes", [
    {"method": "other"}, {"operation": "compute"}, {"status": "partial"}, {"blocker": "missing input"},
    {"candidate_id": None}, {"candidate_scope_unverified": True}, {"example_id": "other"},
    {"producer_version_supplied": "latest"}, {"producer_version_supplied": None},
    {"manifest_sha256": "invalid"}, {"summary_sha256": "d" * 64},
    {"input_sha256": {"summary_file": "b" * 64}}, {"precursor_mz": 0}, {"precursor_mz": math.inf},
    {"adduct": "invalid"}, {"ranked_formulas": []}, {"ranked_formulas": ["CH3O2", "C2H6O", "H6C2O"]},
    {"ranked_formulas": ["CH3O2", "C2H6O", "CH4", "NH3", "H2O", "CO2"]},
    {"ranked_formulas": ["invalid", "C2H6O"]}, {"nominated_formula": "C2H6O+"},
    {"nominated_formula_rank": 1}, {"nominated_formula_rank": None}, {"nominated_formula_rank": 2.0},
    {"nominated_formula": "CH3O2", "nominated_formula_rank": True},
    {FDR: -0.001}, {FDR: 1.001}, {FDR: math.nan}, {FDR: math.inf}, {FDR: True}, {FDR: "0.05"}, {FDR: None},
])
def test_corrupt_or_unattributed_receipt_cannot_issue_or_replay_a_decision(changes):
    report = _receipt()
    saved = screen_decisions.evaluate(METHOD, report)
    report.update(changes)
    assert not screen_decisions.evaluate(METHOD, report)
    assert not screen_decisions.replay(METHOD, report, saved)


@pytest.mark.parametrize("changes", [
    {FDR: 0.049}, {"producer_version_supplied": "1.4.0"}, {"manifest_sha256": "d" * 64},
    {"input_sha256": {"summary_file": "b" * 64, "ligand_candidates.tsv": "d" * 64}},
    {"ranked_formulas": ["CH3O2", "C2H6O", "C2H7N"]}, {"precursor_mz": 47.0492},
    {"nominated_formula": "C2H7N", "nominated_formula_rank": None},
])
def test_replay_rejects_a_changed_receipt_even_if_it_still_passes(changes):
    saved = screen_decisions.evaluate(METHOD, _receipt())
    report = {**_receipt(), **changes}
    current, = screen_decisions.evaluate(METHOD, report)
    assert saved[0]["decision"] == current["decision"] == "pass"
    assert not screen_decisions.replay(METHOD, report, saved)


def test_cli_requires_matching_scope_and_original_decision():
    report = _receipt()
    saved = screen_decisions.evaluate(METHOD, report)
    assert not screen_decisions.evaluate(METHOD, report, example="other")
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "sample",
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: saved},
    }
    screen = {"method_selection": selection}
    assert screen_decisions.recorded(screen) == {METHOD: saved}
    report[FDR] = 0.051
    assert not screen_decisions.recorded(screen)
    report[FDR] = 0.05
    selection["candidate_id"] = "other"
    assert not screen_decisions.recorded(screen)
    selection["candidate_id"] = "sample"
    del selection["candidate_decisions"]
    assert not screen_decisions.recorded(screen)


@pytest.mark.parametrize(("scoped", "fdr", "rank", "expected"), [
    (True, "0.05", 2, "pass"), (False, "0.051", None, "fail"), (False, "NA", 2, "undecided"),
])
def test_summary_reader_picker_and_public_history(tmp_path, monkeypatch, scoped, fdr, rank, expected):
    pytest.importorskip("rdkit.Chem")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    second = "C2H6O" if rank else "C2H7N"
    (tmp_path / "summary.tsv").write_text(
        "identifier\tmz\trt\tadduct\tformula_rank_1\testimated_fdr\tformula_rank_2\t"
        "formula_rank_3\tformula_rank_4\tformula_rank_5\n"
        f"sample\t47.0491\tNA\t[M+H]+\tCH3O2\t{fdr}\t{second}\t\t\t\n"
    )
    (tmp_path / "msbuddy.json").write_text(json.dumps({
        "candidate_id": "sample", "summary_file": "summary.tsv", "msbuddy_version": "1.4.1",
    }))
    candidate, = screen_panel.candidates_for(tmp_path)
    scope = candidate.key if scoped else None
    choices = screen_selection.plan(tmp_path, "ligand", available=screen_selection.installations({METHOD}),
                                    example="sample" if scoped else None)
    assert screen_selection.select(choices, "recommended") == (METHOD,)
    result, = screen_panel.run(tmp_path, scope, "explicit", [METHOD])
    assert result["status"] == "reported"
    decision, = result["candidate_decisions"]
    assert (decision["endpoint"], decision["decision"]) == (ENDPOINT, expected)
    catalogue_history.save(tmp_path, scope, [result])
    assert catalogue_history.latest(tmp_path, scope)[0]["candidate_decisions"] == [decision]
    args = {"directory": str(tmp_path)}
    if scoped:
        args["candidate_id"] = scope
    reply = mcp_api.call_tool("read_screening_history", args)
    schema, = (entry["outputSchema"] for entry in load_mcp_server()._TOOLS if entry["name"] == "read_screening_history")
    jsonschema.validate(reply, schema)
    public, = reply["results"]
    assert public["candidate_decisions"] == [decision]
    measurement = public["measurement"]
    assert screen_decisions.replay(METHOD, measurement, [decision]) == [decision]
    assert measurement["ranked_formulas"] == ["CH3O2", second]
    assert measurement["nominated_formula"] == "C2H6O" and measurement["nominated_formula_rank"] == rank
    if fdr == "NA":
        assert FDR not in measurement
    else:
        assert measurement[FDR] == float(fdr)

    path, = (tmp_path / "screen_picker_history").glob("*.json")
    data = json.loads(path.read_text())
    row, = data["results"]
    if scoped:
        row["candidate_decisions"][0]["candidate_id"] = row["measurement"]["candidate_id"] = "other"
    elif fdr == "NA":
        del row["candidate_decisions"]
    else:
        row["measurement"][FDR] = 0.05
    path.write_text(json.dumps(data))
    assert "candidate_decisions" not in catalogue_history.latest(tmp_path, scope)[0]
    assert "candidate_decisions" not in mcp_api.call_tool("read_screening_history", args)["results"][0]
