"""Decision logic on controlled software fixtures. These are not measurements for a candidate study."""

import json
from copy import deepcopy

import pytest

from rfproteina.disease import screen, screen_decisions, screen_panel, screen_selection, toxscan
from rfproteina.utils.pose_checks import POSEBUSTERS_DOCK_CHECKS, POSEBUSTERS_MOL_CHECKS
from tests.helpers.disease import finished_run
from tests.test_disease_binder_refold_summary import _row
from tests.test_disease_toxscan_surfaces import write_export


def _measurement(key, *samples):
    measured = sum("blocker" not in r for r in samples)
    return {"method": key, "status": "reported" if measured == len(samples) else "partial",
            "attempted": len(samples), "measured": measured, "samples": list(samples)}


def _snapshot(method, measurement):
    return {"method_selection": {"selected": [method], "attempted": [method],
                                 "structure_measurements": {method: measurement}}}


def test_protein_composition_keeps_declared_counts_and_mass_unscored():
    from rfproteina.disease import screen_board, screen_physical

    method = "protein_composition"
    report = _measurement(method, {"example_id": "one", **screen_physical._sequence(method, "AGG")})
    original = deepcopy(report)
    rows = [{"candidate_id": "one", "decision": "undecided", "basis": "none", "reason": "Needs criteria"}]
    assert screen_decisions.evaluate(method, report) == rows
    assert screen_decisions.replay(method, report, rows, example="one") == rows
    saved = _snapshot(method, report)
    saved["method_selection"]["candidate_decisions"] = {method: rows}
    html = screen_board.candidate_decisions_html(method, rows, saved=True, measurement=report)
    line, = screen_decisions.format_lines(saved)
    for text in (html, line):
        assert "Measurement only" in text and "declared sequence" in text and "coordinates" in text
    for outcome in ("pass", "fail"):
        assert not screen_decisions.replay(method, report, [{**rows[0], "decision": outcome, "basis": "approved"}])
    assert report == original
    assert report["samples"][0]["residue_counts"] == {"A": 1, "G": 2}
    assert report["samples"][0]["average_molecular_mass_Da"] > 0
    blocked = _measurement(method, {"example_id": "one", "blocker": "required_structure_or_measurement_unavailable"})
    row, = screen_decisions.evaluate(method, blocked)
    assert screen_decisions.display_reason(method, row) == "Incomplete or inconsistent measurement"


@pytest.mark.parametrize("backward", [0, 2])
def test_recorded_trajectory_timing_and_fluctuation_are_separate_measurements(backward):
    from rfproteina.disease import screen_board

    method = "dynamics"
    observations = [
        {"candidate_id": "recording", "endpoint": label, "unit": unit, "value": value,
         "source": "screening_observations.json"}
        for label, unit, value in (("Mean CA RMSF, frames 1-10", "angstrom", 1.0),
                                   ("Full recording length", "frames", 20),
                                   ("Backward timestamps in full recording", "transitions", backward))
    ]
    report = {"method": method, "status": "recorded", "observations": observations,
              "sample_observations": 0, "metric_cells": 0, "attached_observations": 3,
              "omitted_observations": 0}
    original = deepcopy(report)
    rows = screen_decisions.evaluate(method, report)
    assert rows == [{"candidate_id": "recording", "decision": "undecided", "basis": "none", "reason": "Needs criteria"}]
    assert screen_decisions.replay(method, report, rows, example="recording") == rows
    saved = {"method_selection": {"attempted": [method], "selected": [method],
                                 "recorded_evidence": {method: report}, "candidate_decisions": {method: rows}}}
    line, = screen_decisions.format_lines(saved)
    html = screen_board.candidate_decisions_html(method, rows, saved=True, measurement=report)
    for text in (line, html):
        assert "Measurement only" in text and "frame range" in text and "backward timestamp" in text
    for outcome in ("pass", "fail"):
        assert not screen_decisions.replay(method, report, [{**rows[0], "decision": outcome, "basis": "approved"}])
    assert original == report


@pytest.mark.parametrize("values", [(1,), (2,), (1, 2, 2)])
def test_saved_foldseek_groups_stay_measurements_in_all_views(values):
    from rfproteina.disease import screen_board

    method = "foldseek_clustering"
    observations = [
        {"candidate_id": f"file_{i}", "endpoint": "Foldseek cluster size", "unit": "structures",
         "value": value, "source": "screening_observations.json"}
        for i, value in enumerate(values)
    ]
    report = {"method": method, "status": "recorded", "observations": observations,
              "sample_observations": 0, "metric_cells": 0, "attached_observations": len(values),
              "omitted_observations": 0}
    original = deepcopy(report)
    rows = screen_decisions.evaluate(method, report)
    assert len(rows) == len(values)
    assert all(r["decision"] == "undecided" and r["basis"] == "none" for r in rows)
    assert screen_decisions.replay(method, report, rows) == rows
    saved = {"method_selection": {"attempted": [method], "selected": [method],
                                 "recorded_evidence": {method: report}, "candidate_decisions": {method: rows}}}
    html = screen_board.candidate_decisions_html(method, rows, saved=True, measurement=report)
    for text in (html, *screen_decisions.format_lines(saved)):
        assert "Measurement only" in text and "original batch" in text
    assert html.count('data-decision="undecided"') == len(rows)
    assert screen_decisions.format_lines(saved)
    for decision in ("pass", "fail"):
        altered = [{**rows[0], "basis": "approved", "decision": decision}, *rows[1:]]
        assert not screen_decisions.replay(method, report, altered)
    assert report == original


@pytest.mark.parametrize("measurements", [((0, 0.0),), ((2, 3.5),), ((2, 3.5), (0, 0.0))])
def test_interface_geometry_reports_zero_and_positive_readings_without_a_verdict(measurements):
    from rfproteina.disease import screen_board

    method = "interface_geometry"
    observations = [
        {"candidate_id": f"file_{i}", "endpoint": label, "unit": unit,
         "value": value, "source": "screening_observations.json"}
        for i, (count, area) in enumerate(measurements)
        for label, unit, value in (("A/B atom contacts", "pairs", count), ("A/B buried area", "A^2", area))
    ]
    report = {"method": method, "status": "recorded", "observations": observations,
              "sample_observations": 0, "metric_cells": 0, "attached_observations": len(observations),
              "omitted_observations": 0}
    before = deepcopy(report)
    rows = screen_decisions.evaluate(method, report)
    assert len(rows) == len(measurements)
    assert all(r["decision"] == "undecided" and r["basis"] == "none" and r["reason"] == "Needs criteria" for r in rows)
    assert screen_decisions.replay(method, report, rows) == rows
    saved = {"method_selection": {"attempted": [method], "selected": [method],
                                  "recorded_evidence": {method: report}, "candidate_decisions": {method: rows}}}
    line, = screen_decisions.format_lines(saved)
    html = screen_board.candidate_decisions_html(method, rows, saved=True, measurement=report)
    for text in (line, html):
        assert "Measurement only" in text and "selected chains" in text and "recorded zero" in text
    assert html.count('data-decision="undecided"') == len(rows)
    for state in ("pass", "fail"):
        assert not screen_decisions.replay(method, report, [{**rows[0], "decision": state}, *rows[1:]])
    assert screen_decisions.display_reason(method, {**rows[0], "reason": "Missing chains"}) == "Missing chains"
    assert report == before


@pytest.mark.parametrize("values", [(0.0,), (1.0,), (0.0, 0.5, 1.0)])
def test_lddt_keeps_original_receipts_and_shows_measurement_only(values):
    from rfproteina.disease import screen_board

    readings = [{"candidate_id": f"trial_{i}", "endpoint": "structure_prediction_lddt.all_atom_lddt",
                 "value": v, "source": "screening_observations.json", "unit": "fraction"}
                for i, v in enumerate(values)]
    report = {"method": "lddt", "status": "recorded", "observations": readings, "attached_observations": len(values),
              "metric_cells": 0, "sample_observations": 0, "omitted_observations": 0}
    original = deepcopy(report)
    rows = [{"candidate_id": r["candidate_id"], "basis": "none", "decision": "undecided",
             "reason": "Needs criteria"} for r in readings]
    assert screen_decisions.replay("lddt", report, rows) == rows
    saved = {"method_selection": {"attempted": ["lddt"], "selected": ["lddt"],
                                  "recorded_evidence": {"lddt": report}, "candidate_decisions": {"lddt": rows}}}
    line, = screen_decisions.format_lines(saved)
    html = screen_board.candidate_decisions_html("lddt", rows, saved=True, measurement=report)
    for text in (line, html):
        assert "Measurement only" in text and "Higher lDDT" in text and "Needs criteria" not in text
    assert html.count('data-decision="undecided"') == len(values)
    assert screen_decisions.display_reason("lddt", {**rows[0], "reason": "Missing reference"}) == "Missing reference"
    for verdict in ("pass", "fail"):
        assert not screen_decisions.replay("lddt", report, [{**rows[0], "decision": verdict}, *rows[1:]])
    assert report == original


def test_gravy_uses_unrounded_value_and_keeps_missing_samples_separate():
    report = _measurement(
        "gravy", {"example_id": "one", "gravy": screen._GRAVY_MAX},
        {"example_id": "two", "gravy": screen._GRAVY_MAX + 0.000001},
        {"example_id": "missing", "blocker": "sequence_absent"},
        {"example_id": "modified", "gravy": 0, "input_warning": "hydropathy_of_unmodified_residues"},
    )
    before = deepcopy(report)
    rows = screen_decisions.evaluate("gravy", report)
    assert report == before
    assert [r["decision"] for r in rows] == ["pass", "fail", "undecided", "undecided"]
    assert [r["basis"] for r in rows] == ["program", "program", "none", "none"]
    assert not screen_decisions.evaluate("gravy", report, example="one")
    assert not screen_decisions.evaluate("gravy", {**report, "measured": 1})


@pytest.mark.parametrize("bad", [False, None, float("nan"), float("inf"), "0.0", {}, []])
def test_invalid_gravy_never_passes(bad):
    report = _measurement("gravy", {"example_id": "one", "gravy": bad})
    row, = screen_decisions.evaluate("gravy", report)
    assert row["decision"] == "undecided"


def test_duplicate_or_redacted_candidates_do_not_acquire_verdicts():
    report = _measurement("gravy", {"example_id": "one", "gravy": 0}, {"example_id": "one", "gravy": 1})
    row, = screen_decisions.evaluate("gravy", report)
    assert row["decision"] == "undecided"
    report["samples"][1]["example_id"] = "[sequence omitted]"
    assert not screen_decisions.evaluate("gravy", report)


@pytest.mark.parametrize(("mode", "fields"), [("mol", POSEBUSTERS_MOL_CHECKS), ("dock", POSEBUSTERS_DOCK_CHECKS)])
def test_pose_decision_requires_one_complete_loaded_checklist(mode, fields):
    def decision(checks):
        report = _measurement("posebusters", {"candidate_id": "one", "mode": mode, "checks": checks})
        row, = screen_decisions.evaluate("posebusters", report)
        return row["decision"]

    checks = dict.fromkeys(fields, True)
    assert decision(checks) == "pass"
    assert decision({**checks, "bond_angles": False}) == "fail"
    assert decision({**checks, "mol_pred_loaded": False}) == "undecided"
    assert decision({**checks, "bond_angles": 1}) == "undecided"
    assert decision({**checks, "bond_angles": None, "bond_lengths": False}) == "undecided"
    assert decision({**checks, "unknown": False}) == "undecided"
    checks.pop("internal_energy")
    assert decision(checks) == "undecided"


def test_recorded_fraction_and_cohort_have_no_candidate_pass_rule():
    saved = {"method": "posebusters", "status": "recorded",
             "observations": [{"candidate_id": "one", "endpoint": "posebusters_metrics.pass_rate", "value": 1}]}
    row, = screen_decisions.evaluate("posebusters", saved)
    assert row["reason"] == "Needs criteria" and row["decision"] == "undecided"
    assert not screen_decisions.evaluate("posebusters", {**saved, "candidate_scope_unverified": True})
    assert not screen_decisions.evaluate("sequence_diversity", {"status": "reported", "cohort": {"count": 2}})
    assert not screen_decisions.evaluate("gravy", {**saved, "status": "reported"})


def test_snapshot_scope_and_original_decision_are_rechecked():
    report = _measurement("gravy", {"example_id": "one", "gravy": 0})
    record = _snapshot("gravy", report)
    assert not screen_decisions.recorded(record)
    selection = record["method_selection"]
    selection["candidate_decisions"] = screen_decisions.from_screen(record)
    assert screen_decisions.recorded(record)["gravy"][0]["decision"] == "pass"
    assert "gravy | pass" in screen_decisions.format_lines(record)[0]
    for edit in ({"skipped": {"gravy": "absent"}}, {"attempted": []}, {"selected": ["gravy", "gravy"]},
                 {"candidate_id": "foreign"}, {"recorded_evidence": {"gravy": report}}):
        assert not screen_decisions.recorded({"method_selection": {**selection, **edit}})
    report["samples"][0]["gravy"] = 1.0
    assert not screen_decisions.recorded(record)


def test_campaign_votes_keep_identity_conflicts_and_metric_disagreements_unresolved():
    a, b = "esmfold2", "opendde"
    record = _snapshot(a, _measurement(a, _row(a)))
    selection = record["method_selection"]
    assert screen_decisions.from_screen(record)[a][0]["decision"] == "pass"
    selection["selected"].append(b)
    selection["attempted"].append(b)
    selection["structure_measurements"][b] = _measurement(b, _row(b, design_sha256="c" * 64))
    results = screen_decisions.from_screen(record)
    assert [results[m][0]["decision"] for m in (a, b)] == ["undecided", "undecided"]
    selection["structure_measurements"][b] = _measurement(b, _row(b, meets_campaign_thresholds=False))
    assert screen_decisions.from_screen(record)[b][0]["decision"] == "undecided"


def test_toxscan_requires_validated_in_domain_calls_and_keeps_endpoints_separate(tmp_path):
    pytest.importorskip("rdkit")
    write_export(tmp_path, "one")
    receipt = toxscan.screen_run(tmp_path, "one")
    rows = screen_decisions.evaluate("toxscan", receipt, example="one")
    assert {r["endpoint"] for r in rows} == set(toxscan.CLASSIFICATIONS)
    by_name = {r["endpoint"]: r["decision"] for r in rows}
    assert by_name["Eye irritation"] == "fail" and by_name["Ames Mutagenicity"] == "pass"
    assert not screen_decisions.evaluate("toxscan", receipt, example="other")
    receipt["results"]["classifications"]["Eye irritation"] = "NO"
    assert not screen_decisions.evaluate("toxscan", receipt)
    write_export(tmp_path, "one", {"AD Analysis (AD: Applicability Domain)": "Out of AD"})
    row, = screen_decisions.evaluate("toxscan", toxscan.screen_run(tmp_path, "one"))
    assert row["decision"] == "undecided"


def test_cli_and_picker_agree_without_changing_main_verdict_or_raw_readings(tmp_path, monkeypatch):
    run = finished_run(tmp_path)
    (run / "generation.json").write_text('{"binder_kind":"protein"}')
    monkeypatch.setattr(screen_selection, "installations", lambda keys: dict.fromkeys(keys, True))
    # The fixture exercises physical measurements only. Installed external predictors are unrelated.
    monkeypatch.setattr(screen, "_apply_sequence_liability", lambda *args, **kwargs: (None, None))
    monkeypatch.setattr(screen, "_mhc_class_i_block", lambda *args, **kwargs: None)
    methods = ["gravy", "protein_charge"]
    prior = screen.screen_generation(run, binder_kind="protein", target_id="", screen_selection="explicit")
    assert "candidate_decisions" not in prior["method_selection"]
    panel = screen_panel.run(run, None, "explicit", methods)
    fresh = screen.screen_generation(run, binder_kind="protein", target_id="", screen_methods=methods)
    assert fresh["call"] == prior["call"] and fresh["ppi_pass"] == prior["ppi_pass"]
    saved = json.loads((run / "screen.json").read_text())
    expected = {r["id"]: r["candidate_decisions"] for r in panel}
    assert expected["gravy"][0]["decision"] in ("pass", "fail")
    assert expected["protein_charge"][0]["reason"] == "Needs criteria"
    assert screen_decisions.recorded(saved) == expected
    for item in panel:
        assert item["status"] == "reported"
        assert screen_decisions.cli_measurement(saved, item["id"]) == item["measurement"]
    assert any("protein_charge | undecided" in line for line in screen.format_screen_lines("", "", saved))


def test_rdkit_alerts_validate_each_property_against_its_own_record(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\none\tCCO\n")
    monkeypatch.setattr(screen_selection, "installations", lambda keys: dict.fromkeys(keys, True))
    row, = screen_panel.run(tmp_path, None, "explicit", ["ligand_alerts"])
    results = {r["endpoint"]: r for r in row["candidate_decisions"]}
    assert set(results) == {"structure_alerts", "mol_weight", "h_bond_donors", "h_bond_acceptors"}
    assert all(r["decision"] == "pass" for r in results.values())
    report = row["measurement"]
    report["samples"][0]["verdicts"]["mol_weight"]["threshold"] = 0
    after = {r["endpoint"]: r for r in screen_decisions.evaluate("ligand_alerts", report)}
    assert after["mol_weight"]["decision"] == "undecided"
    assert after["structure_alerts"] == results["structure_alerts"]
    assert not screen_decisions.replay("ligand_alerts", report, row["candidate_decisions"])
