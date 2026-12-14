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
