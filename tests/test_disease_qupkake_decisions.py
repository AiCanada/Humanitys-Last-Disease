"""QupKake availability on controlled receipts only. No model or quantum calculation runs."""

from copy import deepcopy

import pytest
from rdkit import Chem

from rfproteina.disease import ligand_reports, mcp_api, screen_board, screen_panel, screen_selection
from rfproteina.disease import qupkake as pka
from rfproteina.disease import qupkake_worker as worker
from rfproteina.disease import screen_decisions as sd

METHOD = "qupkake"
ENDPOINT = "qupkake_prediction_availability"


def _state(smiles, states):
    mol = Chem.MolFromSmiles(smiles)
    for atom in mol.GetAtoms():
        atom.SetIntProp("_q_parent", atom.GetIdx() + 1)
    return worker._state(mol, states)


@pytest.fixture(autouse=True)
def _fixture_worker(monkeypatch):
    def run(smiles, tautomerize):
        if smiles == "CCO":
            return {"status": "untested", "sites": [], "blocker": "conformer_embedding_failed"}
        assert smiles in ("CN", "CC")
        states = {}
        initial = _state(smiles, states)
        result = {
            "status": "no_sites", "sites": [], "rejected_nominations": [], "failed_site_heads": [],
            "input_state_id": initial, "selected_state_id": initial, "states": states,
            "tautomers_considered": 1 if tautomerize else None,
            "provider": {
                "revision": worker.REVISION, "xtb": "6.4.1", "device": "cpu",
                "packages": dict(worker._VERSIONS), "code_sha256": worker._CODE_DIGEST,
                "asset_sha256": dict(worker._ASSETS),
            },
        }
        if smiles == "CN":
            result.update(status="predicted", sites=[{
                "method": pka.METHOD, "kind": "basic", "endpoint": pka.ENDPOINT, "unit": "pKa",
                "status": "predicted", "micro_pka": 0.0, "site_atom_map": 2, "atomic_number": 7,
                "nominated_atom_maps": [2], "deprotonated_state_id": initial,
                "protonated_state_id": _state("C[NH3+]", states),
            }])
        assert pka._valid_report(result)
        return result

    monkeypatch.setattr(pka, "_run", run)


def _report(*nominations, source="candidate_table"):
    return pka.profile(nominations, source=source)


def _record(report, decisions, name=None):
    selection = {"selected": [METHOD], "attempted": [METHOD], "candidate_decisions": {METHOD: decisions}}
    if name is not None:
        selection["candidate_id"] = name
    return {"method_selection": selection, METHOD: report}


@pytest.mark.parametrize(("drawing", "status", "decision"), [
    ("CN", "predicted", "pass"), ("CC", "no_sites", "fail"),
])
def test_completed_site_search_and_private_replay(drawing, status, decision):
    report = _report(("first", drawing))
    original = deepcopy(report)
    assert report["status"] == "complete" and report["compounds"][0]["status"] == status
    rows = sd.evaluate(METHOD, report, example="first")
    row, = rows
    assert (row["candidate_id"], row["endpoint"], row["decision"], row["basis"]) == (
        "first", ENDPOINT, decision, "approved",
    )
    saved = _record(report, rows, "first")
    assert sd.recorded(saved) == {METHOD: rows}
    assert decision in sd.format_lines(saved)[0]
    html = screen_board.catalogue_snapshot_html(saved)
    assert "QupKake checks prediction availability" in html and f'data-decision="{decision}"' in html
    public = mcp_api._verdict(saved, include_record=True)
    for view in (public, public["record"]):
        assert view["method_selection"]["candidate_decisions"] == {METHOD: rows}
        assert "structures" not in view[METHOD] and ligand_reports.visible_report(report, view[METHOD])
        assert not sd.evaluate(METHOD, view[METHOD])
        assert not sd.recorded(view)
    assert report == original
    assert not sd.recorded(_record(report, [dict(row, reason="stale")]))
    assert not sd.recorded(_record(report, []))
    assert not sd.recorded(_record(report, rows, "other"))
    assert not sd.replay(METHOD, report, rows, example="other")
    for field in ("attempted", "selected"):
        changed = deepcopy(saved)
        changed["method_selection"][field] = []
        assert not sd.recorded(changed)


@pytest.mark.parametrize("value", [-1.5, 0.0, 9.25])
def test_partial_compound_keeps_a_finite_prediction_and_exposes_missing_coverage(value):
    report = _report(("first", "CN"))
    compound, = report["compounds"]
    compound["sites"][0]["micro_pka"] = value
    compound.update(status="partial", failed_site_heads=[{"kind": "acidic", "blocker": "invalid_site_head_output"}])
    report["status"] = "partial"
    row, = sd.evaluate(METHOD, report)
    assert (row["decision"], row["basis"]) == ("pass", "approved")
    assert "Partial coverage" in row["reason"]
    assert "Partial coverage" in screen_board.catalogue_snapshot_html(_record(report, [row]))
    compound["sites"][0]["micro_pka"] = value + 0.25
    assert not sd.replay(METHOD, report, [row])


def test_mixed_batch_joins_aliases_by_compound_id_and_keeps_errors_separate():
    report = _report(("first", "CN"), ("no-sites", "CC"), ("alias", "NC"), ("error", "CCO"),
                     ("invalid", "C.C"), ("dup", "CN"), ("dup", "CC"))
    assert report["status"] == "partial" and report["unique_compounds"] == 3
    first, _, alias = report["inputs"][:3]
    assert first["compound_id"] == alias["compound_id"]
    assert first["source_atom_indices_by_map"] != alias["source_atom_indices_by_map"]
    report["compounds"].reverse()
    rows = sd.evaluate(METHOD, report)
    assert {row["candidate_id"]: row["decision"] for row in rows} == {
        "first": "pass", "alias": "pass", "no-sites": "fail", "error": "undecided", "invalid": "undecided",
    }
    assert all(row["basis"] == "none" for row in rows if row["decision"] == "undecided")
    assert not sd.evaluate(METHOD, report, example="first")
    assert sd.recorded(_record(report, rows)) == {METHOD: rows}


@pytest.mark.parametrize("blocker", [
    "conformer_embedding_failed", "qupkake_worker_failed", "qupkake_runtime_unavailable",
    "qupkake_timeout", "qupkake_worker_invalid_report", "qupkake_response_identity_mismatch",
])
def test_errors_never_imply_an_empty_site_search(blocker):
    report = _report(("first", "CCO"))
    report["blocker"] = report["compounds"][0]["blocker"] = blocker
    assert report["status"] == "untested" and report["compounds_without_enumerated_sites"] == 0
    row, = sd.evaluate(METHOD, report)
    assert (row["decision"], row["basis"]) == ("undecided", "none")
    if blocker == "conformer_embedding_failed":
        assert "conformer" in row["reason"]
    assert not sd.evaluate(METHOD, dict(report, compounds_without_enumerated_sites=1))


@pytest.mark.parametrize("failure", ["head", "site"])
def test_an_attempt_with_no_usable_prediction_preserves_the_error(failure):
    report = _report(("first", "CC" if failure == "head" else "CN"))
    compound, = report["compounds"]
    if failure == "head":
        compound["failed_site_heads"] = [{"kind": "basic", "blocker": "invalid_site_head_output"}]
        blocker = "site_head_incomplete"
    else:
        site, = compound["sites"]
        del site["micro_pka"]
        site.update(status="untested", blocker="invalid_regression_output")
        blocker = "no_attributable_site_prediction"
    compound.update(status="untested", blocker=blocker)
    report.update(status="untested", blocker=blocker, compounds_with_predictions=0,
                  compounds_without_enumerated_sites=0, predicted_sites=0)
    row, = sd.evaluate(METHOD, report)
    assert (row["decision"], row["basis"]) == ("undecided", "none")
    assert sd.recorded(_record(report, [row])) == {METHOD: [row]}


@pytest.mark.parametrize(("field", "value"), [
    ("method", "wrong"), ("endpoint", "other"), ("revision", "0" * 40), ("unit", "pH"),
    ("source", "run_ligand"), ("embedding_seed", -1), ("tautomerize", 0), ("corpus_provenance", {}),
    ("candidate_scope_unverified", True), ("candidate_id", "other"), ("input_warning", "conflict"),
    ("attempted", True), ("unique_compounds", 2), ("compounds_with_predictions", 1),
    ("compounds_without_enumerated_sites", True), ("predicted_sites", 1), ("status", "partial"),
    ("blocker", "qupkake_timeout"), ("provider", {}), ("structures", {}), ("compounds", []),
])
def test_malformed_summary_cannot_be_an_authorized_absence(field, value):
    report = _report(("first", "CC"))
    rows = sd.evaluate(METHOD, report)
    report[field] = value
    assert not sd.evaluate(METHOD, report)
    assert not sd.recorded(_record(report, rows))


def test_no_sites_requires_an_unblocked_worker_response_and_matching_provenance():
    report = _report(("first", "CC"))
    compound, = report["compounds"]
    for change in (
        {"compound_id": "missing"}, {"method": "foreign"}, {"blocker": "qupkake_timeout"},
        {"failed_site_heads": [{"kind": "basic", "blocker": "invalid_site_head_output"}]},
        {"rejected_nominations": [{"kind": "basic", "blocker": "invalid_microstate_valence"}]},
        {"sites": [{}]}, {"selected_state_id": "unknown"}, {"input_state_id": "unknown"},
    ):
        assert not sd.evaluate(METHOD, dict(report, compounds=[{**compound, **change}]))
    assert not sd.evaluate(METHOD, dict(report, compounds=[compound, compound]))
    for key, value in (("asset_sha256", {}), ("code_sha256", "0" * 64), ("packages", {}), ("device", "cuda")):
        provider = {**report["provider"], key: value}
        assert not sd.evaluate(METHOD, dict(report, provider=provider))
    for order in ([], [0, 0], [0, True], [-1, 1]):
        altered = dict(report["inputs"][0], source_atom_indices_by_map=order)
        assert not sd.evaluate(METHOD, dict(report, inputs=[altered]))
    single = _report(("run_ligand", "CC"), source="run_ligand")
    assert sd.evaluate(METHOD, single)[0]["decision"] == "fail"
    assert not sd.evaluate(METHOD, single, example="run_ligand")
    assert sd.evaluate(METHOD, _report(("first", "CC"), source="sdf"), example="first")[0]["decision"] == "fail"


def test_deleted_prediction_and_leftover_conjugate_state_cannot_manufacture_absence():
    report = _report(("first", "CN"))
    rows = sd.evaluate(METHOD, report)
    report["compounds"][0].update(status="no_sites", sites=[])
    report.update(compounds_with_predictions=0, compounds_without_enumerated_sites=1, predicted_sites=0)
    assert not sd.evaluate(METHOD, report)
    assert not sd.replay(METHOD, report, rows)


def test_predictions_require_a_finite_value_and_consistent_atom_and_state_evidence():
    original = _report(("first", "CN"))
    rows = sd.evaluate(METHOD, original)
    for change in (
        {"micro_pka": float("nan")}, {"micro_pka": float("inf")}, {"micro_pka": True},
        {"micro_pka": 10**400}, {"unit": "pH"}, {"blocker": "invalid_regression_output"},
        {"site_atom_map": 99}, {"nominated_atom_maps": [0]}, {"atomic_number": 6},
        {"protonated_state_id": "missing"},
    ):
        report = deepcopy(original)
        report["compounds"][0]["sites"][0].update(change)
        assert not sd.evaluate(METHOD, report)
        assert not sd.replay(METHOD, report, rows)
    key = original["inputs"][0]["compound_id"]
    state_id = original["compounds"][0]["input_state_id"]
    for field, value in (("atom_mapped_smiles", "CC"), ("formal_charge", 1), ("smiles", "CC")):
        report = deepcopy(original)
        report["structures"][key]["states"][state_id][field] = value
        assert not sd.replay(METHOD, report, rows)
    report = deepcopy(original)
    report["structures"][key]["canonical_input_smiles"] = "CC"
    assert not sd.replay(METHOD, report, rows)


@pytest.mark.parametrize("name", ["first", "ACDEFGHIKLMNPQRST"])
def test_panel_and_saved_views_withhold_decisions_for_redacted_ids(tmp_path, monkeypatch, name):
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\n{name}\tCN\n")
    (tmp_path / "qupkake.json").write_text("{}")
    monkeypatch.setattr(screen_selection, "installations", lambda keys: dict.fromkeys(keys, True))
    row, = screen_panel.run(tmp_path, None, "explicit", [METHOD])
    report = pka.screen_run(tmp_path, kind="ligand")
    rows = sd.evaluate(METHOD, report)
    assert rows and "structures" not in row["measurement"]
    expected = rows if name == "first" else []
    assert row.get("candidate_decisions", []) == expected
    public = mcp_api._verdict(_record(report, rows), include_record=True)
    for view in (public, public["record"]):
        assert "structures" not in view[METHOD]
        assert ligand_reports.visible_report(report, view[METHOD]) == bool(expected)
        assert view["method_selection"].get("candidate_decisions", {}).get(METHOD, []) == expected
