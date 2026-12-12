"""Exercise refolding through finished-run and individual-selection entry points."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from rfproteina.disease import binder_refolds, screen, screen_panel, screen_selection


@pytest.fixture()
def run_directory(tmp_path, monkeypatch):
    from rfproteina.disease import binder_refold_metrics

    (tmp_path / "generation.json").write_text('{"binder_kind":"protein"}')
    samples = tmp_path / "inference_samples"
    samples.mkdir()
    for name in ("binder_0", "binder_1", "monomer"):
        (samples / f"{name}_generated.cif").write_text("data_fixture\n")
    metrics = tmp_path / "inference_metrics"
    metrics.mkdir()
    (metrics / "per_example_metrics.csv").write_text(
        "example_id,chain_of_interest\nbinder_0,B\nbinder_1,B\nmonomer,B\n"
    )
    monkeypatch.setattr(binder_refold_metrics, "chain_sequences", lambda path: (
        {"B": "GM"} if path.name.startswith("monomer") else {"A": "QG", "B": "GM", "C": "KG"}
    ))
    return tmp_path


@pytest.fixture()
def predictors(monkeypatch):
    calls = []

    def predict(method, design, output_dir, *, binder_chain, target_chains, run_dir):
        assert binder_chain == "B" and target_chains == ("A", "C")
        assert design.is_relative_to(run_dir) and output_dir.is_relative_to(run_dir)
        calls.append((method, design.name))
        if method == "opendde" and design.name.startswith("binder_1"):
            raise RuntimeError("external runtime failed")
        (output_dir / "prediction.cif").write_text("data_result\n")
        return {
            "method": method, "status": "scored", "prediction": "prediction.cif",
            "metrics": {"ipsae_min": 0.5, "iptm": 0.5,
                        "target_aligned_binder_ca_rmsd": 2.2 if method == "esmfold2" else 2.19},
        }

    provider = SimpleNamespace(installed=lambda method: True, missing_msa=lambda *args: None,
                               run_binder_refold=predict)
    monkeypatch.setattr(binder_refolds, "_provider", lambda method: provider)
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: dict.fromkeys(
        binder_refolds.METHODS if keys is None else keys, True,
    ))
    return calls


@pytest.mark.parametrize("kind", ["protein", "peptide"])
def test_three_refolds_are_selectable_on_first_and_reopened_runs(run_directory, predictors, monkeypatch, kind):
    from rfproteina.disease import mcp_api, ui

    (run_directory / "generation.json").write_text(json.dumps({"binder_kind": kind}))
    monkeypatch.setattr(ui, "load_key_slots", lambda: {})
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(run_directory))
    methods = ("esmfold2", "boltz2_msa", "opendde")

    def select_refolds(page):
        for key in methods:
            assert f'name="{ui.SCREENING_FIELD}" value="{key}" data-recommended checked' in page
        return {ui.SCREENING_FIELD: list(methods)}

    assert ui.OptionPanel(select_refolds).choose_screens(run_directory, kind) == methods
    session = ui.BrowserSession(opener=lambda _: None)
    session.note_validation_runs((run_directory,), standalone=True)
    select_refolds(session.done_page())
    candidate = next(c for c in screen_panel.candidates_for(run_directory) if c.example_id == "binder_0")
    scope = {"directory": str(run_directory), "candidate_id": candidate.key}
    plan = mcp_api.call_tool("plan_screening", scope)
    assert {item["id"] for item in plan["methods"] if item["recommended"]} == set(methods)
    assert not predictors
    result = mcp_api.call_tool("run_selected_screens", {**scope, "methods": list(methods)})
    assert {row["id"] for row in result["results"]} == set(methods)
    assert sorted(predictors) == sorted((key, "binder_0_generated.cif") for key in methods)


def test_scoped_screen_picker_runs_all_three_and_keeps_receipts(run_directory, predictors):
    candidate = next(c for c in screen_panel.candidates_for(run_directory) if c.example_id == "binder_1")
    results = screen_panel.run(run_directory, candidate.key, "explicit", binder_refolds.METHODS)
    by_id = {row["id"]: row for row in results}
    assert set(by_id) == set(binder_refolds.METHODS)
    assert sorted(predictors) == sorted((method, "binder_1_generated.cif") for method in binder_refolds.METHODS)
    assert by_id["opendde"]["status"] == "untested"
    for key in ("esmfold2", "boltz2_msa"):
        assert by_id[key]["measurement"]["measured"] == 1
    receipts = list((run_directory / "binder_refolds").rglob("screen_result.json"))
    assert len(receipts) == 2
    for path in receipts:
        row = json.loads(path.read_text())
        assert row["example_id"] == "binder_1"
        assert row["meets_campaign_thresholds"] == (row["method"] == "boltz2_msa")
        assert (run_directory / row["artifacts_directory"] / row["prediction"]).is_file()
    assert not list((run_directory / "binder_refolds").rglob(".pending-*"))


def test_generation_screen_records_a_mixed_batch_and_honours_opt_out(run_directory, predictors, monkeypatch):
    monkeypatch.setattr(screen, "_sample_measurements", lambda *args, **kwargs: ([], [], []))
    args = {"binder_kind": "protein", "target_id": "", "screen_selection": "explicit"}
    result = screen.screen_generation(run_directory, **args, screen_methods=["esmfold2"])
    refold = result["method_selection"]["structure_measurements"]["esmfold2"]
    assert (refold["status"], refold["attempted"], refold["measured"]) == ("partial", 3, 2)
    assert [(r["example_id"], r["blocker"]) for r in refold["samples"] if r["status"] == "untested"] == [
        ("monomer", "protein_binder_and_target_chains_required")
    ]
    count = len(predictors)
    result = screen.screen_generation(run_directory, **args)
    assert not result["method_selection"]["structure_measurements"] and len(predictors) == count
    assert "binder_refold_summary" not in result["method_selection"]


def test_cli_reports_per_design_votes_and_reopens_older_receipts(run_directory, predictors, capsys):
    from rfproteina.disease.cli import main

    options = [flag for method in binder_refolds.METHODS for flag in ("--screen-method", method)]
    assert main(["--screen", str(run_directory), "--binder-kind", "protein", *options]) == 0
    printed = capsys.readouterr().out
    expected = [
        "Two-of-three binder screen | 1/3 passed (33.3%), 0 failed, 2 unresolved.",
        '  "binder_0"  pass  | ESMFold2 fail, Boltz-2 with MSA pass, OpenDDE pass',
        '  "binder_1"  unresolved  | ESMFold2 fail, Boltz-2 with MSA pass, OpenDDE untested',
        '  "monomer"  unresolved  | ESMFold2 untested, Boltz-2 with MSA untested, OpenDDE untested',
    ]
    assert all(line in printed for line in expected)
    path = run_directory / "screen.json"
    record = json.loads(path.read_text())
    summary = record["method_selection"].pop("binder_refold_summary")
    assert summary["counts"] == {"pass": 1, "fail": 0, "unresolved": 2}
    path.write_text(json.dumps(record))
    calls = len(predictors)
    assert screen.screen_lines_for_directory(run_directory)[-4:] == expected
    original = path.read_bytes()
    assert main(["refold-summary", str(run_directory)]) == 0
    assert capsys.readouterr().out.splitlines() == expected
    assert len(predictors) == calls and path.read_bytes() == original


@pytest.mark.parametrize(("saved", "message"), [
    (None, "No screen.json"),
    ("{", "Could not read a valid screen.json"),
    ('{"call":"untested"}', "no binder refold selection or measurements"),
])
def test_read_only_refold_summary_explains_missing_evidence(tmp_path, saved, message, capsys):
    from rfproteina.disease.cli import main

    if saved is not None:
        (tmp_path / "screen.json").write_text(saved)
    assert main(["refold-summary", str(tmp_path)]) == 1
    output = capsys.readouterr()
    assert message in output.err and not output.out


@pytest.mark.parametrize("prior_result", [False, True])
def test_inventory_interruption_preserves_completed_results(run_directory, predictors, monkeypatch, prior_result):
    designs = binder_refolds._designs

    def interrupted(directory, example):
        if prior_result:
            yield next(designs(directory, "binder_0"))
        raise OSError("inventory interrupted")

    monkeypatch.setattr(binder_refolds, "_designs", interrupted)
    report = binder_refolds.screen_run(run_directory, "esmfold2")
    assert report["blocker"] == "protein_complex_inputs_unavailable"
    assert (report["status"], report["attempted"], report["measured"]) == (
        ("partial", 1, 1) if prior_result else ("untested", 0, 0)
    )
    assert [row["example_id"] for row in report["samples"]] == (["binder_0"] if prior_result else [])


@pytest.mark.parametrize("method", ["esmfold2", "boltz2_msa", "opendde"])
def test_cli_refolds_only_the_named_candidate(run_directory, predictors, method):
    from rfproteina.disease.cli import main

    assert main([
        "--screen", str(run_directory), "--binder-kind", "protein",
        "--screen-method", method, "--screen-candidate", "binder_0",
    ]) == 0
    assert predictors == [(method, "binder_0_generated.cif")]
    record = json.loads((run_directory / "screen.json").read_text())
    selection = record["method_selection"]
    assert selection["candidate_id"] == "binder_0" and selection["attempted"] == [method]
    assert [row["example_id"] for row in selection["binder_refold_summary"]["samples"]] == ["binder_0"]
    assert len(record["samples"]) == 3


def test_cli_refold_rejects_a_mixed_run_wide_selection(run_directory, predictors):
    from rfproteina.disease.cli import main

    assert main([
        "--screen", str(run_directory), "--binder-kind", "protein", "--screen-candidate", "binder_0",
        "--screen-method", "esmfold2", "--screen-method", "ca_rmsd",
    ]) == 2
    assert not predictors
    assert not (run_directory / "screen.json").exists()


def test_provider_blocker_is_preserved_in_saved_receipt(run_directory, predictors, monkeypatch):
    provider = binder_refolds._provider("esmfold2")
    predict = provider.run_binder_refold

    def blocked(*args, **kwargs):
        return {**predict(*args, **kwargs), "blocker": "incomplete_artifacts", "meets_campaign_thresholds": True}

    monkeypatch.setattr(provider, "run_binder_refold", blocked)
    report = binder_refolds.screen_run(run_directory, "esmfold2", example="binder_0")
    assert report["measured"] == 0 and report["status"] == "untested"
    row, = report["samples"]
    assert row["status"] == "untested" and row["blocker"] == "incomplete_artifacts"
    assert "meets_campaign_thresholds" not in row
    assert json.loads((run_directory / row["artifacts_directory"] / "screen_result.json").read_text()) == row


def test_failed_runtime_probe_keeps_candidate_inventory(run_directory, predictors, monkeypatch):
    def broken_probe(method):
        raise RuntimeError("runtime path could not be resolved")

    monkeypatch.setattr(binder_refolds, "installed", broken_probe)
    report = binder_refolds.screen_run(run_directory, "esmfold2")
    assert (report["status"], report["attempted"], report["measured"]) == ("untested", 3, 0)
    assert report["blocker"] == "runtime_probe_failed"
    assert {r["example_id"]: r["blocker"] for r in report["samples"]} == {
        "binder_0": "runtime_probe_failed", "binder_1": "runtime_probe_failed",
        "monomer": "protein_binder_and_target_chains_required",
    }
    assert not predictors
    with pytest.raises(ValueError, match="Unknown protein refolding screen"):
        binder_refolds.screen_run(run_directory, "typo")


def test_unreadable_path_after_inventory_only_blocks_that_candidate(run_directory, predictors, monkeypatch):
    inventory = binder_refolds._inventory(run_directory)
    monkeypatch.setattr(binder_refolds, "_inventory", lambda _directory: inventory)
    first = run_directory / "inference_samples/binder_0_generated.cif"
    resolve = Path.resolve

    def unreadable(path, *args, **kwargs):
        if path == first:
            raise OSError("path no longer accessible")
        return resolve(path, *args, **kwargs)

    monkeypatch.setattr(Path, "resolve", unreadable)
    assert binder_refolds.missing_input(run_directory, "binder_0", method="esmfold2") == "structure_path_unavailable"
    assert binder_refolds.missing_input(run_directory, method="esmfold2") is None
    report = binder_refolds.screen_run(run_directory, "esmfold2")
    assert (report["status"], report["attempted"], report["measured"]) == ("partial", 3, 1)
    assert [r["example_id"] for r in report["samples"]] == ["binder_0", "binder_1", "monomer"]
    assert report["samples"][0]["blocker"] == "structure_path_unavailable"
    assert predictors == [("esmfold2", "binder_1_generated.cif")]
