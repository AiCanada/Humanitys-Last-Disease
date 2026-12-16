"""PK-Sim reports retain attribution after the standalone screen is retired."""

import json

import pytest

from rfproteina.disease import mcp_api, pksim, pksim_runtime, screen, screen_assays, screen_panel, screen_selection
from rfproteina.disease.validation_checks import candidate_validation_plan
from scripts import screen_extras


def test_retired_screen_cannot_probe_or_run_from_a_finished_directory(tmp_path, monkeypatch, capsys):
    run = tmp_path / "run"
    samples = run / "inference_samples"
    samples.mkdir(parents=True)
    for name in ("candidate_a", "candidate_b"):
        (samples / f"{name}_generated.cif").write_text("data_example\n")
    (run / "generation.json").write_text('{"binder_kind":"ligand"}')
    (run / pksim.MANIFEST).write_text("{}")
    (run / "toxicology.tsv").write_text("axis\tnm\ncyp2d6\t10\n")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))

    def unexpected(*args, **kwargs):
        pytest.fail("A retired PK-Sim provider was accessed")

    monkeypatch.setattr(pksim_runtime, "installed", unexpected)
    monkeypatch.setattr(pksim, "readiness", unexpected)
    monkeypatch.setattr(pksim, "measure", unexpected)
    assert screen_selection.installations({"pksim"}) == {"pksim": False}
    for kind in ("ligand", "protein"):
        assert screen_selection.plan(run, kind, available={"pksim": True}) == ()
    baseline = screen.screen_generation(run, binder_kind="ligand", target_id="", screen_selection="explicit")
    assert baseline["toxicology"]["cyp2d6"]["measurement"] == 10
    assert baseline["toxicology"]["cyp2d6"]["units"] == "nM"
    assert "pksim" not in baseline["method_selection"]["attempted"]
    original = (run / "screen.json").read_bytes()
    candidates, _ = candidate_validation_plan((run,), None)
    assert {c.example_id for c in candidates} == {"candidate_a", "candidate_b"}
    for candidate in candidates:
        with pytest.raises(ValueError, match="Retired screening methods.*pksim"):
            mcp_api.call_tool(
                "run_selected_screens", {"directory": str(run), "candidate_id": candidate.key, "methods": ["pksim"]}
            )
    with pytest.raises(SystemExit) as stopped:
        screen_extras.main(["pksim", str(run), "--candidate", "candidate_a"])
    assert stopped.value.code == 2 and "was retired" in capsys.readouterr().err
    for nominated in (True, False):
        if not nominated:
            (run / pksim.MANIFEST).unlink()
        with pytest.raises(ValueError, match="Retired screening methods.*pksim"):
            screen.screen_generation(run, binder_kind="ligand", target_id="", screen_methods=["pksim"])
        assert (run / "screen.json").read_bytes() == original
        assert screen_assays.safe_measure(run, "pksim", None) == {
            "method": "pksim", "status": "untested", "blocker": "retired_no_signal",
        }


@pytest.mark.parametrize("scope", ["run", "candidate"])
def test_archived_identity_exemptions_do_not_extend_to_unverified_saved_records(scope):
    sample = {
        "candidate_id": "candidate_a", "status": "simulated",
        "compound_inchikey": "IGTYILLPRJOVFY-UHFFFAOYSA-N",
        "model_sha256": "a" * 64, "export_sha256": "b" * 64,
    }
    report = {
        "method": "pksim", "scope": scope, "status": "simulated", "simulated": 1, "attempted": 1,
        "samples": [sample],
    }
    # The original trusted provider projection preserved the chemical ID.
    assert screen_panel._redact_fresh_assay("pksim", report)["samples"] == [sample]
    archived = {"method_selection": {"prepared_measurements": {"pksim": report}}}
    response = mcp_api._verdict(archived, include_record=True)
    for view in (response, response["record"]):
        saved = view["method_selection"]["prepared_measurements"]["pksim"]
        assert saved["scope"] == scope and saved["status"] == "simulated"
        assert "[sequence omitted]" in saved["samples"][0]["compound_inchikey"]
        assert sample["compound_inchikey"] not in json.dumps(saved)


@pytest.mark.parametrize("status", ["partial", "untested"])
def test_archived_incomplete_reports_preserve_status_without_enabling_standalone(status, tmp_path, capsys):
    saved = {"method_selection": {"prepared_measurements": {"pksim": {"method": "pksim", "status": status}}}}
    result = mcp_api._verdict(saved, include_record=True)
    for view in (result, result["record"]):
        assert view["method_selection"]["prepared_measurements"]["pksim"]["status"] == status
    with pytest.raises(SystemExit) as stopped:
        screen_extras.main(["pksim", str(tmp_path)])
    assert stopped.value.code == 2 and "was retired" in capsys.readouterr().err
