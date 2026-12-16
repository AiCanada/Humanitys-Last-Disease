"""Boundary tests for optional verified providers. No prediction substitutes qualify an installation."""

import json
import subprocess
from dataclasses import replace

import pytest

from rfproteina.disease import catalogue_history, local_screens, mcp_api, screen_board, screen_selection
from rfproteina.disease.catalogue_screen import InputError


def ligand_run(directory):
    (directory / "generation.json").write_text('{"binder_kind":"ligand"}')
    (directory / "ligand_candidates.tsv").write_text(
        "candidate_id\tsmiles\none\tCCO\ninvalid\tinvalid\ntwo\tCCO\ndup\tC\ndup\tCO\n"
    )


def chain_run(directory, sequence="AGPQVLSCTEFYKRHIDNMW", polymer="polypeptide(L)"):
    (directory / "generation.json").write_text('{"binder_kind":"protein"}')
    metrics = directory / "inference_metrics"
    metrics.mkdir()
    (metrics / "per_example_metrics.csv").write_text("example_id,chain_of_interest\none,A\n")
    samples = directory / "inference_samples"
    samples.mkdir()
    (samples / "one_generated.cif").write_text(
        "data_example\n#\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n"
        "_entity_poly.pdbx_strand_id\n_entity_poly.pdbx_seq_one_letter_code_can\n"
        f"1 {polymer} A {sequence}\n#\n"
    )


@pytest.mark.parametrize("provider", local_screens.SCREENS, ids=lambda p: p.key)
def test_installed_verified_applicable_and_selected_are_distinct(tmp_path, monkeypatch, provider):
    key, kind = provider.key, provider.kinds[0]
    monkeypatch.setenv("HUMAN_SCREENING_ROOT", str(tmp_path / "empty"))
    (ligand_run if kind == "ligand" else chain_run)(tmp_path)

    def plan(available, example="one", selected_kind=kind):
        choice, = screen_selection.plan(tmp_path, selected_kind, available={key: available}, example=example)
        return choice

    assert not provider.installed()
    assert not plan(False).recommended
    assert not plan(True, "absent").applicable
    assert not plan(True, "one", "ligand" if kind != "ligand" else "protein").applicable
    assert provider.run(tmp_path, "one")["status"] == "untested"
    if provider.blocked:
        assert provider.blocked in plan(False).reason and not plan(True).recommended
        return
    assert plan(True).recommended
    assert screen_selection.select([plan(True)], "explicit", [key]) == (key,)
    assert screen_selection.select([plan(True)], "explicit", []) == ()
    if kind == "ligand":
        assert not plan(True, "invalid").applicable and not plan(True, "dup").applicable
        rows = provider.inputs(tmp_path, None)
        assert [r.name for r in rows if not r.blocker] == ["one", "two"]


def test_verification_does_not_survive_a_model_change(tmp_path, monkeypatch):
    monkeypatch.setenv("HUMAN_SCREENING_ROOT", str(tmp_path))
    provider = replace(local_screens.BY_KEY["bbbscope"], assets=("checkpoint",))
    provider.python.parent.mkdir(parents=True)
    provider.python.write_bytes(b"")
    provider.python.chmod(0o700)
    (provider.root / "environment.lock").write_text("package==1")
    asset = provider.root / "checkpoint"
    asset.write_text("one")
    assert not provider.installed()
    record = {"status": "verified", "identity": provider.identity(), "comparisons": 1}
    (provider.root / "verified.json").write_text(json.dumps(record))
    assert provider.installed()
    asset.write_text("different")
    assert not provider.installed()


@pytest.mark.parametrize("provider", [p for p in local_screens.SCREENS if not p.blocked], ids=lambda p: p.key)
def test_timeout_and_mismatched_response_do_not_create_a_reading(tmp_path, monkeypatch, provider):
    (ligand_run if provider.kinds == ("ligand",) else chain_run)(tmp_path)
    monkeypatch.setattr(local_screens.LocalScreen, "installed", lambda self: True)
    monkeypatch.setattr(local_screens.LocalScreen, "identity", lambda self: {})

    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired("worker", 1)

    monkeypatch.setattr(local_screens.LocalScreen, "invoke", timeout)
    result = provider.run(tmp_path, "one")
    assert result["status"] == "untested" and "timed out" in result["blocker"]
    monkeypatch.setattr(local_screens.LocalScreen, "invoke", lambda *_: [{"index": 3}])
    with pytest.raises(InputError, match="mismatched"):
        provider.evaluate(provider.inputs(tmp_path, "one"))
    monkeypatch.setattr(local_screens.LocalScreen, "invoke", lambda *_: [{"index": 0, "values": {}}])
    with pytest.raises(InputError, match="invalid measurement"):
        provider.evaluate(provider.inputs(tmp_path, "one"))


def test_rna_does_not_silently_become_dna(tmp_path):
    chain_run(tmp_path, "ACGT" * 10, "polyribonucleotide")
    with pytest.raises(InputError):
        local_screens.BY_KEY["flps"].inputs(tmp_path, "one")


@pytest.mark.parametrize("polymer", ["polypeptide(D)", "polyribonucleotide", "?"])
def test_unknown_or_incompatible_polymer_is_never_an_unmodified_peptide(tmp_path, polymer):
    chain_run(tmp_path, "ACGT" * 10, polymer)
    for key in ("picalculax", "metapredict", "aiki_sol"):
        with pytest.raises(InputError):
            local_screens.BY_KEY[key].inputs(tmp_path, "one")


def test_unsupported_peptide_modifications_and_truncation(tmp_path):
    chain_run(tmp_path, "A" * 1021)
    with pytest.raises(InputError, match="truncate"):
        local_screens.BY_KEY["aiki_sol"].inputs(tmp_path, "one")
    file = tmp_path / "inference_samples/one_generated.cif"
    file.write_text(file.read_text().replace("1 polypeptide(L) A " + "A" * 1021,
                                            "_entity_poly.pdbx_seq_one_letter_code\n1 polypeptide(L) A M (MSE)"))
    with pytest.raises(InputError):
        local_screens.BY_KEY["picalculax"].inputs(tmp_path, "one")


def test_dna_uses_the_declared_polymer_and_preserves_positions(tmp_path):
    chain_run(tmp_path, "ACGT" * 10, "polydeoxyribonucleotide")
    row, = local_screens.BY_KEY["flps"].inputs(tmp_path, "one")
    assert row.kind == "dna" and row.value == "ACGT" * 10


def test_profile_must_cover_the_exact_input(tmp_path, monkeypatch):
    chain_run(tmp_path)
    provider = local_screens.BY_KEY["metapredict"]
    truncated = [{"index": 0, "values": {"length": 1, "disorder": [0.5]}}]
    monkeypatch.setattr(local_screens.LocalScreen, "invoke", lambda *_: truncated)
    with pytest.raises(InputError, match="invalid measurement"):
        provider.evaluate(provider.inputs(tmp_path, "one"))


@pytest.mark.parametrize("key", ["flps", "ocular_toxicity_qsar"])
def test_retired_local_providers_keep_metadata_without_starting_a_worker(tmp_path, monkeypatch, key):
    provider = local_screens.BY_KEY[key]
    monkeypatch.setattr(local_screens.LocalScreen, "inputs", lambda *_: pytest.fail("opened retired inputs"))
    assert provider not in local_screens.SCREENS
    assert screen_selection.plan(tmp_path, provider.kinds[0], available={key: True}) == ()
    report = provider.run(tmp_path, "one")
    assert report["status"] == "untested"
    assert report["blocker"] == (provider.blocked or "retired_no_signal")


def test_ocular_tables_cannot_unlock_or_supply_measurements(tmp_path, monkeypatch):
    from rfproteina.disease import generation_screen_results

    provider = local_screens.BY_KEY["ocular_toxicity_qsar"]
    key = provider.key
    ligand_run(tmp_path)
    monkeypatch.setenv("HUMAN_SCREENING_ROOT", str(tmp_path))
    provider.root.mkdir()
    (provider.root / "verified.json").write_text('{"status":"verified","comparisons":8076}')
    forged = {"method": key, "status": "reported", "samples": [{"candidate_id": "one"}]}
    (tmp_path / f"{key}.json").write_text(json.dumps(forged))
    assert screen_selection.installations({key}) == {key: False}
    assert screen_selection.plan(tmp_path, "ligand", available={key: True}) == ()
    assert provider.run(tmp_path, "one")["blocker"] == provider.blocked
    selected = {"prepared_measurements": {key: forged}}
    projected = mcp_api._method_selection_view(selected, {})["prepared_measurements"][key]
    assert projected == {"status": "untested", "method": key, "blocker": provider.blocked}
    report = {"method_selection": selected, "samples": []}
    assert provider.blocked in screen_board.catalogue_snapshot_html(report)
    assert generation_screen_results.screen_readings(report, None)[-1].details == (provider.blocked,)


def test_real_disorder_pdf_and_rejected_damaged_receipts(tmp_path, monkeypatch):
    from pypdf import PdfReader

    from rfproteina.disease import cli, generation_screen_results, local_screen_readings

    provider = local_screens.BY_KEY["metapredict"]
    if not provider.installed():
        pytest.skip(provider.requirement)
    chain_run(tmp_path)
    (tmp_path / "generation.json").write_text(
        '{"binder_kind":"protein","disease_name":"Example panel","target_id":"example"}'
    )
    discover = screen_selection.installations
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: discover({provider.key}))
    assert cli.main(["--screen", str(tmp_path), "--screen-method", provider.key, "--generation-pdf",
                     "--log-file", str(tmp_path / "cli.log")]) == 0
    pdf, = (tmp_path / "generation-reports").glob("*.pdf")
    text = " ".join(" ".join(page.extract_text().split()) for page in PdfReader(pdf).pages)
    assert "Disorder at residues 1-5" in text and "residues 16-20" in text
    report = json.loads((tmp_path / "screen.json").read_text())
    selection = report["method_selection"]
    block = selection["prepared_measurements"][provider.key]
    assert local_screen_readings.valid_record(provider.key, block)
    block["samples"][0]["values"]["disorder"].pop()
    assert not local_screen_readings.valid_record(provider.key, block)
    assert local_screen_readings.INCOMPLETE in screen_board.catalogue_snapshot_html(report)
    assert generation_screen_results.screen_readings(report, None)[-1].outcome == "untested"
    projected = mcp_api._method_selection_view(selection, report)["prepared_measurements"][provider.key]
    assert projected["status"] == "untested" and "samples" not in projected


def test_native_picker_history_roundtrip_when_available(tmp_path, monkeypatch):
    provider = local_screens.BY_KEY["bbbscope"]
    if not provider.installed():
        pytest.skip("BBBScope has no verified installation on this host")
    ligand_run(tmp_path)
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    scope = {"directory": str(tmp_path)}
    live = mcp_api.call_tool("run_selected_screens", {**scope, "methods": [provider.key], "save_history": True})
    row, = live["results"]
    assert row["status"] == "partial"
    history, = mcp_api.call_tool("read_screening_history", scope)["results"]
    assert row["measurement"]["samples"] == history["measurement"]["samples"]
    stored, = catalogue_history.latest(tmp_path, None)
    report = {"method_selection": {"prepared_measurements": {provider.key: stored["measurement"]}}}
    html = screen_board.catalogue_snapshot_html(report, "two")
    assert "probability" in html and "one —" not in html and "two —" in html


@pytest.mark.parametrize("provider", [p for p in local_screens.SCREENS if not p.blocked], ids=lambda p: p.key)
def test_verified_candidate_across_interfaces(tmp_path, monkeypatch, provider):
    from rfproteina.disease import cli, generation_screen_results, local_screen_readings, screen_panel, ui

    if not provider.installed():
        pytest.skip(provider.requirement)
    key = provider.key
    (ligand_run if provider.kinds == ("ligand",) else chain_run)(tmp_path)
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    discover = screen_selection.installations
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: discover({key}))
    candidate, = [c for c in screen_panel.candidates_for(tmp_path) if c.example_id == "one"]
    choice, = screen_panel.choices_for(tmp_path, candidate.key)
    assert choice.recommended
    assert cli.main(["--screen", str(tmp_path), "--screen-method", key, "--screen-candidate", "one",
                     "--log-file", str(tmp_path / "cli.log")]) == 0
    report = json.loads((tmp_path / "screen.json").read_text())
    selection = report["method_selection"]
    assert selection["candidate_id"] == "one" and selection["attempted"] == [key]
    measured = selection["prepared_measurements"][key]
    assert measured["status"] == "reported" and local_screen_readings.valid_record(key, measured)
    assert mcp_api._method_selection_view(selection, report)["prepared_measurements"][key]["samples"] == (
        measured["samples"]
    )
    scope = {"directory": str(tmp_path), "candidate_id": candidate.key}
    live, = mcp_api.call_tool("run_selected_screens", {**scope, "methods": [key], "save_history": True})["results"]
    restored, = mcp_api.call_tool("read_screening_history", scope)["results"]
    for row in (live, restored):
        assert row["status"] == "reported"
        for field in ("samples", "candidate_id", "revision", "assets_sha256", "manifest_sha256"):
            assert row["measurement"][field] == measured[field]
        assert row["measurement"]["corpus_provenance"]["model"] == key
    assert "Screening result" in ui._scientific_result_detail(live)
    assert "Saved screening result" in ui._scientific_result_detail(restored)
    assert not catalogue_history.latest(tmp_path, None)
    snapshot = screen_board.catalogue_snapshot_html(report, "one")
    readings = generation_screen_results.screen_readings(report, None)
    fields = tuple(local_screen_readings.fields(key, measured["samples"][0]["values"]))
    assert any(row.method == f"Prepared / {key}" and row.details == fields for row in readings)
    assert fields[0] in snapshot
    if key == "metapredict":
        assert "residues 1-5" in snapshot and "residues 16-20" in snapshot
