"""Pin installed CellGemma reference pairs to a finished run at execution time."""

import hashlib
import json
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path

import pytest

from rfproteina.disease import cellgemma, screen_board, screen_input_files, screen_selection
from tests.test_disease_cellgemma import _snapshot


PROFILE = "sciplex.json"
SOURCE = "sciplex.source.json"
CANDIDATE = "vehicle"


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _manifest(run, **settings):
    manifest = {
        "candidate_id": CANDIDATE,
        "dataset": "sciplex",
        "perturbations": [{"kind": "small_molecule", "drug_name": "Ethanol", "concentration": "1 uM", "smiles": "CCO"}],
        **settings,
    }
    (run / "cellgemma.json").write_text(json.dumps(manifest), encoding="utf-8")
    return manifest


@pytest.fixture
def reference_run(tmp_path, monkeypatch):
    model = tmp_path / "snapshot"
    _snapshot(model)
    shutil.copytree(model / "decoders" / "tahoe", model / "decoders" / "sciplex")
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    controls = tmp_path / "controls"
    controls.mkdir()
    profile = b'{"genes":["MYC","TP53","GAPDH"], "expression":[1.5,0,4]}\r\n'
    (controls / PROFILE).write_bytes(profile)
    source = {"dataset": "sciplex", "gene_count": 3, "control_sha256": _digest(profile), "assay_matched": True}
    (controls / SOURCE).write_text(json.dumps(source, indent=2), encoding="utf-8")
    run = tmp_path / "finished"
    run.mkdir()
    _manifest(run)
    return run, controls


def _unexpected_measurement(*_args):
    pytest.fail("An invalid input reached inference")


def test_plan_only_reads_and_execution_pins_the_exact_pair(reference_run, monkeypatch):
    from rfproteina.disease import catalogue_methods, mcp_api

    run, controls = reference_run
    manifest = run / "cellgemma.json"
    old_manifest = manifest.read_bytes()
    settings = json.loads(old_manifest)
    (run / "generation.json").write_text('{"binder_kind":"ligand"}', encoding="utf-8")
    (run / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\n{CANDIDATE}\tCCO\n", encoding="utf-8")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(run))
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"cellgemma": True})
    choice, = screen_selection.plan(run, "ligand", example=CANDIDATE, available={"cellgemma": True})
    assert choice.applicable, choice.reason
    assert cellgemma.SCREEN.inputs(run, CANDIDATE)[1] == _digest(old_manifest)
    assert cellgemma.prepare_job(run, settings)["control_expression"] == [1.5, 0.0, 4.0]
    scope = {"directory": str(run)}
    candidate, = mcp_api.call_tool("plan_screening", scope)["candidates"]
    assert manifest.read_bytes() == old_manifest
    assert not (run / PROFILE).exists() and not (run / SOURCE).exists()

    # Freeze inference only. Exercise candidate selection, preparation, and the saved receipt.
    def measure(directory, selected):
        job = cellgemma.prepare_job(directory, selected)
        assert job["control_expression"] == [1.5, 0.0, 4.0]
        return {"status": "reported", "dataset": job["dataset"], "control_source": job["control_source"]}

    monkeypatch.setitem(catalogue_methods.BY_KEY, "cellgemma", replace(cellgemma.SCREEN, measure=measure))
    request = {**scope, "candidate_id": candidate["id"], "methods": ["cellgemma"]}
    result, = mcp_api.call_tool("run_selected_screens", request)["results"]
    assert result["status"] == "reported", result
    assert json.loads(manifest.read_bytes()) == {**settings, "control_file": PROFILE, "control_source_file": SOURCE}
    hashes = {}
    for key, name in (("control_file", PROFILE), ("control_source_file", SOURCE)):
        original = (controls / name).read_bytes()
        assert (run / name).read_bytes() == original
        hashes[key] = _digest(original)
    receipt = result["measurement"]
    assert receipt["manifest_sha256"] == _digest(manifest.read_bytes())
    assert receipt["input_sha256"] == hashes

    # A shared installation can change or disappear between separate invocations.
    pinned = {name: (run / name).stat().st_mtime_ns for name in (PROFILE, SOURCE, manifest.name)}
    (controls / PROFILE).write_bytes(b"new installation")
    (controls / SOURCE).unlink()
    second, = mcp_api.call_tool("run_selected_screens", request)["results"]
    assert second["status"] == "reported" and second["measurement"]["input_sha256"] == hashes
    assert pinned == {name: (run / name).stat().st_mtime_ns for name in pinned}


@pytest.mark.parametrize("name", [PROFILE, SOURCE])
def test_different_existing_run_file_is_preserved(reference_run, name):
    run, _ = reference_run
    (run / name).write_bytes(b"prior contents")
    before = {f.name: f.read_bytes() for f in run.iterdir()}
    result = replace(cellgemma.SCREEN, measure=_unexpected_measurement).run(run, CANDIDATE)
    assert result["status"] == "untested" and result["blocker"]
    assert {f.name: f.read_bytes() for f in run.iterdir() if f.name in (PROFILE, SOURCE, "cellgemma.json")} == before


@pytest.mark.parametrize(("name", "replacement"), [
    (SOURCE, None),
    (PROFILE, None),
    (SOURCE, b'{"dataset":"sciplex","gene_count":3,"control_sha256":"incorrect"}'),
    (SOURCE, b'{"dataset":"sciplex","gene_count":3,"dataset":"sciplex"}'),
    (PROFILE, b'{"genes":["TP53","MYC","GAPDH"],"expression":[0,1.5,4]}'),
])
def test_unusable_installation_leaves_run_intact(reference_run, name, replacement):
    run, controls = reference_run
    source = controls / name
    if replacement is None:
        source.unlink()
    else:
        source.write_bytes(replacement)
    manifest = (run / "cellgemma.json").read_bytes()
    choice, = screen_selection.plan(run, "ligand", example=CANDIDATE, available={"cellgemma": True})
    assert not choice.applicable and choice.reason
    result = replace(cellgemma.SCREEN, measure=_unexpected_measurement).run(run, CANDIDATE)
    assert result["status"] == "untested" and result["blocker"]
    assert (run / "cellgemma.json").read_bytes() == manifest
    assert not (run / PROFILE).exists() and not (run / SOURCE).exists()


@pytest.mark.parametrize(("overrides", "candidate"), [
    ({}, "somebody_else"),
    ({"control_file": "missing.json"}, CANDIDATE),
    ({"control_file": None}, CANDIDATE),
    ({"control_source_file": SOURCE}, CANDIDATE),
    ({"cell_index": 0}, CANDIDATE),
    ({"dataset": "tahoe"}, CANDIDATE),
])
def test_automatic_profile_never_replaces_an_explicit_selection(reference_run, overrides, candidate):
    run, _ = reference_run
    _manifest(run, **overrides)
    before = (run / "cellgemma.json").read_bytes()
    result = replace(cellgemma.SCREEN, measure=_unexpected_measurement).run(run, candidate)
    assert result["status"] == "untested" and result["blocker"]
    assert (run / "cellgemma.json").read_bytes() == before
    assert not (run / PROFILE).exists() and not (run / SOURCE).exists()


def test_explicit_control_works_even_with_invalid_installed_pair(reference_run):
    run, controls = reference_run
    _manifest(run, control_file="custom.json")
    (run / "custom.json").write_bytes(b'{"genes":["TP53","MYC","GAPDH"],"expression":[8,9,0]}')
    (controls / SOURCE).unlink()
    before = (run / "cellgemma.json").read_bytes()

    def measure(directory, settings):
        job = cellgemma.prepare_job(directory, settings)
        assert job["control_expression"] == [8.0, 9.0, 0.0]
        return {"status": "reported"}

    result = replace(cellgemma.SCREEN, measure=measure).run(run, CANDIDATE)
    assert result["status"] == "reported" and set(result["input_sha256"]) == {"control_file"}
    assert (run / "cellgemma.json").read_bytes() == before
    assert not (run / PROFILE).exists() and not (run / SOURCE).exists()


def test_source_receipt_drift_during_measurement_invalidates_the_screen(reference_run):
    run, _ = reference_run

    def change_source(directory, settings):
        with (directory / settings["control_source_file"]).open("ab") as stream:
            stream.write(b"\n")
        return {"status": "reported"}

    result = replace(cellgemma.SCREEN, measure=change_source).run(run, CANDIDATE)
    assert result["status"] == "untested" and "changed" in result["blocker"]


def test_cross_study_source_survives_measurement_and_display(reference_run, tmp_path, monkeypatch):
    run, controls = reference_run
    metadata = json.loads((controls / SOURCE).read_bytes())
    metadata.update(assay_matched=False, source_dataset="Tahoe reference")
    (controls / SOURCE).write_text(json.dumps(metadata), encoding="utf-8")

    worker = tmp_path / "fixture_worker.py"
    worker.write_text(
        "import json, sys\nfrom pathlib import Path\n"
        "job = json.loads(Path(sys.argv[sys.argv.index('--job') + 1]).read_bytes())\n"
        "fields = ('prompt_sha256', 'do_sample', 'temperature', 'max_new_tokens', 'top_k', 'top_p')\n"
        "payload = {field: job[field] for field in fields}\n"
        "payload.update(text='+GAPDH', prompt_token_count=15, generated_token_count=4, ended_with_stop_token=True, "
        "discarded_token_count=0, genes=[dict(symbol='GAPDH', direction='up', model_rank=0, "
        "predicted_expression=4.0, predicted_lfc=0.0)])\n"
        "Path(sys.argv[sys.argv.index('--out') + 1]).write_text(json.dumps(payload))\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(cellgemma, "inference_python", lambda: Path(sys.executable))
    monkeypatch.setattr(cellgemma, "worker_path", lambda: worker)

    receipt = cellgemma.SCREEN.run(run, CANDIDATE)
    assert receipt["status"] == "partial" and "withheld" in receipt["blocker"]
    assert receipt["genes"] == [{"symbol": "GAPDH", "direction": "up", "model_rank": 0}]
    assert receipt["first_lfc"] is None
    source_digest = _digest((controls / SOURCE).read_bytes())
    assert receipt["control_source_sha256"] == receipt["input_sha256"]["control_source_file"] == source_digest
    mean_file = tmp_path / "snapshot" / "decoders" / "sciplex" / "mean_delta_global.json"
    assert receipt["mean_delta_global_sha256"] == _digest(mean_file.read_bytes())
    assert receipt["control_assay_matched"] is False and receipt["control_source_dataset"] == "Tahoe reference"
    explanation = " ".join(screen_board.catalogue_result_lines("cellgemma", receipt))
    assert "another study" in explanation and "Tahoe reference" in explanation


def test_concurrent_executions_pin_identical_inputs(reference_run):
    run, controls = reference_run
    screen = replace(cellgemma.SCREEN, measure=lambda directory, settings: {"status": "reported"})
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lambda _: screen.run(run, CANDIDATE), range(4)))
    assert all(result["status"] == "reported" for result in results), results
    for result in results:
        assert result["manifest_sha256"] == _digest((run / "cellgemma.json").read_bytes())
        assert result["input_sha256"] == {
            "control_file": _digest((controls / PROFILE).read_bytes()),
            "control_source_file": _digest((controls / SOURCE).read_bytes()),
        }


def test_failed_manifest_update_rolls_back_only_files_it_created(reference_run, monkeypatch):
    run, controls = reference_run
    manifest = run / "cellgemma.json"
    original = manifest.read_bytes()
    (run / SOURCE).write_bytes((controls / SOURCE).read_bytes())

    with monkeypatch.context() as patch:
        def fail_replace(staged, target):
            assert target == manifest and staged.is_file()
            raise PermissionError("manifest write failed")

        patch.setattr(cellgemma.os, "replace", fail_replace)
        result = replace(cellgemma.SCREEN, measure=_unexpected_measurement).run(run, CANDIDATE)

    assert result["status"] == "untested" and result["blocker"]
    assert manifest.read_bytes() == original and not (run / PROFILE).exists()
    assert (run / SOURCE).read_bytes() == (controls / SOURCE).read_bytes()
    retry = replace(cellgemma.SCREEN, measure=lambda *_: {"status": "reported"}).run(run, CANDIDATE)
    assert retry["status"] == "reported" and (run / PROFILE).read_bytes() == (controls / PROFILE).read_bytes()


def test_manual_manifest_edit_survives_control_publication(reference_run, monkeypatch):
    run, controls = reference_run
    manifest = run / "cellgemma.json"
    edited = {**json.loads(manifest.read_bytes()), "seed": 42}
    manual_bytes = json.dumps(edited, indent=2).encode("utf-8")
    publish = screen_input_files.publish_new_files

    @contextmanager
    def edit_after_publication(directory, pending, *, prefix):
        with publish(directory, pending, prefix=prefix):
            for name in (PROFILE, SOURCE):
                assert (run / name).read_bytes() == (controls / name).read_bytes()
            manifest.write_bytes(manual_bytes)
            yield

    monkeypatch.setattr(screen_input_files, "publish_new_files", edit_after_publication)
    result = replace(cellgemma.SCREEN, measure=_unexpected_measurement).run(run, CANDIDATE)
    assert result["status"] == "untested" and "changed" in result["blocker"]
    assert manifest.read_bytes() == manual_bytes
    assert not (run / PROFILE).exists() and not (run / SOURCE).exists()
