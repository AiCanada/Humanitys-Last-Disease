"""A cell-response receipt must identify the chemical nomination actually used."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

from rfproteina.disease import cellgemma, screen_selection
from tests.test_disease_cellgemma import _manifest, _snapshot

HEADER = b"candidate_id\tsmiles\n"
WATER = HEADER + b"compound_01\tO\n"
ETHANOL = HEADER + b"compound_01\tCCO\n"


@pytest.fixture
def run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    model = tmp_path / "model"
    _snapshot(model)
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _manifest(tmp_path, perturbations=[{
        "kind": "small_molecule", "drug_name": "water", "concentration": "1 uM", "smiles": "O",
    }])
    return tmp_path


def _worker(run: Path, monkeypatch: pytest.MonkeyPatch, *, edit=None) -> None:
    monkeypatch.setattr(cellgemma, "inference_python", lambda: Path(sys.executable))
    monkeypatch.setattr(cellgemma, "worker_path", lambda: run / "unused.py")

    def replay(command, **_kwargs):
        job = json.loads(Path(command[command.index("--job") + 1]).read_text())
        if edit:
            edit()
        fields = ("prompt_sha256", "do_sample", "temperature", "max_new_tokens", "top_k", "top_p")
        payload = {key: job[key] for key in fields}
        payload.update(
            text="+GAPDH", prompt_token_count=60, generated_token_count=4, ended_with_stop_token=False,
            discarded_token_count=0, genes=[{"symbol": "GAPDH", "direction": "up", "model_rank": 0}],
        )
        Path(command[command.index("--out") + 1]).write_text(json.dumps(payload))
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(cellgemma.subprocess, "run", replay)


@pytest.mark.parametrize(("content", "source"), [
    (None, "manifest"),
    (WATER, "ligand_candidates.tsv"),
    (HEADER + b"unrelated\tCCO\n", "manifest"),
])
def test_receipt_identifies_exact_table_and_effective_source(run, monkeypatch, content, source):
    if content is not None:
        (run / "ligand_candidates.tsv").write_bytes(content)
    _worker(run, monkeypatch)
    result = cellgemma.SCREEN.run(run, "compound_01")
    assert result["status"] == "partial", result
    assert result["ligand_structure_source"] == source
    assert result["ligand_candidates_sha256"] == (hashlib.sha256(content).hexdigest() if content else None)


@pytest.mark.parametrize("content", [
    HEADER + b"compound_01\tO\ncompound_01\tCCO\n",
    HEADER + b"compound_01\t\n",
    HEADER + b"compound_01\tO\textra\n",
    b"name\tsmiles\ncompound_01\tO\n",
    HEADER + b"compound_01\t\xff\n",
])
def test_invalid_nomination_stops_picker_and_explicit_selection(run, content):
    (run / "ligand_candidates.tsv").write_bytes(content)
    choice, = screen_selection.plan(run, "ligand", example="compound_01", available={"cellgemma": True})
    assert not choice.applicable and "ligand_candidates.tsv" in choice.reason
    result = cellgemma.SCREEN.run(run, "compound_01")
    assert result["status"] == "untested" and "ligand_candidates.tsv" in result["blocker"]


@pytest.mark.parametrize("invalid", ["O comment", "O|metadata|", "O" * 4097])
def test_table_smiles_passes_the_same_checks_as_inline_smiles(run, invalid):
    manifest = run / "cellgemma.json"
    settings = json.loads(manifest.read_bytes())
    del settings["perturbations"][0]["smiles"]
    manifest.write_text(json.dumps(settings))
    (run / "ligand_candidates.tsv").write_bytes(HEADER + f"compound_01\t{invalid}\n".encode())
    result = cellgemma.SCREEN.run(run, "compound_01")
    assert result["status"] == "untested" and "SMILES" in result["blocker"]


@pytest.mark.parametrize(("before", "after"), [(WATER, ETHANOL), (None, ETHANOL), (WATER, None)])
def test_changed_added_or_removed_table_invalidates_worker_result(run, monkeypatch, before, after):
    table = run / "ligand_candidates.tsv"
    if before:
        table.write_bytes(before)
    _worker(run, monkeypatch, edit=(lambda: table.write_bytes(after)) if after else table.unlink)
    result = cellgemma.SCREEN.run(run, "compound_01")
    assert result["status"] == "untested" and "ligand_candidates.tsv changed" in result["blocker"]
    assert "genes" not in result


def test_nonchemical_measurement_does_not_consult_ligand_nominations(run, monkeypatch):
    _manifest(run, perturbations=[{"kind": "clinical", "treatment": "control"}])
    table = run / "ligand_candidates.tsv"
    table.write_bytes(b"invalid")
    _worker(run, monkeypatch, edit=table.unlink)
    result = cellgemma.SCREEN.run(run, "compound_01")
    assert result["status"] == "partial", result
    assert "ligand_candidates_sha256" not in result and "ligand_structure_source" not in result


def test_separate_compounds_keep_their_own_structures_and_match_the_selected_candidate(run):
    water = {"kind": "small_molecule", "drug_name": "water", "concentration": "1 uM", "smiles": "O"}
    ethanol = {"kind": "small_molecule", "drug_name": "ethanol", "concentration": "1 uM", "smiles": "CCO"}
    context = {"kind": "clinical", "treatment": "control"}
    settings = _manifest(run, perturbations=[ethanol, context, water])
    job = cellgemma.prepare_job(run, settings)
    assert job["ligand_provenance"]["ligand_structure_source"] == "manifest"
    (run / "ligand_candidates.tsv").write_bytes(WATER)
    job = cellgemma.prepare_job(run, settings)
    assert job["prompt"].split("\n\n")[1] == (
        "Drug name: ethanol\nDrug SMILES: CCO\nConcentration: 1 uM\ncontrol\n"
        "Drug name: water\nDrug SMILES: O\nConcentration: 1 uM"
    )
    assert job["ligand_provenance"]["ligand_structure_source"] == "manifest with nomination verified in ligand_candidates.tsv"
    (run / "ligand_candidates.tsv").write_bytes(HEADER + b"compound_01\tC\n")
    with pytest.raises(cellgemma.InputError, match="No drug in the manifest matches"):
        cellgemma.prepare_job(run, settings)


@pytest.mark.parametrize("table_present", [False, True])
def test_multidrug_description_cannot_inherit_one_candidate_for_a_missing_structure(run, table_present):
    if table_present:
        (run / "ligand_candidates.tsv").write_bytes(WATER)
    settings = _manifest(run, perturbations=[
        {"kind": "small_molecule", "drug_name": "water", "concentration": "1 uM", "smiles": "O"},
        {"kind": "small_molecule", "drug_name": "ethanol", "concentration": "1 uM"},
    ])
    with pytest.raises(cellgemma.InputError, match="explicit SMILES for each"):
        cellgemma.prepare_job(run, settings)


def test_mixed_description_can_inherit_structure_when_only_one_entry_is_a_molecule(run):
    (run / "ligand_candidates.tsv").write_bytes(WATER)
    settings = _manifest(run, perturbations=[
        {"kind": "clinical", "treatment": "control"},
        {"kind": "small_molecule", "drug_name": "water", "concentration": "1 uM"},
    ])
    job = cellgemma.prepare_job(run, settings)
    assert "Drug name: water\nDrug SMILES: O" in job["prompt"]
    assert job["ligand_provenance"]["ligand_structure_source"] == "ligand_candidates.tsv"
