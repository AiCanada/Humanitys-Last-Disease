"""Check decoder reference identity before a control can enter screening."""

import hashlib
import json
import os
import shutil
from pathlib import Path

import pytest

from rfproteina.disease import cellgemma, screen_selection
from rfproteina.disease.catalogue_screen import InputError
from scripts import build_cellgemma_controls as builder
from tests.test_disease_cellgemma import _snapshot


@pytest.fixture
def references(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path, Path]:
    model = tmp_path / "snapshot"
    _snapshot(model)
    decoder = model / "decoders" / "sciplex"
    shutil.copytree(model / "decoders" / "tahoe", decoder)
    mean = decoder / "mean_delta_global.json"
    mean.write_bytes(b'{"Alpha":0.1,"BETA":0.2}')
    controls = tmp_path / "controls"
    controls.mkdir()
    profile = b'{"genes":["ALPHA","beta"],"expression":[2,1]}'
    (controls / "sciplex.json").write_bytes(profile)
    (controls / "sciplex.source.json").write_text(json.dumps({
        "dataset": "sciplex", "gene_count": 2, "control_sha256": hashlib.sha256(profile).hexdigest(),
    }), encoding="utf-8")
    run = tmp_path / "run"
    run.mkdir()
    (run / "cellgemma.json").write_text(json.dumps({
        "candidate_id": "sample", "dataset": "sciplex", "perturbations": [{"kind": "clinical", "treatment": "control"}],
    }), encoding="utf-8")
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    monkeypatch.setattr(builder, "DECODERS", {"sciplex": "small_molecule"})
    return run, controls, mean


def _blocker(run: Path) -> str:
    choice, = screen_selection.plan(run, "ligand", example="sample", available={"cellgemma": True})
    assert not choice.applicable
    return choice.reason


@pytest.mark.parametrize(("document", "reason"), [
    ('{"Alpha":0,"BETA":0,"Alpha":1}', "duplicate"),
    ('{"alpha":0,"BETA":0,"ALPHA":0}', "repeat"),
    ('{"ALPHA":' + "1" + "0" * 350 + ',"BETA":0}', "finite"),
    ("[" * 1200 + "]" * 1200, "JSON"),
])
def test_malformed_decoder_mean_blocks_builder_and_picker(
    references: tuple[Path, Path, Path], document: str, reason: str
) -> None:
    run, _, mean = references
    mean.write_text(document, encoding="utf-8")
    assert reason in _blocker(run)
    assert builder.main(["--check"]) == 1


@pytest.mark.parametrize("field", ["mean_delta_sha256", "mean_delta_global_sha256"])
def test_recorded_mean_digest_is_bound_to_the_values_actually_read(
    references: tuple[Path, Path, Path], field: str
) -> None:
    run, controls, mean = references
    source = controls / "sciplex.source.json"
    record = json.loads(source.read_bytes())
    raw = mean.read_bytes()
    record[field] = hashlib.sha256(raw).hexdigest()
    source.write_text(json.dumps(record), encoding="utf-8")
    assert builder.main(["--check"]) == 0
    settings, _ = cellgemma.SCREEN.measurement_inputs(run, "sample")
    assert cellgemma.prepare_job(run, settings)["mean_delta_global_sha256"] == record[field]
    # Same gene order, byte length and restored mtime. Only the numerical baseline changes.
    before = mean.stat()
    mean.write_bytes(raw.replace(b"0.1", b"0.7"))
    os.utime(mean, ns=(before.st_atime_ns, before.st_mtime_ns))
    assert builder.main(["--check"]) == 1
    assert field in _blocker(run)


@pytest.mark.parametrize("symbol", ["A B", " A", "A\nB", "\u017fYMBOL"])
def test_invalid_gene_tokens_are_rejected_before_uppercasing(symbol: str) -> None:
    with pytest.raises(InputError, match="gene"):
        cellgemma._gene_list([symbol], "fixture")
    with pytest.raises(InputError, match="gene"):
        cellgemma._expression_lookup({symbol: 1})


def test_finite_inputs_cannot_produce_an_infinite_baseline(references: tuple[Path, Path, Path]) -> None:
    run, _, mean = references
    mean.write_bytes(b'{"ALPHA":1e308,"BETA":0}')
    (run / "custom.json").write_bytes(b'{"genes":["BETA","ALPHA"],"expression":[1,1e308]}')
    manifest = run / "cellgemma.json"
    settings = json.loads(manifest.read_bytes())
    settings["control_file"] = "custom.json"
    manifest.write_text(json.dumps(settings), encoding="utf-8")
    assert "baseline" in _blocker(run)
