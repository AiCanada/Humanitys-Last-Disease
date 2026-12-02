"""Verify external control pairs and preserve them across repeated builder invocations."""

import hashlib
import json

import pytest

from scripts import build_cellgemma_controls as builder


@pytest.fixture
def destination(tmp_path, monkeypatch):
    model = tmp_path / "model"
    model.mkdir()
    (model / "controls_sample.json").write_text(json.dumps({
        "tahoe": {"genes": ["ALPHA", "BETA"], "cells": [{"expression": [1, 2], "cell_id": "reference"}]},
    }))
    for dataset in ("l1000", "sciplex"):
        panel = model / "decoders" / dataset
        panel.mkdir(parents=True)
        (panel / "mean_delta_global.json").write_text('{"Alpha":0,"BETA":0}')
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    monkeypatch.setattr(builder, "DECODERS", dict.fromkeys(("tahoe", "l1000", "sciplex")))
    return tmp_path / "controls"


def external_pair(folder, dataset, *, digest=True):
    folder.mkdir(exist_ok=True)
    raw = b'{"genes": ["ALPHA", "BETA"], "expression": [-1.25, 0]}'
    (folder / f"{dataset}.json").write_bytes(raw)
    metadata = {"dataset": dataset, "gene_count": 2, "expression_source": "external control"}
    if digest:
        metadata["control_sha256"] = hashlib.sha256(raw).hexdigest()
    (folder / f"{dataset}.source.json").write_text(json.dumps(metadata))


def test_complete_external_pairs_verify_without_bulk_sources_or_modifications(destination, capsys):
    external_pair(destination, "l1000")
    external_pair(destination, "sciplex", digest=False)
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in destination.iterdir()}
    assert builder.main(["--check", "--output-dir", str(destination)]) == 0
    assert builder.main([]) == 0
    assert "verified 2 of 2" in capsys.readouterr().out
    assert before == {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in destination.iterdir()}


def test_check_does_not_create_missing_directory_and_default_builds_only_absent_pairs(destination):
    assert builder.main(["--check"]) == 1
    assert not destination.exists()
    external_pair(destination, "l1000")
    raw = (destination / "l1000.json").read_bytes()
    assert builder.main([]) == 0
    assert (destination / "l1000.json").read_bytes() == raw
    metadata = json.loads((destination / "sciplex.source.json").read_text())
    assert metadata["control_sha256"] == hashlib.sha256((destination / "sciplex.json").read_bytes()).hexdigest()
    assert builder.main(["--check"]) == 0


@pytest.mark.parametrize(("filename", "content", "reason"), [
    ("l1000.source.json", None, "incomplete pair"),
    ("l1000.json", None, "incomplete pair"),
    ("l1000.json", '{"genes":["ALPHA","BETA"],"expression":[0,true]}', "finite number"),
    ("l1000.json", '{"genes":["ALPHA","BETA"],"expression":[0,1e1000]}', "finite number"),
    ("l1000.json", '{"genes":["ALPHA","BETA"],"expression":[0]}', "expression"),
    ("l1000.json", '{"genes":["BETA","ALPHA"],"expression":[1,2]}', "order"),
    ("l1000.json", '{"genes":["BETA","OTHER"],"expression":[1,2]}', "panel"),
    ("l1000.source.json", '{"dataset":"sciplex","gene_count":2}', "dataset"),
    ("l1000.source.json", '{"dataset":"l1000","gene_count":true}', "gene_count"),
    ("l1000.source.json", '{"dataset":"l1000","gene_count":2,"control_sha256":"bad"}', "control_sha256"),
    ("l1000.source.json", '[]', "dataset"),
])
def test_invalid_pair_prevents_build_and_is_left_intact(destination, capsys, filename, content, reason):
    external_pair(destination, "l1000")
    target = destination / filename
    if content is None:
        target.unlink()
    else:
        target.write_text(content)
    state = {p: p.read_bytes() for p in destination.iterdir()}
    assert builder.main([]) == 1
    assert builder.main(["--check"]) == 1
    assert reason in capsys.readouterr().err
    assert {p: p.read_bytes() for p in destination.iterdir()} == state


def test_new_publication_cannot_clobber_a_control_created_after_scan(destination):
    destination.mkdir()
    winner = destination / "l1000.json"
    winner.write_bytes(b"newer bytes")
    with pytest.raises(FileExistsError):
        builder._write_new_pair(destination, "l1000", {}, {"dataset": "l1000"})
    assert winner.read_bytes() == b"newer bytes"
    assert not (destination / "l1000.source.json").exists()
