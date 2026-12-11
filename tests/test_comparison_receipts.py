import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import pytest

from scripts import comparison_receipts as receipts


def record(status="reported", **fields):
    return {"design_id": "case-1", "protocol": {"fixture": 1}, "status": status, **fields}


def test_concurrent_writers_preserve_reported_receipt(tmp_path):
    path = tmp_path / "nested" / "result.json"
    statuses = ["failed", "untested", "reported", "failed", "untested", "failed"]
    ready = Barrier(len(statuses))

    def publish(status):
        ready.wait(timeout=10)
        receipts.write_json(path, record(status))

    with ThreadPoolExecutor(len(statuses)) as pool:
        list(pool.map(publish, statuses))
    assert json.loads(path.read_bytes()) == record()
    assert not list(path.parent.glob("*.tmp"))


@pytest.mark.parametrize(
    "raw",
    [
        b"[",
        b"[]",
        b"{}",
        b"\xff",
        b'{"design_id":"case-1","status":"reported"}',
        b'{"design_id":"case-1","protocol":{"fixture":1},"status":"failed","status":"reported"}',
        b'{"design_id":"case-1","protocol":{"fixture":1},"status":"reported","x":NaN}',
    ],
)
def test_invalid_existing_evidence_survives(tmp_path, raw):
    path = tmp_path / "result.json"
    path.write_bytes(raw)
    with pytest.raises(ValueError, match="invalid receipt result.json"):
        receipts.write_json(path, record())
    assert path.read_bytes() == raw


@pytest.mark.parametrize(
    "changed",
    [
        {"design_id": "case-2"},
        {"protocol": {"fixture": 2}},
        {"method": "other"},
        {"oracle": "other"},
    ],
)
def test_foreign_evidence_survives_even_a_reported_write(tmp_path, changed):
    path = tmp_path / "result.json"
    existing = record(method="first", oracle="first")
    receipts.write_json(path, existing)
    with pytest.raises(ValueError, match="identity or protocol"):
        receipts.write_json(path, {**existing, **changed})
    assert json.loads(path.read_bytes()) == existing


@pytest.mark.parametrize("changed", [True, 1.0])
def test_protocol_preserves_json_number_types(tmp_path, changed):
    path = tmp_path / "result.json"
    receipts.write_json(path, record(protocol={"fixture": {"value": 1}}))
    old = path.read_bytes()
    with pytest.raises(ValueError, match="identity or protocol"):
        receipts.write_json(path, record(protocol={"fixture": {"value": changed}}))
    assert path.read_bytes() == old
    assert not list(tmp_path.glob("*.tmp"))


def test_legacy_selection_does_not_change_method_identity(tmp_path):
    path = tmp_path / "result.json"
    protocol = {"model": "boltz2", "msa": "msa_server"}
    existing = record(protocol={**protocol, "selection": "previous cohort"})
    receipts.write_json(path, existing)
    receipts.write_json(path, record("untested", protocol=protocol))
    assert json.loads(path.read_bytes()) == existing
    current = record(protocol=protocol, provenance="verified")
    receipts.write_json(path, current)
    assert json.loads(path.read_bytes()) == current


def test_legacy_failure_can_be_upgraded_for_its_original_design(tmp_path):
    path = tmp_path / "result.json"
    old = {"status": "failed", "design_id": "case-1", "design": "inputs/a", "error": "interrupted"}
    path.write_text(json.dumps(old), encoding="utf-8")
    with pytest.raises(ValueError, match="identity or protocol"):
        receipts.write_json(path, record(method="esmfold2", design="inputs/b"))
    current = record(method="esmfold2", design="inputs/a")
    receipts.write_json(path, current)
    receipts.write_json(path, dict(current, status="failed"))
    assert json.loads(path.read_bytes()) == current


def test_gpu_probe_keeps_its_legacy_schema(tmp_path):
    path = tmp_path / "result.json"
    probe = {"method": "esmfold2_cuda_bf16_probe", "design_id": "case-1", "geometry_status": "measured"}
    receipts.write_json(path, probe)
    receipts.write_json(path, dict(probe, geometry_status="untested"))
    assert json.loads(path.read_bytes()) == probe
    with pytest.raises(ValueError, match="identity or protocol"):
        receipts.write_json(path, record())


def test_interrupted_publication_preserves_prior_receipt_and_removes_temp(tmp_path, monkeypatch):
    path = tmp_path / "result.json"
    receipts.write_json(path, record("untested"))
    previous = path.read_bytes()

    def interrupted(source, target):
        assert json.loads(Path(source).read_bytes()) == record()
        raise OSError("interrupted")

    monkeypatch.setattr(receipts.os, "replace", interrupted)
    with pytest.raises(OSError, match="interrupted"):
        receipts.write_json(path, record())
    assert path.read_bytes() == previous
    assert not list(tmp_path.glob("*.tmp"))
