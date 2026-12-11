"""Campaign coverage is based on the current, attributed per-design receipts."""

import json
from pathlib import Path

import pytest

from rfproteina.disease.campaign_receipts import receipt_counts


def _write(directory: Path, design_id: str, status: str, **labels: object) -> None:
    path = directory / (design_id.replace(":", "_") + ".json")
    path.write_text(json.dumps({"design_id": design_id, "status": status, **labels}), encoding="utf-8")


def test_status_buckets_match_the_manifest_and_method(tmp_path: Path) -> None:
    _write(tmp_path, "one:1", "reported", method="reader")
    _write(tmp_path, "two", "untested", protocol={"oracle": "reader"})
    _write(tmp_path, "three", "failed", oracle="reader", protocol={"oracle": "reader"})
    _write(tmp_path, "four", "failed", error="worker stopped")
    _write(tmp_path, "five", "reported", method="another")
    _write(tmp_path, "foreign", "reported", method="reader")
    (tmp_path / "foreign.json").replace(tmp_path / "six.json")
    _write(tmp_path, "extra", "reported", method="reader")
    (tmp_path / "ALL_DONE").touch()
    ids = ["one:1", "two", "three", "one:1", "four", "five", "six", "absent"]
    assert receipt_counts(ids, tmp_path, "reader") == {
        "reported": 1,
        "failed": 1,
        "untested": 1,
        "missing": 1,
        "invalid": 2,
        "unattributed": 1,
    }


@pytest.mark.parametrize(
    "raw",
    [
        b'{"design_id":"selected","status":"reported","method":"reader","oracle":"other"}',
        b'{"design_id":"selected","status":"reported","method":"reader","protocol":{"method":"other"}}',
        b'{"design_id":"selected","status":"reported","method":"other","method":"reader"}',
        b'{"design_id":"selected","status":"reported","method":null}',
        b'{"design_id":"selected","status":"running","method":"reader"}',
        b'{"design_id":"selected","status":[],"method":"reader"}',
        b'{"design_id":"selected","status":"reported","method":"reader","protocol":[]}',
        b'{"design_id":"selected","status":"reported","method":"reader","v":NaN}',
        b'{"design_id":',
        b"[]",
        b"\xff",
    ],
)
def test_invalid_receipt_is_distinct_from_an_absent_one(tmp_path: Path, raw: bytes) -> None:
    (tmp_path / "selected.json").write_bytes(raw)
    counts = receipt_counts(["selected", "absent"], tmp_path, "reader")
    assert counts["invalid"] == counts["missing"] == 1
    assert sum(counts.values()) == 2


def test_ambiguous_and_unsafe_filenames_never_bind_a_design(tmp_path: Path) -> None:
    _write(tmp_path, "a:b", "reported", method="reader")
    _write(tmp_path, "case", "reported", method="reader")
    (tmp_path / "directory.json").mkdir()
    ids = ["a:b", "a_b", "case", "CASE", "../outside", r"other\file", "NUL", "directory"]
    assert receipt_counts(ids, tmp_path, "reader")["invalid"] == len(ids)


def test_empty_selection_and_required_method(tmp_path: Path) -> None:
    counts = receipt_counts([], tmp_path, "reader")
    assert counts and not any(counts.values())
    with pytest.raises(ValueError, match="method"):
        receipt_counts(["expected"], tmp_path, " ")


def test_unavailable_shard_is_distinct_from_individual_missing_receipts(tmp_path: Path) -> None:
    _write(tmp_path, "a", "reported", method="reader")
    with pytest.raises(FileNotFoundError):
        receipt_counts(["a"], [tmp_path, tmp_path / "missing"], "reader")
    with pytest.raises(NotADirectoryError):
        receipt_counts([], tmp_path / "a.json", "reader")


def test_shards_count_disjoint_and_equivalent_receipts_once(tmp_path: Path) -> None:
    shard = tmp_path / "shard"
    shard.mkdir()
    _write(tmp_path, "a", "reported", method="reader")
    _write(shard, "b", "untested", method="reader")
    (shard / "a.json").write_text('{ "method":"reader", "status":"reported", "design_id":"a" }')
    counts = receipt_counts(["a", "b", "absent"], [shard, tmp_path, shard], "reader")
    assert counts["reported"] == counts["untested"] == counts["missing"] == 1
    assert sum(counts.values()) == 3


def test_conflicting_retries_have_no_preferred_directory(tmp_path: Path) -> None:
    shard = tmp_path / "shard"
    shard.mkdir()
    _write(tmp_path, "a", "reported", method="reader", sample=1)
    _write(shard, "a", "reported", method="reader", sample=True)
    _write(tmp_path, "b", "failed", method="reader")
    _write(shard, "b", "reported", method="reader")
    _write(tmp_path, "c", "reported", method="reader")
    (shard / "c.json").write_text("{")
    for directories in ([tmp_path, shard], [shard, tmp_path]):
        counts = receipt_counts(["a", "b", "c"], directories, "reader")
        assert counts["invalid"] == sum(counts.values()) == 3


def test_cli_compares_sharded_receipt_numbers_without_rounding(tmp_path: Path, capsys) -> None:
    from rfproteina.disease.campaign_status import main

    manifest = tmp_path / "jobs.jsonl"
    manifest.write_text('{"design_id":"case"}\n', encoding="utf-8")
    shard = tmp_path / "shard"
    shard.mkdir()
    body = '{"design_id":"case","status":"reported","method":"reader","metrics":[{"value":%s}]}'
    (tmp_path / "case.json").write_text(body % "0.100000000000000001", encoding="utf-8")
    args = [
        str(manifest),
        "--root",
        str(tmp_path),
        "--receipts",
        "reader",
        str(tmp_path),
        "--receipts",
        "reader",
        str(shard),
    ]
    for token, expected in (
        ("0.100000000000000002", "invalid"),
        ("1.00000000000000001e-1", "reported"),
        ('"0.100000000000000001"', "invalid"),
    ):
        (shard / "case.json").write_text(body % token, encoding="utf-8")
        assert main(args) == 0
        counts = json.loads(capsys.readouterr().out)["method_receipts"]["reader"]
        assert counts[expected] == sum(counts.values()) == 1


@pytest.mark.parametrize("number", ["1e400", "-1e400"])
def test_numeric_overflow_is_invalid_even_with_one_shard(tmp_path: Path, number: str) -> None:
    body = '{"design_id":"case","status":"reported","method":"reader","value":%s}'
    (tmp_path / "case.json").write_text(body % number, encoding="utf-8")
    shard = tmp_path / "empty"
    shard.mkdir()
    for sources in ([tmp_path], [tmp_path, shard]):
        counts = receipt_counts(["case"], sources, "reader")
        assert counts["invalid"] == sum(counts.values()) == 1


@pytest.mark.parametrize(("geometry", "expected"), [("measured", "reported"), ("untested", "untested")])
def test_historical_gpu_probe_reports_only_its_own_method(tmp_path: Path, geometry: str, expected: str) -> None:
    method = "esmfold2_cuda_bf16_probe"
    record = {"method": method, "design_id": "case:1", "geometry_status": geometry}
    (tmp_path / "case_1.json").write_text(json.dumps(record))
    assert receipt_counts(["case:1"], tmp_path, method)[expected] == 1
    assert receipt_counts(["case:1"], tmp_path, "esmfold2")["invalid"] == 1


@pytest.mark.parametrize(
    "changes",
    [
        {"status": None},
        {"protocol": {}},
        {"method": "another"},
        {"geometry_status": "unknown"},
        {"oracle": "another"},
        {"design_id": "wrong"},
    ],
)
def test_statusless_receipts_require_the_historical_schema(tmp_path: Path, changes: dict) -> None:
    method = "esmfold2_cuda_bf16_probe"
    record = {"method": method, "design_id": "case:1", "geometry_status": "measured", **changes}
    (tmp_path / "case_1.json").write_text(json.dumps(record))
    assert receipt_counts(["case:1"], tmp_path, str(record["method"]))["invalid"] == 1
