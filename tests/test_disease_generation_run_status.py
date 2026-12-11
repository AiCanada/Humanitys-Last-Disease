import gzip
import hashlib
import json
import os
from pathlib import Path

import pytest

from rfproteina.disease import screen
from rfproteina.disease.campaign_status import main as campaign_status
from rfproteina.disease.generation_run_status import GenerationScanCache, generation_run_status


def _json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload), encoding="utf-8")


def _sample(run: Path, name: str, raw: bytes, branch: str = "") -> Path:
    path = run / "inference_samples" / branch / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)
    return path


def _plan(run: Path, keys: list[str]) -> None:
    _json(run / "generation_plan.json", {"schema_version": 1, "requested_designs": len(keys), "expected_outputs": keys})


def test_cli_does_not_substitute_a_misplaced_output_for_a_missing_design(tmp_path, capsys):
    keys = ["alpha/alpha_generated", "beta/beta_generated"]
    _plan(tmp_path, keys)
    raw = b"data_fixture\n"
    _sample(tmp_path, "alpha_generated.cif.gz", gzip.compress(raw), "alpha")
    misplaced = _sample(tmp_path, "beta_generated.cif", raw, "old")
    digest = hashlib.sha256(raw).hexdigest()

    def publish_screen():
        samples = [{"example_id": name, "design_text_sha256": digest} for name in screen.sample_cifs(tmp_path)]
        _json(tmp_path / "screen.json", {"call": "untested", "screen_version": 21, "samples": samples})

    publish_screen()
    assert campaign_status([str(tmp_path)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["coverage_basis"] == "planned_paths"
    assert result["generation"]["produced"] == result["screening"]["verified_digest"] == 2
    assert result["generation"]["missing"] == result["generation"]["extra"] == 1
    assert result["generation"]["missing_readable"] == result["screening"]["missing_requested"] == 1
    assert result["planned_path_examples"]["missing"] == ["beta/beta_generated"]

    destination = misplaced.parent.parent / "beta" / misplaced.name
    destination.parent.mkdir()
    misplaced.replace(destination)
    publish_screen()
    complete = generation_run_status(tmp_path)
    assert complete["generation"]["missing"] == complete["generation"]["extra"] == 0
    assert complete["screening"]["missing_requested"] == 0


def test_path_examples_distinguish_missing_unreadable_and_unscreened(tmp_path):
    keys = [f"sample_{i:02d}/sample_{i:02d}_generated" for i in range(16)]
    _plan(tmp_path, list(reversed(keys)))
    _sample(tmp_path, "sample_14_generated.cif.gz", b"bad archive", "sample_14")
    _sample(tmp_path, "sample_15_generated.cif", b"data_fixture\n", "sample_15")
    result = generation_run_status(tmp_path)
    assert result["generation"]["missing"] == 14
    assert result["generation"]["missing_readable"] == 15
    assert result["screening"]["missing_requested"] == 16
    assert result["planned_path_examples"] == {
        "missing": keys[:10],
        "empty_or_unreadable": [keys[14]],
        "readable_without_screen": [keys[15]],
    }


def test_evaluation_copy_does_not_replace_a_planned_generation_output(tmp_path):
    _plan(tmp_path, ["alpha/alpha_generated"])
    path = tmp_path / "evaluation_samples" / "alpha" / "alpha_generated.cif"
    path.parent.mkdir(parents=True)
    path.write_bytes(b"data_fixture\n")
    result = generation_run_status(tmp_path)
    assert result["generation"]["produced"] == result["generation"]["extra"] == result["generation"]["missing"] == 1


@pytest.mark.parametrize("record", ["generation_plan.json", "screen.json", "run.job.json"])
def test_metadata_published_during_a_scan_requires_a_fresh_snapshot(tmp_path, monkeypatch, record):
    _sample(tmp_path, "alpha_generated.cif", b"data_fixture\n", "alpha")
    read_text = screen._cif_text
    payload = {
        "generation_plan.json": {"schema_version": 1, "requested_designs": 2},
        "screen.json": {"call": "untested", "samples": []},
        "run.job.json": {},
    }[record]

    def publish_then_read(path):
        _json(tmp_path / record, payload)
        return read_text(path)

    with monkeypatch.context() as patch:
        patch.setattr(screen, "_cif_text", publish_then_read)
        with pytest.raises(ValueError, match="metadata changed"):
            generation_run_status(tmp_path)
    assert generation_run_status(tmp_path)["generation"]["readable"] == 1


def test_disappearing_output_is_not_counted_as_produced(tmp_path, monkeypatch):
    _sample(tmp_path, "alpha_generated.cif", b"data_fixture\n", "alpha")

    def discard_during_read(path):
        path.unlink()
        return None

    with monkeypatch.context() as patch:
        patch.setattr(screen, "_cif_text", discard_during_read)
        with pytest.raises(ValueError, match="disappeared"):
            generation_run_status(tmp_path, 1)
    assert generation_run_status(tmp_path, 1)["generation"]["missing"] == 1


def test_generation_count_deduplicates_encodings_and_checks_the_whole_file(tmp_path):
    text = b"data_fixture\n"
    _sample(tmp_path, "binder_0_generated.cif", text)
    _sample(tmp_path, "binder_0_generated.cif.gz", gzip.compress(text))
    _sample(tmp_path, "binder_1_generated.cif.gz", gzip.compress(b""))
    _sample(tmp_path, "binder_2_generated.cif", b"\xff")
    _sample(tmp_path, "binder_3_generated.bcif", b"binary")
    _sample(tmp_path, "binder_4_generated.cif.gz", gzip.compress(b" " * 80000)[:-3])
    _sample(tmp_path, "binder_5_refolded.cif", text)
    result = generation_run_status(tmp_path, expected=6)
    assert result["coverage_basis"] == "count_only"
    assert result["generation"] == {
        "produced": 5,
        "readable": 1,
        "empty": 1,
        "unreadable": 3,
        "missing": 1,
        "missing_readable": 5,
        "extra": 0,
    }
    assert result["screening"]["report"] == "missing"
    assert result["screening"]["missing"] == 1


def test_matches_the_producer_ids_and_distinguishes_changed_output_from_legacy_rows(tmp_path):
    raw = b"data_test\n"
    digest = hashlib.sha256(raw).hexdigest()
    for branch in ("one", "two"):
        _sample(tmp_path, "binder_0_generated.cif.gz", gzip.compress(raw), branch)
    _sample(tmp_path, "binder_1_generated.cif", raw)
    _sample(tmp_path, "binder_2_generated.cif", raw)
    _sample(tmp_path, "binder_3_generated.cif", raw)
    rows = [
        {"example_id": "one_binder_0", "design_text_sha256": digest},
        {"example_id": "two_binder_0", "design_text_sha256": "0" * 64},
        {"example_id": "binder_1"},
        {"example_id": "binder_2"},
        {"example_id": "binder_2"},
        {"example_id": "binder_3", "design_text_sha256": "bad"},
        {"example_id": "removed"},
        {"example_id": []},
    ]
    _json(tmp_path / "screen.json", {"call": "untested", "samples": rows})
    result = generation_run_status(tmp_path)["screening"]
    assert result == {
        "report": "per_sample",
        "matched": 2,
        "matched_by_id": 1,
        "verified_digest": 1,
        "stale": 1,
        "missing": 3,
        "missing_requested": None,
        "orphan_ids": 1,
        "invalid_rows": 2,
        "duplicate_ids": 1,
    }


@pytest.mark.parametrize(
    ("payload", "state"),
    [
        ({"call": "untested"}, "legacy"),
        ({"call": "untested", "samples": "bad"}, "invalid"),
        ({"call": "untested", "samples": []}, "per_sample"),
        ({}, "invalid"),
    ],
)
def test_aggregate_or_incomplete_screen_does_not_claim_sample_coverage(tmp_path, payload, state):
    _sample(tmp_path, "binder_0_generated.cif", b"data_test\n")
    _json(tmp_path / "screen.json", payload)
    result = generation_run_status(tmp_path)
    assert result["requested_designs"] is None
    assert result["coverage_basis"] == "unknown"
    assert result["generation"]["missing"] is None
    assert result["screening"]["report"] == state
    assert result["screening"]["matched"] == 0
    assert result["screening"]["missing"] == 1


def test_plan_variant_and_operator_counts_must_agree(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    _json(tmp_path / "run.job.json", {"hotspot_selection": {"generation_variant": {"num_replicates": 3}}})
    assert generation_run_status(run)["requested_source"] == "generation_variant"
    _json(run / "generation_plan.json", {"schema_version": 1, "requested_designs": 3})
    assert generation_run_status(run, 3)["requested_source"] == "generation_plan"
    with pytest.raises(ValueError, match="Conflicting"):
        generation_run_status(run, 2)
    _json(run / "generation_plan.json", {"schema_version": 1, "requested_designs": 0})
    with pytest.raises(ValueError, match="Conflicting"):
        generation_run_status(run)


def test_requested_coverage_survives_archiving_and_expansion(tmp_path):
    for i in range(2):
        _sample(tmp_path, f"binder_{i}_generated.cif", b"data_test\n")
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "requested_designs": 2,
            "samples": [{"example_id": "binder_0"}, {"example_id": "binder_1"}],
        },
    )
    archived = generation_run_status(tmp_path)
    assert (archived["requested_designs"], archived["requested_source"]) == (2, "screen_snapshot")
    assert archived["screening"]["missing_requested"] == 0
    expanded = generation_run_status(tmp_path, 5)
    assert expanded["requested_source"] == "explicit"
    assert expanded["generation"]["missing"] == expanded["screening"]["missing_requested"] == 3
    assert expanded["screening"]["missing"] == 0


def test_zero_expected_shard_and_extra_designs(tmp_path):
    _json(tmp_path / "generation_plan.json", {"schema_version": 1, "requested_designs": 0})
    assert generation_run_status(tmp_path)["generation"]["missing"] == 0
    _sample(tmp_path, "unexpected_generated.cif", b"data_test\n")
    assert generation_run_status(tmp_path)["generation"]["extra"] == 1
    with pytest.raises(ValueError, match="Invalid requested"):
        generation_run_status(tmp_path, True)


def test_malformed_job_record_cannot_supply_a_fallback_count(tmp_path):
    (tmp_path / "stored.job.json").write_text("{", encoding="utf-8")
    with pytest.raises(ValueError, match="Invalid JSON"):
        generation_run_status(tmp_path, 2)


def test_watch_reuses_stable_files_but_checks_new_digests_and_file_replacements(tmp_path, monkeypatch):
    path = _sample(tmp_path, "binder_0_generated.cif", b"data_a\n")
    real_reader = screen._cif_text
    reads = []

    def counted_read(file):
        reads.append(file)
        return real_reader(file)

    monkeypatch.setattr(screen, "_cif_text", counted_read)
    cache = GenerationScanCache()
    for _ in range(2):
        assert generation_run_status(tmp_path, cache=cache)["generation"]["readable"] == 1
    assert reads == [path]
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "samples": [
                {"example_id": "binder_0", "design_text_sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
            ],
        },
    )
    for _ in range(2):
        assert generation_run_status(tmp_path, cache=cache)["screening"]["verified_digest"] == 1
    assert reads == [path] * 2
    replacement = tmp_path / "replacement"
    replacement.write_bytes(b"data_b\n")
    old = path.stat()
    os.utime(replacement, ns=(old.st_atime_ns, old.st_mtime_ns))
    replacement.replace(path)
    assert generation_run_status(tmp_path, cache=cache)["screening"]["stale"] == 1
    assert reads == [path] * 3
    path.unlink()
    assert generation_run_status(tmp_path, cache=cache)["screening"]["orphan_ids"] == 1
    assert not cache._entries


def test_watch_does_not_cache_a_transient_decode_failure(tmp_path, monkeypatch):
    _sample(tmp_path, "binder_0_generated.cif", b"data_test\n")
    cache = GenerationScanCache()
    with monkeypatch.context() as patch:
        patch.setattr(screen, "_cif_text", lambda path: None)
        assert generation_run_status(tmp_path, cache=cache)["generation"]["unreadable"] == 1
    assert generation_run_status(tmp_path, cache=cache)["generation"]["readable"] == 1
