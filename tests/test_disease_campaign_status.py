import hashlib
import json
import os
import stat
from types import SimpleNamespace

import pytest

from rfproteina.disease import campaign_status, cli


def manifest(tmp_path, *rows):
    path = tmp_path / "jobs.jsonl"
    path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
    return path


@pytest.mark.parametrize("admitted", [False, True])
def test_withheld_inputs_remain_visible_without_counting_as_jobs(tmp_path, capsys, admitted):
    path = manifest(tmp_path, *([{"design_id": "admitted"}] if admitted else []))
    problems = [{"design_id": "withheld", "problem": "Coordinate-derived sequence has gaps in label_seq_id."}]
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    problems[0]["jobs_text_sha256"] = digest
    (tmp_path / "manifest_problems.json").write_text(json.dumps(problems), encoding="utf-8")
    assert cli.main(["campaign-status", str(tmp_path), "--root", str(tmp_path)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["manifest_designs"] == int(admitted)
    assert result["input_selection"] == {
        "exported_jobs": int(admitted),
        "withheld_inputs": 1,
        "linked_record_total": 1 + int(admitted),
    }


def test_unlinked_historical_input_review_keeps_separate_counts(tmp_path):
    path = manifest(tmp_path, {"design_id": "a"})
    (tmp_path / "manifest_problems.json").write_text('[{"design_id":"b","problem":"missing file"}]', encoding="utf-8")
    result = campaign_status.campaign_status(path, tmp_path, [], None)
    assert result["input_selection"] == {"exported_jobs": 1, "withheld_inputs": 1, "linked_record_total": None}
    renamed = path.rename(tmp_path / "alternate.jsonl")
    assert "input_selection" not in campaign_status.campaign_status(renamed, tmp_path, [], None)


@pytest.mark.parametrize(
    "records",
    [
        [{"design_id": "exported", "problem": "duplicate"}],
        [{"design_id": "bad", "problem": "duplicate"}] * 2,
        [{"design_id": "withheld", "problem": "stale file", "jobs_text_sha256": "0" * 64}],
        [{"design_id": "withheld", "problem": ""}],
        {"design_id": "withheld"},
    ],
)
def test_inconsistent_input_review_cannot_publish_a_total(tmp_path, capsys, records):
    path = manifest(tmp_path, {"design_id": "exported"})
    (tmp_path / "manifest_problems.json").write_text(json.dumps(records), encoding="utf-8")
    assert campaign_status.main([str(path), "--root", str(tmp_path)]) == 2
    captured = capsys.readouterr()
    assert not captured.out and "manifest_problems.json" in captured.err


def test_watch_recovers_after_the_problems_file_is_paired_with_the_jobs_manifest(tmp_path, monkeypatch, capsys):
    path = manifest(tmp_path)
    issue = {"design_id": "p", "problem": "unreadable CIF", "jobs_text_sha256": "stale"}
    sidecar = tmp_path / "manifest_problems.json"
    sidecar.write_text(json.dumps([issue]), encoding="utf-8")

    def publish_then_stop(_interval):
        if issue["jobs_text_sha256"] != "stale":
            raise KeyboardInterrupt
        issue["jobs_text_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        sidecar.write_text(json.dumps([issue]), encoding="utf-8")

    monkeypatch.setattr(campaign_status.time, "sleep", publish_then_stop)
    assert campaign_status.main([str(path), "--root", str(tmp_path), "--watch", "1"]) == 130
    stale, recovered = map(json.loads, capsys.readouterr().out.splitlines())
    assert "different jobs manifest" in stale["error"]
    assert recovered["input_selection"]["linked_record_total"] == 1


@pytest.mark.parametrize("inode_available", [True, False])
def test_cli_distinguishes_shared_files_from_manifest_designs(tmp_path, capsys, monkeypatch, inode_available):
    samples = tmp_path / "run" / "inference_samples"
    samples.mkdir(parents=True)
    for name in ("one.cif", "copy.cif"):
        (samples / name).write_bytes(b"same content")
    (samples / "empty.cif").touch()
    names = (
        "run/inference_samples/one.cif",
        r"run\inference_samples\one.cif",
        "run/inference_samples/copy.cif",
        "run/inference_samples/empty.cif",
        "run/inference_samples/empty.cif",
        "run/inference_samples/missing.cif",
        "run/inference_samples/missing.cif",
    )
    path = manifest(tmp_path, *({"design_id": str(i), "design": name} for i, name in enumerate(names)))
    if not inode_available:
        original_stat = type(path).stat

        def stat_without_inode(self, *args, **kwargs):
            info = original_stat(self, *args, **kwargs)
            if self.parent == samples:
                return SimpleNamespace(st_ino=0, st_mode=info.st_mode, st_size=info.st_size)
            return info

        monkeypatch.setattr(type(path), "stat", stat_without_inode)
    assert cli.main(["campaign-status", str(path), "--root", str(tmp_path)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["manifest_designs"] == 7
    assert result["generation_files"] == {"present_nonempty": 3, "empty": 2, "missing": 2, "invalid": 0}
    assert result["generation_artifacts"] == {
        "distinct_nonempty_files": 2,
        "distinct_empty_files": 1,
        "files_with_multiple_design_ids": 2,
        "design_ids_sharing_files": 4,
    }


def test_watch_reports_replacement_of_a_shared_hard_link_with_an_independent_copy(tmp_path, capsys, monkeypatch):
    first = tmp_path / "first.cif"
    second = tmp_path / "second.cif"
    first.write_bytes(b"a")
    try:
        os.link(first, second)
    except OSError:
        pytest.skip("This filesystem does not support creating hard links")
    if not first.stat().st_ino:
        pytest.skip("This filesystem omits file identities")
    path = manifest(tmp_path, {"design_id": "a", "design": first.name}, {"design_id": "b", "design": second.name})

    def split_or_stop(_interval):
        if not first.samefile(second):
            raise KeyboardInterrupt
        replacement = tmp_path / "replacement"
        replacement.write_bytes(b"a")
        replacement.replace(second)

    monkeypatch.setattr(campaign_status.time, "sleep", split_or_stop)
    assert cli.main(["campaign-status", str(path), "--root", str(tmp_path), "--watch", "1"]) == 130
    linked, independent = map(json.loads, capsys.readouterr().out.splitlines())
    assert linked["generation_files"] == independent["generation_files"]
    assert linked["generation_artifacts"]["files_with_multiple_design_ids"] == 1
    assert independent["generation_artifacts"]["files_with_multiple_design_ids"] == 0
    assert linked["generation_artifacts"]["distinct_nonempty_files"] == 1
    assert independent["generation_artifacts"]["distinct_nonempty_files"] == 2


def test_status_from_human_cli_preserves_denominators(tmp_path, capsys, monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("The status command started the interactive workflow")

    monkeypatch.setattr(cli, "start_log", unexpected)
    samples = tmp_path / "a/inference_samples"
    samples.mkdir(parents=True)
    (samples / "one.cif").write_bytes(b"example")
    (samples / "two.cif").touch()
    (samples.parent / "screen.json").write_text('{"call": "untested"}', encoding="utf-8")
    path = manifest(
        tmp_path,
        {"design_id": "d1", "design": "a/inference_samples/one.cif"},
        {"design_id": "d2", "design": r"a\inference_samples\two.cif"},
        {"design_id": "d3", "design": "b/inference_samples/three.cif"},
        {"design_id": "d4", "design": "../outside.cif"},
    )
    gate = tmp_path / "results.csv"
    gate.write_text(
        "design_id,gate,coverage_decision,example,needs_example,example_blocker\n"
        "d1,PASS,,pass,False,\nd3,capable,stopped,,True,\n",
        encoding="utf-8",
    )
    receipts = tmp_path / "measurements"
    receipts.mkdir()
    (receipts / "d3.json").write_text('{"design_id":"d3","method":"example","status":"failed"}', encoding="utf-8")
    assert (
        cli.main(
            [
                "campaign-status",
                str(path),
                "--root",
                str(tmp_path),
                "--gate",
                str(gate),
                "--receipts",
                "example",
                str(receipts),
            ]
        )
        == 0
    )
    result = json.loads(capsys.readouterr().out)
    assert result["manifest_designs"] == 4
    assert result["generation_files"] == {"present_nonempty": 1, "missing": 1, "empty": 1, "invalid": 1}
    assert result["method_receipts"]["example"]["failed"] == 1
    assert result["method_receipts"]["example"]["missing"] == 3
    assert result["comparison_gate"] == {
        "recorded": 2,
        "missing": 2,
        "outcomes": {"PASS": 1, "capable": 1},
        "with_coverage_decision": 1,
        "method_outcomes": {"example": {"outcomes": {"pass": 1}, "missing": 3}},
    }
    assert result["disease_screen_runs"] == {
        "run_directories": 2,
        "with_report": 1,
        "missing": 1,
        "invalid": 0,
        "unmapped_designs": 1,
    }


@pytest.mark.parametrize(
    "body",
    [
        "design_id,gate\na,PASS\na,PASS\n",
        "design_id,gate\nother,PASS\n",
        "design_id,gate\na,\n",
        "design_id,gate,gate\na,PASS,capable\n",
        'design_id,gate\na,"capable',
    ],
)
def test_unusable_gate_does_not_publish_partial_counts(tmp_path, capsys, body):
    path = manifest(tmp_path, {"design_id": "a", "design": None})
    gate = tmp_path / "gate.csv"
    gate.write_text(body, encoding="utf-8")
    assert campaign_status.main([str(path), "--gate", str(gate), "--root", str(tmp_path)]) == 2
    captured = capsys.readouterr()
    assert captured.err and not captured.out


def test_duplicate_manifest_identity_rejected(tmp_path):
    path = manifest(tmp_path, {"design_id": "a"}, {"design_id": "a"})
    with pytest.raises(ValueError, match="Duplicate design_id.*line 2"):
        campaign_status.campaign_status(path, tmp_path, [], None)


def test_manifest_cannot_silently_replace_an_identity_within_one_record(tmp_path):
    path = tmp_path / "jobs.jsonl"
    path.write_bytes(b'{"design_id": "a", "design_id": "b"}\n')
    with pytest.raises(ValueError, match="Invalid JSON.*line 1"):
        campaign_status.campaign_status(path, tmp_path, [], None)


def test_manifest_appended_mid_read(tmp_path):
    path = manifest(tmp_path, {"design_id": "a"})
    with pytest.raises(ValueError, match="changed during"), campaign_status._stable_table(path) as handle:
        assert handle.readline()
        with path.open("a", encoding="utf-8") as writer:
            writer.write('{"design_id": "other"}\n')


def test_manifest_rewritten_mid_read_with_restored_mtime(tmp_path, monkeypatch):
    path = manifest(tmp_path, {"design_id": "a"})
    before = path.stat()
    with pytest.raises(ValueError, match="changed during"), campaign_status._stable_table(path) as handle:
        assert json.loads(handle.readline())["design_id"] == "a"
        manifest(tmp_path, {"design_id": "b"})
        os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns))
        # Filesystems differ in their change-time resolution. Model a change
        # that fell on a later tick, holding all other observed fields fixed.
        metadata = SimpleNamespace(
            st_dev=before.st_dev,
            st_ino=before.st_ino,
            st_size=before.st_size,
            st_mtime_ns=before.st_mtime_ns,
            st_ctime_ns=before.st_ctime_ns + 1,
        )
        monkeypatch.setattr(type(path), "stat", lambda self: metadata)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="Requires POSIX named pipes")
@pytest.mark.parametrize("table", ["jobs.jsonl", "gate.csv"])
def test_watch_recovers_when_regular_table_replaces_a_pipe(tmp_path, capsys, monkeypatch, table):
    path = tmp_path / table
    os.mkfifo(path)
    args = [str(tmp_path), "--watch", "1", "--root", str(tmp_path)]
    if table == "gate.csv":
        manifest(tmp_path, {"design_id": "a"})
        args.extend(["--gate", str(path)])

    polls = []

    def poll(interval):
        polls.append(interval)
        if len(polls) > 1:
            raise KeyboardInterrupt
        path.unlink()
        if table == "jobs.jsonl":
            manifest(tmp_path, {"design_id": "a"})
        else:
            path.write_text("design_id,gate\na,pass\n", encoding="utf-8")

    fstat = os.fstat

    def check_nonblocking(fd):
        metadata = fstat(fd)
        if stat.S_ISFIFO(metadata.st_mode):
            assert not os.get_blocking(fd)
        return metadata

    monkeypatch.setattr(campaign_status.os, "fstat", check_nonblocking)
    monkeypatch.setattr(campaign_status.time, "sleep", poll)
    # Supply malformed input so an accidental blocking reader fails the assertion
    # instead of hanging the test while waiting for a writer.
    fd = os.open(path, os.O_RDWR | os.O_NONBLOCK)
    try:
        os.write(fd, b"invalid\n")
        assert campaign_status.main(args) == 130
    finally:
        os.close(fd)
    failed, recovered = map(json.loads, capsys.readouterr().out.splitlines())
    assert failed == {"error": f"{table} must be a regular file."}
    assert recovered["manifest_designs"] == 1
    assert polls == [1, 1]


def test_watch_recovers_and_emits_only_changes(tmp_path, capsys, monkeypatch):
    path = tmp_path / "jobs.jsonl"
    polls = []

    def poll(interval):
        polls.append(interval)
        if len(polls) == 2:
            manifest(tmp_path, {"design_id": "a", "design": "run/inference_samples/a.cif"})
            (tmp_path / "run").mkdir()
            (tmp_path / "run/screen.json").write_text("{}", encoding="utf-8")
        if len(polls) == 4:
            raise KeyboardInterrupt

    monkeypatch.setattr(campaign_status.time, "sleep", poll)
    assert campaign_status.main([str(path), "--root", str(tmp_path), "--watch", "2"]) == 130
    error, recovered = map(json.loads, capsys.readouterr().out.splitlines())
    assert "error" in error
    assert recovered["disease_screen_runs"]["invalid"] == 1
    assert recovered["comparison_gate"] is None
    assert polls == [2] * 4


def test_run_directory_reports_remaining_screen_records_against_requested_count(tmp_path, capsys):
    from rfproteina.inference_utils.generation_plan import write_generation_plan

    write_generation_plan(tmp_path, input_examples=1, replicates_per_example=3)
    samples = tmp_path / "inference_samples/a"
    samples.mkdir(parents=True)
    (samples / "a_generated.cif").write_text("data_fixture\n")
    assert cli.main(["campaign-status", str(tmp_path)]) == 0
    status = json.loads(capsys.readouterr().out)
    assert status["requested_designs"] == 3
    assert status["generation"]["missing"] == 2
    assert status["screening"]["missing_requested"] == 3


def test_folder_of_runs_includes_planned_runs_and_isolates_damaged_records(tmp_path, capsys):
    from rfproteina.inference_utils.generation_plan import write_generation_plan

    write_generation_plan(tmp_path / "first", input_examples=2, replicates_per_example=2)
    broken = tmp_path / "other/second"
    broken.mkdir(parents=True)
    (broken / "generation_plan.json").write_text("{", encoding="utf-8")
    assert cli.main(["campaign-status", str(tmp_path)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["discovery_complete"]
    assert result["runs"]["first"]["requested_designs"] == 4
    assert "error" in result["runs"]["other/second"]
    assert cli.main(["campaign-status", str(tmp_path), "--expected", "10"]) == 2
    assert "individual run" in capsys.readouterr().err


def test_detects_ledger_and_keeps_explicit_manifest_access(tmp_path, capsys, monkeypatch):
    from rfproteina.disease import campaign_ledger_status

    database = tmp_path / "campaign.sqlite"
    database.touch()
    expected = {"source": "ledger"}
    calls = []

    def summary(path):
        calls.append(path)
        return expected

    monkeypatch.setattr(campaign_ledger_status, "ledger_status", summary)
    path = manifest(tmp_path, {"design_id": "a", "design": None})
    for source in (tmp_path, database):
        assert cli.main(["campaign-status", str(source)]) == 0
        assert json.loads(capsys.readouterr().out) == {"mode": "ledger", **expected}
    assert calls == [database, database]
    for args in ([str(path)], [str(tmp_path), "--root", str(tmp_path)]):
        assert cli.main(["campaign-status", *args]) == 0
        assert json.loads(capsys.readouterr().out)["manifest_designs"] == 1


def test_directory_read_error_prevents_claim_of_complete_discovery(tmp_path, capsys, monkeypatch):
    def unreadable(directory, *, prepared, on_error):
        on_error(PermissionError())
        return iter(())

    monkeypatch.setattr(campaign_status, "walk_for_screens", unreadable)
    assert cli.main(["campaign-status", str(tmp_path)]) == 0
    status = json.loads(capsys.readouterr().out)
    assert status["directory_read_errors"] == 1
    assert status["discovery_complete"] is False
    assert status["runs"] == {}
