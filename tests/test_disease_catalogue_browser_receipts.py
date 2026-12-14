"""Browser-generated receipts retain the last attributable screening result across sessions."""

import json
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime

import pytest

from rfproteina.disease import catalogue_history as history


def _row(key, value):
    return {
        "id": key, "status": "reported",
        "measurement": {"method": key, "status": "reported", "candidate_id": "compound", "value": value},
        "performance": {"basis": "Study", "summary": "Saved fit.", "interpretation": "Exposure during sampling."},
    }


def _values(directory, scope=None):
    return {row["id"]: row.get("measurement", {}).get("value", row.get("reason"))
            for row in history.latest(directory, scope)}


@pytest.mark.parametrize("scope", [None, "a" * 24])
def test_complete_catalogue_fits_and_reopens_alongside_legacy_receipts(tmp_path, scope):
    assert len(set(history._METHOD_BITS)) == len(history._METHOD_BITS)
    assert history.BY_KEY.keys() <= set(history._METHOD_BITS)
    values = {key: index for index, key in enumerate(history.BY_KEY)}
    history.save(tmp_path, scope, [_row(key, value) for key, value in values.items()])
    folder = tmp_path / history._DIRECTORY
    compact, = folder.iterdir()
    assert "-~" in compact.name and len(compact.name.encode()) < 230
    assert _values(tmp_path, scope) == values
    history.save(tmp_path, scope, [_row("pknca", -1)])
    assert list(folder.glob("*-pknca.json"))
    assert _values(tmp_path, scope) == {**values, "pknca": -1}
    saved = json.loads(compact.read_text(encoding="utf8"))
    saved["results"].pop()
    compact.write_text(json.dumps(saved), encoding="utf8")
    assert _values(tmp_path, scope) == {"pknca": -1}


def test_compact_index_preserves_original_positions_and_rejects_unknown_bits():
    assert history._method_keys("~901") == ["cellgemma", "pknca", "tcplfit2"]
    assert history._method_keys("~" + "f" * 64) == []
    assert history._method_keys("copairs+pknca") == ["copairs", "pknca"]


def test_receipts_preserve_unselected_results_and_separate_candidate_scopes(tmp_path):
    scope = "0" * 24
    history.save(tmp_path, None, [_row("pknca", 1), _row("thunor", 2), _row("other_method", 99)])
    history.save(tmp_path, scope, [_row("pknca", 3)])
    for index in range(history._RECENT_PER_METHOD + 2):
        history.save(tmp_path, None, [_row("thunor", 10 + index)])
    history.save(tmp_path, None, [])
    assert _values(tmp_path) == {"pknca": 1, "thunor": 11 + history._RECENT_PER_METHOD}
    assert _values(tmp_path, scope) == {"pknca": 3}
    assert not history.latest(tmp_path, "1" * 24)
    assert not (tmp_path / "screen.json").exists()
    pk, = history.latest(tmp_path, scope)
    assert pk["performance"] == _row("pknca", 3)["performance"]
    assert datetime.fromisoformat(pk["recorded_at"]).utcoffset().total_seconds() == 0


def test_newer_missing_evidence_supersedes_prior_values_and_scrubs_local_paths(tmp_path):
    history.save(tmp_path, None, [_row("pknca", 5), _row("copairs", 0.5)])
    history.save(tmp_path, None, [
        {"id": "pknca", "status": "inapplicable", "reason": "Different candidate."},
        {"id": "copairs", "status": "untested", "measurement": {
            "method": "copairs", "status": "untested", "blocker": "/home/exampleuser/private/data",
        }},
    ])
    rows = {row["id"]: row for row in history.latest(tmp_path, None)}
    assert rows["pknca"]["reason"] == "Different candidate."
    assert "measurement" not in rows["pknca"]
    assert "candidate_id" not in rows["copairs"]["measurement"]
    assert "exampleuser" not in rows["copairs"]["measurement"]["blocker"]
    assert "private/data" not in rows["pknca"]["reason"]


def test_corrupt_foreign_and_non_regular_newer_receipts_leave_prior_result_readable(tmp_path):
    scope = "a" * 24
    folder = tmp_path / history._DIRECTORY
    history.save(tmp_path, scope, [_row("pknca", 1)])
    history.save(tmp_path, scope, [_row("pknca", 2)])
    history.save(tmp_path, scope, [_row("pknca", 3)])
    history.save(tmp_path, scope, [_row("pknca", 4)])
    first, malformed, foreign, linked = sorted(folder.glob("*.json"))
    malformed.write_text("truncated", encoding="utf8")
    tampered = json.loads(foreign.read_text(encoding="utf8"))
    tampered["scope"] = None
    foreign.write_text(json.dumps(tampered), encoding="utf8")
    linked.unlink()
    linked.symlink_to(first)
    assert _values(tmp_path, scope) == {"pknca": 1}
    assert not _values(tmp_path)
    history.save(tmp_path, scope, [_row("pknca", 6)])
    misplaced = max(folder.glob("*.json"))
    invalid = json.loads(misplaced.read_text(encoding="utf8"))
    del invalid["results"][0]["measurement"]
    misplaced.write_text(json.dumps(invalid), encoding="utf8")
    assert _values(tmp_path, scope) == {"pknca": 1}


def test_failed_write_and_empty_selection_leave_existing_receipt_intact(tmp_path, monkeypatch):
    history.save(tmp_path, None, [_row("other", 99)])
    assert not (tmp_path / history._DIRECTORY).exists()
    history.save(tmp_path, None, [_row("pknca", 1)])

    def fail(*args):
        raise OSError("out of space")

    monkeypatch.setattr(history, "write_text_atomically", fail)
    with pytest.raises(OSError):
        history.save(tmp_path, None, [_row("pknca", 2)])
    assert _values(tmp_path) == {"pknca": 1}
    assert len(list((tmp_path / history._DIRECTORY).iterdir())) == 1


def test_oversized_new_receipt_is_refused_before_creating_any_file(tmp_path, monkeypatch):
    history.save(tmp_path, None, [_row("pknca", 12)])
    monkeypatch.setattr(history, "_MAX_BYTES", 512)
    with pytest.raises(ValueError, match="16 MiB"):
        history.save(tmp_path, None, [_row("pknca", "x" * 600)])
    assert len(list((tmp_path / history._DIRECTORY).iterdir())) == 1


def test_symlinked_history_directory_refused_and_unsafe_scope_rejected(tmp_path):
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    (tmp_path / history._DIRECTORY).symlink_to(outside, target_is_directory=True)
    with pytest.raises((ValueError, OSError)):
        history.save(tmp_path, None, [_row("pknca", 1)])
    assert not list(outside.iterdir()) and not history.latest(tmp_path, None)
    with pytest.raises(ValueError):
        history.save(tmp_path, "../elsewhere", [_row("pknca", 1)])


def test_concurrent_saves_are_independent_complete_files(tmp_path):
    def publish(index):
        history.save(tmp_path, None, [_row("pknca", index)])
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(publish, range(20)))
    files = list((tmp_path / history._DIRECTORY).iterdir())
    assert len(files) == 20
    values = [json.loads(path.read_text(encoding="utf8"))["results"][0]["measurement"]["value"] for path in files]
    assert sorted(values) == list(range(20))
    assert _values(tmp_path)["pknca"] in values
