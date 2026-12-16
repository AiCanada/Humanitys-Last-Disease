"""File comparison diagnostics must never turn a release mismatch into a verified installation."""

import hashlib
import json

import pytest

from rfproteina.disease import local_screens
from rfproteina.disease.local_screens import FLPS_LINES, matches_flps_release
from rfproteina.disease.local_workers.flps import _native_cases, compare_reference


def test_order_still_matters_for_the_reference_check():
    check, diag = compare_reference(b"a\nb\na\n", b"a\na\nb\n")
    assert check == {"expected": 3, "observed": 3, "first_difference": 2}
    assert diag["missing_lines"] == diag["extra_lines"] == 0
    assert diag["reordered_only"] is True
    assert "line_endings_only" not in diag


def test_missing_and_extra_counts_preserve_duplicate_rows():
    left, right = b"private-a\nprivate-a\nb\n", b"private-a\nb\nb\n"
    check, diag = compare_reference(left, right)
    assert check["first_difference"] == 2
    assert diag == {
        "reference_sha256": hashlib.sha256(left).hexdigest(),
        "output_sha256": hashlib.sha256(right).hexdigest(),
        "missing_lines": 1, "extra_lines": 1, "reordered_only": False,
    }
    assert "private-a" not in json.dumps((check, diag))


@pytest.mark.parametrize("suffix", [b"extra\n", b"\n"])
@pytest.mark.parametrize("drop", [True, False])
def test_prefix_match_reports_the_first_absent_line(suffix, drop):
    prefix = b">label\nbody\n"
    left, right = (prefix + suffix, prefix) if drop else (prefix, prefix + suffix)
    check, diag = compare_reference(left, right, masked=True)
    assert check["first_difference"] == 3
    assert (diag["missing_lines"], diag["extra_lines"]) == ((1, 0) if drop else (0, 1))
    assert diag["reordered_only"] is False
    assert (diag["changed_header_lines"], diag["other_changed_lines"]) == (0, 1)


def test_header_changes_are_not_hidden_by_repeated_identifiers():
    expected = b">id first\nbody1\n>id first\nbody2\n"
    observed = b">id changed\nbody1\n>id first\nbody2\n"
    check, diag = compare_reference(expected, observed, masked=True)
    assert check == {"expected": 4, "observed": 4, "first_difference": 1}
    assert (diag["changed_header_lines"], diag["other_changed_lines"]) == (1, 0)
    assert diag["reordered_only"] is False


@pytest.mark.parametrize("actual", [b"one\ntwo\n", b"one\ntwo", b"one\r\ntwo\r\n"])
def test_normal_line_endings_do_not_hide_raw_file_identity(actual):
    original = b"one\ntwo\n"
    check, diag = compare_reference(original, actual)
    assert check == {"expected": 2, "observed": 2}
    assert (diag["reference_sha256"] == diag["output_sha256"]) is (original == actual)
    if original == actual:
        assert "line_endings_only" not in diag
    else:
        assert diag["line_endings_only"] is True
    assert diag["missing_lines"] == diag["extra_lines"] == 0
    assert diag["reordered_only"] is False


@pytest.mark.parametrize("field", ["observed", "expected"])
def test_release_counts_must_be_integers(field):
    checks = {name: {"expected": n, "observed": n} for name, n in FLPS_LINES.items()}
    assert matches_flps_release(checks)
    checks["YEAST.9406"][field] = float(FLPS_LINES["YEAST.9406"])
    assert not matches_flps_release(checks)


@pytest.fixture
def flps_receipt(tmp_path, monkeypatch):
    """Exercise the reader in isolation. No verification files in the installation are changed."""
    monkeypatch.setenv("HUMAN_SCREENING_ROOT", str(tmp_path))
    provider = local_screens.BY_KEY["flps"]
    monkeypatch.setattr(local_screens.LocalScreen, "identity", lambda self: {"method": self.key})
    provider.root.mkdir()
    path = provider.root / "verified.json"
    diagnostics = {
        name: {
            "reference_sha256": digest, "output_sha256": digest,
            "missing_lines": 0, "extra_lines": 0, "reordered_only": False,
        }
        for name, digest in local_screens.FLPS_REFERENCE_SHA256.items()
    }
    assert diagnostics.keys() == FLPS_LINES.keys()
    diagnostics["YEAST.9490"].update(changed_header_lines=0, other_changed_lines=0)
    record = {
        "identity": provider.identity(), "status": "verified", "comparisons": 8, "history_replay": True,
        "reference_files": {key: {"expected": n, "observed": n} for key, n in FLPS_LINES.items()},
        "reference_diagnostics": diagnostics,
    }
    path.write_text(json.dumps(record))
    assert provider.installed()
    return provider, path, record


@pytest.mark.parametrize("count", [True, 1, 7, 8.0, 9])
def test_flps_requires_the_complete_native_set(flps_receipt, count):
    provider, path, record = flps_receipt
    record["comparisons"] = count
    path.write_text(json.dumps(record))
    assert not provider.installed()


@pytest.mark.parametrize("problem", ["absent", "file", "changed", "blocker", "duplicate", "history", "native_only"])
def test_verified_label_cannot_override_missing_or_contradictory_evidence(flps_receipt, problem):
    provider, path, record = flps_receipt
    if problem == "absent":
        del record["reference_files"]
    elif problem == "file":
        del record["reference_files"]["YEAST.9406"]
    elif problem == "changed":
        record["reference_files"]["YEAST.9490"]["first_difference"] = 2792
    elif problem == "blocker":
        record["blocker"] = provider.requirement
    elif problem == "history":
        record["history_replay"] = False
    elif problem == "native_only":
        record["native_cases_matched"] = 8
    text = json.dumps(record)
    if problem == "duplicate":
        text = '{"reference_files": {}, ' + text[1:]
    path.write_text(text)
    assert not provider.installed()


def _check_diagnostics(receipt, expected=False):
    provider, path, record = receipt
    assert matches_flps_release(record["reference_files"])
    path.write_text(json.dumps(record))
    assert provider.installed() is expected


@pytest.mark.parametrize("problem", ["absent", "not_mapping", "missing_file", "wrong_file", "extra_file"])
def test_diagnostics_must_account_for_the_same_five_files(flps_receipt, problem):
    record = flps_receipt[2]
    diagnostics = record["reference_diagnostics"]
    if problem == "absent":
        del record["reference_diagnostics"]
    elif problem == "not_mapping":
        record["reference_diagnostics"] = list(diagnostics.values())
    elif problem == "missing_file":
        del diagnostics["YEAST.9406"]
    elif problem == "wrong_file":
        diagnostics["wrong"] = diagnostics.pop("YEAST.9406")
    else:
        diagnostics["extra"] = diagnostics["YEAST.9406"]
    _check_diagnostics(flps_receipt)


@pytest.mark.parametrize("item", [None, False, [], {}, "verified"])
def test_malformed_diagnostic_entries_are_not_proof(flps_receipt, item):
    flps_receipt[2]["reference_diagnostics"]["YEAST.9130"] = item
    _check_diagnostics(flps_receipt)


@pytest.mark.parametrize("field", [
    "reference_sha256", "output_sha256", "missing_lines", "extra_lines",
    "reordered_only", "changed_header_lines", "other_changed_lines",
])
def test_missing_diagnostic_fields_cannot_default_to_success(flps_receipt, field):
    del flps_receipt[2]["reference_diagnostics"]["YEAST.9490"][field]
    _check_diagnostics(flps_receipt)


@pytest.mark.parametrize("field", ["missing_lines", "extra_lines", "changed_header_lines", "other_changed_lines"])
@pytest.mark.parametrize("value", [1, -1, False, 0.0])
def test_difference_counts_require_integer_zero(flps_receipt, field, value):
    flps_receipt[2]["reference_diagnostics"]["YEAST.9490"][field] = value
    _check_diagnostics(flps_receipt)


@pytest.mark.parametrize("value", [True, 0, None])
def test_reordered_only_requires_an_explicit_false(flps_receipt, value):
    flps_receipt[2]["reference_diagnostics"]["YEAST.9298"]["reordered_only"] = value
    _check_diagnostics(flps_receipt)


@pytest.mark.parametrize("name", sorted(FLPS_LINES))
def test_equal_but_unpinned_hashes_are_rejected_for_every_file(flps_receipt, name):
    diagnostics = flps_receipt[2]["reference_diagnostics"]
    diagnostics[name].update(reference_sha256="0" * 64, output_sha256="0" * 64)
    _check_diagnostics(flps_receipt)


@pytest.mark.parametrize("change", [
    {"reference_sha256": "0" * 64},
    {"output_sha256": "0" * 64},
    {"output_sha256": "0" * 64, "line_endings_only": False},
    {"output_sha256": "0" * 64, "line_endings_only": 1},
    {"output_sha256": "g" * 64, "line_endings_only": True},
    {"output_sha256": "0" * 63, "line_endings_only": True},
    {"output_sha256": None, "line_endings_only": True},
    {"reference_sha256": "0" * 64, "line_endings_only": True},
    {"output_sha256": "0" * 64, "line_endings_only": True, "missing_lines": 1},
    {"output_sha256": "0" * 64, "line_endings_only": True, "reordered_only": True},
    {"output_sha256": "0" * 64, "line_endings_only": True, "changed_header_lines": 1},
])
def test_line_ending_evidence_cannot_override_a_mismatch(flps_receipt, change):
    flps_receipt[2]["reference_diagnostics"]["YEAST.9490"].update(change)
    _check_diagnostics(flps_receipt)


def test_explicit_line_ending_evidence_allows_different_valid_output_digest(flps_receipt):
    item = flps_receipt[2]["reference_diagnostics"]["YEAST.9490"]
    item.update(output_sha256="a" * 64, line_endings_only=True)
    assert item["reference_sha256"] != item["output_sha256"]
    _check_diagnostics(flps_receipt, expected=True)


def test_empty_native_table_requires_complete_and_unique_input_labels():
    entries = [f"row{i} comment\n{i}\n" for i in range(4)]
    rows = list(_native_cases(entries, b"", "protein"))
    assert [row["value"] for row in rows] == ["0", "1", "2", "3"]
    assert all(row["expected"] == {"length": 1, "regions": 0, "annotations": []} for row in rows)
    for broken in (entries[:-1], entries + ["fifth\n5"], [*entries[:-1], "row0 other\n4"],
                   [*entries[:-1], "no-body\n"], [*entries[:-1], "\n3\n"]):
        with pytest.raises(ValueError):
            list(_native_cases(broken, b"", "protein"))
    with pytest.raises(ValueError, match="Unexpected fLPS control label"):
        list(_native_cases(entries, b"unrelated\t1\n", "protein"))


@pytest.mark.parametrize("asset", local_screens.FLPS_ASSET_SHA256)
def test_installed_program_and_reference_archives_must_match_the_release(tmp_path, monkeypatch, asset):
    monkeypatch.setenv("HUMAN_SCREENING_ROOT", str(tmp_path))
    screen = local_screens.BY_KEY["flps"]
    files = {screen.root / key: value for key, value in local_screens.FLPS_ASSET_SHA256.items()}
    monkeypatch.setattr(local_screens.os, "access", lambda path, mode: path == screen.python)
    monkeypatch.setattr(local_screens, "file_hash", lambda path: files.get(path, "f" * 64))
    assert screen.identity()["method"] == "flps"
    files[screen.root / asset] = "0" * 64
    with pytest.raises(local_screens.InputError, match="pinned release"):
        screen.identity()
