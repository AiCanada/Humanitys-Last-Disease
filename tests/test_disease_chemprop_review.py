"""Exercise the two-control comparison. Synthetic file fixtures here supply no screening evidence."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import chemprop_review as review
from rfproteina.disease import mcp_api, screen_decisions, screen_inventory, screen_selection

KEY = "bindingdb_chemprop"


def _sha(buf):
    return hashlib.sha256(buf).hexdigest()


@pytest.fixture
def controls(tmp_path, monkeypatch):
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    archive = b'{"fixture": true}'
    (tmp_path / review.ARCHIVE).write_bytes(archive)
    rows = []
    controls = {}
    for name, value in (("example_a", 0.4), ("example_b", 0.39999999999999997)):
        contents = f"data_{name}\n".encode()
        (folder / f"{name}_generated.cif").write_bytes(contents)
        controls[name] = value, _sha(contents)
        rows.append({"candidate_id": name, "value": value, "endpoint": "Chemprop BSEP nearest training similarity",
                     "unit": "count Tanimoto"})
    attached = json.dumps({KEY: rows}).encode()
    (tmp_path / screen_inventory.ATTACHMENT).write_bytes(attached)
    monkeypatch.setattr(review, "_CONTROLS", controls)
    monkeypatch.setattr(review, "_ARCHIVE_SHA", _sha(archive))
    monkeypatch.setattr(review, "_ATTACHMENT_SHA", _sha(attached))
    return tmp_path


def _record(root, example=None):
    evidence = screen_inventory.Evidence(root, example, kind="ligand")
    return evidence.coverage(screen_inventory.BY_KEY[KEY], include_values=True)


def _document(report, rows):
    return {"method_selection": {"selected": [KEY], "attempted": [KEY],
                                 "recorded_evidence": {KEY: report}, "candidate_decisions": {KEY: rows}}}


def test_similarities_only_and_scope(controls):
    report = _record(controls)
    choice, = screen_selection.plan(controls, "ligand", available={KEY: True})
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    choice, = screen_selection.plan(controls, "ligand", available={KEY: False})
    assert not choice.recommended
    rows = screen_decisions.evaluate(KEY, report)
    assert [r["decision"] for r in rows] == ["pass", "fail"]
    for row in rows:
        assert row["endpoint"] == "chemprop_bsep_similarity" and row["basis"] == "approved"
        assert "Accuracy and safety are untested" in row["reason"]
        name = row["candidate_id"]
        individual = _record(controls, name)
        assert screen_decisions.evaluate(KEY, individual, example=name) == [row]
        assert not screen_decisions.replay(KEY, report, [row], example=name)
        assert not screen_decisions.replay(KEY, individual, [row])
    doc = _document(report, rows)
    projected = mcp_api._verdict(doc, include_record=True)
    for view in (doc, projected, projected["record"]):
        assert screen_decisions.recorded(view) == {KEY: rows}
    selection = doc["method_selection"]
    selection["prepared_measurements"] = selection.pop("recorded_evidence")
    assert not screen_decisions.cli_measurement(doc, KEY)
    assert not screen_decisions.recorded(doc)


@pytest.mark.parametrize("change", ["archive", "attachment", "structure", "missing", "extra"])
def test_reference_files_must_match_before_a_recommendation(controls, change):
    folder = controls / "inference_samples"
    if change == "archive":
        (controls / review.ARCHIVE).write_bytes(b"{}")
    elif change == "attachment":
        path = controls / screen_inventory.ATTACHMENT
        data = json.loads(path.read_bytes())
        data[KEY][0]["value"] = 0.7
        path.write_text(json.dumps(data))
    elif change == "structure":
        (folder / "example_b_generated.cif").write_bytes(b"data_changed\n")
    elif change == "missing":
        (folder / "example_a_generated.cif").unlink()
    else:
        (folder / "third_generated.cif").write_bytes(b"data_third\n")
    report = _record(controls)
    assert "export_blocker" in report and "chemprop_bsep" not in report
    choice, = screen_selection.plan(controls, "ligand", available={KEY: True})
    assert not choice.recommended
    assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate(KEY, report))


@pytest.mark.parametrize("change", [
    ("value", True), ("value", None), ("value", 0.41), ("value", float("nan")),
    ("value", "0.4"), ("unit", "probability"), ("endpoint", "Other"), ("candidate_id", "example_b"),
    ("source", "different.json"),
])
def test_altered_reading_cannot_replay(controls, change):
    report = _record(controls)
    saved = screen_decisions.evaluate(KEY, report)
    report["observations"][0][change[0]] = change[1]
    assert not screen_decisions.replay(KEY, report, saved)
    assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate(KEY, report))
    assert not screen_decisions.recorded(_document(report, saved))


def test_generic_attachments_and_other_methods_cannot_borrow_the_cutoff(controls):
    report = _record(controls)
    original = screen_decisions.evaluate(KEY, report)
    for changes in ({"omitted_observations": 1}, {"attached_observations": True}, {"method": "bindingdb_forest"},
                    {"status": "partial"}, {"observations": report["observations"][:1]},
                    {"chemprop_bsep": None}, {"candidate_scope_unverified": True}):
        assert not screen_decisions.replay(KEY, {**report, **changes}, original)
    for field, value in (("archive_sha256", "0" * 64), ("scope", "example_a"), ("structure_sha256", {})):
        altered = deepcopy(report)
        altered["chemprop_bsep"][field] = value
        assert not screen_decisions.replay(KEY, altered, original)
    assert not screen_decisions.replay("bindingdb_forest", report, original)
    (controls / review.ARCHIVE).unlink()
    ordinary = _record(controls)
    assert "chemprop_bsep" not in ordinary
    assert not screen_decisions.replay(KEY, ordinary, original)
    assert all(r["decision"] == "undecided" for r in screen_decisions.evaluate(KEY, ordinary))
