"""Synthetic attribution fixtures for the fixed GearNet reference review."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import gearnet_review as review
from rfproteina.disease import mcp_api, reference_panel, screen_decisions, screen_inventory, screen_selection

KEY = "gearnet"


def _result(c, a):
    return {"C": c, "A": a, "T": None, "H": None, "reported_levels_consistent": True, "resolved_ca": 10,
            "method": "proteina_classifier", "annotator": "proteina_classifier",
            "classifier_level_blockers": {"T": "classifier_label_count_mismatch"}}


@pytest.fixture
def controls(tmp_path, monkeypatch):
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    rows, observations = {}, []
    for n, a in (("a", "3.10"), ("b", "3.20")):
        data = f"data_{n}\n".encode()
        (folder / f"{n}_generated.cif").write_bytes(data)
        rows[n] = {"input_sha256": hashlib.sha256(data).hexdigest(), "reported": _result("3", a),
                   "reference": {"C": "3", "A": "3.10"}}
        label = f"GearNet class 3, architecture {a}. Resolved alpha carbons"
        observations.append({"candidate_id": n, "endpoint": label, "value": 10, "unit": "residues"})
    data = json.dumps({KEY: observations}).encode()
    (tmp_path / screen_inventory.ATTACHMENT).write_bytes(data)
    index = {"entries": {k: reference_panel.digest(r) for k, r in rows.items()},
             "observations_sha256": hashlib.sha256(data).hexdigest()}
    monkeypatch.setattr(review, "_INDEX_SHA", reference_panel.digest(index))
    (tmp_path / review.ARCHIVE).write_text(json.dumps({"index": index, "rows": rows}))
    return tmp_path


def _report(folder, example=None):
    info = screen_inventory.Evidence(folder, example, kind="protein")
    return info.coverage(screen_inventory.BY_KEY[KEY], include_values=True)


def test_both_labels_needed_and_topology_never_scored(controls):
    choice, = screen_selection.plan(controls, "protein", available={KEY: True})
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    offline, = screen_selection.plan(controls, "protein", available={KEY: False})
    assert not offline.recommended
    report = _report(controls)
    rows = screen_decisions.evaluate(KEY, report)
    assert [(row["candidate_id"], row["decision"]) for row in rows] == [("a", "pass"), ("b", "fail")]
    for row in rows:
        assert row["basis"] == "approved" and row["endpoint"] == "gearnet_class_architecture"
        assert "Topology untested" in row["reason"]
        name = row["candidate_id"]
        individual = _report(controls, name)
        assert set(individual["gearnet_reference"]["rows"]) == {name}
        assert screen_decisions.evaluate(KEY, individual, example=name) == [row]
        assert not screen_decisions.replay(KEY, report, [row], example=name)
        assert not screen_decisions.replay(KEY, individual, [row])
    doc = {"method_selection": {"selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
                                "candidate_decisions": {KEY: rows}}}
    projected = mcp_api._verdict(doc, include_record=True)
    for view in (doc, projected, projected["record"]):
        assert screen_decisions.recorded(view) == {KEY: rows}
    altered = deepcopy(rows)
    altered[1]["decision"] = "pass"
    assert not screen_decisions.replay(KEY, report, altered)
    assert not screen_decisions.replay("cath_s95", report, rows)
    assert review._compare({"reported": _result("1", "1.10"), "reference": {"C": "3", "A": "3.10"}})[0] is False


@pytest.mark.parametrize("change", [
    {"C": None}, {"A": None}, {"C": "1"}, {"A": "3"}, {"A": "3.10.20"}, {"C": 3}, {"A": 3.1},
    {"annotator": "foldseek"}, {"reported_levels_consistent": False}, {"classifier_blocker": "invalid"},
    {"T": "3.10.2"}, {"classifier_level_blockers": {"A": "classifier_scores_invalid"}},
])
def test_partial_or_inconsistent_labels_are_not_failures(controls, monkeypatch, change):
    report = _report(controls, "a")
    proof = report["gearnet_reference"]
    row = proof["rows"]["a"]
    row["reported"].update(change)
    proof["index"]["entries"]["a"] = reference_panel.digest(row)
    monkeypatch.setattr(review, "_INDEX_SHA", reference_panel.digest(proof["index"]))
    with pytest.raises(ValueError):
        review._compare(row)
    item, = screen_decisions.evaluate(KEY, report, example="a")
    assert item["decision"] == "undecided" and item["basis"] == "none"


@pytest.mark.parametrize("change", ["structure", "missing", "attachment", "labels", "duplicate", "index"])
def test_wrong_evidence_never_autoselected(controls, change):
    file = controls / "inference_samples/b_generated.cif"
    archive = controls / review.ARCHIVE
    if change == "structure":
        file.write_bytes(b"data_changed\n")
    elif change == "missing":
        file.unlink()
    elif change == "attachment":
        path = controls / screen_inventory.ATTACHMENT
        path.write_bytes(path.read_bytes() + b" ")
    elif change == "duplicate":
        archive.write_text('{"rows":{},' + archive.read_text()[1:])
    else:
        data = json.loads(archive.read_bytes())
        if change == "labels":
            data["rows"]["b"]["reference"]["A"] = "3.20"
        else:
            data["index"]["source_sha256"] = "changed"
        archive.write_text(json.dumps(data))
    choice, = screen_selection.plan(controls, "protein", example="a", available={KEY: True})
    assert not choice.recommended
    report = _report(controls, "a")
    assert "export_blocker" in report
    assert screen_decisions.evaluate(KEY, report, example="a")[0]["decision"] == "undecided"


def test_generic_measurements_and_tampered_receipts_are_not_evidence(controls):
    report = _report(controls)
    rows = screen_decisions.evaluate(KEY, report)
    for change in ({"method": "cath_s95"}, {"omitted_observations": 1}, {"gearnet_reference": None},
                   {"observations": report["observations"][:1]}, {"sample_observations": False}):
        assert not screen_decisions.replay(KEY, {**report, **change}, rows)
    for field, value in (("candidate_id", "b"), ("endpoint", "Other"), ("value", 11), ("unit", "score")):
        altered = deepcopy(report)
        altered["observations"][0][field] = value
        assert not screen_decisions.replay(KEY, altered, rows)
    (controls / review.ARCHIVE).unlink()
    ordinary = _report(controls)
    assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate(KEY, ordinary))
    assert not screen_decisions.replay(KEY, ordinary, rows)
