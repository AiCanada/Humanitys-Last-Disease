"""Synthetic ranking and replay fixtures only. These rows are never counted as benchmark results."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import foldseek_tm_review as review
from rfproteina.disease import mcp_api, screen_board, screen_decisions, screen_inventory, screen_selection, ui

KEY = "foldseek_search"
MEASUREMENT = "Highest non-self TM-score in the 13-entry Foldseek panel"


def _sha(data):
    return hashlib.sha256(data).hexdigest()


@pytest.fixture
def panel(tmp_path, monkeypatch):
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    topology = {"a": "1.1.1", "b": "1.1.1", "c": "2.1.1", "d": "2.1.1", "e": "3.1.1"}
    # For a, the second normalization wins below 0.5. For b, the top match is
    # from another class despite scoring above 0.5. The two leaders for c tie.
    pairs = {
        "ab": (0.02, 0.39), "ac": (0.38, 0.10), "ad": (0.01, 0.10), "ae": (0.11, 0.21),
        "bc": (0.95, 0.15), "bd": (0.23, 0.53), "be": (0.44, 0.31),
        "cd": (0.44, 0.95), "ce": (0.67, 0.14), "de": (0.81, 0.23),
    }
    rows = {}
    for name in topology:
        contents = f"data_{name}\n".encode()
        (folder / f"{name}_generated.cif").write_bytes(contents)
        rows[name] = {"input_sha256": _sha(contents), "comparisons": {}}
    for (left, right), values in pairs.items():
        rows[left]["comparisons"][right] = list(values)
        rows[right]["comparisons"][left] = list(reversed(values))
    index = {"topology": topology, "entries": {k: review._digest(row) for k, row in rows.items()},
             "source_sha256": _sha(json.dumps(pairs).encode())}
    (tmp_path / review.ARCHIVE).write_text(json.dumps({"index": index, "rows": rows}, sort_keys=True))
    observations = [{"candidate_id": name, "value": value, "unit": "TM-score", "endpoint": MEASUREMENT}
                    for name, value in zip(topology, (0.39, 0.95, 0.95, 0.95, 0.81), strict=True)]
    attachment = json.dumps({KEY: observations}).encode()
    (tmp_path / screen_inventory.ATTACHMENT).write_bytes(attachment)
    monkeypatch.setattr(review, "_INDEX_SHA", review._digest(index))
    monkeypatch.setattr(review, "_ATTACHMENT_SHA", _sha(attachment))
    return tmp_path


def _record(folder, example=None):
    evidence = screen_inventory.Evidence(folder, example, kind="protein")
    return evidence.coverage(screen_inventory.BY_KEY[KEY], include_values=True)


def _document(report, rows):
    return {"method_selection": {"selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
                                 "candidate_decisions": {KEY: rows}}}


def test_topology_agreement_uses_both_normalizations_and_requires_a_unique_leader_and_peer(panel):
    choice, = screen_selection.plan(panel, "protein", available={KEY: True})
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    offline, = screen_selection.plan(panel, "protein", available={KEY: False})
    assert not offline.recommended
    report = _record(panel)
    rows = screen_decisions.evaluate(KEY, report)
    assert {r["candidate_id"]: r["decision"] for r in rows} == {
        "a": "pass", "b": "fail", "c": "undecided", "d": "pass", "e": "undecided",
    }
    for row in rows:
        assert row["endpoint"] == "foldseek_tm_topology"
        assert row["basis"] == ("none" if row["decision"] == "undecided" else "approved")
        name = row["candidate_id"]
        individual = _record(panel, name)
        assert set(individual["foldseek_tm"]["rows"]) == {name}
        assert screen_decisions.evaluate(KEY, individual, example=name) == [row]
        assert not screen_decisions.replay(KEY, report, [row], example=name)
        assert not screen_decisions.replay(KEY, individual, [row])


def test_saved_results_round_trip_and_reject_stale_verdicts(panel):
    report = _record(panel)
    rows = screen_decisions.evaluate(KEY, report)
    doc = _document(report, rows)
    projected = mcp_api._verdict(doc, include_record=True)
    for view in (doc, projected, projected["record"]):
        assert screen_decisions.recorded(view) == {KEY: rows}
    assert "2 pass, 1 fail, 2 undecided" in " ".join(screen_decisions.format_lines(doc))
    result = {"id": KEY, "status": "recorded", "measurement": report, "candidate_decisions": rows}
    for name, state in (("a", "pass"), ("b", "fail"), ("c", "undecided")):
        for html in (screen_board.catalogue_snapshot_html(doc, candidate_id=name),
                     ui._scientific_result_detail(result, candidate_id=name)):
            assert f'data-decision="{state}"' in html and "foldseek_tm_topology" in html
    altered = deepcopy(rows)
    next(row for row in altered if row["candidate_id"] == "b")["decision"] = "pass"
    assert not screen_decisions.recorded(_document(report, altered))
    assert not screen_decisions.replay("foldseek_clustering", report, rows)


@pytest.mark.parametrize("change", ["structure", "missing", "attachment", "topology", "matrix", "truncated"])
def test_disagreeing_inputs_withhold_the_recommendation(panel, change):
    structure = panel / "inference_samples/a_generated.cif"
    archive = panel / review.ARCHIVE
    if change == "structure":
        structure.write_bytes(b"data_changed\n")
    elif change == "missing":
        structure.unlink()
    elif change == "attachment":
        path = panel / screen_inventory.ATTACHMENT
        attached = json.loads(path.read_bytes())
        attached[KEY][0]["value"] = 0.38
        path.write_text(json.dumps(attached))
    elif change == "truncated":
        archive.write_bytes(b"{")
    else:
        data = json.loads(archive.read_bytes())
        if change == "topology":
            data["index"]["topology"]["a"] = "2.1.1"
        else:
            del data["rows"]["b"]["comparisons"]["a"]
        archive.write_text(json.dumps(data))
    choice, = screen_selection.plan(panel, "protein", available={KEY: True})
    assert not choice.recommended
    report = _record(panel)
    assert "foldseek_tm" not in report
    assert all(r["decision"] == "undecided" for r in screen_decisions.evaluate(KEY, report))


@pytest.mark.parametrize("invalid", [None, [0.39], [0.02, True], [0.02, 1.1], [0.02, -0.1],
                                     [0.02, float("nan")], [0.02, "0.39"]])
def test_invalid_normalization_cannot_decide_even_if_rehashed(panel, invalid, monkeypatch):
    report = _record(panel, "a")
    proof = report["foldseek_tm"]
    row = proof["rows"]["a"]
    row["comparisons"]["b"] = invalid
    if "NaN" not in json.dumps(invalid):
        proof["index"]["entries"]["a"] = review._digest(row)
        monkeypatch.setattr(review, "_INDEX_SHA", review._digest(proof["index"]))
    assert not review.readings(report, "a")
    assert all(r["decision"] == "undecided" for r in screen_decisions.evaluate(KEY, report, example="a"))


def test_incomplete_or_self_comparisons_do_not_supply_a_verdict(panel, monkeypatch):
    report = _record(panel, "a")
    proof = report["foldseek_tm"]
    row = proof["rows"]["a"]
    for change in ("missing", "self"):
        if change == "missing":
            del row["comparisons"]["d"]
        else:
            row["comparisons"]["a"] = [1.0, 1.0]
        proof["index"]["entries"]["a"] = review._digest(row)
        monkeypatch.setattr(review, "_INDEX_SHA", review._digest(proof["index"]))
        assert not review.readings(report, "a")


def test_generic_attachments_and_mismatched_receipts_remain_unscored(panel):
    report = _record(panel)
    saved = screen_decisions.evaluate(KEY, report)
    for change in ({"method": "foldseek_clustering"}, {"attached_observations": True},
                   {"omitted_observations": 1}, {"candidate_scope_unverified": True},
                   {"observations": report["observations"][:-1]}, {"foldseek_tm": None}):
        assert not screen_decisions.replay(KEY, {**report, **change}, saved)
    for field, value in (("unit", "bits"), ("value", True), ("value", 0.21), ("candidate_id", "c"),
                         ("endpoint", "other"), ("source", "other.json")):
        altered = deepcopy(report)
        altered["observations"][0][field] = value
        assert not screen_decisions.recorded(_document(altered, saved))
    (panel / review.ARCHIVE).unlink()
    ordinary = _record(panel)
    assert "foldseek_tm" not in ordinary and not screen_decisions.replay(KEY, ordinary, saved)
    assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate(KEY, ordinary))
