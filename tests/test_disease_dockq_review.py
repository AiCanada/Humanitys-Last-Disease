"""File and receipt tests for the narrowly scoped DockQ review."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import (
    dockq_review,
    interactions,
    mcp_api,
    reference_panel,
    screen_decisions,
    screen_inventory,
    screen_selection,
)


def _sha(b):
    return hashlib.sha256(b).hexdigest()


@pytest.fixture
def folder(tmp_path, monkeypatch):
    # Parser fixtures only. Real benchmark examples keep the production index.
    for child in ("inference_samples", "references", "reports"):
        (tmp_path / child).mkdir()
    rows, observations = {}, []
    for name, score in (("one", 0.8), ("two", 0.799)):
        data = ("data_" + name + "\n").encode()
        (tmp_path / "inference_samples" / f"{name}_generated.cif").write_bytes(data)
        (tmp_path / "references" / f"{name}.pdb").write_bytes(data + b"reference")
        (tmp_path / "reports" / f"{name}.txt").write_bytes(data + b"report")
        reported = {"mapping": "XY:AB", "global_dockq": score, "interfaces": {"AB": {"model": "XY", "score": score}}}
        rows[name] = {"input_sha256": _sha(data), "reference_sha256": _sha(data + b"reference"),
                      "report_sha256": _sha(data + b"report"), "reported": reported}
        observations.append({"candidate_id": name, "endpoint": "GlobalDockQ", "unit": "DockQ", "value": score})
    attachment = json.dumps({"dockq": observations}).encode()
    (tmp_path / screen_inventory.ATTACHMENT).write_bytes(attachment)
    index = {"entries": {k: reference_panel.digest(r) for k, r in rows.items()},
             "observations_sha256": _sha(attachment)}
    (tmp_path / dockq_review.ARCHIVE).write_text(json.dumps({"index": index, "rows": rows}))
    monkeypatch.setattr(dockq_review, "_INDEX_SHA", reference_panel.digest(index))
    return tmp_path


def _report(path, example=None):
    evidence = screen_inventory.Evidence(path, example, kind="protein")
    return evidence.coverage(screen_inventory.BY_KEY["dockq"], include_values=True)


def _choice(path, example=None, installed=True):
    choice, = screen_selection.plan(path, "protein", example=example, available={"dockq": installed})
    return choice


def test_only_verified_review_is_recommended_and_no_calculation_starts(folder, monkeypatch):
    monkeypatch.setattr(interactions, "dockq", lambda *a, **kw: pytest.fail("Review invoked a calculation"))
    choice = _choice(folder)
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    assert not screen_selection._with_installation(choice, False).recommended
    offline = _choice(folder, installed=False)
    assert not offline.recommended and screen_selection.select([offline], "explicit", ["dockq"]) == ("dockq",)
    report = _report(folder)
    saved = screen_decisions.evaluate("dockq", report)
    assert [row["decision"] for row in saved] == ["pass", "fail"]
    for row in saved:
        name = row["candidate_id"]
        assert row["basis"] == "approved" and row["endpoint"] == "dockq_high_band"
        assert _choice(folder, name).recommended
        selected = _report(folder, name)
        assert screen_decisions.replay("dockq", selected, [row], example=name) == [row]
        assert not screen_decisions.replay("dockq", selected, [row])
        assert not screen_decisions.replay("dockq", report, [row], example=name)
    assert interactions.dockq_verdicts({"global_dockq": 0.8})["dockq"]["state"] == "no_cut"


@pytest.mark.parametrize("file", [
    "references/two.pdb", "reports/two.txt", "inference_samples/two_generated.cif",
    "dockq_references.json", "screening_observations.json",
])
def test_reject_changed_or_missing_companion_even_for_single_selection(folder, file):
    path = folder / file
    if file.endswith("json"):
        path.write_text("{}")
    else:
        path.write_bytes(b"unrelated file")
    assert not _choice(folder, "one").recommended
    assert not _choice(folder).recommended
    assert all(d["decision"] == "undecided" for d in screen_decisions.evaluate("dockq", _report(folder)))


@pytest.mark.parametrize("field", [
    "mapping", "interfaces", "global_dockq", "wrong_slot", "unit", "wrong_endpoint", "foreign_scope", "verdict",
])
def test_changed_or_misfiled_evidence_does_not_replay(folder, field):
    report = deepcopy(_report(folder))
    saved = screen_decisions.evaluate("dockq", report)
    doc = {"method_selection": {"selected": ["dockq"], "attempted": ["dockq"],
                                "recorded_evidence": {"dockq": report}, "candidate_decisions": {"dockq": saved}}}
    view = mcp_api._verdict(doc, include_record=True)
    assert screen_decisions.recorded(view) == screen_decisions.recorded(view["record"]) == {"dockq": saved}
    if field == "wrong_slot":
        doc["method_selection"]["prepared_measurements"] = doc["method_selection"].pop("recorded_evidence")
    elif field == "verdict":
        saved[1]["decision"] = "pass"
    elif field == "unit":
        report["observations"][0]["unit"] = "percent"
    elif field == "wrong_endpoint":
        report["observations"][0]["endpoint"] = "dockq_sum"
    elif field == "foreign_scope":
        doc["method_selection"]["candidate_id"] = "one"
    else:
        report["dockq_reference"]["rows"]["one"]["reported"][field] = None
    assert not screen_decisions.recorded(doc)
    assert not screen_decisions.recorded(mcp_api._verdict(doc, include_record=True))


@pytest.mark.parametrize("change", [
    {"global_dockq": True}, {"global_dockq": 1.01}, {"global_dockq": 0.1},
    {"mapping": "XX:AB"}, {"mapping": "XY:AA"}, {"mapping": "YX:AB"},
    {"interfaces": {}}, {"interfaces": {"AB": {"model": "XY", "score": True}}},
])
def test_invalid_interface_or_scale_cannot_supply_a_global_score(change):
    record = {"global_dockq": 0.8, "mapping": "XY:AB", "interfaces": {"AB": {"model": "XY", "score": 0.8}}}
    with pytest.raises(ValueError):
        dockq_review._observation({**record, **change})
