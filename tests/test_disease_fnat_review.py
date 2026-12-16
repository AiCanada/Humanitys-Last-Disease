"""Replay and file checks for the first-interface benchmark. All fixtures here are parser inputs."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import (
    fnat_review,
    interactions,
    mcp_api,
    reference_panel,
    screen_decisions,
    screen_inventory,
    screen_selection,
)


def _interface(ref, model, got, total, count):
    return {
        "reference": ref, "model": model, "recovered": got, "native": total, "model_count": count,
        "fnat": got / total, "fnonnat": (count - got) / count, "dockq_counts": [got, total, count],
        "published_fnat": f"{got / total:.3f}", "published_fnonnat": f"{(count - got) / count:.3f}",
    }


@pytest.fixture
def folder(tmp_path, monkeypatch):
    def write(file, content):
        path = tmp_path / file
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(content)
        return hashlib.sha256(content).hexdigest()

    observations, rows = [], {}
    # Extras do not penalize complete recovery. A displayed 1.000 can still miss a contact.
    for name, first, later in (("one", (2, 2, 3), (0, 2, 1)), ("two", (2999, 3000, 2999), (2, 2, 2))):
        pair = _interface("AB", "YX", *first)
        rows[name] = {
            "input_sha256": write(f"inference_samples/{name}_generated.cif", f"data_{name}\n".encode()),
            "reference_sha256": write(f"references/{name}.pdb", f"reference {name}".encode()),
            "mapped_sha256": write(f"mapped/{name}.pdb", f"mapped {name}".encode()),
            "report_sha256": write(f"reports/{name}.txt", f"report {name}".encode()),
            "reported": {"method": "fnat_capri_v2", "mapping": "YXZ:ABC",
                         "interfaces": [pair, _interface("AC", "YZ", *later)]},
        }
        observations.append({"candidate_id": name, "endpoint": "Fnat first interface",
                             "unit": "fraction", "value": pair["fnat"]})
    stamp = write(screen_inventory.ATTACHMENT, json.dumps({"fnat": observations}).encode())
    index = {"entries": {k: reference_panel.digest(v) for k, v in rows.items()}, "observations_sha256": stamp}
    write(fnat_review.ARCHIVE, json.dumps({"index": index, "rows": rows}).encode())
    monkeypatch.setattr(fnat_review, "_INDEX_SHA", reference_panel.digest(index))
    return tmp_path


def _report(folder, name=None):
    return screen_inventory.Evidence(folder, name, kind="protein").coverage(
        screen_inventory.BY_KEY["fnat"], include_values=True,
    )


def _choice(folder, name=None):
    choice, = screen_selection.plan(folder, "protein", example=name, available={"fnat": True})
    return choice


def test_only_first_counts_decide_and_no_calculation_starts(folder, monkeypatch):
    monkeypatch.setattr(interactions, "compare_to_reference", lambda *a, **kw: pytest.fail("Ran a new comparison"))
    choice = _choice(folder)
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    assert not screen_selection._with_installation(choice, False).recommended
    report = _report(folder)
    saved = screen_decisions.evaluate("fnat", report)
    assert [d["decision"] for d in saved] == ["pass", "fail"]
    assert "Extra model contacts 1/3" in saved[0]["reason"]
    assert "2999/3000" in saved[1]["reason"]
    assert not fnat_review.readings(report, "one")
    for row in saved:
        name = row["candidate_id"]
        assert row["basis"] == "approved" and row["endpoint"] == "fnat_first_interface"
        assert _choice(folder, name).recommended
        selected = _report(folder, name)
        assert screen_decisions.replay("fnat", selected, [row], example=name) == [row]
        assert not screen_decisions.replay("fnat", selected, [row])
        assert not screen_decisions.replay("fnat", report, [row], example=name)


def test_ordinary_recorded_observations_remain_measurements(folder):
    (folder / fnat_review.ARCHIVE).unlink()
    assert _choice(folder).recommended
    report = _report(folder)
    assert "fnat_reference" not in report
    assert [r["decision"] for r in screen_decisions.evaluate("fnat", report)] == ["undecided", "undecided"]


@pytest.mark.parametrize("file", [
    "mapped/two.pdb", "references/two.pdb", "reports/two.txt", "inference_samples/two_generated.cif",
    "fnat_references.json", "screening_observations.json",
])
def test_incomplete_archive_cannot_issue_decision_even_for_other_example(folder, file):
    (folder / file).write_bytes(b"{}")
    assert not _choice(folder, "one").recommended
    assert not _choice(folder).recommended
    assert all(d["decision"] == "undecided" for d in screen_decisions.evaluate("fnat", _report(folder)))


@pytest.mark.parametrize("change", [
    "reorder", "omit_last", "mapping", "source", "wrong_slot", "scope", "verdict", "unit", "label", "foreign",
])
def test_changed_or_misplaced_receipts_are_rejected(folder, change):
    report = _report(folder)
    saved = screen_decisions.evaluate("fnat", report)
    selection = {"selected": ["fnat"], "attempted": ["fnat"], "recorded_evidence": {"fnat": report},
                 "candidate_decisions": {"fnat": saved}}
    doc = {"method_selection": selection}
    assert screen_decisions.recorded(mcp_api._verdict(doc, include_record=True)["record"]) == {"fnat": saved}
    record = report["fnat_reference"]["rows"]["one"]["reported"]
    if change == "reorder":
        record["interfaces"].reverse()
    elif change == "omit_last":
        record["interfaces"].pop()
    elif change == "mapping":
        record["mapping"] = "XYZ:ABC"
    elif change == "wrong_slot":
        selection["prepared_measurements"] = selection.pop("recorded_evidence")
    elif change == "scope":
        selection["candidate_id"] = "one"
    elif change == "verdict":
        saved[0]["decision"] = "fail"
    elif change == "foreign":
        report["dockq_reference"] = report.pop("fnat_reference")
    else:
        key = "endpoint" if change == "label" else change
        report["observations"][0][key] = "other"
    assert not screen_decisions.recorded(doc)
    assert not screen_decisions.recorded(mcp_api._verdict(doc, include_record=True))


@pytest.mark.parametrize("field, value", [
    ("native", 0), ("recovered", True), ("recovered", 4), ("model_count", -1), ("fnat", False),
    ("fnonnat", 0), ("published_fnat", "0.999"), ("published_fnonnat", "0.000"), ("dockq_counts", [1, 1, 1]),
    ("model", "YX"), ("reference", "BA"),
])
def test_consistency_includes_unscored_interfaces(folder, field, value):
    observed = deepcopy(_report(folder)["fnat_reference"]["rows"]["one"]["reported"])
    assert type(observed["interfaces"][1][field]) is not type(value) or observed["interfaces"][1][field] != value
    observed["interfaces"][1][field] = value
    with pytest.raises(ValueError):
        fnat_review._observation(observed)
