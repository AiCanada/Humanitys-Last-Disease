"""Local UniRef50 review fixtures exercise integrity and scope, never a structure verdict."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import (
    mcp_api,
    reference_panel,
    screen_decisions,
    screen_inventory,
    screen_selection,
    uniref_review,
)


@pytest.fixture
def panel(tmp_path, monkeypatch):
    def write(file, data):
        path = tmp_path / file
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(data)
        return hashlib.sha256(data).hexdigest()

    observations, rows = [], {}
    for name, count in (("one", 0), ("two", 2)):
        cluster = "UniRef50_" + name
        reported = {
            "chain": "A", "accession": name, "cluster": cluster,
            "members": [name, *[f"member{i}" for i in range(count)]],
            "native": {"method": "uniref50_cluster_human_members", "units": "human_cluster_members",
                       "measurement": count, "cluster": cluster, "state": "hit" if count else "untested",
                       "blocker": None if count else "cluster_singleton_not_evidence",
                       "paralogs": [f"name{i}" for i in range(count)]},
        }
        rows[name] = {
            "reported": reported,
            "input_sha256": write(f"inference_samples/{name}_generated.cif", f"data_{name}\n".encode()),
            "evidence_sha256": write(f"evidence/{name}.json", json.dumps(reported).encode()),
        }
        observations.append({"candidate_id": name, "endpoint": "Other reviewed human members in UniRef50",
                             "unit": "members", "value": count})
    stamp = write(screen_inventory.ATTACHMENT, json.dumps({"uniref": observations}).encode())
    index = {"entries": {n: reference_panel.digest(r) for n, r in rows.items()}, "observations_sha256": stamp}
    write(uniref_review.ARCHIVE, json.dumps({"index": index, "rows": rows}).encode())
    monkeypatch.setattr(uniref_review, "_INDEX_SHA", reference_panel.digest(index))
    return tmp_path


def _report(folder, name=None):
    return screen_inventory.Evidence(folder, name, kind="protein").coverage(
        screen_inventory.BY_KEY["uniref"], include_values=True,
    )


def _choice(folder, name=None):
    choice, = screen_selection.plan(folder, "protein", example=name, available={"uniref": True})
    return choice


def test_both_original_states_stay_measurements(panel):
    choice = _choice(panel)
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    report = _report(panel)
    rows = screen_decisions.evaluate("uniref", report)
    assert len(rows) == 2
    assert "0 other" in rows[0]["reason"] and "untested" in rows[0]["reason"]
    assert "2 other" in rows[1]["reason"] and "hit" in rows[1]["reason"]
    assert all(d["decision"] == "undecided" and d["basis"] == "none" for d in rows)
    for row in rows:
        name = row["candidate_id"]
        assert row["endpoint"] == uniref_review.ENDPOINT and _choice(panel, name).recommended
        selected = _report(panel, name)
        assert screen_decisions.replay("uniref", selected, [row], example=name) == [row]
        assert not screen_decisions.replay("uniref", report, [row], example=name)
        assert not screen_decisions.replay("uniref", selected, [row])


def test_plain_saved_count_cannot_give_a_native_flag(panel):
    (panel / uniref_review.ARCHIVE).unlink()
    report = _report(panel)
    assert _choice(panel).recommended
    assert "uniref_reference" not in report
    rows = screen_decisions.evaluate("uniref", report)
    assert all(row["decision"] == "undecided" and "endpoint" not in row for row in rows)


@pytest.mark.parametrize("file", [
    "inference_samples/two_generated.cif", "evidence/two.json", uniref_review.ARCHIVE, screen_inventory.ATTACHMENT,
])
def test_archive_damage_disables_review_for_the_other_file_too(panel, file):
    (panel / file).write_bytes(b"{}")
    for name in (None, "one"):
        assert not _choice(panel, name).recommended
        results = screen_decisions.evaluate("uniref", _report(panel, name), example=name)
        assert all("endpoint" not in d and d["decision"] == "undecided" for d in results)


def test_missing_evidence_cannot_show_a_verified_flag(panel):
    (panel / "evidence/one.json").unlink()
    assert not _choice(panel).recommended
    assert "export_blocker" in _report(panel)


@pytest.mark.parametrize("change", [
    "label", "count", "native", "chain", "members", "unit", "status", "scope", "wrong_slot", "fail", "pass",
])
def test_replay_cannot_fabricate_a_different_state(panel, change):
    report = _report(panel)
    saved = screen_decisions.evaluate("uniref", report)
    selection = {"selected": ["uniref"], "attempted": ["uniref"], "recorded_evidence": {"uniref": report},
                 "candidate_decisions": {"uniref": saved}}
    doc = {"method_selection": selection}
    assert screen_decisions.recorded(mcp_api._verdict(doc, include_record=True)["record"]) == {"uniref": saved}
    record = report["uniref_reference"]["rows"]["one"]["reported"]
    if change == "label":
        report["observations"][0]["endpoint"] = "other"
    elif change == "count":
        report["observations"][0]["value"] = False
    elif change == "native":
        record["native"]["state"] = "clear"
    elif change == "chain":
        record["chain"] = "Z"
    elif change == "members":
        record["members"].append("other")
    elif change == "unit":
        report["observations"][0]["unit"] = "percent"
    elif change == "status":
        report["status"] = "partial"
    elif change == "scope":
        selection["candidate_id"] = "one"
    elif change == "wrong_slot":
        selection["prepared_measurements"] = selection.pop("recorded_evidence")
    else:
        saved[0].update(decision=change, basis="approved")
    assert not screen_decisions.recorded(doc)
    assert not screen_decisions.recorded(mcp_api._verdict(doc, include_record=True))


@pytest.mark.parametrize("change", ["truncated", "duplicate", "missing", "false_zero", "clear", "blocker"])
def test_rejects_inconsistent_original_state(panel, change):
    original = _report(panel)["uniref_reference"]["rows"]["one"]["reported"]
    row = deepcopy(original)
    if change == "truncated":
        row["members"] += [str(i) for i in range(24)]
        row["native"].update(state="hit", measurement=24, blocker=None, paralogs=row["members"][1:])
    elif change == "duplicate":
        row["members"] += ["one"]
    elif change == "missing":
        row["members"] = ["other"]
    elif change == "false_zero":
        row["native"]["measurement"] = False
    elif change == "clear":
        row["native"]["state"] = "clear"
    else:
        row["native"]["blocker"] = None
    with pytest.raises(ValueError):
        uniref_review._observation(row)
