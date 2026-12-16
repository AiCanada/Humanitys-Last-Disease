"""Regression checks for saved MMseqs2 metadata. All inputs are inert software fixtures."""

import hashlib
import json

import pytest

from rfproteina.disease import (
    mcp_api,
    mmseqs_review,
    offtarget,
    reference_panel,
    screen_decisions,
    screen_inventory,
    screen_selection,
)

KEY = "mmseqs"
PROOF = "mmseqs_reference"


@pytest.fixture
def panel(tmp_path, monkeypatch):
    def write(name, data):
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(data)
        return hashlib.sha256(data).hexdigest()

    def unexpected_run(*args, **kwargs):
        pytest.fail("Reviewing an archive must not start a search")

    monkeypatch.setattr(offtarget, "offtarget_scan", unexpected_run)
    monkeypatch.setattr(offtarget, "run_tool", unexpected_run)
    native = {
        "one": {"state": "clear", "measurement": 0.0, "blocker": None,
                "off_target": None, "skipped_on_target": False},
        "two": {"state": "hit", "measurement": 0.75, "blocker": None,
                "off_target": "Q0ZZZ1", "skipped_on_target": False,
                "identity": 0.75, "coverage": 0.625, "evalue": 0.0001, "bits": 100.0},
    }
    observations, rows = [], {}
    for i, (name, result) in enumerate(native.items(), start=1):
        reported = {"case": name, "chain": "A", "positions": 100, "completed": True,
                    "table_rows": i, "native": result}
        rows[name] = {
            "reported": reported,
            "input_sha256": write(f"inference_samples/{name}_generated.cif", f"data_{name}\n".encode()),
            "evidence_sha256": write(f"evidence/{name}.json", json.dumps(reported).encode()),
        }
        observations.append({"candidate_id": name, "endpoint": "Highest scoring qualifying match identity",
                             "unit": "fraction", "value": result["measurement"]})
    stamp = write(screen_inventory.ATTACHMENT, json.dumps({KEY: observations}).encode())
    index = {"entries": {name: reference_panel.digest(row) for name, row in rows.items()}, "observations_sha256": stamp}
    write("mmseqs_references.json", json.dumps({"index": index, "rows": rows}).encode())
    monkeypatch.setattr(mmseqs_review, "_INDEX_SHA", reference_panel.digest(index))
    return tmp_path


def _report(folder, name=None):
    return screen_inventory.Evidence(folder, name, kind="protein").coverage(
        screen_inventory.BY_KEY[KEY], include_values=True,
    )


def _choice(folder, name=None, *, installed=True):
    choice, = screen_selection.plan(folder, "protein", example=name, available={KEY: installed})
    return choice


def _screen(report, saved):
    return {"method_selection": {
        "selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
        "candidate_decisions": {KEY: saved},
    }}


def test_only_verified_native_states_receive_a_program_decision(panel):
    choice = _choice(panel)
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    offline = _choice(panel, installed=False)
    assert offline.applicable and not offline.recommended and offline.producer_installed is False
    report = _report(panel)
    readings = mmseqs_review.readings(report, None)
    assert readings["one"][0] is True and readings["two"][0] is False
    saved = screen_decisions.evaluate(KEY, report)
    assert [(d["candidate_id"], d["decision"]) for d in saved] == [("one", "pass"), ("two", "fail")]
    for row in saved:
        name = row["candidate_id"]
        assert row["basis"] == "program" and row["endpoint"] == "mmseqs_reference_match"
        assert row["reason"] and row["reason"] == readings[name][1]
        assert _choice(panel, name).recommended
        selected = _report(panel, name)
        assert set(selected[PROOF]["rows"]) == {name} and selected[PROOF]["index"] == report[PROOF]["index"]
        assert screen_decisions.replay(KEY, selected, [row], example=name) == [row]
        assert not screen_decisions.replay(KEY, selected, [row])
        assert not screen_decisions.replay(KEY, report, [row], example=name)
    doc = _screen(report, saved)
    public = mcp_api._verdict(doc, include_record=True)
    for view in (doc, public, public["record"]):
        assert screen_decisions.recorded(view) == {KEY: saved}


def test_plain_saved_fractions_cannot_establish_native_states(panel):
    saved = screen_decisions.evaluate(KEY, _report(panel))
    (panel / mmseqs_review.ARCHIVE).unlink()
    report = _report(panel)
    assert _choice(panel).recommended and PROOF not in report
    assert [o["value"] for o in report["observations"]] == [0.0, 0.75]
    rows = screen_decisions.evaluate(KEY, report)
    assert len(rows) == 2
    assert all(r["decision"] == "undecided" and "endpoint" not in r for r in rows)
    assert not screen_decisions.replay(KEY, report, saved)


def test_replay_does_not_classify_old_unscored_records(panel):
    doc = _screen(_report(panel), [])
    del doc["method_selection"]["candidate_decisions"]
    public = mcp_api._verdict(doc, include_record=True)
    for view in (doc, public, public["record"]):
        assert not screen_decisions.recorded(view)
        assert KEY not in view["method_selection"].get("candidate_decisions", {})


@pytest.mark.parametrize("change", ["structure", "missing", "companion", "archive", "duplicate", "attachment"])
def test_archive_damage_blocks_the_complete_panel_even_for_the_other_candidate(panel, change):
    companion = panel / "evidence/two.json"
    archive = panel / mmseqs_review.ARCHIVE
    if change == "structure":
        (panel / "inference_samples/two_generated.cif").write_bytes(b"data_changed\n")
    elif change == "missing":
        companion.unlink()
    elif change == "companion":
        companion.write_bytes(b"{}")
    elif change == "archive":
        data = json.loads(archive.read_bytes())
        data["rows"]["two"]["reported"]["completed"] = False
        archive.write_bytes(json.dumps(data).encode())
    elif change == "duplicate":
        archive.write_bytes(b'{"rows":{},' + archive.read_bytes()[1:])
    else:
        path = panel / screen_inventory.ATTACHMENT
        path.write_bytes(path.read_bytes() + b" ")
    for name in (None, "one"):
        assert not _choice(panel, name).recommended
        report = _report(panel, name)
        assert "export_blocker" in report and PROOF not in report
        rows = screen_decisions.evaluate(KEY, report, example=name)
        assert rows and all(d["decision"] == "undecided" and "endpoint" not in d for d in rows)


@pytest.mark.parametrize("change", [
    "wrong_slot", "duplicate_slot", "scope", "wrong_method", "foreign", "verdict", "status", "omitted",
    "candidate_id", "source", "endpoint", "unit", "changed_value", "boolean_zero", "native", "missing_proof",
])
def test_inconsistent_receipts_cannot_replay_locally_or_publicly(panel, change):
    report = _report(panel)
    saved = screen_decisions.evaluate(KEY, report)
    doc = _screen(report, saved)
    selection = doc["method_selection"]
    observation = report["observations"][0]
    if change == "wrong_slot":
        doc[KEY] = selection.pop("recorded_evidence")[KEY]
    elif change == "duplicate_slot":
        selection["prepared_measurements"] = {KEY: report}
    elif change == "scope":
        selection["candidate_id"] = "one"
    elif change == "wrong_method":
        report["method"] = "foldseek_search"
    elif change == "foreign":
        report["uniref_reference"] = report.pop(PROOF)
    elif change == "verdict":
        saved[0]["decision"] = "fail"
    elif change == "status":
        report["status"] = "partial"
    elif change == "omitted":
        report["omitted_observations"] = 1
    elif change == "native":
        report[PROOF]["rows"]["two"]["reported"]["native"]["bits"] += 1
    elif change == "missing_proof":
        del report[PROOF]["rows"]["two"]
    elif change in {"changed_value", "boolean_zero"}:
        observation["value"] = 0.75 if change == "changed_value" else False
    else:
        observation[change] = "other"
    public = mcp_api._verdict(doc, include_record=True)
    for view in (doc, public, public["record"]):
        assert not screen_decisions.recorded(view)


def test_when_redaction_changes_the_record_both_public_views_omit_its_verdict(panel, monkeypatch):
    report = _report(panel)
    saved = screen_decisions.evaluate(KEY, report)
    doc = _screen(report, saved)
    original = mcp_api._redact

    def withhold(value):
        return "[omitted]" if value == "Q0ZZZ1" else original(value)

    monkeypatch.setattr(mcp_api, "_redact", withhold)
    public = mcp_api._verdict(doc, include_record=True)
    for view in (public, public["record"]):
        assert KEY not in view["method_selection"].get("candidate_decisions", {})
        assert not screen_decisions.recorded(view)
    assert screen_decisions.recorded(doc) == {KEY: saved}


def _repin(panel, monkeypatch, name, fields, native):
    """Test semantic validation separately from the panel's hash check."""
    report = _report(panel, name)
    proof = report[PROOF]
    row = proof["rows"][name]
    reported = row["reported"]
    reported.update(fields)
    reported["native"].update(native)
    report["observations"][0]["value"] = reported["native"]["measurement"]
    proof["index"]["entries"][name] = reference_panel.digest(row)
    monkeypatch.setattr(mmseqs_review, "_INDEX_SHA", reference_panel.digest(proof["index"]))
    return report


def test_a_completed_empty_table_can_have_a_native_clear(panel, monkeypatch):
    report = _repin(panel, monkeypatch, "one", {"table_rows": 0}, {})
    row, = screen_decisions.evaluate(KEY, report, example="one")
    assert row["decision"] == "pass" and row["basis"] == "program"


@pytest.mark.parametrize(("name", "fields", "native"), [
    ("one", {"completed": False, "table_rows": 0}, {}),
    ("one", {"completed": 1}, {}),
    ("one", {"table_rows": -1}, {}),
    ("one", {"table_rows": False}, {}),
    ("one", {"positions": 0}, {}),
    ("one", {"positions": True}, {}),
    ("one", {"chain": ""}, {}),
    ("one", {"case": "two"}, {}),
    ("one", {}, {"state": "untested"}),
    ("one", {}, {"blocker": "alignment_result_unreadable"}),
    ("one", {}, {"measurement": 0.75}),
    ("one", {}, {"measurement": False}),
    ("one", {}, {"off_target": "Q0ZZZ1"}),
    ("two", {"table_rows": 0}, {}),
    ("two", {}, {"state": "unsupported"}),
    ("two", {}, {"blocker": "mmseqs_result_invalid"}),
    ("two", {}, {"off_target": None}),
    ("two", {}, {"identity": 0.85}),
    ("two", {}, {"identity": 1.01, "measurement": 1.01}),
    ("two", {}, {"coverage": -0.01}),
    ("two", {}, {"coverage": True}),
    ("two", {}, {"evalue": -1}),
    ("two", {}, {"bits": False}),
])
def test_invalid_native_records_never_issue_a_verdict_even_if_pinned(panel, monkeypatch, name, fields, native):
    report = _repin(panel, monkeypatch, name, fields, native)
    assert not mmseqs_review.readings(report, name)
    row, = screen_decisions.evaluate(KEY, report, example=name)
    assert row["decision"] == "undecided" and row["basis"] == "none" and "endpoint" not in row
