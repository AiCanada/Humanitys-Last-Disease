"""Regression checks for saved contact-surface observations. All inputs are inert software fixtures."""

import hashlib
import json

import pytest

from rfproteina.disease import (
    contact_surface_review,
    mcp_api,
    reference_panel,
    screen_decisions,
    screen_inventory,
    screen_selection,
)

KEY = "contact_surface"
PROOF = "contact_surface_reference"
EXPECTED = (("undecided", "none"), ("undecided", "none"))


@pytest.fixture
def panel(tmp_path, monkeypatch):
    def write(name, data):
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(data)
        return hashlib.sha256(data).hexdigest()

    observations, rows = [], {}
    for name, raw, value in (("one", 12.345678, 12.3457), ("two", 0.0, 0.0)):
        reported = {
            "case": name, "selected_chain": "A", "measured_chain": "B",
            "contact_ms": value, "raw": raw, "atoms": 12, "formats_agree": True,
        }
        rows[name] = {
            "reported": reported,
            "input_sha256": write(f"inference_samples/{name}_generated.cif", f"data_{name}\n".encode()),
            "evidence_sha256": write(f"evidence/{name}.json", json.dumps(reported).encode()),
        }
        observations.append({"candidate_id": name, "endpoint": "Contact surface on B facing A",
                             "unit": "A^2", "value": value})
    stamp = write(screen_inventory.ATTACHMENT, json.dumps({KEY: observations}).encode())
    index = {"entries": {name: reference_panel.digest(row) for name, row in rows.items()}, "observations_sha256": stamp}
    write("contact_surface_references.json", json.dumps({"index": index, "rows": rows}).encode())
    monkeypatch.setattr(contact_surface_review, "_INDEX_SHA", reference_panel.digest(index))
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


def test_both_fixed_chain_measurements_preserve_candidate_and_folder_scope(panel):
    choice = _choice(panel)
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    offline = _choice(panel, installed=False)
    assert offline.applicable and not offline.recommended and offline.producer_installed is False
    report = _report(panel)
    readings = contact_surface_review.readings(report, None)
    saved = screen_decisions.evaluate(KEY, report)
    assert [row["candidate_id"] for row in saved] == ["one", "two"]
    assert tuple((d["decision"], d["basis"]) for d in saved) == EXPECTED
    assert [o["value"] for o in report["observations"]] == [12.3457, 0.0]
    for row in saved:
        name = row["candidate_id"]
        assert row["endpoint"] == "contact_surface_ab"
        assert readings[name][0] is {"undecided": None, "pass": True, "fail": False}[row["decision"]]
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


def test_standalone_scalars_keep_their_values_without_claiming_verified_chain_metadata(panel):
    saved = screen_decisions.evaluate(KEY, _report(panel))
    (panel / contact_surface_review.ARCHIVE).unlink()
    report = _report(panel)
    assert _choice(panel).recommended and PROOF not in report
    assert [o["value"] for o in report["observations"]] == [12.3457, 0.0]
    rows = screen_decisions.evaluate(KEY, report)
    assert len(rows) == 2
    assert all(r["decision"] == "undecided" and "endpoint" not in r for r in rows)
    assert not screen_decisions.replay(KEY, report, saved)


def test_sample_value_cannot_replace_or_supplement_the_archived_observations(panel):
    samples = {"samples": [{"example_id": "one", "contact_ms": 12.3457}]}
    (panel / "screen.json").write_bytes(json.dumps(samples).encode())
    report = _report(panel)
    assert report["sample_observations"] == 1
    assert not _choice(panel).recommended
    assert not contact_surface_review.readings(report, None)
    assert all(d["decision"] == "undecided" for d in screen_decisions.evaluate(KEY, report))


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
    archive = panel / contact_surface_review.ARCHIVE
    if change == "structure":
        (panel / "inference_samples/two_generated.cif").write_bytes(b"data_changed\n")
    elif change == "missing":
        companion.unlink()
    elif change == "companion":
        companion.write_bytes(b"{}")
    elif change == "archive":
        data = json.loads(archive.read_bytes())
        data["rows"]["two"]["reported"]["formats_agree"] = False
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
    "candidate_id", "source", "endpoint", "unit", "changed_value", "boolean_zero", "raw", "missing_proof",
    "row_order", "extra_source", "extra_metric", "missing_observation",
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
        forged = "fail" if saved[0]["decision"] == "pass" else "pass"
        saved[0].update(decision=forged, basis="approved")
    elif change == "status":
        report["status"] = "partial"
    elif change == "omitted":
        report["omitted_observations"] = 1
    elif change == "raw":
        report[PROOF]["rows"]["one"]["reported"]["raw"] = 12.345679
    elif change == "row_order":
        report["observations"].reverse()
    elif change == "extra_source":
        report["sample_observations"] = 1
    elif change == "extra_metric":
        report["metric_cells"] = 1
    elif change == "missing_observation":
        report["observations"].pop()
    elif change == "missing_proof":
        del report[PROOF]["rows"]["two"]
    elif change == "changed_value":
        observation["value"] = 12.3456
    elif change == "boolean_zero":
        report["observations"][1]["value"] = False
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
        return "[omitted]" if value == "one" else original(value)

    monkeypatch.setattr(mcp_api, "_redact", withhold)
    public = mcp_api._verdict(doc, include_record=True)
    for view in (public, public["record"]):
        assert KEY not in view["method_selection"].get("candidate_decisions", {})
        assert not screen_decisions.recorded(view)
    assert screen_decisions.recorded(doc) == {KEY: saved}


def _repin(panel, monkeypatch, change, *, omitted=None):
    """Exercise validation even when the source index authenticates the test data."""
    report = _report(panel, "one")
    proof = report[PROOF]
    row = proof["rows"]["one"]
    reported = row["reported"]
    reported.update(change)
    if omitted:
        del reported[omitted]
    if "contact_ms" in reported:
        report["observations"][0]["value"] = reported["contact_ms"]
    proof["index"]["entries"]["one"] = reference_panel.digest(row)
    monkeypatch.setattr(contact_surface_review, "_INDEX_SHA", reference_panel.digest(proof["index"]))
    return report


@pytest.mark.parametrize(("raw", "displayed"), [(0.03125, 0.0312), (0.000051, 0.0001), (0.0, 0.0)])
def test_four_decimal_display_preserves_zero_status(panel, monkeypatch, raw, displayed):
    report = _repin(panel, monkeypatch, {"raw": raw, "contact_ms": displayed})
    row, = screen_decisions.evaluate(KEY, report, example="one")
    assert row["endpoint"] == "contact_surface_ab"
    assert (row["decision"], row["basis"]) == EXPECTED[1 if raw == 0 else 0]


def _assert_unverified(report):
    assert not contact_surface_review.readings(report, "one")
    row, = screen_decisions.evaluate(KEY, report, example="one")
    assert row["decision"] == "undecided" and row["basis"] == "none" and "endpoint" not in row


@pytest.mark.parametrize("change", [
    {"case": "two"}, {"selected_chain": "B", "measured_chain": "A"}, {"measured_chain": "A"},
    {"selected_chain": "C"}, {"measured_chain": "C"},
    {"atoms": 0}, {"atoms": -1}, {"atoms": 1.5}, {"atoms": True},
    {"formats_agree": False}, {"formats_agree": 1},
    {"contact_ms": 12.3456}, {"contact_ms": 12.345678}, {"contact_ms": None}, {"contact_ms": "12.3457"},
    {"contact_ms": -1.0, "raw": -1.0}, {"contact_ms": False, "raw": 0.0}, {"contact_ms": 0.0, "raw": False},
    {"contact_ms": 0.0, "raw": 0.000049}, {"contact_ms": 0.0001, "raw": 0.0},
    {"raw": None}, {"raw": "12.345678"},
])
def test_invalid_metadata_cannot_create_a_verified_reading(panel, monkeypatch, change):
    _assert_unverified(_repin(panel, monkeypatch, change))


@pytest.mark.parametrize("field", [
    "case", "selected_chain", "measured_chain", "atoms", "formats_agree", "contact_ms", "raw",
])
def test_missing_metadata_cannot_create_a_verified_reading(panel, monkeypatch, field):
    _assert_unverified(_repin(panel, monkeypatch, {}, omitted=field))


@pytest.mark.parametrize("field", ["raw", "contact_ms"])
@pytest.mark.parametrize("number", [float("nan"), float("inf"), float("-inf")])
def test_nonfinite_receipts_are_rejected_without_throwing(panel, field, number):
    report = _report(panel, "one")
    report[PROOF]["rows"]["one"]["reported"][field] = number
    _assert_unverified(report)
