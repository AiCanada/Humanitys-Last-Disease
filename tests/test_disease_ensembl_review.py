"""Offline Ensembl archive checks using synthetic records and inert file bytes."""

import hashlib
import json

import pytest

from rfproteina.disease import (
    ensembl_review,
    mcp_api,
    reference_panel,
    screen_decisions,
    screen_inventory,
    screen_selection,
)

KEY = "ensembl_paralog"
PROOF = "ensembl_reference"


@pytest.fixture
def panel(tmp_path, monkeypatch):
    def write(name, data):
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(data)
        return hashlib.sha256(data).hexdigest()

    observations, rows = [], {}
    for i, (name, identity, count) in enumerate((("one", 24.1234, 3), ("two", 58.75, 5)), start=1):
        accession = f"Q0ZZZ{i}"
        reported = {
            "chain": "A", "accession": accession, "cluster": "UniRef50_" + accession,
            "gene": f"TEST{i}", "gene_id": f"ENSG9999999999{i}", "closest": f"ENSG9999999999{i + 2}",
            "examined": count, "scored": count, "identity": identity,
        }
        rows[name] = {
            "reported": reported,
            "input_sha256": write(f"inference_samples/{name}_generated.cif", f"data_{name}\n".encode()),
            "evidence_sha256": write(f"evidence/{name}.json", json.dumps(reported).encode()),
        }
        observations.append({"candidate_id": name, "endpoint": "Highest reported paralog identity",
                             "unit": "percent", "value": identity})
    stamp = write(screen_inventory.ATTACHMENT, json.dumps({KEY: observations}).encode())
    index = {"entries": {name: reference_panel.digest(row) for name, row in rows.items()}, "observations_sha256": stamp}
    write("ensembl_references.json", json.dumps({"index": index, "rows": rows}).encode())
    monkeypatch.setattr(ensembl_review, "_INDEX_SHA", reference_panel.digest(index))
    return tmp_path


def _report(folder, name=None):
    return screen_inventory.Evidence(folder, name, kind="protein").coverage(
        screen_inventory.BY_KEY[KEY], include_values=True,
    )


def _choice(folder, name=None):
    choice, = screen_selection.plan(folder, "protein", example=name, available={KEY: True})
    return choice


def _screen(report, saved):
    return {"method_selection": {
        "selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
        "candidate_decisions": {KEY: saved},
    }}


def test_verified_readings_are_measurements_in_folder_and_candidate_views(panel):
    choice = _choice(panel)
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    report = _report(panel)
    saved = screen_decisions.evaluate(KEY, report)
    assert [r["candidate_id"] for r in saved] == ["one", "two"]
    assert saved[0]["reason"] == (
        "Measurement only. Chain A, TEST1 (Q0ZZZ1). Highest reported paralog identity 24.1234% "
        "across 3 of 3 comparisons. No acceptance limit."
    )
    assert "58.75% across 5 of 5" in saved[1]["reason"]
    for row in saved:
        assert row["endpoint"] == "ensembl_paralog_identity"
        assert row["decision"] == "undecided" and row["basis"] == "none"
        name = row["candidate_id"]
        assert _choice(panel, name).recommended
        selected = _report(panel, name)
        assert set(selected[PROOF]["rows"]) == {name} and selected[PROOF]["index"] == report[PROOF]["index"]
        assert screen_decisions.replay(KEY, selected, [row], example=name) == [row]
        assert not screen_decisions.replay(KEY, report, [row], example=name)
        assert not screen_decisions.replay(KEY, selected, [row])
    doc = _screen(report, saved)
    public = mcp_api._verdict(doc, include_record=True)
    for view in (doc, public, public["record"]):
        assert screen_decisions.recorded(view) == {KEY: saved}


def test_plain_percentages_have_no_verified_metadata(panel):
    verified = screen_decisions.evaluate(KEY, _report(panel))
    (panel / ensembl_review.ARCHIVE).unlink()
    report = _report(panel)
    assert _choice(panel).recommended and PROOF not in report
    rows = screen_decisions.evaluate(KEY, report)
    assert len(rows) == 2
    assert all(r["decision"] == "undecided" and r["basis"] == "none" and "endpoint" not in r for r in rows)
    assert not screen_decisions.replay(KEY, report, verified)


def test_old_receipt_without_decisions_is_not_reclassified(panel):
    doc = _screen(_report(panel), [])
    del doc["method_selection"]["candidate_decisions"]
    public = mcp_api._verdict(doc, include_record=True)
    for view in (doc, public, public["record"]):
        assert not screen_decisions.recorded(view)
        assert KEY not in view["method_selection"].get("candidate_decisions", {})


@pytest.mark.parametrize("file", [
    "inference_samples/two_generated.cif", "evidence/two.json", ensembl_review.ARCHIVE, screen_inventory.ATTACHMENT,
])
def test_changed_evidence_in_any_part_of_the_panel_disables_both_recommendations(panel, file):
    path = panel / file
    if file == ensembl_review.ARCHIVE:
        # The index authenticates JSON values. The input files themselves use byte hashes.
        archive = json.loads(path.read_bytes())
        archive["rows"]["two"]["reported"]["identity"] = 58.74
        path.write_bytes(json.dumps(archive).encode())
    else:
        path.write_bytes(path.read_bytes() + b" ")
    for name in (None, "one"):
        assert not _choice(panel, name).recommended
        report = _report(panel, name)
        assert "export_blocker" in report and PROOF not in report
        rows = screen_decisions.evaluate(KEY, report, example=name)
        assert rows and all(r["decision"] == "undecided" and "endpoint" not in r for r in rows)


def test_json_whitespace_preserves_the_verified_index_but_duplicate_keys_do_not(panel):
    path = panel / ensembl_review.ARCHIVE
    data = path.read_bytes()
    before = _report(panel)
    path.write_bytes(data + b" ")
    assert _report(panel) == before and _choice(panel).recommended
    path.write_bytes(b'{"rows": {},' + data[1:])
    assert not _choice(panel).recommended and not _choice(panel, "one").recommended
    assert "export_blocker" in _report(panel)


def test_missing_companion_is_not_a_verified_observation(panel):
    (panel / "evidence/one.json").unlink()
    assert not _choice(panel).recommended
    assert "export_blocker" in _report(panel)


@pytest.mark.parametrize("change", [
    "label", "identity", "chain", "count", "unit", "status", "scope", "wrong_slot", "duplicate_slot",
    "different_method", "wrong_candidate", "unverified_source", "omitted", "pass", "fail",
])
def test_changed_receipts_cannot_replay_in_local_or_public_views(panel, change):
    report = _report(panel)
    saved = screen_decisions.evaluate(KEY, report)
    doc = _screen(report, saved)
    selection = doc["method_selection"]
    row = report[PROOF]["rows"]["one"]["reported"]
    observation = report["observations"][0]
    if change == "label":
        observation["endpoint"] = "Other identity"
    elif change == "identity":
        observation["value"] = row["identity"] = 24.125
    elif change == "chain":
        row["chain"] = "B"
    elif change == "count":
        row["scored"] = 1
    elif change == "unit":
        observation["unit"] = "fraction"
    elif change == "status":
        report["status"] = "partial"
    elif change == "scope":
        selection["candidate_id"] = "one"
    elif change == "wrong_slot":
        doc[KEY] = selection.pop("recorded_evidence")[KEY]
    elif change == "duplicate_slot":
        selection["prepared_measurements"] = {KEY: report}
    elif change == "different_method":
        report["method"] = "uniref"
    elif change == "wrong_candidate":
        observation["candidate_id"] = "two"
    elif change == "unverified_source":
        observation["source"] = "published_metrics"
    elif change == "omitted":
        report["omitted_observations"] = 1
    else:
        saved[0].update(decision=change, basis="approved")
    public = mcp_api._verdict(doc, include_record=True)
    for view in (doc, public, public["record"]):
        assert not screen_decisions.recorded(view)


def test_public_views_discard_saved_readings_when_redaction_changes_a_verified_id(panel, monkeypatch):
    report = _report(panel)
    saved = screen_decisions.evaluate(KEY, report)
    assert len(saved) == 2
    doc = _screen(report, saved)
    original = mcp_api._redact
    hidden = report[PROOF]["rows"]["one"]["reported"]["gene_id"]

    def withhold(value):
        return "[omitted]" if value == hidden else original(value)

    monkeypatch.setattr(mcp_api, "_redact", withhold)
    public = mcp_api._verdict(doc, include_record=True)
    assert hidden not in json.dumps(public)
    for view in (public, public["record"]):
        assert KEY not in view["method_selection"].get("candidate_decisions", {})
        assert not screen_decisions.recorded(view)
    assert screen_decisions.recorded(doc) == {KEY: saved}


def _change_metadata(panel, monkeypatch, changes):
    """Repin the test row to exercise semantic checks separately from digest checks."""
    report = _report(panel, "one")
    proof = report[PROOF]
    row = proof["rows"]["one"]
    row["reported"].update(changes)
    report["observations"][0]["value"] = row["reported"]["identity"]
    proof["index"]["entries"]["one"] = reference_panel.digest(row)
    monkeypatch.setattr(ensembl_review, "_INDEX_SHA", reference_panel.digest(proof["index"]))
    return report


@pytest.mark.parametrize(("identity", "count"), [(0.0, 1), (100.0, 500)])
def test_inclusive_bounds_remain_undecided(panel, monkeypatch, identity, count):
    report = _change_metadata(panel, monkeypatch, {"identity": identity, "examined": count, "scored": count})
    row, = screen_decisions.evaluate(KEY, report, example="one")
    assert row["endpoint"] == "ensembl_paralog_identity"
    assert row["decision"] == "undecided" and row["basis"] == "none"


@pytest.mark.parametrize("changes", [
    {"identity": -0.01}, {"identity": 100.01}, {"identity": False}, {"identity": "24.1234"},
    {"examined": 0, "scored": 0}, {"examined": 501, "scored": 501}, {"examined": 4},
    {"examined": True, "scored": 1}, {"examined": 1, "scored": True},
    {"gene_id": "ENSG123"}, {"closest": "ENSG99999999991"}, {"closest": "ENST99999999993"},
    {"accession": "invalid", "cluster": "UniRef50_invalid"}, {"cluster": "UniRef50_Q0ZZZ2"},
    {"chain": ""}, {"gene": "  "},
])
def test_inconsistent_metadata_cannot_be_verified_even_if_pinned(panel, monkeypatch, changes):
    report = _change_metadata(panel, monkeypatch, changes)
    assert not ensembl_review.readings(report, "one")
    row, = screen_decisions.evaluate(KEY, report, example="one")
    assert row["decision"] == "undecided" and "endpoint" not in row
