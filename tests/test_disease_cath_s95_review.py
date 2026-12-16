"""Attribution and requested topology checks on synthetic records, separate from the archive."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import cath_s95_review as review
from rfproteina.disease import mcp_api, reference_panel, screen_decisions, screen_inventory, screen_selection

KEY = "cath_s95"


@pytest.fixture
def archive(tmp_path, monkeypatch):
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    rows, observations = {}, []
    for n, label, outcome in (("a", "3.10.11", "yes"), ("b", "3.10.22", "no"), ("c", "", "unmeasured")):
        file = folder / f"{n}_generated.cif"
        data = f"data_{n}\n".encode()
        file.write_bytes(data)
        measured = {
            "example_id": n, "file": file.name, "residues": "20", "type": "T" if label else "N",
            "C": "3" if label else "", "A": "3.10" if label else "", "T": label, "H": "",
            "blocker": "" if label else "no_cath_hit",
        }
        rows[n] = {"input_sha256": hashlib.sha256(data).hexdigest(), "reported": measured, "level": "T",
                   "requested": "3.10.11", "score": outcome}
        title = f"CATH S95 topology {label or 'unclassified'}. Recorded residue count"
        observations.append({"candidate_id": n, "endpoint": title, "value": 20, "unit": "residues"})
    buf = json.dumps({KEY: observations}).encode()
    (tmp_path / screen_inventory.ATTACHMENT).write_bytes(buf)
    index = {"entries": {n: reference_panel.digest(r) for n, r in rows.items()},
             "observations_sha256": hashlib.sha256(buf).hexdigest()}
    monkeypatch.setattr(review, "_INDEX_SHA", reference_panel.digest(index))
    (tmp_path / review.ARCHIVE).write_text(json.dumps({"index": index, "rows": rows}))
    return tmp_path


def _report(folder, example=None):
    return screen_inventory.Evidence(folder, example, kind="protein").coverage(
        screen_inventory.BY_KEY[KEY], include_values=True,
    )


def test_topology_agreement_keeps_unclassified_rows_and_checks_replay(archive):
    choice, = screen_selection.plan(archive, "protein", available={KEY: True})
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    offline, = screen_selection.plan(archive, "protein", available={KEY: False})
    assert not offline.recommended
    report = _report(archive)
    rows = screen_decisions.evaluate(KEY, report)
    assert [(row["decision"], row["basis"]) for row in rows] == [
        ("pass", "program"), ("fail", "program"), ("undecided", "none"),
    ]
    assert "No CATH hit" in rows[2]["reason"]
    for row in rows:
        name = row["candidate_id"]
        assert row["endpoint"] == "cath_s95_topology_agreement"
        individual = _report(archive, name)
        assert set(individual["cath_s95_reference"]["rows"]) == {name}
        assert screen_decisions.evaluate(KEY, individual, example=name) == [row]
        assert not screen_decisions.replay(KEY, report, [row], example=name)
        assert not screen_decisions.replay(KEY, individual, [row])
    doc = {"method_selection": {"selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
                                "candidate_decisions": {KEY: rows}}}
    assert "1 pass, 1 fail, 1 undecided" in screen_decisions.format_lines(doc)[0]
    projected = mcp_api._verdict(doc, include_record=True)
    for view in (doc, projected, projected["record"]):
        assert screen_decisions.recorded(view) == {KEY: rows}
    for key in ("foldseek_search", "gearnet"):
        assert not screen_decisions.replay(key, report, rows)
    altered = deepcopy(rows)
    altered[2].update(decision="fail", basis="program")
    assert not screen_decisions.replay(KEY, report, altered)


def test_h_level_hits_are_compared_only_at_the_requested_depth(archive):
    row = _report(archive)["cath_s95_reference"]["rows"]["a"]
    row["reported"].update(type="H", H="3.10.11.50")
    assert review._compare("a", row)[0] is True
    row["reported"]["H"] = "3.10.22.50"
    with pytest.raises(ValueError):
        review._compare("a", row)


@pytest.mark.parametrize("patch", [
    {"requested": "3.10"}, {"level": "H"}, {"score": "yes"}, {"reported": {"blocker": "no_cath_hit"}},
    {"reported": {"A": "3.30"}}, {"reported": {"T": ""}}, {"reported": {"C": "2"}},
    {"reported": {"example_id": "a"}}, {"reported": {"type": "N"}}, {"reported": {"file": "other.cif"}},
])
def test_unreliable_evidence_cannot_supply_a_failure(archive, patch, monkeypatch):
    report = _report(archive, "b")
    proof = report["cath_s95_reference"]
    row = proof["rows"]["b"]
    if "reported" in patch:
        row["reported"].update(patch["reported"])
    else:
        row.update(patch)
    proof["index"]["entries"]["b"] = reference_panel.digest(row)
    monkeypatch.setattr(review, "_INDEX_SHA", reference_panel.digest(proof["index"]))
    with pytest.raises(ValueError):
        review._compare("b", row)
    result, = screen_decisions.evaluate(KEY, report, example="b")
    assert result["decision"] == "undecided" and result["basis"] == "none"


@pytest.mark.parametrize("change", ["structure", "missing", "labels", "duplicate", "attachment"])
def test_bad_scope_stays_manual_even_for_a_single_file(archive, change):
    file = archive / "inference_samples/b_generated.cif"
    panel = archive / review.ARCHIVE
    if change == "structure":
        file.write_bytes(b"data_replaced\n")
    elif change == "missing":
        file.unlink()
    elif change == "labels":
        panel.write_text(panel.read_text().replace("3.10.22", "3.10.11"))
    elif change == "duplicate":
        panel.write_text('{"rows":{},' + panel.read_text()[1:])
    else:
        file = archive / screen_inventory.ATTACHMENT
        file.write_bytes(file.read_bytes() + b" ")
    choice, = screen_selection.plan(archive, "protein", example="a", available={KEY: True})
    assert not choice.recommended
    report = _report(archive, "a")
    assert "export_blocker" in report
    assert screen_decisions.evaluate(KEY, report, example="a")[0]["decision"] == "undecided"


def test_arbitrary_observations_do_not_inherit_archive_decisions(archive):
    report = _report(archive)
    rows = screen_decisions.evaluate(KEY, report)
    for change in ({"method": "gearnet"}, {"omitted_observations": 1}, {"cath_s95_reference": None},
                   {"observations": report["observations"][:2]}, {"sample_observations": False}):
        assert not screen_decisions.replay(KEY, {**report, **change}, rows)
    (archive / review.ARCHIVE).unlink()
    ordinary = _report(archive)
    assert not screen_decisions.replay(KEY, ordinary, rows)
    assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate(KEY, ordinary))
