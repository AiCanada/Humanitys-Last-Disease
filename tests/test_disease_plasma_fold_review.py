"""Check the HPA source flag, attribution, and report replay with test-only records."""

import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import mcp_api, screen_decisions, screen_inventory, screen_selection
from rfproteina.disease import plasma_fold_review as review

KEY = "plasma_fold"


def _sha(content):
    return hashlib.sha256(content).hexdigest()


@pytest.fixture
def study(tmp_path, monkeypatch):
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    rows = {}
    observations = []
    for name, fold, adj in (("a", "0.5", "0.01"), ("b", "-0.75", "0.02")):
        data = f"data_{name}\n".encode()
        (folder / f"{name}_generated.cif").write_bytes(data)
        rows[name] = {"input_sha256": _sha(data), "gene": name.upper(), "chain": "X",
                      "accession": "Ref" + name, "logFC": fold, "adjusted_p": adj}
        observations.extend([
            {"candidate_id": name, "endpoint": "HPA log2 fold change", "value": float(fold), "unit": "log2"},
            {"candidate_id": name, "endpoint": "HPA adjusted p-value", "value": float(adj), "unit": "probability"},
        ])
    table = b"gene\tlog2_fold_change\tsource\nA\t0.5\tFixture\nB\t-0.75\tFixture\n"
    (tmp_path / "plasma_fold.tsv").write_bytes(table)
    attachment = json.dumps({KEY: observations}).encode()
    (tmp_path / screen_inventory.ATTACHMENT).write_bytes(attachment)
    study = {"disease": "Example", "control": "Healthy", "rows": rows, "observations_sha256": _sha(attachment),
             "table_sha256": _sha(table)}
    (tmp_path / review.ARCHIVE).write_text(json.dumps(study))
    pins = {n: review._digest(dict(study, rows={n: r})) for n, r in rows.items()}
    monkeypatch.setattr(review, "_SCOPES", {None: review._digest(study), **pins})
    return tmp_path


def _report(study, name=None):
    evidence = screen_inventory.Evidence(study, name, kind="protein")
    return evidence.coverage(screen_inventory.BY_KEY[KEY], include_values=True)


@pytest.mark.parametrize(("fold", "p", "expected"), [
    (-0.501, 0.049, True), (0.7, 0.0, True), (0.5, 0.01, False), (-0.5, 0.01, False),
    (0.9, 0.05, False), (0.0, 0.0, False), (0.6, 1.0, False),
])
def test_published_hpa_flag_uses_both_strict_comparisons(fold, p, expected):
    assert review._flag(fold, p) is expected


@pytest.mark.parametrize(("fold", "p"), [
    (float("inf"), 0.02), (float("nan"), 0.01), (-0.8, float("nan")), (0.8, -0.01), (-0.8, 1.1),
])
def test_invalid_values_are_not_negative_comparisons(fold, p):
    with pytest.raises(ValueError):
        review._flag(fold, p)


def test_review_preserves_the_group_comparison_and_selected_scope(study):
    choice, = screen_selection.plan(study, "protein", available={KEY: True})
    assert choice.recommended and choice.method.operation == "recorded_evidence"
    report = _report(study)
    rows = screen_decisions.evaluate(KEY, report)
    assert [row["candidate_id"] for row in rows] == ["a", "b"]
    assert "was unflagged" in rows[0]["reason"] and "was flagged" in rows[1]["reason"]
    for row in rows:
        name = row["candidate_id"]
        assert row["decision"] == "undecided" and row["basis"] == "none"
        assert row["endpoint"] == review.ENDPOINT
        individual = _report(study, name)
        assert set(individual["hpa_comparison"]["rows"]) == {name}
        assert screen_decisions.evaluate(KEY, individual, example=name) == [row]
        assert not screen_decisions.replay(KEY, report, [row], example=name)
        assert not screen_decisions.replay(KEY, individual, [row])
    doc = {"method_selection": {"selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
                                "candidate_decisions": {KEY: rows}}}
    projected = mcp_api._verdict(doc, include_record=True)
    for view in (doc, projected, projected["record"]):
        assert screen_decisions.recorded(view) == {KEY: rows}
    altered = deepcopy(rows)
    altered[0]["reason"] = altered[1]["reason"]
    assert not screen_decisions.replay(KEY, report, altered)
    for decision in ("pass", "fail"):
        changed = deepcopy(rows)
        changed[1].update(decision=decision, basis="approved")
        assert not screen_decisions.replay(KEY, report, changed)


@pytest.mark.parametrize("filename", [
    "inference_samples/b_generated.cif", "plasma_fold.tsv", "screening_observations.json", review.ARCHIVE,
])
def test_wrong_source_blocks_even_an_individual_review(study, filename):
    path = study / filename
    if filename == review.ARCHIVE:
        path.write_text(path.read_text().replace("Healthy", "Class"))
    else:
        path.write_bytes(path.read_bytes() + b" ")
    report = _report(study, "a")
    assert "export_blocker" in report and "hpa_comparison" not in report
    choice, = screen_selection.plan(study, "protein", available={KEY: True}, example="a")
    assert not choice.recommended
    assert all(r["decision"] == "undecided" for r in screen_decisions.evaluate(KEY, report, example="a"))


@pytest.mark.parametrize("change", ["flag", "p", "scope", "unit", "count", "control", "association", "method"])
def test_replay_refuses_altered_evidence(study, change):
    report = _report(study)
    saved = screen_decisions.evaluate(KEY, report)
    if change == "flag":
        report["observations"][0]["value"] = 1.0
    elif change == "p":
        report["observations"][1]["value"] = None
    elif change == "scope":
        report["observations"].pop()
    elif change == "unit":
        report["observations"][0]["unit"] = "linear"
    elif change == "count":
        report["omitted_observations"] = 1
    elif change == "control":
        report["hpa_comparison"]["control"] = "Class"
    elif change == "association":
        report["hpa_comparison"]["rows"]["a"]["chain"] = "B"
    else:
        report["method"] = "hpa"
    assert not review.readings(report, None)
    assert not screen_decisions.replay(KEY, report, saved)


def test_regular_attachments_receive_no_hpa_label(study):
    (study / review.ARCHIVE).unlink()
    rows = screen_decisions.evaluate(KEY, _report(study))
    assert len(rows) == 2
    assert all(r["decision"] == "undecided" and "endpoint" not in r for r in rows)
