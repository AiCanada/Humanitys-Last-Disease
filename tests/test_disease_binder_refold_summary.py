"""A vote belongs to one predictor, one set of chain roles and one generated structure."""

import itertools

import pytest

from rfproteina.disease.binder_refold_summary import METHODS, campaign_thresholds, from_screen, summarize

_PASS = {"ipsae_min": 0.5, "iptm": 0.5, "target_aligned_binder_ca_rmsd": 2.199}


def _row(method, vote=True, name="d1", **fields):
    return {
        "example_id": name,
        "method": method,
        "status": "scored",
        "meets_campaign_thresholds": vote,
        "metrics": _PASS.copy() if vote else {**_PASS, "target_aligned_binder_ca_rmsd": 2.2},
        "design_sha256": "abc12300" * 8,
        "binder_chain": "B",
        "target_chains": ["A", "C"],
        **fields,
    }


def _report(method, *rows):
    return {"method": method, "samples": list(rows)}


@pytest.mark.parametrize("votes", itertools.product((True, False, None), repeat=3))
def test_quorum_requires_two_distinct_complete_verdicts(votes):
    data = {
        method: _report(method, _row(method, vote))
        for method, vote in zip(METHODS, votes, strict=True) if vote is not None
    }
    if not data:
        assert summarize(data, candidates=["d1"]) is None
        return
    result = summarize(data, candidates=["d1"])
    sample, = result["samples"]
    expected = "pass" if votes.count(True) >= 2 else "fail" if votes.count(False) >= 2 else "unresolved"
    assert sample["status"] == expected and result["counts"][expected] == 1
    assert sample["pass_votes"] == votes.count(True) and sample["fail_votes"] == votes.count(False)
    assert sample["votes"] == dict(zip(METHODS, ({True: "pass", False: "fail", None: "untested"}[v] for v in votes),
                                       strict=True))


@pytest.mark.parametrize("field,value", [
    ("iptm", True), ("iptm", float("nan")), ("iptm", 1.1), ("iptm", -0.1),
    ("ipsae_min", "0.5"), ("ipsae_min", None), ("ipsae_min", -1),
    ("target_aligned_binder_ca_rmsd", -1), ("target_aligned_binder_ca_rmsd", float("inf")),
])
def test_invalid_measurements_stay_untested(field, value):
    metrics = {**_PASS, field: value}
    assert campaign_thresholds(metrics) is None
    esm, boltz, _ = METHODS
    row, = summarize({
        esm: _report(esm, _row(esm)), boltz: _report(boltz, _row(boltz, metrics=metrics)),
    })["samples"]
    assert row["status"] == "unresolved" and row["reasons"][boltz] == "invalid_campaign_metrics"


@pytest.mark.parametrize("change", [
    {"method": METHODS[0]}, {"design_sha256": "abc"}, {"binder_chain": "A"},
    {"target_chains": []}, {"target_chains": ["A", "A"]}, {"target_chains": ["A", None]},
    {"meets_campaign_thresholds": 1}, {"meets_campaign_thresholds": False}, {"status": "untested"},
])
def test_unverified_score_never_casts_the_second_vote(change):
    esm, boltz, _ = METHODS
    sample, = summarize({esm: _report(esm, _row(esm)), boltz: _report(boltz, {**_row(boltz), **change})})["samples"]
    assert sample["status"] == "unresolved" and sample["votes"][boltz] == "untested"


@pytest.mark.parametrize("conflict", [
    {"design_sha256": "ff" * 32}, {"binder_chain": "A", "target_chains": ["B", "C"]}, {"target_chains": ["A"]},
])
def test_conflicting_design_or_chain_identity_invalidates_a_majority(conflict):
    esm, boltz, dde = METHODS
    reports = {_id: _report(_id, _row(_id)) for _id in METHODS}
    reports[dde]["samples"] = [_row(dde, False, **conflict)]
    sample, = summarize(reports)["samples"]
    assert sample["status"] == "unresolved" and sample["blocker"] == "conflicting_design_identity"
    assert sample["votes"] == dict.fromkeys(METHODS, "untested")
    reports[dde]["samples"] = [_row(dde, target_chains=["C", "A"])]
    assert summarize(reports)["samples"][0]["pass_votes"] == 3
    reports[esm]["samples"].append(_row(esm))
    sample, = summarize(reports)["samples"]
    assert sample["status"] == "pass" and sample["pass_votes"] == 2
    assert sample["reasons"][esm] == "duplicate_candidate_results" and sample["votes"][boltz] == "pass"


def test_candidate_inventory_and_selected_scope_on_fresh_and_saved_screens():
    esm, boltz, dde = METHODS
    reports = {m: _report(m, _row(m, name="pilot"), _row(m, name="outside")) for m in METHODS}
    selection = {
        "selected": [esm, boltz],
        "skipped": {boltz: "Target alignment unavailable."},
        "structure_measurements": reports,
    }
    screen = {
        "samples": [{"example_id": "pilot"}, {"example_id": "unread"}, {"example_id": "pilot"}],
        "method_selection": selection, "binder_refold_summary": {"counts": {"pass": 999}},
    }
    combined = from_screen(screen)
    assert combined["counts"] == {"pass": 0, "fail": 0, "unresolved": 2}
    pilot, unread = combined["samples"]
    assert pilot["example_id"] == "pilot" and pilot["votes"] == {esm: "pass", boltz: "untested", dde: "untested"}
    assert pilot["reasons"][boltz] == "Target alignment unavailable." and unread["pass_votes"] == 0
    selection["candidate_id"] = "unread"
    assert [s["example_id"] for s in from_screen(screen)["samples"]] == ["unread"]
    selection["selected"] = []
    assert from_screen(screen) is None
    selection.update(selected=[boltz], structure_measurements={})
    sample, = from_screen(screen)["samples"]
    assert sample["status"] == "unresolved" and sample["reasons"][boltz] == "Target alignment unavailable."
    assert from_screen({"samples": [], "method_selection": {"selected": ["unrelated"]}}) is None


def test_legacy_method_reports_and_disjoint_design_ids():
    esm, boltz, _ = METHODS
    screen = {"method_selection": {"structure_measurements": {
        esm: _report(esm, _row(esm, name="same")), boltz: _report(boltz, _row(boltz, name="same ")),
    }}}
    summaries = from_screen(screen)["samples"]
    assert [(s["example_id"], s["status"]) for s in summaries] == [("same", "unresolved"), ("same ", "unresolved")]


def test_recorded_scope_cannot_be_replaced_by_receipt_ids():
    reports = {method: _report(method, _row(method)) for method in METHODS}
    selection = {"structure_measurements": reports}
    assert from_screen({"method_selection": selection})["counts"]["pass"] == 1
    for roster in ([], [{"example_id": None}], [{}]):
        assert from_screen({"method_selection": selection, "samples": roster})["samples"] == []
    assert from_screen({"method_selection": {**selection, "candidate_id": "d1"}, "samples": []})["samples"] == []
    assert from_screen({"method_selection": selection, "samples": None}) is None
    assert from_screen({"method_selection": {**selection, "selected": None}}) is None


def test_scored_receipt_with_blocker_cannot_cast_or_invalidate_other_votes():
    esm, boltz, dde = METHODS
    blocked = _row(boltz, blocker="design_changed_during_refold", design_sha256="ff" * 32)
    reports = {esm: _report(esm, _row(esm)), boltz: _report(boltz, blocked)}
    sample, = summarize(reports)["samples"]
    assert sample["status"] == "unresolved" and sample["pass_votes"] == 1
    assert sample["reasons"][boltz] == "design_changed_during_refold"
    reports[dde] = _report(dde, _row(dde))
    assert summarize(reports)["counts"]["pass"] == 1
