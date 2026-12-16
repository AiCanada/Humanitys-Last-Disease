"""Advisory DILI results from synthetic, opaque candidate and compound records."""

from copy import deepcopy

import pytest

from rfproteina.disease import corpus_provenance, ligand_dili, mcp_api, screen_board, screen_decisions

METHOD = ligand_dili.METHOD_ID
FIELD = ligand_dili.VALUE_FIELD
IDENTITY = ligand_dili.SPEC.identity
FIRST = "smiles_sha256_" + "1" * 64
SECOND = "smiles_sha256_" + "2" * 64
UNAVAILABLE = "No attributable DILI prediction"


def _report(score=0.0):
    return {
        **IDENTITY, "status": "predicted", "scope": "candidate_table",
        "corpus_provenance": corpus_provenance.declare(ligand_dili.METHOD, against=ligand_dili.ENDPOINT),
        "attempted": 1, "unique_compounds": 1, "unique_predicted": 1,
        "inputs": [{"candidate_id": "first", "compound_id": FIRST}],
        "compounds": [{**IDENTITY, "compound_id": FIRST, "status": "predicted", FIELD: score}],
    }


def test_partial_batch_joins_by_compound_and_preserves_zero_for_aliases():
    report = _report()
    report.update(status="partial", attempted=4, unique_compounds=2)
    report["inputs"].extend([
        {"candidate_id": "missing", "compound_id": SECOND},
        {"candidate_id": "alias", "compound_id": FIRST},
        {"candidate_id": "blocked", "blocker": ligand_dili.SPEC.structure_blocker},
    ])
    report["compounds"].insert(0, {
        **IDENTITY, "compound_id": SECOND, "status": "untested", "blocker": "missing_provider_row",
    })
    original = deepcopy(report)
    rows = screen_decisions.evaluate(METHOD, report)
    assert report == original
    assert [r["candidate_id"] for r in rows] == ["first", "missing", "alias", "blocked"]
    assert all(r["decision"] == "undecided" and r["basis"] == "none" for r in rows)
    assert rows[0]["reason"] == rows[2]["reason"]
    assert "DILI" in rows[0]["reason"] and "0.0" in rows[0]["reason"]
    assert rows[1]["reason"] == rows[3]["reason"] == UNAVAILABLE
    assert screen_decisions.replay(METHOD, report, rows) == rows
    assert not screen_decisions.replay(METHOD, report, rows[:-1])
    assert not screen_decisions.evaluate(METHOD, report, example="first")


@pytest.mark.parametrize("score", [0.0, 0.5, 0.123456789012345, 1.0])
def test_exact_probability_remains_advisory_and_changed_values_cannot_replay(score):
    report = _report(score)
    rows = screen_decisions.evaluate(METHOD, report, example="first")
    decision, = rows
    assert decision["candidate_id"] == "first" and decision["decision"] == "undecided"
    assert decision["basis"] == "none" and "DILI" in decision["reason"] and str(score) in decision["reason"]
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    saved = {
        METHOD: report,
        "method_selection": {
            "selected": [METHOD], "attempted": [METHOD], "candidate_id": "first",
            "candidate_decisions": {METHOD: rows},
        },
    }
    assert screen_decisions.recorded(saved) == {METHOD: rows}
    report["compounds"][0][FIELD] = 0.25
    assert not screen_decisions.replay(METHOD, report, rows, example="first")
    assert not screen_decisions.recorded(saved)


@pytest.mark.parametrize("invalid", [True, False, -0.001, 1.001, float("nan"), float("inf"), "0.5", None])
def test_invalid_values_cannot_be_presented_as_a_probability(invalid):
    row, = screen_decisions.evaluate(METHOD, _report(invalid), example="first")
    assert (row["decision"], row["basis"], row["reason"]) == ("undecided", "none", UNAVAILABLE)


@pytest.mark.parametrize("damage", ["duplicate", "absent", "other_id", "endpoint", "method", "unit", "blocked"])
def test_missing_conflicting_or_misattributed_results_do_not_supply_a_score(damage):
    report = _report(0.75)
    saved = screen_decisions.evaluate(METHOD, report)
    compound, = report["compounds"]
    if damage == "duplicate":
        report["compounds"].append({**compound, FIELD: 0.125})
    elif damage == "absent":
        report["compounds"].clear()
    elif damage == "other_id":
        compound["compound_id"] = SECOND
    elif damage == "blocked":
        compound["blocker"] = "invalid_provider_result"
    else:
        compound[damage] = "other"
    row, = screen_decisions.evaluate(METHOD, report)
    assert (row["decision"], row["basis"], row["reason"]) == ("undecided", "none", UNAVAILABLE)
    assert not screen_decisions.replay(METHOD, report, saved)


@pytest.mark.parametrize("damage", [
    {"scope": "run_ligand"}, {"scope": "standalone"}, {"scope": "foreign"},
    {"candidate_scope_unverified": True}, {"method": "other"}, {"unit": "percentile"},
    {"endpoint": "AMES"}, {"status": "untested"}, {"blocker": "provider_timeout"},
])
def test_wrong_scope_or_identity_cannot_support_a_named_candidate(damage):
    assert not screen_decisions.evaluate(METHOD, {**_report(), **damage}, example="first")


def test_run_level_score_needs_the_reserved_identity_and_cannot_be_selected_by_name():
    report = {**_report(0.375), "scope": "run_ligand"}
    assert not screen_decisions.evaluate(METHOD, report)
    report["inputs"][0]["candidate_id"] = "run_ligand"
    row, = screen_decisions.evaluate(METHOD, report)
    assert row["candidate_id"] == "run_ligand" and "0.375" in row["reason"]
    assert not screen_decisions.evaluate(METHOD, report, example="run_ligand")


def test_raw_graph_fields_are_not_copied_into_the_advisory_explanation():
    report = _report(0.625)
    token = "opaque-private-graph"
    report["inputs"][0]["smiles"] = token
    report["compounds"][0]["canonical_smiles"] = token
    row, = screen_decisions.evaluate(METHOD, report)
    assert "0.625" in row["reason"] and token not in row["reason"] and FIRST not in row["reason"]
    assert token not in repr(mcp_api._dili_view(report))


def _verified(score=0.0):
    report = _report(score)
    files = ["admet.csv", *(f"model_{i}.pt" for i in range(5))]
    report["provider"] = {
        "admet_ai": "2.0.1", "chemprop": "2.3.1", "rdkit": "2025.9.6",
        "ensemble_members": 5, "device": "cpu",
        "verified_sha256": {name: str(i) * 64 for i, name in enumerate(files)},
    }
    return report


@pytest.mark.parametrize("value", [0.0, 0.00001, 0.5, 0.99, 1.0])
def test_verified_score_passes_availability_only(value):
    report = _verified(value)
    decisions = screen_decisions.evaluate(METHOD, report, example="first")
    row, = decisions
    assert (row["endpoint"], row["decision"], row["basis"]) == ("dili_prediction", "pass", "approved")
    assert str(value) in row["reason"] and "Prediction available" in row["reason"]
    assert screen_decisions.replay(METHOD, mcp_api._dili_view(report), decisions, example="first") == decisions
    saved = {
        METHOD: report,
        "method_selection": {
            "selected": [METHOD], "attempted": [METHOD], "candidate_id": "first",
            "candidate_decisions": {METHOD: decisions},
        },
    }
    assert not screen_decisions.from_screen(saved)
    assert screen_decisions.recorded(mcp_api._verdict(saved, include_record=False)) == {METHOD: decisions}
    snapshot = screen_board.catalogue_snapshot_html(saved)
    assert "Saved candidate verdicts" in snapshot and "prediction availability" in snapshot
    assert row["reason"] in snapshot and "DILI prediction coverage" not in snapshot
    assert not screen_decisions.recorded({**saved, "method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "first",
    }})
    html = screen_board.candidate_decisions_html(METHOD, decisions)
    assert "prediction availability" in html and "liver safety" in html
    report["compounds"][0][FIELD] = 0.25
    assert not screen_decisions.recorded(saved)
    assert not screen_decisions.recorded(mcp_api._verdict(saved, include_record=False))


@pytest.mark.parametrize("blocker", ["missing_provider_row", "duplicate_provider_row", "invalid_provider_result"])
def test_partial_errors_do_not_become_explicit_abstentions(blocker):
    report = _verified()
    report.update(status="partial", attempted=3, unique_compounds=2)
    report["inputs"].extend([
        {"candidate_id": "failed", "compound_id": SECOND},
        {"candidate_id": "alias", "compound_id": FIRST},
    ])
    report["compounds"].append({**IDENTITY, "compound_id": SECOND, "status": "untested", "blocker": blocker})
    rows = screen_decisions.evaluate(METHOD, report)
    assert [d["decision"] for d in rows] == ["pass", "undecided", "pass"]
    assert rows[1]["reason"] == UNAVAILABLE and rows[1]["basis"] == "none"
    assert screen_decisions.prediction_coverage(METHOD, rows) == {"dili_prediction": "2/3, 66.7%"}
    assert "DILI prediction coverage" in screen_board.candidate_decisions_html(METHOD, rows)
    assert screen_decisions.replay(METHOD, report, rows) == rows
    report.update(status="untested", blocker="no_attributable_prediction")
    assert not screen_decisions.evaluate(METHOD, report)


@pytest.mark.parametrize("fault", ["count", "ensemble", "digest", "version", "missing", "duplicate", "provenance"])
def test_claimed_prediction_requires_consistent_evidence(fault):
    report = _verified()
    before = screen_decisions.evaluate(METHOD, report)
    assert before[0]["decision"] == "pass"
    if fault == "count":
        report["unique_predicted"] = True
    elif fault == "ensemble":
        report["provider"]["ensemble_members"] = 4
    elif fault == "digest":
        report["provider"]["verified_sha256"]["model_1.pt"] = "broken"
    elif fault == "version":
        report["provider"]["admet_ai"] = "1.0"
    elif fault == "missing":
        report["compounds"].clear()
    elif fault == "duplicate":
        report["compounds"].append(report["compounds"][0])
    else:
        report["corpus_provenance"] = {}
    assert not screen_decisions.replay(METHOD, report, before)
    assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate(METHOD, report))
