"""Render recorded verdicts separately from measurements without running providers."""

import hashlib
from html import escape

import pytest

from rfproteina.disease import generation_screen_results, local_screens, screen_board, screen_decisions, ui


def _snapshot(name="lilly_medchem_rules"):
    provider = local_screens.BY_KEY[name]
    samples = []
    for i, candidate in enumerate(("first", "second")):
        values = {"outcome": "bad0" if i else "okmedchem", "demerits": None, "alerts": ""}
        if name == "liability_predictor":
            values = {}
            for endpoint in local_screens.INTERFERENCE:
                call = "Non-aggregator" if endpoint in ("ampc", "cruzain") else "No Interference"
                values[endpoint + "_call"] = "Possible Interference" if endpoint == "nano" else call
                values[endpoint + "_confidence_percent"] = 75
        samples.append({"method": name, "candidate_id": candidate, "status": "reported", "values": values})
    measurement = {
        "method": name, "model": provider.model, "revision": provider.revision, "operation": provider.operation,
        "assets_sha256": "1" * 64, "manifest_sha256": "2" * 64, "status": "reported",
        "attempted": len(samples), "reported": len(samples), "samples": samples,
    }
    return {
        "call": "insufficient_evidence",
        "samples": [{"example_id": "second"}, {"example_id": "first"}],
        "method_selection": {
            "mode": "recommended", "selected": [name], "attempted": [name], "skipped": {},
            "prepared_measurements": {name: measurement},
            "candidate_decisions": {name: screen_decisions.evaluate(name, measurement)},
        },
    }


def _verdict_rows(snapshot):
    return [row for row in generation_screen_results.screen_readings(snapshot, None)
            if row.method.startswith("Candidate verdict / ")]


def test_screen_categories_only_include_recorded_methods():
    snapshot = _snapshot()
    selection = snapshot["method_selection"]
    key = selection["selected"][0]
    selection["candidate_decisions"].clear()
    receipt = selection["prepared_measurements"][key]
    for status in ("reported", "partial"):
        receipt["status"] = status
        assert screen_board._saved_method_statuses(snapshot) == {key: status}
    board = screen_board.render_closing([], [{"screen": snapshot}])
    assert f'data-saved-methods="{{&quot;{key}&quot;: &quot;partial&quot;}}"' in board
    for status in ("untested", "failed", "inapplicable", "invalid"):
        receipt["status"] = status
        assert not screen_board._saved_method_statuses(snapshot)
    receipt["status"] = "reported"
    selection["skipped"][key] = "Skipped"
    assert not screen_board._saved_method_statuses(snapshot)
    selection["skipped"].clear()
    selection["attempted"] = []
    assert not screen_board._saved_method_statuses(snapshot)


def test_reported_execution_and_undecided_candidate_are_separate_and_escaped():
    row = {"candidate_id": "sample-A", "decision": "undecided", "basis": "none", "reason": "Needs criteria"}
    outcome = {"id": "clashes", "status": "reported", "measurement": {"status": "reported"},
               "candidate_decisions": [row]}
    html = ui._scientific_result_detail(outcome, method_label="<example> & label")
    assert "Execution status · reported" in html and 'data-decision="undecided">Undecided' in html
    assert "Needs criteria" in html and "&lt;example&gt; &amp; label" in html and "<example>" not in html
    assert "Saved candidate verdicts" not in html
    outcome["recorded_at"] = "2026-01-01T00:00:00Z"
    assert "Saved candidate verdicts" in ui._scientific_result_detail(outcome)
    assert "data-candidate-decisions" not in ui._scientific_result_detail(outcome, candidate_id="other")
    row["decision"] = "<script>pass</script>"
    assert "data-candidate-decisions" not in ui._scientific_result_detail(outcome)


@pytest.mark.parametrize("values", [(0.0,), (0.0, 0.02)])
def test_clash_display_explains_the_cutoff_without_rewriting_saved_decisions(values):
    samples = [{"example_id": f"case-{i}", "frac_atoms_clashing_1p5A": value}
               for i, value in enumerate(values)]
    receipt = {"method": "clashes", "status": "reported", "samples": samples,
               "attempted": len(samples), "measured": len(samples)}
    saved = [{"candidate_id": sample["example_id"], "decision": "undecided",
              "basis": "none", "reason": "Needs criteria"} for sample in samples]
    snapshot = {
        "samples": [{"example_id": row["example_id"]} for row in samples],
        "method_selection": {
            "mode": "recommended", "selected": ["clashes"], "attempted": ["clashes"], "skipped": {},
            "structure_measurements": {"clashes": receipt}, "candidate_decisions": {"clashes": saved},
        },
    }
    assert screen_decisions.recorded(snapshot) == {"clashes": saved}
    message = "no pass/fail limit for the overall fraction"
    assert message in screen_board.catalogue_snapshot_html(snapshot)
    assert message in screen_decisions.format_lines(snapshot)[0]
    rows = _verdict_rows(snapshot)
    assert len(rows) == len(values)
    assert all(message in " ".join(row.details) for row in rows)
    assert all(row["reason"] == "Needs criteria" for row in saved)
    assert screen_decisions.display_reason("bond_length", saved[0]) == "Needs criteria"
    incomplete = dict(saved[0], reason="Incomplete or inconsistent measurement")
    assert screen_decisions.display_reason("clashes", incomplete) == incomplete["reason"]
    saved[0]["reason"] = screen_decisions.display_reason("clashes", saved[0])
    assert screen_decisions.recorded(snapshot) == {}


def test_only_fingerprint_ames_matches_private_candidate_by_digest():
    candidate = "private-ligand"
    digest = "sha256-" + hashlib.sha256(candidate.encode()).hexdigest()
    row = {"candidate_id": digest, "decision": "undecided", "basis": "none", "reason": "Training control"}
    method = "toxscan_fingerprint_ames"
    html = screen_board.candidate_decisions_html(method, [row], candidate)
    assert digest in html and candidate not in html
    assert not screen_board.candidate_decisions_html(method, [row], "other")
    assert not screen_board.candidate_decisions_html("toxscan", [row], candidate)
    assert not screen_board.candidate_decisions_html(method, [{**row, "candidate_id": candidate}])


def test_snapshot_and_print_use_exact_candidate_identity_without_replacing_readings():
    snapshot = _snapshot()
    board = screen_board.catalogue_snapshot_html(snapshot)
    assert board.count("data-candidate-decisions") == 1 and "Saved candidate verdicts" in board
    assert "outcome = okmedchem" in board and "outcome = bad0" in board
    assert not screen_board.catalogue_snapshot_html(snapshot, "other")
    for candidate, state, other in (("first", "pass", "fail"), ("second", "fail", "pass")):
        scoped = screen_board.catalogue_snapshot_html(snapshot, candidate)
        assert f'data-decision="{state}"' in scoped and f'data-decision="{other}"' not in scoped
    rows = _verdict_rows(snapshot)
    assert {(r.scope, r.outcome) for r in rows} == {("Sample 1", "fail"), ("Sample 2", "pass")}
    assert all("basis = native" in row.details for row in rows)
    assert "first" not in repr(rows) and "second" not in repr(rows)
    assert sum(r.outcome == "reported" for r in generation_screen_results.screen_readings(snapshot, None)) == 3


def test_endpoint_decisions_keep_their_names_and_do_not_generate_a_combined_call():
    snapshot = _snapshot("liability_predictor")
    board = screen_board.catalogue_snapshot_html(snapshot, "first")
    assert board.count("data-decision=") == len(local_screens.INTERFERENCE)
    rows = _verdict_rows(snapshot)
    for sample in ("Sample 1", "Sample 2"):
        named = [r for r in rows if r.scope == sample]
        assert len(named) == len(local_screens.INTERFERENCE)
        assert {r.method.split(" / ")[-1] for r in named} == set(local_screens.INTERFERENCE)
        assert {r.outcome for r in named} == {"pass", "fail"}
    for decision in snapshot["method_selection"]["candidate_decisions"]["liability_predictor"]:
        assert escape(decision["reason"]) in board and escape(decision["endpoint"]) in board


def test_incomplete_candidates_keep_their_blockers_and_no_rejection():
    snapshot = _snapshot()
    selection = snapshot["method_selection"]
    key = "lilly_medchem_rules"
    block = selection["prepared_measurements"][key]
    block.update(reported=1, status="partial")
    row = block["samples"][1]
    del row["values"]
    row.update(status="untested", blocker="unsupported_ligand")
    selection["candidate_decisions"] = {key: screen_decisions.evaluate(key, block)}
    board = screen_board.catalogue_snapshot_html(snapshot, "second")
    assert "supported chemical forms" in board and 'data-decision="undecided"' in board
    assert 'data-decision="fail"' not in board


def test_unresolved_refold_and_unknown_plan_count_explain_missing_evidence():
    from rfproteina.disease.binder_refold_summary import METHODS

    summary = {"samples": [{
        "example_id": "first", "status": "unresolved", "votes": dict.fromkeys(METHODS, "untested"),
        "reasons": {METHODS[0]: "invalid_campaign_metrics", METHODS[1]: "<private>"},
    }]}
    html = screen_board.refold_summary_html(summary)
    assert "Unresolved" in html and "valid set of measurements" in html and "private" not in html
    snapshot = {"call": "insufficient_evidence", "requested_designs_blocker": "requested_count_unspecified"}
    assert "planned-attempt rate" in screen_board.render_closing([], [{"screen": snapshot}])


@pytest.mark.parametrize("damage", ["missing", "forged", "other_scope"])
def test_unconfirmed_or_legacy_decisions_do_not_appear_in_the_saved_views(damage):
    snapshot = _snapshot()
    selection = snapshot["method_selection"]
    if damage == "missing":
        del selection["candidate_decisions"]
    elif damage == "forged":
        selection["candidate_decisions"]["lilly_medchem_rules"][0]["decision"] = "fail"
    else:
        selection["candidate_id"] = "other"
    board = screen_board.catalogue_snapshot_html(snapshot)
    assert "data-candidate-decisions" not in board and not _verdict_rows(snapshot)
    assert "outcome = okmedchem" in board
