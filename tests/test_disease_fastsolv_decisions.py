"""Condition-specific fastsolv measurements on controlled offline report fixtures."""

from copy import deepcopy

import pytest

from rfproteina.disease import fastsolv, mcp_api, screen_board, screen_panel, screen_selection
from rfproteina.disease import screen_decisions as sd

METHOD = fastsolv.METHOD_ID
DIGEST = "1234abcd" * 8
CONDITION = {"solvent": "ethanol", "temperature_k": 312.0}


def _prediction(name, conditions, *, digest=DIGEST, value=-2.123456789, spread=0.234567891):
    return {
        "candidate_id": name, "candidate_sha256": digest, "status": "predicted",
        "predictions": [
            {**condition, "log_s": value, "ensemble_sd": spread} for condition in conditions
        ],
    }


def _unsupported(name):
    return {"candidate_id": name, "status": "untested", "blocker": "fastsolv_unsupported_candidate"}


def _report(*rows, conditions=None, scope="candidate_table"):
    if conditions is None:
        conditions = [dict(CONDITION)]
    if not rows:
        rows = (_prediction("first", conditions),)
    count = sum(row["status"] == "predicted" for row in rows)
    report = {
        **fastsolv._base(), "scope": scope, "conditions": conditions, "candidates": list(rows),
        "status": "complete" if count == len(rows) else "partial" if count else "untested",
    }
    if not count:
        report["blocker"] = "fastsolv_no_supported_candidates"
    return report


def _saved(report, rows, name=None):
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "candidate_decisions": {METHOD: rows},
        "prepared_measurements": {METHOD: report},
    }
    if name is not None:
        selection["candidate_id"] = name
    return {"method_selection": selection}


@pytest.mark.parametrize(("value", "spread"), [
    (-20.0, 0.0), (-2.123456789, 0.234567891), (0.0, 0.0), (1.23456789, 0.125), (3.0, 10.0),
])
def test_one_measurement_retains_precision_and_never_assigns_a_cutoff(value, spread):
    report = _report(_prediction("first", [CONDITION], value=value, spread=spread))
    original = deepcopy(report)
    assert fastsolv.report_view(report) == report
    rows = sd.evaluate(METHOD, report, example="first")
    row, = rows
    assert (row["candidate_id"], row["endpoint"]) == ("first", "ethanol at 312.0 K")
    assert (row["decision"], row["basis"]) == ("undecided", "none")
    assert str(value) in row["reason"] and str(spread) in row["reason"]
    assert DIGEST[:8] in row["reason"]
    saved = _saved(report, rows, "first")
    assert "ethanol at 312.0 K" in sd.format_lines(saved)[0]
    html = screen_board.catalogue_snapshot_html(saved)
    assert "fastsolv reports measurements only" in html and 'data-decision="undecided"' in html
    public = mcp_api._verdict(saved, include_record=True)
    for view in (saved, public, public["record"]):
        assert sd.recorded(view) == {METHOD: rows}
        assert sd.cli_measurement(view, METHOD) == original
    assert report == original


def test_distinct_conditions_and_aliases_are_neither_rounded_together_nor_pooled():
    conditions = [
        {"solvent": "ethanol", "temperature_k": 312},
        {"solvent": "ethanol", "temperature_k": 312.000001},
        {"solvent": "ethyl_acetate", "temperature_k": 312.0},
    ]
    first = _prediction("first", conditions)
    first["predictions"][1].update(log_s=-0.123456789, ensemble_sd=0.00123456)
    first["predictions"][2].update(log_s=0.123456789, ensemble_sd=0.0)
    alias = {**deepcopy(first), "candidate_id": "alias"}
    other = _prediction("other", conditions, digest="56" * 32, value=-8.7654321)
    report = _report(first, _unsupported("blocked"), other, alias, conditions=conditions)
    assert report["status"] == "partial"
    rows = sd.evaluate(METHOD, report)
    assert len(rows) == 10 and all((r["decision"], r["basis"]) == ("undecided", "none") for r in rows)
    labels = ["ethanol at 312.0 K", "ethanol at 312.000001 K", "ethyl_acetate at 312.0 K"]
    lines = [line for line in screen_board._fastsolv_lines(report) if line.startswith("For ")]
    assert len(lines) == 9
    for sample in (first, other, alias):
        measured = [r for r in rows if r["candidate_id"] == sample["candidate_id"]]
        assert [r["endpoint"] for r in measured] == labels
        for row, prediction in zip(measured, sample["predictions"], strict=True):
            assert str(prediction["log_s"]) in row["reason"]
            assert str(prediction["ensemble_sd"]) in row["reason"]
            prefix = f"For {sample['candidate_id']} in {row['endpoint'].replace('_', ' ')},"
            line, = [text for text in lines if text.startswith(prefix)]
            assert f"log S is {prediction['log_s']} " in line
            assert f"SD {prediction['ensemble_sd']} in log10(mol/L)" in line
    blocked, = [r for r in rows if r["candidate_id"] == "blocked"]
    assert "endpoint" not in blocked
    assert sd.recorded(_saved(report, rows)) == {METHOD: rows}
    assert not sd.evaluate(METHOD, report, example="first")
    alias["predictions"][1]["ensemble_sd"] = 0.5
    assert not sd.evaluate(METHOD, report)
    assert not sd.replay(METHOD, report, rows)


def test_unsupported_nominations_and_unattributed_failures_are_distinct():
    report = _report(_unsupported("first"), _unsupported("second"))
    assert report["status"] == "untested"
    rows = sd.evaluate(METHOD, report)
    assert [row["candidate_id"] for row in rows] == ["first", "second"]
    assert all(row["decision"] == "undecided" and row["basis"] == "none" and "endpoint" not in row for row in rows)
    assert sd.recorded(_saved(report, rows)) == {METHOD: rows}
    for blocker in ("fastsolv_timeout", "fastsolv_invalid_report", "fastsolv_runtime_unavailable"):
        failed = {**fastsolv._base(), "blocker": blocker}
        assert not sd.evaluate(METHOD, failed)
        assert not sd.recorded(_saved(failed, rows))
    for extra in ({"predictions": []}, {"candidate_sha256": DIGEST}):
        contradictory = _report({**_unsupported("first"), **extra})
        assert not sd.evaluate(METHOD, contradictory)


@pytest.mark.parametrize(("field", "value"), [
    ("method", "wrong"), ("endpoint", "other"), ("release", "0.0.0"), ("ensemble_members", 4.0),
    ("checkpoint_sha256", {}), ("corpus_provenance", {}), ("scope", "run_ligand"),
    ("scope", "standalone"), ("candidate_scope_unverified", True), ("candidate_id", "other"),
    ("input_warning", "scope"), ("status", "partial"), ("blocker", "fastsolv_timeout"),
    ("conditions", []), ("candidates", []),
])
def test_damaged_summary_or_foreign_scope_cannot_replay(field, value):
    original = _report()
    rows = sd.evaluate(METHOD, original)
    damaged = {**original, field: value}
    assert not sd.evaluate(METHOD, damaged)
    assert not sd.recorded(_saved(damaged, rows))


@pytest.mark.parametrize(("field", "value"), [
    ("log_s", -20.01), ("log_s", 3.01), ("log_s", float("nan")), ("log_s", False),
    ("ensemble_sd", -0.01), ("ensemble_sd", 10.01), ("ensemble_sd", float("inf")), ("ensemble_sd", True),
    ("solvent", "methanol"), ("temperature_k", 311.0), ("blocker", "fastsolv_invalid_report"),
])
def test_each_prediction_requires_exact_condition_scale_and_status(field, value):
    report = _report()
    rows = sd.evaluate(METHOD, report)
    report["candidates"][0]["predictions"][0][field] = value
    assert not sd.evaluate(METHOD, report)
    assert not sd.replay(METHOD, report, rows)


def test_duplicate_conditions_omitted_rows_or_reordered_answers_are_rejected():
    duplicate = _report(conditions=[dict(CONDITION), dict(CONDITION, temperature_k=312)])
    assert not sd.evaluate(METHOD, duplicate)
    original = _report(conditions=[dict(CONDITION), dict(CONDITION, solvent="methanol")])
    rows = sd.evaluate(METHOD, original)
    assert len(rows) == 2
    predictions = original["candidates"][0]["predictions"]
    for altered in (predictions[:1], predictions[::-1], predictions + predictions[:1]):
        report = deepcopy(original)
        report["candidates"][0]["predictions"] = altered
        assert not sd.evaluate(METHOD, report)
    for change in ({"candidate_id": "../bad"}, {"candidate_id_withheld": True}, {"candidate_sha256": "bad"},
                   {"blocker": "fastsolv_unsupported_candidate"}):
        report = deepcopy(original)
        report["candidates"][0].update(change)
        assert not sd.evaluate(METHOD, report)
    assert not sd.evaluate(METHOD, dict(original, candidates=original["candidates"] * 2))
    assert not sd.recorded(_saved(original, rows[:-1]))
    assert not sd.recorded(_saved(original, rows + rows[:1]))


def test_new_values_or_new_graph_digest_cannot_reuse_a_saved_measurement():
    original = _report()
    rows = sd.evaluate(METHOD, original)
    assert sd.recorded(_saved(original, rows)) == {METHOD: rows}
    for key, value in (
        ("log_s", -2.123456788), ("ensemble_sd", 0.234567892),
        ("candidate_sha256", "89" * 32), ("candidate_sha256", DIGEST[:-1] + "0"),
    ):
        report = deepcopy(original)
        candidate = report["candidates"][0]
        if key == "candidate_sha256":
            candidate[key] = value
        else:
            candidate["predictions"][0][key] = value
        assert sd.evaluate(METHOD, report)
        assert not sd.replay(METHOD, report, rows)
        assert not sd.recorded(_saved(report, rows))
    checkpoint = next(iter(original["checkpoint_sha256"]))
    original["checkpoint_sha256"][checkpoint] = "0" * 64
    assert not sd.replay(METHOD, original, rows)


def test_named_requests_cannot_claim_a_run_level_or_another_candidates_measurement():
    run = _report(_prediction("run_ligand", [CONDITION]), scope="run_ligand")
    rows = sd.evaluate(METHOD, run)
    assert len(rows) == 1 and not sd.evaluate(METHOD, run, example="run_ligand")
    assert not sd.recorded(_saved(run, rows, "run_ligand"))
    report = _report()
    row, = sd.evaluate(METHOD, report)
    assert not sd.evaluate(METHOD, report, example="other")
    assert not sd.recorded(_saved(report, [row], "other"))
    assert not sd.recorded(_saved(report, [dict(row, decision="pass", basis="approved")]))
    assert not sd.recorded(_saved(report, [dict(row, endpoint="ethanol at 300.0 K")]))


@pytest.mark.parametrize("problem", ["none", "masked_id", "wrong_corpus", "hidden_blocker"])
def test_panel_and_public_records_check_both_original_and_visible_rows(tmp_path, monkeypatch, problem):
    report = _report()
    candidate = report["candidates"][0]
    if problem == "masked_id":
        candidate["candidate_id"] = "ACDEFGHIKLMNPQRST"
    elif problem == "wrong_corpus":
        report["corpus_provenance"] = {}
    elif problem == "hidden_blocker":
        candidate["predictions"][0]["blocker"] = "fastsolv_invalid_report"
    original = deepcopy(report)
    method = next(m for m in screen_selection.METHODS if m.key == METHOD)
    choice = screen_selection.Choice(method, True, True, True, "Controlled condition report")
    monkeypatch.setattr(screen_selection, "execution_plan", lambda *a, **kw: ((choice,), (METHOD,)))
    monkeypatch.setattr(fastsolv, "screen_run", lambda *a, **kw: report)
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    panel, = screen_panel.run(tmp_path, None, "recommended")
    rows = sd.evaluate(METHOD, fastsolv.report_view(report))
    assert rows
    expected = rows if problem == "none" else []
    assert panel.get("candidate_decisions", []) == expected
    public = mcp_api._verdict(_saved(report, rows), include_record=True)
    for view in (public, public["record"]):
        assert view["method_selection"].get("candidate_decisions", {}).get(METHOD, []) == expected
        if problem == "masked_id":
            visible, = sd.cli_measurement(view, METHOD)["candidates"]
            assert "candidate_id" not in visible and visible["candidate_id_withheld"] is True
            assert candidate["candidate_id"] not in repr(view)
    assert report == original
