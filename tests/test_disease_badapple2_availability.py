"""Badapple2 score availability from file fixtures and an in-memory lookup stub."""

from copy import deepcopy

import pytest

from rfproteina.disease import badapple2, mcp_api, screen_assays, screen_decisions, screen_panel

pytest.importorskip("rdkit")
METHOD = badapple2.METHOD_ID
FIRST = "Cc1ccncc1"
SECOND = "C1CCCCC1"
SCAFFOLD = "c1ccncc1"


def _match(score=0.0, **changes):
    return {
        "id": 7, "pscore": score, "in_drug": True,
        "nass_active": 0, "nass_tested": 90, "ncpd_active": 0, "ncpd_tested": 15,
        "nsub_active": 0, "nsub_tested": 16, "nsam_active": 0, "nsam_tested": 120,
        **changes,
    }


def _scaffold(*matches, key=SCAFFOLD):
    return {"scafsmi": key, "matches": list(matches)}


def _prepare(directory, monkeypatch, first, *, nominations=(("first", FIRST),), second=None):
    (directory / "ligand_candidates.tsv").write_text(
        "candidate_id\tsmiles\n" + "".join(f"{name}\t{value}\n" for name, value in nominations),
        encoding="utf-8-sig",
    )
    responses = {FIRST: first, SECOND: second}
    monkeypatch.setattr(badapple2, "_lookup", lambda keys: {key: responses[key] for key in reversed(keys)})


def _no_binary(report, example=None):
    rows = screen_decisions.evaluate(METHOD, report, example=example)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize(("matches", "state", "verdict"), [
    ([_match()], "reported", "pass"),
    ([_match(150, in_drug=False, nass_active=1)], "reported", "pass"),
    ([_match(100_000, in_drug=None, nass_active=90, nsub_active=16, nsam_active=120)], "reported", "pass"),
    ([], "not_in_corpus", "fail"),
    ([_match(None)], "unscored", "fail"),
    ([_match(), _match(id=8)], "ambiguous", "fail"),
])
def test_program_scores_availability_and_raw_lookup_stays_descriptive(tmp_path, monkeypatch, matches, state, verdict):
    _prepare(tmp_path, monkeypatch, {"scaffolds": [_scaffold(*matches)]})
    raw = badapple2.screen_run(tmp_path, candidate="first")
    assert "lookup_sha256" not in raw
    _no_binary(raw, "first")
    report = screen_assays.measure(tmp_path, METHOD, "first")
    assert report["lookup_sha256"] == screen_assays.lookup_digest(
        badapple2.METHOD, report["input_scope"], report["molecules"],
    )
    assert report["molecules"] == raw["molecules"]
    scaffold, = report["molecules"][0]["scaffolds"]
    assert scaffold["status"] == state
    rows = screen_decisions.evaluate(METHOD, report, example="first")
    row, = rows
    assert (row["candidate_id"], row["endpoint"], row["decision"], row["basis"]) == (
        "first", "pscore_availability", verdict, "approved",
    )
    if verdict == "fail":
        explanation = {"not_in_corpus": "no match", "unscored": "missing score", "ambiguous": "multiple matches"}
        assert explanation[state] in row["reason"].lower()
    assert screen_decisions.replay(METHOD, report, rows, example="first") == rows
    _no_binary(report, "other")
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    projected = screen_panel._redact_fresh_assay(METHOD, report)
    assert screen_decisions.replay(METHOD, projected, rows, example="first") == rows
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "first",
        "prepared_measurements": {METHOD: report}, "candidate_decisions": {METHOD: rows},
    }
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    for view in (public, public["record"]):
        assert screen_decisions.recorded(view) == {METHOD: rows}


def test_one_score_is_enough_and_missing_scaffolds_are_not_completed_lookups(tmp_path, monkeypatch):
    _prepare(
        tmp_path, monkeypatch, {"scaffolds": [_scaffold(_match()), _scaffold(key=FIRST)]},
        nominations=(("first", FIRST), ("second", SECOND), ("excluded", "CCO")),
        second={"scaffolds": [_scaffold(key=SECOND)]},
    )
    report = screen_assays.measure(tmp_path, METHOD, None)
    assert report["status"] == "partial" and report["molecules"][0]["status"] == "partial"
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 3
    assert {r["candidate_id"]: (r["decision"], r["basis"]) for r in rows} == {
        "first": ("pass", "approved"), "second": ("fail", "approved"), "excluded": ("undecided", "none"),
    }
    assert screen_decisions.replay(METHOD, report, rows) == rows
    assert not screen_decisions.replay(METHOD, report, rows[:2])
    _no_binary(report, "first")
    for name in ("first", "second"):
        selected = screen_assays.measure(tmp_path, METHOD, name)
        scoped = screen_decisions.evaluate(METHOD, selected, example=name)
        assert scoped == [r for r in rows if r["candidate_id"] == name]


@pytest.mark.parametrize("response", [
    None, {"scaffolds": []}, {"blocker": "badapple2_provider_failure"},
    {"scaffolds": [_scaffold(_match(True))]}, {"scaffolds": [_scaffold(_match(nass_tested=0))]},
    {"scaffolds": [_scaffold(), _scaffold()]}, {"scaffolds": [{"scafsmi": SCAFFOLD, "matches": None}]},
])
def test_empty_or_corrupt_lookup_is_not_a_score_failure(tmp_path, monkeypatch, response):
    _prepare(tmp_path, monkeypatch, response)
    report = screen_assays.measure(tmp_path, METHOD, None)
    assert report["status"] == "untested"
    _no_binary(report)


def test_provider_error_and_preflight_exclusions_never_count_as_failures(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, None, nominations=(("first", FIRST), ("acyclic", "CCO"), ("bad", "invalid")))

    def unavailable(keys):
        assert keys == [FIRST]
        raise badapple2.BadappleRuntimeError("badapple2_database_unavailable")

    monkeypatch.setattr(badapple2, "_lookup", unavailable)
    report = screen_assays.measure(tmp_path, METHOD, None)
    assert report["status"] == "untested" and len(report["molecules"]) == 3
    _no_binary(report)
    _no_binary(screen_assays.measure(tmp_path, METHOD, "missing"), "missing")


def test_a_no_score_blocker_without_scaffolds_cannot_replay_as_a_failure(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, {"scaffolds": [_scaffold()]})
    report = screen_assays.measure(tmp_path, METHOD, None)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "fail"
    contradictory = deepcopy(report)
    contradictory["molecules"][0]["scaffolds"][0]["pscore"] = 0
    _no_binary(contradictory)
    report["molecules"][0]["scaffolds"] = []
    report["lookup_sha256"] = screen_assays.lookup_digest(report["method"], report["input_scope"], report["molecules"])
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)


@pytest.mark.parametrize(("section", "field", "value"), [
    ("report", "lookup_sha256", None), ("report", "lookup_sha256", "0" * 64),
    ("report", "dump_sha256", "0" * 64), ("report", "endpoint", "other"),
    ("report", "candidate_scope_unverified", True), ("report", "input_scope", "run_ligand"),
    ("report", "status", "partial"), ("candidate", "candidate_id", "other"),
    ("candidate", "input_smiles", SECOND), ("candidate", "status", "untested"),
    ("scaffold", "pscore", 2.0), ("scaffold", "pscore", True), ("scaffold", "nass_tested", 91),
    ("scaffold", "nass_active", 91), ("scaffold", "scafsmi", SECOND), ("scaffold", "status", "unscored"),
])
def test_stale_receipt_cannot_certify_changed_measurements(tmp_path, monkeypatch, section, field, value):
    _prepare(tmp_path, monkeypatch, {"scaffolds": [_scaffold(_match())]})
    report = screen_assays.measure(tmp_path, METHOD, None)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "pass"
    changed = deepcopy(report)
    candidate, = changed["molecules"]
    target = {"report": changed, "candidate": candidate, "scaffold": candidate["scaffolds"][0]}[section]
    if value is None:
        del target[field]
    else:
        target[field] = value
    _no_binary(changed)
    assert not screen_decisions.replay(METHOD, changed, rows)


def test_public_projection_with_withheld_structure_does_not_keep_an_orphan_decision(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, {"scaffolds": [_scaffold(key="C" * 12)]})
    report = screen_assays.measure(tmp_path, METHOD, None)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "fail"
    public = screen_panel._redact_fresh_assay(METHOD, report)
    assert public["molecules"][0]["scaffolds"][0]["structure_fields_withheld"]
    assert not screen_decisions.replay(METHOD, public, rows)
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    view = mcp_api._verdict({"method_selection": selection}, include_record=True)
    for data in (view, view["record"]):
        assert METHOD not in data["method_selection"].get("candidate_decisions", {})
    assert screen_decisions.recorded({"method_selection": selection}) == {METHOD: rows}


def test_plain_file_cannot_supply_a_named_candidate_verdict(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, {"scaffolds": [_scaffold(_match())]})
    report = screen_assays.measure(tmp_path, METHOD, None)
    report["input_scope"] = "run_ligand"
    report["molecules"][0]["candidate_id"] = "run_ligand"
    report["lookup_sha256"] = screen_assays.lookup_digest(report["method"], report["input_scope"], report["molecules"])
    result, = screen_decisions.evaluate(METHOD, report)
    assert result["decision"] == "pass"
    assert not screen_decisions.evaluate(METHOD, report, example="run_ligand")
