"""CYPstrate classification availability from synthetic receipt fields only."""

from copy import deepcopy

import pytest

from rfproteina.disease import corpus_provenance, cypstrate, cypstrate_runtime, mcp_api, screen_board, screen_decisions

METHOD = cypstrate.METHOD_ID
SIMILARITY = "nearest_training_maccs_tanimoto"
FIRST = "smiles_sha256_" + "1" * 64
SECOND = "smiles_sha256_" + "2" * 64
CHANGED = "smiles_sha256_" + "3" * 64


def _report(*entries, mode="best_performance", scope="run"):
    method = cypstrate.MODES[mode]
    samples = []
    for name, isoform, outcome, similarity in entries or [("first", "CYP3A4", "substrate", 0.25)]:
        compound = FIRST if name == "first" else SECOND
        row = {
            "candidate_id": name, "isoform": isoform, "endpoint": isoform.lower() + "_substrate",
            "method": method, "compound_id": compound,
        }
        if outcome == "untested":
            row.update(status="untested", blocker="cypstrate_invalid_output")
        else:
            row.update(preprocessed_compound_id=compound, upstream_smiles_changed=False)
            row[SIMILARITY] = similarity
            if outcome == "abstained":
                row.update(status="abstained", blocker="cypstrate_no_consensus")
            else:
                row.update(status="classified", classification=outcome)
        samples.append(row)
    states = {row["status"] for row in samples}
    status = next(iter(states)) if len(states) == 1 else "partial"
    report = {
        "method": method, "endpoint": cypstrate.ENDPOINT, "species": "human", "scope": scope,
        "prediction_mode": mode, "samples": samples, "status": status, "attempted": len(samples),
        "classified": sum(row["status"] == "classified" for row in samples),
        "abstained": sum(row["status"] == "abstained" for row in samples),
        "corpus_provenance": corpus_provenance.declare(method, against=cypstrate.ENDPOINT),
        "provider": {
            "version": cypstrate_runtime.VERSION, "image": cypstrate_runtime.IMAGE,
            "revision": cypstrate_runtime.REVISION, "device": "cpu",
        },
    }
    if status == "untested":
        report["blocker"] = "cypstrate_no_usable_results"
    return report


def _no_binary(report, **kwargs):
    rows = screen_decisions.evaluate(METHOD, report, **kwargs)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


def test_each_candidate_and_isoform_keeps_its_own_classification_availability():
    report = _report(
        ("first", "CYP3A4", "substrate", 0.25),
        ("first", "CYP2D6", "non_substrate", 0.75),
        ("first", "CYP1A2", "abstained", 0.125),
        ("second", "CYP3A4", "untested", None),
    )
    original = deepcopy(report)
    rows = screen_decisions.evaluate(METHOD, report)
    assert report == original
    assert len(rows) == 4
    by_pair = {(r["candidate_id"], r["endpoint"]): r for r in rows}
    assert {pair: (r["decision"], r["basis"]) for pair, r in by_pair.items()} == {
        ("first", "cyp3a4_substrate"): ("pass", "approved"),
        ("first", "cyp2d6_substrate"): ("pass", "approved"),
        ("first", "cyp1a2_substrate"): ("fail", "approved"),
        ("second", "cyp3a4_substrate"): ("undecided", "none"),
    }
    positive = by_pair["first", "cyp3a4_substrate"]["reason"].lower()
    negative = by_pair["first", "cyp2d6_substrate"]["reason"].lower()
    abstention = by_pair["first", "cyp1a2_substrate"]["reason"].lower()
    assert "substrate" in positive and "non-substrate" not in positive and "0.25" in positive
    assert "non-substrate" in negative and "0.75" in negative
    assert ("consensus" in abstention or "abstain" in abstention) and "0.125" in abstention
    assert screen_decisions.replay(METHOD, report, rows) == rows
    assert not screen_decisions.replay(METHOD, report, rows[:-1])
    assert screen_decisions.cypstrate_coverage(rows) == {"cyp3a4_substrate": "1/2, 50.0%"}
    html = screen_board.candidate_decisions_html(METHOD, rows)
    assert "CYP3A4 prediction coverage · 1/2, 50.0%" in html
    assert "CYP1A2 prediction coverage" not in html and "Individual confidence is unavailable" in html
    assert "prediction coverage" not in screen_board.candidate_decisions_html(METHOD, rows, "first")


@pytest.mark.parametrize("mode", ["best_performance", "full_coverage"])
@pytest.mark.parametrize(("label", "similarity"), [("substrate", 0), ("non_substrate", 1)])
def test_both_classes_pass_independently_of_similarity_and_preprocessing(mode, label, similarity):
    report = _report(("first", "CYP3A4", label, similarity), mode=mode, scope="candidate")
    report["samples"][0].update(upstream_smiles_changed=True, preprocessed_compound_id=CHANGED)
    row, = screen_decisions.evaluate(METHOD, report, example="first")
    assert row["decision"] == "pass" and row["basis"] == "approved" and row["endpoint"] == "cyp3a4_substrate"
    _no_binary(report, example="other")
    _no_binary({**report, "scope": "run"}, example="first")


def test_only_explicit_best_performance_abstention_fails():
    entry = ("first", "CYP2D6", "abstained", 0.75)
    report = _report(entry)
    row, = screen_decisions.evaluate(METHOD, report)
    assert (row["decision"], row["basis"]) == ("fail", "approved")
    _no_binary(_report(entry, mode="full_coverage"))
    _no_binary(_report(("first", "CYP2D6", "untested", None)))
    for damage in ({"blocker": "cypstrate_invalid_output"}, {"blocker": None}, {"classification": "substrate"}):
        altered = deepcopy(report)
        altered["samples"][0].update(damage)
        _no_binary(altered)
        assert not screen_decisions.replay(METHOD, altered, [row])


def test_changed_native_class_invalidates_a_saved_pass_even_when_the_new_class_also_passes():
    report = _report()
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "pass"
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    record = {"method_selection": selection}
    assert screen_decisions.recorded(record) == {METHOD: rows}
    public = mcp_api._verdict(record, include_record=True)
    for view in (public, public["record"]):
        assert screen_decisions.recorded(view) == {METHOD: rows}
    report["samples"][0]["classification"] = "non_substrate"
    changed, = screen_decisions.evaluate(METHOD, report)
    assert changed["decision"] == "pass" and "non-substrate" in changed["reason"].lower()
    assert not screen_decisions.replay(METHOD, report, rows)
    assert not screen_decisions.recorded(record)


def test_duplicate_pairs_or_inconsistent_identities_cannot_be_collapsed():
    first = ("first", "CYP3A4", "substrate", 0.25)
    _no_binary(_report(first, first))
    report = _report(first, ("first", "CYP2D6", "non_substrate", 0.75))
    report["samples"][1].update(compound_id=SECOND, preprocessed_compound_id=SECOND)
    _no_binary(report)
    report["samples"][1].update(compound_id=FIRST, upstream_smiles_changed=True)
    _no_binary(report)
    report = _report(first, ("second", "CYP3A4", "non_substrate", 0.25))
    report["samples"][1].update(compound_id=FIRST, preprocessed_compound_id=FIRST)
    _no_binary(report)


def test_cli_keeps_prediction_coverage_separate_from_abstentions_and_missing_data():
    report = _report(
        ("first", "CYP3A4", "non_substrate", 0.30),
        ("second", "CYP3A4", "abstained", 0.85),
        ("third", "CYP3A4", "untested", None),
    )
    report["samples"][2]["compound_id"] = CHANGED
    rows = screen_decisions.evaluate(METHOD, report)
    record = {"method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }}
    line, = screen_decisions.format_lines(record)
    assert "1 pass, 1 fail, 1 undecided" in line
    assert "prediction coverage 1/3, 33.3%" in line
    assert "confidence" not in line


def test_multiple_candidate_names_cannot_share_a_candidate_scoped_receipt():
    report = _report(
        ("first", "CYP3A4", "substrate", 0.25),
        ("second", "CYP3A4", "non_substrate", 0.75),
    )
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 2 and {row["candidate_id"] for row in rows} == {"first", "second"}
    assert all(row["endpoint"] == "cyp3a4_substrate" and row["decision"] == "pass" for row in rows)
    report["scope"] = "candidate"
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows, example="first")


@pytest.mark.parametrize(("part", "field", "value"), [
    ("report", "method", METHOD), ("report", "prediction_mode", "full_coverage"),
    ("report", "endpoint", "foreign"), ("report", "species", "foreign"), ("report", "scope", "unknown"),
    ("report", "candidate_scope_unverified", True), ("report", "corpus_provenance", {}),
    ("report", "attempted", True), ("report", "attempted", 2), ("report", "classified", 1.0),
    ("report", "classified", 0), ("report", "abstained", False), ("report", "status", "partial"),
    ("provider", "revision", "a" * 40), ("provider", "image", "other"), ("provider", "version", "other"),
    ("provider", "device", "unknown"), ("sample", "method", cypstrate.MODES["full_coverage"]),
    ("sample", "candidate_id", "bad/id"), ("sample", "endpoint", "cyp2d6_substrate"), ("sample", "isoform", "bad"),
    ("sample", "classification", "No prediction"), ("sample", "classification", None),
    ("sample", "blocker", "cypstrate_no_consensus"), ("sample", "compound_id", "0" * 64),
    ("sample", "preprocessed_compound_id", "smiles_sha256_bad"), ("sample", "preprocessed_compound_id", CHANGED),
    ("sample", "upstream_smiles_changed", True), ("sample", "upstream_smiles_changed", 0),
    ("sample", SIMILARITY, True), ("sample", SIMILARITY, "0.25"), ("sample", SIMILARITY, None),
    ("sample", SIMILARITY, -0.001), ("sample", SIMILARITY, 1.001),
    ("sample", SIMILARITY, float("inf")), ("sample", SIMILARITY, float("nan")),
])
def test_malformed_receipt_is_not_a_classification_or_an_abstention(part, field, value):
    report = _report()
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "pass"
    target = {"report": report, "provider": report["provider"], "sample": report["samples"][0]}[part]
    target[field] = value
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)
