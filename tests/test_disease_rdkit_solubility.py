"""Synthetic receipts for the optional RDKit test-set comparison. No archive or model is used."""

import json
from copy import deepcopy

import pytest

from rfproteina.disease import rdkit_solubility, screen_decisions, solubility

KEY = "solubility"
ENDPOINT = "rdkit_solubility_class"
_NAMES = {"762": "sample_b", "712": "sample_c", "626": "sample_a"}
_INDEX = {
    "762": ("b" * 64, -1.25, "(B) medium"),
    "712": ("c" * 64, 0.0, "(C) high"),
    "626": ("a" * 64, -4.25, "(A) low"),
}


@pytest.fixture(autouse=True)
def reference(monkeypatch):
    monkeypatch.setattr(rdkit_solubility, "load_index", _INDEX.copy)


def _report(*ids):
    scores, matches = [], []
    for rid in ids:
        digest, score, label = _INDEX[rid]
        name = _NAMES[rid]
        scores.append({
            "candidate_id": name, "score": score, "method": "RDKit Huuskonen",
            "source": "Huuskonen 2000, doi:10.1021/ci9901338", "unit": "RDKit SOL",
            "note": f"solubility.test.sdf ID {rid} {label}",
        })
        matches.append({"candidate_id": name, "record_id": rid, "graph_sha256": digest})
    return {
        "rows": len(scores), "scores": scores,
        "rdkit_test": {"sha256": rdkit_solubility.ARCHIVE_SHA256, "matches": matches},
    }


def _record(report, rows):
    return {KEY: report, "method_selection": {
        "selected": [KEY], "attempted": [KEY], "candidate_decisions": {KEY: rows},
    }}


def _no_verdict(report):
    assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate(KEY, report))


def test_native_labels_are_scoped_to_each_referenced_observation():
    report = _report(*_INDEX)
    original = deepcopy(report)
    rows = screen_decisions.evaluate(KEY, report)
    assert len(rows) == 3 and all(row["endpoint"] == ENDPOINT for row in rows)
    by_name = {row["candidate_id"]: row for row in rows}
    assert {name: row["decision"] for name, row in by_name.items()} == {
        "sample_c": "pass", "sample_b": "undecided", "sample_a": "fail",
    }
    assert by_name["sample_c"]["basis"] == by_name["sample_a"]["basis"] == "approved"
    assert screen_decisions.replay(KEY, report, rows) == rows
    assert not screen_decisions.replay(KEY, report, rows, example="sample_c")
    assert not screen_decisions.evaluate(KEY, report, example="missing")
    for rid, name in _NAMES.items():
        scoped, = screen_decisions.evaluate(KEY, report, example=name)
        assert scoped == by_name[name]
        singleton = _report(rid)
        decisions = screen_decisions.evaluate(KEY, singleton, example=name)
        assert [r["decision"] for r in decisions] == [scoped["decision"]]
        assert screen_decisions.replay(KEY, singleton, decisions, example=name) == decisions
        assert not screen_decisions.replay(KEY, singleton, decisions, example="other")
    assert report == original


def test_equal_numbers_do_not_override_verified_native_classes(monkeypatch):
    report = _report(*_INDEX)
    index = {rid: (digest, -1.5, label) for rid, (digest, _, label) in _INDEX.items()}
    monkeypatch.setattr(rdkit_solubility, "load_index", index.copy)
    for score in report["scores"]:
        score["score"] = -1.5
    rows = screen_decisions.evaluate(KEY, report)
    assert {r["candidate_id"]: r["decision"] for r in rows} == {
        "sample_c": "pass", "sample_b": "undecided", "sample_a": "fail",
    }


@pytest.mark.parametrize("other_method", [True, False])
def test_ordinary_supplied_scores_and_notes_never_establish_archive_identity(other_method):
    report = _report("712", "626")
    del report["rdkit_test"]
    if other_method:
        for row in report["scores"]:
            row.update(method="Supplied reading", source="Study 1", unit="reported scale")
    before = deepcopy(report)
    _no_verdict(report)
    assert report == before


@pytest.mark.parametrize(("part", "change"), [
    ("report", {"rows": 2}), ("report", {"rows": True}), ("report", {"incomplete_rows": 1}),
    ("report", {"solubility_blocker": "cell_unparsed"}), ("report", {"candidate_scope_unverified": True}),
    ("proof", {"sha256": "e" * 64}), ("proof", {"matches": []}), ("proof", {"matches": None}),
    ("match", {"record_id": "626"}), ("match", {"record_id": 712}), ("match", {"record_id": "999"}),
    ("match", {"graph_sha256": "a" * 64}), ("match", {"graph_sha256": "c" * 63}),
    ("match", {"candidate_id": "other"}), ("score", {"candidate_id": "other"}),
    ("score", {"score": False}), ("score", {"score": "0.0"}), ("score", {"score": -0.01}),
    ("score", {"score": float("nan")}), ("score", {"score": float("inf")}),
    ("score", {"unit": "other"}), ("score", {"source": "other"}), ("score", {"method": "other"}),
    ("score", {"note": "solubility.test.sdf ID 712 (A) low"}),
    ("score", {"note": "solubility.test.sdf ID 626 (C) high"}),
])
def test_contradictions_block_new_calls_and_saved_replay(part, change):
    report = _report("712")
    decisions = screen_decisions.evaluate(KEY, report)
    assert decisions[0]["decision"] == "pass"
    proof = report["rdkit_test"]
    target = {"report": report, "proof": proof, "match": proof["matches"][0], "score": report["scores"][0]}
    target[part].update(change)
    _no_verdict(report)
    assert not screen_decisions.replay(KEY, report, decisions)
    assert not screen_decisions.recorded(_record(report, decisions))


@pytest.mark.parametrize("duplicate", ["scores", "matches", "both"])
def test_duplicate_candidate_names_do_not_identify_a_unique_match(duplicate):
    report = _report("712")
    if duplicate in ("scores", "both"):
        report["scores"].append(report["scores"][0].copy())
        report["rows"] += 1
    if duplicate in ("matches", "both"):
        matches = report["rdkit_test"]["matches"]
        matches.append(matches[0].copy())
    _no_verdict(report)


@pytest.mark.parametrize("problem", ["unavailable", "missing", "graph", "class", "score"])
def test_saved_labels_require_the_current_pinned_index(monkeypatch, problem):
    report = _report("626")
    decisions = screen_decisions.evaluate(KEY, report)
    assert decisions[0]["decision"] == "fail"

    def unavailable():
        raise ValueError("Reference unavailable")

    if problem == "unavailable":
        monkeypatch.setattr(rdkit_solubility, "load_index", unavailable)
    else:
        digest, score, label = _INDEX["626"]
        changed = {
            "missing": {}, "graph": {"626": ("d" * 64, score, label)},
            "class": {"626": (digest, score, "(C) high")}, "score": {"626": (digest, -4.5, label)},
        }
        monkeypatch.setattr(rdkit_solubility, "load_index", changed[problem].copy)
    _no_verdict(report)
    assert not screen_decisions.replay(KEY, report, decisions)
    assert not screen_decisions.recorded(_record(report, decisions))


def test_recorded_comparison_requires_one_top_level_receipt_and_the_original_scope():
    report = _report("712", "626")
    rows = screen_decisions.evaluate(KEY, report)
    assert {r["decision"] for r in rows} == {"pass", "fail"}
    record = json.loads(json.dumps(_record(report, rows)))
    selection = record["method_selection"]
    assert screen_decisions.recorded(record) == {KEY: rows}
    selection["prepared_measurements"] = {KEY: report}
    assert not screen_decisions.recorded(record)
    del selection["prepared_measurements"]
    selection["candidate_id"] = "sample_c"
    assert not screen_decisions.recorded(record)
    del selection["candidate_id"]
    for changes in ({"reason": "edited"}, {"decision": "undecided"}, {"endpoint": "other"}):
        altered = [{**rows[0], **changes}, rows[1]]
        assert not screen_decisions.replay(KEY, report, altered)
        assert not screen_decisions.recorded(_record(report, altered))


def test_reader_keeps_supplied_values_when_the_reference_cannot_be_verified(tmp_path, monkeypatch):
    sample = _report("712")
    row, = sample["scores"]
    table = tmp_path / "solubility.tsv"
    table.write_text("\t".join(row) + "\n" + "\t".join(map(str, row.values())) + "\n")
    expected = {"rows": 1, "scores": [row]}
    assert solubility.read_solubility(tmp_path) == expected
    nomination = tmp_path / "ligand_candidates.tsv"
    header = "candidate_id\tsmiles\n"
    matching = "sample_c\tCCO\n"
    nomination.write_text(header + matching)
    monkeypatch.setattr(rdkit_solubility, "_graph", lambda text: "c" * 64 if text == "CCO" else "a" * 64)
    assert solubility.read_solubility(tmp_path) == sample
    for invalid in ("sample_c\tCC\n", matching + matching, "other\tCCO\n"):
        nomination.write_text(header + invalid)
        assert solubility.read_solubility(tmp_path) == expected
    nomination.write_text(header + matching)
    (tmp_path / rdkit_solubility.ARCHIVE).write_bytes(b"edited")
    assert solubility.read_solubility(tmp_path) == expected


def test_supplementary_fields_cannot_assign_classes_to_a_different_source(tmp_path, monkeypatch):
    sample = _report("626")
    row, = sample["scores"]
    monkeypatch.setattr(rdkit_solubility, "_graph", lambda text: "a" * 64)
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample_a\tC\n")
    assert rdkit_solubility.evidence(tmp_path, [row]) == sample["rdkit_test"]
    for field, value in (("source", "Different study"), ("method", "ADMET-AI"), ("unit", "other"),
                         ("score", 0), ("note", "solubility.test.sdf ID 626 (C) high")):
        assert rdkit_solubility.evidence(tmp_path, [{**row, field: value}]) is None


@pytest.mark.parametrize(("column", "conflict"), [
    ("note", "solubility.test.sdf ID 712 (A) low"),
    ("Note", "solubility.test.sdf ID 712 (A) low"),
    ("notes", "solubility.test.sdf ID 712 (A) low"),
    ("comment", "Different record"),
    ("study", "Different study"),
    ("reference", "Different archive"),
])
def test_ambiguous_class_or_citation_keeps_reading_without_verdict(tmp_path, monkeypatch, column, conflict):
    row, = _report("712")["scores"]
    monkeypatch.setattr(rdkit_solubility, "_graph", lambda text: "c" * 64)
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample_c\tC\n")
    header = "\t".join([column, *row])
    values = "\t".join([conflict, *map(str, row.values())])
    (tmp_path / "solubility.tsv").write_text(f"{header}\n{values}\n")
    for scope in (None, "sample_c"):
        report = solubility.read_solubility(tmp_path, candidate=scope)
        assert report == {"rows": 1, "scores": [row]}
        result, = screen_decisions.evaluate(KEY, report, example=scope)
        assert result["decision"] == "undecided"


def test_other_method_for_same_candidate_cannot_suppress_or_inherit_class(tmp_path, monkeypatch):
    row, = _report("626")["scores"]
    other = {**row, "method": "Another assay", "source": "Study 1", "unit": "mg/mL", "score": 7.5, "note": "A"}
    monkeypatch.setattr(rdkit_solubility, "_graph", lambda text: "a" * 64)
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample_a\tC\n")
    text = "\t".join(row) + "\n"
    for reading in (row, other):
        text += "\t".join(map(str, reading.values())) + "\n"
    (tmp_path / "solubility.tsv").write_text(text)
    for scope in (None, "sample_a"):
        report = solubility.read_solubility(tmp_path, candidate=scope)
        assert report["scores"] == [row, other]
        result, = screen_decisions.evaluate(KEY, report, example=scope)
        assert result["endpoint"] == ENDPOINT and result["decision"] == "fail"
        assert screen_decisions.replay(KEY, report, [result], example=scope) == [result]
