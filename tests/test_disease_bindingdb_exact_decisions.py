"""Receipt tests using synthetic BindingDB-shaped rows. The numbers are software fixtures."""

import csv
import hashlib
import json
from copy import deepcopy

import pytest

from rfproteina.disease import (
    ligand_regressor,
    ligand_safety,
    mcp_api,
    screen_assays,
    screen_decisions,
    screen_panel,
    screen_selection,
    tables,
)

pytest.importorskip("rdkit")
METHOD = "bindingdb_exact"
KEY = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
OTHER_FORM = "LFQSCWFLJHTTHZ-ZZZZZZZZZZ-N"


def _entry(nm, *, endpoint="IC50", source="first", relation="=", key=KEY, target="herg", foreign=False):
    curation = tables.GTOPDB_CURATION if foreign else "ChEMBL"
    study = "GtoPdb fixture" if foreign else f"BindingDB; target=hERG; DOI 10.0000/fixture.{source}; {curation}"
    return (key, key, "CCO", "herg", ligand_safety.BINDINGDB_PANEL_ACCESSIONS[target],
            nm, relation, endpoint, 1, curation, study)


def _prepare(directory, monkeypatch, *entries, scope="candidate_table"):
    (directory / "generation.json").write_text('{"binder_kind":"ligand"}')
    if scope == "candidate_table":
        (directory / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    else:
        (directory / "ligand_smiles.txt").write_text("CCO\n")
    path = directory / "fixture.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("inchikey", "inchikey_upstream", "smiles", "panel_axis", "accession",
                         "affinity_nanomolar", "relation", "assay", "chains", "curation", "source"))
        writer.writerows(entries)
    monkeypatch.setattr(ligand_regressor, "default_subset", lambda: path)


def _no_binary(report, *, example=None):
    rows = screen_decisions.evaluate(METHOD, report, example=example)
    assert all(row["decision"] == "undecided" and row["basis"] == "none" for row in rows)


@pytest.mark.parametrize(("scope", "name"), [("candidate_table", "sample"), ("run_ligand", "run_ligand")])
@pytest.mark.parametrize(("nm", "decision"), [(10000, "fail"), (10001, "pass")])
def test_picker_replays_the_exact_nomination_without_exposing_identity(
    tmp_path, monkeypatch, scope, name, nm, decision,
):
    _prepare(tmp_path, monkeypatch, _entry(nm), scope=scope)
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert choice.recommended and choice.method.operation == "native_result_reader"
    report = screen_assays.measure(tmp_path, METHOD, None)
    assert report["method"] == METHOD and report["status"] == "reported" and report["scope"] == scope
    assert report["attempted"] == report["measured"] == 1
    sample, = report["samples"]
    assert sample["candidate_id"] == name and sample["provider_method"] == ligand_safety.BINDINGDB_METHOD
    assert sample["inchikey_sha256"] == hashlib.sha256(KEY.encode("ascii")).hexdigest()
    assert report["lookup_sha256"] == screen_assays.lookup_digest(METHOD, scope, [sample])
    rows = screen_decisions.evaluate(METHOD, report)
    row, = rows
    assert row["endpoint"].startswith("herg IC50 ") and row["candidate_id"] == name
    assert row["basis"] == "program" and row["decision"] == decision
    assert screen_decisions.replay(METHOD, report, rows) == rows
    _no_binary(report, example="other")
    assert not screen_decisions.replay(METHOD, report, rows, example="other")
    if scope == "candidate_table":
        candidate, = screen_panel.candidates_for(tmp_path)
        selector = candidate.key
        named = screen_assays.measure(tmp_path, METHOD, name)
        assert screen_decisions.evaluate(METHOD, named, example=name) == rows
    else:
        selector = None
        _no_binary(report, example=name)
        assert screen_assays.measure(tmp_path, METHOD, name)["status"] == "untested"
    result, = screen_panel.run(tmp_path, selector, "explicit", [METHOD])
    assert result["candidate_decisions"] == rows
    selection = {"selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
                 "candidate_decisions": {METHOD: rows}}
    original = deepcopy(selection)
    public = mcp_api._verdict({"method_selection": selection}, include_record=True)
    for view in (public, public["record"]):
        assert screen_decisions.recorded(view) == {METHOD: rows}
        assert view["method_selection"]["prepared_measurements"][METHOD] == result["measurement"]
    assert selection == original
    for item in (result, public):
        text = json.dumps(item)
        assert KEY not in text and "CCO" not in text


def test_distinct_sources_and_endpoints_keep_separate_medians_and_decisions(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, _entry(9000), _entry(11000), _entry(50000, relation=">"),
             _entry(20000, source="second"), _entry(120, endpoint="Ki"))
    report = screen_assays.measure(tmp_path, METHOD, "sample")
    axis = report["samples"][0]["axes"]["herg"]
    assert axis["value_nm"] is None and axis["n_values"] == 4
    assert sorted((r["standard_type"], r["value_nm"], r["n_values"]) for r in axis["opinions"]) == [
        ("IC50", 10000, 2), ("IC50", 20000, 1), ("Ki", 120, 1),
    ]
    rows = screen_decisions.evaluate(METHOD, report, example="sample")
    assert len(rows) == len({row["endpoint"] for row in rows}) == 3
    assert all(row["basis"] == "program" and row["candidate_id"] == "sample" for row in rows)
    assert sorted(row["decision"] for row in rows if row["endpoint"].startswith("herg IC50 ")) == ["fail", "pass"]
    assert [row["decision"] for row in rows if row["endpoint"].startswith("herg Ki ")] == ["fail"]
    assert screen_decisions.replay(METHOD, report, rows, example="sample") == rows
    assert not screen_decisions.replay(METHOD, report, rows[:-1], example="sample")
    first, second = [r for r in axis["opinions"] if r["standard_type"] == "IC50"]
    second.update(study=first["study"], source=first["source"])
    report["lookup_sha256"] = screen_assays.lookup_digest(METHOD, report["scope"], report["samples"])
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)


@pytest.mark.parametrize("entry", [_entry(1, key=OTHER_FORM), _entry(1, relation=">")])
def test_unmatched_or_bounded_only_subset_has_no_decision(tmp_path, monkeypatch, entry):
    _prepare(tmp_path, monkeypatch, entry)
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert not choice.recommended
    report = screen_assays.measure(tmp_path, METHOD, None)
    assert report["status"] == "untested" and report["measured"] == 0
    _no_binary(report)


@pytest.mark.parametrize("entries", [
    [_entry(120, foreign=True)],
    [_entry(120, foreign=True), _entry(20000)],
    [_entry(120, target="pgp")],
], ids=["foreign-only", "mixed", "wrong-accession"])
def test_unverified_reference_is_manual_and_cannot_decide(tmp_path, monkeypatch, entries):
    _prepare(tmp_path, monkeypatch, *entries)
    choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True})
    assert not choice.recommended
    report = screen_assays.measure(tmp_path, METHOD, None)
    assert report["measured"] == 1
    _no_binary(report)


def test_duplicate_nominations_cannot_be_resolved_by_selecting_the_name(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, _entry(120))
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\nsample\tCCO\n")
    for example in (None, "sample"):
        choice, = screen_selection.plan(tmp_path, "ligand", available={METHOD: True}, example=example)
        assert not choice.recommended
        report = screen_assays.measure(tmp_path, METHOD, example)
        assert report["status"] == "untested"
        _no_binary(report, example=example)


@pytest.mark.parametrize(("section", "field", "value"), [
    ("report", "scope", None), ("report", "lookup_sha256", None), ("report", "lookup_sha256", "0" * 64),
    ("report", "attempted", True), ("report", "measured", 0), ("report", "status", "partial"),
    ("report", "candidate_scope_unverified", True), ("sample", "candidate_id", None),
    ("sample", "candidate_id", "other"), ("sample", "inchikey_sha256", None), ("sample", "inchikey_sha256", "0" * 64),
    ("sample", "provider_method", ligand_safety.BINDINGDB_CONNECTIVITY_METHOD), ("sample", "unit", "uM"),
    ("axis", "unit", "uM"), ("axis", "value_nm", 20000), ("axis", "value_nm", True), ("axis", "n_values", 0),
    ("axis", "source", None), ("axis", "standard_type", None), ("axis", "relation", ">"),
    ("axis", "reference_verified", False), ("axis", "study", None), ("axis", "curation", None),
    ("axis", "panel_cut_nm", 1), ("axis", "threshold_source", "foreign"), ("axis", "target", "other"),
])
def test_stale_or_unattributed_lookup_cannot_replay(tmp_path, monkeypatch, section, field, value):
    _prepare(tmp_path, monkeypatch, _entry(120))
    report = screen_assays.measure(tmp_path, METHOD, None)
    rows = screen_decisions.evaluate(METHOD, report)
    assert len(rows) == 1 and rows[0]["decision"] == "fail"
    sample, = report["samples"]
    target = {"report": report, "sample": sample, "axis": sample["axes"]["herg"]}[section]
    if value is None:
        del target[field]
    else:
        target[field] = value
    _no_binary(report)
    assert not screen_decisions.replay(METHOD, report, rows)
    # Recomputing the digest must not authorize malformed fields, even on an internally consistent file.
    if (section == "axis" and (field, value) != ("value_nm", 20000)) or (section == "sample" and value is None):
        report["lookup_sha256"] = screen_assays.lookup_digest(METHOD, report["scope"], report["samples"])
        _no_binary(report)
        assert not screen_decisions.replay(METHOD, report, rows)
