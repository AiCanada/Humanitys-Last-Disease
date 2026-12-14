"""Controlled file-format cases only. No fixture is evidence for a generated structure."""

from copy import deepcopy

import pytest

from rfproteina.disease import screen_decisions, screen_panel, screen_physical, screen_selection

KEY = "ligand_composition"
HEADER = "data_fixture\nloop_\n_chem_comp.id\n_chem_comp.type\n_chem_comp.formula\n_chem_comp.formula_weight\n"


def _write(directory, rows, name="binder_0"):
    (directory / "generation.json").write_text('{"binder_kind":"ligand"}')
    folder = directory / "inference_samples"
    folder.mkdir(exist_ok=True)
    (folder / f"{name}_generated.cif").write_text(HEADER + rows + "\n#\n")


@pytest.mark.parametrize(("formula", "weight", "auto", "outcome"), [
    ("C2 H6 O", "46.068", True, "pass"),
    ("C2 H6 O", "46", True, "pass"),
    ("C2 H6 O", "46.0", False, "fail"),
    ("C2 H6 O", "46.07", True, "pass"),
    ("C2 H6 O", "4.607E1", True, "pass"),
    ("C2 H6 O", "46.06749", False, "fail"),
    ("C2 H6 O", "46.06750", True, "pass"),
    ("C2 H6 O", "?", True, "undecided"),
    ("?", "46.068", True, "undecided"),
    ("C2 H6 O", "-4", False, "undecided"),
    ("C2 Qq", "46.068", False, "undecided"),
])
def test_picker_and_saved_selection_preserve_stated_precision(tmp_path, formula, weight, auto, outcome):
    _write(tmp_path, f"EOH non-polymer '{formula}' {weight}")
    choice, = screen_selection.plan(tmp_path, "ligand", available={KEY: True})
    assert choice.applicable and choice.recommended is auto
    assert screen_selection.select((choice,), "recommended") == ((KEY,) if auto else ())
    result, = screen_panel.run(tmp_path, None, "explicit", [KEY])
    assert result["status"] == "reported"
    decision, = result["candidate_decisions"]
    assert decision["endpoint"] == "formula_weight_consistency"
    assert decision["decision"] == outcome
    assert decision["basis"] == ("none" if outcome == "undecided" else "program")
    report = result["measurement"]
    row, = report["samples"]
    if outcome != "undecided":
        assert row["calculated_formula_weight_Da"] == 46.068
        assert float(row["stated_formula_weight"]) == float(weight)
    saved = {"method_selection": {"selected": [KEY], "attempted": [KEY], "structure_measurements": {KEY: report},
                                  "candidate_decisions": {KEY: [decision]}}}
    assert screen_decisions.recorded(saved) == {KEY: [decision]}
    assert not screen_decisions.evaluate(KEY, report, example="other")
    assert not screen_decisions.evaluate(KEY, {**report, "candidate_scope_unverified": True})
    if outcome != "undecided":
        for field, bad in (
            ("component_id", None), ("stated_formula_weight", "11"), ("formula_weight_Da", True),
            ("formula_weight_source", "iupac_conventional"), ("input_warning", "unexpected"),
            ("calculated_formula_weight_Da", float("inf")), ("calculated_formula_weight_Da", False),
        ):
            changed = deepcopy(saved)
            changed["method_selection"]["structure_measurements"][KEY]["samples"][0][field] = bad
            assert not screen_decisions.recorded(changed)


@pytest.mark.parametrize(("rows", "reason"), [
    ("EOH non-polymer ? ?", "both missing"),
    ("EOH non-polymer 'C2 H6 O' 46\nNA non-polymer Na 22.99", "ambiguous"),
    ("? non-polymer 'C2 H6 O' 46", "identifier"),
    ("HOH non-polymer 'H2 O' 18.015", "No non-water"),
    ("EOH non-polymer 'C2 Qq' -1", "no usable formula weight"),
])
def test_missing_mass_is_explained_without_a_failing_structure(tmp_path, rows, reason):
    _write(tmp_path, rows)
    choice, = screen_selection.plan(tmp_path, "ligand", available={KEY: True})
    assert not choice.applicable and not choice.recommended
    assert reason in choice.reason
    report = screen_physical.Structures(tmp_path).measure(KEY)
    assert report["status"] == "untested" and not screen_decisions.evaluate(KEY, report)


def test_mixed_file_history_never_infers_agreement_from_no_warning(tmp_path):
    _write(tmp_path, "EOH non-polymer 'C2 H6 O' 46.068")
    _write(tmp_path, "EOH non-polymer ? ?", "binder_1")
    report = screen_physical.Structures(tmp_path).measure(KEY)
    assert report["status"] == "partial"
    checks = {r["candidate_id"]: r["decision"] for r in screen_decisions.evaluate(KEY, report)}
    assert checks == {"binder_0": "pass", "binder_1": "undecided"}
    for row in report["samples"]:
        row.pop("calculated_formula_weight_Da", None)
        row.pop("stated_formula_weight", None)
    assert [r["decision"] for r in screen_decisions.evaluate(KEY, report)] == ["undecided", "undecided"]
