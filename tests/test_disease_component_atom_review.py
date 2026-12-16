"""File-format controls for automatic review of a corroborated formula-weight disagreement."""

import pytest

from rfproteina.disease import (
    modality,
    screen_criteria,
    screen_decisions,
    screen_panel,
    screen_physical,
    screen_selection,
)

KEY = "ligand_composition"
WARNING = "formula_weights_disagree"
COMPONENT = "loop_\n_chem_comp.id\n_chem_comp.type\n_chem_comp.formula\n_chem_comp.formula_weight\n"
ATOMS = "loop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n"
ROWS = "EOH C1 C\nEOH C2 C\nEOH O1 O\n" + "".join(f"EOH H{i} H\n" for i in range(1, 7))


def _text(*, weight="46.0", formula="C2 H6 O", atoms=ATOMS + ROWS):
    return f"data_fixture\n{COMPONENT}EOH non-polymer '{formula}' {weight}\n#\n{atoms}#\n"


def _write(directory, text, name="binder_0"):
    (directory / "generation.json").write_text('{"binder_kind":"ligand"}')
    samples = directory / "inference_samples"
    samples.mkdir(exist_ok=True)
    return (samples / f"{name}_generated.cif").write_bytes(text.encode("utf-8"))


def _choice(directory, example=None):
    choice, = screen_selection.plan(directory, "ligand", available={KEY: True}, example=example)
    return choice


def test_complete_atom_list_allows_review_without_removing_the_warning_or_failure(tmp_path, monkeypatch):
    _write(tmp_path, _text())
    choice = _choice(tmp_path)
    assert choice.applicable and choice.recommended and WARNING in choice.reason
    assert screen_selection.select([choice], "recommended") == (KEY,)
    # Keep the real recommended-mode planner and limit the catalogue to this file check.
    monkeypatch.setattr(screen_selection, "METHODS", (choice.method,))
    result, = screen_panel.run(tmp_path, None, "recommended")
    assert result["id"] == KEY and result["status"] == "reported"
    sample, = result["measurement"]["samples"]
    assert sample["input_warning"] == WARNING and sample["stated_formula_weight"] == "46.0"
    assert sample["calculated_formula_weight_Da"] == 46.068
    row, = result["candidate_decisions"]
    assert (row["candidate_id"], row["endpoint"]) == ("binder_0", "formula_weight_consistency")
    assert (row["basis"], row["decision"]) == ("program", "fail")


@pytest.mark.parametrize("atoms", [
    pytest.param("", id="absent"),
    pytest.param(ATOMS + ROWS.replace("EOH H6 H\n", ""), id="missing-hydrogen"),
    pytest.param(ATOMS + ROWS + "EOH H7 H\n", id="extra-atom"),
    pytest.param(ATOMS + ROWS.replace("O1 O", "N1 N"), id="same-size-wrong-element"),
    pytest.param(ATOMS + ROWS.replace("H6 H", "H1 H"), id="duplicate-id"),
    pytest.param(ATOMS + ROWS.replace("C1 C", "? C"), id="unnamed-atom"),
    pytest.param(ATOMS + ROWS.replace("H1 H", "H1 ."), id="missing-element"),
    pytest.param(ATOMS + ROWS.replace("EOH H1 H", "OTHER H1 H"), id="borrowed-atom"),
    pytest.param(ATOMS + ROWS.replace("EOH H1 H", "? H1 H"), id="missing-component"),
    pytest.param(ATOMS + ROWS + "EOH extra\n", id="ragged-list"),
    pytest.param("data_other\n" + ATOMS + ROWS, id="different-data-block"),
    pytest.param(ATOMS + ROWS + "#\n" + ATOMS + ROWS, id="duplicate-inventory"),
])
def test_partial_ambiguous_or_misattributed_lists_do_not_allow_automatic_review(tmp_path, atoms):
    _write(tmp_path, _text(atoms=atoms))
    choice = _choice(tmp_path)
    assert choice.applicable and not choice.recommended
    assert screen_selection.select([choice], "recommended") == ()
    assert screen_selection.select([choice], "explicit", [KEY]) == (KEY,)


@pytest.mark.parametrize("text", [
    _text(weight="-1"), _text(formula="C2 H6 Qq"),
    _text().replace("46.0\n#", "46.0\nALT non-polymer 'Na' 22.99\n#"),
])
def test_a_matching_atom_list_cannot_override_other_component_warnings_or_ambiguity(tmp_path, text):
    _write(tmp_path, text)
    assert not _choice(tmp_path).recommended


def test_mixed_cohort_checks_each_disagreement_and_respects_the_total_byte_budget(tmp_path):
    size = _write(tmp_path, _text())
    size += _write(tmp_path, _text(weight="46.068", atoms=""), "binder_1")
    structures = screen_physical.Structures(tmp_path)
    assert screen_criteria.ligand_component(structures, size).recommended
    over_budget = screen_criteria.ligand_component(structures, size - 1)
    assert over_budget.applicable and not over_budget.recommended
    choice = _choice(tmp_path)
    assert choice.recommended and WARNING in choice.reason
    report = structures.measure(KEY)
    assert {r["candidate_id"]: r["decision"] for r in screen_decisions.evaluate(KEY, report)} == {
        "binder_0": "fail", "binder_1": "pass",
    }

    # An identical component elsewhere in the directory cannot supply this file's atom list.
    _write(tmp_path, _text(atoms=""), "binder_1")
    assert not _choice(tmp_path).recommended
    assert _choice(tmp_path, "binder_0").recommended
    assert not _choice(tmp_path, "binder_1").recommended


@pytest.mark.parametrize("replacement", [
    pytest.param(_text().replace("EOH", "ALT"), id="component"),
    pytest.param(_text(weight="45.9"), id="listed-mass"),
    pytest.param(_text(weight="46.00"), id="stated-precision"),
    pytest.param(_text(formula="C2 H6 S", atoms=ATOMS + ROWS.replace("O1 O", "S1 S")), id="calculated-mass"),
])
def test_same_outcome_does_not_validate_a_changed_component_or_mass(tmp_path, replacement):
    _write(tmp_path, _text())
    report = screen_physical.Structures(tmp_path).measure(KEY)
    saved = screen_decisions.evaluate(KEY, report)
    assert saved[0]["decision"] == "fail"
    assert screen_decisions.replay(KEY, report, saved) == saved

    _write(tmp_path, replacement)
    changed = screen_physical.Structures(tmp_path).measure(KEY)
    current, = screen_decisions.evaluate(KEY, changed)
    assert (current["decision"], current["basis"]) == ("fail", "program")
    assert not screen_decisions.replay(KEY, changed, saved)
    screen = {"method_selection": {
        "selected": [KEY], "attempted": [KEY], "structure_measurements": {KEY: changed},
        "candidate_decisions": {KEY: saved},
    }}
    assert not screen_decisions.recorded(screen)


@pytest.mark.parametrize(("listed", "expected"), [
    ("157.212", "fail"), ("157.213", "pass"), ("157.214", "pass"), ("157.215", "fail"),
    ("157.21249", "fail"), ("157.21250", "pass"), ("157.21449", "pass"), ("157.21450", "fail"),
])
def test_both_nearest_values_pass_only_at_an_exact_midpoint(tmp_path, listed, expected):
    symbols = "C" * 7 + "H" * 15 + "N" * 3 + "O"
    atoms = ATOMS + "".join(f"EOH A{i} {s}\n" for i, s in enumerate(symbols))
    _write(tmp_path, _text(formula="C7 H15 N3 O", weight=listed, atoms=atoms))
    assert _choice(tmp_path).recommended
    report = screen_physical.Structures(tmp_path).measure(KEY)
    sample, = report["samples"]
    assert sample["unrounded_formula_weight_Da"] == "157.21350"
    assert sample["calculated_formula_weight_Da"] == 157.214
    assert sample["stated_formula_weight"] == listed
    assert sample.get("rounding_tie", False) is (expected == "pass")
    row, = screen_decisions.evaluate(KEY, report)
    assert row["decision"] == expected
    assert ("Exact rounding tie" in row["reason"]) is (expected == "pass")
    for key, value in (("unrounded_formula_weight_Da", "157.21351"), ("rounding_tie", expected != "pass"),
                       ("candidate_scope_unverified", True)):
        altered = {**report, "samples": [{**sample, key: value}]}
        assert not screen_decisions.replay(KEY, altered, [row])


@pytest.mark.parametrize(("exact", "mass", "listed", "ok"), [
    ("157.21349", 157.213, "157.214", False), ("157.21351", 157.214, "157.213", False),
    ("157.21499", 157.215, "157.21", True), ("157.21499", 157.215, "157.22", False),
    ("157.21500", 157.215, "157.21", True), ("157.21500", 157.215, "157.22", True),
    ("157.21501", 157.215, "157.21", False), ("157.21501", 157.215, "157.22", True),
])
def test_round_once_from_the_exact_decimal_sum(exact, mass, listed, ok):
    sample = {
        "unrounded_formula_weight_Da": exact, "calculated_formula_weight_Da": mass,
        "stated_formula_weight": listed, "formula_weight_Da": float(listed),
        "formula_weight_source": "_chem_comp.formula_weight",
    }
    assert modality.compare_component_weights(sample) is ok


def test_ambiguity_flag_cannot_be_overridden_by_a_matching_atom_inventory(tmp_path):
    _write(tmp_path, _text().replace(COMPONENT, "_chem_comp.pdbx_ambiguous_flag Y\n" + COMPONENT))
    assert not _choice(tmp_path).recommended
