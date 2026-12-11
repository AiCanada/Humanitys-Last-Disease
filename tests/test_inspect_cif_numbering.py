"""Coverage of the annotated CIF inspector's read-only numbering report."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

from rfproteina.conditions import C_IDXGRP

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    ("case", "expected"),
    [
        ("gap", "1"),
        ("group_boundary", "0"),
        ("absent", "unchecked (index-group annotation absent)"),
    ],
)
def test_inspector_reports_numbering_evidence(case, expected, monkeypatch, capsys):
    monkeypatch.syspath_prepend(str(ROOT / "skills/rfd4-proteina-annotated-cif/scripts"))
    inspector = import_module("inspect_cif")
    sample = ROOT / "tests/data/egfr2_phosphopeptide.cif"
    array = inspector._load(sample)
    # The fixture has 13 residues with consecutive IDs. Change only the local
    # copy so the same numbering jump can be tested inside and between groups.
    after_jump = array.res_id >= 10
    array.res_id[after_jump] += 2
    groups = np.ones(array.array_length(), dtype=int)
    if case == "group_boundary":
        groups[after_jump] = 2
    C_IDXGRP.set_annotation(array, groups)
    if case == "absent":
        array.del_annotation(C_IDXGRP.full_name)
    monkeypatch.setattr(inspector, "_load", lambda _path: array)
    inspector.main(str(sample))
    output = capsys.readouterr().out
    assert "  residues: 13\n" in output
    assert "  residue count basis: residues represented in the parsed structure\n" in output
    assert f"  internal numbering gaps within index groups: {expected}\n" in output
    assert ("[res_id_gap] index group 1: res_id jumps from 9 to 12" in output) == (case == "gap")


@pytest.mark.parametrize(
    ("chain_ids", "instances", "res_ids", "expected"),
    [
        (["A", "A", "B"], None, [1, 3, 2], 1),
        (["A", "B", "A"], None, [1, 9, 3], 1),
        (["A", "A", "B"], None, [1, 2, 9], 0),
        (["A", "A", "A"], ("chain_iid", ["x", "x", "y"]), [1, 3, 2], 1),
        (["A", "A", "A"], ("transformation_id", ["1", "1", "2"]), [1, 3, 2], 1),
        (["A", "A", "A"], ("chain_iid", ["x", "y", "y"]), [1, 1, 3], 1),
        (["A", "A", "A"], ("transformation_id", ["1", "2", "2"]), [1, 1, 3], 1),
    ],
)
def test_numbering_diagnostic_keeps_chain_instances_separate(chain_ids, instances, res_ids, expected, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "skills/rfd4-proteina-annotated-cif/scripts"))
    inspector = import_module("inspect_cif")
    sample = ROOT / "tests/data/egfr2_phosphopeptide.cif"
    array = inspector._load(sample)
    array = array[inspector.get_residue_starts(array)[:3]]
    for name in ("chain_iid", "transformation_id"):
        if name in array.get_annotation_categories():
            array.del_annotation(name)
    if instances:
        name, values = instances
        array.set_annotation(name, np.asarray(values))
    array.chain_id = np.asarray(chain_ids)
    array.res_id = np.asarray(res_ids)
    C_IDXGRP.set_annotation(array, np.ones(3, dtype=int))
    messages = inspector.find_index_group_res_id_gaps(array)
    assert len(messages) == expected
    if expected:
        label = f"chain A, instance {instances[1][1]}" if instances else "chain A"
        assert messages == [f"index group 1: res_id jumps from 1 to 3 ({label})"]
