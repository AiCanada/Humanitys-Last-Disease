"""Parser and receipt tests. These small format fixtures are never benchmark examples."""

import pytest

from rfproteina.disease import catalogue_reference as native
from rfproteina.disease import dssp_coverage, mcp_screen_history, screen_decisions

_CIF = """data_test
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.pdb_ins_code
A 1 ALA A -1 .
A 2 GLY A -1 B
A 3 THR A 9 .
B 1 SER B 1 .
loop_
_atom_site.group_PDB
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.label_comp_id
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.pdbx_PDB_ins_code
_atom_site.pdbx_PDB_model_num
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM A 1 ALA CA . A -1 ALA ? 1 1 2 3
ATOM A 2 GLY CA . A -1 GLY B 1 4 5 6
ATOM B 1 SER CA . B 1 SER ? 1 1 1 1
HETATM C . HOH O . C 1 HOH ? 1 2 2 2
"""


def _table(omit=False):
    rows = [(-1, " ", "A", "A", " ")]
    if not omit:
        rows.append((-1, "B", "A", "G", "T"))
    rows += [(0, " ", " ", "!", " "), (1, " ", "B", "S", "E")]
    data = [f" {len(rows)-1} 2 0 0 0 TOTAL NUMBER OF RESIDUES,", "  #  RESIDUE AA STRUCTURE"]
    for i, (seq, ins, chain, aa, ss) in enumerate(rows, 1):
        data.append(f"{i:5d}{seq:5d}{ins}{chain} {aa}  {ss}".ljust(136))
    return "\n".join(data)


def _report(tmp_path, omit=False, cif=_CIF, output=None):
    path = tmp_path / "sample.cif"
    path.write_text(cif)
    positions = {}
    text = output or _table(omit)
    counts = native._dssp_counts(text, positions=positions)
    evidence = dssp_coverage.measure(path, text, positions)
    record = dict(method="dssp4", candidate_id="sample", operation="compute", status="reported",
                  provider_version="4.2.2", residue_index="original", input_sha256={"structure": "a" * 64},
                  structure_sha256="a" * 64, manifest_sha256="b" * 64, **counts, **evidence)
    if evidence:
        record["coverage_sha256"] = dssp_coverage.fingerprint(record)
    return record


@pytest.mark.parametrize(("omit", "expected"), [(False, "pass"), (True, "fail")])
def test_position_coverage_replays_on_valid_tables_only(tmp_path, omit, expected):
    record = _report(tmp_path, omit)
    assert record["observed_count"] == 3  # no HETATM, chain breaks or unobserved scheme rows
    assert record["residue_count"] == 3 - omit
    saved = screen_decisions.evaluate("dssp4", record)
    decision, = saved
    assert decision["decision"] == expected and decision["basis"] == "approved"
    assert decision["endpoint"] == "dssp4_position_coverage" and "including 1 unassigned" in decision["reason"]
    projected = mcp_screen_history._measurement("dssp4", "reported", record)
    assert projected["assignment_counts"] == record["assignment_counts"]
    assert screen_decisions.replay("dssp4", projected, saved, example="sample") == saved
    assert not screen_decisions.replay("dssp4", projected, saved, example="different")
    for key, value in (
        ("provider_version", "3.0"), ("observed_count", True), ("observed_count", 4), ("residue_count", 0),
        ("assignment_counts", {"E": True}), ("chain_assignment_counts", {}), ("status", "partial"),
        ("structure_sha256", "c" * 64), ("input_sha256", {}), ("reported_positions_sha256", "d" * 64),
        ("coverage_sha256", None), ("candidate_scope_unverified", True), ("blocker", "incomplete"),
        ("method", "usalign"), ("candidate_id", "other"), ("operation", "read"),
    ):
        changed = {**record, key: value}
        assert not screen_decisions.replay("dssp4", changed, saved)
        assert all(row["decision"] == "undecided" for row in screen_decisions.evaluate("dssp4", changed))
    assert not screen_decisions.replay("dssp4", {**record, "manifest_sha256": "c" * 64}, saved)


@pytest.mark.parametrize("text", [
    _table().replace("    1 B S", "    2 B S"),  # a different position with the same total
    _table().replace("3 2 0", "4 2 0"),
    _table()[:-2],
    _table().replace("    2   -1", "    5   -1"),
])
def test_partial_or_swapped_position_evidence_stays_undecided(tmp_path, text):
    record = _report(tmp_path, output=text)
    assert "observed_count" not in record
    assert screen_decisions.evaluate("dssp4", record)[0]["decision"] == "undecided"


@pytest.mark.parametrize(("src", "dst"), [
    ("ALA CA .", "ALA CA A"), ("CA . B 1", "CA . BC 1"), ("-1 GLY B", "-1 GLY ?"),
    ("A 1 ALA A -1 .", "A 1 ALA A -1 .\nA 1 ALA A -1 ."), ("1 4 5 6", "2 4 5 6"),
    ("A 3 THR A 9 .", "A 3 THR A -1 ."),
    ("1 4 5 6", "1 4 ? 6"), ("B 1 SER CA", "B 1 UNK CA"),
])
def test_ambiguous_mapping_does_not_lose_shape_counts(tmp_path, src, dst):
    report = _report(tmp_path, cif=_CIF.replace(src, dst))
    assert not dssp_coverage.values(report)
    assert screen_decisions.evaluate("dssp4", report)[0]["decision"] == "undecided"
    assert mcp_screen_history._measurement("dssp4", "reported", report)["assignment_counts"]["E"] == 1


def test_empty_or_historical_table_never_becomes_a_failure(tmp_path):
    with pytest.raises(native.InputError, match="no assigned"):
        native._dssp_counts(" # RESIDUE AA STRUCTURE\n")
    assert not screen_decisions.evaluate("dssp4", {"status": "untested", "candidate_id": "sample"})
    report = _report(tmp_path)
    for key in ("residue_index", "observed_count", "coverage_sha256", "reported_positions_sha256",
                "observed_positions_sha256"):
        del report[key]
    row, = screen_decisions.evaluate("dssp4", report)
    assert row["decision"] == "undecided" and row["reason"] == "Needs criteria"
    projected = mcp_screen_history._measurement("dssp4", "reported", report)
    assert projected["assignment_counts"] == report["assignment_counts"]


def test_duplicate_position_after_numeric_normalization():
    line = _table().splitlines()[2].replace("   -1", "  -01")
    with pytest.raises(native.InputError, match="duplicate"):
        native._dssp_counts(_table() + "\n" + line)
