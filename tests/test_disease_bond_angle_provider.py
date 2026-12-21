"""Bond-angle observations retain exact saved connectivity and CCD reference coverage."""

from __future__ import annotations

import hashlib
import math

import pytest

from rfproteina.disease import bond_angle_calibration as calibration
from rfproteina.disease import bond_angle_screen as screen


def _cif(atoms, bonds, *, comp="ALA", polymer=None) -> bytes:
    atom_header = """data_design
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
"""
    rows = [f"ATOM {index} {element} {name} . {comp} A 1 {seq} {seq} {comp} A {name} ? {x} {y} {z} {occ} 0 1"
            for index, (seq, name, element, x, y, z, occ) in enumerate(atoms, 1)]
    bond_header = """loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
"""
    definitions = [f"{comp} {a} {b} {order} N" for a, b, order in bonds]
    if polymer:
        entity = f"_entity_poly.entity_id 1\n_entity_poly.type '{polymer}'\n"
        atom_header = atom_header.replace("data_design\n", "data_design\n" + entity)
    return (atom_header + "\n".join(rows) + "\n" + (bond_header + "\n".join(definitions) + "\n" if bonds else "")).encode()


_ATOMS = [(1, "N", "N", 1, 0, 0, 1), (1, "CA", "C", 0, 0, 0, 1), (1, "C", "C", 0, 1, 0, 1)]
_BONDS = [("N", "CA", "SING"), ("CA", "C", "SING")]


@pytest.fixture
def ideal(monkeypatch):
    reference = screen.Reference(
        {"N": ("N", (1., 0., 0.)), "CA": ("C", (0., 0., 0.)), "C": ("C", (0., 1., 0.))},
        {("CA", "N"): "SING", ("C", "CA"): "SING"}, {("C", "CA", "N"): 90.0},
    )
    monkeypatch.setattr(screen, "_reference", lambda component: reference if component == "ALA" else None)
    return reference


def test_angle_units_and_degenerate_endpoints():
    assert screen._angle((1, 0, 0), (0, 0, 0), (0, 1, 0)) == 90
    assert screen._angle((1, 0, 0), (0, 0, 0), (-1, 0, 0)) == 180
    assert screen._angle((0, 0, 0), (0, 0, 0), (0, 1, 0)) is None
    assert screen._angle((1, 0, 0), None, (0, 1, 0)) is None


def test_exact_angles_and_reference_digest(ideal):
    values = screen.measure(_cif(_ATOMS, _BONDS))
    assert values["angle_count"] == values["measured_angle_count"] == 1
    assert all(values[name] == 0 for name in screen.DEGREE_FIELDS)
    assert screen.measurement_status(screen.validate_measurement(values)) == "reported"
    assert values["reference_sha256"] == screen._reference_digest({"ALA": ideal})


def test_missing_bonds_are_not_silently_restored_from_reference(ideal):
    values = screen.measure(_cif(_ATOMS, _BONDS[:1]))
    assert values["angle_count"] == values["missing_connectivity_count"] == 1
    assert values["measured_angle_count"] == 0
    assert screen.measurement_status(screen.validate_measurement(values)) == "untested"
    assert not any(key in values for key in screen.DEGREE_FIELDS)


def test_bond_order_mismatch_is_missing_reference(ideal):
    values = screen.measure(_cif(_ATOMS, [("N", "CA", "DOUB"), _BONDS[1]]))
    assert values["angle_count"] == values["missing_reference_count"] == 1
    assert values["measured_angle_count"] == 0


def test_zero_occupancy_or_collapsed_coordinates_are_unmeasurable(ideal):
    for atoms in (
        [*_ATOMS[:2], (1, "C", "C", 0, 0, 0, 1)],
        [*_ATOMS[:2], (1, "C", "C", 0, 1, 0, 0)],
    ):
        values = screen.measure(_cif(atoms, _BONDS))
        assert values["angle_count"] == values["unmeasurable_count"] == 1
        assert values["measured_angle_count"] == 0


def test_intercomponent_polymer_angles_are_counted_and_excluded(ideal):
    atoms = [*_ATOMS, (2, "N", "N", 0, 2, 0, 1), (2, "CA", "C", 1, 2, 0, 1), (2, "C", "C", 1, 3, 0, 0)]
    values = screen.measure(_cif(atoms, _BONDS))
    assert values["intercomponent_angle_count"] == 2
    assert values["angle_count"] == 2 and values["measured_angle_count"] == 1
    assert values["unmeasurable_count"] == 1
    assert screen.measurement_status(screen.validate_measurement(values)) == "partial"


def test_reference_absence_retains_coverage(ideal):
    values = screen.measure(_cif(_ATOMS, _BONDS, comp="ZZUNKNOWN"))
    assert values["components_without_reference"] == 1
    assert values["angle_count"] == values["missing_reference_count"] == 1
    assert values["measured_angle_count"] == 0


def test_real_wwpdb_ideal_reference_and_degree_measurement():
    pytest.importorskip("atomworks")
    ref = screen._reference("ALA")
    assert ref is not None
    angle = ref.angles[("C", "CA", "N")]
    assert angle is not None and 90 < angle < 140
    values = screen.measure(_cif(_ATOMS, _BONDS))
    assert values["measured_angle_count"] == 1
    assert math.isclose(values["mean_absolute_deviation_deg"], abs(angle - 90))


def test_candidate_scope_and_unmeasured_rows_have_attested_coverage(tmp_path, ideal):
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    raw = _cif(_ATOMS, _BONDS)
    (folder / "binder_0_generated.cif").write_bytes(raw)
    (folder / "binder_1_generated.cif").write_bytes(_cif(_ATOMS, _BONDS[:1]))
    run = screen.screen_run(tmp_path)
    assert (run["status"], run["attempted"], run["reported"], run["complete"]) == ("partial", 2, 1, 1)
    row, missing = run["samples"]
    assert row["input_sha256"] == hashlib.sha256(raw).hexdigest()
    assert row["status"] == "reported" and missing["status"] == "untested"
    assert missing["missing_connectivity_count"] == 1 and "reference_sha256" in missing
    candidate = screen.screen_run(tmp_path, candidate="binder_0")
    assert candidate["scope"] == "candidate" and candidate["samples"] == [row]


def test_receipt_count_and_degree_reconciliation(ideal):
    valid = screen.measure(_cif(_ATOMS, _BONDS))
    assert screen.validate_measurement(valid)
    assert screen.validate_measurement({**valid, "measured_angle_count": 2}) == {}
    assert screen.validate_measurement({**valid, "mean_absolute_deviation_deg": 2}) == {}
    assert screen.validate_measurement({**valid, "max_absolute_deviation_deg": 181}) == {}


@pytest.fixture
def geostd(monkeypatch, tmp_path, ideal):
    reference = calibration.Restraints(
        {name: data[0] for name, data in ideal.atoms.items()},
        set(ideal.bonds), {("C", "CA", "N"): (110.0, 5.0)}, "a" * 64,
    )
    monkeypatch.setattr(calibration, "_reference_folder", lambda: tmp_path)
    monkeypatch.setattr(calibration, "_read_reference", lambda folder, comp: reference if comp == "ALA" else None)
    return reference


def test_geostd_calibration_is_separate_and_uses_strict_four_sigma(geostd):
    result = screen.measure(_cif(_ATOMS, _BONDS, polymer="polypeptide(L)"))
    angle = result["calibrated"]
    assert result["mean_absolute_deviation_deg"] == 0
    assert angle["method"] == calibration.CALIBRATION_METHOD
    assert angle["status"] == "reported" and angle["angle_count"] == angle["measured_angle_count"] == 1
    assert angle["max_absolute_z"] == angle["rms_z"] == 4.0 and angle["outlier_count"] == 0
    assert screen.validate_calibration(angle) == angle
    assert angle["threshold_provenance"]["outlier_abs_z_max"]["kind"] == "recommended"
    assert angle["threshold_provenance"]["outlier_count_max"]["kind"] == "convention"
    geostd.angles[("C", "CA", "N")] = (115.0, 5.0)
    outlier = screen.measure(_cif(_ATOMS, _BONDS, polymer="polypeptide(L)"))["calibrated"]
    assert outlier["max_absolute_z"] == 5.0 and outlier["outlier_count"] == 1
    assert outlier["outlier_details_omitted"] == 0
    assert outlier["outlier_details"] == [{
        "chain": "A", "residue": "1", "insertion_code": "", "comp_id": "ALA", "atoms": ["C", "CA", "N"],
        "observed_deg": 90.0, "reference_deg": 115.0, "esd_deg": 5.0, "z": -5.0,
    }]
    assert screen.validate_calibration(outlier) == outlier
    previous = {k: v for k, v in outlier.items() if k not in {"outlier_details", "outlier_details_omitted"}}
    assert screen.validate_calibration(previous) == previous
    wrong_z = {**outlier["outlier_details"][0], "z": 5.0}
    assert screen.validate_calibration({**outlier, "outlier_details": [wrong_z]}) == {}
    assert screen.validate_calibration({**outlier, "outlier_details_omitted": 1}) == {}
    assert screen.validate_calibration({**outlier, "outlier_count": 0}) == {}
    assert screen.validate_calibration({**outlier, "threshold_sigma": 5.0}) == {}
    assert screen.validate_calibration({**outlier, "max_absolute_z": 10**250}) == {}
    assert screen.validate_calibration({**outlier, "rms_z": 10**900}) == {}
    assert screen.validate_measurement({**result, "max_absolute_deviation_deg": 10**900}) == {}
    assert screen.validate_calibration({**outlier, "status": []}) == {}
    assert screen.validate_calibration({**outlier, "status": "untested", "blocker": []}) == {}


def test_geostd_calibration_uses_coverage_not_imputed_geometry(geostd):
    raw = _cif(_ATOMS, _BONDS[:1], polymer="polypeptide(L)")
    missing = screen.measure(raw)["calibrated"]
    assert missing["status"] == "untested" and missing["missing_connectivity_count"] == 1
    assert missing["measured_angle_count"] == 0 and "rms_z" not in missing
    assert screen.validate_calibration(missing) == missing
    absent = screen.measure(_cif(_ATOMS[:2], _BONDS, polymer="polypeptide(L)"))["calibrated"]
    assert absent["unmeasurable_count"] == 1 and absent["status"] == "untested"
    changed = screen.measure(_cif(_ATOMS, [("N", "CA", "DOUB"), _BONDS[1]], polymer="polypeptide(L)"))["calibrated"]
    assert changed["missing_reference_count"] == 1 and changed["status"] == "untested"
    unsupported = screen.measure(_cif(_ATOMS, _BONDS, polymer="polypeptide(D)"))["calibrated"]
    assert unsupported["status"] == "untested" and "rms_z" not in unsupported


def test_geostd_missing_table_is_distinct_from_ccd_failure(monkeypatch, tmp_path, ideal):
    monkeypatch.setattr(calibration, "_reference_folder", lambda: tmp_path)
    raw = screen.measure(_cif(_ATOMS, _BONDS, polymer="polypeptide(L)"))
    assert raw["mean_absolute_deviation_deg"] == 0
    assert raw["calibrated"]["blocker"] == "bond_angle_calibration_reference_unavailable"
    assert screen.validate_calibration(raw["calibrated"]) == raw["calibrated"]


def test_real_pinned_geostd_reference_has_actual_mean_and_esd(tmp_path):
    folder = calibration._reference_folder()
    if folder is None:
        pytest.skip("Pinned local CCTBX geostd reference is unavailable")
    actual = calibration._read_reference(folder, "ALA")
    assert actual is not None
    assert actual.angles[("C", "CA", "N")] == (111.0, 2.8)
    assert len(actual.sha256) == 64
    assert all(calibration._read_reference(folder, key) for key in calibration._STANDARD)
    assert calibration.pinned_reference_digest({"ALA"}) == calibration._reference_digest({"ALA": actual.sha256})
    assert not calibration.pinned_reference_digest(set())
    assert not calibration.pinned_reference_digest({"ALA", "UNK"})
    path = tmp_path / "a" / "data_ALA.cif"
    path.parent.mkdir()
    path.write_bytes((folder / "a" / path.name).read_bytes() + b"\n# altered table\n")
    assert calibration._read_reference(tmp_path, "ALA") is None


def test_calibrated_outlier_details_are_bounded_and_reconcile(geostd, ideal):
    geostd.angles[("C", "CA", "N")] = (115.0, 5.0)
    sites, components = {}, {}
    outliers = calibration.MAX_OUTLIER_DETAILS + 5
    for seq in range(outliers):
        key = ("A", str(seq), "", "ALA")
        components[key] = {}
        for name, (element, coords) in ideal.atoms.items():
            index = len(sites)
            sites[index] = screen.Site(key, name, element, coords)
            components[key][name] = index
    values = calibration.measure_calibration(sites, components, {"ALA": ideal.bonds}, set(components), {"ALA": ideal})
    assert values["outlier_count"] == outliers
    assert len(values["outlier_details"]) == calibration.MAX_OUTLIER_DETAILS
    assert values["outlier_details_omitted"] == 5
    assert calibration.validate_calibration(values) == values
    duplicated = values["outlier_details"][:]
    duplicated[-1] = duplicated[0]
    assert calibration.validate_calibration({**values, "outlier_details": duplicated}) == {}
