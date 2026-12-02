import csv
import gzip
import json
from pathlib import Path

import pytest

from rfproteina.disease import catalogue_reference as screens


def _manifest(directory, key, **fields):
    data = {"candidate_id": "sample", **fields}
    (directory / f"{key}.json").write_text(json.dumps(data), encoding="utf-8")
    return data


def _run(directory, key):
    return next(screen for screen in screens.SCREENS if screen.key == key).run(directory, "sample")


def _dssp_row(index, chain, ss, aa="A"):
    return f"{index:5d}{index:5d} {chain} {aa}  {ss}            0   0    7 "


def test_dssp_native_table_chain_breaks_and_unassigned():
    output = "\n".join(
        [
            "  #  RESIDUE AA STRUCTURE BP1 BP2",
            _dssp_row(1, "A", "H"),
            _dssp_row(2, "A", " "),
            _dssp_row(3, " ", " ", "!"),
            _dssp_row(4, "B", "P"),
        ]
    )
    result = screens._dssp_counts(output)
    assert result["residue_count"] == 3
    assert result["chain_assignment_counts"] == {"A": {"H": 1, "unassigned": 1}, "B": {"P": 1}}
    with pytest.raises(screens.InputError, match="duplicate"):
        screens._dssp_counts(output + "\n" + _dssp_row(1, "A", "E"))


def test_dssp_candidate_binding_and_bounded_decompression(tmp_path, monkeypatch):
    import zstandard

    samples = tmp_path / "inference_samples"
    samples.mkdir()
    for name in ("sample", "other"):
        (samples / f"{name}_generated.cif.zst").write_bytes(zstandard.compress(b"data_demo\n"))
    _manifest(tmp_path, "dssp4", structure="inference_samples/other_generated.cif.zst")
    assert "nominated generated candidate" in _run(tmp_path, "dssp4")["blocker"]
    _manifest(tmp_path, "dssp4", structure="inference_samples/sample_generated.cif.zst")
    paths = []

    def command(binary, *args):
        if args == ("--version",):
            return "mkdssp version 4.2.2"
        path = Path(args[-1])
        paths.append(path)
        assert path.suffix == ".cif" and path.read_text(encoding="utf-8") == "data_demo\n"
        return "  #  RESIDUE AA STRUCTURE BP1 BP2\n" + _dssp_row(1, "B", "G")

    monkeypatch.setattr(screens, "_command", command)
    result = _run(tmp_path, "dssp4")
    assert result["status"] == "reported", result
    assert result["assignment_counts"] == {"G": 1}
    assert len(paths) == 1 and not paths[0].exists()
    with gzip.open(tmp_path / "bad.cif.gz", "wb") as f:
        f.write(b"z" * (16 * 1024 * 1024 + 1))
    with pytest.raises(screens.InputError, match="exceeds"), screens._native_structure(tmp_path / "bad.cif.gz"):
        pytest.fail("Expanded an oversized CIF")


_ALIGNMENT = (
    "#PDBchain1\tPDBchain2\tTM1\tTM2\tRMSD\tID1\tID2\tIDali\tL1\tL2\tLali\n"
    "query.pdb:A\tref.pdb:B\t0.81\t0.405\t1.75\t1.0\t0.5\t1.0\t20\t40\t18\n"
)


def test_usalign_keeps_reference_coverage_and_chain_identity(tmp_path, monkeypatch):
    for filename, chain, length in (("sample.pdb", "A", 20), ("ref.pdb", "B", 40)):
        lines = [
            f"ATOM  {i:5d}  CA  ALA {chain}{i:4d}    {float(i):8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 20.00           C"
            for i in range(1, length + 1)
        ]
        (tmp_path / filename).write_text("\n".join(lines), encoding="ascii")
    _manifest(
        tmp_path,
        "usalign",
        structure="sample.pdb",
        reference="ref.pdb",
        reference_id="control",
        query_chain="A",
        reference_chain="B",
    )
    monkeypatch.setattr(screens, "_command", lambda *_: _ALIGNMENT)
    result = _run(tmp_path, "usalign")
    assert result["status"] == "reported", result
    assert (result["query_tm_score"], result["reference_tm_score"]) == (0.81, 0.405)
    assert (result["query_coverage"], result["reference_coverage"]) == (0.9, 0.45)
    with pytest.raises(screens.InputError, match="chain pair"):
        screens._alignment(_ALIGNMENT, "C", "B")
    with pytest.raises(screens.InputError, match="counts"):
        screens._alignment(_ALIGNMENT.replace("\t18\n", "\t21\n"), "A", "B")


def test_usalign_rejects_nonfinite_generated_coordinates_before_native_execution():
    path = Path(__file__).parent / "data" / "1a1e.cif"
    with pytest.raises(screens.InputError, match="finite alpha-carbon"):
        screens._check_alignment_coordinates(path, "A")


def _pk_csv(directory, rows, extra=()):
    with (directory / "pk.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("Analyte", "Subject", "start", "end", "PPTESTCD", "PPORRES", "PPORRESU", "exclude", *extra))
        writer.writerows(rows)


def test_pknca_reads_native_values_and_exclusions_for_the_candidate(tmp_path):
    _manifest(tmp_path, "pknca", results="pk.csv", analyte="compound", pknca_version="0.12.1", time_unit="hr")
    rows = [
        ["compound", "S01", 0, "+Inf", "auclast", 5, "hr*ng/mL", "NA", "sample"],
        ["compound", "S01", 0, "Inf", "cmax", 2, "ng/mL", "", "sample"],
        ["compound", "S01", 0, "Inf", "tmax", "NA", "hr", "protocol exclusion", "sample"],
        ["compound", "S01", 0, "Inf", "cmax", 99, "ng/mL", "", "other"],
    ]
    _pk_csv(tmp_path, rows, ("candidate_id",))
    result = _run(tmp_path, "pknca")
    assert result["status"] == "partial", result
    assert result["excluded_count"] == 1 and result["records"][0]["end"] == "Inf"
    assert [(row["value"], row["unit"]) for row in result["records"] if "value" in row] == [
        (5, "hr*ng/mL"),
        (2, "ng/mL"),
    ]
    _pk_csv(tmp_path, [r[:-1] for r in rows])
    assert _run(tmp_path, "pknca")["status"] == "untested"


def test_pknca_requires_units_and_unambiguous_subject_intervals(tmp_path):
    _manifest(tmp_path, "pknca", results="pk.csv", analyte="sample", pknca_version="0.12.1", time_unit="hr")
    row = ["sample", "S01", 0, 6, "cmax", 2, "ng/mL", ""]
    _pk_csv(tmp_path, [row, row])
    assert "Ambiguous" in _run(tmp_path, "pknca")["blocker"]
    row[6] = "NA"
    _pk_csv(tmp_path, [row])
    assert "unit" in _run(tmp_path, "pknca")["blocker"]


def _dose_data(tmp_path, **changes):
    _manifest(tmp_path, "pybmds", dataset="assay.json")
    data = {
        "name": "Measured event incidence",
        "dose_units": "ppm",
        "candidate_id": "sample",
        "ns": [20] * 5,
        "doses": [0, 25, 75, 125, 200],
        "incidences": [0, 1, 7, 15, 19],
        **changes,
    }
    (tmp_path / "assay.json").write_text(json.dumps(data), encoding="utf-8")


@pytest.mark.parametrize(
    "change",
    [
        {"incidences": [0] * 5},
        {"incidences": [5] * 5},
        {"incidences": [0, 7, 21, 8, 13]},
        {"candidate_id": "foreign"},
        {"dose_units": ""},
        {"doses": [0, 25, 25, 125, 200]},
    ],
)
def test_pybmds_withholds_invalid_or_uninformative_datasets(tmp_path, change):
    _dose_data(tmp_path, **change)
    assert _run(tmp_path, "pybmds")["status"] == "untested"


def test_pybmds_native_published_dichotomous_example(tmp_path):
    pytest.importorskip("pybmds")
    _dose_data(tmp_path)
    result = _run(tmp_path, "pybmds")
    assert result["status"] == "reported", result
    assert result["bmd"] == pytest.approx(44.884135, rel=0.001)
    assert result["bmdl"] == pytest.approx(32.588454, rel=0.001)
    assert result["bmdu"] == pytest.approx(59.199959, rel=0.001)
    assert result["dose_unit"] == "ppm" and result["one_sided_confidence"] == 0.95
