"""Regression controls for the file formats and identities used by the chemistry screens."""

import csv
import hashlib

import pytest

from rfproteina.disease import catalogue_chemistry as chemistry
from rfproteina.disease.catalogue_screen import InputError

Chem = pytest.importorskip("rdkit.Chem")
SCREENS = {screen.key: screen for screen in chemistry.SCREENS}


def nominate(directory, smiles):
    (directory / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\nsample\t{smiles}\n", encoding="utf8")


def test_chembl_checks_original_coordinates_and_refuses_swapped_structure(tmp_path):
    pytest.importorskip("chembl_structure_pipeline")
    from rdkit.Chem import rdDepictor

    nominate(tmp_path, "CCO")
    mol = Chem.MolFromSmiles("OCC")
    rdDepictor.Compute2DCoords(mol)
    path = tmp_path / "original.mol"
    settings = {"candidate_id": "sample", "mol_file": path.name}
    run = SCREENS["chembl_structure_check"].measure
    path.write_text(Chem.MolToMolBlock(mol), encoding="utf8")
    assert run(tmp_path, settings)["issues"] == []
    for atom in range(mol.GetNumAtoms()):
        mol.GetConformer().SetAtomPosition(atom, (0, 0, 0))
    path.write_text(Chem.MolToMolBlock(mol), encoding="utf8")
    finding = run(tmp_path, settings)
    assert finding["highest_penalty"] > 0
    assert finding["issue_count"] == len(finding["issues"])
    nominate(tmp_path, "CCN")
    with pytest.raises(InputError, match="could not be matched"):
        run(tmp_path, settings)


def biogen_fixture(tmp_path, monkeypatch, measured="<0.2"):
    # Small format fixture only. Production accepts only the exact full release.
    path = tmp_path / "release.csv"
    with path.open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("Internal ID", "SMILES", chemistry._BIOGEN_FIELD))
        writer.writerow(("Mol1", "C[C@@H](O)C(=O)O", measured))
    monkeypatch.setattr(chemistry, "_BIOGEN_SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    nominate(tmp_path, "C[C@@H](O)C(=O)O")
    return {"dataset_file": path.name, "compound_id": "Mol1", "candidate_id": "sample"}


def test_biogen_preserves_censoring_and_rejects_enantiomer(tmp_path, monkeypatch):
    settings = biogen_fixture(tmp_path, monkeypatch)
    run = SCREENS["biogen_solubility"].measure
    report = run(tmp_path, settings)
    assert (report["log10_solubility"], report["relation"], report["unit"], report["solubility_ph"]) == (
        0.2, "<", "log10(ug/mL)", 6.8,
    )
    nominate(tmp_path, "C[C@H](O)C(=O)O")
    with pytest.raises(InputError, match="stereochemistry"):
        run(tmp_path, settings)
    (tmp_path / "release.csv").write_text("altered", encoding="utf8")
    with pytest.raises(InputError, match="unmodified"):
        run(tmp_path, settings)


def test_biogen_missing_or_unknown_measurement(tmp_path, monkeypatch):
    settings = biogen_fixture(tmp_path, monkeypatch, "")
    run = SCREENS["biogen_solubility"].measure
    with pytest.raises(InputError, match="did not report"):
        run(tmp_path, settings)
    with pytest.raises(InputError, match="absent"):
        run(tmp_path, {**settings, "compound_id": "Mol2"})


def msbuddy_fixture(tmp_path, *, identifier="sample", formulas=("C2H6O", "", "", "", ""), fdr="NA", copies=1):
    # Native writer order from msbuddy/export.py::write_batch_results_cmd.
    path = tmp_path / "msbuddy_result_summary.tsv"
    with path.open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("identifier", "mz", "rt", "adduct", "formula_rank_1", "estimated_fdr",
                         "formula_rank_2", "formula_rank_3", "formula_rank_4", "formula_rank_5"))
        for _ in range(copies):
            writer.writerow((identifier, 47.0491, "NA", "[M+H]+", formulas[0], fdr, *formulas[1:]))
    nominate(tmp_path, "CCO")
    return {"candidate_id": "sample", "summary_file": path.name, "msbuddy_version": "1.4.1"}


def test_msbuddy_reads_native_rank_and_preserves_disagreement(tmp_path):
    settings = msbuddy_fixture(tmp_path, fdr="0.019")
    run = SCREENS["msbuddy"].measure
    report = run(tmp_path, settings)
    assert (report["nominated_formula_rank"], report["top_formula_estimated_fdr"], report["ranked_formulas"]) == (
        1, 0.019, ["C2H6O"],
    )
    nominate(tmp_path, "CCN")
    assert run(tmp_path, settings)["nominated_formula_rank"] is None
    nominate(tmp_path, "CC[18OH]")
    with pytest.raises(InputError, match="isotope"):
        run(tmp_path, settings)


def test_msbuddy_native_public_spectrum_control(tmp_path):
    # msbuddy 1.4.1 with its v1.4.0 scorer, using CCMSLIB00000579365 in the
    # upstream demo/input_file.mgf. The CLI summary has one FDR for rank 1.
    name = "CCMSLIB00000579365"
    (tmp_path / "ligand_candidates.tsv").write_text(
        f"candidate_id\tsmiles\n{name}\tOc1ccc(cc1)S(=O)(=O)c1ccc(O)cc1\n", encoding="utf8",
    )
    (tmp_path / "msbuddy_result_summary.tsv").write_text(
        "identifier\tmz\trt\tadduct\tformula_rank_1\testimated_fdr\tformula_rank_2\t"
        "formula_rank_3\tformula_rank_4\tformula_rank_5\n"
        f"{name}\t249.023\tNA\t[M-H]-\tC12H10O4S\t0.010400276214755477\tC9H11FO5S\t"
        "C5H10N6O2S2\tC7H11ClN4O2S\tC12H8ClFN2O\n", encoding="utf8",
    )
    result = SCREENS["msbuddy"].measure(tmp_path, {
        "candidate_id": name, "summary_file": "msbuddy_result_summary.tsv", "msbuddy_version": "1.4.1",
    })
    assert (result["nominated_formula"], result["nominated_formula_rank"], len(result["ranked_formulas"])) == (
        "C12H10O4S", 1, 5,
    )


@pytest.mark.parametrize(("options", "reason"), [
    ({"identifier": "elsewhere"}, "absent"), ({"copies": 2}, "more than once"),
    ({"formulas": ("", "", "", "", "")}, "did not assign"),
    ({"formulas": ("C2H6O", "", "CH4", "", "")}, "consecutive"),
    ({"formulas": ("C2H6O", "C2OH6", "", "", "")}, "distinct"),
    ({"fdr": "1.1"}, "between"), ({"fdr": "nan"}, "finite"),
])
def test_msbuddy_rejects_unattributable_or_inconsistent_rows(tmp_path, options, reason):
    settings = msbuddy_fixture(tmp_path, **options)
    with pytest.raises(InputError, match=reason):
        SCREENS["msbuddy"].measure(tmp_path, settings)


def test_chemistry_requires_unique_run_nominations(tmp_path):
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\nsample\tCCC\n", encoding="utf8")
    for screen in SCREENS.values():
        with pytest.raises(InputError, match="one named SMILES"):
            screen.validate(tmp_path, {"candidate_id": "sample"})
