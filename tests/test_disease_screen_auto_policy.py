"""Picker routing checks. Synthetic file fixtures here are never scientific evidence."""

import hashlib
import json
import sqlite3
from contextlib import closing, nullcontext
from types import SimpleNamespace

import pytest

from rfproteina.disease import (
    catalogue_chemistry,
    catalogue_methods,
    catalogue_reference,
    screen_criteria,
    screen_inventory,
    screen_selection,
    tox21_interference,
)


def _plan(directory, key, *, example=None, installed=True, kind="ligand"):
    choice, = screen_selection.plan(directory, kind, example=example, available={key: installed})
    return choice


def _candidate(directory, name="sample"):
    folder = directory / "inference_samples"
    folder.mkdir(exist_ok=True)
    path = folder / f"{name}_generated.cif"
    path.write_text("data_fixture\n")
    return path.relative_to(directory).as_posix()


def _observation(name="sample", **changes):
    return {"candidate_id": name, "endpoint": "reading", "unit": "score", "value": 0, **changes}


def _attach(directory, key, rows):
    (directory / screen_inventory.ATTACHMENT).write_text(json.dumps({key: rows}))


def _manifest(directory, key, **settings):
    (directory / f"{key}.json").write_text(json.dumps({"candidate_id": "sample", **settings}))


@pytest.mark.parametrize("key", sorted(screen_criteria.RECORDED_REVIEWS))
def test_review_needs_a_saved_value_and_its_producer(tmp_path, key):
    kind = "protein" if screen_inventory.BY_KEY[key].kind == "polymer" else "ligand"
    _candidate(tmp_path)
    assert not _plan(tmp_path, key, kind=kind).recommended
    _attach(tmp_path, key, [_observation()])
    ready = _plan(tmp_path, key, kind=kind)
    assert ready.method.operation == "recorded_evidence" and ready.recommended
    assert "1 saved observation" in ready.reason
    offline = _plan(tmp_path, key, installed=False, kind=kind)
    assert offline.installed and offline.applicable and not offline.recommended
    assert offline.producer_installed is False
    assert screen_selection.select([offline], "explicit", [key]) == (key,)
    assert not screen_selection._with_installation(ready, False).recommended


def test_scalar_dockq_review_remains_manual_with_producer(tmp_path):
    _candidate(tmp_path)
    _attach(tmp_path, "dockq", [_observation(endpoint="DockQ")])
    choice = _plan(tmp_path, "dockq", kind="protein")
    assert choice.applicable and not choice.recommended


def test_recommended_execution_rechecks_the_actual_installation(tmp_path, monkeypatch):
    _candidate(tmp_path)
    _attach(tmp_path, "lddt", [_observation()])
    method = _plan(tmp_path, "lddt").method
    monkeypatch.setattr(screen_selection, "METHODS", (method,))
    for installed in (True, False):
        monkeypatch.setattr(screen_selection, "installations", lambda keys, state=installed: dict.fromkeys(keys, state))
        choices, selected = screen_selection.execution_plan(tmp_path, "ligand", "recommended", ())
        assert selected == (("lddt",) if installed else ())
        assert choices[0].recommended == _plan(tmp_path, "lddt", installed=installed).recommended


@pytest.mark.parametrize("extra", [
    [_observation(value=1)],
    [_observation(endpoint="Reading", unit="fraction")],
    [_observation(endpoint="extra", value=True)],
    [_observation(endpoint="extra", value="NaN")],
    [_observation(endpoint="extra", unit="")],
    [_observation("other")],
    [None],
    [_observation(endpoint=f"series_{i}") for i in range(512)],
], ids=["duplicate", "conflicting-scale", "boolean", "nan", "missing-unit", "foreign", "bad-row", "omitted"])
def test_mixed_coverage_is_reviewable_only_by_explicit_selection(tmp_path, extra):
    _candidate(tmp_path)
    _attach(tmp_path, "lddt", [_observation(), *extra])
    choice = _plan(tmp_path, "lddt")
    assert choice.applicable and not choice.recommended


def test_review_uses_selected_scope_and_rejects_mixed_sources(tmp_path):
    _attach(tmp_path, "ca_rmsd", [_observation()])
    assert not _plan(tmp_path, "ca_rmsd", kind="protein").recommended
    _candidate(tmp_path)
    _candidate(tmp_path, "other")
    assert not _plan(tmp_path, "ca_rmsd", kind="protein").recommended
    assert _plan(tmp_path, "ca_rmsd", kind="protein", example="sample").recommended
    _attach(tmp_path, "ca_rmsd", [_observation(), _observation("other", unit="different")])
    assert not _plan(tmp_path, "ca_rmsd", kind="protein").recommended
    _attach(tmp_path, "ca_rmsd", [_observation(), _observation("other")])
    assert _plan(tmp_path, "ca_rmsd", kind="protein").recommended
    (tmp_path / "screen.json").write_text('{"samples":[{"example_id":"sample","ca_rmsd":0.0}]}')
    assert not _plan(tmp_path, "ca_rmsd", kind="protein", example="sample").recommended
    (tmp_path / screen_inventory.ATTACHMENT).unlink()
    assert _plan(tmp_path, "ca_rmsd", kind="protein", example="sample").recommended


@pytest.mark.parametrize("key", ["bindingdb_fingerprint", "gtopdb", "bindingdb_forest"])
def test_retired_lookup_cannot_be_selected_with_saved_or_fresh_inputs(tmp_path, key):
    _candidate(tmp_path)
    _attach(tmp_path, key, [_observation()])
    assert key not in screen_criteria.RECORDED_REVIEWS
    assert screen_selection.plan(tmp_path, "ligand", available={key: True}) == ()
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    assert screen_selection.plan(tmp_path, "ligand", available={key: True}) == ()
    assert _plan(tmp_path, "bindingdb_exact").method.key == "bindingdb_exact"
    with pytest.raises(ValueError, match=f"Retired screening methods.*{key}"):
        screen_selection.execution_plan(tmp_path, "ligand", "explicit", [key])


@pytest.mark.parametrize("key", ["bindingdb_chemprop", "bayesherg"])
def test_fresh_operation_never_inherits_review_eligibility(tmp_path, key):
    pytest.importorskip("rdkit")
    _candidate(tmp_path)
    _attach(tmp_path, key, [_observation()])
    assert _plan(tmp_path, key).recommended
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    choice = _plan(tmp_path, key)
    assert choice.method.operation != "recorded_evidence" and not choice.recommended


def test_retired_pmx_work_files_and_stored_values_cannot_reactivate_the_reader(tmp_path):
    _candidate(tmp_path)
    _attach(tmp_path, "pmx", [_observation()])
    assert "pmx" not in screen_criteria.RECORDED_REVIEWS
    assert screen_selection.plan(tmp_path, "ligand", available={"pmx": True}) == ()
    for name in ("report.txt", "a.dat", "b.dat"):
        (tmp_path / name).write_text("test\n")
    _manifest(tmp_path, "pmx_inputs", report="report.txt", forward="a.dat", reverse="b.dat")
    assert screen_selection.plan(tmp_path, "ligand", available={"pmx": True}) == ()
    with pytest.raises(ValueError, match="Retired screening methods.*pmx"):
        screen_selection.execution_plan(tmp_path, "ligand", "explicit", ["pmx"])
    _attach(tmp_path, "alchemlyb", [_observation()])
    row = _plan(tmp_path, "alchemlyb")
    assert row.applicable and row.recommended and row.method.operation == "recorded_evidence"


def test_prepared_native_results_check_actual_candidate_rows_and_exclusions(tmp_path):
    _candidate(tmp_path)
    _manifest(tmp_path, "pknca", results="source.csv", analyte="sample", time_unit="h", pknca_version="0.12.1")
    source = tmp_path / "source.csv"
    header = "Analyte,Subject,start,end,PPTESTCD,PPORRES,PPORRESU\n"
    row = "sample,id,0,8,cmax,0,ng/mL\n"
    for invalid in ("other,id,0,8,cmax,0,ng/mL\n", row + row, row.replace(",0,ng", ",NA,ng")):
        source.write_text(header + invalid)
        assert not _plan(tmp_path, "pknca").recommended
    source.write_text(header + row)
    assert _plan(tmp_path, "pknca").recommended
    assert not _plan(tmp_path, "pknca", installed=False).recommended
    _candidate(tmp_path, "other")
    assert not _plan(tmp_path, "pknca").recommended
    assert _plan(tmp_path, "pknca", example="sample").recommended
    assert not _plan(tmp_path, "pknca", example="other").applicable
    assert not (tmp_path / "screen_picker_history").exists()


@pytest.mark.parametrize(("key", "settings", "data"), [
    ("tcplfit2", {"result_file": "source.tsv", "assay_id": "one", "concentration_unit": "uM"},
     "name\tassay\tfit_method\tcutoff\tn_gt_cutoff\thitcall\tac50\tconc\tresp\trmse\ttop_over_cutoff\terrfun\n"
     "sample\tone\tcnst\t1\t0\t0\tNA\t1|2\t0|0\t0\t0\tdt4\n"),
    ("copairs", {"profiles_file": "source.tsv", "condition_id": "c", "feature_columns": ["x", "y"]},
     "candidate_id\tcondition_id\tplate_id\twell_id\tx\ty\n"
     "sample\tc\tA\t1\t1\t0\nsample\tc\tB\t1\t1\t0\nother\tc\tA\t2\t0\t1\nother\tc\tB\t2\t0\t1\n"),
    ("thunor", {"counts_file": "source.tsv", "plate_id": "x", "cell_line": "line", "concentration_molar": 1},
     "upid\twell\tcell.line\tdrug1\tdrug1.conc\tdrug1.units\ttime\tcell.count\n"
     "x\tA1\tline\tsample\t1\tM\t0\t1\nx\tA1\tline\tsample\t1\tM\t2\t2\n"
     "x\tB1\tline\tcontrol\t0\tM\t0\t1\nx\tB1\tline\tcontrol\t0\tM\t2\t2\n"),
    ("pybmds", {"dataset": "source.tsv"},
     '{"candidate_id":"sample","name":"event","dose_units":"unit","doses":[0,1,2],"ns":[2,2,2],"incidences":[0,0,1]}'),
])
def test_prepared_tables_require_the_named_candidate_without_invoking_models(tmp_path, monkeypatch, key, settings, data):
    _candidate(tmp_path)
    _manifest(tmp_path, key, **settings)
    provider = catalogue_methods.BY_KEY[key]
    if provider.operation == "compute":
        monkeypatch.setattr(type(provider), "run", lambda *a: pytest.fail("planning invoked a screen"))
    source = tmp_path / "source.tsv"
    source.write_text(data)
    assert _plan(tmp_path, key).recommended
    if key == "copairs":
        source.write_text(data.rsplit("other", 1)[0])
        assert not _plan(tmp_path, key).recommended
    source.write_text(data.replace("sample", "unrelated"))
    assert not _plan(tmp_path, key).recommended


def test_chemical_readers_check_the_original_data_and_named_graph(tmp_path, monkeypatch):
    chem = pytest.importorskip("rdkit.Chem")
    table = tmp_path / "ligand_candidates.tsv"
    table.write_text("candidate_id\tsmiles\nsample\tCCO\n")
    mol = tmp_path / "drawing.mol"
    mol.write_text(chem.MolToMolBlock(chem.MolFromSmiles("CCO")))
    _manifest(tmp_path, "chembl_structure_check", mol_file=mol.name)
    assert _plan(tmp_path, "chembl_structure_check").recommended
    mol.write_text(chem.MolToMolBlock(chem.MolFromSmiles("CO")))
    assert not _plan(tmp_path, "chembl_structure_check").recommended
    dataset = tmp_path / "data.csv"
    dataset.write_text(f"Internal ID,SMILES,{catalogue_chemistry._BIOGEN_FIELD}\nMol1,CCO,0\n")
    monkeypatch.setattr(catalogue_chemistry, "_BIOGEN_SHA256", hashlib.sha256(dataset.read_bytes()).hexdigest())
    _manifest(tmp_path, "biogen_solubility", dataset_file=dataset.name, compound_id="Mol1")
    assert _plan(tmp_path, "biogen_solubility").recommended
    dataset.write_text("invalid\n")
    assert not _plan(tmp_path, "biogen_solubility").recommended
    summary = tmp_path / "source.tsv"
    summary.write_text("identifier\tmz\trt\tadduct\testimated_fdr\t" + "\t".join(catalogue_chemistry._RANKS)
                       + "\nsample\t47\tNA\t[M+H]+\tNA\tC2H6O\t\t\t\t\n")
    _manifest(tmp_path, "msbuddy", summary_file=summary.name, msbuddy_version="1.4.1")
    assert _plan(tmp_path, "msbuddy").recommended
    summary.write_text(summary.read_text().replace("sample", "other"))
    assert not _plan(tmp_path, "msbuddy").recommended


def test_tox21_requires_an_exact_reference_with_an_observation(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample\tCCO\n")
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("CREATE TABLE samples (sid,structure_key); CREATE TABLE observations (sid);"
                         "INSERT INTO samples VALUES (1,'CCO'),(2,'CO'); INSERT INTO observations VALUES (2);")
        def verified_reference(*, for_lookup):
            assert for_lookup
            return nullcontext(db)

        monkeypatch.setattr(tox21_interference, "_reference", verified_reference)
        assert not _plan(tmp_path, "tox21_interference").recommended
        db.execute("INSERT INTO observations VALUES (1)")
        assert _plan(tmp_path, "tox21_interference").recommended


def test_coordinate_checks_keep_the_native_tools_out_of_planning(tmp_path, monkeypatch):
    import numpy as np

    sample = _candidate(tmp_path)
    (tmp_path / "ref.cif").write_text("data_reference\n")
    _manifest(tmp_path, "dssp4", structure=sample)
    _manifest(tmp_path, "usalign", structure=sample, reference="ref.cif", reference_id="ref",
              query_chain="A", reference_chain="A")
    atoms = SimpleNamespace(chain_id=np.array(["A"] * 3), atom_name=np.array(["CA"] * 3),
                            coord=np.zeros((3, 3)), hetero=np.zeros(3, dtype=bool))
    monkeypatch.setattr(catalogue_reference, "_structure_atoms", lambda *args: atoms)
    monkeypatch.setattr(catalogue_reference, "_command", lambda *args: pytest.fail("started a native program"))
    for key in ("dssp4", "usalign"):
        atoms.coord[0, 0] = 0
        assert _plan(tmp_path, key, kind="protein").recommended
        atoms.coord[0, 0] = np.nan
        assert not _plan(tmp_path, key, kind="protein").recommended
