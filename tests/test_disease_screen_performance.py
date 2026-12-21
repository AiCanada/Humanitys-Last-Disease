"""Scientific evidence shown during selection and persisted with the decision."""

import csv
from importlib import metadata
from urllib.parse import urlsplit

import jsonschema
import pytest

from rfproteina.disease import screen_performance, screen_retirement, screen_selection
from tests.helpers.disease import load_mcp_server


def test_every_registered_method_explains_its_evidence_and_experimental_use():
    assert set(screen_selection.METHOD_IDS) == set(screen_performance._METHODS) - screen_retirement.RETIRED_METHOD_IDS
    for method in screen_selection.METHODS:
        choice = screen_selection.Choice(method, True, True, False, "Manual selection")
        evidence = choice.as_record()["performance"]
        assert evidence == choice.performance
        assert evidence["basis"].strip() and evidence["basis"] not in {evidence["status"], "Unspecified evidence basis"}
        assert evidence["summary"] and evidence["interpretation"] and evidence["summary"] != evidence["interpretation"]
        if evidence["status"] == "published_benchmark":
            assert urlsplit(evidence["source"]).scheme == "https"
        evidence["summary"] = "client edit"
        assert choice.performance["summary"] != "client edit"


def _evidence(method):
    return screen_selection.Choice(method, True, True, False, "Manual selection").as_record()["performance"]


def test_no_two_methods_share_any_line_of_their_evidence_record():
    """A reader who cannot tell which screen produced a number cannot weigh either one."""
    shared = {}
    for name in ("basis", "summary", "interpretation", "significance"):
        index: dict[str, list[str]] = {}
        for method in screen_selection.METHODS:
            index.setdefault(_evidence(method)[name], []).append(method.key)
        pooled = [keys for keys in index.values() if len(keys) > 1]
        if pooled:
            shared[name] = pooled
    assert shared == {}


def test_each_record_states_the_stake_of_its_own_endpoint():
    """The panel's "Why this matters" line is what tells a reader whether to care at all."""
    for method in screen_selection.METHODS:
        evidence = _evidence(method)
        assert evidence["significance"].strip(), f"{method.key} explains no stake"
        assert evidence["significance"] != evidence["interpretation"], method.key
        assert len(evidence["significance"]) <= 320, f"{method.key} is too long to read at a glance"


# Statistics belong in the performance line. These are the tokens a reader outside the field
# cannot expand, so finding one here means the plain-language line was not written plainly.
SHORTHAND = (
    "AUROC", "ROC AUC", "AUPRC", "RMSE", "R²", "R^2", "log10", "Spearman", "Pearson",
    "pLDDT", "ipTM", "ipAE", "scRMSD", "±", "Å", "≥", "≤", "µ",
)


def test_the_reader_facing_lines_avoid_shorthand_they_cannot_expand():
    offenders = {}
    for method in screen_selection.METHODS:
        evidence = _evidence(method)
        for name in ("interpretation", "significance"):
            found = [token for token in SHORTHAND if token in evidence[name]]
            if found:
                offenders[f"{method.key}.{name}"] = found
    assert offenders == {}


def test_fallback_for_a_new_method_and_attribution_of_saved_benchmarks():
    fresh = screen_performance.for_method("bayesherg", "compute")
    saved = screen_performance.for_method("bayesherg", "recorded_evidence")
    assert "producer version" in saved["summary"] and saved["summary"].startswith(fresh["summary"])
    assert saved["interpretation"] == fresh["interpretation"]
    assert saved["basis"] == fresh["basis"]
    new = screen_performance.for_method("new_method", "compute")
    assert new["status"] == "not_verified" and "known results" in new["interpretation"]
    legacy = screen_performance.Evidence("source_evidence", "Prior result.", "Consult the original assay.").as_record()
    assert legacy["basis"] == "Unspecified evidence basis"


def test_mcp_requires_an_interpretation_for_each_supported_kind_of_evidence():
    tool = next(t for t in load_mcp_server()._TOOLS if t["name"] == "plan_screening")
    row_schema = tool["outputSchema"]["properties"]["methods"]["items"]
    record = screen_selection.Choice(screen_selection.METHODS[0], True, True, True, "Nominated").as_record()
    for status in ("published_benchmark", "local_benchmark", "reference_dependent", "source_evidence", "not_verified"):
        record["performance"]["status"] = status
        jsonschema.validate(record, row_schema)
    del record["performance"]["interpretation"]
    with pytest.raises(jsonschema.ValidationError, match="interpretation"):
        jsonschema.validate(record, row_schema)


def test_measurement_repeatability_and_model_error_have_distinct_meanings():
    cellprofiler = screen_performance.for_method("cellprofiler", "compute")
    assert cellprofiler["status"] == "reference_dependent"
    assert "isotype or no-primary control" in cellprofiler["summary"]
    assert "specificity needs separate evidence" in cellprofiler["interpretation"]
    caco = screen_performance.for_method("ligand_caco2", "compute")
    assert all(x in caco["summary"] for x in ("0.40", "0.19", "retrained"))
    assert "0.19 for the ratio of reverse to forward passage" in caco["summary"]
    assert "bidirectional" in caco["interpretation"] and "efflux rankings weakly" in caco["interpretation"]
    pka = screen_performance.for_method("qupkake", "compute")
    assert "RMSE" in pka["summary"] and "assay pH" in pka["interpretation"]


def test_benchmarks_distinguish_study_design_and_classifier_direction():
    def info(key):
        return screen_performance.for_method(key, "compute")

    # Both are development-set fits, but a shared basis would hide which model produced which number.
    assert info("protein_sol")["basis"] != info("prodigy_affinity")["basis"]
    assert "Protein-Sol" in info("protein_sol")["basis"] and "PRODIGY" in info("prodigy_affinity")["basis"]
    assert "independent RMSD implementation" in info("spyrmsd")["basis"]
    assert "external macrocycle test of an earlier model" in info("ligand_caco2")["basis"]
    assert "macrocycles" in info("ligand_caco2")["summary"]
    dimorphite = info("dimorphite_dl")
    assert all(x in dimorphite["summary"] for x in ("v1.0", "58.8%", "40.2%", "0.9%", "v2.1.0"))
    assert "population fractions" in dimorphite["interpretation"]
    assert "25 of 30 blockers" in info("bayesherg")["summary"]
    assert "12 of 14 nonblockers" in info("bayesherg")["summary"]
    psr = info("delphi_psr")
    assert "cross-validated" in psr["basis"]
    assert "Higher means cleaner" in psr["interpretation"] and "stickier" in psr["interpretation"]
    assert "not the viscosity model's 0 to 1 range" in psr["interpretation"]
    for key in ("ligand_ames", "ligand_dili"):
        assert "holdout" in info(key)["basis"] and "average precision" in info(key)["summary"]


@pytest.mark.parametrize(("method", "collection_size"), [
    ("ligand_solubility", "9,980"), ("ligand_ames", "7,255"),
    ("ligand_microsomal_clearance", "1,102"), ("ligand_dili", "475"),
])
def test_admet_labels_the_benchmark_version_and_scope_even_without_the_package(method, collection_size):
    summary = screen_performance.for_method(method, "compute")["summary"]
    assert f"ADMET-AI 2.0.1 lists {collection_size}" in summary and "full" in summary
    assert "across test runs" in summary.lower() and "averag" in summary


def test_admet_display_matches_the_installed_release_when_available():
    try:
        dist = metadata.distribution("admet-ai")
    except metadata.PackageNotFoundError:
        pytest.skip("The optional ADMET-AI package is not installed")
    if dist.version != "2.0.1":
        pytest.skip("This comparison applies to the 2.0.1 release")
    with dist.locate_file("admet_ai/resources/data/admet.csv").open(encoding="utf-8", newline="") as handle:
        table = {row["id"]: row for row in csv.DictReader(handle)}
    for key, endpoint, metrics in (
        ("ligand_solubility", "Solubility_AqSolDB", (("R^2", 3), ("MAE", 3))),
        ("ligand_microsomal_clearance", "Clearance_Microsome_AZ", (("R^2", 3), ("MAE", 2))),
        ("ligand_ames", "AMES", (("AUROC", 3), ("AUPRC", 3))),
        ("ligand_dili", "DILI", (("AUROC", 3), ("AUPRC", 3))),
    ):
        evidence = screen_performance.for_method(key, "compute")
        assert evidence["status"] == "published_benchmark" and "v_2.0.1" in evidence["source"]
        for column, decimals in metrics:
            assert f"{float(table[endpoint][column]):.{decimals}f}" in evidence["summary"]


@pytest.mark.parametrize(("key", "status", "scope", "application"), [
    ("badapple2", "source_evidence", "906", "disturb the test"),
    ("fastsolv", "published_benchmark", "before forming the four-model ensemble", "solid form"),
    ("jazzy", "published_benchmark", "9.19 kJ/mol", "gas-to-water"),
    ("crest", "reference_dependent", "quick conformer search", "shapes of this one molecule"),
    ("espsim", "published_benchmark", "charge", "prealigned"),
    ("pdbcheck", "source_evidence", "different chains", "a tight contact requires review"),
    ("bond_angle", "reference_dependent", "CCTBX geostd angle restraints", "requires zero such outliers with complete"),
])
def test_new_screens_keep_benchmark_scope_and_experimental_application(key, status, scope, application):
    method = next(method for method in screen_selection.METHODS if method.key == key)
    for installed in (False, True):
        record = screen_selection.Choice(method, installed, False, False, "No nomination").as_record()
        evidence = record["performance"]
        assert evidence["status"] == status
        assert scope in f"{evidence['summary']} {evidence['basis']}"
        assert application in evidence["interpretation"]
        assert urlsplit(evidence["source"]).scheme == "https"


@pytest.mark.parametrize(("key", "status", "scope", "application"), [
    ("metfrag", "published_benchmark", "30 of 473", "reference sample"),
    ("propka", "published_benchmark", "protein residue", "Titrating that group"),
    ("p2rank", "published_benchmark", "within 4 A of a ligand atom", "dents on a protein surface"),
    ("openantigens", "source_evidence", "5,328", "Only a binding experiment does"),
])
def test_retired_benchmarks_remain_available_for_historical_reports(key, status, scope, application):
    assert key in screen_retirement.RETIRED_METHOD_IDS and key not in screen_selection.METHOD_IDS
    with pytest.raises(ValueError, match=f"Retired screening methods.*{key}"):
        screen_selection.select((), "explicit", [key])
    for installed in (False, True):
        evidence = screen_performance.for_method(key, "compute", installed=installed)
        assert evidence["status"] == status
        assert scope in f"{evidence['summary']} {evidence['basis']}"
        assert application in evidence["interpretation"]
        assert urlsplit(evidence["source"]).scheme == "https"
