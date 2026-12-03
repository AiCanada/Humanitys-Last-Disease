"""Keep picker guidance tied to the quantity each named screen actually reports."""

import json

import pytest

from rfproteina.disease import pksim_curves, screen_performance, toxicology


@pytest.mark.parametrize(
    ("method", "operation", "basis", "readout", "application"),
    [
        # The basis names the method, the readout pins its own scale, and the application is the
        # plain-language line: what the number cannot settle, or which scale it must not be read against.
        ("cellprofiler", "compute", "matched reagent control field", "mean DAB", "arbitrary brightness scale"),
        (
            "peptide_rbc_evidence", "native_result_reader", "red-cell hemolysis readings",
            "hemolysis percentage", "another buffer or another species",
        ),
        (
            "octant", "native_result_reader", "CYP3A4 measurements",
            "median of that compound's nanomolar IC50", "other nine safety proteins",
        ),
        ("chembl_panel", "recorded_evidence", "by assay and endpoint", "unit is nanomolar",
         "each assay keeps its own number"),
        ("bindingdb_exact", "native_result_reader", "full InChIKey", "study source",
         "Repeating the assay on your own material"),
        ("foldseek_search", "recorded_evidence", "Foldseek compares the shape", "0.8711",
         "In Foldseek's TM-align mode, even the column called 'E-value' reports a shape score"),
        ("openmm", "recorded_evidence", "single-structure implicit-solvent", "a sign change", "component energies"),
        ("dynamics", "recorded_evidence", "Per-residue fluctuation", "radius of gyration",
         "distances in angstroms"),
        ("gravy", "compute", "Kyte-Doolittle", "Arg -4.5 to Ile 4.5", "prefers oil to water"),
        ("instability", "compute", "dipeptide instability index", "below 40",
         "cannot be read against the hydropathy number"),
        ("protein_charge", "compute", "Bjellqvist", "pH 0 to 14", "different scales"),
        ("aggrescan", "compute", "window profile", "-0.02", "window-average scale"),
        # The catalogue names Aggrescan3D but never runs it, and the record has to say so.
        ("aggrescan3d", "compute", "external executable only", "No code here runs it", "never run and never read"),
        # One record per screen, so a scale cannot be read against a number from another scale.
        ("dockq", "compute", "DockQ v2 reference-complex score", "0.23 acceptable", "not the same scale as the Fnat"),
        ("lddt", "compute", "All-atom lDDT from Biotite", "inclusion_radius 15.0",
         "not a distance in A like the C-alpha screen"),
        ("fnat", "compute", "CAPRI 5.0 A heavy-atom cut", "fnonnat", "different scale from the banded DockQ score"),
        ("ca_rmsd", "compute", "partial-diffusion output", "0.000003 A", "not on the 0-to-1 scale"),
        ("pmx", "compute", "PyMBAR", "kJ/mol", "does not compare with the kilocalorie figures"),
        ("openfe", "compute", "hybrid-topology repeats, both legs", "kcal/mol",
         "Measured binding for both molecules"),
        ("gearnet", "compute", "alpha-carbon checkpoint", "1,472 labels for 1,336 outputs",
         "both rest on the same labelling scheme"),
        ("contact_surface", "compute", "Distance-weighted contact surface", "995.78",
         "is not the buried-area number"),
        (
            "geometric_fingerprint", "compute", "Native heavy-atom proximity counts", "hbond 3.5 on N/O/F pairs",
            "not on the per-residue scale of the typed ProLIF",
        ),
    ],
)
def test_screen_specific_evidence_survives_serialization(method, operation, basis, readout, application):
    record = screen_performance.for_method(method, operation)
    assert basis in record["basis"]
    assert readout in record["summary"]
    assert application in record["interpretation"]


@pytest.mark.parametrize(("method", "reference_readings", "reference"), [
    ("gravy", ("-0.48947",), "https://web.expasy.org/protparam/protparam-doc.html"),
    ("instability", ("36.05526",), "https://pubmed.ncbi.nlm.nih.gov/2075190/"),
    ("protein_charge", ("-0.6897", "6.5616"), "https://web.expasy.org/compute_pi/pi_tool-doc.html"),
    ("aggrescan", ("-13.1916",), "https://pubmed.ncbi.nlm.nih.gov/17324296/"),
    ("aggrescan3d", ("-1.46904",), "https://pubmed.ncbi.nlm.nih.gov/25883144/"),
])
def test_descriptor_cards_attribute_the_ubiquitin_control_to_its_own_method(method, reference_readings, reference):
    record = screen_performance.for_method(method, "compute")
    assert record["status"] == "reference_dependent"
    assert "ubiquitin" in record["summary"].lower()
    assert all(reading in record["summary"] for reading in reference_readings)
    assert record["source"] == reference


def test_toxicology_guidance_describes_how_the_reader_handles_bounds(tmp_path):
    table = tmp_path / "toxicology.tsv"
    table.write_text("axis\tnm\nherg\t>5000\n", encoding="utf-8")
    unresolved = toxicology.measure_toxicology(tmp_path)["herg"]
    assert unresolved["state"] == "untested" and unresolved["blocker"] == "reading_not_decisive"
    table.write_text("axis\tnm\nherg\t>20000\n", encoding="utf-8")
    resolved = toxicology.measure_toxicology(tmp_path)["herg"]
    assert (resolved["state"], resolved["measurement"], resolved["qualifier"]) == ("clear", 20000, ">")
    evidence = screen_performance.for_method("toxicology_table", "native_result_reader")
    assert "bound decides only when" in evidence["summary"]
    assert "straddles the line decides nothing" in evidence["interpretation"]


def test_pksim_guidance_identifies_the_effect_of_the_exported_time_grid():
    observer = "Organism|Liver|Analyte|Tissue"
    header = f"IndividualId,Time [min],{observer} [mg/l]\n".encode()
    coarse, = pksim_curves.extract(header + b"0,0,1\n0,2,1\n", (observer,))
    fine, = pksim_curves.extract(header + b"0,0,1\n0,1,3\n0,2,1\n", (observer,))
    assert (coarse["grid_cmax"], fine["grid_cmax"]) == (1, 3)
    assert (coarse["auc_trapezoidal"], fine["auc_trapezoidal"]) == (2, 4)
    evidence = screen_performance.for_method("pksim", "compute")
    assert "sampled interval" in evidence["summary"]
    assert "coarse grid can step straight over the true peak" in evidence["interpretation"]


def test_the_bindingdb_fallback_names_its_own_fit_and_yields_to_a_local_manifest():
    """The static record is what a reader sees when no manifest validates for that backend."""
    fallback = screen_performance.for_method("bindingdb_forest", "compute", installed=False)
    assert fallback["status"] == "not_verified"
    assert "ExtraTrees fit in this repository" in fallback["basis"]
    assert "scaffold-balanced 80/10/10 splits" in fallback["summary"]
    assert "three to four times the concentration" in fallback["interpretation"]
    chemprop = screen_performance.for_method("bindingdb_chemprop", "compute", installed=False)
    assert "message-passing network" in chemprop["basis"] and chemprop["summary"] != fallback["summary"]
    # The two fits are scored on different splits, so neither record may imply a head-to-head.
    assert "not a head-to-head score" in chemprop["interpretation"]


def test_cellgemma_card_distinguishes_the_two_reference_points_and_held_out_datasets():
    record = screen_performance.for_method("cellgemma", "compute")
    assert record["status"] == "published_benchmark"
    assert "0.56 on Tahoe and 0.28 on SciPlex" in record["summary"]
    assert "0.26 and 0.10" in record["summary"]
    assert "usual response across treatments" in record["interpretation"]
    assert "control expression profile" in record["interpretation"]
    assert "log-normalized scale" in record["interpretation"]
    assert "L1000 measures cells together" in record["interpretation"]
    assert "known mismatch" in record["significance"]
    assert "does not say whether the control matches" in record["significance"]
    assert "diagnosis or treatment decisions" in record["significance"]


def test_recorded_plasma_comparison_shows_the_submitted_scale_and_execution_context(tmp_path, monkeypatch):
    from rfproteina.disease import screen_inventory, screen_panel, screen_selection, ui

    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\nsample_1\tO\n")
    row = {"candidate_id": "sample_1", "endpoint": "group A vs B", "value": -2.0, "unit": "log2 ratio"}
    (tmp_path / screen_inventory.ATTACHMENT).write_text(json.dumps({"plasma_fold": [row]}))
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"plasma_fold": False})
    result, = screen_panel.run(tmp_path, None, "explicit", ("plasma_fold",), include_performance=True)
    assert result["status"] == "recorded"
    detail = ui._scientific_result_detail(result, method_label="Plasma comparison")
    reading, technical = detail.split("<summary>Technical record (JSON)</summary>")
    assert all(text in reading for text in ("sample_1", "group A vs B", "-2", "log2 ratio"))
    assert 'aria-label="Evidence source for Plasma comparison (at execution)"' in reading
    assert "<summary>Screening result</summary>" in reading and "<pre>" in technical

    different_method = {**result, "id": "hpa"}
    reading = ui._scientific_result_detail(different_method).split("<summary>Technical record (JSON)</summary>")[0]
    assert "does not identify this screen" in reading and "group A vs B" not in reading
