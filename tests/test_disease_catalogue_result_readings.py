"""The picker and reopened board explain the same measured values in the same units."""

import html

import pytest

from rfproteina.disease import screen_board, ui


@pytest.mark.parametrize(("key", "values", "expected"), [
    ("tcplfit2", {"assay_id": "study-A", "hitcall": 0.15, "distinct_concentrations": 6,
                  "source_activity_call": "inactive", "ac50": 9, "concentration_unit": "nM",
                  "ac50_context": "The source activity call was inactive."},
     ("score of 0.15", "source classified this result as inactive", "(AC50) was 9 nM")),
    ("chembl_structure_check", {"issue_count": 1, "highest_penalty": 5,
                               "issues": [{"penalty": 5, "finding": "Overlapping atoms"}]},
     ("highest file-quality penalty was 5", "Overlapping atoms")),
    ("biogen_solubility", {"solubility_ph": 6.8, "log10_solubility": -2, "relation": "<", "unit": "log10(ug/mL)"},
     ("pH 6.8 was < -2 log10(ug/mL)", "less than 0.01 micrograms")),
    ("usalign", {"aligned_length": 4, "reference_length": 40, "query_length": 8},
     ("over 4 building blocks", "candidate chain has 8 and the reference chain has 40")),
    ("msbuddy", {"nominated_formula": "C2H6O", "adduct": "[M+H]+", "precursor_mz": 47.049,
                 "ranked_formulas": ["CH3O2", "C2H6O"], "nominated_formula_rank": 2},
     ("proposed formula is C2H6O", "atom counts ranked 2 of 2")),
    ("dssp4", {"residue_count": 9, "assignment_counts": {"T": 4, "P": 5}},
     ("9 amino acids", "Turn (4)", "Polyproline II helix (5)")),
    ("pknca", {"interval_time_unit": "h", "records": [{"subject": "S1", "start": 0, "end": 8,
               "parameter": "cmax", "value": 10.5, "unit": "mg/L"}]},
     ("0 to 8 h", "highest sampled concentration (cmax 10.5 mg/L)")),
    ("copairs", {"mean_average_precision": 0, "scored_candidate_profiles": 2, "candidate_profiles": 3,
                 "condition_id": "<condition>"},
     ("average retrieval score was 0 on a scale up to 1", "2 of 3", "condition <condition>")),
    ("thunor", {"cell_line": "cells", "concentration_molar": 1e-6,
                "treated_median_doublings_per_hour": -0.01, "control_median_doublings_per_hour": 0.02},
     ("-0.01 doublings per hour in treated wells and 0.02 in zero-dose controls", "net loss of cells in treated wells")),
    ("pybmds", {"endpoint": "effect", "bmd": 20, "dose_unit": "ppm", "bmdl": 12, "bmdu": 27,
                "benchmark_extra_risk": 0.1, "one_sided_confidence": 0.95},
     ("20 ppm", "12 and 27 ppm", "10% extra risk", "95% confidence")),
])
def test_recent_and_historical_results_share_an_escaped_reading(key, values, expected):
    measurement = {"status": "reported", "candidate_id": "compound", **values}
    fresh = ui._scientific_result_detail({"id": key, "status": "reported", "measurement": measurement})
    saved = screen_board.catalogue_snapshot_html({"method_selection": {"prepared_measurements": {key: measurement}}})
    before_validation, after = fresh.split("Validation evidence")
    assert "<pre>" not in before_validation and "<summary>Technical record (JSON)</summary><pre>" in after
    for phrase in expected:
        assert html.escape(phrase) in saved and html.escape(phrase) in before_validation
    assert "<condition>" not in fresh


@pytest.mark.parametrize(("relation", "word"), [
    ("<=", "at most"), (">", "more than"), (">=", "at least"), ("=", "about"),
])
def test_linear_solubility_preserves_each_source_relation(relation, word):
    lines = screen_board.catalogue_result_lines("biogen_solubility", {
        "status": "reported", "unit": "log10(ug/mL)", "relation": relation, "log10_solubility": 0, "solubility_ph": 6.8,
    })
    assert f"{word} 1 microgram of compound" in " ".join(lines)


def test_unavailable_values_cannot_turn_into_numeric_readings():
    for change in ({"relation": "?"}, {"log10_solubility": None}, {"log10_solubility": 1000}, {"unit": "mol/L"}):
        fields = {"status": "reported", "relation": "=", "log10_solubility": 0, "unit": "log10(ug/mL)", **change}
        assert "micrograms" not in " ".join(screen_board.catalogue_result_lines("biogen_solubility", fields))
    result = {"status": "untested", "blocker": "The assay is missing.", "ac50": 7, "concentration_unit": "nM"}
    assert screen_board.catalogue_result_lines("tcplfit2", result) == ["The assay is missing."]
    assert "classification is unavailable" in " ".join(screen_board.catalogue_result_lines(
        "tcplfit2", {"status": "reported", "hitcall": 1, "assay_id": "A", "distinct_concentrations": 5},
    ))


@pytest.mark.parametrize(("method", "reason", "expected"), [
    ("cellgemma", "invalid_cellgemma_receipt", "The saved CellGemma result could not be read."),
    ("pknca", "Every matched native estimate was excluded or missing.", "missing or marked for exclusion"),
    ("copairs", "The local provider could not process the supplied inputs.", "could not finish processing these inputs"),
    ("tcplfit2", "tcplfit2 could not select a fitted model.", "could not choose a curve to describe the readings"),
    ("tox21_interference", "The matched substance has no deposited observation in these thirteen conditions.",
     "no result for it under any of the 13 test conditions"),
    ("tox21_interference", "The verified reference has no exact deposited substance match for this chemical form.",
     "no entry matching this exact chemical form"),
])
def test_current_and_saved_pages_explain_untested_results(method, reason, expected):
    record = {"status": "untested", "blocker": reason}
    current = ui._scientific_result_detail({"id": method, "status": "untested", "measurement": record})
    saved = screen_board.catalogue_snapshot_html({"method_selection": {"prepared_measurements": {method: record}}})
    assert expected in current.split("<summary>Technical record (JSON)</summary>")[0]
    assert expected in saved


def test_pknca_shows_available_reading_after_excluded_rows():
    excluded = {"subject": "S0", "parameter": "cmax", "value": 999, "exclusion": "Source excluded this estimate."}
    record = {"status": "partial", "interval_time_unit": "h", "excluded_count": 6, "records": [excluded] * 6 + [{
        "subject": "S7", "start": 0, "end": "Inf", "parameter": "auclast", "value": 12, "unit": "h*mg/L",
    }]}
    lines = " ".join(screen_board.catalogue_result_lines("pknca", record))
    assert "from 0 h onward" in lines and "exposure through the last measurable sample (auclast 12 h*mg/L)" in lines
    assert "6 estimates were excluded" in lines and "999" not in lines


def test_result_time_only_appears_when_carried_by_the_record():
    outcome = {"id": "dssp4", "status": "reported", "measurement": {"status": "reported", "residue_count": 46}}
    assert "<time>" not in ui._scientific_result_detail(outcome)
    assert "<time>2026-11-29T12:00:00Z</time>" in ui._scientific_result_detail(
        {**outcome, "recorded_at": "2026-11-29T12:00:00Z"}
    )
    assert "<script>" not in ui._scientific_result_detail({**outcome, "recorded_at": "<script>x</script>"})
    skipped = {"id": "pknca", "status": "inapplicable", "reason": "Missing input <table>.",
               "recorded_at": "2026-11-29T12:00:00Z"}
    restored = ui._scientific_result_detail(skipped)
    assert "<time>2026-11-29T12:00:00Z</time>" in restored and "Missing input &lt;table&gt;." in restored


def test_native_tcplfit2_activity_and_fit_caveat_are_each_explained_once():
    record = {
        "status": "reported", "source_activity_call": "inactive", "ac50": 9, "concentration_unit": "nM",
        "ac50_context": "The source classified this series as inactive. This AC50 is a curve parameter only.",
    }
    reading = " ".join(screen_board.catalogue_result_lines("tcplfit2", record))
    assert reading.count("inactive") == 1 and "curve parameter only" in reading and "9 nM" in reading
    record.update(source_activity_call="unknown",
                  ac50_context="Outside the tested range. The source supplied no binary activity call.")
    reading = " ".join(screen_board.catalogue_result_lines("tcplfit2", record))
    assert "classification is unavailable" in reading and "no binary activity call" not in reading
    assert "Outside the tested range." in reading


def test_tox21_keeps_each_source_call_next_to_its_sample_in_live_and_saved_results():
    measurement = {
        "status": "partial", "candidate_id": "compound", "observed_conditions": 1, "total_conditions": 13,
        "conditions": [
            {"aid": 1224835, "label": "Firefly luciferase inhibition", "missing_sample_ids": [], "observations": [
                {"sid": 144207332, "outcome": "Active", "replicates": [
                    {"replicate": 1, "phenotype": "Inhibitor", "potency_um": 25.2668}]},
                {"sid": 170465229, "outcome": "Inactive", "replicates": []},
            ]},
            {"aid": 720681, "label": "<Blue> cell-free", "missing_sample_ids": [144207332, 170465229],
             "observations": []},
        ],
    }
    key = "tox21_interference"
    saved = screen_board.catalogue_snapshot_html({"method_selection": {"prepared_measurements": {key: measurement}}})
    live = ui._scientific_result_detail({"id": key, "status": "partial", "measurement": measurement})
    for reading in (saved, live.split("Technical record (JSON)")[0]):
        assert "different calls in Firefly luciferase" in reading
        assert "<td>144207332</td><td>Active</td>" in reading
        assert "<td>170465229</td><td>Inactive</td>" in reading
        assert "Inhibitor, fitted potency 25.2668 µM" in reading
        assert reading.count("No deposited observation for this sample") == 2
        assert "&lt;Blue&gt; cell-free" in reading and "<Blue>" not in reading


def test_tox21_inconclusive_call_keeps_concentration_and_missing_is_never_inactive():
    record = {"status": "partial", "conditions": [
        {"aid": 720681, "label": "Blue, cell-free", "observations": [
            {"sid": 144204354, "outcome": "Inconclusive", "replicates": [
                {"replicate": 1, "phenotype": "Fluorescent", "potency_um": 14.1254}]}]},
    ]}
    text = " ".join(screen_board.catalogue_result_lines("tox21_interference", record))
    table = screen_board.tox21_conditions_html(record)
    assert "inconclusive call" in text and "called at least one sample active" not in text
    assert "<td>Inconclusive</td>" in table and "14.1254 µM" in table
    assert "inactive" not in " ".join(screen_board.catalogue_result_lines("tox21_interference", {
        "status": "partial", "conditions": [{"observations": [], "missing_sample_ids": [144204354]}],
    })).lower()


def _cellgemma_record(**changes):
    return {
        "method": "cellgemma", "status": "reported", "candidate_id": "sample", "dataset": "sciplex",
        "control_source": "supplied control file", "decoder_matches_perturbations": True,
        "ended_with_stop_token": True, "control_assay_matched": True,
        "up_count": 1, "down_count": 1, "first_gene": "ALPHA", "first_direction": "upregulated", "first_lfc": -0.25,
        "genes": [
            {"symbol": "ALPHA", "direction": "up", "model_rank": 0, "predicted_expression": 2.75, "predicted_lfc": -0.25},
            {"symbol": "BETA", "direction": "down", "model_rank": 0, "predicted_expression": 0, "predicted_lfc": 0},
        ],
        **changes,
    }


def test_cellgemma_live_and_saved_gene_tables_distinguish_the_two_reference_points(tmp_path):
    from rfproteina.disease import catalogue_history

    record = _cellgemma_record()
    result = {"id": "cellgemma", "status": "reported", "measurement": record}
    catalogue_history.save(tmp_path, None, [result])
    reopened, = catalogue_history.latest(tmp_path, None)
    screen = {"method_selection": {"prepared_measurements": {"cellgemma": record}}}
    assert "ALPHA" not in screen_board.catalogue_snapshot_html(screen, "other")
    legacy = {**result, "measurement": {k: v for k, v in record.items() if k != "status"}}
    for page in (ui._scientific_result_detail(result), ui._scientific_result_detail(reopened),
                 ui._scientific_result_detail(legacy), screen_board.catalogue_snapshot_html(screen, "sample")):
        reading = page.split("Technical record (JSON)")[0]
        assert "CellGemma residuals by gene" in reading
        assert "sciplex" in reading and "supplied control file" in reading
        assert "Direction vs. dataset average" in reading and "Change from control" in reading
        assert "normalized log-expression scale" in reading and "Ranks start at zero" in reading
        assert '<th scope="row">ALPHA</th><td>Up</td><td>0</td><td>2.75</td><td>-0.25</td>' in reading
        assert '<th scope="row">BETA</th><td>Down</td><td>0</td><td>0</td><td>0</td>' in reading
    l1000 = screen_board.cellgemma_result_html(_cellgemma_record(dataset="l1000"))
    assert "L1000 processed-expression scale" in l1000 and "normalized log-expression scale" not in l1000


@pytest.mark.parametrize("qualifiers", [
    {"ended_with_stop_token": False}, {"decoder_matches_perturbations": False},
    {"control_assay_matched": False}, {"dataset": "unknown"},
])
def test_cellgemma_partial_result_preserves_directions_without_ineligible_estimates(qualifiers):
    record = _cellgemma_record(status="partial", blocker="Incomplete <sample>", **qualifiers)
    reading = screen_board.cellgemma_result_html(record)
    assert "Partial result" in reading and "Incomplete &lt;sample&gt;" in reading
    assert "ALPHA</th><td>Up" in reading and "BETA</th><td>Down" in reading
    assert "Unavailable" in reading and "-0.25" not in reading and "2.75" not in reading


def test_cellgemma_preview_suppresses_ambiguous_estimates_even_for_duplicates_beyond_the_table():
    record = _cellgemma_record(status="partial", up_count=64)
    first = record["genes"][0]
    record["genes"].extend({**first, "symbol": f"GENE{n}", "model_rank": n} for n in range(1, 63))
    record["genes"].append({**first, "model_rank": 63})
    reading = screen_board.cellgemma_result_html(record)
    assert 'ALPHA</th><td>Up</td><td>0</td><td>Unavailable</td><td>Unavailable</td>' in reading
    assert "predicted change from" not in reading
    assert "Showing 64 of 65 recorded entries" in reading and reading.count('scope="row"') == 64
    assert 'GENE62</th><td>Up</td><td>62</td><td>2.75</td><td>-0.25</td>' in reading


def test_cellgemma_table_does_not_invent_missing_or_invalid_readings():
    bad = [{"symbol": "<tag>", "direction": "up", "model_rank": 0}]
    reading = screen_board.cellgemma_result_html(_cellgemma_record(genes=bad))
    assert "No per-gene results" in reading and "Showing 0 of 1" in reading
    assert "<tag>" not in reading and "<table>" not in reading
    for record in (_cellgemma_record(method="other"), _cellgemma_record(status="untested")):
        reading = screen_board.cellgemma_result_html(record)
        assert "<table>" not in reading and "ALPHA" not in reading and "-0.25" not in reading
