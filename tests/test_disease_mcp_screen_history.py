"""Replay immutable catalogue receipts through the scoped MCP interface."""

import pytest

from rfproteina.disease import catalogue_history, mcp_screen_history


@pytest.fixture
def run(tmp_path, monkeypatch):
    directory = tmp_path / "finished"
    directory.mkdir()
    (directory / "inference_samples").mkdir()
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(directory))
    return directory


def test_history_is_scope_specific_and_returns_saved_values_with_original_units(run):
    key = "1" * 24
    rows = [{"subject": "private-subject", "parameter": "cmax", "start": 0, "end": 8, "unit": "ng/mL", "value": 7}]
    outcome = {
        "id": "pknca", "status": "reported",
        "measurement": {
            "method": "pknca", "status": "reported", "operation": "native_result_reader",
            "reported_provider_version": "0.12.1", "interval_time_unit": "h", "records": rows,
            "manifest_sha256": "a" * 64, "input_sha256": {"results": "c" * 64, "/private/path": "d" * 64},
            "new_internal_field": "/private/path",
        },
        "performance": {
            "status": "source_evidence", "summary": "Stored assessment.", "basis": "Study table.",
            "interpretation": "Read values with their units.", "source": "https://humanpred.github.io/pknca/",
        },
    }
    candidate_time = catalogue_history.save(run, key, [outcome])
    catalogue_history.save(run, None, [{"id": "pknca", "status": "inapplicable", "reason": "No nomination."}])
    (run / "results.csv").write_text("the attachment has changed", encoding="utf-8")
    result = mcp_screen_history.read_screening_history({"directory": str(run), "candidate_id": key})
    assert result["candidate_id"] == key
    row, = result["results"]
    assert row["recorded_at"] == candidate_time and row["status"] == "reported"
    assert row["performance"] == outcome["performance"]
    measurement = row["measurement"]
    assert measurement["records"] == [{"parameter": "cmax", "start": 0, "end": 8, "value": 7, "unit": "ng/mL"}]
    assert measurement["record_count"] == 1 and measurement["interval_time_unit"] == "h"
    assert measurement["input_sha256"] == {"results": "c" * 64}
    assert measurement["manifest_sha256"] == "a" * 64
    assert "private" not in repr(result) and "new_internal_field" not in repr(result)
    unscoped, = mcp_screen_history.read_screening_history({"directory": str(run)})["results"]
    assert unscoped["status"] == "inapplicable" and "measurement" not in unscoped
    assert mcp_screen_history.read_screening_history({"directory": str(run), "candidate_id": "2" * 24})["results"] == []


def test_history_keeps_a_newer_partial_or_untested_result_and_redacts_the_reason(run):
    base = {"id": "biogen_solubility", "status": "reported", "measurement": {
        "method": "biogen_solubility", "unit": "log10(ug/mL)", "relation": "<", "log10_solubility": -0.4,
        "solubility_ph": 6.8,
    }}
    catalogue_history.save(run, None, [base])
    row, = mcp_screen_history.read_screening_history({"directory": str(run)})["results"]
    assert row["measurement"] == {"method": "biogen_solubility", "status": "reported", **base["measurement"]}
    catalogue_history.save(run, None, [{"id": "biogen_solubility", "status": "untested", "reason": "Input ACDEFGHIK absent."}])
    row, = mcp_screen_history.read_screening_history({"directory": str(run)})["results"]
    assert row["status"] == "untested" and row["reason"] == "Input [sequence omitted] absent."
    assert "measurement" not in row


def test_history_bounds_saved_exposure_rows_and_does_not_convert_missing_values(run):
    native = [
        {"parameter": "cmax", "exclusion": "excluded by original analysis", "value": 5, "unit": "ng/mL"},
        {"parameter": "cmax", "unit": "ng/mL"},
        {"parameter": "tmax", "value": 4},
        *[{"parameter": "auclast", "value": 0, "unit": "h*ng/mL"} for _ in range(14)],
    ]
    catalogue_history.save(run, None, [{"id": "pknca", "status": "partial", "measurement": {"records": native}}])
    row, = mcp_screen_history.read_screening_history({"directory": str(run)})["results"]
    assert row["measurement"]["record_count"] == len(native)
    public = row["measurement"]["records"]
    assert len(public) == 8 and public[0] == {"parameter": "cmax", "excluded": True}
    assert public[1:] == [{"parameter": "auclast", "value": 0, "unit": "h*ng/mL"}] * 7


def test_history_reads_cellgemma_without_model_or_inputs(run):
    catalogue_history.save(run, None, [{"id": "cellgemma", "status": "partial", "measurement": {
        "status": "partial", "method": "cellgemma", "dataset": "sciplex", "ended_with_stop_token": False,
        "decoder_weights_sha256": "a" * 64, "control_sha256": "c" * 64,
        "blocker": "Sample reached the output limit.", "private_extra": "unrelated material",
    }}])
    row, = mcp_screen_history.read_screening_history({"directory": str(run)})["results"]
    assert row["id"] == "cellgemma" and row["status"] == "partial"
    assert row["measurement"]["ended_with_stop_token"] is False
    assert row["measurement"]["decoder_weights_sha256"] == "a" * 64
    assert "private_extra" not in row["measurement"]


def test_history_reports_the_projected_status_for_an_invalid_cellgemma_measurement(run):
    catalogue_history.save(run, None, [{"id": "cellgemma", "status": "inapplicable", "measurement": {
        "method": "cellgemma", "status": "inapplicable",
    }}])
    row, = mcp_screen_history.read_screening_history({"directory": str(run)})["results"]
    assert row["status"] == row["measurement"]["status"] == "untested"
    assert row["reason"] == row["measurement"]["blocker"] == "invalid_cellgemma_receipt"


def test_missing_history_creates_no_files_and_uses_normal_mcp_scope_guards(run):
    assert mcp_screen_history.read_screening_history({"directory": str(run)})["results"] == []
    assert not (run / "screen_picker_history").exists()
    with pytest.raises(ValueError):
        mcp_screen_history.read_screening_history({"directory": str(run.parent)})
    with pytest.raises(ValueError):
        mcp_screen_history.read_screening_history({"directory": str(run), "candidate_id": "a specimen label"})
    with pytest.raises(ValueError, match="Unknown option"):
        mcp_screen_history.read_screening_history({"directory": str(run), "methods": []})
