"""The MCP view describes the stored sample, including the limits of legacy receipts."""

import json

import pytest
from jsonschema import Draft202012Validator

from rfproteina.disease.mcp_api import _redact
from rfproteina.disease.mcp_cellgemma import project_cellgemma
from tests.helpers.disease import load_mcp_server


@pytest.fixture(scope="module")
def schema():
    definition = load_mcp_server()._CELLGEMMA_MEASUREMENT_SCHEMA
    Draft202012Validator.check_schema(definition)
    return Draft202012Validator(definition)


def _row(symbol, rank=0):
    return {"symbol": symbol, "direction": "up", "model_rank": rank,
            "predicted_expression": 3.0, "predicted_lfc": -0.25}


def test_attested_readout_survives_wire_redaction(schema):
    hash_value = "a" * 64
    receipt = {
        "status": "reported", "method": "cellgemma", "dataset": "sciplex", "control_source": "supplied control file",
        "control_assay_matched": True, "decoder_matches_perturbations": True, "ended_with_stop_token": True,
        "up_count": 1, "down_count": 0, "genes": [{**_row("GENE1"), "raw_expression_vector": [123456789]}],
        "first_gene": "GENE1", "first_direction": "upregulated", "first_lfc": -0.25,
        "revision": "c" * 40, "revision_source": "local Hugging Face download records",
        "expected_revision": "a" * 40, "decoder_weights_sha256": hash_value,
        "mean_delta_global_sha256": hash_value, "manifest_sha256": hash_value,
        "input_sha256": {"control_file": hash_value, "control_source_file": hash_value, "arbitrary": hash_value},
        "prompt": "private-prompt", "text": "private-generation", "unknown": {"raw": "private-raw"},
    }
    view = _redact(project_cellgemma(receipt))
    schema.validate(view)
    assert view["expected_revision"] == "a" * 40 and view["revision"] == "c" * 40
    assert view["decoder_weights_sha256"] == view["mean_delta_global_sha256"] == view["manifest_sha256"] == hash_value
    assert view["input_sha256"] == {"control_file": hash_value, "control_source_file": hash_value}
    assert view["genes"] == [_row("GENE1")]
    assert view["first_lfc"] == -0.25
    assert any("different revision" in line for line in view["interpretation"])
    assert "private-" not in json.dumps(view) and "raw_expression_vector" not in json.dumps(view)


@pytest.mark.parametrize("qualifiers", [
    {},
    {"ended_with_stop_token": False, "decoder_matches_perturbations": True},
    {"ended_with_stop_token": True, "decoder_matches_perturbations": False},
    {"ended_with_stop_token": True, "decoder_matches_perturbations": True, "dataset": []},
    {"ended_with_stop_token": True, "decoder_matches_perturbations": True, "perturbation_kinds": []},
    {"ended_with_stop_token": True, "decoder_matches_perturbations": True, "control_assay_matched": False},
    {"ended_with_stop_token": True, "decoder_matches_perturbations": True, "dataset": "norman",
     "perturbation_kinds": "gene_knockdown"},
])
def test_partial_or_legacy_scope_withholds_numeric_estimates(schema, qualifiers):
    receipt = {"status": "partial", "dataset": "sciplex", "revision": "1" * 40, "genes": [_row("GENE1")],
               "first_gene": "GENE1", "first_direction": "upregulated", "first_lfc": -0.25, **qualifiers}
    view = project_cellgemma(receipt)
    schema.validate(view)
    assert view["revision"] is None and view["expected_revision"] == "1" * 40
    assert view["revision_source"] == "unverified" and view["status"] == "partial"
    assert view["genes"] == [{"symbol": "GENE1", "direction": "up", "model_rank": 0}]
    assert view["first_lfc"] is None and "-0.25" not in str(view["interpretation"])


def test_receipt_preview_counts_repetitions_beyond_display_limit(schema):
    rows = [_row(f"GENE{n}", n) for n in range(64)] + [_row("GENE0", 64)]
    view = project_cellgemma({"status": "partial", "dataset": "sciplex", "genes": rows, "ended_with_stop_token": True,
                              "decoder_matches_perturbations": True})
    schema.validate(view)
    assert len(view["genes"]) == 64 and view["gene_rows_omitted"] == 1
    assert "predicted_lfc" not in view["genes"][0] and view["genes"][1]["predicted_lfc"] == -0.25


def test_sparse_and_malformed_records_preserve_only_supported_fields(schema):
    sparse = {"status": "reported", "dataset": "sciplex", "input_sha256": {"control_source_file": "0" * 64}}
    view = project_cellgemma(sparse)
    schema.validate(view)
    assert view["dataset"] == sparse["dataset"] and view["input_sha256"] == sparse["input_sha256"]
    assert "revision" not in view and "up_count" not in view
    unknown = project_cellgemma({"status": "untested"})
    schema.validate(unknown)
    assert "does not record why" in unknown["interpretation"][0] and "up_count" not in unknown
    bad = {"status": "untested", "blocker": "missing evidence", "revision_source": "unverified",
           "revision": "1" * 40, "decoder_weights_sha256": "x" * 64, "genes": [_row("GENE1")],
           "seed": True, "perturbation_kinds": [], "dataset": {}, "temperature": float("nan")}
    view = project_cellgemma(bad)
    schema.validate(view)
    assert view["revision"] is None and view["genes"] == []
    assert view["blocker"] == "missing evidence" and view["interpretation"] == ["missing evidence"]
    assert not {"seed", "decoder_weights_sha256", "temperature", "dataset", "perturbation_kinds"} & view.keys()
    for malformed in (None, {"method": "other", "status": "reported"}, {"status": {}}):
        view = project_cellgemma(malformed)
        schema.validate(view)
        assert view["status"] == "untested" and view["blocker"] == "invalid_cellgemma_receipt"
