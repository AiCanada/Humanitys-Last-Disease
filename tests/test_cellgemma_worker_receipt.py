"""A CellGemma worker receipt must account for the data it reports."""

import json
import subprocess
from pathlib import Path

import pytest

from rfproteina.disease import cellgemma
from rfproteina.disease.catalogue_screen import InputError
from tests.test_disease_cellgemma import _manifest, _snapshot


def _worker_data():
    sampling = {
        "prompt_sha256": "a" * 64, "do_sample": True, "temperature": 0.7,
        "top_k": 1, "top_p": 1.0, "max_new_tokens": 8,
    }
    job = {
        **sampling, "decoder_matches_perturbations": True,
        "genes": ["ALPHA", "BETA"], "control_expression": [5.0, 2.0],
    }
    # The residual order differs from the order of the control's gene panel.
    payload = {
        **sampling, "text": "+BETA -ALPHA", "discarded_token_count": 0,
        "prompt_token_count": 12, "generated_token_count": 7, "ended_with_stop_token": True,
        "genes": [
            {"symbol": "BETA", "direction": "up", "model_rank": 0, "predicted_expression": 1.75, "predicted_lfc": -0.25},
            {"symbol": "ALPHA", "direction": "down", "model_rank": 0, "predicted_expression": 5.5, "predicted_lfc": 0.5},
        ],
    }
    return job, payload


def test_decoder_change_uses_the_control_of_its_own_gene():
    job, payload = _worker_data()
    assert cellgemma._check_worker_payload(job, payload)["status"] == "reported"
    payload["genes"][0]["predicted_lfc"] = 1.75 - 5.0
    with pytest.raises(InputError, match="control expression"):
        cellgemma._check_worker_payload(job, payload)


@pytest.mark.parametrize(("field", "wrong"), [
    ("do_sample", 1), ("top_k", True), ("top_p", True), ("max_new_tokens", 8.0),
])
def test_sampling_metadata_preserves_json_types(field, wrong):
    job, payload = _worker_data()
    payload[field] = wrong
    with pytest.raises(InputError, match="sampling"):
        cellgemma._check_worker_payload(job, payload)


def test_a_single_generated_stop_token_cannot_explain_a_gene_table():
    job, payload = _worker_data()
    payload["generated_token_count"] = 1
    with pytest.raises(InputError, match="generation counts"):
        cellgemma._check_worker_payload(job, payload)
    payload.update(text="", genes=[])
    assert cellgemma._check_worker_payload(job, payload)["status"] == "untested"


def test_duplicate_worker_fields_cannot_certify_a_completed_sample(tmp_path, monkeypatch):
    snapshot = tmp_path / "model"
    _snapshot(snapshot)
    monkeypatch.setenv("CELLGEMMA_MODEL", str(snapshot))
    _manifest(tmp_path)
    monkeypatch.setattr(cellgemma, "inference_python", lambda: Path("python"))
    monkeypatch.setattr(cellgemma, "worker_path", lambda: Path("worker"))

    def ambiguous_output(command, **_kwargs):
        job = json.loads(Path(command[command.index("--job") + 1]).read_bytes())
        payload = {key: job[key] for key in ("prompt_sha256", "do_sample", "temperature", "max_new_tokens",
                                              "top_k", "top_p")}
        payload.update(
            text="+GAPDH", genes=[{"symbol": "GAPDH", "direction": "up", "model_rank": 0,
                                   "predicted_expression": 3.25, "predicted_lfc": 0.25}],
            prompt_token_count=12, generated_token_count=4, discarded_token_count=0, ended_with_stop_token=True,
        )
        raw = '{"ended_with_stop_token": false,' + json.dumps(payload)[1:]
        Path(command[command.index("--out") + 1]).write_text(raw, encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(cellgemma.subprocess, "run", ambiguous_output)
    receipt = cellgemma.SCREEN.run(tmp_path, "compound_01")
    assert receipt["status"] == "untested" and "duplicate" in receipt["blocker"]
    assert "genes" not in receipt
