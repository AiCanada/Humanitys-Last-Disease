"""CellGemma's prompt, perturbation formats and local result check."""

import hashlib
import json
import math
import subprocess
from dataclasses import replace
from pathlib import Path

import pytest

from rfproteina.disease import catalogue_methods, cellgemma, screen_board, screen_selection
from rfproteina.disease.catalogue_screen import InputError


PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def _snapshot(root: Path, *, genes=("MYC", "TP53", "GAPDH"), deltas=None) -> None:
    (root / "decoders" / "tahoe").mkdir(parents=True)
    (root / "decoders" / "k562").mkdir()
    for name in ("tahoe", "k562"):
        (root / "decoders" / name / "config.json").write_text(
            json.dumps({"input_dim": 12, "hidden_dims": [32, 32, 32]}), encoding="utf-8"
        )
        (root / "decoders" / name / "model.safetensors").write_bytes(b"weights")
        (root / "decoders" / name / "mean_delta_global.json").write_text(
            json.dumps(deltas if deltas is not None else {"MYC": 0.5, "TP53": -2.0, "GAPDH": 0.0}),
            encoding="utf-8",
        )
    (root / "controls_sample.json").write_text(json.dumps({
        "tahoe": {"genes": list(genes), "cells": [{"expression": [1.0, 0.0, 3.0]}]},
        "k562": {"genes": list(genes), "cells": [{"expression": [1.0, 0.0, 3.0]}]},
    }), encoding="utf-8")
    (root / "kg_sentences.json").write_text(
        json.dumps({"MYC": " MYC regulates growth. ", "IFNG": "IFNG is a cytokine."}), encoding="utf-8"
    )
    (root / "generation_config.json").write_text(json.dumps({"top_k": 64, "top_p": 0.95, "temperature": 1.0}), encoding="utf-8")
    (root / "config.json").write_text("{}", encoding="utf-8")
    (root / "tokenizer.json").write_text("{}", encoding="utf-8")
    (root / "tokenizer_config.json").write_text("{}", encoding="utf-8")
    (root / "model.safetensors.index.json").write_text(
        json.dumps({"weight_map": {"layer": "model.safetensors"}}), encoding="utf-8"
    )
    (root / "model.safetensors").write_bytes(b"model")


def _manifest(directory: Path, **extra) -> dict:
    payload = {
        "candidate_id": "compound_01",
        "dataset": "tahoe",
        "cell_index": 0,
        "perturbations": [{"kind": "small_molecule", "drug_name": "Panobinostat", "concentration": "0.5 uM", "smiles": "C"}],
        **extra,
    }
    (directory / "cellgemma.json").write_text(json.dumps(payload), encoding="utf-8")
    return payload


def test_prompt_uses_the_card_preamble_and_drops_nonpositive_genes():
    prompt = cellgemma.build_prompt("Drug name: Example", ["MYC", "TP53", "GAPDH"], [1.0, 0.0, 4.0], [0.5, 0.0, 4.0])
    assert prompt.startswith(PREAMBLE + "\n\nDrug name: Example\n\nSource: ")
    assert "Source: GAPDH MYC" in prompt
    assert "TP53" not in prompt.split("Mean Global prediction:")[0]
    assert prompt.endswith("Mean Global prediction: GAPDH MYC\nTarget: ")
    assert cellgemma.turn_wrap("Body") == "<bos><|turn>user\nBody<turn|>\n<|turn>model\n"
    assert cellgemma.top_genes([0.0, 4.0, 1.0], ["A", "B", "C"]) == "B C"


def test_every_listed_perturbation_format_is_rendered(tmp_path, monkeypatch):
    monkeypatch.setenv("CELLGEMMA_MODEL", str(tmp_path / "model"))
    _snapshot(tmp_path / "model")
    settings = {
        "candidate_id": "compound_01",
        "dataset": "k562",
        "cell_index": 0,
        "perturbations": [
            {"kind": "gene_knockdown", "gene": "myc"},
            {"kind": "cytokine", "gene": "IFNG"},
            {"kind": "clinical", "treatment": "pembrolizumab"},
        ],
    }
    job = cellgemma.prepare_job(tmp_path, settings)
    assert job["prompt"].split("\n\n")[1] == (
        "Gene knockdown: MYC regulates growth.\n"
        "IFNG IFNG is a cytokine.\n"
        "pembrolizumab"
    )
    assert job["combinatorial"] is True
    assert job["decoder_matches_perturbations"] is False
    assert job["temperature"] == 0.7 and job["max_new_tokens"] == 8192
    assert job["top_k"] == 64 and job["top_p"] == 0.95
    assert job["baseline"][1] == 0.0  # max(0, 0 + -2)


def test_a_named_ligand_smiles_wins_and_a_missing_mean_shift_is_refused(tmp_path, monkeypatch):
    model = tmp_path / "model"
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _snapshot(model)
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\ncompound_01\tCCO\n", encoding="utf-8")
    settings = _manifest(tmp_path)
    with pytest.raises(InputError, match="does not match"):
        cellgemma.prepare_job(tmp_path, settings)
    settings["perturbations"][0].pop("smiles")
    job = cellgemma.prepare_job(tmp_path, settings)
    assert "Drug SMILES: CCO\nConcentration: 0.5 uM" in job["prompt"]
    assert job["decoder_matches_perturbations"] is True
    for name in ("tahoe", "k562"):
        (model / "decoders" / name / "mean_delta_global.json").write_text(
            json.dumps({"MYC": 0.0, "GAPDH": 0.0}), encoding="utf-8"
        )
    cellgemma._cached_json.cache_clear()
    with pytest.raises(InputError, match="TP53"):
        cellgemma.prepare_job(tmp_path, settings)


def test_a_decoder_without_a_bundled_cell_uses_a_supplied_control(tmp_path, monkeypatch):
    model = tmp_path / "model"
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _snapshot(model)
    dong = model / "decoders" / "dong"
    dong.mkdir()
    (dong / "config.json").write_text(json.dumps({"input_dim": 12, "hidden_dims": [4]}), encoding="utf-8")
    (dong / "model.safetensors").write_bytes(b"weights")
    (dong / "mean_delta_global.json").write_text(
        json.dumps({"MYC": 0.1, "TP53": 0.0, "GAPDH": -0.2}), encoding="utf-8"
    )
    settings = {
        "candidate_id": "compound_01",
        "dataset": "dong",
        "perturbations": [{"kind": "cytokine", "gene": "IFNG"}],
    }
    with pytest.raises(InputError, match="control_file"):
        cellgemma.prepare_job(tmp_path, settings)
    settings["cell_index"] = 0
    with pytest.raises(InputError, match="control_file"):
        cellgemma.prepare_job(tmp_path, settings)
    settings.pop("cell_index")
    (tmp_path / "control.json").write_text(
        json.dumps({"genes": ["GAPDH", "MYC", "TP53"], "expression": [0.0, 1.0, 2.0]}), encoding="utf-8"
    )
    settings["control_file"] = "control.json"
    job = cellgemma.prepare_job(tmp_path, settings)
    assert job["control_source"] == "supplied control file"
    assert job["decoder_matches_perturbations"] is True
    assert job["prompt"].split("\n\n")[1] == "IFNG IFNG is a cytokine."
    assert job["genes"] == ["GAPDH", "MYC", "TP53"]
    (tmp_path / "control.json").write_text(
        json.dumps({"genes": ["GAPDH", "MYC"], "expression": [0.0, 1.0]}), encoding="utf-8"
    )
    with pytest.raises(InputError, match="does not match that decoder's mean shift"):
        cellgemma.prepare_job(tmp_path, settings)
    (tmp_path / "control.json").write_text(
        json.dumps({"genes": ["EGFR", "MYC", "TP53", "GAPDH"], "expression": [0.0, 1.0, 2.0, 3.0]}),
        encoding="utf-8",
    )
    with pytest.raises(InputError, match="EGFR"):
        cellgemma.prepare_job(tmp_path, settings)


def test_unknown_genes_are_discarded_and_ranks_follow_each_direction():
    allowed = {"MYC", "TP53"}
    up, down, discarded = cellgemma.parse_genes("+MYC hello -TP53 +MYC +NOPE", allowed)
    assert (up, down, discarded) == (["MYC", "MYC"], ["TP53"], 2)
    rows, count = cellgemma._expected_rows("+MYC -TP53 +MYC", allowed)
    assert rows == [("up", "MYC", 0), ("down", "TP53", 0), ("up", "MYC", 1)]
    assert count == 0


def test_measure_keeps_only_the_runner_table(tmp_path, monkeypatch):
    monkeypatch.setenv("CELLGEMMA_MODEL", str(tmp_path / "model"))
    _snapshot(tmp_path / "model")
    _manifest(tmp_path)
    monkeypatch.setattr(cellgemma, "inference_python", lambda: Path("python"))
    monkeypatch.setattr(cellgemma, "worker_path", lambda: tmp_path / "worker.py")
    (tmp_path / "worker.py").write_text("worker", encoding="utf-8")

    def fake_run(command, **_kwargs):
        out = Path(command[command.index("--out") + 1])
        job = json.loads(Path(command[command.index("--job") + 1]).read_text(encoding="utf-8"))
        out.write_text(json.dumps({
            "prompt_sha256": job["prompt_sha256"],
            "do_sample": True,
            "temperature": 0.7,
            "max_new_tokens": 8192,
            "top_k": 64,
            "top_p": 0.95,
            "text": "+GAPDH note -MYC",
            "discarded_token_count": 1,
            "genes": [
                {"symbol": "GAPDH", "direction": "up", "model_rank": 0, "predicted_expression": 4.0, "predicted_lfc": 1.0},
                {"symbol": "MYC", "direction": "down", "model_rank": 0, "predicted_expression": 0.2, "predicted_lfc": -0.8},
            ],
        }), encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(cellgemma.subprocess, "run", fake_run)
    result = cellgemma.measure(tmp_path, json.loads((tmp_path / "cellgemma.json").read_text(encoding="utf-8")))
    assert [row["symbol"] for row in result["genes"]] == ["GAPDH", "MYC"]
    assert result["up_count"] == 1 and result["down_count"] == 1
    assert result["first_gene"] == "GAPDH" and result["first_lfc"] == 1.0
    assert "TP53" not in result["text"]
    lines = " ".join(screen_board.catalogue_result_lines("cellgemma", result))
    assert "named 1 upregulated and 1 downregulated" in lines
    assert "small-molecule assay decoder" in lines
    assert "first named gene was GAPDH (upregulated)" in lines
    assert "does not match" not in lines


def _dong(model: Path) -> None:
    dong = model / "decoders" / "dong"
    dong.mkdir()
    (dong / "config.json").write_text(json.dumps({"input_dim": 12, "hidden_dims": [4]}), encoding="utf-8")
    (dong / "model.safetensors").write_bytes(b"weights")
    (dong / "mean_delta_global.json").write_text(
        json.dumps({"MYC": 0.1, "TP53": 0.0, "GAPDH": -0.2}), encoding="utf-8"
    )


def test_a_supplied_control_is_hashed_with_the_measurement(tmp_path, monkeypatch):
    model = tmp_path / "model"
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _snapshot(model)
    _dong(model)
    raw = '{"genes": ["GAPDH", "MYC", "TP53"], "expression": [0.0, 1.0, 2.0]}'
    (tmp_path / "control.json").write_text(raw, encoding="utf-8")
    (tmp_path / "cellgemma.json").write_text(json.dumps({
        "candidate_id": "compound_01",
        "dataset": "dong",
        "control_file": "control.json",
        "perturbations": [{"kind": "cytokine", "gene": "IFNG"}],
    }), encoding="utf-8")

    def hold(_directory, _settings):
        return {"status": "reported"}

    result = replace(cellgemma.SCREEN, measure=hold).run(tmp_path, "compound_01")
    assert result["status"] == "reported"
    assert result["input_sha256"]["control_file"] == hashlib.sha256(raw.encode()).hexdigest()

    def rewrite(directory, _settings):
        (directory / "control.json").write_text(raw + " ", encoding="utf-8")
        return {"status": "reported"}

    changed = replace(cellgemma.SCREEN, measure=rewrite).run(tmp_path, "compound_01")
    assert changed["status"] == "untested"
    assert "changed" in changed["blocker"]


def test_a_control_file_follows_the_mean_shift_gene_order(tmp_path, monkeypatch):
    model = tmp_path / "model"
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _snapshot(model)
    hepg2 = model / "decoders" / "hepg2"
    hepg2.mkdir()
    (hepg2 / "config.json").write_text(json.dumps({"input_dim": 12, "hidden_dims": [4]}), encoding="utf-8")
    (hepg2 / "model.safetensors").write_bytes(b"weights")
    (hepg2 / "mean_delta_global.json").write_text(
        json.dumps({"GAPDH": 0.1, "MYC": -0.2, "TP53": 0.0}), encoding="utf-8"
    )
    assert cellgemma.bundled_cover("hepg2") == "k562"
    document, provenance = cellgemma.control_from_bundled_cell("hepg2", "k562", 0)
    assert document == {"genes": ["GAPDH", "MYC", "TP53"], "expression": [3.0, 1.0, 0.0]}
    assert provenance["source_dataset"] == "k562"
    assert provenance["source_cell_index"] == 0
    with_extra = cellgemma.build_control_document("hepg2", {"GAPDH": 3.0, "MYC": 1.0, "TP53": 0.0, "EGFR": 9.0})
    assert with_extra["genes"] == ["GAPDH", "MYC", "TP53"]
    assert 9.0 not in with_extra["expression"]
    (hepg2 / "mean_delta_global.json").write_text(json.dumps({"GAPDH": 0.1, "EGFR": 0.2}), encoding="utf-8")
    cellgemma._cached_json.cache_clear()
    assert cellgemma.bundled_cover("hepg2") is None
    assert cellgemma.first_uncovered_gene("hepg2") == "EGFR"
    with pytest.raises(InputError, match="EGFR"):
        cellgemma.build_control_document("hepg2", {"GAPDH": 1.0})
    assert cellgemma.prefer_gene_id(
        "CCN1",
        {"CCN1": ["HGNC:2654"]},
        {},
        {"CCN1": ["HGNC:1578"]},
    ) == "HGNC:2654"
    assert cellgemma.prefer_gene_id("SARS", {}, {"SARS": ["HGNC:10537", "HGNC:17697"]}, {}) is None
    assert cellgemma.library_log1p(0.0, 4.0, 4.0) == 0.0
    assert cellgemma.library_log1p(3.0, 4.0, 8.0) == pytest.approx(math.log1p(6.0))
    with pytest.raises(InputError, match="expected count"):
        cellgemma.library_log1p(-1.0, 4.0, 4.0)


def test_the_picker_offers_cellgemma_for_a_ligand_and_a_protein(tmp_path):
    assert catalogue_methods.BY_KEY["cellgemma"].operation == "compute"
    assert "real control_file whose genes match that decoder's mean shift" in cellgemma.SCREEN.missing_input
    for kind in ("ligand", "protein"):
        choice, = screen_selection.plan(tmp_path, kind, available={"cellgemma": True})
        assert choice.method.inputs == ("cellgemma.json",)
        assert not choice.applicable
        assert choice.performance["source"].startswith("https://huggingface.co/google/cellgemma-e4b")
