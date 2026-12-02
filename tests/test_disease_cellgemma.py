"""CellGemma's prompt, perturbation formats and local result check."""

import hashlib
import json
import math
import subprocess
import sys
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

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
            "prompt_token_count": 120,
            "generated_token_count": 6,
            "ended_with_stop_token": True,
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
    assert result["expected_revision"] == cellgemma.REVISION and result["revision"] is None
    assert result["revision_source"] == "unverified"
    assert [row["symbol"] for row in result["genes"]] == ["GAPDH", "MYC"]
    assert result["up_count"] == 1 and result["down_count"] == 1
    assert result["first_gene"] == "GAPDH" and result["first_lfc"] == 1.0
    assert "TP53" not in result["text"]
    lines = " ".join(screen_board.catalogue_result_lines("cellgemma", result))
    assert "named 1 upregulated and 1 downregulated" in lines
    assert "small-molecule assay decoder" in lines
    assert "excluded 1 output item" in lines
    assert "first named gene was GAPDH (upregulated)" in lines
    assert "does not match" not in lines


def _worker_result(text, *, ended=True, generated=8, matched=True):
    settings = {"prompt_sha256": "0" * 64, "do_sample": True, "temperature": 0.7,
                "max_new_tokens": 12, "top_k": 64, "top_p": 0.95}
    allowed = {"ALPHA", "BETA"}
    rows, discarded = cellgemma._expected_rows(text, allowed)
    payload = {
        **settings, "text": text, "prompt_token_count": 32, "generated_token_count": generated,
        "ended_with_stop_token": ended, "discarded_token_count": discarded,
        "genes": [
            {"symbol": gene, "direction": direction, "model_rank": rank,
             "predicted_expression": 1.75, "predicted_lfc": -0.25}
            for direction, gene, rank in rows
        ],
    }
    job = {**settings, "decoder_matches_perturbations": matched, "genes": ["ALPHA", "BETA"],
           "control_expression": [2.0, 2.0]}
    return cellgemma._check_worker_payload(job, payload)


@pytest.mark.parametrize(("text", "discarded"), [("", 0), ("+UNKNOWN noise", 2)])
def test_empty_or_unrecognized_samples_are_untested(text, discarded):
    result = _worker_result(text)
    assert result["status"] == "untested" and "remains unknown" in result["blocker"]
    assert result["discarded_token_count"] == discarded and result["distinct_gene_count"] == 0


@pytest.mark.parametrize(("ended", "generated", "matched", "reason"), [
    (False, 12, True, "output limit"),
    (False, 8, True, "without an end token"),
    (True, 8, False, "assay family"),
])
def test_incomplete_or_unmatched_lists_preserve_mentions_only(ended, generated, matched, reason):
    result = _worker_result("+ALPHA -BETA", ended=ended, generated=generated, matched=matched)
    assert result["status"] == "partial" and reason in result["blocker"]
    assert result["genes"] == [{"direction": "up", "symbol": "ALPHA", "model_rank": 0},
                               {"direction": "down", "symbol": "BETA", "model_rank": 0}]
    assert "withheld" in result["blocker"]
    # A real end token can also occur in the last available position.
    assert _worker_result("+ALPHA", generated=12)["status"] == "reported"


@pytest.mark.parametrize(("last_token", "matched", "control_match", "ended"), [
    (44, True, True, False), (2, False, None, True), (3, False, True, True), (3, True, False, True),
])
def test_worker_checks_last_generated_token_and_skips_unsupported_decoder(tmp_path, monkeypatch,
                                                                         last_token, matched, control_match, ended):
    import torch

    from rfproteina.disease import cellgemma_infer

    class Inputs(dict):
        def to(self, _device):
            return self

    class Tokenizer:
        eos_token_id, pad_token_id, unk_token_id = 2, 0, 99

        def __call__(self, *_args, **_kwargs):
            return Inputs(input_ids=torch.tensor([[1, 9]]))

        def convert_tokens_to_ids(self, token):
            assert token == "<turn|>"
            return 3

        def decode(self, tokens, **_kwargs):
            assert tokens.tolist() == [5, last_token]
            return "+ALPHA"

    # Only token IDs are replayed. The decoder weights do not exist in this fixture.
    model = SimpleNamespace(device="cpu", generate=lambda **_: torch.tensor([[1, 9, 5, last_token]]))
    monkeypatch.setitem(sys.modules, "transformers", SimpleNamespace(
        AutoModelForCausalLM=SimpleNamespace(from_pretrained=lambda *_a, **_k: SimpleNamespace(eval=lambda: model)),
        AutoTokenizer=SimpleNamespace(from_pretrained=lambda *_a, **_k: Tokenizer()),
    ))
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    decoder = tmp_path / "decoders" / "test"
    decoder.mkdir(parents=True)
    (decoder / "config.json").write_text('{"input_dim":12,"hidden_dims":[4]}')
    job = {"dataset": "test", "decoder_matches_perturbations": matched, "control_assay_matched": control_match,
           "prompt": "fixture", "prompt_sha256": "a" * 64,
           "genes": ["ALPHA"], "control_expression": [1.0], "baseline": [1.0], "seed": 0,
           "max_new_tokens": 2, "top_p": 0.95, "top_k": 64, "temperature": 0.7, "do_sample": True}
    payload = cellgemma_infer.predict(tmp_path, job)
    assert payload["ended_with_stop_token"] is ended and payload["generated_token_count"] == 2
    assert payload["genes"] == [{"symbol": "ALPHA", "model_rank": 0, "direction": "up"}]
    assert cellgemma._check_worker_payload(job, payload)["status"] == "partial"


@pytest.mark.parametrize(("ended", "generated"), [(None, 8), (True, 0), (True, 13), (False, True)])
def test_malformed_generation_metadata_cannot_report_a_response(ended, generated):
    with pytest.raises(InputError, match="generation counts"):
        _worker_result("+ALPHA", ended=ended, generated=generated)


def test_repeated_mentions_do_not_create_independent_or_unambiguous_estimates():
    result = _worker_result("+ALPHA +ALPHA -ALPHA +BETA")
    assert result["status"] == "partial"
    assert (result["up_count"], result["down_count"], result["distinct_gene_count"]) == (3, 1, 2)
    assert (result["repeated_gene_count"], result["conflicting_gene_count"]) == (1, 1)
    assert [row["model_rank"] for row in result["genes"]] == [0, 1, 0, 2]
    assert all("predicted_lfc" not in row for row in result["genes"][:-1])
    assert result["genes"][-1]["predicted_lfc"] == -0.25


@pytest.mark.parametrize("override", [{"dataset": []}, {"perturbations": [{"kind": {}}]}])
def test_invalid_manifest_field_types_leave_picker_usable(tmp_path, monkeypatch, override):
    model = tmp_path / "model"
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _snapshot(model)
    _manifest(tmp_path, **override)
    choice, = screen_selection.plan(tmp_path, "ligand", available={"cellgemma": True})
    assert not choice.applicable and ("dataset" in choice.reason or "field" in choice.reason)


def test_truncated_worker_result_survives_cli_mcp_and_picker_history(tmp_path, monkeypatch):
    from rfproteina.disease import catalogue_history, cli, mcp_api, ui

    model = tmp_path / "model"
    _snapshot(model)
    _manifest(tmp_path)
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\ncompound_01\tC\n")
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: {"cellgemma": True})
    # Exercise the real local subprocess contract without sampling model weights in CI.
    worker = tmp_path / "worker.py"
    worker.write_text(
        "import json, sys\nfrom pathlib import Path\n"
        "job = json.loads(Path(sys.argv[sys.argv.index('--job') + 1]).read_text())\n"
        "payload = {k: job[k] for k in ('prompt_sha256','do_sample','temperature','max_new_tokens','top_k','top_p')}\n"
        "payload.update(text='+GAPDH', prompt_token_count=120, generated_token_count=job['max_new_tokens'], "
        "ended_with_stop_token=False, discarded_token_count=0, genes=[dict(symbol='GAPDH', direction='up', "
        "model_rank=0, predicted_expression=4.25, predicted_lfc=1.25)])\n"
        "Path(sys.argv[sys.argv.index('--out') + 1]).write_text(json.dumps(payload))\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(cellgemma, "inference_python", lambda: Path(sys.executable))
    monkeypatch.setattr(cellgemma, "worker_path", lambda: worker)
    assert cli.main(["--screen", str(tmp_path), "--screen-method", "cellgemma", "--screen-candidate", "compound_01",
                     "--log-file", str(tmp_path / "screen.log")]) == 0
    selection = json.loads((tmp_path / "screen.json").read_text())["method_selection"]
    saved = selection["prepared_measurements"]["cellgemma"]
    assert saved["status"] == "partial" and saved["first_lfc"] is None
    assert saved["genes"] == [{"direction": "up", "symbol": "GAPDH", "model_rank": 0}]
    scope = {"directory": str(tmp_path)}
    candidate, = mcp_api.call_tool("plan_screening", scope)["candidates"]
    result, = mcp_api.call_tool("run_selected_screens", {
        **scope, "candidate_id": candidate["id"], "methods": ["cellgemma"],
    })["results"]
    assert result["status"] == "partial" and result["measurement"]["genes"] == saved["genes"]
    session = ui.BrowserSession()
    session.note_validation_runs([tmp_path], standalone=True)
    selected = f"{ui.VALIDATION_CANDIDATE_FIELD}={candidate['id']}"
    session.run_results_action(ui.VALIDATION_SCOPE_ACTION, [selected])
    session.run_results_action(ui.SCREENING_ACTION, [selected, f"{ui.SCREENING_FIELD}=cellgemma"])
    receipt, = catalogue_history.latest(tmp_path, candidate["id"])
    assert receipt["status"] == "partial"
    worker.unlink()
    restored = ui.BrowserSession()
    restored.note_validation_runs([tmp_path], standalone=True)
    restored.run_results_action(ui.VALIDATION_SCOPE_ACTION, [selected])
    page = restored.done_page()
    assert "Expression estimates were withheld" in page and receipt["recorded_at"] in page


def test_legacy_receipts_identify_an_empty_result_and_an_unverified_stop():
    previous = {"status": "reported", "dataset": "tahoe", "control_source": "bundled cell 0"}
    empty = screen_board.catalogue_result_lines("cellgemma", {**previous, "up_count": 0, "down_count": 0})
    assert "remains unknown" in " ".join(empty)
    lines = screen_board.catalogue_result_lines("cellgemma", {
        **previous, "up_count": 1, "down_count": 0, "first_gene": "ALPHA", "first_direction": "upregulated",
        "first_lfc": -0.25, "decoder_matches_perturbations": True, "generated_token_count": 8192,
        "max_new_tokens": 8192, "perturbation_count": 1, "perturbation_kinds": "small_molecule",
    })
    reading = " ".join(lines)
    assert "1 entry (small molecule)" in reading and "entire output allowance" in reading
    assert "did not capture" in reading and "-0.25" not in reading


def test_residual_sign_and_change_from_a_supplied_profile_remain_separate():
    record = {
        **_worker_result("+ALPHA"), "control_source": "supplied control file", "dataset": "test",
        "first_gene": "ALPHA", "first_direction": "upregulated", "first_lfc": -0.25,
        "decoder_matches_perturbations": True,
    }
    reading = " ".join(screen_board.catalogue_result_lines("cellgemma", record))
    assert "ALPHA (upregulated) relative to the typical response" in reading
    assert "from the supplied control profile was -0.25 on the normalized log-expression scale" in reading
    assert "Its source determines" in reading


@pytest.mark.parametrize(("metadata", "qualifier"), [
    ({"control_assay_matched": False}, "control as unmatched"),
    ({"dataset": "norman", "perturbation_kinds": "gene_knockdown, gene_knockdown"}, "gene activation"),
])
def test_older_receipt_hides_numbers_outside_decoder_scope(metadata, qualifier):
    receipt = {
        "status": "reported", "dataset": "sciplex", "control_source": "a documented reference profile",
        "control_source_sha256": "1" * 64, "ended_with_stop_token": True, "decoder_matches_perturbations": True,
        "up_count": 1, "down_count": 0, "first_gene": "ALPHA", "first_direction": "upregulated",
        "first_lfc": 17.25, **metadata,
    }
    lines = " ".join(screen_board.catalogue_result_lines("cellgemma", receipt))
    assert qualifier in lines and "ALPHA" in lines and "17.25" not in lines


def test_norman_knockdown_keeps_only_signed_mentions(tmp_path, monkeypatch):
    import shutil

    model = tmp_path / "model"
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _snapshot(model)
    shutil.copytree(model / "decoders" / "k562", model / "decoders" / "norman")
    (tmp_path / "control.json").write_text('{"genes":["MYC","TP53","GAPDH"],"expression":[1,1,1]}')
    settings = {"candidate_id": "scope-check", "dataset": "norman", "control_file": "control.json",
                "perturbations": [{"kind": "gene_knockdown", "gene": "MYC"}]}
    job = cellgemma.prepare_job(tmp_path, settings)
    assert job["decoder_matches_perturbations"] is False and job["decoder_family_label"] == "gene-activation"
    assert "gene activation" in " ".join(cellgemma.expression_scope_issues(job))


def test_model_revision_requires_consistent_current_download_records(tmp_path):
    snapshot = tmp_path / "model"
    _snapshot(snapshot)
    files = cellgemma._snapshot_files(snapshot, "tahoe")
    assert "model.safetensors" in files and "decoders/tahoe/model.safetensors" in files
    assert "decoders/k562/model.safetensors" not in files
    assert cellgemma._download_revision(snapshot, files) is None
    metadata = snapshot / ".cache" / "huggingface" / "download"
    for name, info in files.items():
        path = metadata / f"{name}.metadata"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"{cellgemma.REVISION}\n{'a' * 64}\n{info.st_mtime + 1}\n", encoding="ascii")
    assert cellgemma._download_revision(snapshot, files) == cellgemma.REVISION
    shard = metadata / "model.safetensors.metadata"
    shard.write_text(f"{'b' * 40}\n{'a' * 64}\n{files['model.safetensors'].st_mtime + 1}\n")
    assert cellgemma._download_revision(snapshot, files) is None
    shard.write_text(f"{cellgemma.REVISION}\n{'a' * 64}\n0\n")
    assert cellgemma._download_revision(snapshot, files) is None


def test_replacing_decoder_during_screen_invalidates_result(tmp_path, monkeypatch):
    from tests.test_cellgemma_ligand_nomination import _worker

    snapshot = tmp_path / "model"
    _snapshot(snapshot)
    monkeypatch.setenv("CELLGEMMA_MODEL", str(snapshot))
    _manifest(tmp_path)
    decoder = snapshot / "decoders" / "tahoe" / "model.safetensors"
    # Simulate a filesystem that reports identical metadata for both same-length writes.
    initial_stats = cellgemma._snapshot_files(snapshot, "tahoe")
    monkeypatch.setattr(cellgemma, "_snapshot_files", lambda root, dataset: initial_stats)
    _worker(tmp_path, monkeypatch, edit=lambda: decoder.write_bytes(b"updated"))
    receipt = cellgemma.SCREEN.run(tmp_path, "compound_01")
    assert receipt["status"] == "untested" and "model file changed" in receipt["blocker"]
    assert "genes" not in receipt


def test_worker_loads_only_the_fingerprinted_decoder_bytes(tmp_path):
    import safetensors.torch
    import torch

    from rfproteina.disease.cellgemma_infer import _load_decoder_weights

    weights = tmp_path / "model.safetensors"
    original = safetensors.torch.save({"weight": torch.tensor([1.0])})
    weights.write_bytes(original)
    job = {"decoder_weights_sha256": hashlib.sha256(original).hexdigest(), "decoder_weights_size": len(original)}
    assert _load_decoder_weights(weights, job)["weight"].item() == 1.0
    weights.write_bytes(safetensors.torch.save({"weight": torch.tensor([2.0])}))
    assert weights.stat().st_size == len(original)
    with pytest.raises(ValueError, match="model file changed"):
        _load_decoder_weights(weights, job)
    assert _load_decoder_weights(weights, {})["weight"].item() == 2.0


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
    assert "installed reference" in cellgemma.SCREEN.missing_input and "control_file" in cellgemma.SCREEN.missing_input
    for kind in ("ligand", "protein"):
        choice, = screen_selection.plan(tmp_path, kind, available={"cellgemma": True})
        assert choice.method.inputs == ("cellgemma.json",)
        assert choice.method.workload == "Local model inference on CPU or GPU"
        assert not choice.applicable
        assert choice.performance["source"].startswith("https://huggingface.co/google/cellgemma-e4b")
