"""Shared token parsing and the isolated CellGemma worker's inference code."""

from __future__ import annotations

import hashlib
import json
import sys
from collections.abc import Mapping
from pathlib import Path
from types import ModuleType
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from torch import Tensor, nn

FEATURE_WIDTH = 12


def expression_scope_issues(record: Mapping) -> list[str]:
    """Qualify the numeric decoder consistently for workers, receipts and older saved samples."""
    issues = []
    kinds = record.get("perturbation_kinds")
    if record.get("dataset") == "norman" and isinstance(kinds, str) and "gene_knockdown" in kinds.split(", "):
        issues.append("The Norman assay measured gene activation. This sample describes gene knockdown.")
    elif record.get("decoder_matches_perturbations") is False:
        issues.append("The decoder's assay family does not cover every perturbation in this sample.")
    if record.get("control_assay_matched") is False:
        issues.append("The source record marks this control as unmatched. "
                      "A reference from another study or assay may use a different expression scale.")
    return issues


def turn_wrap(prompt: str) -> str:
    """The Gemma 4 turn wrapper. Tokenize this with ``add_special_tokens=False``."""
    if "<" in prompt or ">" in prompt:
        raise ValueError("Pass an unwrapped CellGemma prompt without model control tokens.")
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def ranked_mentions(text: str, allowed: set[str]) -> tuple[list[tuple[str, str, int]], int]:
    """Keep token order, counting ranks separately within each residual direction."""
    rows = []
    counts = {"up": 0, "down": 0}
    discarded = 0
    for token in text.split():
        symbol = token[1:].upper()
        if not token.isascii() or token[0] not in "+-" or not symbol or symbol not in allowed:
            discarded += 1
            continue
        direction = "up" if token[0] == "+" else "down"
        rows.append((direction, symbol, counts[direction]))
        counts[direction] += 1
    return rows, discarded


def parse_genes(text: str, allowed: set[str]) -> tuple[list[str], list[str], int]:
    """Split a generation into known up and down genes, in the model's order."""
    rows, discarded = ranked_mentions(text, allowed)
    return ([gene for direction, gene, _ in rows if direction == "up"],
            [gene for direction, gene, _ in rows if direction == "down"], discarded)


def _decoder_class(torch: ModuleType) -> type[nn.Module]:
    class _Decoder(torch.nn.Module):
        def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0):
            super().__init__()
            self.input_dim = input_dim
            self.max_exp_arg = max_exp_arg
            self.bn0 = torch.nn.BatchNorm1d(input_dim + 1)
            layers, width = [self.bn0], input_dim + 1
            for hidden in hidden_dims:
                layers += [torch.nn.Linear(width, hidden), torch.nn.ReLU()]
                width = hidden
            self.mlp = torch.nn.Sequential(*layers, torch.nn.Linear(width, 1))

        def forward(self, features: Tensor, control_expression: Tensor) -> Tensor:
            eps = 1e-6
            control = control_expression.view(-1, 1)
            raw = self.mlp(torch.cat([features, control], dim=1))
            safe = control - torch.where(raw >= 0, eps, -eps)
            exponent = (raw / safe).clamp(max=self.max_exp_arg)
            negative = safe * (torch.exp(exponent) - 1.0)
            return torch.where(raw > 0, raw, negative) + eps

    return _Decoder


def _device_map(torch: ModuleType) -> dict:
    """Keep the 8B weights in memory. An 8 GB GPU cannot hold them alone."""
    if not torch.cuda.is_available():
        return {"device_map": {"": "cpu"}}
    total = torch.cuda.get_device_properties(0).total_memory
    if total < 16 * 1024**3:
        return {"device_map": "auto", "max_memory": {0: "6GiB", "cpu": "48GiB"}}
    return {"device_map": "auto"}


def _load_decoder_weights(path: Path, job: dict) -> dict[str, Tensor]:
    import safetensors.torch

    # Standalone jobs written before decoder fingerprints used the snapshot directly.
    if "decoder_weights_sha256" not in job and "decoder_weights_size" not in job:
        return safetensors.torch.load_file(path)
    size = job.get("decoder_weights_size")
    if type(size) is not int or size <= 0:
        raise ValueError("The CellGemma job has no valid decoder weight size.")
    with path.open("rb") as stream:
        raw = stream.read(size + 1)
    if len(raw) != size or hashlib.sha256(raw).hexdigest() != job.get("decoder_weights_sha256"):
        raise ValueError("A CellGemma model file changed during screening. Run this screen again.")
    return safetensors.torch.load(raw)


def predict(model_dir: Path, job: dict) -> dict:
    """Return the generated text and one decoder row per named gene."""
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    dataset = job["dataset"]
    config_path = model_dir / "decoders" / dataset / "config.json"
    decoder_config = json.loads(config_path.read_text(encoding="utf-8"))
    if decoder_config.get("input_dim") != FEATURE_WIDTH:
        raise RuntimeError(f"The {dataset} decoder does not take {FEATURE_WIDTH} features.")
    wrapped = turn_wrap(job["prompt"])
    tokenizer = AutoTokenizer.from_pretrained(model_dir, local_files_only=True)
    model = AutoModelForCausalLM.from_pretrained(
        model_dir,
        local_files_only=True,
        dtype=torch.bfloat16,
        low_cpu_mem_usage=True,
        **_device_map(torch),
    ).eval()
    print("language model loaded", file=sys.stderr, flush=True)
    inputs = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False)
    inputs = inputs.to(model.device)
    end_of_turn = tokenizer.convert_tokens_to_ids("<turn|>")
    if end_of_turn == tokenizer.unk_token_id:
        raise RuntimeError("The tokenizer has no <turn|> token.")
    torch.manual_seed(int(job["seed"]))
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(int(job["seed"]))
    with torch.no_grad():
        outputs = model.generate(
            **inputs,
            max_new_tokens=int(job["max_new_tokens"]),
            do_sample=True,
            temperature=float(job["temperature"]),
            top_k=int(job["top_k"]),
            top_p=float(job["top_p"]),
            pad_token_id=tokenizer.pad_token_id,
            eos_token_id=[tokenizer.eos_token_id, end_of_turn],
        )
    prompt_tokens = int(inputs["input_ids"].shape[1])
    generated_tokens = int(outputs.shape[1] - prompt_tokens)
    ended = generated_tokens > 0 and int(outputs[0, -1]) in (tokenizer.eos_token_id, end_of_turn)
    text = tokenizer.decode(outputs[0, prompt_tokens:], skip_special_tokens=True).strip()
    genes = list(job["genes"])
    ranked, discarded = ranked_mentions(text, set(genes))
    gene_to_index = {gene: index for index, gene in enumerate(genes)}
    baseline = job["baseline"]
    control = job["control_expression"]
    rows = [
        {"symbol": gene, "direction": direction, "model_rank": rank}
        for direction, gene, rank in ranked
    ]
    if ranked and ended and job["decoder_matches_perturbations"] and not expression_scope_issues(job):
        decoder = _decoder_class(torch)(decoder_config["input_dim"], decoder_config["hidden_dims"])
        weights = model_dir / "decoders" / dataset / "model.safetensors"
        decoder.load_state_dict(_load_decoder_weights(weights, job))
        decoder.eval()
        task = [0.0] * 7 + [1.0]
        features = []
        controls = []
        up_count = sum(direction == "up" for direction, _, _ in ranked)
        down_count = len(ranked) - up_count
        for direction, gene, rank in ranked:
            features.append(
                [1.0 if direction == "up" else 0.0, float(rank), float(up_count), float(down_count), *task]
            )
            controls.append(float(baseline[gene_to_index[gene]]))
        with torch.no_grad():
            deltas = decoder(torch.tensor(features, dtype=torch.float32), torch.tensor(controls, dtype=torch.float32))
        values = deltas.cpu().numpy().flatten()
        for row, delta in zip(rows, values, strict=True):
            index = gene_to_index[row["symbol"]]
            change = float(delta)
            if change != change or change in (float("inf"), float("-inf")):
                raise RuntimeError("The expression decoder returned a non-finite value.")
            expression = float(baseline[index]) + change
            if expression < 0:
                raise RuntimeError("The expression decoder returned negative expression.")
            row.update({
                "predicted_expression": expression,
                "predicted_lfc": expression - float(control[index]),
            })
    return {
        "prompt_sha256": job["prompt_sha256"],
        "do_sample": True,
        "temperature": job["temperature"],
        "max_new_tokens": job["max_new_tokens"],
        "top_k": job["top_k"],
        "top_p": job["top_p"],
        "prompt_token_count": prompt_tokens,
        "generated_token_count": generated_tokens,
        "ended_with_stop_token": ended,
        "text": text,
        "genes": rows,
        "discarded_token_count": discarded,
    }
