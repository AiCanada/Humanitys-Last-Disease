"""Run CarcPNU's published two-branch model on CPU, retaining each branch."""

import hashlib
import json
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path("source/scripts").resolve()))
import model_io

ASSETS = Path("CarcPNU-reproducibility-v1.0.0")
UPSTREAM = Path("upstream")


def native(values: list[str] | np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    graph = model_io.graph_scores(values, ASSETS, UPSTREAM, device="cpu")
    fingerprint = model_io.fingerprint_scores(values, ASSETS, "PNU", device="cpu")
    return graph, fingerprint


def scores(graph: np.ndarray, fp: np.ndarray) -> Iterator[dict]:
    # Keep predict.py's ensemble output alongside the matched experiment's individual runs.
    if graph.shape != (5, len(fp), 4) or fp.shape != (len(fp), 4) or list(model_io.ORGANS) != [
        "liver", "lung", "stomach", "breast",
    ]:
        raise ValueError("Unexpected CarcPNU seed or organ layout")
    for i, g in enumerate(graph.mean(0)):
        values = {
            organ + "_" + key: float(value) for j, organ in enumerate(model_io.ORGANS)
            for key, value in (("graph", g[j]), ("fingerprint", fp[i, j]), ("score", .25 * g[j] + .75 * fp[i, j]))
        }
        seeds = {}
        for seed, run in enumerate(graph[:, i], start=42):
            scores_by_organ = {}
            for j, organ in enumerate(model_io.ORGANS):
                score = float(run[j])
                scores_by_organ[organ + "_graph"] = score
                scores_by_organ[organ + "_score"] = .25 * score + .75 * float(fp[i, j])
            seeds[str(seed)] = scores_by_organ
        yield {**values, "seed_scores": seeds}


def reference() -> Iterator[dict]:
    subprocess.run(["git", "-C", str(UPSTREAM), "diff", "--quiet", "HEAD"], check=True)
    with Path(f"{ASSETS}.zip").open("rb") as archive:
        if hashlib.file_digest(archive, "md5").hexdigest() != "ba538f8d050e7c7c1af0097f75fa7470":
            raise ValueError("Invalid Zenodo archive")
    checks = (ASSETS / "SHA256SUMS.txt").read_text().splitlines()
    if not checks:
        raise ValueError("Missing release checksums")
    for line in checks:
        expected, name = line.split("  ", 1)
        if hashlib.sha256((ASSETS / name).read_bytes()).hexdigest() != expected:
            raise ValueError("Mismatched release file")
    with np.load(ASSETS / "inputs/test_inputs.npz") as test, np.load(
        ASSETS / "inputs/historical_predictions.npz"
    ) as historical:
        smiles, original = test["smiles"], test["graph"]
        graph, fp = native(smiles)
        if graph.shape != (5, 454, 4) or fp.shape != (454, 4):
            raise ValueError("Incomplete CarcPNU evaluation")
        graph_error = float(np.max(np.abs(graph - original)))
        error = float(np.max(np.abs(.25 * original + .75 * fp[None] - historical["fusion_pnu"])))
        if not (graph_error < 1e-6 and error < 1e-7):
            raise ValueError(f"CarcPNU release mismatch: graph {graph_error}, PNU fusion {error}")
        # Exercise the exported seed order and organ labels against the archived tensor too.
        exported = list(scores(original, fp))
        restored = np.array([[[row["seed_scores"][str(seed)][organ + "_score"] for organ in model_io.ORGANS]
                              for row in exported] for seed in range(42, 47)])
        if not np.max(np.abs(restored - historical["fusion_pnu"])) < 1e-7:
            raise ValueError("CarcPNU seed scores did not reproduce")
    values = ["CCO", "CC(=O)Oc1ccccc1C(=O)O"]
    for value, expected in zip(values, scores(*native(values)), strict=True):
        yield {"kind": "ligand", "value": value, "expected": expected}


def predict(rows: list[dict]) -> Iterator[dict]:
    outputs = scores(*native([r["value"] for r in rows]))
    for row, values in zip(rows, outputs, strict=True):
        yield {"index": row["index"], "values": values}


if __name__ == "__main__":
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
