"""Compare the corrected Pro release with its CLI. No fallback to legacy weights."""

import json
import os
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

os.environ["OUTDATED_IGNORE"] = "1"
MODEL = Path("source/pretrained_models/AmesFormer-Pro.pt").resolve()


def reference() -> Iterator[dict]:
    values = ["CCO", "c1ccccc1"]
    command = [str(Path(sys.executable).with_name("inference")), "--name", "AmesFormer-Pro"]
    for value in values:
        command.extend(["--smiles", value])
    output = json.loads(subprocess.check_output(command, cwd="source", timeout=90))
    for value, result in zip(values, output, strict=True):
        if value != result["smiles"]:
            raise ValueError("AmesFormer CLI changed input order")
        yield {"value": value, "kind": "ligand", "expected": {"ames_probability": result["probability"]}}


def predict(rows: list[dict]) -> Iterator[dict]:
    from graphormer.predict import predict_smiles

    output = predict_smiles([r["value"] for r in rows], MODEL, device="cpu")
    for row, result in zip(rows, output, strict=True):
        if result["smiles"] != row["value"]:
            raise ValueError("Unmatched AmesFormer prediction")
        yield {"index": row["index"], "values": {"ames_probability": result["probability"]}}


if __name__ == "__main__":
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
