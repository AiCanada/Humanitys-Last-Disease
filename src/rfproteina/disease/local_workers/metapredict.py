"""Execute the native V3 CPU model and preserve its residue order."""

import json
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

import metapredict
import protfasta

TESTS = Path("source/metapredict/tests")


def predict(sequence: str) -> dict:
    values = metapredict.predict_disorder(sequence, version="3", device="cpu", round_values=False,
                                         return_numpy=True, show_progress_bar=False)
    if len(values) != len(sequence):
        raise ValueError("Native disorder vector has the wrong length")
    return {"length": len(sequence), "disorder": values.tolist()}


def reference() -> Iterator[dict]:
    test = TESTS / "test_ground_truth_regression.py"
    subprocess.run([sys.executable, "-I", "-m", "pytest", "-q", "--import-mode=importlib",
                    "-p", "no:cacheprovider", test], check=True, stdout=sys.stderr)
    path = TESTS / "input_data/ground_truth_500_seqs.fasta"
    data = protfasta.read_fasta(str(path), invalid_sequence_action="convert")
    seqs = list(data.values())[:5]
    for value in seqs:
        yield {"value": value, "kind": "protein", "expected": predict(value)}


if __name__ == "__main__":
    if "--reference" in sys.argv:
        result = list(reference())
    else:
        result = [{"index": row["index"], "values": predict(row["value"])} for row in json.load(sys.stdin)]
    json.dump(result, sys.stdout, allow_nan=False)
