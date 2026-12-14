"""Aiki-Sol v2 canonical deployment model with local ESM configuration and tokenizer."""

import hashlib
import json
import sys
from collections.abc import Iterator
from pathlib import Path

from aikisol import inference

WEIGHTS = Path("aikisol_v2_canonical_147k_full.pt")
inference.ESM2_650M = str(Path("tokenizer").resolve())


def reference() -> Iterator[dict]:
    with WEIGHTS.open("rb") as stream:
        if hashlib.file_digest(stream, "md5").hexdigest() != "92ab0cc77dfaa78a66094dbf9493b38d":
            raise ValueError("Canonical Zenodo checksum mismatch")
    value = "MKLITVLVLALLAVAVAFPV"
    single = inference.predict(value, checkpoint=WEIGHTS)
    if single["normalized_sequence"] != value:
        raise ValueError("The reference chain changed")
    expected = {k: single["prob_" + k] for k in (*inference.STRINGENCY_LABELS, "marginal")}
    yield {"kind": "protein", "value": value, "expected": expected}


def predict(rows: list[dict]) -> Iterator[dict]:
    model = inference.Aikisol.from_pretrained(checkpoint=WEIGHTS, device="cpu")
    sequences = [row["value"] for row in rows]
    # The supplied chain is the measurement target. Never strip a possible tag.
    if any(len(tokens) > model.max_length for tokens in model.tokenizer(sequences)["input_ids"]):
        raise ValueError("Would truncate a chain")
    out = model.predict(sequences, normalize=False, batch_size=1)
    if out.normalized_sequences != sequences:
        raise ValueError("Unexpected normalization")
    for i, row in enumerate(rows):
        scores = {k: float(v[i]) for k, v in out.per_stringency.items()}
        yield {"index": row["index"], "values": {**scores, "marginal": float(out.prob_marginal[i])}}


if __name__ == "__main__":
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
