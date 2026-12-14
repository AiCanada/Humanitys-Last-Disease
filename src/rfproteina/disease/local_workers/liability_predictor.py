"""Preserve every released classifier's call and confidence in that call."""

import contextlib
import io
import json
import pickle
import sys
from collections.abc import Iterator
from pathlib import Path

from rdkit import Chem, rdBase

sys.path.insert(0, str(Path("source").resolve()))
from LiabilityPredictor import assay_liability_calculator as native

NAMES = {
    "Firefly Luciferase interference": "firefly", "Nano Luciferase interference": "nano",
    "Redox interference": "redox", "Thiol interference": "thiol",
    "AmpC β-lactamase aggregation": "ampc", "Cysteine protease cruzain aggregation": "cruzain",
}


def predict(rows: list[dict]) -> Iterator[dict]:
    models = {}
    for filename, label in native.MODEL_DICT.items():
        with (Path(native.__file__).parent / "models/assay_inter" / filename).open("rb") as handle:
            models[label] = pickle.load(handle)
    for row in rows:
        if Chem.MolFromSmiles(row["value"]) is None:
            yield {"index": row["index"], "unsupported": True}
            continue
        values = {}
        for label, model in models.items():
            call, confidence, _ = native.run_prediction(model, None, row["value"], calculate_ad=False)
            name = NAMES[label]
            values[name + "_call"] = native.OUTCOME_DICT[label][int(call)]
            values[name + "_confidence_percent"] = round(float(confidence.item()) * 100, 2)
        yield {"index": row["index"], "values": values}


def reference() -> Iterator[dict]:
    with rdBase.BlockLogs():
        invalid, = predict([{"index": 0, "value": "invalid"}])
        if not invalid.get("unsupported"):
            raise ValueError("Accepted invalid SMILES")
    for value in ("CCO", "CC(=O)Oc1ccccc1C(=O)O", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"):
        with contextlib.redirect_stdout(io.StringIO()):
            results = native.main(value, **dict.fromkeys(NAMES, True))
        expected = {}
        for label, call, confidence, domain, _ in results:
            if domain != "NA":
                raise ValueError("Unexpected applicability data")
            expected[NAMES[label] + "_call"] = call
            expected[NAMES[label] + "_confidence_percent"] = float(confidence.rstrip("%"))
        yield {"value": value, "kind": "ligand", "expected": expected}


if __name__ == "__main__":
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
