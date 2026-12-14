"""Isolated BBBScope MACCS inference and upstream Streamlit regression cases."""

import csv
import gzip
import json
import os
import pickle
import sys
from collections.abc import Iterator
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator

ROOT = Path("source/models")


def predict(rows: list[dict]) -> Iterator[dict]:
    RDLogger.DisableLog("rdApp.*")
    with gzip.open(ROOT / "rf_maccs.pkl.gz", "rb") as stream:
        model = pickle.load(stream)
    columns = np.load(ROOT / "columns_maccs.npy")
    references = np.load(ROOT / "ad_train_morgan.npy")
    with (ROOT / "ad_train_molecules.csv").open() as stream:
        labels = [int(row["label"]) for row in csv.DictReader(stream)]
    if len(references) != len(labels) or len(labels) != 6235 or list(model.classes_) != [0, 1]:
        raise ValueError("Inconsistent BBBScope assets")
    packed = np.packbits(np.unpackbits(references, axis=1), axis=1, bitorder="little")
    vectors = [DataStructs.CreateFromBinaryText(row.tobytes()) for row in packed]
    morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    mols = [Chem.MolFromSmiles(row["value"]) for row in rows]
    features = np.array([list(MACCSkeys.GenMACCSKeys(mol)) for mol in mols], dtype=float)
    scores = model.predict_proba(features[:, columns])[:, 1]
    for row, mol, score in zip(rows, mols, scores, strict=True):
        sims = DataStructs.BulkTanimotoSimilarity(morgan.GetFingerprint(mol), vectors)
        best = int(np.argmax(sims))
        similarity = sims[best]
        yield {"index": row["index"], "values": {
            "classification": "BBB+" if score >= 0.5 else "BBB\u2212",
            "probability": float(np.round(score, 3)),
            "scope": "In scope" if similarity >= 0.5 else "Edge of scope" if similarity >= 0.30 else "Out of scope",
            "similarity": float(np.round(similarity, 3)),
            "nearest_label": "BBB+" if labels[best] else "BBB\u2212",
        }}


def reference() -> Iterator[dict]:
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(Path("source/BBBScope.py").resolve()), default_timeout=90).run()
    values = []
    for group in app.selectbox[0].options:
        app.selectbox[0].select(group).run()
        app.button[0].click().run()
        values.extend(app.text_area[0].value.splitlines())
    with Path("source/example.csv").open() as stream:
        values.extend(row["Smiles"] for row in csv.DictReader(stream))
    app.checkbox[0].uncheck()
    app.text_area[0].input("\n".join(values)).run()
    app.button[1].click().run()
    if app.exception or not app.dataframe:
        raise RuntimeError("Native Streamlit app failed")
    for value, row in zip(values, app.dataframe[0].value.to_dict("records"), strict=True):
        if row["Smiles"] != value:
            raise ValueError("Native attribution mismatch")
        yield {"value": value, "kind": "ligand", "expected": {
            "classification": row["Prediction"], "probability": row["P(BBB+)"], "similarity": row["Similarity"],
            "scope": row["Scope"], "nearest_label": row["Its label"],
        }}


if __name__ == "__main__":
    # The released forest uses n_jobs=-1. Accumulate trees in a fixed order in both
    # the reference app and the worker so that three-decimal ties round identically.
    os.environ["LOKY_MAX_CPU_COUNT"] = "1"
    json.dump(list(reference() if "--reference" in sys.argv else predict(json.load(sys.stdin))), sys.stdout,
              allow_nan=False)
