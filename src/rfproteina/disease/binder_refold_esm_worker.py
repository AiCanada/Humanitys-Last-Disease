"""Run inside ESMFold2's own environment on one serialized protein complex."""

import json
import os
import sys
from pathlib import Path


def main() -> None:
    model_dir = Path(sys.argv[1])
    os.environ["ESMCFOLD_CCD_PATH"] = str(model_dir / "ccd.pkl")

    import numpy as np
    import torch
    from esm.models.esmfold2 import ESMFold2InputBuilder, EsmFold2Model, ProteinInput, StructurePredictionInput

    request = json.loads(Path("request.json").read_text(encoding="utf-8"))
    model = EsmFold2Model.from_pretrained(str(model_dir), device="cpu").eval().to(dtype=torch.float32)
    proteins = [ProteinInput(id=chain, sequence=seq) for chain, seq in request["chains"].items()]
    with torch.inference_mode():
        result = ESMFold2InputBuilder().fold(
            model,
            StructurePredictionInput(sequences=proteins),
            **request["sampling"],
        )
    if isinstance(result, list):
        (result,) = result
    Path("prediction.cif").write_text(result.complex.to_mmcif(), encoding="utf-8")
    np.savez_compressed("confidence.npz", pae=result.pae.detach().float().cpu().numpy())
    Path("confidence.json").write_text(json.dumps({"iptm": float(result.iptm)}), encoding="utf-8")


if __name__ == "__main__":
    main()
