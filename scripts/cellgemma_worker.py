#!/usr/bin/env python3
"""Run one CellGemma prediction in the snapshot's own environment.

    python scripts/cellgemma_worker.py --check-installation
    python scripts/cellgemma_worker.py --check-config --model-dir SNAPSHOT
    python scripts/cellgemma_worker.py --model-dir SNAPSHOT --job job.json --out out.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path


def _check_installation() -> int:
    try:
        import safetensors.torch  # noqa: F401
        import torch  # noqa: F401
        from transformers.models.gemma4.modeling_gemma4 import Gemma4ForCausalLM
    except Exception as exc:
        print(f"The CellGemma environment cannot import Gemma 4: {type(exc).__name__}", file=sys.stderr)
        return 1
    if Gemma4ForCausalLM is None:
        print("The CellGemma environment has no Gemma4ForCausalLM.", file=sys.stderr)
        return 1
    return 0


def _check_config(model_dir: Path) -> int:
    try:
        from transformers import AutoConfig

        config = AutoConfig.from_pretrained(model_dir, local_files_only=True)
    except Exception as exc:
        print(f"The local snapshot could not be read: {type(exc).__name__}", file=sys.stderr)
        return 1
    if getattr(config, "model_type", "") != "gemma4_text":
        print("The local snapshot is not a gemma4_text model.", file=sys.stderr)
        return 1
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-installation", action="store_true")
    parser.add_argument("--check-config", action="store_true")
    parser.add_argument("--model-dir", type=Path)
    parser.add_argument("--job", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    if args.check_installation:
        return _check_installation()
    if args.model_dir is None:
        print("Supply --model-dir.", file=sys.stderr)
        return 1
    if args.check_config:
        return _check_config(args.model_dir)
    if args.job is None or args.out is None:
        print("Supply --job and --out.", file=sys.stderr)
        return 1
    root = Path(__file__).resolve().parent.parent
    infer_path = root / "src" / "rfproteina" / "disease" / "cellgemma_infer.py"
    try:
        import importlib.util

        spec = importlib.util.spec_from_file_location("cellgemma_infer", infer_path)
        if spec is None or spec.loader is None:
            raise RuntimeError("The CellGemma runner could not be loaded.")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        job = json.loads(args.job.read_text(encoding="utf-8"))
        if hashlib.sha256(job["prompt"].encode("utf-8")).hexdigest() != job["prompt_sha256"]:
            raise ValueError("The CellGemma prompt changed before tokenization.")
        payload = module.predict(args.model_dir, job)
        args.out.write_text(json.dumps(payload, allow_nan=False), encoding="utf-8")
    except Exception as exc:
        message = str(exc).replace(str(args.model_dir), "the local snapshot")
        print(message.splitlines()[-1][:300] if message else type(exc).__name__, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
