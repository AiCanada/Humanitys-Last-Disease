#!/usr/bin/env python3
"""Download the full CellGemma snapshot and the environment that runs it.

The download is the whole ``google/cellgemma-e4b`` repository at the pinned
revision: the language-model shards, the tokenizer, every dataset decoder,
the bundled control cells and the knowledge-graph sentences. No file pattern
is excluded.

The laptop GPU in this checkout's usual machine has 8 GB, which cannot hold
the bfloat16 weights, so the runner keeps the model in system memory and uses
only a slice of the GPU when one is present.

    python scripts/install_cellgemma.py
    python scripts/install_cellgemma.py --have
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

from rfproteina.disease.cellgemma import REPO_ID, REVISION, feature_files, weights_present


def _unquote(value: str) -> str:
    text = value.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {"'", '"'}:
        return text[1:-1]
    return text


def _ensure_data_path() -> None:
    if os.environ.get("DATA_PATH", "").strip():
        return
    env_file = Path(__file__).resolve().parent.parent / ".env.local"
    if not env_file.is_file():
        raise SystemExit("DATA_PATH is unset and .env.local does not name one.")
    for raw in env_file.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        if key.strip() == "DATA_PATH":
            os.environ["DATA_PATH"] = _unquote(value)
            return
    raise SystemExit("DATA_PATH is unset and .env.local does not name one.")


def _root() -> Path:
    return Path(os.environ["DATA_PATH"]) / "cellgemma"


def _snapshot() -> Path:
    return _root() / "cellgemma-e4b"


def _python(root: Path) -> Path:
    for relative in (Path("venv") / "bin" / "python", Path("venv") / "Scripts" / "python.exe"):
        path = root / relative
        if path.is_file():
            return path
    raise SystemExit("The CellGemma environment has no interpreter.")


def _have(root: Path) -> int:
    snapshot = root / "cellgemma-e4b"
    present = weights_present(snapshot)
    python = root / "venv" / "bin" / "python"
    print(f"snapshot   {snapshot}")
    print(f"weights    {'present' if present else 'absent'}")
    print(f"python     {'present' if python.is_file() else 'absent'}")
    if present:
        total = sum(path.stat().st_size for path in snapshot.rglob("*") if path.is_file())
        print(f"bytes      {total}")
    return 0 if present and python.is_file() else 1


def _download(snapshot: Path) -> None:
    from huggingface_hub import snapshot_download

    snapshot.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {REPO_ID} at {REVISION}")
    snapshot_download(repo_id=REPO_ID, revision=REVISION, local_dir=str(snapshot))
    missing = [name for name in feature_files(snapshot) if not (snapshot / name).is_file()]
    if missing or not weights_present(snapshot):
        raise SystemExit("The snapshot is missing a decoder or a weight shard: " + ", ".join(missing[:8]))
    print(f"ready  {snapshot}")


def _venv(root: Path) -> Path:
    uv = shutil.which("uv")
    if uv is None:
        raise SystemExit("uv is not on PATH, so the CellGemma environment cannot be created.")
    python = root / "venv" / "bin" / "python"
    if not python.is_file():
        subprocess.run([uv, "venv", "--python", "3.12", str(root / "venv")], check=True)
        python = _python(root)
    packages = [
        "torch",
        "transformers>=5.18,<6",
        "accelerate",
        "safetensors",
    ]
    command = [uv, "pip", "install", "--python", str(python), *packages]
    if shutil.which("nvidia-smi") is None:
        command.extend(["--index-url", "https://download.pytorch.org/whl/cpu"])
    print("installing the CellGemma runtime")
    subprocess.run(command, check=True)
    return python


def _check(python: Path, snapshot: Path) -> None:
    worker = Path(__file__).resolve().parent / "cellgemma_worker.py"
    env = os.environ.copy()
    env["PYTHONPATH"] = str(Path(__file__).resolve().parent.parent / "src")
    env["HF_HUB_OFFLINE"] = "1"
    for args in (
        ["--check-installation"],
        ["--check-config", "--model-dir", str(snapshot)],
    ):
        finished = subprocess.run([str(python), "-I", str(worker), *args], env=env, check=False)
        if finished.returncode != 0:
            raise SystemExit("The CellGemma environment cannot read the local snapshot.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--have", action="store_true", help="report the snapshot and the environment, then stop")
    args = parser.parse_args(argv)
    _ensure_data_path()
    root = _root()
    if args.have:
        return _have(root)
    _download(_snapshot())
    python = _venv(root)
    _check(python, _snapshot())
    print("CellGemma is installed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
