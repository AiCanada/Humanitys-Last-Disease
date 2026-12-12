"""Run ESMFold2 and OpenDDE v2 in their own local environments."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np

from rfproteina.af3server.request import server_chain_ids
from rfproteina.disease.binder_refold_metrics import chain_sequences, read_prediction_array, score_interface
from rfproteina.disease.screening_tools import data_dir

_ESM_SAMPLING = {"num_loops": 3, "num_sampling_steps": 50, "num_diffusion_samples": 1, "seed": 0, "lm_dropout": 0.3}


def _esm_weights(checkpoint: Path) -> tuple[Path, ...]:
    single = checkpoint / "model.safetensors"
    if single.is_file():
        return (single,)
    try:
        index = json.loads((checkpoint / "model.safetensors.index.json").read_text(encoding="utf-8"))
        names = sorted(set(index["weight_map"].values()))
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
        raise ValueError("esmfold2_weight_index_missing_or_invalid") from error
    if not names or any(not isinstance(name, str) or Path(name).name != name for name in names):
        raise ValueError("esmfold2_invalid_weight_index")
    shards = tuple(checkpoint / name for name in names)
    if any(not path.is_file() for path in shards):
        raise ValueError("esmfold2_checkpoint_shard_missing")
    return shards


def _runtime(method: str) -> tuple[Path, Path]:
    if method == "esmfold2":
        base = data_dir("esmfold2")
        interpreter = "venv/Scripts/python.exe" if os.name == "nt" else "venv/bin/python"
        executable = Path(os.environ.get("ESMFOLD2_PYTHON") or base / interpreter)
        checkpoint = Path(os.environ.get("ESMFOLD2_MODEL_DIR") or base / "ESMFold2")
        if not (checkpoint / "config.json").is_file() or not (checkpoint / "ccd.pkl").is_file():
            raise ValueError("esmfold2_local_model_missing")
        _esm_weights(checkpoint)
    elif method == "opendde":
        executable = Path(
            os.environ.get("OPENDDE_BIN")
            or shutil.which("opendde")
            or Path.home() / ".local/share/rfd4-oracles/opendde-v2/.venv/bin/opendde"
        )
        checkpoint = Path(
            os.environ.get("OPENDDE_CHECKPOINT") or Path.home() / ".cache/opendde/checkpoint/opendde_v2.pt"
        )
        if not checkpoint.is_file():
            raise ValueError("opendde_v2_checkpoint_missing")
    else:
        raise ValueError("unknown_refold_method")
    if not executable.is_file() or not os.access(executable, os.X_OK):
        raise ValueError(f"{method}_runtime_missing")
    return executable.absolute(), checkpoint.resolve()


def installed(method: str) -> bool:
    try:
        _runtime(method)
    except (OSError, ValueError):
        return False
    return True


def _alignments(directory: Path, design: Path, sequences: dict[str, str], binder_chain: str) -> dict[str, Path | None]:
    from rfproteina.disease.binder_refold_boltz import local_alignment

    alignments = {
        c: local_alignment(directory, design, c, seq, require_hit=(c != binder_chain)) for c, seq in sequences.items()
    }
    for chain, alignment in alignments.items():
        if alignment is None and chain != binder_chain:
            raise ValueError(f"opendde_local_msa_missing_for_chain_{chain}")
    return alignments


def missing_msa(directory: Path, design: Path, binder_chain: str, target_chains: tuple[str, ...]) -> str | None:
    """Return the same target-alignment blocker that would prevent OpenDDE from running."""
    try:
        sequences = chain_sequences(design)
        if (
            binder_chain not in sequences
            or not target_chains
            or len(set(target_chains)) != len(target_chains)
            or set(sequences) - {binder_chain} != set(target_chains)
        ):
            raise ValueError("incomplete_or_ambiguous_binder_target_roles")
        _alignments(directory, design, sequences, binder_chain)
    except (OSError, ValueError) as error:
        return str(error)
    return None


@lru_cache(maxsize=16)
def _digest(path: Path, size: int, modified_ns: int) -> str:
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
        return digest.hexdigest()


def _sha256(path: Path) -> str:
    stat = path.stat()
    return _digest(path, stat.st_size, stat.st_mtime_ns)


def _launch(command: list[str], directory: Path, extra_env: dict[str, str]) -> None:
    with (directory / "predictor.log").open("xb") as log:
        done = subprocess.run(
            command,
            cwd=directory,
            env={**os.environ, **extra_env},
            stdout=log,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            check=False,
        )
    if done.returncode:
        raise ValueError(f"predictor_exited_{done.returncode}")


def run_binder_refold(
    screen: str,
    design: Path,
    output_dir: Path,
    *,
    binder_chain: str,
    target_chains: tuple[str, ...],
    run_dir: Path | None = None,
) -> dict:
    """Run one predictor in a fresh directory. All returned artifact paths are relative to it."""
    record: dict = {"method": screen, "status": "untested"}
    try:
        executable, checkpoint = _runtime(screen)
        sequences = chain_sequences(design)
        if (
            not target_chains
            or len({binder_chain, *target_chains}) != len(target_chains) + 1
            or {binder_chain, *target_chains} != set(sequences)
        ):
            raise ValueError("incomplete_or_ambiguous_binder_target_roles")
        output_dir.mkdir(parents=True, exist_ok=True)
        if any(output_dir.iterdir()):
            raise ValueError("refold_output_directory_not_empty")
        mapping = dict(zip(sequences, server_chain_ids(len(sequences)), strict=True))
        if screen == "esmfold2":
            protocol = {
                "model": "ESMFold2",
                "device": "cpu",
                "precision": "float32",
                "msa": False,
                "model_config_sha256": _sha256(checkpoint / "config.json"),
                **_ESM_SAMPLING,
            }
            protocol["model_weight_sha256"] = {p.name: _sha256(p) for p in _esm_weights(checkpoint)}
            record["protocol"] = protocol
            (output_dir / "request.json").write_text(
                json.dumps({"chains": {mapping[c]: seq for c, seq in sequences.items()}, "sampling": _ESM_SAMPLING}),
                encoding="utf-8",
            )
            _launch(
                [
                    str(executable),
                    "-B",
                    str(Path(__file__).with_name("binder_refold_esm_worker.py").resolve()),
                    str(checkpoint),
                ],
                output_dir,
                {"HF_HUB_OFFLINE": "1", "TRANSFORMERS_OFFLINE": "1"},
            )
            prediction = output_dir / "prediction.cif"
            summary = output_dir / "confidence.json"
            confidence = output_dir / "confidence.npz"
            pae = read_prediction_array(confidence, "pae")
            if pae.ndim == 3 and pae.shape[0] == 1:
                pae = pae[0]
            tokens = [c for c, seq in sequences.items() for _ in seq]
        else:
            alignments = _alignments(run_dir or design.parent, design, sequences, binder_chain)
            proteins, msa_hashes, query_only = [], {}, []
            for chain, sequence in sequences.items():
                copied = output_dir / f"msa_{mapping[chain]}.a3m"
                if alignments[chain] is None:
                    # A designed chain can have no homologs. An explicit query-only A3M keeps
                    # OpenDDE from searching the network and leaves the target MSA enabled.
                    copied.write_text(f">query\n{sequence}\n", encoding="ascii")
                    query_only.append(chain)
                else:
                    shutil.copyfile(alignments[chain], copied)
                msa_hashes[chain] = _sha256(copied)
                proteins.append(
                    {
                        "proteinChain": {
                            "id": [mapping[chain]],
                            "sequence": sequence,
                            "count": 1,
                            "unpairedMsaPath": copied.name,
                        }
                    }
                )
            record["protocol"] = {
                "model": "opendde_v2",
                "seed": 0,
                "samples": 1,
                "cycles": 10,
                "diffusion_steps": 200,
                "dtype": "bf16",
                "device": "cuda",
                "msa": "local_unpaired",
                "msa_sha256": msa_hashes,
                "generated_query_only_chains": query_only,
                "templates": False,
                "checkpoint_sha256": _sha256(checkpoint),
            }
            (output_dir / "request.json").write_text(
                json.dumps([{"name": "design", "sequences": proteins}]), encoding="utf-8"
            )
            _launch(
                [
                    str(executable),
                    "pred",
                    "-i",
                    "request.json",
                    "-o",
                    "output",
                    "-s",
                    "0",
                    "-e",
                    "1",
                    "-c",
                    "10",
                    "-p",
                    "200",
                    "-d",
                    "bf16",
                    "--device",
                    "cuda",
                    "--model_name",
                    "opendde_v2",
                    "--use_msa",
                    "true",
                    "--use_template",
                    "false",
                    "--need_atom_confidence",
                    "true",
                    "--load_checkpoint_path",
                    str(checkpoint),
                ],
                output_dir,
                {"MMSEQS_SERVICE_HOST_URL": "http://127.0.0.1:1"},
            )
            base = output_dir / "output/design/seed_0/predictions"
            prediction = base / "design_sample_0.cif"
            summary = base / "design_summary_confidence_sample_0.json"
            confidence = base / "design_full_data_sample_0.json"
            full = json.loads(confidence.read_text(encoding="utf-8"))
            pae = np.asarray(full["token_pair_pae"], dtype=float)
            asym = full["token_asym_id"]
            indices = sorted(set(asym))
            if len(indices) != len(sequences):
                raise ValueError("opendde_token_chain_count_mismatch")
            chain_for_token = dict(zip(indices, sequences, strict=True))
            tokens = [chain_for_token[token] for token in asym]
        native = json.loads(summary.read_text(encoding="utf-8"))
        record["metrics"] = score_interface(
            design, prediction, sequences, mapping, binder_chain, target_chains, pae, tokens, native["iptm"]
        )
        record.update(
            status="scored",
            chain_mapping=mapping,
            artifacts={
                "prediction": prediction.relative_to(output_dir).as_posix(),
                "confidence": confidence.relative_to(output_dir).as_posix(),
                "summary": summary.relative_to(output_dir).as_posix(),
                "log": "predictor.log",
            },
        )
    except FileNotFoundError:
        record["blocker"] = "predictor_input_or_output_missing"
    except (OSError, ValueError, KeyError, TypeError, IndexError, ImportError, np.linalg.LinAlgError) as error:
        record["blocker"] = str(error) if isinstance(error, ValueError) else type(error).__name__
    return record
