"""Run Boltz-2 against a saved protein complex and retain evidence of target MSA use."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

from rfproteina.disease.binder_refold_metrics import chain_sequences, read_prediction_array
from rfproteina.disease.screen import _design_stem

METHOD = "boltz2_msa"
_MSA_SERVER = "https://api.colabfold.com"


def _executable() -> str | None:
    override = os.environ.get("HLD_BOLTZ_EXECUTABLE") or os.environ.get("BOLTZ_BIN")
    if override:
        binary = shutil.which(str(Path(override).expanduser()))
    else:
        data_home = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share"))
        campaign_binary = data_home / "rfd4-oracles" / "boltz-2.2.1" / "bin" / "boltz"
        binary = shutil.which("boltz") or shutil.which(str(campaign_binary))
    return str(Path(binary).absolute()) if binary else None


def _cache() -> Path:
    return Path(os.environ.get("BOLTZ_CACHE", "~/.boltz")).expanduser().resolve()


def installed(method: str) -> bool:
    # The upstream Boltz-2 CLI fetches all three files at startup if absent.
    return (
        method == METHOD
        and _executable() is not None
        and all((_cache() / name).is_file() for name in ("mols.tar", "boltz2_conf.ckpt", "boltz2_aff.ckpt"))
    )


def _validate_alignment(path: Path, sequence: str, *, require_hit: bool = True) -> None:
    query = None
    current: list[str] = []
    header = False
    hit = False

    def inspect(aligned: str) -> None:
        nonlocal query, hit
        if query is None:
            if aligned != sequence:
                raise ValueError("msa_query_sequence_mismatch")
            query = aligned
            return
        columns = re.sub(r"[a-z]", "", aligned)
        if not re.fullmatch(r"[A-Z-]+", columns) or len(columns) != len(sequence):
            raise ValueError("invalid_msa_alignment_columns")
        if columns != query and columns.strip("-"):
            hit = True

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    inspect("".join(current))
                header = True
                current = []
            elif header:
                current.append(line)
            else:
                raise ValueError("invalid_msa_fasta")
        if header:
            inspect("".join(current))
    if query is None:
        raise ValueError("msa_query_missing")
    if require_hit and not hit:
        raise ValueError("msa_has_no_aligned_homolog")


def local_alignment(run_dir: Path, design: Path, chain: str, sequence: str, *, require_hit: bool = True) -> Path | None:
    """Find an A3M by design and chain or by the SHA-256 of the chain sequence."""
    digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    filename = f"{digest}.a3m"
    msa = run_dir / "msa"
    candidates = [(msa / filename, run_dir)]
    if re.fullmatch(r"[A-Za-z0-9_-]+", chain):
        candidates.insert(0, (msa / _design_stem(design.name) / f"{chain}.a3m", run_dir))
    shared = os.environ.get("HLD_REFOLD_MSA_DIR")
    if shared:
        cache = Path(shared).expanduser()
        candidates.append((cache / filename, cache))
    project = Path(__file__).resolve().parents[3]
    if (project / ".project-root").is_file():
        cache = project / "disease_runs" / "msa_cache"
        candidates.append((cache / filename, cache))
    for path, directory in candidates:
        if path.is_file():
            if not path.resolve().is_relative_to(directory.resolve()):
                raise ValueError("alignment_outside_msa_directory")
            _validate_alignment(path, sequence, require_hit=require_hit)
            return path
    return None


def _inputs(
    directory: Path,
    design: Path,
    binder_chain: str,
    target_chains: tuple[str, ...],
) -> tuple[dict[str, str], dict[str, Path], bool]:
    sequences = chain_sequences(design)
    roles = (binder_chain, *target_chains)
    if not target_chains or set(sequences) != set(roles) or len(sequences) != len(roles):
        raise ValueError("protein_chain_identity_mismatch")
    alignments = {}
    target_sequences = {sequences[chain] for chain in target_chains}
    for chain, sequence in sequences.items():
        path = local_alignment(directory, design, chain, sequence, require_hit=sequence in target_sequences)
        if path is not None:
            alignments[sequence] = path
    missing = any(sequences[chain] not in alignments for chain in target_chains)
    if missing and os.environ.get("HLD_BOLTZ_MSA_SERVER", "").lower() not in {"1", "true", "yes"}:
        raise ValueError("target_msa_missing")
    return sequences, alignments, missing


def missing_msa(directory: Path, design: Path, binder_chain: str, target_chains: tuple[str, ...]) -> str | None:
    try:
        _inputs(directory, design, binder_chain, target_chains)
    except ValueError as exc:
        return str(exc)
    except (OSError, UnicodeError):
        return "unreadable_alignment_or_design"
    return None


def _write_request(
    output_dir: Path,
    sequences: dict[str, str],
    alignments: dict[str, Path],
    server: bool,
) -> dict[str, str | None]:
    from rfproteina.disease.binder_refold_adapters import _sha256

    proteins = []
    hashes = {}
    for chain, seq in sequences.items():
        protein = {"id": chain, "sequence": seq}
        if not server:
            alignment = alignments.get(seq)
            protein["msa"] = "empty"
            if alignment is not None:
                # A stable relative path keeps the request reproducible when the staging directory is renamed.
                filename = hashlib.sha256(seq.encode("ascii")).hexdigest() + ".a3m"
                snapshot = output_dir / filename
                if not snapshot.exists():
                    shutil.copyfile(alignment, snapshot)
                    _validate_alignment(snapshot, seq, require_hit=False)
                protein["msa"] = filename
                hashes[chain] = _sha256(snapshot)
            else:
                hashes[chain] = None
        proteins.append({"protein": protein})
    request = output_dir / "design.yaml"
    request.write_text(json.dumps({"version": 1, "sequences": proteins}, indent=2), encoding="utf-8")
    return hashes


def _prediction_metadata(
    root: Path,
    sequences: dict[str, str],
    target_chains: tuple[str, ...],
) -> tuple[list[str], dict[str, int]]:
    processed = root / "processed"
    record = json.loads((processed / "records" / "design.json").read_text(encoding="utf-8"))
    order = []
    depths = {}
    for entry in record["chains"]:
        name = entry["chain_name"]
        if name not in sequences or name in order or entry["num_residues"] != len(sequences[name]):
            raise ValueError("prediction_chain_identity_mismatch")
        order.append(name)
        if name not in target_chains:
            continue
        msa_id = str(entry["msa_id"])
        if not re.fullmatch(r"design_\d+", msa_id):
            raise ValueError("target_msa_missing_from_prediction")
        depth = len(read_prediction_array(processed / "msa" / f"{msa_id}.npz", "sequences"))
        if depth < 2:
            raise ValueError("target_msa_has_no_homolog_in_prediction")
        depths[name] = depth
    if set(order) != set(sequences):
        raise ValueError("prediction_chain_identity_mismatch")
    return [chain for chain in order for _ in sequences[chain]], depths


def run_binder_refold(
    screen: str, design: Path, output_dir: Path, *, binder_chain: str, target_chains: tuple[str, ...], run_dir: Path
) -> dict:
    """Return validated interface metrics or the reason the screen could not score the design."""
    from rfproteina.disease.binder_refold_adapters import _sha256
    from rfproteina.disease.binder_refold_metrics import score_interface

    result = {"method": screen, "status": "untested"}
    if screen != METHOD:
        return {**result, "blocker": "unknown_boltz_screen"}
    if not installed(screen):
        return {**result, "blocker": "boltz2_runtime_or_local_weights_missing"}
    try:
        sequences, alignments, server = _inputs(run_dir, design, binder_chain, target_chains)
        output_dir.mkdir(parents=True, exist_ok=True)
        if any(output_dir.iterdir()):
            return {**result, "blocker": "refold_output_directory_not_empty"}
        msa_hashes = _write_request(output_dir, sequences, alignments, server)
        executable = _executable()
        if not executable:
            return {**result, "blocker": "boltz2_runtime_or_local_weights_missing"}
        args = [
            executable,
            "predict",
            "design.yaml",
            "--model",
            "boltz2",
            "--out_dir",
            ".",
            "--cache",
            str(_cache()),
            "--output_format",
            "mmcif",
            "--write_full_pae",
            "--diffusion_samples",
            "1",
            "--recycling_steps",
            "3",
            "--sampling_steps",
            "200",
            "--num_workers",
            "0",
            "--seed",
            "0",
        ]
        if server:
            args.extend(("--use_msa_server", "--msa_server_url", _MSA_SERVER))
        result["protocol"] = {
            "model": "boltz2",
            "msa": "msa_server" if server else "local_a3m",
            "seed": 0,
            "diffusion_samples": 1,
            "recycling_steps": 3,
            "sampling_steps": 200,
            "write_full_pae": True,
            "executable_sha256": _sha256(Path(executable)),
            "checkpoint_sha256": _sha256(_cache() / "boltz2_conf.ckpt"),
        }
        if server:
            result["protocol"]["msa_server_url"] = _MSA_SERVER
        else:
            result["protocol"]["chain_msa_sha256"] = msa_hashes
        with (output_dir / "boltz.log").open("wb") as log:
            subprocess.run(args, cwd=output_dir, stdout=log, stderr=subprocess.STDOUT, check=True)
        root = output_dir / "boltz_results_design"
        tokens, depths = _prediction_metadata(root, sequences, target_chains)
        pred = root / "predictions" / "design"
        cif = pred / "design_model_0.cif"
        confidence = pred / "confidence_design_model_0.json"
        pae_path = pred / "pae_design_model_0.npz"
        iptm = json.loads(confidence.read_text(encoding="utf-8"))["iptm"]
        metrics = score_interface(
            design,
            cif,
            sequences,
            {chain: chain for chain in sequences},
            binder_chain,
            target_chains,
            read_prediction_array(pae_path, "pae"),
            tokens,
            iptm,
        )
        return {
            **result,
            "status": "scored",
            "metrics": metrics,
            "target_msa_depth": depths,
            "artifacts": {
                label: path.relative_to(output_dir).as_posix()
                for label, path in (("prediction", cif), ("confidence", confidence), ("pae", pae_path))
            },
        }
    except subprocess.CalledProcessError:
        result["blocker"] = "boltz_prediction_failed"
    except (OSError, KeyError, TypeError, ValueError) as exc:
        result["blocker"] = str(exc) if isinstance(exc, ValueError) else "incomplete_boltz_artifacts"
    return result
