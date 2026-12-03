#!/usr/bin/env python3
"""Score existing OpenDDE predictions with the geometry used for Boltz-2.

Prediction layout is <root>/<job>/seed_<seed>/predictions/<job>_sample_<rank>.cif.
Job names use GENE__RUN__DESIGN, with DESIGN the generated CIF stem. The run
directory must contain inference_samples/ and be named protein_<ENTRY>_<TARGET>.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

from rfproteina.disease.publish import repository_relative, write_text_atomically

if __package__:
    from . import refold_rmsd
    from .opendde_contract import SampleKey, inventory_sha256
else:
    import refold_rmsd
    from opendde_contract import SampleKey, inventory_sha256

_METHOD = "OpenDDE prediction; Kabsch superposition computed directly from coordinates"
_CORE_CONFIDENCE = {"ptm": 1.0, "iptm": 1.0, "plddt": 100.0}


def _job_parts(job: str) -> tuple[str, str, str] | None:
    parts = job.split("__")
    if len(parts) != 3 or any(part in ("", ".", "..") or any(c in part for c in "/\\:") for part in parts):
        return None
    gene, run, stem = parts
    return gene, run, stem


def _prediction_key(prediction: Path) -> SampleKey | None:
    seed_dir = prediction.parent.parent
    job = seed_dir.parent.name
    seed = re.fullmatch(r"seed_([0-9]+)", seed_dir.name)
    rank = re.fullmatch(rf"{re.escape(job)}_sample_([0-9]+)\.cif", prediction.name)
    if prediction.parent.name != "predictions" or not seed or not rank:
        return None
    return job, int(seed[1]), int(rank[1])


def _expected_samples(path: Path, samples: int, seeds: list[int] | None) -> set[SampleKey]:
    """Expand the submitted input JSON, not the output directory, into expected slots."""
    files = sorted(path.glob("*.json")) if path.is_dir() else [path]
    expected: set[SampleKey] = set()
    names = set()
    for source in files:
        jobs = json.loads(source.read_bytes())
        if not isinstance(jobs, list) or not jobs:
            raise ValueError(f"{source} must contain a nonempty OpenDDE job list")
        for entry in jobs:
            job = entry.get("name") if isinstance(entry, dict) else None
            if not isinstance(job, str) or not _job_parts(job):
                raise ValueError(f"{source} contains a job without a valid GENE__RUN__DESIGN name")
            if job in names:
                raise ValueError(f"duplicate job in planned inputs: {job}")
            names.add(job)
            effective = seeds if seeds is not None else entry.get("modelSeeds")
            if (
                not isinstance(effective, list)
                or not effective
                or any(type(seed) is not int or seed < 0 for seed in effective)
            ):
                raise ValueError(f"{job} needs explicit nonnegative seeds. Use modelSeeds or repeat --seed.")
            if len(set(effective)) != len(effective):
                raise ValueError(f"{job} has duplicate seeds")
            expected.update((job, seed, rank) for seed in effective for rank in range(samples))
    if not expected:
        raise ValueError(f"no expected samples in {path}")
    return expected


def _provenance(path: Path | None) -> dict[str, Any]:
    if path is None:
        return {"opendde_provenance_status": "unverified"}
    data = path.read_bytes()
    metadata = json.loads(data)
    if not isinstance(metadata, dict):
        raise ValueError("run metadata must be a JSON object with model, release, and checkpoint_sha256")
    for name in ("model", "release"):
        if not isinstance(metadata.get(name), str) or not re.fullmatch(r"[A-Za-z0-9_.+-]+", metadata[name]):
            raise ValueError(f"run metadata needs a valid {name}")
    digest = metadata.get("checkpoint_sha256")
    if not isinstance(digest, str) or not re.fullmatch(r"[a-fA-F0-9]{64}", digest):
        raise ValueError("run metadata needs a checkpoint_sha256 with 64 hexadecimal digits")
    return {
        "opendde_provenance_status": "recorded",
        "opendde_model": metadata["model"],
        "opendde_release": metadata["release"],
        "opendde_checkpoint_sha256": digest.lower(),
        "opendde_run_metadata": repository_relative(path),
        "opendde_run_metadata_sha256": hashlib.sha256(data).hexdigest(),
    }


def _confidence(path: Path, job: str, rank_text: str) -> dict[str, Any]:
    summary_path = path.with_name(f"{job}_summary_confidence_sample_{rank_text}.json")
    full_path = path.with_name(f"{job}_full_data_sample_{rank_text}.json")
    result: dict[str, Any] = {"opendde_summary_confidence": repository_relative(summary_path)}
    if full_path.is_file():
        result["opendde_full_data"] = repository_relative(full_path)
    try:
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        if not isinstance(summary, dict):
            raise ValueError("expected a JSON object")
    except FileNotFoundError:
        return {**result, "confidence_status": "untested", "confidence_blocker": "missing summary confidence JSON"}
    except (OSError, ValueError) as exc:
        return {**result, "confidence_status": "untested", "confidence_blocker": f"invalid summary confidence: {exc}"}

    missing = []
    for name, upper in _CORE_CONFIDENCE.items():
        value = summary.get(name)
        # Preserve the native scales. This also rejects non-finite values and bools.
        if type(value) in (int, float) and 0 <= value <= upper:
            result[f"opendde_{name}"] = value
        else:
            missing.append(name)
    for name in ("ranking_score", "gpde"):
        value = summary.get(name)
        if type(value) in (int, float) and -math.inf < value < math.inf:
            result[f"opendde_{name}"] = value
    if isinstance(summary.get("has_clash"), bool):
        result["opendde_has_clash"] = summary["has_clash"]
    recycles = summary.get("num_recycles")
    if type(recycles) is int and recycles >= 0:
        result["opendde_num_recycles"] = recycles
    if missing:
        result["confidence_status"] = "untested" if len(missing) == len(_CORE_CONFIDENCE) else "partial"
        result["confidence_blocker"] = f"missing or invalid confidence fields: {', '.join(missing)}"
    else:
        result["confidence_status"] = "measured"
    return result


def _reference(record: dict[str, Any], campaign: Path, prediction: Path | None) -> dict[str, Any]:
    parts = _job_parts(record["job"])
    if parts is None:
        return {**record, "geometry_status": "untested", "geometry_blocker": "expected GENE__RUN__DESIGN job name"}
    gene, run_name, design_stem = parts
    run = campaign / gene / run_name
    record["run"] = repository_relative(run)
    target = refold_rmsd.RUN_NAME.fullmatch(run_name)
    if not target:
        return {**record, "geometry_status": "untested", "geometry_blocker": "target chain is not named by run"}

    designs = refold_rmsd.find_designs(run, stem=design_stem)
    if len(designs) != 1:
        return {
            **record,
            "geometry_status": "untested",
            "geometry_blocker": f"{len(designs)} candidate designs for {design_stem} in {run.name}",
        }
    design = designs[0]
    record["design"] = repository_relative(design)
    record.update(refold_rmsd.score_geometry(design, prediction, target[1]))
    return record


def _record() -> dict[str, Any]:
    return {"oracle": "opendde", "method": _METHOD, "opendde_provenance_status": "unverified"}


def _score_sample(key: SampleKey, predictions: list[Path], campaign: Path) -> dict[str, Any]:
    job, seed, rank = key
    record = {**_record(), "job": job, "seed": seed, "sample": rank}
    if len(predictions) == 1:
        prediction = predictions[0]
        record.update(prediction_status="present", prediction=repository_relative(prediction))
        record.update(_confidence(prediction, job, prediction.stem.rsplit("_sample_", 1)[1]))
        return _reference(record, campaign, prediction)
    reason = "missing prediction CIF" if not predictions else "multiple CIFs claim this job, seed, and sample"
    record.update(
        prediction_status="missing" if not predictions else "duplicate",
        prediction_paths=[repository_relative(p) for p in predictions],
        confidence_status="untested",
        confidence_blocker=reason,
    )
    record = _reference(record, campaign, None)
    record["geometry_blocker"] = f"{reason}. {record['geometry_blocker']}"
    return record


def score_prediction(prediction: Path, campaign: Path) -> dict[str, Any]:
    """Keep a record for every prediction, including ones that cannot be scored."""
    key = _prediction_key(prediction)
    if key is not None:
        return _score_sample(key, [prediction], campaign)
    return {
        **_record(),
        "prediction": repository_relative(prediction),
        "prediction_status": "invalid_layout",
        "geometry_status": "untested",
        "geometry_blocker": "unexpected OpenDDE prediction layout",
        "confidence_status": "untested",
        "confidence_blocker": "cannot identify the summary for this sample",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path, help="Root of an OpenDDE prediction tree")
    parser.add_argument("campaign", type=Path, help="Design campaign root containing GENE/RUN directories")
    parser.add_argument("output", nargs="?", type=Path, help="Score JSON (default: <predictions>/opendde_rmsd.json)")
    scope = parser.add_mutually_exclusive_group(required=True)
    scope.add_argument("--jobs", type=Path, help="Submitted OpenDDE job JSON or directory of inputs")
    scope.add_argument("--observed-only", action="store_true", help="Diagnostic scoring without expected job coverage")
    parser.add_argument(
        "--seed", type=int, action="append", help="Override modelSeeds as used at inference; repeatable"
    )
    parser.add_argument("--samples-per-seed", type=int, help="Number requested at inference (required with --jobs)")
    parser.add_argument("--run-metadata", type=Path, help="Run JSON with model, release, and checkpoint_sha256")
    args = parser.parse_args(argv)
    for name in ("predictions", "campaign"):
        directory = getattr(args, name)
        if not directory.is_dir():
            parser.error(f"{name} directory does not exist: {directory}")
    if args.jobs is not None and (args.samples_per_seed is None or args.samples_per_seed < 1):
        parser.error("--jobs requires a positive --samples-per-seed")
    if args.observed_only and (args.samples_per_seed is not None or args.seed is not None):
        parser.error("--samples-per-seed and --seed belong to the submitted job inventory (--jobs)")
    try:
        expected = _expected_samples(args.jobs, args.samples_per_seed, args.seed) if args.jobs else None
        metadata = _provenance(args.run_metadata)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    if expected is not None:
        metadata.update(opendde_jobs=repository_relative(args.jobs), opendde_plan_sha256=inventory_sha256(expected))

    discovered: dict[SampleKey, list[Path]] = defaultdict(list)
    results: list[dict[str, Any]] = []
    for path in sorted(args.predictions.rglob("*_sample_*.cif")):
        if not path.is_file() or path.parent.name != "predictions":
            continue
        key = _prediction_key(path)
        if key is not None:
            discovered[key].append(path)
        else:
            results.append({**score_prediction(path, args.campaign), "expectation": "unexpected"})
    for key in sorted(discovered.keys() | (expected or set())):
        record = _score_sample(key, discovered.get(key, []), args.campaign)
        record["expectation"] = "observed_only" if expected is None else "expected" if key in expected else "unexpected"
        results.append(record)
    if not results:
        parser.exit(1, f"no *_sample_*.cif under {args.predictions}\n")
    for record in results:
        record.update(metadata)
    output = args.output or args.predictions / "opendde_rmsd.json"
    write_text_atomically(output, json.dumps(results, indent=2, sort_keys=True, allow_nan=False) + "\n")
    measured = sum(r["geometry_status"] == "measured" for r in results)
    partial = sum(r["geometry_status"] == "partial" for r in results)
    confidence = sum(r.get("confidence_status") == "measured" for r in results)
    print(f"{len(results)} OpenDDE sample records -> {output}")
    print(f"Geometry: {measured} measured, {partial} partial, {len(results) - measured - partial} untested.")
    print(f"Complete pTM, ipTM and pLDDT: {confidence}/{len(results)}.")
    if metadata["opendde_provenance_status"] == "unverified":
        print("OpenDDE model, release, and checkpoint provenance are unverified.")
    if expected is None:
        print("Observed only. Expected job coverage is unknown.")
        return int(not (measured or partial))
    missing = sum(r["prediction_status"] == "missing" for r in results)
    duplicate = sum(r["prediction_status"] == "duplicate" for r in results)
    unexpected = sum(r["expectation"] == "unexpected" for r in results)
    incomplete = sum(r["expectation"] == "expected" and r["geometry_status"] != "measured" for r in results)
    print(
        f"Planned {len(expected)} samples. {missing} missing, {duplicate} duplicate, {unexpected} unexpected. "
        f"{incomplete} planned samples without both geometry metrics."
    )
    return int(bool(unexpected or incomplete))


if __name__ == "__main__":
    raise SystemExit(main())
