"""Run the selected protein-complex refolds on the finished generation files."""

from __future__ import annotations

import hashlib
import json
import tempfile
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType
from uuid import uuid4

from rfproteina.disease import corpus_provenance, screen, screen_physical
from rfproteina.disease.binder_refold_summary import METHODS as METHODS
from rfproteina.disease.binder_refold_summary import campaign_thresholds
from rfproteina.disease.screen_inventory import Evidence
from rfproteina.disease.validation_checks import _candidates, _inventory
from rfproteina.utils.metrics_files import file_sha256


def _provider(method: str) -> ModuleType:
    if method == "boltz2_msa":
        from rfproteina.disease import binder_refold_boltz as provider
    elif method in ("esmfold2", "opendde"):
        from rfproteina.disease import binder_refold_adapters as provider
    else:
        raise ValueError("Unknown protein refolding screen.")
    return provider


def installed(method: str) -> bool:
    return _provider(method).installed(method)


@dataclass(frozen=True)
class _Design:
    name: str
    path: Path
    binder: str
    targets: tuple[str, ...]


def _designs(directory: Path, example: str | None) -> Iterator[tuple[str, _Design | None, str | None]]:
    from rfproteina.disease.binder_refold_metrics import chain_sequences

    inventory = _inventory(directory)
    candidates = _candidates(inventory)
    paths = [screen_physical._file(c) for c in candidates]
    rows = screen._metric_rows(directory) if inventory.metrics and Evidence.safe_table(inventory.metrics) else []
    bindings, _ = screen._design_rows(rows, paths)
    for candidate, path in zip(candidates, paths, strict=True):
        name = candidate.example_id
        if example is not None and example != name:
            continue
        try:
            direct_path = path.resolve() == path.absolute()
        except (OSError, RuntimeError):
            yield name or candidate.label, None, "structure_path_unavailable"
            continue
        if not name or not direct_path:
            yield name or candidate.label, None, "ambiguous_structure_input"
            continue
        row, reason = bindings[path]
        interest, _ = screen._interest_for_row(row, rows)
        if reason or not interest:
            yield name, None, "designed_chain_unidentified"
            continue
        try:
            chains = chain_sequences(path)
        except (ValueError, OSError, RuntimeError, KeyError):
            yield name, None, "canonical_protein_complex_required"
            continue
        binder = interest if interest in chains else interest.split("_", 1)[0]
        targets = tuple(chain for chain in chains if chain != binder)
        if binder not in chains or not targets:
            yield name, None, "protein_binder_and_target_chains_required"
            continue
        yield name, _Design(name, path, binder, targets), None


def _missing_alignment(method: str | None, directory: Path, design: _Design) -> str | None:
    if method in ("boltz2_msa", "opendde"):
        return _provider(method).missing_msa(directory, design.path, design.binder, design.targets)
    return None


def missing_input(directory: Path, example: str | None = None, *, method: str | None = None) -> str | None:
    """A batch can run when at least one requested complex can be screened."""
    reason = "generated_protein_complex_required"
    try:
        for _, design, blocker in _designs(directory, example):
            if design is not None:
                blocker = _missing_alignment(method, directory, design)
                if blocker is None:
                    return None
            reason = blocker or reason
    except (OSError, ValueError, RuntimeError, ImportError):
        return "protein_complex_inputs_unavailable"
    return reason


def _predict(directory: Path, method: str, design: _Design) -> dict:
    # The example ID can contain path components. Only its digest enters a path.
    key = hashlib.sha256(design.name.encode()).hexdigest()
    root = directory / "binder_refolds" / method / key
    if root.resolve() != directory.resolve() / root.relative_to(directory):
        raise ValueError("Refold output directory must be inside the run.")
    root.mkdir(parents=True, exist_ok=True)
    # Each explicit re-screen has a separate result, including concurrent requests.
    attempt = root / uuid4().hex
    with tempfile.TemporaryDirectory(dir=root, prefix=".pending-") as staging:
        staged = Path(staging)
        source_hash = file_sha256(design.path)
        receipt = _provider(method).run_binder_refold(
            method, design.path, staged, binder_chain=design.binder,
            target_chains=design.targets, run_dir=directory,
        )
        if file_sha256(design.path) != source_hash:
            receipt = {"status": "untested", "blocker": "design_changed_during_refold"}
        if receipt.get("status") == "scored" and receipt.get("blocker"):
            receipt["status"] = "untested"
            receipt.pop("meets_campaign_thresholds", None)
        if receipt.get("status") == "scored":
            verdict = campaign_thresholds(receipt.get("metrics"))
            if verdict is None:
                receipt.pop("metrics", None)
                receipt.update(status="untested", blocker="invalid_campaign_metrics")
            else:
                receipt["meets_campaign_thresholds"] = verdict
        receipt = {
            **receipt, "method": method, "example_id": design.name,
            "design_sha256": source_hash,
            "corpus_provenance": corpus_provenance.declare(method),
            "binder_chain": design.binder, "target_chains": list(design.targets),
            "artifacts_directory": attempt.relative_to(directory).as_posix(),
        }
        (staged / "screen_result.json").write_text(
            json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8",
        )
        staged.rename(attempt)
    return receipt


def screen_run(directory: Path, method: str, *, example: str | None = None) -> dict:
    if method not in METHODS:
        raise ValueError("Unknown protein refolding screen.")
    rows = []
    batch_blocker = None
    try:
        runtime_blocker = None if installed(method) else "runtime_unavailable"
    except (ImportError, OSError, RuntimeError, ValueError):
        runtime_blocker = batch_blocker = "runtime_probe_failed"
    try:
        for name, design, blocker in _designs(directory, example):
            try:
                if design and not blocker:
                    blocker = runtime_blocker or _missing_alignment(method, directory, design)
                    if not blocker:
                        rows.append(_predict(directory, method, design))
                        continue
            except (OSError, ImportError, ValueError, RuntimeError, KeyError):
                blocker = "refold_provider_or_output_unavailable"
            rows.append({"method": method, "example_id": name, "status": "untested", "blocker": blocker})
    except (OSError, ImportError, ValueError, RuntimeError, KeyError):
        batch_blocker = "protein_complex_inputs_unavailable"
    scored = sum(row.get("status") == "scored" for row in rows)
    complete = batch_blocker is None and scored == len(rows)
    status = "untested" if not scored else "reported" if complete else "partial"
    report = {"method": method, "status": status, "attempted": len(rows), "measured": scored, "samples": rows}
    if batch_blocker or not rows:
        report["blocker"] = batch_blocker or "generated_protein_complex_required"
    return report
