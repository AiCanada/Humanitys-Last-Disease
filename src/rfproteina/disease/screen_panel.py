"""Run selected supplemental measurements on the finished run or one identified candidate."""

from __future__ import annotations

import hashlib
import re
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from rfproteina.disease import (
    bond_angle_screen,
    canagliflozin,
    catalogue_methods,
    delphi_psr,
    httk,
    httk_review,
    ligand_ames,
    ligand_caco2,
    ligand_inputs,
    ligand_metabolites,
    ligand_microsomal_clearance,
    ligand_solubility,
    local_screens,
    molprobity_geometry,
    pdbcheck_screen,
    qupkake,
    screen,
    screen_assays,
    screen_decisions,
    screen_inventory,
    screen_physical,
    screen_retirement,
    screen_selection,
    toxscan,
    toxscan_ames,
)
from rfproteina.disease.solubility import read_protein_sol, read_solubility
from rfproteina.disease.validation_checks import ValidationCandidate, _candidates, _inventory


@dataclass(frozen=True)
class ScreenCandidate:
    key: str
    label: str
    example_id: str | None
    structure: ValidationCandidate | None


def _kind(directory: Path) -> str:
    from rfproteina.disease.cli import _screened_identity

    kind, _ = _screened_identity(directory, [], regular_files_only=True)
    return screen._canonical_kind(kind or "")


NOMINATION_FILES = frozenset({"ligand_candidates.tsv"})


def nominated_ligand_run(directory: Path, *, binder_kind: str | None = None) -> bool:
    """Recognize a prepared ligand run without requiring generated coordinate files."""
    if not (directory / "ligand_candidates.tsv").is_file():
        return False
    kind = screen._canonical_kind(binder_kind) if binder_kind is not None else _kind(directory)
    return kind == "ligand" and bool(ligand_inputs.named_nominations(directory))


def matches_toxscan_nomination(directory: Path, report: Mapping) -> bool:
    """Compare an earlier import receipt with the nomination already checked by the current plan."""
    from rfproteina.disease import toxscan_inputs

    if report.get("identity_check_version") != toxscan.IDENTITY_CHECK_VERSION:
        return False
    try:
        nomination = toxscan_inputs.nomination(directory, None)
    except toxscan_inputs.ToxScanError:
        return False
    return (
        report.get("source_sha256") == nomination.export_sha256
        and report.get("structure_sha256") == toxscan_inputs.sha256(nomination.canonical_smiles.encode("ascii"))
        and report.get("candidate_id_sha256") == toxscan_inputs.sha256(nomination.candidate_id.encode("utf-8"))
    )


def matches_toxscan_ames_nomination(directory: Path, candidate: str | None, report: Mapping) -> bool:
    """Check the current nomination and verified checkpoint without rerunning inference."""
    from rfproteina.disease import toxscan_ames_model, toxscan_inputs

    try:
        candidate_hash, graph_hash = toxscan_ames.nomination_identity(directory, candidate)
    except toxscan_inputs.ToxScanError:
        return False
    return (
        report.get("candidate_id_sha256") == candidate_hash
        and report.get("structure_sha256") == graph_hash
        and report.get("model_sha256") is not None
        and report["model_sha256"] == toxscan_ames_model.installed_sha256()
    )


def candidates_for(
    directory: Path, *, structures: Sequence[ValidationCandidate] | None = None
) -> tuple[ScreenCandidate, ...]:
    """Retain structural selectors and add uniquely identified, named small molecules."""
    from rfproteina.disease.mcp_api import _redact

    structures = _candidates(_inventory(directory)) if structures is None else structures
    candidates = [ScreenCandidate(c.key, c.label, c.example_id, c) for c in structures]
    if _kind(directory) == "ligand":
        structured = {c.example_id for c in candidates}
        for index, (name, smiles) in enumerate(ligand_inputs.named_nominations(directory).items(), 1):
            if name in structured:
                continue
            # A selector for a replaced molecule requires a fresh plan even when the name is reused.
            identity = "\0".join((directory.resolve().as_posix(), "ligand_candidates.tsv", name, smiles))
            key = hashlib.sha256(identity.encode()).hexdigest()[:24]
            label = name if _redact(name) == name else f"Ligand {index}"
            candidates.append(ScreenCandidate(key, label, name, None))
    return tuple(candidates)


def context(
    directory: Path, candidate_key: str | None, candidates: Sequence[ScreenCandidate] | None = None,
) -> tuple[str, ScreenCandidate | None]:
    kind = _kind(directory)
    if candidate_key is None:
        return kind, None
    for candidate in candidates if candidates is not None else candidates_for(directory):
        if candidate.key == candidate_key:
            return kind, candidate
    raise ValueError("Choose an available candidate from the current screening plan.")


def choices_for(
    directory: Path, candidate_key: str | None, candidates: Sequence[ScreenCandidate] | None = None,
) -> tuple[screen_selection.Choice, ...]:
    kind, candidate = context(directory, candidate_key, candidates)
    example = (candidate.example_id or "") if candidate else None
    evidence = screen_inventory.Evidence(directory, example, kind=kind)
    return screen_selection.plan(directory, kind, example=example, candidate_key=candidate_key, evidence=evidence)


def _measure(
    directory: Path, kind: str, key: str, candidate: ScreenCandidate | None, structures: screen_physical.Structures
) -> dict | None:
    example = (candidate.example_id or "") if candidate else None
    screen_retirement.require_active((key,))
    if key == delphi_psr.METHOD_ID:
        return delphi_psr.screen_run(directory, candidate=(example or "") if candidate else None)
    if key == molprobity_geometry.METHOD_ID:
        return molprobity_geometry.screen_run(directory, candidate=(example or "") if candidate else None)
    if key == pdbcheck_screen.METHOD_ID:
        return pdbcheck_screen.screen_run(
            directory, candidate=example, candidate_key=candidate.key if candidate else None
        )
    if key == bond_angle_screen.METHOD_ID:
        return bond_angle_screen.screen_run(
            directory, candidate=example, candidate_key=candidate.key if candidate else None
        )
    if key == "ligand_alerts":
        if (directory / "ligand_candidates.tsv").is_file():
            return screen_assays.safe_measure(directory, key, example)
        return screen._ligand_alerts_block(directory)
    if key == "ligand_solubility":
        return ligand_solubility.screen_run(directory, candidate=example)
    if key == ligand_ames.METHOD_ID:
        return ligand_ames.screen_run(directory, candidate=example)
    if key == ligand_caco2.METHOD_ID:
        return ligand_caco2.screen_run(directory, candidate=example)
    if key == ligand_microsomal_clearance.METHOD_ID:
        return ligand_microsomal_clearance.screen_run(directory, candidate=example)
    if key in {"qupkake", "sygma"}:
        provider = qupkake if key == "qupkake" else ligand_metabolites
        return provider.screen_run(directory, kind=kind, candidate=example, use_defaults=True)
    if key == "solubility":
        return read_solubility(directory, candidate=example)
    if key == "protein_sol":
        return read_protein_sol(directory, structures.chains)
    raise ValueError(f"Unknown screening method: {key}")


def _status(key: str, report: dict) -> str:
    if isinstance(report.get("status"), str):
        return report["status"]
    if any(value for name, value in report.items() if name.endswith("blocker")):
        return "untested"
    if key == "ligand_alerts" and report.get("missing_catalogues"):
        return "partial"
    if key == "solubility" and report.get("incomplete_rows"):
        return "partial"
    if key == "protein_sol":
        samples = report.get("samples", [])
        completed = sum(isinstance(sample.get("score"), int | float) for sample in samples)
        attempted = len(samples)
    elif key in {"tnp_profile", "vina_pose", "prodigy_affinity"}:
        count = {"tnp_profile": "profiled", "vina_pose": "scored", "prodigy_affinity": "predicted"}[key]
        completed = report.get(count, 0)
        attempted = report.get("attempted", 0)
        if report.get("partial"):
            return "partial"
    else:
        return "reported"
    if not completed:
        return "untested"
    return "reported" if completed == attempted else "partial"


def _redact_fresh_assay(key: str, report: dict) -> dict:
    from rfproteina.disease.mcp_api import _AttestationDigest, _Prose, _redact

    if key == "toxicology_table":
        from rfproteina.disease.toxicology import panel_view

        return _redact(panel_view(report))
    if key == "badapple2":
        from rfproteina.disease.mcp_api import _badapple2_view

        return _redact(_badapple2_view(report))
    if key == "dimorphite_dl":
        from rfproteina.disease.mcp_api import _dimorphite_view

        return _redact(_dimorphite_view(report))
    if key == "p2rank":
        from rfproteina.disease.mcp_api import _p2rank_view

        return _redact(_p2rank_view(report))
    if key == "propka":
        from rfproteina.disease.mcp_api import _propka_view

        return _redact(_propka_view(report))
    if key == "crest":
        from rfproteina.disease.mcp_api import _crest_view

        return _redact(_crest_view(report))
    if key == canagliflozin.METHOD_ID:
        from rfproteina.disease.mcp_api import _canagliflozin_view

        return _redact(_canagliflozin_view(report))
    if key == toxscan.METHOD_ID:
        from rfproteina.disease.mcp_api import _toxscan_view

        return _redact(_toxscan_view(report))
    if key == toxscan_ames.METHOD_ID:
        from rfproteina.disease.mcp_api import _toxscan_ames_view

        return _redact(_toxscan_ames_view(report))
    if key == "openantigens":
        from rfproteina.disease.mcp_api import _openantigens_view

        return _redact(_openantigens_view(report))
    if key == "metfrag":
        from rfproteina.disease.mcp_api import _metfrag_view

        return _redact(_metfrag_view(report))
    if key == "fastsolv":
        from rfproteina.disease.mcp_api import _fastsolv_view

        return _redact(_fastsolv_view(report))
    if key == "jazzy":
        from rfproteina.disease.mcp_api import _jazzy_view

        return _redact(_jazzy_view(report))
    if key == "espsim":
        from rfproteina.disease.mcp_api import _espsim_view

        return _redact(_espsim_view(report))
    if key == "bayesherg":
        from rfproteina.disease.ligand_safety import _BAYESHERG_WEIGHTS_SHA256

        result = report.copy()
        for field in ("inputs", "compounds"):
            rows = []
            for original in report.get(field, []):
                row = original.copy()
                identity = row.get("compound_id")
                if isinstance(identity, str) and re.fullmatch(r"smiles_sha256_[a-f0-9]{64}", identity):
                    row["compound_id"] = _AttestationDigest(identity)
                provenance = row.get("provenance")
                if isinstance(provenance, dict) and provenance.get("weights_sha256") == _BAYESHERG_WEIGHTS_SHA256:
                    row["provenance"] = {**provenance, "weights_sha256": _AttestationDigest(_BAYESHERG_WEIGHTS_SHA256)}
                rows.append(row)
            result[field] = rows
        return _redact(result)
    if key == httk.METHOD_ID:
        from rfproteina.disease.mcp_api import _httk_view

        return _redact(_httk_view(report))
    if key == "cellprofiler":
        from rfproteina.disease import cellprofiler_runtime

        # These digests attest to bytes read during this run. Other labels in
        # the image metadata still pass through the usual redaction.
        def digest_fields(record: dict, keys: tuple[str, ...]) -> dict:
            result = record.copy()
            for name in keys:
                value = result.get(name)
                if isinstance(value, str) and re.fullmatch(r"[a-f0-9]{64}", value):
                    result[name] = _AttestationDigest(value)
            return result

        result = digest_fields(report, ("manifest_sha256",))
        if result.get("provider_image_digest") != cellprofiler_runtime.DIGEST:
            result.pop("provider_image_digest", None)
        if "comparisons" in result:
            comparisons = []
            for comparison in result["comparisons"]:
                row = comparison.copy()
                for role in ("test", "negative", "positive"):
                    if isinstance(row.get(role), dict):
                        row[role] = digest_fields(row[role], ("image_sha256", "mask_sha256"))
                comparisons.append(row)
            result["comparisons"] = comparisons
        return _redact(result)
    if key != "pksim" or not report.get("samples"):
        return _redact(report)
    # Fresh PK-Sim rows derive identity from the nominated structure and hash the
    # actual model and output bytes. Saved records have no such trust boundary.
    samples = []
    for sample in report["samples"]:
        row = dict(sample)
        inchikey = row.get("compound_inchikey")
        if isinstance(inchikey, str) and re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", inchikey):
            row["compound_inchikey"] = _Prose(inchikey)
        for field in ("model_sha256", "export_sha256"):
            digest = row.get(field)
            if isinstance(digest, str) and re.fullmatch(r"[a-f0-9]{64}", digest):
                row[field] = _AttestationDigest(digest)
        samples.append(row)
    return _redact({**report, "samples": samples})


def run(
    directory: Path,
    candidate_key: str | None,
    mode: str,
    requested: Sequence[str] = (),
    *,
    on_line: Callable[[str], None] | None = None,
    include_performance: bool = False,
    refold_summary: dict | None = None,
) -> list[dict]:
    """Evaluate the selected methods serially. Every skipped input or failed provider retains its own result."""
    from rfproteina.disease import binder_refold_summary, binder_refolds
    from rfproteina.disease.mcp_api import _redact, _verdict

    if refold_summary is not None:
        refold_summary.clear()
    kind, candidate = context(directory, candidate_key)
    example = (candidate.example_id or "") if candidate else None
    evidence = screen_inventory.Evidence(directory, example, kind=kind)
    choices, selected = screen_selection.execution_plan(
        directory, kind, mode, requested, example=example, candidate_key=candidate_key, evidence=evidence
    )
    # A provider can replace its local model manifest during this run. Capture the
    # evidence for the entire selection before starting the first calculation.
    selected_choices = [choice for choice in choices if choice.method.key in selected]
    results = [
        {"id": choice.method.key, **({"performance": choice.performance} if include_performance else {})}
        for choice in selected_choices
    ]
    structures = screen_physical.Structures(directory, candidate.structure if candidate else None)
    refold_candidates = ()
    if refold_summary is not None and any(key in binder_refolds.METHODS for key in selected):
        # Generation can add or remove files while the selected predictors run.
        refold_candidates = (candidate.example_id or candidate.label,) if candidate else tuple(
            item.example_id or item.label for item in structures.candidates
        )
    refolds = {}
    for choice, result in zip(selected_choices, results, strict=True):
        key = choice.method.key
        if not choice.applicable:
            result.update(status="inapplicable", reason=choice.reason)
            if key in binder_refolds.METHODS:
                refolds[key] = {"method": key, "status": "untested", "samples": [], "blocker": choice.reason}
            if on_line is not None:
                on_line(f"Skipped {choice.method.label}. {choice.reason}")
            continue
        if on_line is not None:
            on_line(f"Running {choice.method.label}.")
        if choice.method.operation == "recorded_evidence":
            report = evidence.coverage(screen_inventory.BY_KEY[key], include_values=True)
            measurement = _redact(report)
        elif key in catalogue_methods.BY_KEY:
            from rfproteina.disease.mcp_api import _AttestationDigest, _AttestationRevision

            report = catalogue_methods.BY_KEY[key].run(directory, example)
            if key == "cellgemma":
                from rfproteina.disease.mcp_api import _Prose

                # The free-text filter mistakes the nine-letter prefix of these two
                # HGNC symbols for a peptide. Keep the same local label for the
                # profile and its corresponding signed rows.
                profile = report.get("expression_profile")
                if isinstance(profile, dict) and isinstance(profile.get("genes"), list):
                    labels = ("CSGALNACT1", "CSGALNACT2")
                    profile["genes"] = [
                        _Prose(gene) if gene in labels else gene
                        for gene in profile["genes"]
                    ]
                    for row in report.get("genes") or ():
                        if isinstance(row, dict) and row.get("symbol") in labels:
                            row["symbol"] = _Prose(row["symbol"])
                    if report.get("first_gene") in labels:
                        report["first_gene"] = _Prose(report["first_gene"])
                # These are file identities from the producer. Preserve them before
                # the browser and MCP apply their sequence filtering to the report.
                for field in (
                    "control_sha256", "control_source_sha256",
                    "mean_delta_global_sha256", "decoder_weights_sha256", "prompt_sha256", "expression_profile_sha256",
                    "ligand_candidates_sha256", "expression_context_sha256",
                ):
                    digest = report.get(field)
                    if isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest):
                        report[field] = _AttestationDigest(digest)
                for field in ("revision", "expected_revision"):
                    revision = report.get(field)
                    if isinstance(revision, str) and re.fullmatch(r"[0-9a-f]{40}", revision):
                        report[field] = _AttestationRevision(revision)
            if key in local_screens.BY_KEY and "revision" in report:
                report["revision"] = _AttestationRevision(report["revision"])
            for name in ("manifest_sha256", "assets_sha256", "reference_version", "reference_content_sha256",
                         "candidate_structure_sha256", "molfile_sha256", "query_sha256", "reference_sha256",
                         "dataset_sha256", "profiles_sha256", "counts_sha256", "results_sha256",
                         "structure_sha256", "observed_positions_sha256", "reported_positions_sha256",
                         "coverage_sha256"):
                if isinstance(report.get(name), str) and re.fullmatch(r"[0-9a-f]{64}", report[name]):
                    report[name] = _AttestationDigest(report[name])
            if key == "tox21_interference" and isinstance(report.get("conditions"), list):
                for condition in report["conditions"]:
                    if (isinstance(condition, dict) and isinstance(condition.get("source_sha256"), str)
                            and re.fullmatch(r"[0-9a-f]{64}", condition["source_sha256"])):
                        condition["source_sha256"] = _AttestationDigest(condition["source_sha256"])
            if isinstance(report.get("input_sha256"), Mapping):
                report["input_sha256"] = {
                    k: _AttestationDigest(v) if isinstance(v, str) and re.fullmatch(r"[0-9a-f]{64}", v) else v
                    for k, v in report["input_sha256"].items()
                }
            measurement = _redact(report)
        elif key in screen_assays.FILES:
            if key == httk.METHOD_ID and choice.method.operation == "native_result_reader":
                report = httk_review.read(directory, example)
            else:
                report = screen_assays.safe_measure(directory, key, example)
            measurement = _redact_fresh_assay(key, report)
        elif key in screen_physical.METHODS:
            report = structures.measure(key)
            measurement = _redact(report)
        elif key in binder_refolds.METHODS:
            report = binder_refolds.screen_run(directory, key, example=example)
            refolds[key] = report
            measurement = _redact(report)
        else:
            try:
                report = _measure(directory, kind, key, candidate, structures)
            except (ImportError, OSError, RuntimeError, ValueError, OverflowError):
                report = {"blocker": "provider_or_input_unavailable"}
            report = report or {"blocker": "input_unavailable"}
            measurement = _verdict({key: report}, include_record=False).get(key, {})
        projected = {
            httk.METHOD_ID, molprobity_geometry.METHOD_ID, pdbcheck_screen.METHOD_ID, bond_angle_screen.METHOD_ID,
            toxscan.METHOD_ID, toxscan_ames.METHOD_ID, delphi_psr.METHOD_ID,
        }
        status = _status(key, measurement if key in projected else report)
        result.update(status=status, measurement=measurement)
        if key not in binder_refolds.METHODS:
            if key in ("qupkake", "sygma"):
                from rfproteina.disease.ligand_reports import visible_report

                # Structure hashes are validated locally. Never include the private dictionary in the panel.
                decisions = screen_decisions.evaluate(key, report, example=example) if visible_report(
                    report, measurement,
                ) else []
            else:
                decisions = screen_decisions.evaluate(key, measurement, example=example)
            if decisions and key in (
                molprobity_geometry.METHOD_ID, pdbcheck_screen.METHOD_ID, bond_angle_screen.METHOD_ID,
                "usalign", "dssp4", "tox21_interference", "toxicology_table",
                "bond_length", "clashes", "ligand_composition", "chembl_panel", "spyrmsd", "cypstrate",
                "bbbscope", "badapple2", "bayesherg", "scscore", "pybmds", "copairs", "thunor", "pknca", "openfe",
                "aiki_sol", "metapredict", "alchemlyb", "bindingdb_chemprop", "foldseek_search", "plasma_fold",
                "gearnet", "cath_s95", "contact_surface", "dockq", "fnat", "mmseqs", "uniref", httk.METHOD_ID,
                delphi_psr.METHOD_ID,
                ligand_caco2.METHOD_ID, "jazzy", "dimorphite_dl", "espsim", "fastsolv", "crest",
                "protein_sol", "solubility", *screen_assays.EXACT_LOOKUPS,
            ):
                # Do not let the public projection rescue a contradictory receipt.
                decisions = screen_decisions.replay(key, report, decisions, example=example)
            if decisions:
                result["candidate_decisions"] = _redact(decisions)
        if on_line is not None:
            on_line(f"Finished {choice.method.label} ({status}).")
    if refolds:
        combined = binder_refold_summary.summarize(
            refolds, candidates=refold_candidates if refold_summary is not None else None,
        )
        if combined is not None and refold_summary is not None:
            refold_summary.update(_redact(combined))
        for result in results:
            if result["id"] in refolds and result["status"] in ("reported", "partial"):
                rows = screen_decisions.refold_rows(result["id"], combined, example)
                if rows:
                    result["candidate_decisions"] = _redact(rows)
    return results
