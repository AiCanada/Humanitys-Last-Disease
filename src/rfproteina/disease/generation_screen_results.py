"""Printable observations from a saved screen, without loading providers or input artifacts."""

from __future__ import annotations

import hashlib
import math
import re
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from pathlib import Path

from rfproteina.disease import local_screen_readings, local_screens
from rfproteina.disease.binder_refold_summary import METHODS
from rfproteina.disease.publish import scrub_for_upload


@dataclass(frozen=True)
class ScreenReading:
    scope: str
    method: str
    outcome: str
    details: tuple[str, ...] = ()


# Only result blocks. In particular, choices carry published performance numbers,
# and the top-level sequence and interface summaries echo the first sample.
_RUN_BLOCKS = (
    "refold",
    "design_diversity",
    "prodigy_affinity",
    "vina_pose",
    "solubility",
    "protein_sol",
    "synthesis",
    "ligand_alerts",
    "ligand_solubility",
    "ligand_ames",
    "ligand_caco2",
    "ligand_dili",
    "ligand_microsomal_clearance",
    "delphi_psr",
    "molprobity_geometry",
    "pdbcheck",
    "bond_angle",
    "peptide_rbc_evidence",
    "qupkake",
    "sygma",
    "mhc_class_i",
    "toxicology",
)
_AXES = ("sequence_liability", "target_liability", "nucleic_liability")
_BY_SAMPLE = {
    "Interface": ("contact_ms", "clash_fraction", "interface_blocker"),
    "Sequence": ("gravy", "instability_index", "sequence_pass", "sequence_pass_basis", "sequence_blocker"),
    "Evaluation": ("sequence_identity", "ca_rmsd", "row_blocker"),
}
_SOURCES = {
    "recorded_evidence": "Recorded",
    "prepared_measurements": "Prepared",
    "structure_measurements": "Structure",
}
_TEXT_KEYS = {"unit", "units", "endpoint", "scale", "basis", "sequence_pass_basis", "classification", "result"}
_OUTCOMES = ("status", "state", "call", "verdict")
_CHILDREN = ("samples", "observations", "criteria", "results", "measurements", "predictions", "rows", "readings")
_NUMERIC_BLOCKS = (
    "metrics",
    "values",
    "cohort",
    "counts",
    "summary",
    "scores",
    "statistics",
    "residue_counts",
    "atom_counts",
    "residue_composition",
)
_PRIVATE = re.compile(
    r"(?:^|_)(?:id|key|token|password|secret|hash|sha256|path|file|email|seed|credential)(?:_|$)", re.I
)


def _token(value: object, *, unit: bool = False) -> str:
    """Keep named methods, endpoints, units and blocker codes. Omit free text and paths."""
    pattern = r"[\w%µ°Å.+()^ -]+(?:/[\w%µ°Å.+()^ -]+)*" if unit else r"[\w.+%() -]+"
    if not isinstance(value, str) or not 0 < len(value) <= 96 or not re.fullmatch(pattern, value):
        return ""
    if ".." in value or scrub_for_upload(value) != value:
        return ""
    return value.strip()


def _record(value: object) -> Mapping:
    return value if isinstance(value, Mapping) else {}


def _number(value: object, *, full_precision: bool = False) -> str:
    if isinstance(value, bool):
        return "yes" if value else "no"
    if type(value) is int and value.bit_length() <= 64:
        return str(value)
    if type(value) is float and math.isfinite(value):
        return str(value) if full_precision or value == 0.0 else f"{value:.8g}"
    return ""


def _fields(record: Mapping, *, recorded_rmsd: bool = False) -> Iterator[str]:
    """Keep individual values on their own scales. Do not copy provenance or arbitrary text."""
    for key, value in record.items():
        if not _token(key) or _PRIVATE.search(key) or key in _OUTCOMES or key == "meets_campaign_thresholds":
            continue
        if key in _NUMERIC_BLOCKS and isinstance(value, Mapping):
            for field, reading in value.items():
                if _token(field) and not _PRIVATE.search(field) and (number := _number(reading)):
                    prefix = key + " / " if key in ("residue_counts", "atom_counts", "residue_composition") else ""
                    yield f"{prefix}{field} = {number}"
        elif key in _TEXT_KEYS or key.endswith("_unit") or key.endswith("blocker"):
            if label := _token(value, unit="unit" in key):
                yield f"{key} = {label}"
        elif number := _number(value, full_precision=key == "ca_rmsd" or (recorded_rmsd and key == "value")):
            yield f"{key} = {number}"
        elif value is None and any(key in keys for keys in _BY_SAMPLE.values()) and not key.endswith("blocker"):
            yield f"{key} unavailable"


def _row(scope: str, method: str, record: Mapping, *, fallback: str = "") -> ScreenReading:
    outcome = next((word for key in _OUTCOMES if (word := _token(record.get(key)))), "")
    # Imported RMSD observations can have a source-specific endpoint label.
    details = tuple(_fields(record, recorded_rmsd=method == "Recorded / ca_rmsd"))
    if not outcome:
        outcome = fallback
    if not outcome:
        if any(k.endswith("blocker") and v for k, v in record.items()):
            outcome = "untested"
        elif any(" = " in field for field in details):
            outcome = "Recorded"
        else:
            outcome = "Unavailable"
    provider = _token(record.get("method"))
    if provider and provider != method.split(" / ")[-1]:
        method = f"{method} / {provider}"
    return ScreenReading(scope, method, outcome, details)


def _result_rows(scope: str, method: str, record: Mapping) -> Iterator[ScreenReading]:
    """Keep saved per-axis verdicts with their own values and the enclosing record's scope."""
    parent = _row(scope, method, record)
    axes = []
    echoes = set()
    for key, verdict in _record(record.get("verdicts")).items():
        axis = _token(key)
        if not axis or _PRIVATE.search(axis) or not isinstance(verdict, Mapping):
            continue
        outcome = next((word for k in _OUTCOMES if (word := _token(verdict.get(k)))), "")
        if not outcome:
            continue
        # Only the saved scalar fields belong here. Sources and annotations may contain private text.
        fields = ("value", "unit", "units", "threshold", "min", "max", "blocker")
        details = list(_fields({k: verdict[k] for k in fields if k in verdict}))
        direction = verdict.get("direction")
        if direction in ("min", "max"):
            details.append(f"direction = {direction}")
        axes.append(ScreenReading(scope, f"{parent.method} / {axis}", outcome, tuple(details)))
        # Some writers also put the same measured value directly on the enclosing block.
        field = "alert_count" if key == "structure_alerts" else key
        if (number := _number(verdict.get("value"))) and record.get(field) == verdict["value"]:
            echoes.add(f"{field} = {number}")
    if not axes:
        yield parent
        return
    remaining = tuple(field for field in parent.details if field not in echoes)
    if remaining or any(_token(record.get(k)) for k in _OUTCOMES):
        yield ScreenReading(scope, parent.method, parent.outcome, remaining)
    yield from axes


def _conflicting_ids(*values: object) -> bool:
    """A lookup key must agree with every identity recorded on the same observation."""
    claims = [value for value in values if value is not None and value != ""]
    return any(not isinstance(value, str) or not value.strip() or value != claims[0] for value in claims)


def _children(record: Mapping) -> Iterator[tuple[str, object, Mapping]]:
    for key in _CHILDREN:
        group = record.get(key)
        if isinstance(group, list):
            entries = enumerate(group, 1)
        elif isinstance(group, Mapping):
            entries = group.items()
        else:
            continue
        for index, (label, item) in enumerate(entries, 1):
            if isinstance(item, Mapping):
                sample_key = label if key == "samples" and isinstance(label, str) else None
                example, candidate = item.get("example_id"), item.get("candidate_id")
                if _conflicting_ids(
                    sample_key, example, candidate, record.get("candidate_id"), record.get("example_id")
                ):
                    yield "Separate record", None, item
                    continue
                identity = sample_key or example or candidate
                yield f"{key} {index}", identity, item


def screen_readings(screen: Mapping, summary: Mapping | None, *, legacy: bool = False) -> tuple[ScreenReading, ...]:
    """Number samples in the saved order without disclosing filenames or sequence identifiers."""
    from rfproteina.disease import screen_decisions

    scope = "Aggregate" if legacy else "Run"
    samples = [] if legacy else screen["samples"]
    numbers = {row["example_id"]: f"Sample {i}" for i, row in enumerate(samples, 1)}
    selection = _record(screen.get("method_selection"))
    selected = selection.get("selected")
    skipped = _record(selection.get("skipped"))
    results = []
    call = _token(screen.get("call")) or "Unavailable"
    flags = {
        k: screen[k]
        for k in ("ppi_pass", "pre_oracle_pass", "ppi_blocker", "metrics_blocker", "chain_blocker")
        if k in screen
    }
    results.append(ScreenReading(scope, "Screen call", call, tuple(_fields(flags))))
    states = dict(_record(screen.get("states")))
    for field, state in (("untested", "untested"), ("hits", "hit")):
        if isinstance(group := screen.get(field), list):
            for axis in group:
                if _token(axis):
                    states.setdefault(axis, state)
    for group in _AXES:
        for key, value in _record(screen.get(group)).items():
            if _token(key) and isinstance(value, Mapping):
                results.append(_row(scope, key, value, fallback=_token(states.pop(key, None))))
    for axis, state in states.items():
        if _token(axis):
            results.append(ScreenReading(scope, axis, _token(state) or "Unavailable"))

    positions = {}
    for sample in samples:
        example = sample["example_id"]
        label = "Separate record" if _conflicting_ids(example, sample.get("candidate_id")) else numbers[example]
        positions[example] = label
        for name, keys in _BY_SAMPLE.items():
            if block := {k: sample[k] for k in keys if k in sample}:
                results.append(_row(label, name, block))
        for key in ("interface_quality", "chemical_liability", "modality_screen", "proteome_offtarget"):
            if block := _record(sample.get(key)):
                conflict = _conflicting_ids(example, block.get("example_id"), block.get("candidate_id"))
                results.append(_row("Separate record" if conflict else label, key, block))

    votes = {row["example_id"]: row for row in summary["samples"]} if summary else {}
    for identity, row in votes.items():
        details = []
        for method, vote in row["votes"].items():
            reason = _token(row.get("reasons", {}).get(method))
            details.append(f"{method} = {vote}" + (f" ({reason})" if reason else ""))
        results.append(ScreenReading(numbers[identity], "Two of three", row["status"], tuple(details)))

    # Keep execution status and native observations intact. A candidate can have
    # several independent endpoints and can be a nomination without a structure.
    if not legacy:
        for key, decisions in screen_decisions.recorded(screen).items():
            labels = positions
            fractions = (screen_decisions.clash_fractions(screen_decisions.cli_measurement(screen, key))
                         if key == "clashes" else {})
            if key == "toxscan_fingerprint_ames":
                labels = {"sha256-" + hashlib.sha256(k.encode()).hexdigest(): v for k, v in positions.items()}
            nominations = {}
            for decision in decisions:
                candidate = decision["candidate_id"]
                index = nominations.setdefault(candidate, len(nominations) + 1)
                position = labels.get(candidate, f"Record {index}")
                method = f"Candidate verdict / {key}"
                if endpoint := _token(decision.get("endpoint")):
                    method += f" / {endpoint}"
                reason = screen_decisions.display_reason(key, decision, clash_fraction=fractions.get(candidate))
                details = (f"basis = {decision['basis']}", scrub_for_upload(reason))
                results.append(ScreenReading(position, method, decision["decision"], details))

    def add_block(key: str, block: Mapping, source: str = "") -> None:
        name = f"{source} / {key}" if source else key
        candidate = block.get("candidate_id")
        label = numbers.get(candidate, "Separate record") if isinstance(candidate, str) else scope
        if _conflicting_ids(candidate, block.get("example_id")):
            label = "Separate record"
        if source == "Prepared" and key in local_screens.BY_KEY:
            provider = local_screens.BY_KEY[key]
            if not local_screen_readings.valid_record(key, block):
                reason = provider.blocked or _token(block.get("blocker")) or local_screen_readings.INCOMPLETE
                results.append(ScreenReading(label, name, "untested", (reason,)))
                return
            results.append(ScreenReading(label, name, block["status"], (provider.model, provider.limitation)))
            if not legacy:
                for i, item in enumerate(block["samples"], 1):
                    position = numbers.get(item["candidate_id"], f"Record {i}")
                    if _conflicting_ids(
                        item["candidate_id"], item.get("example_id"), candidate, block.get("example_id")
                    ):
                        position = "Separate record"
                    if item["status"] == "reported":
                        details = tuple(local_screen_readings.fields(key, item["values"]))
                    else:
                        details = (_token(item.get("blocker")) or "No result for this candidate",)
                    results.append(ScreenReading(position, name, item["status"], details))
            return
        results.extend(_result_rows(label, name, block))
        if legacy:
            return
        for row_number, identity, item in _children(block):
            label = numbers.get(identity) if isinstance(identity, str) else None
            # Only include scores that the existing summary could assign to this vote.
            if (
                source == "Structure"
                and key in METHODS
                and (not label or votes.get(identity, {}).get("votes", {}).get(key) not in ("pass", "fail"))
            ):
                continue
            if row_number.startswith("samples ") and identity and not label:
                continue
            child = _token(item.get("name")) if row_number.startswith("criteria ") else ""
            results.extend(_result_rows(label or row_number, f"{name} / {child}" if child else name, item))
            if key == "bond_angle" and "calibrated" in item:
                from rfproteina.disease.bond_angle_screen import CALIBRATION_METHOD, validate_calibration

                if calibrated := validate_calibration(item["calibrated"]):
                    results.extend(_result_rows(label or row_number, CALIBRATION_METHOD, calibrated))

    present = set(_record(screen.get("states")))
    for key in _RUN_BLOCKS:
        if block := _record(screen.get(key)):
            add_block(key, block)
            present.add(key)
    for group, source in _SOURCES.items():
        for key, block in _record(selection.get(group)).items():
            if not _token(key) or key in skipped or (isinstance(selected, list) and key not in selected):
                continue
            if isinstance(block, Mapping):
                # A prepared result can be saved verbatim as the corresponding run block too.
                if source == "Prepared" and key == "ligand_alerts" and block and block == screen.get(key):
                    continue
                add_block(key, block, source)
                present.add(key)
    for key, reason in skipped.items():
        if _token(key):
            provider = local_screens.BY_KEY.get(key)
            detail = provider.blocked if provider and provider.blocked else _token(reason)
            results.append(ScreenReading(scope, key, "skipped", (detail or "Reason unavailable",)))
    if isinstance(selected, list):
        for key in selected:
            if _token(key) and key not in present and key not in skipped:
                results.append(ScreenReading(scope, key, "Selected", ("No separate method record",)))
    return tuple(results)


def native_history_readings(directory: Path, sample_order: tuple[str, ...]) -> tuple[ScreenReading, ...]:
    """Render saved picker receipts separately after checking their model digests."""
    from rfproteina.disease import catalogue_history
    from rfproteina.disease.archive_redaction import digest_matches
    from rfproteina.disease.handoff_evidence import native_history_observations
    from rfproteina.disease.screen import _design_text, sample_cifs

    if not catalogue_history.native_scopes(directory):
        return ()
    files = sample_cifs(directory)
    names = tuple(dict.fromkeys((*sample_order, *files)))
    positions = {name: f"Sample {i}" for i, name in enumerate(names, 1)}
    digests = {}
    results = []
    for observation in native_history_observations(directory, set(files)):
        if not isinstance(record := observation.record, Mapping):
            continue
        name = observation.example
        scope = positions.get(name, "Run")
        method = f"Saved structure screen / {observation.method}"
        if not name:
            results.extend(_result_rows(scope, method, record))
            continue
        if name not in digests:
            try:
                text = _design_text(files[name])
            except (OSError, ValueError, RuntimeError):
                text = None
            digests[name] = hashlib.sha256(text.encode("utf-8")).hexdigest() if text else None
        digest = observation.context.get("input_sha256")
        if not digest_matches(directory, files[name], digest, digests[name], decoded=True,
                              record_path=directory / observation.source):
            reason = "Saved structure identity could not be verified."
            results.append(ScreenReading(scope, method, "untested", (reason,)))
            continue
        if observation.locator.endswith("/candidate_decisions") or "/candidate_decisions/" in observation.locator:
            if (endpoint := _token(record.get("endpoint"))) and endpoint != observation.method:
                method += f" / {endpoint}"
            details = tuple(f"{key} = {scrub_for_upload(record[key])}" for key in ("basis", "reason")
                            if isinstance(record.get(key), str))
            results.append(ScreenReading(scope, method, _token(record.get("decision")) or "Unavailable", details))
        elif record.get("scope") == "candidate" and isinstance(record.get("samples"), list):
            for child in record["samples"]:
                if isinstance(child, Mapping) and child.get("candidate_id") == name:
                    results.extend(_result_rows(scope, method, child))
        else:
            results.extend(_result_rows(scope, method, record))
    return tuple(results)
