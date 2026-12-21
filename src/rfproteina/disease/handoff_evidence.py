"""Read saved molecular evidence with explicit scopes and verification status."""

from __future__ import annotations

import csv
import hashlib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from rfproteina.disease import screen
from rfproteina.disease.archive_redaction import digest_matches, verified_entry
from rfproteina.disease.binder_refold_summary import CAMPAIGN_CRITERIA, METHODS, from_screen
from rfproteina.disease.campaign_receipts import parse_campaign_json
from rfproteina.disease.generation_run_status import _screen_rows
from rfproteina.disease.generation_screen_results import _AXES, _BY_SAMPLE, _RUN_BLOCKS, _SOURCES
from rfproteina.disease.handoff_molecules import MolecularIdentity
from rfproteina.disease.validation_checks import _read_bench_record, synthesis_receipt_attached
from rfproteina.utils.metrics_files import PENDING, PRIMARY, RECEIPT, csv_records, file_sha256, verified_receipt


@dataclass
class MetricTable:
    path: Path
    stage: str
    status: str
    blocker: str
    rows: dict[Path, tuple[dict[str, str], str | None]] = field(default_factory=dict)


def metric_tables(directory: Path, designs: list[Path]) -> list[MetricTable]:
    """Keep each table's actual cells, even when its provenance cannot be verified."""
    tables = []
    for folder, default_stage in (("inference_metrics", "generation"), ("evaluation_metrics", "evaluation")):
        parent = directory / folder
        paths = sorted(parent.glob("per_example_metrics*.csv"))
        if not paths:
            paths = [parent / PRIMARY]
        for path in paths:
            stage = "evaluation" if path.name.endswith("_reeval.csv") else default_stage
            try:
                if path.stat().st_size > screen._METRICS_FILE_LIMIT:
                    raise ValueError("metrics_too_large")
                with path.open(encoding="utf-8-sig", newline="") as stream:
                    records = csv_records(stream)
                    header = next(records)
                    if not all(name.strip() for name in header) or len(set(map(str.strip, header))) != len(header):
                        raise ValueError("metrics_columns_repeated_or_empty")
                    raw = []
                    for row in records:
                        if len(row) != len(header) or any("\x00" in cell for cell in row):
                            raise ValueError("metrics_row_invalid")
                        raw.append(dict(zip(header, row, strict=True)))
            except FileNotFoundError:
                tables.append(MetricTable(path, stage, "missing", "metrics_not_recorded"))
                continue
            except (csv.Error, UnicodeError, ValueError, OSError, StopIteration) as error:
                reason = str(error) if str(error).startswith("metrics_") else "metrics_unreadable"
                tables.append(MetricTable(path, stage, "unverified", reason))
                continue
            _, blocker = screen._metrics_table(directory, path)
            status = "unverified" if blocker else "recorded_legacy"
            if (parent / RECEIPT).is_file() and (parent / PRIMARY).is_file():
                receipt, receipt_blocker = verified_receipt(parent, file_sha256(parent / PRIMARY))
                expected = receipt.reports.get(path.name) if receipt else None
                current = file_sha256(path)
                # Additional reports have their own checksums in the publication receipt.
                bridge = verified_entry(directory, path, current, "metrics") if expected != current else None
                published = (
                    not receipt_blocker
                    and expected
                    and (current == expected or (bridge and bridge["original_sha256"] == expected))
                )
                extra_report = (
                    path.name != PRIMARY
                    and not (parent / PENDING).exists()
                    and not (stage == "evaluation" and (directory / "inference_metrics" / PENDING).exists())
                )
                if published and (not blocker or extra_report):
                    status, blocker = "verified", None
                elif receipt_blocker or path.name == PRIMARY or expected:
                    status, blocker = "unverified", receipt_blocker or blocker or "metrics_provenance_mismatch"
            bindings, _ = screen._design_rows(raw, designs)
            tables.append(MetricTable(path, stage, status, blocker or "", bindings))
    return tables


def metric_interest(tables: Sequence[MetricTable], path: Path) -> tuple[str, bool, str]:
    """A matched design row wins. Never borrow the chain from a different design."""
    names, verified = set(), set()
    for table in tables:
        row, blocker = table.rows.get(path, ({}, None))
        if not blocker and (name := screen._chain_of_interest([row])):
            names.add(name)
            if table.status in {"verified", "recorded_legacy"}:
                verified.add(name)
    if len(names) == 1:
        name = names.pop()
        return name, name in verified, ""
    return "", False, "recorded_chain_assignment_disagreement" if names else ""


def read_saved_screen(directory: Path) -> tuple[dict, str]:
    try:
        record = screen.read_screen(directory)
        status, _, _, _ = _screen_rows(directory)
    except (OSError, ValueError, RecursionError):
        return {}, "screen_unreadable"
    if status == "invalid":
        return dict(record or {}), "screen_invalid_layout"
    return (dict(record), "") if record else ({}, "screen_not_recorded")


def screen_identity(directory: Path, saved: Mapping, example: str, path: Path, decoded_sha: str) -> tuple[str, str]:
    if not saved:
        return "missing", "screen_not_recorded"
    if saved.get("job_mismatch"):
        return "unverified", "screen_job_mismatch"
    samples = saved.get("samples")
    if not isinstance(samples, list):
        return "unverified", "aggregate_screen_only"
    matches = [row for row in samples if isinstance(row, dict) and row.get("example_id") == example]
    if len(matches) != 1 or matches[0].get("candidate_id", example) != example:
        return "unverified", "duplicate_or_missing_screen_row"
    digest = matches[0].get("design_text_sha256")
    if not digest:
        return "unverified", "legacy_screen_without_design_digest"
    if not digest_matches(directory, path, digest, decoded_sha, decoded=True):
        return "unverified", "screen_design_digest_mismatch"
    return "verified", ""


def _mapping(value: object) -> Mapping:
    return value if isinstance(value, Mapping) else {}


def refold_rows(saved: Mapping, example: str) -> dict[str, list[Mapping]]:
    reports = _mapping(_mapping(saved.get("method_selection")).get("structure_measurements"))
    return {
        method: [
            row for row in report.get("samples", []) if isinstance(row, Mapping) and row.get("example_id") == example
        ]
        for method in METHODS
        if (report := reports.get(method)) and isinstance(report, Mapping) and isinstance(report.get("samples"), list)
    }


def refold_identity(
    directory: Path,
    path: Path,
    digest: str,
    identity: MolecularIdentity,
    row: Mapping,
    *,
    record_path: Path | None = None,
) -> str:
    """Check source bytes and the recorded target and binder chain roles."""
    if not digest_matches(directory, path, row.get("design_sha256"), digest, record_path=record_path):
        return "design_identity_unverified"
    binders, targets = identity.designed, identity.targets
    if identity.blocker or not identity.verified_roles or len(binders) != 1 or not targets:
        return "chain_assignment_unverified"
    if row.get("binder_chain") != binders[0].chain or row.get("target_chains") is None:
        return "chain_assignment_unverified"
    expected = {item.chain for item in targets}
    recorded = row.get("target_chains")
    if not isinstance(recorded, list) or not all(isinstance(chain, str) for chain in recorded):
        return "chain_assignment_unverified"
    if len(recorded) != len(expected) or set(recorded) != expected:
        return "chain_assignment_unverified"
    mapping = row.get("chain_mapping")
    if mapping is not None and (
        not isinstance(mapping, Mapping)
        or set(mapping) != expected | {binders[0].chain}
        or not all(isinstance(chain, str) and chain for chain in mapping.values())
        or len(set(mapping.values())) != len(mapping)
    ):
        return "prediction_chain_mapping_unverified"
    return ""


def refold_verdicts(
    directory: Path,
    path: Path,
    digest: str,
    identity: MolecularIdentity,
    saved: Mapping,
    example: str,
    screen_status: str,
) -> tuple[str, list[dict]]:
    """Apply the existing two-of-three vote after checking its candidate identity."""
    selection = _mapping(saved.get("method_selection"))
    reports = _mapping(selection.get("structure_measurements"))
    rows = refold_rows(saved, example)
    applicable = False
    if (
        not identity.blocker
        and identity.verified_roles
        and len(identity.designed) == 1
        and identity.targets
        and all(
            item.modality in {"protein", "peptide"} and item.sequence for item in identity.designed + identity.targets
        )
    ):
        from rfproteina.disease.binder_refold_metrics import chain_sequences

        try:
            chains = chain_sequences(path)
            applicable = chains == {item.chain: item.sequence for item in identity.designed + identity.targets}
        except (ValueError, OSError, RuntimeError, KeyError, ImportError):
            pass
    checked = {}
    for method in METHODS:
        report = reports.get(method)
        if not isinstance(report, Mapping):
            continue
        measurements = []
        for raw in rows.get(method, []):
            row = dict(raw)
            if row.get("status") == "scored" and not row.get("blocker"):
                reason = (
                    "screen_design_identity_unverified"
                    if screen_status != "verified"
                    else "canonical_protein_complex_required"
                    if not applicable
                    else refold_identity(directory, path, digest, identity, row)
                )
                if reason:
                    row.update(status="untested", blocker=reason)
                else:
                    # A fresh refold on the archived file can coexist with one
                    # on the source bytes. Both have now verified the same design.
                    row["design_sha256"] = digest
            measurements.append(row)
        checked[method] = {**report, "samples": measurements}
    summary = from_screen(
        {
            **saved,
            "samples": [{"example_id": example}],
            "method_selection": {**selection, "structure_measurements": checked},
        }
    )
    result = summary["samples"][0] if summary and summary["samples"] else {}
    verdicts = []
    for method in METHODS:
        recorded = rows.get(method, [])
        row = recorded[0] if len(recorded) == 1 else {}
        verdicts.append(
            {
                "method": method,
                "verdict": result.get("votes", {}).get(method, "untested"),
                "blocker": result.get("reasons", {}).get(
                    method, "" if result.get("votes", {}).get(method) in {"pass", "fail"} else "method_report_absent"
                ),
                "recorded_status": row.get("status", ""),
                "metrics": dict(_mapping(row.get("metrics"))),
                "criteria": {
                    key: {"operator": op, "threshold": threshold, "unit": unit}
                    for key, (op, threshold, unit) in CAMPAIGN_CRITERIA.items()
                },
                "corpus_provenance": row.get("corpus_provenance", {}),
                "binder_chain": row.get("binder_chain", ""),
                "target_chains": row.get("target_chains", []),
                "chain_mapping": row.get("chain_mapping", {}),
            }
        )
    return result.get("status", "unresolved") if applicable else "not_applicable", verdicts


@dataclass
class Observation:
    method: str
    source: str
    locator: str
    example: str
    record: object
    context: dict = field(default_factory=dict)


_OMIT = object()
_SCOPED_COLLECTIONS = {
    "samples",
    "observations",
    "results",
    "measurements",
    "predictions",
    "rows",
    "readings",
    "verdicts",
    "per_sample",
    "by_sample",
    "per_candidate",
    "by_candidate",
    "candidate_results",
    "per_design",
    "by_design",
}
_CONTEXT_FIELDS = {
    "method",
    "unit",
    "units",
    "scale",
    "endpoint",
    "threshold",
    "thresholds",
    "criteria",
    "cuts",
    "corpus_provenance",
    "protocol",
    "basis",
    "direction",
    "scope",
}


def _partition(method: str, source: str, record: object, known: set[str], *, locator: str = "") -> list[Observation]:
    """Extract only explicitly named candidate records; preserve independent run-level observations."""
    found: list[Observation] = []
    aliases = (
        {"sha256-" + hashlib.sha256(name.encode()).hexdigest(): name for name in known}
        if method == "toxscan_fingerprint_ames"
        else {}
    )

    def visit(
        value: object, scope: str, pointer: str, context: dict, keyed: str = "", collection: bool = False
    ) -> object:
        if isinstance(value, Mapping):
            claims = [v for v in (keyed, value.get("example_id"), value.get("candidate_id")) if v not in (None, "")]
            if any(not isinstance(v, str) for v in claims) or len({aliases.get(v, v) for v in claims}) > 1:
                return _OMIT
            claim = aliases.get(claims[0], claims[0]) if claims else ""
            if claim and (claim not in known or (scope and scope != claim)):
                return _OMIT
            own = scope or claim
            metadata = {**context, **{key: value[key] for key in _CONTEXT_FIELDS if key in value}}
            pruned = {}
            for key, child in value.items():
                child_claim = key if collection and (key in known or key in aliases) else ""
                part = visit(child, own, f"{pointer}/{key}", metadata, child_claim, key in _SCOPED_COLLECTIONS)
                if part is not _OMIT:
                    pruned[key] = part
            if own and not scope:
                found.append(Observation(method, source, pointer, own, pruned, context))
                return _OMIT
            return pruned
        if keyed and not scope:
            own = aliases.get(keyed, keyed)
            found.append(Observation(method, source, pointer, own, visit(value, own, pointer, context), context))
            return _OMIT
        if keyed and aliases.get(keyed, keyed) != scope:
            return _OMIT
        if isinstance(value, list):
            parts = [visit(child, scope, f"{pointer}/{index}", context) for index, child in enumerate(value)]
            return [part for part in parts if part is not _OMIT]
        return value

    remainder = visit(record, "", locator, {})
    if remainder is not _OMIT and remainder not in ({}, [], None):
        found.insert(0, Observation(method, source, locator, "", remainder))
    return found


def _structure_observations(method: str, source: str, report: object, known: set[str], *,
                            locator: str) -> list[Observation]:
    """Keep calibrated angle restraints in their own method artifact and preserve historical CCD records."""
    if method == "pdbcheck" and isinstance(report, Mapping) and "samples" in report:
        from rfproteina.disease.mcp_api import _pdbcheck_view

        verified = _pdbcheck_view(report)
        if "samples" not in verified:
            return [Observation(method, source, locator, "", verified)]
        by_id = {sample["candidate_id"]: sample for sample in verified["samples"]}
        # Only validated fields can enter a verdict. A nested samples field in
        # the raw input must never replace the provider's actual measurement.
        if verified["scope"] == "candidate" and verified["samples"]:
            verified["candidate_id"] = verified["samples"][0]["candidate_id"]
        entries = _partition(method, source, verified, known, locator=locator)
        for item in entries:
            if item.example and (sample := by_id.get(item.example)):
                item.context.update(native_screen_receipt=True, input_sha256=sample.get("input_sha256"),
                                    pdbcheck_measurement=True)
        return entries
    if (method != "bond_angle" or not isinstance(report, Mapping) or not isinstance(report.get("samples"), list)
            or not any(isinstance(row, Mapping) and "calibrated" in row for row in report["samples"])):
        return _partition(method, source, report, known, locator=locator)
    from rfproteina.disease.bond_angle_screen import CALIBRATION_METHOD, validate_calibration
    from rfproteina.disease.mcp_api import _bond_angle_view

    # Validate the parent scope, producer, counters and uniqueness as well as
    # each nested receipt. A valid-looking child cannot repair a malformed report.
    validated = _bond_angle_view(report)
    if "samples" not in validated:
        return [Observation(method, source, locator, "", validated)]
    if validated["scope"] == "candidate" and validated["samples"]:
        validated["candidate_id"] = validated["samples"][0]["candidate_id"]

    samples, calibrated = [], []
    for index, row in enumerate(validated["samples"]):
        if not isinstance(row, Mapping) or "calibrated" not in row:
            samples.append(row)
            continue
        samples.append({key: value for key, value in row.items() if key != "calibrated"})
        example = row.get("candidate_id")
        result = validate_calibration(row["calibrated"])
        if isinstance(example, str) and example in known and result:
            calibrated.append(Observation(CALIBRATION_METHOD, source, f"{locator}/samples/{index}/calibrated",
                                          example, result, {"input_sha256": row.get("input_sha256"),
                                                            "native_screen_receipt": True}))
    return [*_partition(method, source, {**validated, "samples": samples}, known, locator=locator), *calibrated]


def _decision_observations(method: str, source: str, records: object, known: set[str], *,
                           locator: str) -> list[Observation]:
    blocks = _partition(method, source, records, known, locator=locator)
    if method == "bond_angle":
        from rfproteina.disease.bond_angle_screen import CALIBRATION_METHOD

        for item in blocks:
            if isinstance(item.record, Mapping) and item.record.get("endpoint") == CALIBRATION_METHOD:
                item.method = CALIBRATION_METHOD
    return blocks


def native_history_observations(directory: Path, known: set[str]) -> list[Observation]:
    """Keep independently saved structure-screen receipts and their exact model identities."""
    from rfproteina.disease import catalogue_history

    found = []
    for scope in sorted(catalogue_history.native_scopes(directory)):
        rows = catalogue_history.latest(directory, None if scope == "run" else scope, include_source=True)
        for row in rows:
            method = row["id"]
            if method not in catalogue_history.NATIVE_METHODS:
                continue
            source, locator = row["source"], row["source_locator"]
            report = row.get("measurement")
            if not isinstance(report, Mapping):
                if scope == "run":
                    found.append(Observation(method, source, locator, "", {"status": row["status"],
                                             "blocker": row.get("reason", "")},
                                             {"recorded_at": row["recorded_at"], "native_screen_receipt": True}))
                continue
            by_id = {sample["candidate_id"]: sample.get("input_sha256") for sample in report.get("samples", [])}
            if report.get("scope") == "candidate":
                if len(by_id) != 1 or next(iter(by_id)) not in known:
                    continue
                report = {**report, "candidate_id": next(iter(by_id))}
            blocks = _structure_observations(method, source, report, known, locator=locator + "/measurement")
            blocks.extend(_decision_observations(method, source, row.get("candidate_decisions", []), known,
                                                  locator=locator + "/candidate_decisions"))
            for item in blocks:
                item.context.update(recorded_at=row["recorded_at"], native_screen_receipt=True)
                if item.example and (digest := by_id.get(item.example)):
                    item.context["input_sha256"] = digest
            found.extend(blocks)
    return found


def observations(directory: Path, saved: Mapping, known: set[str]) -> list[Observation]:
    """Retain per-method records and their saved units, scales and corpus provenance."""
    result = []
    source = "screen.json"
    for group in _AXES:
        for method, record in _mapping(saved.get(group)).items():
            result.extend(_partition(method, source, record, known, locator=f"/{group}/{method}"))
    for method in (
        *_RUN_BLOCKS,
        "cuts",
        "bar_axes",
        "states",
        "hits",
        "untested",
        "designed_interface_quality",
        "sequence_developability",
        "chemical_liability",
        "modality_screen",
        "designed_interface",
        "replaced",
    ):
        if method in saved:
            result.extend(_structure_observations(method, source, saved[method], known, locator=f"/{method}"))
    if saved:
        result.append(
            Observation(
                "screen_call",
                source,
                "",
                "",
                {
                    key: saved[key]
                    for key in (
                        "screen_version",
                        "call",
                        "bar",
                        "ppi_pass",
                        "pre_oracle_pass",
                        "ppi_blocker",
                        "metrics_blocker",
                        "job_mismatch",
                        "inputs",
                        "code",
                    )
                    if key in saved
                },
            )
        )
    if isinstance(samples := saved.get("samples"), list):
        for row in samples:
            if not isinstance(row, Mapping) or row.get("example_id") not in known:
                continue
            fields = set()
            for method, keys in _BY_SAMPLE.items():
                block = {key: row[key] for key in keys if key in row}
                fields.update(block)
                if block:
                    result.extend(_partition(method, source, {"example_id": row["example_id"], **block}, known))
            # The rest includes chemistry, off-target and modality-specific evidence.
            additional = {}
            for key, value in row.items():
                if key in fields or key == "example_id":
                    continue
                if isinstance(value, Mapping | list):
                    result.extend(_partition(key, source, {"example_id": row["example_id"], "record": value}, known))
                else:
                    additional[key] = value
            if additional:
                result.extend(
                    _partition("sample_record", source, {"example_id": row["example_id"], **additional}, known)
                )
    selection = _mapping(saved.get("method_selection"))
    for group in _SOURCES:
        for method, record in _mapping(selection.get(group)).items():
            result.extend(_structure_observations(method, source, record, known,
                                                  locator=f"/method_selection/{group}/{method}"))
    for method, reason in _mapping(selection.get("skipped")).items():
        result.append(
            Observation(method, source, "/method_selection/skipped", "", {"status": "skipped", "blocker": reason})
        )
    if selection:
        for method, decisions in _mapping(selection.get("candidate_decisions")).items():
            result.extend(
                _decision_observations(method, source, decisions, known,
                                       locator=f"/method_selection/candidate_decisions/{method}")
            )
        for field in ("decisions", "selected", "candidate_id"):
            if field in selection:
                result.extend(_partition(field, source, selection[field], known, locator=f"/method_selection/{field}"))
    # An attached observation is evidence from its own recorded method.
    attached = directory / "screening_observations.json"
    try:
        record = parse_campaign_json(attached.read_text(encoding="utf-8-sig"))
    except (OSError, ValueError, RecursionError):
        record = {}
        if attached.exists():
            result.append(
                Observation(
                    "screening_observations",
                    attached.name,
                    "",
                    "",
                    {"status": "untested", "blocker": "attached_observations_unreadable"},
                )
            )
    for method, block in _mapping(record).items():
        result.extend(_partition(method, attached.name, block, known, locator=f"/{method}"))
    result.extend(native_history_observations(directory, known))
    return result


def experimental_snapshot(directory: Path) -> tuple[dict | None, str, bool]:
    record, detail = _read_bench_record(directory)
    return record, detail, synthesis_receipt_attached(directory)


def experimental(
    directory: Path,
    example: str,
    known: set[str] = frozenset(),
    *,
    snapshot: tuple[dict | None, str, bool] | None = None,
) -> dict:
    record, detail, synthesis = snapshot if snapshot is not None else experimental_snapshot(directory)
    if record is None:
        return {
            "scope": "none",
            "status": "not_recorded",
            "blocker": detail,
            "record": {},
            "run_record": {},
            "synthesis_receipt": synthesis,
        }
    status = record.get("status")
    run_record = (
        {
            key: value
            for key, value in record.items()
            if key not in known
            and not (isinstance(value, dict) and (value.get("example_id") or value.get("candidate_id")))
        }
        if isinstance(status, str) and status.strip()
        else {}
    )
    if example and isinstance(entry := record.get(example), dict):
        status = entry.get("status")
        return {
            "scope": "candidate",
            "status": status if isinstance(status, str) and status.strip() else "not_recorded",
            "record": entry,
            "blocker": "" if isinstance(status, str) and status.strip() else "bench_status_missing",
            "run_record": run_record,
            "synthesis_receipt": synthesis,
        }
    if run_record:
        return {
            "scope": "run",
            "status": run_record["status"],
            "record": run_record,
            "run_record": run_record,
            "blocker": "",
            "synthesis_receipt": synthesis,
        }
    return {
        "scope": "none",
        "status": "not_recorded",
        "blocker": "no_matching_experimental_record",
        "record": {},
        "run_record": {},
        "synthesis_receipt": synthesis,
    }
