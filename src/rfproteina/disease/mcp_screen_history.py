"""Read the most recent saved catalogue receipt for each method in one selection."""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from datetime import datetime
from urllib.parse import urlsplit

from rfproteina.disease import catalogue_history, catalogue_methods
from rfproteina.disease.mcp_api import (
    _ADMET_DIGEST,
    PROGRAM,
    _AttestationDigest,
    _redact,
    _reject_unknown,
    _shown,
    _validation_scope,
)

_PK_ROWS = 10
_VERSION = re.compile(r"[A-Za-z0-9][A-Za-z0-9.+_-]{0,79}")
_DIGEST_FIELDS = {
    "chembl_structure_check": ("molfile_sha256",),
    "biogen_solubility": ("reference_sha256",),
    "dssp4": ("structure_sha256",),
    "usalign": ("query_sha256", "reference_sha256"),
    "pknca": ("results_sha256",),
    "msbuddy": ("summary_sha256",),
    "pybmds": ("dataset_sha256",),
    "tox21_interference": ("reference_content_sha256", "candidate_structure_sha256"),
}
_COUNTS = {
    "chembl_structure_check": ("issue_count",),
    "copairs": ("candidate_profiles", "scored_candidate_profiles", "comparison_profiles", "feature_count"),
    "dssp4": ("residue_count",),
    "usalign": ("aligned_length", "query_length", "reference_length"),
    "pknca": ("excluded_count",),
    "tcplfit2": ("observations", "distinct_concentrations"),
    "thunor": ("treated_wells", "control_wells", "treated_fitted_wells", "control_fitted_wells"),
    "tox21_interference": ("total_conditions", "observed_conditions"),
}


def _text(value: object, limit: int = 1024) -> str | None:
    if isinstance(value, str) and 0 < len(value) <= limit and value.strip():
        return str(_redact(value))
    return None


def _number(value: object) -> bool:
    return (type(value) is int and value.bit_length() <= 63) or (type(value) is float and math.isfinite(value))


def _digest_fields(source: Mapping, keys: tuple[str, ...]) -> dict:
    return {
        key: _AttestationDigest(source[key]) for key in keys
        if isinstance(source.get(key), str) and _ADMET_DIGEST.fullmatch(source[key])
    }


def _exposure(record: Mapping, status: str) -> dict:
    """Keep individual intervals, units and exclusions. Subject IDs stay in the original table."""
    rows = record.get("records")
    if not isinstance(rows, list):
        return {}
    result: dict = {"records": [], "record_count": len(rows)}
    interval_unit = _text(record.get("interval_time_unit"), 64)
    for raw in rows[:_PK_ROWS]:
        if not isinstance(raw, Mapping) or raw.get("parameter") not in ("auclast", "cmax", "tmax"):
            continue
        row = {"parameter": raw["parameter"]}
        if interval_unit and _number(raw.get("start")) and (raw.get("end") == "Inf" or _number(raw.get("end"))):
            row.update(start=raw["start"], end=raw["end"])
            result["interval_time_unit"] = interval_unit
        if raw.get("exclusion"):
            row["excluded"] = True
        else:
            unit = _text(raw.get("unit"), 64)
            if (status not in ("reported", "partial") or not unit or unit in ("NA", "NaN")
                    or not _number(raw.get("value"))):
                continue
            row.update(value=raw["value"], unit=unit)
        result["records"].append(row)
    return result


def _measurement(method: str, status: str, raw: Mapping) -> dict:
    if method == "cellgemma":
        from rfproteina.disease.mcp_cellgemma import project_cellgemma

        return project_cellgemma(raw if "status" in raw else {**raw, "status": status})

    screen = catalogue_methods.BY_KEY[method]
    result = {"method": method, "status": status}
    if raw.get("operation") == screen.operation:
        result["operation"] = screen.operation
    blocker = _text(raw.get("blocker"))
    if blocker:
        result["blocker"] = blocker
    result.update(_digest_fields(raw, ("manifest_sha256", *_DIGEST_FIELDS.get(method, ()))))
    inputs = raw.get("input_sha256")
    if isinstance(inputs, Mapping):
        keys = (*getattr(screen, "files", ()), *getattr(screen, "fixed_files", ()))
        if method == "tox21_interference":
            keys = screen.picker_inputs
        result["input_sha256"] = _digest_fields(inputs, keys)
    for name in ("provider_version", "reported_provider_version", "producer_version_supplied", "tool_version",
                 "package_version", "rdkit_version", "reference_version"):
        value = raw.get(name)
        if isinstance(value, str) and _VERSION.fullmatch(value):
            result[name] = _AttestationDigest(value) if _ADMET_DIGEST.fullmatch(value) else _text(value)
    for key in _COUNTS.get(method, ()):
        value = raw.get(key)
        if type(value) is int and 0 <= value < 2**63:
            result[key] = value
    if method == "pknca":
        result.update(_exposure(raw, status))
    if (
        method == "biogen_solubility" and status in ("reported", "partial")
        and raw.get("relation") in ("=", "<", "<=", ">", ">=") and raw.get("unit") == "log10(ug/mL)"
        and _number(raw.get("solubility_ph")) and _number(raw.get("log10_solubility"))
    ):
        result.update({key: raw[key] for key in ("relation", "unit", "solubility_ph", "log10_solubility")})
    return result


def _performance(raw: Mapping) -> dict:
    if raw.get("status") not in ("published_benchmark", "local_benchmark", "reference_dependent",
                                 "source_evidence", "not_verified"):
        return {}
    evidence = {key: text for key in ("status", "summary", "basis", "interpretation", "significance")
                if (text := _text(raw.get(key), 2048))}
    if not all(key in evidence for key in ("summary", "basis", "interpretation")):
        return {}
    source = _text(raw.get("source"), 512)
    if source:
        try:
            url = urlsplit(source)
            if url.scheme == "https" and url.hostname and url.username is None and not url.query:
                evidence["source"] = source
        except ValueError:
            pass
    return evidence


def read_screening_history(arguments: Mapping[str, object]) -> dict:
    """Replay saved browser receipts for this scope without opening models or running methods."""
    _reject_unknown(arguments, {"directory", "candidate_id"})
    path, candidate = _validation_scope(arguments, screening=True)
    results = []
    for saved in catalogue_history.latest(path, candidate):
        # latest() verifies the method, status, UTC timestamp and scope against the receipt filename.
        row = {key: saved[key] for key in ("id", "status", "recorded_at")}
        timestamp = datetime.fromisoformat(row["recorded_at"])
        row["recorded_at"] = timestamp.isoformat(timespec="microseconds").replace("+00:00", "Z")
        reason = _text(saved.get("reason"))
        if "reason" in saved:
            row["reason"] = reason or "The recorded reason is unavailable in this summary."
        raw = saved.get("measurement")
        if isinstance(raw, Mapping):
            measurement = _measurement(row["id"], row["status"], raw)
            row["measurement"] = measurement
            if measurement["status"] != row["status"]:
                row["status"] = measurement["status"]
                row["reason"] = measurement["blocker"]
        evidence = saved.get("performance")
        if isinstance(evidence, Mapping) and (performance := _performance(evidence)):
            row["performance"] = performance
        results.append(row)
    return {"program": PROGRAM, "directory": _shown(path), "candidate_id": candidate, "results": results}
