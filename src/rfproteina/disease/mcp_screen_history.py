"""Read the most recent saved catalogue receipt for each method in one selection."""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from datetime import datetime
from urllib.parse import urlsplit

from rfproteina.disease import catalogue_history, catalogue_methods, local_screen_readings, local_screens
from rfproteina.disease.mcp_api import (
    _ADMET_DIGEST,
    PROGRAM,
    _AttestationDigest,
    _AttestationRevision,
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
    "dssp4": ("structure_sha256", "observed_positions_sha256", "reported_positions_sha256", "coverage_sha256"),
    "usalign": ("query_sha256", "reference_sha256"),
    "pknca": ("results_sha256",),
    "msbuddy": ("summary_sha256",),
    "pybmds": ("dataset_sha256",),
    "copairs": ("profiles_sha256",),
    "thunor": ("counts_sha256",),
    "tox21_interference": ("reference_content_sha256", "candidate_structure_sha256"),
}
_COUNTS = {
    "chembl_structure_check": ("issue_count", "highest_penalty"),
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
        if not isinstance(raw, Mapping) or raw.get("parameter") not in ("auclast", "cmax", "tmax", "tfirst", "tlast"):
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
    if record.get("status") == status and status in ("reported", "partial"):
        from rfproteina.disease.catalogue_reference import pknca_sampling

        if sampling := pknca_sampling(record):
            result["peak_sampling"] = sampling["peak_sampling"]
            result["timing_sha256"] = _AttestationDigest(sampling["timing_sha256"])
    return result


def _measurement(method: str, status: str, raw: Mapping) -> dict:
    if method in catalogue_history.NATIVE_METHODS:
        return catalogue_history.native_measurement(method, dict(raw))
    if method == "cellgemma":
        from rfproteina.disease.mcp_cellgemma import project_cellgemma

        return project_cellgemma(raw if "status" in raw else {**raw, "status": status})

    screen = catalogue_methods.HISTORY_BY_KEY[method]
    result = {"method": method, "status": status}
    if raw.get("operation") == screen.operation:
        result["operation"] = screen.operation
    blocker = _text(raw.get("blocker"))
    if blocker:
        result["blocker"] = blocker
    result.update(_digest_fields(raw, ("manifest_sha256", *_DIGEST_FIELDS.get(method, ()))))
    if method in local_screens.BY_KEY:
        from rfproteina.disease import corpus_provenance

        if screen.blocked:
            return {"method": method, "status": "untested", "blocker": screen.blocked}
        if status in ("reported", "partial") and (
            raw.get("status") != status or not local_screen_readings.valid_record(method, raw)
        ):
            return {"method": method, "status": "untested", "blocker": local_screen_readings.INCOMPLETE}
        result.update(_digest_fields(raw, ("assets_sha256",)))
        if isinstance(raw.get("revision"), str) and re.fullmatch("[0-9a-f]{40}", raw["revision"]):
            result["revision"] = _AttestationRevision(raw["revision"])
        for name in ("candidate_id", "model", "limitation"):
            if value := _text(raw.get(name)):
                result[name] = value
        provenance = corpus_provenance.declare(method)
        if raw.get("corpus_provenance") in (provenance, _redact(provenance)):
            result["corpus_provenance"] = _redact(provenance)
        if status in ("reported", "partial") or (
            status == "untested" and raw.get("status") == status and local_screen_readings.valid_record(method, raw)
        ):
            result.update(attempted=raw["attempted"], reported=raw["reported"], samples=[])
            for sample in raw["samples"]:
                item = {"method": method, "candidate_id": _redact(sample["candidate_id"]), "status": sample["status"]}
                if sample["status"] == "reported":
                    item["values"] = _redact(sample["values"])
                else:
                    item["blocker"] = _text(sample["blocker"]) or "No result for this candidate."
                result["samples"].append(item)
        return result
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
    if method == "chembl_structure_check" and raw.get("molfile_format") in ("V2000", "V3000", "unknown"):
        result["molfile_format"] = raw["molfile_format"]
    if method in ("msbuddy", "biogen_solubility", "tcplfit2", "pybmds", "copairs", "thunor", "pknca", "dssp4"):
        name = _text(raw.get("candidate_id"), 256)
        if name and name == raw["candidate_id"] and name.isprintable() and "/" not in name and "\\" not in name:
            result["candidate_id"] = name
    if method == "dssp4" and status == raw.get("status") == "reported":
        from rfproteina.disease import dssp_coverage

        values = dssp_coverage.values(raw) or dssp_coverage.assignments(raw)
        result.update({k: v for k, v in values.items() if k not in _DIGEST_FIELDS[method]})
    if method == "thunor" and status == raw.get("status") and status in ("reported", "partial"):
        from rfproteina.disease.catalogue_assays import thunor_values

        values = thunor_values(raw)
        labels = ("cell_line", "plate_id", "control_label")
        if values and all(not values[k] or _text(values[k], 256) == values[k] for k in labels):
            result.update(_redact(values))
    if method == "copairs" and status == raw.get("status") and status in ("reported", "partial"):
        from rfproteina.disease.catalogue_assays import copairs_values

        values = copairs_values(raw)
        if values and _text(values["condition_id"], 256) == values["condition_id"]:
            result.update(_redact(values))
    if method == "pybmds" and status == raw.get("status") == "reported":
        from rfproteina.disease.catalogue_reference import pybmds_values

        values = pybmds_values(raw)
        if values and all(_text(values[k], 160) == values[k] for k in ("endpoint", "dose_unit")):
            result.update(_redact(values))
    if method == "tcplfit2" and status == raw.get("status") == "reported":
        from rfproteina.disease.catalogue_assays import tcplfit2_values

        values = tcplfit2_values(raw)
        if values and _text(values["assay_id"], 256) == values["assay_id"]:
            result.update(_redact(values))
    if method == "msbuddy":
        from rfproteina.disease.catalogue_chemistry import msbuddy_values

        if status == "reported" and (values := msbuddy_values(raw)):
            result.update(_redact(values))
    if method == "tox21_interference":
        from rfproteina.disease import ligand_admet, tox21_interference

        name = _text(raw.get("candidate_id"), 128)
        if name and name == raw["candidate_id"] and ligand_admet.valid_candidate_id(name):
            result["candidate_id"] = name
        if status in ("reported", "partial"):
            if raw.get("status") != status or not tox21_interference.valid_record(raw):
                return {"method": method, "status": "untested", "blocker": local_screen_readings.INCOMPLETE}
            if "identity_note" in raw:
                result["identity_note"] = raw["identity_note"]
            result["matched_sample_ids"] = list(raw["matched_sample_ids"])
            result["conditions"] = [
                {
                    "aid": condition["aid"], "label": condition["label"], "revision": condition["revision"],
                    "source_sha256": _AttestationDigest(condition["source_sha256"]),
                    "missing_sample_ids": list(condition["missing_sample_ids"]),
                    "observations": [
                        {"sid": row["sid"], "outcome": row["outcome"], "replicates": _redact(row["replicates"])}
                        for row in condition["observations"]
                    ],
                }
                for condition in raw["conditions"]
            ]
        elif raw.get("matched_sample_ids") == []:
            result["matched_sample_ids"] = []
    if method == "usalign":
        for key, limit in (("candidate_id", 256), ("reference_id", 160), ("query_chain", 16), ("reference_chain", 16)):
            text = _text(raw.get(key), limit)
            if text and text == raw[key] and text.isprintable() and "/" not in text and "\\" not in text:
                result[key] = text
        for key in ("query_coverage", "reference_coverage", "query_tm_score", "reference_tm_score", "rmsd_angstrom"):
            if _number(raw.get(key)) and 0 <= raw[key] <= (math.inf if key == "rmsd_angstrom" else 1):
                result[key] = raw[key]
    if method == "pknca":
        result.update(_exposure(raw, status))
    if (
        method == "biogen_solubility" and status in ("reported", "partial")
        and raw.get("relation") in ("=", "<", "<=", ">", ">=") and raw.get("unit") == "log10(ug/mL)"
        and raw.get("solubility_ph") == 6.8 and _number(raw.get("log10_solubility"))
    ):
        result.update({key: raw[key] for key in ("relation", "unit", "solubility_ph", "log10_solubility")})
        identifier = raw.get("internal_id")
        if isinstance(identifier, str) and re.fullmatch("Mol[1-9][0-9]{0,3}", identifier):
            result["internal_id"] = identifier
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
            elif "candidate_decisions" in saved:
                from rfproteina.disease import screen_decisions

                # latest() checked the raw receipt. A public projection may withhold an identifier.
                if row["id"] not in catalogue_methods.PROJECTED_NOMINATIONS or screen_decisions.replay(
                    row["id"], measurement, saved["candidate_decisions"]
                ):
                    row["candidate_decisions"] = _redact(saved["candidate_decisions"])
        evidence = saved.get("performance")
        if isinstance(evidence, Mapping) and (performance := _performance(evidence)):
            row["performance"] = performance
        results.append(row)
    return {"program": PROGRAM, "directory": _shown(path), "candidate_id": candidate, "results": results}
