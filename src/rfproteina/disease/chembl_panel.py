"""Review one complete, local ChEMBL activity export. No queries leave the run directory."""

from __future__ import annotations

import hashlib
import json
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease import ligand_admet, ligand_inputs, ligand_safety

METHOD = "chembl_panel"
EXPORT = "chembl_activities.json"
AXES = {target["chembl_id"]: axis for axis, target in ligand_safety.CHEMBL_TARGETS.items()}
_LIMIT = 1000
_IDS = ("molecule_chembl_id", "document_chembl_id", "target_chembl_id", "assay_chembl_id")
_GROUP = (*_IDS, "standard_type")
_QUALITY = ("possible_duplicate", "validity_flag")
_BOUNDS = ("<", "<=", ">", ">=")


def _identity(text: str) -> str:
    """Require both the full key and the original isomeric chemical form."""
    from rdkit import Chem, rdBase

    if not isinstance(text, str) or not text or len(text) > 16384 or any(c.isspace() for c in text):
        raise ValueError("invalid_structure")
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text)
        if mol is None or not (key := Chem.MolToInchiKey(mol)):
            raise ValueError("invalid_structure")
        graph = Chem.MolToSmiles(mol, isomericSmiles=True)
    return hashlib.sha256(f"{key}\0{graph}".encode()).hexdigest()


def _fields(pairs: list) -> dict:
    data = dict(pairs)
    if len(data) != len(pairs):
        raise ValueError("duplicate_field")
    return data


def _page(data: bytes) -> list:
    payload = json.loads(data, object_pairs_hook=_fields)
    if not isinstance(payload, dict):
        raise ValueError("invalid_response")
    page, rows = payload.get("page_meta"), payload.get("activities")
    if (not isinstance(page, dict) or not isinstance(rows, list) or not 1 <= len(rows) <= _LIMIT
            or any(type(page.get(k)) is not int for k in ("offset", "total_count", "limit"))
            or page["offset"] != 0 or page["total_count"] != len(rows) or page["limit"] < len(rows)
            or page.get("next", True) is not None or page.get("previous", True) is not None):
        raise ValueError("incomplete_page")
    return rows


def _group(row: Mapping) -> tuple:
    if (any(not isinstance(row.get(k), str) or not re.fullmatch(r"CHEMBL[1-9][0-9]{0,11}", row[k]) for k in _IDS)
            or row["target_chembl_id"] not in AXES or row.get("standard_type") not in ("Ki", "Kd", "IC50")):
        raise ValueError("unsupported_group")
    return tuple(row[k] for k in _GROUP)


def _measurement(row: dict) -> tuple[float, list[str]]:
    raw = row.get("standard_value")
    if (row.get("target_tax_id") != "9606" or row.get("target_organism") != "Homo sapiens"
            or any(row.get(k, False) is not None for k in
                   ("assay_variant_accession", "assay_variant_mutation", "standard_upper_value"))
            or type(row.get("standard_flag")) is not int or row["standard_flag"] != 1
            or type(row.get("potential_duplicate")) is not int or row["potential_duplicate"] not in (0, 1)
            or "data_validity_comment" not in row or row.get("standard_units") != "nM"
            or type(raw) not in (str, int, float)):
        raise ValueError("measurement_mismatch")
    value = float(raw)
    if not 0 <= value < math.inf:
        raise ValueError("invalid_concentration")
    flags = ["possible_duplicate"] if row["potential_duplicate"] else []
    if row["data_validity_comment"] is not None:
        flags.append("validity_flag")
    return value, flags


def _endpoint(row: Mapping) -> str:
    axis = AXES[row["target_chembl_id"]]
    return f"{axis} {row['standard_type']} - {row['assay_chembl_id']} - {row['document_chembl_id']}"


def _digest(record: Mapping) -> str:
    fields = {k: v for k, v in record.items() if k != "review_sha256"}
    return hashlib.sha256(json.dumps(fields, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _matches(rows: list, wanted: set[str]) -> tuple[dict, Counter, int]:
    groups = defaultdict(list)
    bounded = Counter()
    seen = set()
    molecules = {}
    identities = {}
    unassigned = 0
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("invalid_activity")
        number = row.get("activity_id")
        if type(number) is not int or number <= 0 or number in seen:
            raise ValueError("invalid_activity_id")
        seen.add(number)
        relation = row.get("standard_relation")
        # Some publisher rows have an explicit null graph. A bound without a graph
        # cannot be attributed even when another row has the same activity type.
        if "canonical_smiles" in row and row["canonical_smiles"] is None and relation in _BOUNDS:
            _group(row)
            unassigned += 1
            continue
        identity = _identity(row.get("canonical_smiles"))
        if not _hash(identity):
            raise ValueError("missing_identity")
        compound = row.get("molecule_chembl_id")
        if not isinstance(compound, str) or identities.setdefault(compound, identity) != identity:
            raise ValueError("inconsistent_compound")
        if identity not in wanted:
            continue
        group = _group(row)
        if molecules.setdefault(identity, group[0]) != group[0]:
            raise ValueError("ambiguous_molecule_id")
        if relation in _BOUNDS:
            bounded[identity] += 1
            continue
        if relation != "=":
            raise ValueError("unknown_relation")
        value, flags = _measurement(row)
        groups[identity, group].append({"activity_id": number, "value_nm": value, "flags": flags})
    return groups, bounded, unassigned


def review(directory: Path, example: str | None) -> dict:
    """Match a regular file to named nominations. A bound can never supply a concentration."""
    scope, rows, blocker = ligand_inputs.bounded_smiles_candidates(
        directory, max_bytes=ligand_admet.MAX_INPUT_BYTES, max_rows=ligand_admet.MAX_CANDIDATES,
    )
    if scope != "candidate_table" or blocker:
        raise ValueError("named_table_required")
    nominees = {}
    for row in ligand_inputs.nominated_rows(rows, example):
        if (len(row) != 2 or not ligand_admet.valid_candidate_id(row[0]) or row[0] in nominees
                or "." in row[1]):
            raise ValueError("invalid_nomination")
        nominees[row[0]] = _identity(row[1])
    if not nominees:
        raise ValueError("nomination_missing")
    content = ligand_inputs.read_regular(directory / EXPORT, 8 * 1024 * 1024, "chembl", ValueError)
    records = _page(content)
    groups, bounded, unassigned = _matches(records, set(nominees.values()))
    observations = []
    for name, identity in nominees.items():
        for (key, group), readings in groups.items():
            if key != identity:
                continue
            if len(observations) >= 512:
                raise ValueError("too_many_groups")
            item = dict(zip(_GROUP, group, strict=True))
            value = statistics.median(r["value_nm"] for r in readings)
            if not math.isfinite(value):
                raise ValueError("invalid_median")
            item.update(candidate_id=name, structure_sha256=identity, source=EXPORT, unit="nM", relation="=",
                        endpoint=_endpoint(item), readings=readings, value=value)
            observations.append(item)
    result = {
        "method": METHOD, "status": "recorded" if observations else "untested", "sample_observations": 0,
        "metric_cells": 0, "attached_observations": len(observations), "omitted_observations": 0,
        "observations": observations, "activity_export": hashlib.sha256(content).hexdigest(),
        "export_rows": len(records), "bounded_excluded": sum(bounded.values()),
        # Candidate names must be values so that public projections can redact them.
        "nominees": [{"candidate_id": n, "structure_sha256": h} for n, h in nominees.items()],
        "unassigned_bounds": unassigned,
    }
    result["review_sha256"] = _digest(result)
    return result


def _hash(value: object) -> bool:
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def _valid(record: Mapping, example: str | None) -> bool:
    rows, nominees = record["observations"], record["nominees"]
    if (not isinstance(nominees, list) or not 1 <= len(nominees) <= ligand_admet.MAX_CANDIDATES
            or any(not isinstance(n, Mapping) or set(n) != {"candidate_id", "structure_sha256"}
                   for n in nominees)):
        return False
    names = {n["candidate_id"]: n["structure_sha256"] for n in nominees}
    if (set(record) != {"method", "status", "sample_observations", "metric_cells", "attached_observations",
                        "omitted_observations", "observations", "activity_export", "export_rows", "bounded_excluded",
                        "nominees", "review_sha256", "unassigned_bounds"}
            or record["method"] != METHOD or record["status"] != "recorded" or not _hash(record["activity_export"])
            or not isinstance(rows, list) or not 1 <= len(rows) <= 512
            or len(names) != len(nominees)
            or any(not isinstance(n, str) or not ligand_admet.valid_candidate_id(n) or not _hash(h)
                   for n, h in names.items())
            or (example is not None and set(names) != {example})
            or any(type(record[k]) is not int or record[k] != 0 for k in
                   ("sample_observations", "metric_cells", "omitted_observations"))
            or type(record["attached_observations"]) is not int or len(rows) != record["attached_observations"]
            or type(record["export_rows"]) is not int or type(record["bounded_excluded"]) is not int
            or type(record["unassigned_bounds"]) is not int or record["unassigned_bounds"] < 0
            or not 0 <= record["bounded_excluded"] < record["export_rows"] <= _LIMIT
            or _digest(record) != record["review_sha256"]):
        return False
    groups = set()
    ids = {}
    molecules = {}
    identities = {}
    for row in rows:
        if (not isinstance(row, Mapping) or set(row) != set(_GROUP) | {
            "candidate_id", "structure_sha256", "source", "unit", "relation", "endpoint", "readings", "value"
        }):
            return False
        name = row["candidate_id"]
        _group(row)
        readings = row["readings"]
        group = (name, row["endpoint"])
        compound, form = row["molecule_chembl_id"], row["structure_sha256"]
        if (name not in names or row["structure_sha256"] != names[name] or row["source"] != EXPORT
                or molecules.setdefault(form, compound) != compound or identities.setdefault(compound, form) != form
                or row["unit"] != "nM" or row["relation"] != "=" or row["endpoint"] != _endpoint(row)
                or group in groups or type(row["value"]) not in (int, float)
                or not isinstance(readings, list) or not 1 <= len(readings) <= _LIMIT):
            return False
        groups.add(group)
        seen = set()
        for r in readings:
            if not isinstance(r, Mapping) or set(r) != {"activity_id", "value_nm", "flags"}:
                return False
            number = r["activity_id"]
            identity = (names[name], row["endpoint"], row["molecule_chembl_id"], r["value_nm"], r["flags"])
            if (type(number) is not int or number <= 0 or number in seen or ids.setdefault(number, identity) != identity
                    or type(r["value_nm"]) not in (float, int) or not 0 <= r["value_nm"] <= sys.float_info.max
                    or r["flags"] not in ([], [_QUALITY[0]], [_QUALITY[1]], list(_QUALITY))):
                return False
            seen.add(number)
        if row["value"] != statistics.median(r["value_nm"] for r in readings):
            return False
    return len(ids) + record["bounded_excluded"] + record["unassigned_bounds"] <= record["export_rows"]


def readings(record: Mapping, example: str | None) -> list:
    """Validate the complete saved receipt before trusting any of its group medians."""
    try:
        return record["observations"] if _valid(record, example) else []
    except (KeyError, TypeError, ValueError, RecursionError, OverflowError):
        return []
