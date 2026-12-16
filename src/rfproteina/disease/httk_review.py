"""Read previously computed EPA httk v2 results without launching a simulation."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease import httk, ligand_inputs
from rfproteina.disease.corpus_provenance import declare

MANIFEST = "httk_review.json"
RESULTS = "httk_results.json"
INPUTS = (MANIFEST, RESULTS)
MAX_RESULT_BYTES = 256 * 1024
UNAVAILABLE = "httk_human_inputs_unavailable"


def supplied(directory: Path) -> bool:
    """An incomplete review must never fall through to a fresh calculation."""
    return any((directory / f).exists() or (directory / f).is_symlink() for f in INPUTS)


def _file(path: Path, limit: int) -> tuple[bytes | None, str | None]:
    try:
        return ligand_inputs.read_regular(path, limit, "httk_review", ValueError), None
    except ValueError as error:
        return None, str(error)


def manifest_bytes(directory: Path) -> tuple[bytes | None, str | None]:
    return _file(directory / MANIFEST, httk.MAX_MANIFEST_BYTES)


def result_bytes(directory: Path) -> tuple[bytes | None, str | None]:
    return _file(directory / RESULTS, MAX_RESULT_BYTES)


def _canonical(value: object) -> str:
    # Unlike dict equality, this distinguishes booleans from numeric counts.
    return json.dumps(value, sort_keys=True, allow_nan=False)


def _validated(directory: Path, example: str | None) -> dict:
    from rfproteina.disease.mcp_api import _httk_view
    from rfproteina.disease.validation_checks import _candidates, _inventory

    live = directory / httk.MANIFEST
    if live.exists() or live.is_symlink():
        raise ValueError("Separate saved review and simulation inputs")
    manifest, _ = manifest_bytes(directory)
    data, _ = result_bytes(directory)
    if not manifest or not data:
        raise ValueError("Incomplete EPA httk review")
    plan = httk.prepare_manifest(directory, manifest, None, whole_table=True)
    if plan.blocker or not plan.members or any(m.blocker for m in plan.members):
        raise ValueError("Unverified EPA nominations")
    raw = json.loads(data, object_pairs_hook=httk._unique)
    if (not isinstance(raw, dict) or raw.get("scope") != "run" or raw.get("status") not in ("reported", "partial")
            or raw.get("manifest_sha256") != plan.manifest_sha256
            or raw.get("corpus_provenance") != declare(httk.METHOD)
            or _canonical(raw) != _canonical(_httk_view(raw))):
        raise ValueError("Inconsistent archived EPA report")
    members = {m.name: m for m in plan.members}
    seen = set()
    for row in raw["members"]:
        name = row["candidate_id"]
        m = members[name]
        if (name in seen or m.reference != (row["cas"], row["dtxsid"]) or m.compound_id != row["compound_id"]
                or m.reference_inchikey != row["reference_inchikey"]
                or (row["status"] != "reported" and row.get("blocker") != UNAVAILABLE)):
            raise ValueError("Inconsistent archived EPA member")
        seen.add(name)
    if seen != members.keys() or (example is not None and example not in seen):
        raise ValueError("Incomplete EPA coverage")
    # The named molecular nominations are authoritative. A larger generation
    # folder can only be reviewed through an individually matched selection.
    candidates = _candidates(_inventory(directory))
    ids = [c.example_id for c in candidates]
    if ids and example is None and (set(ids) != seen or len(ids) != len(seen)):
        raise ValueError("Ambiguous EPA selection")
    if ids and example is not None and ids.count(example) != 1:
        raise ValueError("Ambiguous EPA candidate")
    if example is None:
        return raw
    selected, = [r for r in raw["members"] if r["candidate_id"] == example]
    result = {**raw, "scope": "candidate", "attempted": 1, "members": [selected]}
    if selected["status"] == "reported":
        result.update(status="reported", reported=1)
    else:
        result.pop("provider")
        result.update(status="untested", reported=0, blocker="httk_no_usable_results")
    return result


def read(directory: Path, example: str | None = None) -> dict:
    """Validate the entire archive before selecting one candidate. Return no untrusted text on failure."""
    try:
        return _validated(directory, example)
    except (OSError, TypeError, ValueError, RuntimeError, AttributeError, KeyError, OverflowError):
        return {"status": "untested", "blocker": "httk_record_invalid"}


def eligible(report: Mapping) -> bool:
    """A named input-coverage finding is reviewable even when the underlying simulation was untested."""
    return bool(report.get("members"))
