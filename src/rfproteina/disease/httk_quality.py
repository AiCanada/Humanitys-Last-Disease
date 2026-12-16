"""Review EPA httk human input quality independently of simulated exposure."""

from __future__ import annotations

import hashlib
import math
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease import httk, httk_identity, httk_review, ligand_inputs
from rfproteina.disease.corpus_provenance import declare

ENDPOINT = "httk_input_quality"
# Canonical assay columns exported from EPA httk 2.7.4 by scripts/install_httk_quality.py.
INDEX_SHA256 = "c53476068e768baffd9599f0bad8b3736f4962ec8c09c9cf036a180b82b5cfda"
# Match measured_human_inputs() in httk_worker.R. These are assay input guards only.
_CLINT_PVALUE = 0.05
_FUP_FLOOR = 1e-4


def index_path() -> Path:
    return httk_identity.index_path().with_name("human-assays-2.7.4.tsv")


def load_index() -> dict[tuple[str, str], tuple[str, ...]]:
    raw = ligand_inputs.read_regular(index_path(), 1024 * 1024, "httk_assay_index", ValueError)
    if hashlib.sha256(raw).hexdigest() != INDEX_SHA256:
        raise ValueError("Unverified EPA httk assay index")
    return {(cas, sid): tuple(values) for cas, sid, *values in
            (line.split("\t") for line in raw.decode("ascii").splitlines())}


def _parts(text: str, sizes: tuple[int, ...]) -> list[float]:
    values = [float(x) for x in text.split(",")]
    if len(values) not in sizes or any(not math.isfinite(x) or x < 0 for x in values):
        raise ValueError("Invalid assay measurement")
    if len(values) > 1 and not values[1] <= values[0] <= values[2]:
        raise ValueError("Inconsistent assay bounds")
    return values


def check(row: Mapping, values: tuple[str, ...]) -> tuple[bool, str] | None:
    """Use the reference values, never infer a failure from a missing simulation."""
    if len(values) != 5 or not all(isinstance(value, str) for value in values):
        return None
    clint_text, clint_ref, p_text, fup_text, fup_ref = values
    if clint_ref not in httk._CLINT_REFERENCES or fup_ref not in httk._FUP_REFERENCES:
        return None
    try:
        clint = _parts(clint_text, (1, 4))
        fup = _parts(fup_text, (1, 3))
        # The fourth value is authoritative for a distribution. A single
        # clearance estimate can have no reported p-value.
        p = clint[3] if len(clint) == 4 else _parts(p_text, (1,))[0] if p_text else None
    except (ValueError, OverflowError):
        return None
    if max(fup) > 1 or (p is not None and p > 1):
        return None
    accepted = fup[0] >= _FUP_FLOOR and (p is None or p <= _CLINT_PVALUE)
    if accepted:
        expected = {
            "clint_ul_min_per_million_hepatocytes": clint[0], "clint_reference": clint_ref,
            "fraction_unbound_plasma": fup[0], "fraction_unbound_plasma_reference": fup_ref,
        }
        if row.get("status") != "reported" or row.get("human_in_vitro") != expected:
            return None
    elif row.get("status") != "untested" or row.get("blocker") != httk_review.UNAVAILABLE:
        return None
    clearance = ("Single clearance estimate without a reported p-value is allowed" if p is None
                 else f"Clearance p = {p} (maximum {_CLINT_PVALUE})")
    return accepted, (f"EPA httk input quality only. {clearance}. "
                      f"Plasma fraction unbound = {fup[0]} (minimum {_FUP_FLOOR}).")


def assess(report: Mapping, example: str | None) -> dict[str, tuple[bool, str] | None]:
    """Require a consistent v2 result and verify the full identity again during replay."""
    from rfproteina.disease.mcp_api import _httk_view

    try:
        if (report.get("method") != httk.METHOD or not report.get("members")
                or not report.get("manifest_sha256")
                or (report.get("status") == "untested" and report.get("blocker") != "httk_no_usable_results")
                or report.get("corpus_provenance") != declare(httk.METHOD)
                or httk_review._canonical(report) != httk_review._canonical(_httk_view(report))):
            return {}
        members = report["members"]
        if example is not None and (report["scope"] != "candidate" or len(members) != 1
                                    or members[0]["candidate_id"] != example):
            return {}
        results = {row["candidate_id"]: None for row in members}
        if not all(results) or len(results) != len(members):
            return {}
        try:
            identities = httk_identity.load_index()
            inputs = load_index()
        except (ValueError, OSError):
            return results
        for row in members:
            key = row.get("cas"), row.get("dtxsid")
            if key in inputs and key in identities and identities[key] == row.get("reference_inchikey"):
                results[row["candidate_id"]] = check(row, inputs[key])
        return results
    except (KeyError, AttributeError, TypeError, ValueError, OverflowError, RecursionError):
        return {}
