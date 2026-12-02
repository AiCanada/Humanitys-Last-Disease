"""Validate historical MetFrag records without preparing or running a new screen."""

from __future__ import annotations

import re
from collections.abc import Mapping
from math import isfinite
from pathlib import Path
from typing import NoReturn

from rfproteina.disease import corpus_provenance, ligand_admet, ligand_inputs, metfrag_runtime

METHOD_ID = "metfrag"
METHOD = "metfrag_local_fragmenter_2_6_11"
ENDPOINT = "msms_candidate_fragment_explanation"
MANIFEST = "metfrag.json"
ADDUCT = "[M+H]+"
_PROTON_MASS = 1.007276466621
_MAX_CANDIDATES = 32
_MAX_PEAKS = 500
_HASH = re.compile(r"[a-f0-9]{64}")
_SETTINGS = {
    "precursor_mz": (20.0, 1500.0),
    "precursor_ppm": (0.5, 50.0),
    "fragment_ppm": (0.0, 100.0),
    "fragment_da": (0.0, 0.05),
}
_UNTESTED_ROWS = frozenset({"metfrag_unsupported_candidate", "metfrag_precursor_mismatch"})
BLOCKERS = frozenset(
    {
        "metfrag_manifest_missing",
        "invalid_metfrag_manifest",
        "metfrag_peaks_unreadable",
        "metfrag_invalid_peaks",
        "metfrag_candidates_unreadable",
        "metfrag_no_candidates",
        "metfrag_candidates_over_limit",
        "metfrag_duplicate_candidate",
        "metfrag_candidate_scope_missing",
        "metfrag_rdkit_unavailable",
        "metfrag_no_precursor_matches",
        "metfrag_unsupported_candidate",
        "metfrag_precursor_mismatch",
        "metfrag_invalid_report",
        *metfrag_runtime.BLOCKERS,
    }
)


class MetfragError(ValueError):
    """A named validation error or retirement refusal."""


def _number(value: object, lower: float, upper: float) -> bool:
    return type(value) in (int, float) and lower <= value <= upper


def prepare(directory: Path, candidate: str | None = None) -> NoReturn:
    """Refuse a new MetFrag nomination without reading inputs."""

    raise MetfragError(metfrag_runtime.RETIRED)


def installed() -> bool:
    return False


def _base() -> dict:
    return {
        "method": METHOD,
        "endpoint": ENDPOINT,
        "release": metfrag_runtime.RELEASE,
        "jar_sha256": metfrag_runtime.JAR_SHA256,
        "adduct": ADDUCT,
        "status": "untested",
        "candidates": [],
        "corpus_provenance": corpus_provenance.declare(METHOD, against=ENDPOINT),
    }


def _comparison(candidates: list[dict]) -> dict:
    """Count experimental alternatives once per evaluated graph in this spectrum."""
    by_structure = {}
    tested = 0
    for row in candidates:
        if row["status"] == "untested":
            continue
        tested += 1
        evidence = (row["fragmenter_score"], row["explained_peaks"])
        if by_structure.setdefault(row["candidate_sha256"], evidence) != evidence:
            raise MetfragError("metfrag_invalid_report")
    scores = [score for score, _ in by_structure.values()]
    top = max(scores, default=0)
    return {
        "tested_nominations": tested,
        "distinct_structures": len(scores),
        "top_scoring_structures": scores.count(top) if top > 0 else 0,
    }


def screen_run(directory: Path, candidate: str | None = None) -> dict:
    """Return an untested record without reading inputs or invoking a provider."""

    return {**_base(), "blocker": metfrag_runtime.RETIRED}


def report_view(raw: object) -> dict:
    """Validate prepared scientific fields and keep private measurement inputs out of shared views."""
    report = _base()
    invalid = {**report, "blocker": "metfrag_invalid_report"}
    attestation = ("method", "endpoint", "release", "jar_sha256", "adduct")
    if not isinstance(raw, Mapping) or any(raw.get(key) != report[key] for key in attestation):
        return invalid
    status, blocker, source = (raw.get(key) for key in ("status", "blocker", "candidates"))
    if status == "untested" and source == [] and isinstance(blocker, str) and blocker in BLOCKERS:
        return {**report, "blocker": blocker}
    digest, peaks, scope = (raw.get(key) for key in ("spectrum_sha256", "input_peak_count", "scope"))
    if not (
        isinstance(digest, str)
        and _HASH.fullmatch(digest)
        and type(peaks) is int
        and 3 <= peaks <= _MAX_PEAKS
        and ligand_inputs.valid_saved_smiles_scope(scope, source)
        and 0 < len(source) <= _MAX_CANDIDATES
        and all(_number(raw.get(key), *bounds) for key, bounds in _SETTINGS.items())
        and (raw["fragment_da"] or raw["fragment_ppm"])
    ):
        return invalid
    names = set()
    complete = 0
    candidates = []
    for row in source:
        if (
            not isinstance(row, Mapping)
            or not isinstance((name := row.get("candidate_id")), str)
            or (not ligand_admet.valid_candidate_id(name) or name in names)
        ):
            return invalid
        names.add(name)
        result = {"candidate_id": name}
        row_status, row_blocker = row.get("status"), row.get("blocker")
        if row_status == "untested" and isinstance(row_blocker, str) and row_blocker in _UNTESTED_ROWS:
            result.update(status="untested", blocker=row_blocker)
        elif row_status in ("scored", "no_matches") and row_blocker is None:
            score, matches, used = (row.get(key) for key in ("fragmenter_score", "explained_peaks", "used_peaks"))
            if not (
                type(score) in (int, float) and 0 <= score < 1e25
                and type(matches) is int
                and type(used) is int
                and used == peaks
                and 0 <= matches <= used
                and bool(matches) == bool(score) == (row_status == "scored")
            ):
                return invalid
            result.update(status=row_status, fragmenter_score=score, explained_peaks=matches, used_peaks=used)
            complete += 1
        else:
            return invalid
        if row_blocker != "metfrag_unsupported_candidate":
            structure, mass, ppm = (
                row.get(key)
                for key in (
                    "candidate_sha256",
                    "neutral_monoisotopic_mass_da",
                    "precursor_mass_error_ppm",
                )
            )
            if not (
                isinstance(structure, str)
                and _HASH.fullmatch(structure)
                and _number(mass, 10, 1e4)
                and _number(ppm, -1e6, 5e8)
                and isfinite(ppm)
            ):
                return invalid
            expected_ppm = (mass + _PROTON_MASS - raw["precursor_mz"]) / raw["precursor_mz"] * 1e6
            if abs(expected_ppm - ppm) > 1e-6 or ((abs(ppm) > raw["precursor_ppm"]) != (row_status == "untested")):
                return invalid
            result.update(candidate_sha256=structure, neutral_monoisotopic_mass_da=mass, precursor_mass_error_ppm=ppm)
        candidates.append(result)
    expected = "complete" if complete == len(source) else "partial" if complete else "untested"
    if status != expected or blocker != ("metfrag_no_precursor_matches" if not complete else None):
        return invalid
    report.update(
        status=status,
        spectrum_sha256=digest,
        input_peak_count=peaks,
        scope=scope,
        candidates=candidates,
        **{key: raw[key] for key in _SETTINGS},
    )
    if blocker:
        report["blocker"] = blocker
    if complete:
        try:
            report["comparison"] = _comparison(candidates)
        except MetfragError:
            return invalid
    return report
