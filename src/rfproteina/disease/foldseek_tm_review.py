"""Review the fixed public Foldseek TM-score reference panel."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from pathlib import Path

from rfproteina.disease.ligand_inputs import read_regular

ARCHIVE = "foldseek_tm_panel.json"
ENDPOINT = "foldseek_tm_topology"
# The index binds the topology labels, native table digest and individual query rows.
_INDEX_SHA = "8709fb9c030cb521590058ac8713e43a96da94a8075160d051da813b08edef79"
_ATTACHMENT_SHA = "b57f9e2d61f3fec98011809ebf6251c9203192668f6c5efbcdc001a93cff3b90"
_LABEL = "Highest non-self TM-score in the 13-entry Foldseek panel"


def _digest(obj: object) -> str:
    text = json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


def _unique(pairs: list) -> dict:
    parsed = dict(pairs)
    if len(parsed) != len(pairs):
        raise ValueError("duplicate key")
    return parsed


def _read(path: Path) -> bytes:
    if path.resolve() != path.absolute():
        raise ValueError("linked benchmark file")
    return read_regular(path, 1024 * 1024, "benchmark", ValueError)


def _rank(name: str, labels: dict, comparisons: dict) -> tuple[float, bool | None, str]:
    """Use the same maximum of the two normalizations as novelty.parse_search_table."""
    if not comparisons or comparisons.keys() != labels.keys() - {name}:
        raise ValueError("incomplete comparisons or self-match")
    scores = {}
    for other, pair in comparisons.items():
        if (not isinstance(pair, list) or len(pair) != 2
                or not all(type(v) in (float, int) and 0 <= v <= 1 for v in pair)):
            raise ValueError("invalid TM-score")
        scores[other] = max(pair)
    highest = max(scores.values())
    leaders = [n for n, score in scores.items() if score == highest]
    prefix = f"Foldseek topology check only. Highest other TM-score {highest:g}."
    if not any(labels[n] == labels[name] for n in comparisons):
        return highest, None, f"{prefix} No other entry shares this topology."
    if len(leaders) != 1:
        return highest, None, f"{prefix} Multiple entries tied for first."
    first, = leaders
    match = labels[first] == labels[name]
    relation = "the same" if match else "a different"
    return highest, match, f"{prefix} {first} has {relation} topology ({labels[first]} vs {labels[name]})."


def readings(report: Mapping, example: str | None) -> dict[str, tuple[bool | None, str]]:
    """Only complete TM-score rows can decide this benchmark."""
    from rfproteina.disease.screen_inventory import ATTACHMENT

    try:
        proof = report["foldseek_tm"]
        if not isinstance(proof, dict) or proof.keys() != {"index", "rows"}:
            return {}
        index, rows = proof["index"], proof["rows"]
        if _digest(index) != _INDEX_SHA:
            return {}
        labels = index["topology"]
        names = set(labels) if example is None else {example}
        counts = {"metric_cells": 0, "sample_observations": 0, "attached_observations": len(names),
                  "omitted_observations": 0}
        if (not names <= labels.keys() or rows.keys() != names
                or report.keys() != counts.keys() | {"method", "status", "observations", "foldseek_tm"}
                or report["method"] != "foldseek_search" or report["status"] != "recorded"
                or any(type(report[k]) is not int or report[k] != v for k, v in counts.items())
                or not isinstance(report["observations"], list) or len(report["observations"]) != len(names)):
            return {}
        results = {}
        for observation in report["observations"]:
            name = observation["candidate_id"]
            if name in results or name not in names or _digest(rows[name]) != index["entries"][name]:
                return {}
            value, passed, reason = _rank(name, labels, rows[name]["comparisons"])
            if (type(observation["value"]) not in (int, float)
                    or observation != {"candidate_id": name, "value": value, "source": ATTACHMENT,
                                       "endpoint": _LABEL, "unit": "TM-score"}):
                return {}
            results[name] = passed, reason
        return results
    except (AttributeError, KeyError, TypeError, ValueError, OverflowError, RecursionError):
        return {}


def review(directory: Path, record: dict, example: str | None) -> dict:
    """Require the unchanged panel even when reviewing a single entry."""
    from rfproteina.disease.screen_inventory import ATTACHMENT
    from rfproteina.disease.validation_checks import _candidates, _inventory

    try:
        panel = json.loads(_read(directory / ARCHIVE), object_pairs_hook=_unique)
        if (panel.keys() != {"index", "rows"} or _digest(panel["index"]) != _INDEX_SHA
                or hashlib.sha256(_read(directory / ATTACHMENT)).hexdigest() != _ATTACHMENT_SHA):
            raise ValueError("wrong panel")
        index, rows = panel["index"], panel["rows"]
        if (rows.keys() != index["topology"].keys()
                or {name: _digest(row) for name, row in rows.items()} != index["entries"]):
            raise ValueError("incomplete panel")
        seen = set()
        for candidate in _candidates(_inventory(directory)):
            name = candidate.example_id
            path, = candidate.files
            if (name in seen or name not in rows or path.name != f"{name}_generated.cif"
                    or hashlib.sha256(_read(path)).hexdigest() != rows[name]["input_sha256"]):
                raise ValueError("incorrect reference")
            seen.add(name)
        if seen != rows.keys():
            raise ValueError("missing panel entry")
        selected = rows if example is None else {example: rows[example]}
        proof = {"foldseek_tm": {"index": index, "rows": selected}}
        if readings({**record, **proof}, example):
            return proof
    except (OSError, ValueError, KeyError, AttributeError, TypeError, RuntimeError, OverflowError):
        pass
    return {"export_blocker": "Check the complete Foldseek TM-score panel, its structures and saved observations."}
