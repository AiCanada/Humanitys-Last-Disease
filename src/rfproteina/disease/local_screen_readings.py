"""Validate saved native results and describe the same fields in the browser and PDF."""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterator, Mapping
from textwrap import wrap

from rfproteina.disease.local_screens import BY_KEY, CARCPNU_ORGANS, CARCPNU_SEEDS
from rfproteina.disease.publish import scrub_for_upload

INCOMPLETE = "The saved provider results are incomplete or inconsistent."


def _consistent_bbbscope(values: Mapping) -> bool:
    """The worker assigns both labels before rounding its two numbers to three decimals."""
    probability, similarity = values["probability"], values["similarity"]
    if round(probability, 3) != probability or round(similarity, 3) != similarity:
        return False
    if probability != 0.5 and (values["classification"] == "BBB+") != (probability > 0.5):
        return False
    if values["scope"] == "In scope":
        return similarity >= 0.5
    if values["scope"] == "Edge of scope":
        return 0.3 <= similarity <= 0.5
    return similarity <= 0.3


def valid_record(key: str, record: Mapping) -> bool:
    """Reject cross-method, cross-candidate and truncated results even without the original installation."""
    screen = BY_KEY[key]
    rows = record.get("samples")
    scope = record.get("candidate_id")
    if (screen.blocked or record.get("method") != key or not isinstance(rows, list) or not 1 <= len(rows) <= 256
            or type(record.get("attempted")) is not int or record["attempted"] != len(rows)
            or type(record.get("reported")) is not int
            or (scope is not None and (not isinstance(scope, str) or not scope or len(rows) != 1))):
        return False
    for field, length in (("revision", 40), ("assets_sha256", 64), ("manifest_sha256", 64)):
        text = record.get(field)
        if not isinstance(text, str) or len(text) != length or not re.fullmatch("[0-9a-f]+", text):
            return False
    ids = Counter()
    for row in rows:
        if not isinstance(row, Mapping) or row.get("method") != key:
            return False
        name = row.get("candidate_id")
        if not isinstance(name, str) or len(name) > 256 or (scope is not None and scope != name):
            return False
        ids[name] += 1
    count = 0
    for row in rows:
        if row.get("status") == "reported":
            name = row["candidate_id"]
            if not name.strip() or ids[name] != 1 or not screen.valid_values(row.get("values")):
                return False
            if key == "bbbscope" and ("blocker" in row or not _consistent_bbbscope(row["values"])):
                return False
            count += 1
        elif (row.get("status") != "untested" or "values" in row
              or not isinstance(row.get("blocker"), str) or not row["blocker"].strip()):
            return False
    expected = "reported" if count == len(rows) else "partial" if count else "untested"
    return count == record["reported"] and expected == record.get("status")


def _display_score(value: float) -> str:
    """Keep a value near the 0.5 model boundary distinguishable from an exact tie."""
    shown = f"{value:.6g}"
    return str(value) if shown == "0.5" and value != 0.5 else shown


def fields(key: str, values: Mapping) -> Iterator[str]:
    """Use one-based, inclusive positions. Preserve full precision in the machine-readable result."""
    for field in BY_KEY[key].fields:
        value = values[field]
        if field == "disorder":
            for i in range(0, len(value), 5):
                scores = ", ".join(_display_score(v) for v in value[i:i + 5])
                yield f"Disorder at residues {i + 1}-{min(i + 5, len(value))} = {scores}"
        elif field == "annotations":
            for r in value:
                yield (f"{r['type']} {r['signature']} at {r['start']}-{r['end']}, "
                       f"count {r['count']}, p = {r['p']:.6g}")
        elif field == "alerts":
            yield from wrap("alerts = " + scrub_for_upload(value or "none listed"), 90)
        else:
            label = field.replace("_", " ")
            if key == "bbbscope" and field == "probability":
                label = "BBB+ probability"
            if field.endswith("_confidence_percent"):
                yield f"{label.removesuffix(' percent')} = {value:g}%"
            else:
                shown = _display_score(value) if isinstance(value, float) else value
                yield f"{label} = {shown if shown is not None else 'not supplied'}"
    if key == "carcpnu" and "seed_scores" in values:
        for organ in CARCPNU_ORGANS:
            for seed in CARCPNU_SEEDS:
                run = values["seed_scores"][seed]
                yield f"{organ} seed {seed} graph = {run[organ + '_graph']}, score = {run[organ + '_score']}"
