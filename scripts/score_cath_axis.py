#!/usr/bin/env python3
"""Score CATH-conditioning adherence: what was asked for, against what was built.

Reads the requested label from a ``cath_manifest.csv`` supplied by the caller and
the measured label from ``cath_labels.csv`` (``cath_sidecar.py``), and reports
agreement at each level separately.

FOUR RULES THIS SCORER WILL NOT BREAK.

**No H-level rate.** ``C_CATH`` accepts a C/A/T label only, so H is never
requested and an H adherence rate would be a number about nothing. The sidecar
still records a measured H, because the measurement is real and useful on its
own; it is simply not an adherence figure.

**The levels are a nested ladder, not independent trials.** Each level is a
prefix of the next, so a T agreement *implies* A and C agreement. The three
numbers are reported as a ladder and never averaged: a mean over C, A and T would
weight the easy level equally with the hard one and describe no quantity.

**Every design stays in the denominator.** A design Foldseek found no CATH hit
for is counted as unmeasured, named, and left in the total. Dropping it would
turn the hit rate into the adherence rate -- the exact carve-out this campaign
criticises in the paper's MotifBench figures.

**A level deeper than the request is not a miss.** Asking for ``1`` and getting
``1.20.120`` is adherence at the level asked for. Agreement is tested only to the
requested depth, which the manifest records per design.

Usage:
    score_cath_axis.py --manifest <dir>/cath_manifest.csv --run <run dir> [--run ...]
    score_cath_axis.py --run <run dir>          # no manifest: report the fold census only
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

LEVELS: tuple[str, ...] = ("C", "A", "T")
_DEPTH = {"C": 1, "A": 2, "T": 3}


def _rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        return list(csv.DictReader(handle))


def _measured(runs: list[Path]) -> list[tuple[Path, dict[str, str]]]:
    """Every sidecar row, carrying the run it came from.

    Keyed by ``example_id`` alone this loses almost everything: a PPI campaign
    names the first design in every run ``binder_0``, so ten runs collapse to one
    row and the census reports a cohort of one. The run has to be part of the
    identity, and the manifest join below refuses a duplicate rather than picking
    a side.
    """
    found: list[tuple[Path, dict[str, str]]] = []
    for run in runs:
        for row in _rows(run / "cath_labels.csv"):
            if (row.get("example_id") or "").strip():
                found.append((run, row))
    return found


def _by_design_id(measured: list[tuple[Path, dict[str, str]]]) -> tuple[dict[str, dict[str, str]], list[str]]:
    """``example_id -> row`` for the manifest join, plus the ids that were ambiguous.

    A manifest from ``emit_cath_specs.py`` carries globally unique design ids, so
    a collision here means the runs supplied are not the ones the manifest
    describes. Reported, not resolved: stapling another run's fold onto this
    design would read as a measurement.
    """
    seen: dict[str, dict[str, str] | None] = {}
    for _run, row in measured:
        example = (row.get("example_id") or "").strip()
        seen[example] = None if example in seen else row
    ambiguous = sorted(key for key, value in seen.items() if value is None)
    return {key: value for key, value in seen.items() if value is not None}, ambiguous


def _prefix(label: str, depth: int) -> str:
    """The label truncated to ``depth`` levels, or '' when it is shorter."""
    parts = [part for part in (label or "").split(".") if part and part != "x"]
    return ".".join(parts[:depth]) if len(parts) >= depth else ""


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--manifest", help="CSV with design_id, requested_cat and deepest_requested_level columns")
    parser.add_argument("--run", action="append", required=True, help="run directory (repeatable)")
    args = parser.parse_args()

    runs = [Path(value) for value in args.run]
    measured = _measured(runs)
    if not measured:
        raise SystemExit(
            "no cath_labels.csv found under the run(s) supplied.\n"
            "Run cath_sidecar.py first: the labels cannot travel in per_example_metrics.csv, "
            "because _clean_metrics_dict keeps only numeric values."
        )

    print(f"\n### CATH axis — {len(measured)} design(s) with a sidecar row")
    print(f"across {len({run for run, _row in measured})} run(s)\n")

    # The census is reportable with or without a manifest: it says what the model
    # built, which is a result even when nothing was requested.
    rows_only = [row for _run, row in measured]
    census = Counter(row.get("T") or row.get("A") or row.get("C") or "(no hit)" for row in rows_only)
    classified = sum(1 for row in rows_only if row.get("C"))
    print(f"Classified to at least C: **{classified}/{len(measured)}**. "
          f"A design with no CATH hit stays in the denominator and is named, never dropped.\n")
    # To T, not to H: this scorer's scope is the levels C_CATH can request. The
    # sidecar still holds the measured H, which is a real measurement either way.
    print("| fold (to T) | designs |")
    print("|---|---|")
    for label, count in census.most_common():
        print(f"| `{label}` | {count} |")

    blockers = Counter(row.get("blocker") or "" for row in rows_only)
    named = {key: value for key, value in blockers.items() if key}
    if named:
        print("\nUnmeasured, by reason:\n")
        print("| blocker | designs |")
        print("|---|---|")
        for reason, count in sorted(named.items(), key=lambda item: -item[1]):
            print(f"| `{reason}` | {count} |")

    if not args.manifest:
        print(
            "\nNo manifest supplied, so no adherence is reported: without the requested "
            "label there is nothing to compare the measurement against. This is the fold "
            "census only."
        )
        return 0

    manifest = _rows(Path(args.manifest))
    if not manifest:
        raise SystemExit(f"manifest unreadable or empty: {args.manifest}")
    by_design, ambiguous = _by_design_id(measured)
    if ambiguous:
        print(
            f"\n**{len(ambiguous)} design id(s) appear in more than one run and are not scored:** "
            f"{', '.join(ambiguous[:8])}{' ...' if len(ambiguous) > 8 else ''}. "
            "A manifest from emit_cath_specs.py carries unique ids, so this means the runs "
            "supplied are not the ones it describes."
        )

    tally = {level: {"agree": 0, "measured": 0, "requested": 0} for level in LEVELS}
    unmeasured = 0
    missing = 0
    rows: list[tuple[str, str, str, str]] = []
    for entry in manifest:
        design = (entry.get("design_id") or "").strip()
        requested = (entry.get("requested_cat") or "").strip()
        deepest = (entry.get("deepest_requested_level") or "T").strip() or "T"
        row = by_design.get(design)
        if row is None:
            missing += 1
            rows.append((design, requested, "(no design)", "missing"))
            continue
        got = row.get("T") or row.get("A") or row.get("C") or ""
        if not got:
            unmeasured += 1
            rows.append((design, requested, "(no hit)", row.get("blocker") or "no_cath_hit"))
            # Still counted in `requested` below, so the denominator keeps it.
            for level in LEVELS:
                if _DEPTH[level] <= _DEPTH[deepest]:
                    tally[level]["requested"] += 1
            continue
        verdict = []
        for level in LEVELS:
            if _DEPTH[level] > _DEPTH[deepest]:
                continue
            tally[level]["requested"] += 1
            tally[level]["measured"] += 1
            want = _prefix(requested, _DEPTH[level])
            have = _prefix(got, _DEPTH[level])
            if want and want == have:
                tally[level]["agree"] += 1
                verdict.append(f"{level}=yes")
            else:
                verdict.append(f"{level}=no")
        rows.append((design, requested, got, " ".join(verdict)))

    print(f"\n### Adherence — requested against measured, {len(manifest)} design(s)\n")
    print("Nested ladder: a T agreement implies A and C. Never averaged across levels.\n")
    print("| level | agree / measured | agree / requested (every design kept) |")
    print("|---|---|---|")
    for level in LEVELS:
        counts = tally[level]
        if not counts["requested"]:
            continue
        measured_rate = f"{counts['agree']}/{counts['measured']}" if counts["measured"] else "0/0"
        print(f"| **{level}** | {measured_rate} | {counts['agree']}/{counts['requested']} |")

    print(
        f"\nUnmeasured (no CATH hit): **{unmeasured}**. "
        f"In the manifest but absent from the run: **{missing}**."
    )
    print(
        "\nThe second column is the one to quote. The first divides by the designs that "
        "happened to classify, which reads higher for the arithmetic reason that the "
        "unclassifiable ones left the denominator."
    )
    print("\nNo adherence is reported at H: `C_CATH` cannot express an H-level request.")

    print("\n| design | requested | measured | verdict |")
    print("|---|---|---|---|")
    for design, requested, got, verdict in rows:
        print(f"| `{design}` | `{requested}` | `{got}` | {verdict} |")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
