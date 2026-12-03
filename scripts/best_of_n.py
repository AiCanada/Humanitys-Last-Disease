#!/usr/bin/env python3
"""Best-of-N aggregation over refolded designs, with the denominator kept honest.

Every success rate in the OpenAI GPT-6 protein release is a BEST-OF-EIGHT rate:
eight MPNN sequences are assigned to each submitted backbone, and
"a backbone passed if any one refold met all the criteria in the table". Comparing
a per-sequence rate against that is the easiest way to produce a misleading
number -- for a per-sequence probability p the two differ by p against
1-(1-p)^8, which at p = 0.1 is 10% against 57%.

This script computes both from the same rows, so neither can be quoted without
the other, and it refuses two shortcuts the paper itself takes:

  * NO EVALUABILITY CARVE-OUT. The paper's MotifBench denominator counts a
    scaffold only if "any refold passed or all eight had complete scores", which
    drops scaffolds that both failed and scored incompletely. Its two arms differ
    4.2x in denominator (677 against 2,845) and the number dropped is never
    reported. Here every attempted member stays in the denominator, and rows with
    missing metrics are counted and printed as failures rather than removed.
  * NO SILENT TRUNCATION. If a group has fewer than N members the group is
    reported with its real size, and the shortfall is printed.

    python scripts/best_of_n.py \
        --metrics runs/motif/evaluation_metrics/per_example_metrics.csv \
        --group-by backbone \
        --criteria "refolded_motif_ca_rmsd.rmsd<1.5" "refolded_ca_rmsd.rmsd<2.0" \
        --expect-n 8
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

_CRITERION = re.compile(r"^\s*([A-Za-z0-9_.]+)\s*(<=|>=|<|>)\s*(-?[0-9.eE+]+)\s*$")


def parse_criterion(text: str) -> tuple[str, str, float]:
    match = _CRITERION.match(text)
    if not match:
        raise ValueError(f"criterion {text!r} is not '<column><op><number>' with op in < <= > >=")
    column, op, value = match.groups()
    return column, op, float(value)


def satisfied(value: str | None, op: str, threshold: float) -> bool | None:
    """True / False, or None when the metric is absent or non-numeric.

    None is NOT False: it means the criterion could not be evaluated, which is a
    different fact and is reported separately before being counted as a failure.
    """
    if value is None or value == "":
        return None
    try:
        number = float(value)
    except ValueError:
        return None
    if math.isnan(number):
        return None
    return {"<": number < threshold, "<=": number <= threshold,
            ">": number > threshold, ">=": number >= threshold}[op]


def group_key(row: dict, columns: list[str], strip_suffix: str | None) -> str:
    for column in columns:
        value = row.get(column)
        if value:
            if strip_suffix:
                value = re.sub(strip_suffix, "", value)
            return value
    return "<ungrouped>"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--metrics", nargs="+", required=True,
                        help="one or more per_example_metrics.csv")
    parser.add_argument("--criteria", nargs="+", required=True,
                        help="conjunctive criteria, e.g. 'refolded_ca_rmsd.rmsd<2.0'")
    parser.add_argument("--group-by", nargs="+", default=["example_id"],
                        help="column(s) identifying the BACKBONE a row belongs to; the first "
                             "present wins")
    parser.add_argument("--strip-group-suffix", default=r"_rep\d+$|_seq\d+$",
                        help="regex stripped from the group value, so replicates of one backbone "
                             "collapse together")
    parser.add_argument("--expect-n", type=int, default=None,
                        help="members per group the design intended (e.g. 8); shortfalls are printed")
    parser.add_argument("--label", default="designs")
    args = parser.parse_args()

    try:
        criteria = [parse_criterion(text) for text in args.criteria]
    except ValueError as error:
        parser.exit(2, f"{error}\n")

    rows: list[dict] = []
    for path_text in args.metrics:
        path = Path(path_text)
        if not path.is_file():
            print(f"  missing: {path}", file=sys.stderr)
            continue
        with path.open(newline="", encoding="utf-8", errors="replace") as handle:
            rows.extend(csv.DictReader(handle))
    if not rows:
        parser.exit(2, "no metric rows read\n")

    missing_columns = sorted({c for c, _, _ in criteria if c not in rows[0]})
    if missing_columns:
        # Absent columns are the signature of a metric that silently produced
        # nothing, which is exactly how a fabricated 0% arises. Say so loudly
        # instead of scoring every row as a failure.
        print(f"ERROR: {len(missing_columns)} criterion column(s) are not in the metrics at all: "
              f"{', '.join(missing_columns)}", file=sys.stderr)
        print("       Every row would score as a failure and the rate would read 0%, which is "
              "indistinguishable from a measured result. Fix the metric before reading a number.",
              file=sys.stderr)
        return 3

    groups: dict[str, list[dict]] = {}
    for row in rows:
        groups.setdefault(group_key(row, args.group_by, args.strip_group_suffix), []).append(row)

    per_row_pass = 0
    per_row_untested = 0
    group_pass = 0
    shortfalls: list[tuple[str, int]] = []
    detail: list[tuple[str, int, int, int]] = []

    for key, members in sorted(groups.items()):
        passed = untested = 0
        for row in members:
            verdicts = [satisfied(row.get(c), op, v) for c, op, v in criteria]
            if any(verdict is None for verdict in verdicts):
                untested += 1
                continue                      # counted, and still in the denominator
            if all(verdicts):
                passed += 1
        per_row_pass += passed
        per_row_untested += untested
        if passed:
            group_pass += 1
        if args.expect_n and len(members) < args.expect_n:
            shortfalls.append((key, len(members)))
        detail.append((key, len(members), passed, untested))

    n_rows = len(rows)
    n_groups = len(groups)
    print(f"=== best-of-N aggregation: {args.label} ===")
    print(f"criteria (all must hold): " + " AND ".join(f"{c}{op}{v:g}" for c, op, v in criteria))
    print(f"rows {n_rows}   groups {n_groups}   mean members/group {n_rows / n_groups:.2f}")
    print()
    print(f"  per-design (per-sequence) rate : {per_row_pass}/{n_rows} = "
          f"{100 * per_row_pass / n_rows:.1f}%")
    print(f"  best-of-N (per-backbone) rate  : {group_pass}/{n_groups} = "
          f"{100 * group_pass / n_groups:.1f}%   <- the paper's convention")
    if per_row_untested:
        print(f"  rows that could not be evaluated: {per_row_untested} "
              f"({100 * per_row_untested / n_rows:.1f}%) -- counted as failures, NOT dropped")
    if args.expect_n:
        p = per_row_pass / n_rows
        print(f"\n  for reference, a per-design rate of {100 * p:.1f}% would read as "
              f"{100 * (1 - (1 - p) ** args.expect_n):.1f}% under best-of-{args.expect_n} "
              f"aggregation. That is arithmetic on our rate, not a second measurement.")
    if shortfalls:
        print(f"\n  {len(shortfalls)} group(s) have fewer than {args.expect_n} members "
              f"(reported at their real size, not padded):")
        for key, size in shortfalls[:10]:
            print(f"    {key}: {size}")
        if len(shortfalls) > 10:
            print(f"    ... and {len(shortfalls) - 10} more")
    print("\n  Every attempted member is in every denominator. No evaluability carve-out was "
          "applied, so these rates are not inflated the way the paper's MotifBench denominator is.")
    print(f"\n{'group':<34}{'n':>4}{'passed':>8}{'untested':>10}")
    print("-" * 56)
    for key, size, passed, untested in detail[:40]:
        print(f"{key[:33]:<34}{size:>4}{passed:>8}{untested:>10}")
    if len(detail) > 40:
        print(f"... and {len(detail) - 40} more groups")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
