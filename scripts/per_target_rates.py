#!/usr/bin/env python3
"""Summarize observed Boltz-2 refold criteria for each target in the supplied score files."""
from __future__ import annotations

import argparse
import math
import re
import statistics
from pathlib import Path, PureWindowsPath

if __package__:
    from .pool_ppi import load_scores
else:
    from pool_ppi import load_scores


def _values(rows: list[dict], name: str) -> list[float]:
    return [r[name] for r in rows if type(r.get(name)) in (int, float) and math.isfinite(r[name])]


def _format(value: float | None, digits: int = 2) -> str:
    return "–" if value is None else f"{value:.{digits}f}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path, nargs="+", help="Score JSON files or directories containing refold_rmsd.json")
    args = parser.parse_args(argv)
    try:
        rows = [row for _, records in load_scores(args.scores) for row in records]
    except (ValueError, OSError) as error:
        parser.error(str(error))
    if not rows:
        parser.error("no observed scores in the supplied files")

    # Any row whose two chain identifications disagreed is not trustworthy.
    bad = [r for r in rows if r.get("coi_agrees_with_inferred_binder") is False]
    rows = [r for r in rows if r.get("coi_agrees_with_inferred_binder") is not False]
    if bad:
        print(f"EXCLUDED {len(bad)} design(s) on chain-of-interest disagreement\n")

    by_target: dict[tuple[str, str], list] = {}
    for r in rows:
        run = r.get("run")
        path = PureWindowsPath(run) if isinstance(run, str) else None
        if not path or path.parent.name in ("", "..") or not re.fullmatch(r"protein_[^_]+_.+", path.name):
            parser.error("each run must name its target directory and protein_<ENTRY>_<CHAIN> subdirectory")
        by_target.setdefault((path.parent.name, path.name), []).append(r)

    print("### Per-target pass rates — Boltz-2 refold, OpenAI Section 8.2 criteria\n")
    print("Rates count confirmed passes among observed rows. Missing criteria remain in the denominator.\n")
    print("| Target | n | tgt-aligned <5 Å | binder-only <3 Å | ipTM ≥0.5 | **all 3** | "
          "§8.3 gate <2.2 Å | repo ppi 3/3 | median ipTM | best tgt-aligned (Å) | "
          "median binder-only (Å) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    tot = {"n": 0, "c1": 0, "c2": 0, "c3": 0, "all3": 0, "gate": 0, "ppi": 0}
    for (target, reference), rs in sorted(by_target.items()):
        n = len(rs)
        c1 = sum(1 for r in rs if r.get("openai_8_2_target_aligned_lt5A") is True)
        c2 = sum(1 for r in rs if r.get("openai_8_2_binder_only_lt3A") is True)
        c3 = sum(1 for r in rs if r.get("openai_iptm_ge_0_5") is True)
        a3 = sum(1 for r in rs if all(r.get(k) is True for k in
                 ("openai_8_2_target_aligned_lt5A", "openai_8_2_binder_only_lt3A",
                  "openai_iptm_ge_0_5")))
        gt = sum(1 for r in rs if r.get("openai_8_3_gate_target_aligned_lt2_2A") is True)
        pp = sum(1 for r in rs if r.get("ppi_all_three_legs_local") is True)
        for k, v in (("n", n), ("c1", c1), ("c2", c2), ("c3", c3), ("all3", a3),
                     ("gate", gt), ("ppi", pp)):
            tot[k] += v
        iptm = _values(rs, "boltz2_iptm_fraction")
        backbone = _values(rs, "binder_only_backbone_rmsd")
        mi = statistics.median(iptm) if iptm else None
        bta = min(_values(rs, "target_aligned_binder_ca_rmsd"), default=None)
        mbo = statistics.median(backbone) if backbone else None
        print(f"| {target}/{reference} | {n} | {c1}/{n} | {c2}/{n} | {c3}/{n} | **{a3}/{n}** | {gt}/{n} | "
              f"{pp}/{n} | {_format(mi, 3)} | {_format(bta)} | {_format(mbo)} |")
    N = tot["n"]
    if N:
        print(f"| **pooled** | **{N}** | {tot['c1']}/{N} | {tot['c2']}/{N} | {tot['c3']}/{N} | "
              f"**{tot['all3']}/{N}** | {tot['gate']}/{N} | {tot['ppi']}/{N} | | | |")
    print("\nCoverage of the original generation runs is unknown.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
