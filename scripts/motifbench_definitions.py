#!/usr/bin/env python3
"""Resolve which motif-scaffolding benchmark a local run is actually on.

The OpenAI GPT-6 release reports motif scaffolding as 43.7% (296/677) for its
internal model against 27.8% (790/2,845) for RFdiffusion, "pooled across motifs"
on MotifBench (Zheng et al. 2025, arXiv 2502.12479v2), 30 motifs. The paper names
exactly two of those 30 -- 1BCF and 5WN9 -- and defers the rest to the citation.

What this checkout holds is a DIFFERENT benchmark: the RFdiffusion-era problem
family, 12 PDB entries expanded to 15 problems, under
``data/benchmarks/motif_scaffolding/``. 1BCF is in it. 5WN9 is not.

So a local motif run produces a real number on a named set, and it is NOT a
difference against 43.7%. This script exists to make that distinction impossible
to lose: it reports the local inventory, reports whether a MotifBench definition
file is present, and names what would have to be obtained to close the gap. It
does not invent benchmark members, and it will not let a run be labelled
MotifBench without the definitions on disk.

    python scripts/motifbench_definitions.py
    python scripts/motifbench_definitions.py --motifbench-csv path/to/motifbench_v2.csv

A definitions file is expected as CSV with at least ``motif_id`` and
``pdb_id`` columns; ``contig`` and ``total_length`` are used when present.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from rfproteina.disease.publish import repository_relative, scrub_for_upload, write_text_atomically

_LOCAL_ROOT = Path("data/benchmarks/motif_scaffolding")
_VARIANTS = ("motif_indexed", "motif_unindexed", "motif_indexed_internal_coords", "motif_data_aa")

_MOTIFBENCH = {
    "name": "MotifBench",
    "citation": "Zheng et al. 2025, arXiv 2502.12479v2",
    "expected_motifs": 30,
    "paper_numbers": {
        "internal_model": "43.7% (296/677)",
        "rfdiffusion": "27.8% (790/2,845)",
        "per_motif": "higher on 19 of 30, lower on 8, tied on 3; 5 motifs had no qualifying design",
    },
    "criteria": "motif RMSD < 1.5 A (N, CA, C of refolded vs supplied motif) AND "
                "scaffold scRMSD < 2 A (all CA of refolded scaffold vs submitted backbone), "
                "two SEPARATE least-squares alignments, best-of-8 ProteinMPNN sequences",
    "denominator_caveat": "The paper's rate divides by EVALUABLE scaffolds, where for the internal "
                          "model 'a scaffold was evaluable if any refold passed or all eight had "
                          "complete scores'. That drops scaffolds which both failed and scored "
                          "incompletely, the two arms' denominators differ 4.2x, and the number "
                          "dropped is never reported. Do not copy the carve-out; keep every attempt.",
    "named_in_paper": ["1BCF", "5WN9"],
}


def local_inventory(root: Path) -> dict:
    found: dict[str, list[str]] = {}
    for variant in _VARIANTS:
        directory = root / variant
        if not directory.is_dir():
            continue
        names = sorted(p.name for p in directory.iterdir() if p.is_file())
        found[variant] = names
    entries = sorted({
        name.split("_")[0].upper()
        for names in found.values() for name in names
        if name and name[0].isalnum()
    })
    return {"variants": found, "pdb_entries": entries}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=str(_LOCAL_ROOT))
    parser.add_argument("--motifbench-csv", default=None,
                        help="MotifBench definitions, if you have obtained them")
    parser.add_argument("--json-out", default=None)
    args = parser.parse_args()

    root = Path(args.root)
    inventory = local_inventory(root)
    entries = inventory["pdb_entries"]

    print("=== local motif-scaffolding inventory ===")
    if not inventory["variants"]:
        print(f"  nothing under {root}", file=sys.stderr)
    for variant, names in inventory["variants"].items():
        print(f"  {variant:<32} {len(names):>3} file(s)")
    print(f"\n  distinct PDB entries: {len(entries)}")
    print(f"  {' '.join(entries)}")

    report: dict = {
        "local": {"root": repository_relative(root), "pdb_entries": entries,
                  "variants": {k: len(v) for k, v in inventory["variants"].items()}},
        "motifbench": _MOTIFBENCH,
    }

    print("\n=== is this MotifBench? ===")
    if args.motifbench_csv:
        path = Path(args.motifbench_csv)
        if not path.is_file():
            print(f"  NO -- {path} does not exist.", file=sys.stderr)
            report["verdict"] = "definitions file not found"
        else:
            with path.open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            required = {"motif_id", "pdb_id"}
            if not rows or not required <= set(rows[0]):
                print(f"  NO -- {path} lacks the required columns {sorted(required)}.",
                      file=sys.stderr)
                report["verdict"] = "definitions file malformed"
            else:
                wanted = sorted({str(r["pdb_id"]).upper() for r in rows if r.get("pdb_id")})
                have = [p for p in wanted if p in entries]
                missing = [p for p in wanted if p not in entries]
                print(f"  definitions loaded: {len(rows)} motif(s) over {len(wanted)} PDB entr(ies)")
                if len(rows) != _MOTIFBENCH["expected_motifs"]:
                    print(f"  WARNING: {len(rows)} motifs, not the {_MOTIFBENCH['expected_motifs']} "
                          f"the paper scores on. The denominators are not the same benchmark.")
                print(f"  structures present locally : {len(have)}/{len(wanted)}")
                if missing:
                    print(f"  structures NOT present     : {' '.join(missing)}")
                    print("  -> an incomplete member set is not MotifBench. Either obtain the "
                          "missing structures or report the rate on the subset you ran, named as "
                          "that subset, with its own denominator.")
                identifiers = [str(row.get("motif_id") or "").strip() for row in rows]
                valid = (len(identifiers) == _MOTIFBENCH["expected_motifs"] and
                         len(set(identifiers)) == len(identifiers) and all(identifiers)
                         and all((row.get("pdb_id") or "").strip() for row in rows))
                report["verdict"] = "complete" if valid and not missing else "incomplete member set"
                report["motifbench_members"] = {"wanted": wanted, "present": have, "missing": missing}
    else:
        print("  NO -- no definitions file was given, and MotifBench's 30 motifs are NOT in this")
        print("  repository. The local set is the RFdiffusion-era family.")
        print(f"\n  The paper names only {' and '.join(_MOTIFBENCH['named_in_paper'])} of its 30.")
        print(f"  1BCF present locally: {'yes' if '1BCF' in entries else 'no'}")
        print(f"  5WN9 present locally: {'yes' if '5WN9' in entries else 'no'}")
        report["verdict"] = "MotifBench definitions absent; local set is a different benchmark"

    print("\n=== how to score, whichever set you run ===")
    print(f"  criteria : {_MOTIFBENCH['criteria']}")
    print(f"  aggregate: scripts/best_of_n.py --group-by example_id --expect-n 8")
    print(f"  caveat   : {_MOTIFBENCH['denominator_caveat']}")

    if args.json_out:
        write_text_atomically(Path(args.json_out), scrub_for_upload(json.dumps(report, indent=2) + "\n"))
        print(f"\nreport -> {args.json_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
