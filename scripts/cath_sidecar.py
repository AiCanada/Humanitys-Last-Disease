#!/usr/bin/env python3
"""Write the CATH labels that ``per_example_metrics.csv`` structurally cannot carry.

``cath_metric.annotate_cath`` returns the four CATH levels as **dotted strings** --
``C='2'``, ``A='2.60'``, ``T='2.60.40'``, ``H='2.60.40.10'``. The metrics table is
assembled by ``rfproteina.proteina._clean_metrics_dict``, which keeps an allow-list
of string keys (``example_id``, paths, ``metrics_tags``, ...) and then keeps only
values that are ``int | float`` or a one-element tensor. There is no ``else``
branch. So all four labels are dropped **without a warning**, and the CSV is left
carrying ``evalue`` and ``tmscore``: the confidence of a classification whose
classification is gone.

That is why this sidecar exists rather than a column. Widening the cleaner would
change the shape of every metrics table this repository has ever written, and the
labels are not metrics -- they are categorical annotations that happen to be
produced by a metric. They belong beside the run, keyed by ``example_id``, which
is what this writes.

What it does NOT do: invent a label. A design Foldseek finds no CATH hit for is
recorded as a miss with the reason named, because "no hit" and "class 2" are
different answers and a scorer that cannot tell them apart will report the
cohort's hit rate as its accuracy.

Usage:
    cath_sidecar.py <run directory> [more run directories...]

Writes, per run directory:
    cath_labels.csv     one row per design: example_id, chain, C, A, T, H, ...
    cath_labels.json    the same rows plus the method and database identity

Needs ``CATH_FOLDSEEK_DB`` and ``CATH_DOMAIN_LIST`` (see ``.env.local``) and
Foldseek on PATH. Run it through ``scripts/rfproteina_exec.sh inference`` so those
are set.
"""

from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path
from typing import Any

from rfproteina.disease.publish import repository_relative, scrub_for_upload

#: The levels, in nesting order. A match at H implies a match at C, A and T,
#: because each level is a prefix of the next -- which is why a scorer must not
#: average them into one number. See ``score_cath_axis.py``.
LEVELS: tuple[str, ...] = ("C", "A", "T", "H")

#: Carried into the sidecar so a reader can tell which corpus produced a label.
#: Two labels from different CATH releases are not the same measurement.
_METHOD = "foldseek structural search against CATH S95 v4.4.0, best hit by e-value"


def _reference_path(variable: str) -> str:
    value = os.environ.get(variable)
    if not value:
        return ""
    path = Path(repository_relative(Path(value)))
    return scrub_for_upload(path.name if path.is_absolute() else path.as_posix())


def _design_files(run: Path) -> list[Path]:
    """Every generated design under a run, newest spelling first.

    ``inference_samples`` is the generation tree. Compressed and plain CIFs are
    both accepted because ``compress_outputs`` decides which one a run wrote, and
    a sidecar that silently skipped one encoding would report a short denominator.
    """
    roots = [run / "inference_samples", run / "evaluation_samples"]
    found: dict[str, Path] = {}
    for root in roots:
        if not root.is_dir():
            continue
        for path in sorted(root.rglob("*_generated.cif")) + sorted(root.rglob("*_generated.cif.zst")):
            # Keep one file per design: a refold lives beside its design and is a
            # different structure, so it is never treated as one.
            if "_refolded" in path.name or "_binder" in path.name or "_complex" in path.name:
                continue
            found.setdefault(path.name.split("_generated")[0], path)
    return list(found.values())


def _chain_of_interest(run: Path) -> dict[str, str]:
    """``example_id -> chain``, read from whichever metrics table the run has.

    The designed chain is the one to classify: classifying a binder-plus-target
    complex would return the target's fold, which is not the design's.
    """
    mapping: dict[str, str] = {}
    for relative in (
        Path("inference_metrics") / "per_example_metrics.csv",
        Path("evaluation_metrics") / "per_example_metrics.csv",
    ):
        table = run / relative
        if not table.is_file():
            continue
        try:
            with table.open(newline="", encoding="utf-8", errors="replace") as handle:
                for row in csv.DictReader(handle):
                    example = (row.get("example_id") or "").strip()
                    chain = (row.get("chain_of_interest") or "").strip()
                    if example and chain:
                        mapping.setdefault(example.split("_generated")[0], chain)
        except (OSError, csv.Error):
            continue
    return mapping


def _annotate(path: Path, chain: str | None) -> dict[str, Any]:
    """Classify one design, returning the metric's own answer or a named miss."""
    import numpy as np
    from atomworks.io import parse
    from atomworks.io.utils.annotator import ensure_annotations
    from biotite.structure import filter_solvent

    from rfproteina.metrics.cath_metric import annotate_cath
    from rfproteina.utils.parse_presets import evaluation_parse_config

    array = parse(str(path), config=evaluation_parse_config(str(path)))["assemblies"]["1"][0]
    array = array[~filter_solvent(array)]
    ensure_annotations(array, "is_protein")
    array = array[array.is_protein]
    if not array.array_length():
        return {"blocker": "no_protein_atoms"}

    chains = [str(value) for value in np.unique(array.chain_id)]
    # The metrics table records a chain INSTANCE id -- ``B_1``, not ``B`` -- while
    # the parsed structure carries bare ``chain_id``. The same mismatch empties
    # ``restrict_to_common_atoms`` on a design/refold pair, where the design's
    # ``A``/``B`` meet the refold's ``A_1``/``B_1``; it is worth matching both
    # spellings here rather than relearning it. The exact value is tried first, in
    # case a structure really does name a chain ``B_1``.
    candidates = [chain] if chain else []
    if chain and "_" in chain and chain.rsplit("_", 1)[1].isdigit():
        candidates.append(chain.rsplit("_", 1)[0])
    selected = next((value for value in candidates if value in chains), None)
    if selected is None and len(chains) == 1:
        selected = chains[0]
    if selected is None:
        # Refused, not guessed. Picking a chain here would classify an arbitrary
        # one of several folds and report it as the design's.
        return {"blocker": "chain_of_interest_unknown", "chains": ",".join(chains)}

    subset = array[array.chain_id == selected]
    if not subset.array_length():
        return {"blocker": "selected_chain_empty", "chain": selected}

    answer = annotate_cath(subset, threads=max(1, (os.cpu_count() or 2) // 2))
    answer["chain"] = selected
    answer["residues"] = int(len({int(value) for value in subset.res_id}))
    if not any(answer.get(level) for level in LEVELS):
        answer["blocker"] = "no_cath_hit"
    return answer


def main() -> int:
    runs = [Path(value) for value in sys.argv[1:]]
    if not runs:
        raise SystemExit(__doc__)

    status = 0
    for run in runs:
        if not run.is_dir():
            print(f"[skip] {run}: not a directory", file=sys.stderr)
            status = 1
            continue
        designs = _design_files(run)
        if not designs:
            print(f"[skip] {run}: no generated designs found", file=sys.stderr)
            continue
        chains = _chain_of_interest(run)

        rows: list[dict[str, Any]] = []
        print(f"\n=== {run} ({len(designs)} design(s)) ===", flush=True)
        for path in designs:
            example = path.name.split("_generated")[0]
            try:
                answer = _annotate(path, chains.get(example))
            except Exception as error:  # noqa: BLE001 - one bad design must not lose the rest
                answer = {"blocker": scrub_for_upload(f"{type(error).__name__}: {error}")}
            row = {
                "example_id": example,
                "file": path.name,
                "chain": answer.get("chain", chains.get(example, "")),
                **{level: answer.get(level) or "" for level in LEVELS},
                "type": answer.get("type") or "",
                "evalue": answer.get("evalue", ""),
                "tmscore": answer.get("tmscore", ""),
                "target_domain": answer.get("target_domain") or "",
                "qcov": answer.get("qcov", ""),
                "tcov": answer.get("tcov", ""),
                "residues": answer.get("residues", ""),
                "blocker": answer.get("blocker") or "",
            }
            rows.append(row)
            label = row["H"] or row["T"] or row["C"] or f"({row['blocker'] or 'no label'})"
            print(f"  {example:<28} {label:<16} tm={row['tmscore'] or '-'}", flush=True)

        table = run / "cath_labels.csv"
        with table.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

        hits = sum(1 for row in rows if row["H"])
        (run / "cath_labels.json").write_text(
            json.dumps(
                {
                    "method": _METHOD,
                    "database": _reference_path("CATH_FOLDSEEK_DB"),
                    "domain_list": _reference_path("CATH_DOMAIN_LIST"),
                    "levels": list(LEVELS),
                    "levels_are_nested_prefixes": True,
                    "designs": len(rows),
                    "classified_to_H": hits,
                    "note": (
                        "Labels are dropped from per_example_metrics.csv by "
                        "_clean_metrics_dict, which keeps only numeric values. A row with a "
                        "blocker carries no label and is not a classification."
                    ),
                    "rows": rows,
                },
                indent=2,
                sort_keys=True,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"  classified to H: {hits}/{len(rows)}  ->  {table.as_posix()}", flush=True)
    return status


if __name__ == "__main__":
    raise SystemExit(main())
