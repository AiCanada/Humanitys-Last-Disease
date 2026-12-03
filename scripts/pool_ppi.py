"""Report observed PPI pass rates for comparable saved Boltz-2 score files."""

from __future__ import annotations

import argparse
import json
from pathlib import Path, PurePosixPath

if __package__:
    from .opendde_contract import score_path
else:
    from opendde_contract import score_path

#: column label -> the boolean refold_rmsd.py recorded for it.
CRITERIA = {
    "tgt-aligned <5 A": "openai_8_2_target_aligned_lt5A",
    "binder-only <3 A": "openai_8_2_binder_only_lt3A",
    "ipTM >=0.5": "openai_iptm_ge_0_5",
    "**all three**": None,  # the conjunction of the three above
    "repo ppi 3-of-3": "ppi_all_three_legs_local",
    "§8.3 gate <2.2 A": "openai_8_3_gate_target_aligned_lt2_2A",
}
_THREE = (
    "openai_8_2_target_aligned_lt5A",
    "openai_8_2_binder_only_lt3A",
    "openai_iptm_ge_0_5",
)


def flag(record: dict, key: str, where: str) -> bool:
    if type(record.get(key)) is not bool:
        raise SystemExit(
            f"{where}: expected a boolean value for {key!r}.\n"
            "Refusing to count a missing criterion as a failure -- that is how a rate "
            "becomes a zero that looks like a measurement."
        )
    return record[key]


def rates(records: list[dict], where: str) -> dict[str, int]:
    out: dict[str, int] = {"n": len(records)}
    for label, key in CRITERIA.items():
        if key is None:
            out[label] = sum(
                1 for r in records if all(flag(r, k, where) for k in _THREE)
            )
        else:
            out[label] = sum(1 for r in records if flag(r, key, where))
    return out


def load_scores(paths: list[Path]) -> list[tuple[str, list[dict]]]:
    """Load observed scores, rejecting duplicate sources, designs and mixed methods."""
    results = []
    sources: set[Path] = set()
    identities: set[PurePosixPath] = set()
    root = Path(__file__).resolve().parents[1].as_posix()
    methods: set[str] = set()
    for source in paths:
        path = (source / "refold_rmsd.json" if source.is_dir() else source).resolve()
        if path in sources:
            raise ValueError(f"score file supplied more than once: {source}")
        sources.add(path)
        records = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(records, list):
            raise ValueError(f"{source}: expected a JSON list of Boltz-2 score records")
        for record in records:
            if not isinstance(record, dict) or record.get("oracle") != "boltz2":
                raise ValueError(f"{source}: expected scores from the Boltz-2 refold scorer")
            method = record.get("method")
            identity = record.get("design") or record.get("refold")
            if not isinstance(method, str) or not method or not isinstance(identity, str) or not identity:
                raise ValueError(f"{source}: a score has no method or design/refold identity")
            methods.add(method)
            key = score_path(identity, root)
            if key in identities:
                raise ValueError(f"{source}: repeated design or refold {identity}")
            identities.add(key)
        results.append((path.parent.name if source.is_dir() else source.name, records))
    if len(methods) > 1:
        raise ValueError("the supplied files name different scoring methods")
    return results


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path, nargs="+", help="Score JSON files or directories containing refold_rmsd.json")
    args = parser.parse_args(argv)
    try:
        inputs = load_scores(args.scores)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    pooled: list[dict] = []
    rows: list[tuple[str, dict]] = []
    for label, records in inputs:
        rows.append((label, rates(records, label)))
        pooled.extend(records)
    if not pooled:
        parser.error("no observed scores in the supplied files")
    rows.append(("**pooled**", rates(pooled, "pooled")))

    heads = list(CRITERIA)
    print("\n| leg | n | " + " | ".join(heads) + " |")
    print("|---|---|" + "---|" * len(heads))
    for label, body in rows:
        n = body.get("n", 0)
        if not n:
            print(f"| {label} | 0 | " + " | ".join("—" for _ in heads) + " |")
            continue
        cells = [f"{body[h]}/{n} = {100.0 * body[h] / n:.1f}%" for h in heads]
        print(f"| {label} | {n} | " + " | ".join(cells) + " |")
    print("\nDenominators count records in the supplied score files. Coverage of the generation runs is unknown.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
