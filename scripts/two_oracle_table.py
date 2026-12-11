#!/usr/bin/env python3
"""Compare Boltz-2 and OpenDDE for the same design contents without pooling scores."""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path, PurePosixPath
from typing import Any

from rfproteina.disease.publish import scrub_for_upload, write_text_atomically

if __package__:
    from .opendde_contract import SampleKey, inventory_sha256, is_sha256, score_path
else:
    from opendde_contract import SampleKey, inventory_sha256, is_sha256, score_path

ROOT = Path(__file__).resolve().parents[1]
_GEOMETRY = (
    ("target_aligned_binder_ca_rmsd", "Target-aligned binder C-alpha RMSD", 5.0),
    ("binder_only_backbone_rmsd", "Binder-only backbone RMSD", 3.0),
)
_TARGET_RMSD = _GEOMETRY[0][0]
_SECTION_8_3_BAR = 2.2
_COVERAGE = {
    _TARGET_RMSD: (("n_target_ca", "expected_target_ca"), ("n_binder_ca", "expected_binder_ca")),
    _GEOMETRY[1][0]: (("n_binder_backbone_atoms", "expected_binder_backbone_atoms"),),
}


def _path(value: str) -> PurePosixPath:
    """Resolve repository-relative, Windows and WSL paths to the same identity."""
    return score_path(value, ROOT.as_posix())


def _label(path: PurePosixPath) -> str:
    parts = path.parts
    index = len(parts) - 1 - parts[::-1].index("inference_samples")
    return "/".join((*parts[max(index - 2, 0) : index], *parts[index + 1 :]))


def _index(rows: list[dict[str, Any]], oracle: str) -> tuple[dict[PurePosixPath, dict[str, Any]], int]:
    indexed = {}
    unidentified = 0
    oracle_ids = {"Boltz-2": ("boltz2",), "OpenDDE": ("opendde", "opendde_v2")}[oracle]
    for row in rows:
        if row.get("oracle", oracle_ids[0]) not in oracle_ids:
            raise ValueError(f"expected {oracle} scores but found oracle {row['oracle']!r}")
        design, run = row.get("design"), row.get("run")
        if not isinstance(design, str) or not design or not isinstance(run, str) or not run:
            unidentified += 1
            continue
        key = _path(design)
        if not key.is_relative_to(_path(run) / "inference_samples"):
            raise ValueError(f"{oracle} design is not under its recorded run's inference_samples: {design}")
        if key in indexed:
            hint = "Select --seed and/or --sample." if oracle == "OpenDDE" else "Give one refold per design."
            raise ValueError(f"{oracle} has multiple results for {_label(key)}. {hint}")
        indexed[key] = row
    return indexed, unidentified


def _load(path: Path) -> list[dict[str, Any]]:
    with path.open(encoding="utf-8") as handle:
        rows = json.load(handle)
    if not isinstance(rows, list) or any(not isinstance(row, dict) for row in rows):
        raise ValueError(f"{path} must contain a JSON array of result objects")
    return rows


def _sample(row: dict[str, Any]) -> int | None:
    sample = row.get("sample")
    if type(sample) is int:
        return sample
    # Older OpenDDE score JSON stores the sample only in its prediction filename.
    match = re.search(r"_sample_([0-9]+)\.cif$", str(row.get("prediction") or ""))
    return int(match[1]) if match else None


def _number(value: Any, maximum: float = math.inf) -> float | None:
    if type(value) in (int, float) and 0 <= value <= maximum:
        try:
            if math.isfinite(value):
                return float(value)
        except OverflowError:
            pass
    return None


def _format(value: float | None, digits: int = 3) -> str:
    return "untested" if value is None else f"{value:.{digits}f}"


def _geometry_value(row: dict[str, Any], metric: str) -> float | None:
    if row.get("prediction_status", "present") != "present" or row.get("geometry_status") == "untested":
        return None
    for paired, expected in _COVERAGE[metric]:
        need, have = row.get(expected), row.get(paired)
        if type(need) is not int or type(have) is not int or need < 1 or need != have:
            return None
    return _number(row.get(metric))


def _format_rmsd(value: float | None, *bars: float) -> str:
    if value is None:
        return "untested"
    # Display extra digits rather than showing a passing value as exactly the
    # cutoff. Decisions always use the unrounded numbers from the JSON.
    for digits in range(3, 17):
        formatted = _format(value, digits)
        if all((float(formatted) < bar) == (value < bar) for bar in bars):
            return formatted
    return repr(value)


def _confidence(boltz: dict[str, Any], opendde: dict[str, Any]) -> list[str]:
    b_iptm = _number(boltz.get("boltz2_iptm_fraction"), 1)
    if b_iptm is None and (percent := _number(boltz.get("boltz2_overall_iptm"), 100)) is not None:
        b_iptm = percent / 100
    return [
        _format(_number(boltz.get("boltz2_overall_ptm"), 100), 2),
        _format(b_iptm),
        _format(_number(boltz.get("boltz2_overall_plddt"), 100), 2),
        _format(_number(opendde.get("opendde_ptm"), 1)),
        _format(_number(opendde.get("opendde_iptm"), 1)),
        _format(_number(opendde.get("opendde_plddt"), 100), 2),
    ]


def _pair_blocker(boltz: dict[str, Any], opendde: dict[str, Any]) -> str | None:
    bh, oh = boltz.get("design_cif_sha256"), opendde.get("design_cif_sha256")
    if not is_sha256(bh) or not is_sha256(oh):
        return "missing design CIF SHA-256; rescore both refolds"
    if bh != oh:
        return "design CIF SHA-256 differs despite matching paths"
    for role in ("target_chain", "binder_chain"):
        if not isinstance(boltz.get(role), str) or not boltz[role] or boltz[role] != opendde.get(role):
            return "design chain roles are missing or disagree"
    if boltz["target_chain"] == boltz["binder_chain"]:
        return "target and binder must be distinct design chains"
    return None


def _provenance_lines(rows: list[dict[str, Any]]) -> list[str]:
    identities = set()
    unverified = 0
    for row in rows:
        model, release, digest = (
            row.get("opendde_model"),
            row.get("opendde_release"),
            row.get("opendde_checkpoint_sha256"),
        )
        if (
            row.get("opendde_provenance_status") == "recorded"
            and isinstance(model, str)
            and isinstance(release, str)
            and is_sha256(digest)
        ):
            identities.add((model, release, digest))
        else:
            unverified += 1
    if len(identities) > 1 or (identities and unverified):
        raise ValueError("OpenDDE comparison cannot mix rows with different or unverified runtime provenance")
    lines = [
        f"OpenDDE run metadata declares {model}, release {release}, checkpoint SHA-256 `{digest}`."
        for model, release, digest in sorted(identities)
    ]
    if unverified:
        lines.append(
            f"OpenDDE model, release, and checkpoint provenance are unverified for {unverified}/{len(rows)} rows."
        )
    return lines


def _validate_inventory(rows: list[dict[str, Any]]) -> bool:
    if not any("opendde_plan_sha256" in row for row in rows):
        if any(row.get("expectation") == "expected" for row in rows):
            raise ValueError("planned OpenDDE scores lack the expected inventory fingerprint")
        return False
    plan = rows[0].get("opendde_plan_sha256")
    if not is_sha256(plan) or any(
        row.get("opendde_plan_sha256") != plan or row.get("expectation") not in ("expected", "unexpected")
        for row in rows
    ):
        raise ValueError("OpenDDE scores must come from one planned inventory")
    expected: set[SampleKey] = set()
    for row in rows:
        if row["expectation"] != "expected":
            continue
        job, seed, rank = row.get("job"), row.get("seed"), row.get("sample")
        if not isinstance(job, str) or not job or type(seed) is not int or type(rank) is not int:
            raise ValueError("planned OpenDDE rows must name their job, seed, and sample")
        key = (job, seed, rank)
        if key in expected:
            raise ValueError(f"duplicate planned OpenDDE sample: {key}")
        expected.add(key)
    if not expected or inventory_sha256(expected) != plan:
        raise ValueError("expected OpenDDE rows are missing or changed; use the complete scorer output")
    return True


def _comparison(
    boltz_rows: list[dict[str, Any]], opendde_rows: list[dict[str, Any]], *, planned: bool
) -> tuple[str, int, bool]:
    boltz, b_unidentified = _index(boltz_rows, "Boltz-2")
    unexpected = sum(row.get("expectation") == "unexpected" for row in opendde_rows)
    cohort = [row for row in opendde_rows if row.get("expectation") != "unexpected"]
    opendde, o_unidentified = _index(cohort, "OpenDDE")
    matched = []
    rejected = []
    for key in sorted(boltz.keys() & opendde.keys()):
        blocker = _pair_blocker(boltz[key], opendde[key])
        if blocker is None:
            matched.append(key)
        else:
            rejected.append(f"- `{_label(key)}` — {blocker}.")
    n = len(matched)
    denominator = len(cohort) if planned else n
    lines = [
        f"Boltz-2 rows: {len(boltz_rows)}. OpenDDE rows: {len(opendde_rows)}. Matched designs: {n}.",
        f"Unpaired designs: {len(boltz.keys() - opendde.keys())} Boltz-2 only, "
        f"{len(opendde.keys() - boltz.keys())} OpenDDE only.",
        f"Rows without a design identity: {b_unidentified} Boltz-2, {o_unidentified} OpenDDE.",
    ]
    if planned:
        missing = sum(row.get("prediction_status") == "missing" for row in cohort)
        duplicate = sum(row.get("prediction_status") == "duplicate" for row in cohort)
        lines.append(
            f"Selected planned samples: {denominator}, with {missing} missing CIFs and {duplicate} duplicate slots."
        )
    else:
        lines.append("Observed only. Expected job coverage is unknown. Counts are not campaign pass rates.")
    if unexpected:
        lines.append(f"Unexpected OpenDDE outputs excluded: {unexpected}.")
    lines += [*_provenance_lines(cohort), ""]
    if rejected:
        lines += ["Design pairs rejected:", "", *rejected, ""]
    if not matched:
        return "\n".join([*lines, "No verified matching design files to compare.", ""]), n, False

    lines += [
        "| Design | Boltz-2 target-aligned C-alpha (Å) | OpenDDE target-aligned C-alpha (Å) | "
        "Boltz-2 binder backbone (Å) | OpenDDE binder backbone (Å) | Geometry verdict |",
        "|---|---:|---:|---:|---:|---|",
    ]
    comparable = [0, 0]
    both_pass = [0, 0]
    disagreements = []
    gate = []
    for key in matched:
        label = _label(key)
        b, o = boltz[key], opendde[key]
        values = []
        differences = []
        n_measured = 0
        for i, (metric, name, bar) in enumerate(_GEOMETRY):
            bv, ov = _geometry_value(b, metric), _geometry_value(o, metric)
            bars = (bar, _SECTION_8_3_BAR) if metric == _TARGET_RMSD else (bar,)
            values.extend((_format_rmsd(bv, *bars), _format_rmsd(ov, *bars)))
            if bv is not None and ov is not None:
                n_measured += 1
                comparable[i] += 1
                b_pass, o_pass = bv < bar, ov < bar
                both_pass[i] += b_pass and o_pass
                if b_pass != o_pass:
                    differences.append(
                        f"{name} <{bar:g} Å (Boltz-2 {'pass' if b_pass else 'fail'}, "
                        f"OpenDDE {'pass' if o_pass else 'fail'})"
                    )
        verdict = "disagree" if differences else "agree" if n_measured == len(_GEOMETRY) else "untested"
        if differences:
            disagreements.append(f"- `{label}` — " + ", ".join(differences))
        lines.append(f"| `{label}` | " + " | ".join([*values, verdict]) + " |")

        bv, ov = _geometry_value(b, _TARGET_RMSD), _geometry_value(o, _TARGET_RMSD)
        if any(value is not None and value < _SECTION_8_3_BAR for value in (bv, ov)):
            gate.append(
                f"- `{label}` — Boltz-2 {_format_rmsd(bv, _SECTION_8_3_BAR)}, "
                f"OpenDDE {_format_rmsd(ov, _SECTION_8_3_BAR)}"
            )

    basis = "selected planned samples" if planned else "verified matching designs"
    lines += ["", f"Both oracles met the geometry bar, out of {basis}:"]
    for (_, name, bar), passed, measured in zip(_GEOMETRY, both_pass, comparable, strict=True):
        lines.append(f"- {name} <{bar:g} Å — {passed}/{denominator}, with {measured}/{denominator} measured by both.")
    if not any(comparable):
        lines += ["", "No geometry metric was measured by both oracles."]
    lines += ["", "Geometry disagreements:"]
    lines += disagreements or ["- No disagreements in the measurements available from both oracles."]
    lines += ["", f"Section 8.3 target-aligned RMSD <{_SECTION_8_3_BAR:g} Å in at least one oracle:"]
    lines += gate or ["- None measured below the bar."]

    lines += [
        "",
        "Confidence is reported on each oracle's own scale. No OpenDDE confidence values are used "
        "to evaluate the Boltz-2 confidence or repository `ppi` criteria.",
        "",
    ]
    if all("confidence_status" not in opendde[key] and "opendde_ptm" not in opendde[key] for key in matched):
        lines += ["To include confidence from older OpenDDE scores, rescore the prediction directory.", ""]
    lines += [
        "| Design | Boltz-2 pTM (0-100) | Boltz-2 ipTM (0-1) | Boltz-2 pLDDT (0-100) | "
        "OpenDDE pTM (0-1) | OpenDDE ipTM (0-1) | OpenDDE pLDDT (0-100) | OpenDDE seed / sample |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for key in matched:
        o = opendde[key]
        seed, sample = o.get("seed", "?"), _sample(o)
        metadata = f"{seed} / {sample if sample is not None else '?'}"
        lines.append(f"| `{_label(key)}` | " + " | ".join([*_confidence(boltz[key], o), metadata]) + " |")
    complete = any(comparable) and (not planned or (not unexpected and all(c == denominator for c in comparable)))
    return "\n".join(lines) + "\n", n, complete


def compare(boltz_rows: list[dict[str, Any]], opendde_rows: list[dict[str, Any]]) -> tuple[str, int]:
    report, matched, _ = _comparison(boltz_rows, opendde_rows, planned=_validate_inventory(opendde_rows))
    return report, matched


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--boltz", type=Path, required=True, help="Boltz-2 score JSON")
    parser.add_argument("--opendde", type=Path, required=True, help="OpenDDE score JSON")
    parser.add_argument("--seed", type=int, help="Select an OpenDDE seed when multiple were run")
    parser.add_argument("--sample", type=int, help="Select an OpenDDE sample index when multiple were saved")
    parser.add_argument("--output", type=Path, help="Write UTF-8 Markdown to this file instead of stdout")
    args = parser.parse_args(argv)
    try:
        if args.output is not None and args.output.resolve() in (args.boltz.resolve(), args.opendde.resolve()):
            raise ValueError("Report output must be separate from both score inputs")
        boltz = _load(args.boltz)
        opendde = _load(args.opendde)
        planned = _validate_inventory(opendde)
        selected = [
            row
            for row in opendde
            if (args.seed is None or str(row.get("seed")) == str(args.seed))
            and (args.sample is None or _sample(row) == args.sample)
        ]
        report, _, complete = _comparison(boltz, selected, planned=planned)
        if args.seed is not None or args.sample is not None:
            report = (
                f"OpenDDE selection (seed {args.seed if args.seed is not None else 'all'}, "
                f"sample {args.sample if args.sample is not None else 'all'}): "
                f"{len(selected)}/{len(opendde)} rows.\n\n{report}"
            )
        if args.output:
            write_text_atomically(args.output, scrub_for_upload(report))
        else:
            print(report, end="")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")
    return int(not complete)


if __name__ == "__main__":
    if sys.stdout.encoding and sys.stdout.encoding.lower() != "utf-8":
        sys.stdout.reconfigure(encoding="utf-8")
    raise SystemExit(main())
