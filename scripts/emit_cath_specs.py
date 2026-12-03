#!/usr/bin/env python3
"""Emit CATH-conditioned monomer generation specs, plus the manifest that scores them.

This is the generation half of the CATH axis: ask the model for a fold by name,
then measure what it actually built. ``score_cath_axis.py`` is the other half and
reads the manifest this writes.

TWO CONSTRAINTS COME FROM THE MODEL, NOT FROM TASTE.

**Only C, A and T can be requested.** ``set_cath_condition`` refuses anything but
a C/A/T label and stores it as ``C.A.T.x`` -- the H level is padded away. So an
H-level adherence rate is not merely unmeasured here, it is unmeasurable by
construction, and ``score_cath_axis.py`` refuses to report one. A label may be
given as ``'2.60.40'``, ``'2.60'``/``'2.60.x'`` or ``'1'``/``'1.x.x'``; this
script normalises to the dotted form the condition accepts.

**The label must be in the model's own vocabulary.** ``_valid_cat_labels`` reads
it from the checkpoint-side CATH mapping, and an unknown label raises rather than
being quietly dropped. Validating here means a bad label fails before a GPU is
booked, not after.

The requested label is recorded in the manifest, which is the only place it
survives: ``_clean_metrics_dict`` drops every non-numeric value, so a generated
design's metrics row cannot carry either the requested or the measured CATH --
see ``cath_sidecar.py`` for the measured half.

Usage:
    emit_cath_specs.py --input <template.cif> --out-dir <dir> \\
        --labels 1.20.120 2.60.40 3.40.50 --replicates 4

Then:
    cath_sidecar.py runs/cath_axis
    score_cath_axis.py --manifest <dir>/cath_manifest.csv --run runs/cath_axis
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

from rfproteina.disease.publish import repository_relative

#: The block name generated residues carry in the contig. Named rather than
#: reusing ``DESIGN`` so a spec file mixing tasks stays readable.
_BLOCK = "CATH"
#: The chain the seed is kept from, and the chain the condition is applied to.
_CHAIN = "A"


def _normalise(label: str) -> str:
    """``'2.60'`` / ``'2.60.x'`` / ``'2.60.40'`` -> the dotted form the condition takes.

    ``set_cath_condition`` appends the trailing ``.x`` itself and rejects a
    four-part label that does not end in ``.x``, so this stops at three parts and
    pads shorter labels with ``x`` rather than inventing deeper levels.
    """
    parts = label.strip().split(".")
    if any(not re.fullmatch(r"[0-9]+|x", part) for part in parts):
        raise ValueError(f"invalid CATH label: {label!r}")
    if len(parts) == 4 and parts[3] == "x":
        parts = parts[:3]
    if len(parts) > 3:
        raise ValueError(f"only C/A/T can be requested, so at most three levels: {label!r}")
    if parts[0] == "x" or ("x" in parts and any(part != "x" for part in parts[parts.index("x") :])):
        raise ValueError(f"specify a CATH class and leave only trailing levels unspecified: {label!r}")
    parts += ["x"] * (3 - len(parts))
    return ".".join(parts)


def _validate(labels: list[str]) -> None:
    """Refuse a label the model has no token for, before any GPU time is spent."""
    try:
        from rfproteina.utils.condition_resolution import _valid_cat_labels
    except ImportError as error:  # pragma: no cover - environment, not logic
        raise SystemExit("cannot validate labels without the configured CATH vocabulary") from error
    vocabulary = _valid_cat_labels()
    unknown = [label for label in labels if label not in vocabulary]
    if unknown:
        raise SystemExit(
            f"not in the model's CAT vocabulary: {', '.join(unknown)}\n"
            "Choose labels in the checkpoint's CATH vocabulary."
        )


#: The per-residue annotation ``C_CATH`` is stored in, and the suffix it carries.
#: Read off a built structure rather than assumed: ``set_cath_condition`` appends
#: ``.x`` so a C/A/T label is stored as ``C.A.T.x`` (``1.20.120`` -> ``1.20.120.x``).
_CATH_COLUMN = "_atom_site.condition_cath-label_1_residue"


def _template_text(path: Path) -> str:
    """The template CIF as text, decompressing ``.zst`` if that is what it is."""
    if path.suffix == ".zst":
        import zstandard

        with path.open("rb") as handle:
            return zstandard.ZstdDecompressor().stream_reader(handle).read().decode("utf-8")
    return path.read_text(encoding="utf-8")


def _annotated_cif(template: str, label: str) -> str:
    """The template with a CATH condition added, as an annotated CIF.

    **Why a CIF and not a condition-spec YAML.** The YAML route cannot express
    this. A de novo monomer here is a single residue carrying an EXPANDABLE
    SEGMENT (``label_comp_id`` ``100-100``, ``expsegmin``/``expsegmax`` 100, NaN
    coordinates) that expands to a full chain on load -- which is why the
    documented smoke test runs the template directly. Three routes were tried:

      * contig generating everything -- refused ("the input structure exists only
        to be referenced by preserved segments");
      * contig keeping a one-residue seed -- parses, then fails
        ``index_group_molecule_must_be_connected``: seed and generated block are
        one molecule with no bond path between them;
      * spec with conditions and no contig -- builds **one** atom, because
        ``load_condition_spec_inputs`` drops the expandable-segment annotation, so
        nothing expands and ``nan_in_valid_coords`` fires on the lone residue.

    The condition applied correctly in that third case, so the fix is to keep the
    template's own annotations intact and add the condition beside them: a
    one-line insertion, because a single-atom ``_atom_site`` block is written as
    tag/value pairs rather than a loop.
    """
    marker = "_atom_site.annotation_expsegmin_1_residue"
    if marker not in template:
        raise ValueError(
            "template carries no expandable segment; this script conditions a de novo "
            "monomer template, not a finished structure"
        )
    if "loop_" in template.split("_atom_site.")[0].split("\n")[-2:][0]:
        # A looped (multi-atom) _atom_site block would need a column added to every
        # row. Refused rather than mangled.
        raise ValueError("looped _atom_site block is not supported; use a single-residue template")
    if _CATH_COLUMN in template:
        raise ValueError("template already carries a CATH condition")
    lines = template.splitlines()
    for index, line in enumerate(lines):
        if line.strip().startswith(marker):
            # Width-matched to the surrounding tag/value pairs so the file stays readable.
            lines.insert(index, f"{_CATH_COLUMN:<45}{label}.x")
            break
    else:  # pragma: no cover - guarded above
        raise ValueError("expandable-segment row not found")
    return "\n".join(lines) + "\n"


def _template_length(path: Path) -> int | None:
    """The template's expandable-segment length, so the manifest records the real size."""
    try:
        if path.suffix == ".zst":
            import zstandard

            with path.open("rb") as handle:
                raw = zstandard.ZstdDecompressor().stream_reader(handle).read().decode("utf-8", "replace")
        else:
            raw = path.read_text(encoding="utf-8", errors="replace")
    except (OSError, ImportError, ValueError):
        return None
    found = re.search(r"annotation_expsegmax_1_residue\s+(\d+)", raw)
    return int(found.group(1)) if found else None


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", required=True, help="template CIF the contig builds from")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--labels", nargs="+", required=True, help="C/A/T labels, e.g. 1.20.120 2.60.40")
    parser.add_argument("--replicates", type=int, default=4, help="designs per label (default 4)")
    args = parser.parse_args()
    # Length is not an argument: it comes from the template's expandable segment.
    # Accepting a --length that the template then overrode would record a number
    # the run never used.
    if args.replicates < 1:
        parser.error("--replicates must be positive")

    try:
        labels = [_normalise(label) for label in args.labels]
    except ValueError as error:
        parser.error(str(error))
    if len(set(labels)) != len(labels):
        parser.error("a label is repeated; each requested label needs one entry")
    _validate(labels)

    source = Path(args.input)
    if not source.is_file():
        parser.error(f"template not found: {source}")
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    length = _template_length(source)
    if length is None:
        print(
            f"[warn] no expandable segment found in {source.name}; the chain length is "
            "whatever the template defines and is recorded as unknown",
            file=sys.stderr,
        )

    template = _template_text(source)
    manifest: list[dict[str, object]] = []
    written: list[Path] = []
    for label in labels:
        stem = label.replace(".", "_")
        # One annotated CIF per label; replicates come from rfd4-generate's
        # num_replicates, which names designs <stem>_<replicate>.
        destination = out_dir / f"cath_{stem}.cif"
        destination.write_text(_annotated_cif(template, label), encoding="utf-8", newline="\n")
        written.append(destination)
        requested = [part for part in label.split(".") if part != "x"]
        for replicate in range(args.replicates):
            manifest.append(
                {
                    # rfd4-generate names a replicate ``<input stem>_rep<N>``, not
                    # ``<stem>_<N>``. Observed from a finished run rather than
                    # assumed -- the first guess was wrong and every manifest row
                    # then failed to join, which the scorer reports as "missing"
                    # rather than silently scoring nothing.
                    "design_id": f"cath_{stem}_rep{replicate}",
                    "requested_cat": label,
                    # Split out so the scorer never has to re-parse the label, and
                    # so an absent level reads as absent rather than as 'x'.
                    "requested_C": requested[0] if len(requested) > 0 else "",
                    "requested_A": ".".join(requested[:2]) if len(requested) > 1 else "",
                    "requested_T": ".".join(requested[:3]) if len(requested) > 2 else "",
                    "deepest_requested_level": "T" if len(requested) > 2 else ("A" if len(requested) > 1 else "C"),
                    # From the template's expandable segment, not from a flag, so the
                    # recorded length is the one the run actually used.
                    "length": length if length is not None else "",
                    "length_source": "template_expandable_segment" if length else "unknown",
                    "replicate": replicate,
                    "input_cif": repository_relative(destination),
                    "template": repository_relative(source),
                }
            )

    manifest_path = out_dir / "cath_manifest.csv"
    with manifest_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest[0]))
        writer.writeheader()
        writer.writerows(manifest)

    print(f"wrote {len(written)} annotated CIF(s), {args.replicates} replicate(s) each "
          f"= {len(manifest)} design(s)")
    for path in written:
        print(f"  {path.as_posix()}")
    print(f"manifest -> {manifest_path.as_posix()}")
    joined = ",".join(path.as_posix() for path in written)
    print(
        f"\nNext:\n  rfd4-generate 'inputs=[{joined}]' num_replicates={args.replicates} "
        "out_dir=<run>\n  cath_sidecar.py <run>    (the labels cannot travel in "
        "per_example_metrics.csv)\n  score_cath_axis.py --manifest "
        f"{manifest_path.as_posix()} --run <run>"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
