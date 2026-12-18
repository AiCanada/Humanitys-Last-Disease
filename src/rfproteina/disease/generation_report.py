"""Create a local PDF snapshot after generation or from selected existing runs."""

import argparse
import secrets
import sys
from collections.abc import Iterable
from datetime import UTC, datetime
from pathlib import Path

from rfproteina.disease.generation_benchmarks import (
    DEFAULT_BENCHMARKS,
    Benchmark,
    add_benchmark_arguments,
    benchmark_json,
)
from rfproteina.disease.generation_report_data import RunInput, build_generation_report
from rfproteina.disease.generation_report_locale import report_language


def export_report(
    title: str | None,
    runs: Iterable[RunInput],
    directory: Path,
    benchmarks: tuple[Benchmark, ...] = DEFAULT_BENCHMARKS,
    *,
    output: Path | None = None,
    review_layout: bool = True,
    language: str = "en",
) -> tuple[Path, bytes]:
    """Render once so the browser attachment is identical to the saved report."""
    from rfproteina.disease.generation_report_pdf import render_generation_report_pdf

    if output is None:
        stamp = datetime.now(UTC).strftime("%Y%m%d-%H%M%S")
        output = directory / "generation-reports" / f"generation-{stamp}-{secrets.token_hex(4)}.pdf"
    if output.suffix.lower() != ".pdf":
        raise ValueError("Choose a filename ending in .pdf.")
    with report_language(language):
        report = build_generation_report(title, runs)
    if not report.runs:
        raise ValueError("No generation requests were supplied.")
    if language != "en":
        payload = render_generation_report_pdf(report, benchmarks, review_layout=review_layout, language=language)
    elif review_layout:
        payload = render_generation_report_pdf(report, benchmarks)
    else:
        payload = render_generation_report_pdf(report, benchmarks, review_layout=False)
    if not payload.startswith(b"%PDF-") or not payload.rstrip().endswith(b"%%EOF"):
        raise ValueError("The report renderer returned an incomplete PDF.")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("xb") as stream:
        try:
            stream.write(payload)
            stream.flush()
        except OSError:
            stream.close()
            output.unlink(missing_ok=True)
            raise
    return output, payload


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="human generation-report",
        description="Export a PDF from existing local generation runs without repeating generation or screening.",
    )
    parser.add_argument("runs", type=Path, nargs="*", help="Run or archive folders containing generation outputs.")
    parser.add_argument("--title", help="Override the study name recorded in the saved runs.")
    parser.add_argument("--output", type=Path, help="New PDF path. Defaults to generation-reports in the first run.")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument(
        "--review-layout", action="store_true", help="Use the clickable section guide and expanded charts (default)."
    )
    layout.add_argument(
        "--classic-layout", action="store_false", dest="review_layout", help="Use the compact classic layout."
    )
    parser.set_defaults(review_layout=True)
    parser.add_argument("--show-default-benchmarks", action="store_true", help="Print the editable reference JSON.")
    add_benchmark_arguments(parser)
    args = parser.parse_args(argv)
    if args.show_default_benchmarks:
        print(benchmark_json(DEFAULT_BENCHMARKS).encode("ascii", "backslashreplace").decode("ascii"))
        return 0
    try:
        if not args.runs:
            raise ValueError("Supply at least one saved run directory.")
        directories = [path.resolve(strict=True) for path in args.runs]
        if len(set(directories)) != len(directories):
            raise ValueError("Each run directory can only appear once.")
        for directory in directories:
            if not (directory / "inference_samples").is_dir() and not any(
                (directory / marker).is_file() for marker in ("generation_plan.json", "generation.json", "screen.json")
            ):
                raise ValueError(f"No run data found in {directory.name}.")
        path, _ = export_report(
            args.title,
            (RunInput(folder) for folder in directories),
            directories[0],
            args.report_benchmarks,
            output=args.output,
            review_layout=args.review_layout,
            language=args.report_language,
        )
    except (ValueError, OSError, ImportError, RuntimeError) as exc:
        print(f"Could not save the generation report. {exc}", file=sys.stderr)
        return 2
    print(f"Saved generation report to {path}")
    return 0
