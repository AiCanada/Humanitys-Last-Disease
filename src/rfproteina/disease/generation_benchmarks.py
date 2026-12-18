"""Reference counts for generation reports. These never change how a design is screened."""

import argparse
import json
import re
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from rfproteina.disease.generation_report_locale import REPORT_LANGUAGES
from rfproteina.disease.publish import scrub_for_upload


@dataclass(frozen=True)
class BenchmarkTarget:
    label: str
    passed: int
    total: int


@dataclass(frozen=True)
class Benchmark:
    name: str
    method: str
    passed: int
    total: int
    source: str
    targets: tuple[BenchmarkTarget, ...] = ()


# From page 1 of the supplied report. These are the project's local results.
DEFAULT_BENCHMARKS = (
    Benchmark(
        "PROJECT H.U.M.A.N V0.8888",
        "Two-of-three predictor passes",
        59,
        350,
        "Humanity's Last Disease compared to GPT-6, 11 Dec 2026, page 1",
        (
            BenchmarkTarget("PD-L1 (CD274)", 25, 70),
            BenchmarkTarget("IL-7R\N{GREEK SMALL LETTER ALPHA} (IL7R)", 6, 70),
            BenchmarkTarget("TrkA (NTRK1)", 9, 70),
            BenchmarkTarget("PD-1 (PDCD1)", 11, 70),
            BenchmarkTarget("VEGF-A (VEGFA)", 8, 70),
        ),
    ),
)

# Page 5 of the same comparison. The original screening counts use a different
# method from the page 1 two-of-three panel, so the two series stay separate.
HISTORICAL_HOTSPOT_SCREEN = (
    ("PD-L1", "5O45 A", (5, 31), (23, 70)),
    ("IL-7R\N{GREEK SMALL LETTER ALPHA}", "3UP1 A", (0, 21), (6, 70)),
    ("TrkA", "1WWW C", (3, 21), (9, 70)),
    ("PD-1", "6J14 C", (4, 20), (24, 70)),
    ("VEGF-A", "4KZN A", (1, 11), (9, 70)),
)
HISTORICAL_PDL1_CONTACT = (
    ("Contact in the generated design", (9, 31), (70, 70)),
    ("Contact after the initial refold", (22, 31), (65, 70)),
    ("Contact at both stages", (9, 31), (65, 70)),
    ("Initial Boltz-2 pass and contact after refolding", (2, 31), (23, 70)),
)


# Paths can follow a description, punctuation or a quotation mark. Exclude web
# references from this check only, keeping the credential check on the full text.
_WEB_REFERENCE = re.compile(r"""(?i)\bhttps?://[^\s<>"'\\]+""")
_LOCAL_PATH = re.compile(
    r"""(?i)\b[a-z]:[\\/]|file:[\\/]|\\\\|(?:^|[\s"'\u201c\u2018=:(\[{<,;|])(?:~|\.\.?)?[\\/](?=\S)"""
)


def _private(text: str) -> bool:
    return scrub_for_upload(text) != text or bool(_LOCAL_PATH.search(_WEB_REFERENCE.sub(" ", text)))


def printable_benchmark(item: Benchmark) -> Benchmark:
    """Protect direct Python exports whose benchmark objects bypass form and CLI validation."""

    def display(text: str) -> str:
        return "[redacted]" if _private(text) else text

    return replace(
        item,
        name=display(item.name),
        method=display(item.method),
        source=display(item.source),
        targets=tuple(replace(row, label=display(row.label)) for row in item.targets),
    )


def _text(value: object, field: str, limit: int) -> str:
    if not isinstance(value, str) or not value.strip() or len(value) > limit:
        raise ValueError(f"Enter a benchmark {field} of 1 to {limit} characters.")
    if any(not char.isprintable() for char in value):
        raise ValueError(f"Use a single line of printable text for the benchmark {field}.")
    text = value.strip()
    if _private(text):
        raise ValueError(f"Remove credentials and local paths from the benchmark {field}.")
    return text


def _counts(row: dict) -> tuple[int, int]:
    passed, total = row.get("passed"), row.get("total")
    if type(passed) is not int or type(total) is not int or not 0 <= passed <= total or not 1 <= total <= 999999999:
        raise ValueError("Use whole numbers with 0 ≤ passes ≤ generated and 1 to 999999999 generated.")
    return passed, total


def _benchmark(row: object) -> Benchmark:
    if not isinstance(row, dict) or set(row) - {"name", "method", "passed", "total", "source", "targets"}:
        raise ValueError("Use name, method, passed, total, source and optional targets for each comparison.")
    name = _text(row.get("name"), "name", 100)
    method = _text(row.get("method"), "method", 120)
    source = _text(row.get("source"), "source", 240)
    passed, total = _counts(row)
    rows = row.get("targets", [])
    if not isinstance(rows, list):
        raise ValueError("Provide a list of reference targets.")
    targets = []
    labels = set()
    for item in rows:
        if not isinstance(item, dict) or set(item) != {"label", "passed", "total"}:
            raise ValueError("Each reference target needs a label, passed and total.")
        label = _text(item["label"], "target label", 60)
        if "|" in label or label.casefold() in labels:
            raise ValueError("Use distinct target labels without a vertical bar.")
        labels.add(label.casefold())
        targets.append(BenchmarkTarget(label, *_counts(item)))
    if targets and (sum(t.passed for t in targets), sum(t.total for t in targets)) != (passed, total):
        raise ValueError("The reference targets must add up to the benchmark totals. Edit or clear the target rows.")
    return Benchmark(name, method, passed, total, source, tuple(targets))


def validated_benchmarks(rows: object) -> tuple[Benchmark, ...]:
    if not isinstance(rows, list):
        raise ValueError("Supply a list of report benchmarks.")
    results = []
    names = set()
    for index, row in enumerate(rows, 1):
        try:
            benchmark = _benchmark(row)
            if benchmark.name.casefold() in names:
                raise ValueError("Give each benchmark a distinct name.")
            names.add(benchmark.name.casefold())
        except ValueError as exc:
            raise ValueError(f"Benchmark {index}. {exc}") from exc
        results.append(benchmark)
    return tuple(results)


def benchmark_json(benchmarks: tuple[Benchmark, ...]) -> str:
    return json.dumps([asdict(b) for b in benchmarks], ensure_ascii=False, indent=2)


def _parse(text: str) -> tuple[Benchmark, ...]:
    try:
        return validated_benchmarks(json.loads(text))
    except (ValueError, RecursionError) as exc:
        raise argparse.ArgumentTypeError(f"Invalid report benchmarks. {exc}") from exc


def _read(path: str) -> tuple[Benchmark, ...]:
    try:
        return _parse(Path(path).read_text(encoding="utf-8-sig"))
    except (OSError, UnicodeError) as exc:
        raise argparse.ArgumentTypeError(f"Cannot read report benchmarks. {exc}") from exc


def add_benchmark_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--report-language", choices=REPORT_LANGUAGES, default="en",
        help="PDF captions and navigation in English (en) or Québec French (fr-CA).",
    )
    choices = parser.add_mutually_exclusive_group()
    choices.add_argument(
        "--report-benchmarks",
        type=_read,
        metavar="FILE",
        default=DEFAULT_BENCHMARKS,
        help="Use a JSON list of reference counts in the PDF. An empty list removes comparisons.",
    )
    choices.add_argument("--report-benchmarks-json", dest="report_benchmarks", type=_parse, help=argparse.SUPPRESS)
