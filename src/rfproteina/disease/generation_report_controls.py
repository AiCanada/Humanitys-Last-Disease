"""The same editable comparison list appears before search and at final confirmation."""

from dataclasses import dataclass
from html import escape

from rfproteina.disease.generation_benchmarks import DEFAULT_BENCHMARKS, Benchmark, validated_benchmarks

_FIELDS = ("name", "method", "passed", "total", "source", "targets")


def _count(value: str) -> int:
    return int(value) if value.isascii() and value.isdecimal() and len(value) <= 9 else -1


def _entry(row: tuple[str, ...]) -> dict:
    name, method, passed, total, source, lines = row
    targets = []
    for line in lines.splitlines():
        if line.strip():
            parts = [part.strip() for part in line.split("|")]
            if len(parts) != 3:
                raise ValueError("Enter one reference target per line using label | passes | generated.")
            targets.append({"label": parts[0], "passed": _count(parts[1]), "total": _count(parts[2])})
    return {
        "name": name,
        "method": method,
        "passed": _count(passed),
        "total": _count(total),
        "source": source,
        "targets": targets,
    }


@dataclass(frozen=True)
class ReportForm:
    """Retain even invalid edits for correction before starting a run."""

    enabled: bool = False
    rows: tuple[tuple[str, ...], ...] = ()

    @classmethod
    def initial(cls, enabled: bool = False, benchmarks: tuple[Benchmark, ...] = DEFAULT_BENCHMARKS) -> "ReportForm":
        return cls(
            enabled,
            tuple(
                (
                    b.name,
                    b.method,
                    str(b.passed),
                    str(b.total),
                    b.source,
                    "\n".join(f"{t.label} | {t.passed} | {t.total}" for t in b.targets),
                )
                for b in benchmarks
            ),
        )

    def posted(self, fields: dict[str, list[str]]) -> "ReportForm":
        if "report_editor" not in fields:
            return ReportForm(True, self.rows) if fields.get("generation_pdf") else self
        values = [fields.get("benchmark_" + name, []) for name in _FIELDS]
        length = max(map(len, values))
        rows = tuple(tuple(column[i].strip() if i < len(column) else "" for column in values) for i in range(length))
        return ReportForm(bool(fields.get("generation_pdf")), rows)

    def benchmarks(self) -> tuple[Benchmark, ...]:
        return validated_benchmarks([_entry(row) for row in self.rows])

    def html(self, error: str = "") -> str:
        checked = " checked" if self.enabled else ""
        opened = " open" if error else ""
        notice = f'<p class="notice" role="alert">{escape(error)}</p>' if error else ""
        rows = "".join(_row_html(row) for row in self.rows)
        return f"""
<div class="report-editor" data-report-editor>
<input type="hidden" name="report_editor" value="yes">
<label><input type="checkbox" name="generation_pdf" value="yes"{checked}>
Create and Export PDF report of generation</label>
<p class="hint">Include saved screening results for disease or Longevity Search runs.
Save the PDF in the output folder and download it from the results page.</p>
<details{opened}><summary>Comparison benchmarks</summary>
{notice}
<p class="hint">The default comes from the 11 Dec 2026 comparison report. Changes apply to this report only.
Remove all benchmarks to show just the new run. Benchmarks never change screening.</p>
<div data-benchmark-list>{rows}</div>
<template data-benchmark-template>{_row_html(("",) * len(_FIELDS))}</template>
<button type="button" data-add-benchmark>Add benchmark</button>
</details></div>"""


DEFAULT_REPORT_FORM = ReportForm.initial()


def _row_html(values: tuple[str, ...]) -> str:
    name, method, passed, total, source, targets = map(escape, values)
    return f"""
<fieldset class="benchmark" data-benchmark>
<legend>Reference results</legend>
<label class="field">Benchmark name
<input type="text" name="benchmark_name" maxlength="100" value="{name}"></label>
<label class="field">Method
<input type="text" name="benchmark_method" maxlength="120" value="{method}"></label>
<div class="row">
<label class="field">Passes
<input type="text" inputmode="numeric" name="benchmark_passed" maxlength="9" value="{passed}"></label>
<label class="field">Generated
<input type="text" inputmode="numeric" name="benchmark_total" maxlength="9" value="{total}"></label>
</div>
<label class="field">Source
<input type="text" name="benchmark_source" maxlength="240" value="{source}"></label>
<label class="field">Reference targets (optional)
<textarea name="benchmark_targets" rows="3">{targets}</textarea>
<span>One per line using label | passes | generated. Update or clear these rows if the totals change.</span>
</label>
<button type="button" data-remove-benchmark>Remove benchmark</button>
</fieldset>"""
