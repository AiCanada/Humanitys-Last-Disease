"""PDF generation is local and uses only the supplied report and reference counts."""

from dataclasses import replace
from io import BytesIO

import pytest

from rfproteina.disease.generation_benchmarks import DEFAULT_BENCHMARKS, Benchmark, BenchmarkTarget
from rfproteina.disease.generation_report_data import GenerationReport, RefoldReport, RunReport
from rfproteina.disease.generation_report_pdf import render_generation_report_pdf
from rfproteina.disease.generation_screen_results import ScreenReading


def sample_report() -> GenerationReport:
    """Synthetic records with a partial refold selection and one interrupted run."""
    votes = {"esmfold2": (4, 1, 1), "boltz2_msa": (2, 3, 1), "opendde": (2, 1, 3)}
    return GenerationReport(
        "Example target panel",
        (
            RunReport(
                target="P00001",
                entry_id="1ABC",
                chain="A",
                status="completed",
                planned=12,
                generated=12,
                unreadable=0,
                missing=0,
                screened=9,
                refolds=RefoldReport(3, 1, 2, votes),
                methods=tuple(votes),
                notes=("Refolding covered a subset of the generated designs.",),
            ),
            RunReport(
                target="P00002",
                entry_id="2DEF",
                chain="B",
                status="failed",
                planned=8,
                generated=4,
                unreadable=1,
                missing=3,
                screened=0,
                refolds=None,
                methods=(),
                notes=("The run ended before screening.",),
            ),
        ),
    )


def _pages(report: GenerationReport, benchmarks: tuple[Benchmark, ...] = DEFAULT_BENCHMARKS) -> list[str]:
    contents = render_generation_report_pdf(report, benchmarks)
    assert contents.startswith(b"%PDF-") and contents.rstrip().endswith(b"%%EOF")
    pdf = pytest.importorskip("pypdf").PdfReader(BytesIO(contents))
    return [" ".join(page.extract_text().split()) for page in pdf.pages]


def test_pdf_separates_generated_screened_and_refold_selections() -> None:
    overview, comparison, details = _pages(sample_report())
    assert "16 readable designs" in overview and "9 have a matching screening record" in overview
    assert "3 / 6" in overview and "50.0%" in overview
    assert "1 failed" in overview and "2 remained unresolved" in overview
    assert "P00002" in overview and "failed 8 4 1 3 0" in overview
    assert "This report" in comparison and "3 6 50.0%" in comparison
    assert "3 / 17" in overview and "17.6% of all generated files" in overview
    assert "All generated files 3 17 17.6%" in comparison
    assert "All planned attempts 3 20 15.0%" in comparison
    assert "Refold selection 3 6 50.0%" in comparison
    assert "59 350 16.9%" in comparison and "25 70 35.7%" in comparison
    assert "PD-L1 (CD274)" in comparison and "11 Dec 2026" in comparison
    assert "esmfold2 4 1 1" in details and "opendde 2 1 3" in details
    assert "The run ended before screening." in details and "No refold outcomes recorded." in details


def test_all_unresolved_has_no_observed_pass_rate_and_true_failures_have_zero():
    run = sample_report().runs[0]
    unresolved = replace(run, refolds=RefoldReport(0, 0, 6, {}))
    pages = _pages(GenerationReport("Unresolved", (unresolved,)), ())
    assert "All 6 selected designs remain unresolved" in pages[0]
    assert "0.0%" not in " ".join(pages)
    failed = replace(run, refolds=RefoldReport(0, 6, 0, {}))
    assert "0.0%" in _pages(GenerationReport("Failed", (failed,)), ())[0]


def test_unknown_and_overfull_plans_do_not_supply_attempt_rates():
    run = sample_report().runs[0]
    for plan in (None, 1):
        _, comparison, _ = _pages(GenerationReport("Study", (replace(run, planned=plan),)))
        assert "All planned attempts" not in comparison
        assert "All generated files 3 12 25.0%" in comparison
    unavailable = replace(sample_report().runs[1], counts_available=False)
    _, comparison, _ = _pages(GenerationReport("Study", (run, unavailable)))
    assert "All generated files" not in comparison and "Refold selection 3 6 50.0%" in comparison


def test_pdf_preserves_unknown_counts_and_absent_refolds() -> None:
    run = replace(sample_report().runs[1], planned=None, missing=None)
    overview, comparison, _ = _pages(GenerationReport("Local upload", (run,)))
    assert "Planned unknown" in overview and "Missing unknown" in overview
    assert "Unavailable" in overview and "0.0%" not in overview
    assert "No local pass rate" in comparison and "16.9%" in comparison


def test_pdf_reports_unavailable_counts_without_zeroes_or_disabled_benchmarks() -> None:
    run = replace(sample_report().runs[1], counts_available=False, missing=None)
    overview, details = _pages(GenerationReport("Local upload", (run,)), ())
    assert "Output counts are unavailable." in overview
    assert "failed 8 Unknown Unknown Unknown Unknown" in overview
    assert "Unreadable unknown" in overview
    assert "16.9%" not in overview + details


def test_pdf_treats_custom_content_as_text_and_scrubs_private_fields() -> None:
    path = "/home/" + "private-profile"
    run = replace(sample_report().runs[0], notes=(path,), methods=(path,), target=path)
    benchmark = Benchmark("A & B <custom>", "Other criteria", 1, 5, path, (BenchmarkTarget("Trial", 1, 5),))
    pages = _pages(GenerationReport(path, (run,)), (benchmark, Benchmark("Archive", "Readout", 2, 5, "Paper")))
    assert "private-profile" not in " ".join(pages)
    assert "A & B <custom>" in pages[1] and "20.0%" in pages[1] and "40.0%" in pages[1]
    assert "16.9%" not in pages[1]


def test_pdf_paginates_large_tables_without_losing_runs_or_reference_rows() -> None:
    run = sample_report().runs[1]
    runs = tuple(replace(run, target=f"Target-{i:03}") for i in range(80))
    targets = tuple(BenchmarkTarget(f"Reference-{i:03}", 1, 4) for i in range(100))
    bench = Benchmark("Example", "Separate counts", 100, 400, "Synthetic data", targets)
    pages = _pages(GenerationReport("Large panel", runs), (bench,))
    text = " ".join(pages)
    assert text.count("Run / target") > 1 and text.count("Reference target") > 1
    assert all(text.count(f"Target-{i:03}") == 2 for i in range(80))
    assert all(text.count(f"Reference-{i:03}") == 1 for i in range(100))
    assert all("Binder generation report" in page for page in pages)


def test_screening_appendix_continues_past_six_pages_without_losing_results():
    readings = tuple(
        ScreenReading(f"Sample {i}", "Example method", "recorded", (f"value = {i}.25 mg/L",)) for i in range(1, 202)
    )
    long_row = ScreenReading("Run", "Panel", "partial", tuple(f"Field{i} = {i}" for i in range(90)))
    run = replace(sample_report().runs[0], readings=(*readings, long_row))
    pages = _pages(GenerationReport("Long report", (run,)))
    assert len(pages) > 6 and "Additional screening metrics" in pages[3]
    assert all("Screen or method" in page and "Run 01" in page for page in pages[3:])
    text = " ".join(pages[3:])
    assert all(text.count(f"value = {i}.25 mg/L") == 1 for i in range(1, 202))
    assert "Field89 = 89" in pages[-1]


def test_saved_screen_has_a_summary_and_bookmarks_for_navigation():
    run = replace(
        sample_report().runs[0],
        screen_call="axis_hit",
        hit_count=1,
        untested_count=2,
        readings=(ScreenReading("Run", "Screen call", "axis_hit"),),
    )
    pdf = pytest.importorskip("pypdf").PdfReader(
        BytesIO(render_generation_report_pdf(GenerationReport("Saved", (run,)), ()))
    )
    overview = " ".join(pdf.pages[0].extract_text().split())
    assert "Saved screening results" in overview and "axis hit 3 1 2" in overview
    assert [pdf.get_destination_page_number(entry) for entry in pdf.outline] == [0, 1, 2]
