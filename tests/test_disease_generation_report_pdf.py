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


def _pages(
    report: GenerationReport, benchmarks: tuple[Benchmark, ...] = DEFAULT_BENCHMARKS, *, review_layout: bool = True
) -> list[str]:
    contents = render_generation_report_pdf(report, benchmarks, review_layout=review_layout)
    assert contents.startswith(b"%PDF-") and contents.rstrip().endswith(b"%%EOF")
    pdf = pytest.importorskip("pypdf").PdfReader(BytesIO(contents))
    return [" ".join(page.extract_text().split()) for page in pdf.pages]


def _content_links(page):
    """Keep guide, run, figure and masthead links in their original order above the footer rule."""
    return [item.get_object() for item in page.get("/Annots", ()) if item.get_object()["/Rect"][3] >= 48]


def _content_destinations(pdf, page):
    return [pdf.get_page_number(link["/Dest"][0].get_object()) for link in _content_links(page)]


@pytest.mark.parametrize("review_layout", [True, False])
def test_quebec_french_keeps_saved_text_and_navigation_and_does_not_leak(review_layout):
    reader = pytest.importorskip("pypdf").PdfReader
    original = sample_report()
    records = (
        ScreenReading("Sample 1", "Method A", "recorded", ("value = 35",)),
        ScreenReading("Sample 2", "Method B", "untested", ("ID = Example",)),
    )
    first = replace(original.runs[0], readings=records, hotspot_conditioned=False)
    report = replace(original, disease="Étude du Québec", runs=(first, original.runs[1]))
    reference = replace(DEFAULT_BENCHMARKS[0], name="Custom reference", method="Method B")
    references = (*DEFAULT_BENCHMARKS, reference)
    contents = render_generation_report_pdf(report, references, review_layout=review_layout, language="fr-CA")
    pdf = reader(BytesIO(contents))
    assert pdf.trailer["/Root"]["/Lang"] == "fr-CA"
    assert pdf.metadata.title == "Étude du Québec - Rapport de génération de liants"
    assert pdf.outline[0].title == "Génération et résultats par cible"
    assert pdf.get_destination_page_number(pdf.outline[-1]) == len(pdf.pages) - 1
    if review_layout:
        assert len(pdf.pages) - 1 in _content_destinations(pdf, pdf.pages[0])
    text = " ".join(" ".join(page.extract_text().split()) for page in pdf.pages)
    for expected in (
        "Échantillon 1",
        "Enregistré",
        "Non testé",
        "Valeur = 35",
        "17,6 %",
        "Method A",
        "Custom reference",
        "Method B",
        "The run ended before screening.",
        "Réussites selon deux prédicteurs sur trois",
    ):
        assert expected in text
    assert "Two-of-three predictor passes" not in text
    assert "Recorded" not in text
    assert first.readings == records
    english = " ".join(_pages(report, references, review_layout=review_layout))
    assert "Recorded" in english and "17.6%" in english and "Échantillon" not in english


def test_pdf_locale_is_scoped_even_after_an_invalid_request():
    from rfproteina.disease.generation_report_locale import french, report_language

    with report_language("fr-CA"):
        with pytest.raises(ValueError, match="Unsupported report language"):
            render_generation_report_pdf(sample_report(), (), language="invalid")
        assert french()
        with report_language("en"):
            assert not french()
        assert french()
    assert not french()


def test_report_paragraph_reuses_only_a_valid_layout_at_the_same_width():
    from rfproteina.disease.generation_report_pdf import _text

    paragraph = _text("Long label with multiple words " * 8)
    size = paragraph.wrap(95, 500)
    lines = paragraph.blPara
    assert paragraph.wrap(95, 1) == size
    assert paragraph.blPara is lines
    assert paragraph.split(95, 1) == []
    assert paragraph.wrap(95, 500) == size
    assert paragraph.blPara is not lines
    assert paragraph.wrap(220, 500)[1] < size[1]


def test_result_cells_reuse_exact_labels_only_within_one_table():
    from rfproteina.disease.generation_report_pdf import _record_rows

    readings = tuple(
        ScreenReading(f"Item {i}", "Example", label, (f"count = {i}",))
        for i, label in enumerate(("recorded", "unavailable", "RECORDED", "recorded"))
    )
    run = replace(sample_report().runs[0], readings=readings)
    first, other, uppercase, repeat = _record_rows(1, run, True)
    assert first[1] is repeat[1]
    assert first[1] is not other[1] and first[1] is not uppercase[1]
    assert first[0] is not repeat[0] and first[2] is not repeat[2]
    assert next(_record_rows(2, run, True))[1] is not first[1]


@pytest.mark.parametrize("review_layout", [True, False])
def test_cached_report_layout_matches_fresh_line_breaks_byte_for_byte(monkeypatch, review_layout):
    from reportlab import rl_config
    from reportlab.platypus import Paragraph

    from rfproteina.disease import generation_report_pdf as renderer

    # Stabilize timestamps and PDF IDs only for this comparison.
    monkeypatch.setattr(rl_config, "invariant", 1)
    readings = tuple(
        ScreenReading(f"Item {n}", "A & B <saved>", "recorded", ("note = " + "long text " * 12, f"count = {n}"))
        for n in range(35)
    )
    report = GenerationReport("Example", (replace(sample_report().runs[0], readings=readings),))
    actual = render_generation_report_pdf(report, (), review_layout=review_layout)
    monkeypatch.setattr(renderer, "_ReportParagraph", Paragraph)
    assert actual == render_generation_report_pdf(report, (), review_layout=review_layout)


@pytest.mark.parametrize(("language", "review"), [("fr-CA", True), ("en", False)])
def test_repeated_cells_and_fixed_width_rows_match_automatic_layout(monkeypatch, language, review):
    from reportlab import rl_config

    from rfproteina.disease import generation_report_pdf as renderer

    monkeypatch.setattr(rl_config, "invariant", 1)
    original = sample_report()
    short = ("note = Repeated & <literal> Québec", "value = 3.1400")
    long = ("note = " + "A long line " * 120,)
    readings = tuple(ScreenReading(f"Sample {i}", "Example", "recorded", long if i == 31 else short) for i in range(65))
    run = replace(original.runs[0], readings=readings)
    report = replace(original, runs=(run, run))
    options = {"review_layout": review, "language": language}
    actual = render_generation_report_pdf(report, (), **options)

    # Force ordinary ReportLab sizing and fresh cells, keeping pagination, links and text identical.
    table = renderer._RecordTable

    def automatic_table(*args, **kwargs):
        kwargs.pop("rowHeights")
        return table(*args, **kwargs)

    monkeypatch.setattr(renderer, "_RecordTable", automatic_table)
    monkeypatch.setattr(renderer, "lru_cache", lambda **kwargs: lambda function: function)
    assert actual == render_generation_report_pdf(report, (), **options)


@pytest.mark.parametrize("review_layout", [False, True])
def test_benchmark_summary_keeps_nine_digit_counts_on_one_line(review_layout):
    benchmark = Benchmark("Archive", "Trial", 123456789, 987654321, "Example")
    pages = _pages(sample_report(), (benchmark,), review_layout=review_layout)
    assert "Archive Trial 123456789 987654321 12.5%" in pages[1]


@pytest.mark.parametrize("review_layout", [False, True])
def test_reference_pages_repeat_their_own_series_and_overall_rate(review_layout):
    benchmarks = tuple(
        Benchmark(
            name,
            "Trial",
            36 * passed,
            180,
            f"Archive {passed}",
            tuple(BenchmarkTarget(f"{name[0]}-{i:03}", passed, 5) for i in range(36)),
        )
        for name, passed in (("Alpha", 1), ("Beta", 2))
    )
    pages = _pages(sample_report(), benchmarks, review_layout=review_layout)
    for item in benchmarks:
        sheets = [p for p in pages if any(row.label in p for row in item.targets)]
        assert len(sheets) >= 2
        for page in sheets:
            header = page.split(next(row.label for row in item.targets if row.label in page))[0]
            assert item.name in header and item.source in header and "Reference target" in header
            assert f"{item.passed / item.total:.1%}" in header
        assert all(" ".join(sheets).count(row.label) == 1 for row in item.targets)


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


def test_direct_pdf_export_hides_paths_in_benchmark_fields_on_every_page():
    source = "From the archive “/tmp/private-series/raw.csv”"
    benchmark = Benchmark(
        "Study (/tmp/private-series)",
        r"From \\private-series\share",
        34,
        34,
        source,
        tuple(BenchmarkTarget(f"Item {i} = /tmp/private-series/{i}", 1, 1) for i in range(34)),
    )
    text = " ".join(_pages(sample_report(), (benchmark,)))
    assert "private-series" not in text and "[redacted]" in text
    assert text.count("Reference target") > 1 and benchmark.source == source


def test_multilingual_title_and_reference_text_survive_pdf_rendering():
    title = "研究報告"
    custom = Benchmark("日本語", "測定", 1, 3, "標本 & <data>", (BenchmarkTarget("比較", 1, 3),))
    report = replace(sample_report(), disease=title)
    pages = _pages(report, (custom,))
    assert all(title in page for page in pages)
    assert all(word in pages[1] for word in ("日本語", "測定", "標本", "& <data>", "比較"))
    assert not any("\u25a0" in page or "\ufffd" in page for page in pages)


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


def test_run_cards_link_to_their_own_metrics_and_preserve_each_record_once():
    runs = []
    for i in range(2):
        readings = (
            ScreenReading("Run", "First method", "untested", ("blocker = unavailable_input",)),
            ScreenReading("Sample 1", "Second method", "recorded", (f"value = {i}.45 mg/L",)),
            ScreenReading("Run", "Third method", "skipped", ("No local result",)),
        )
        runs.append(replace(sample_report().runs[0], readings=readings, screen_call="untested"))
    pdf = pytest.importorskip("pypdf").PdfReader(
        BytesIO(render_generation_report_pdf(GenerationReport("Test", tuple(runs)), ()))
    )
    pages = [" ".join(page.extract_text().split()) for page in pdf.pages]
    summary = next(i for i, page in enumerate(pages) if "Screening by run" in page)
    assert "Screen coverage" in pages[summary] and "Vote distribution" in pages[summary]
    assert "Unavailable input" in pages[summary]
    links = _content_links(pdf.pages[summary])
    assert len(links) == 2
    for i, note in enumerate(links):
        dest = note["/Dest"][0].get_object()
        page = pages[pdf.get_page_number(dest)]
        assert "Records by status" in page and "3 1 1 1 Saved records" in page
        assert f"value = {i}.45 mg/L" in page
        assert f"Back to run 0{i + 1}" in page
        assert _content_destinations(pdf, dest)[0] == summary


def test_saved_skips_reach_run_card_and_chart_counts_equivalent_statuses_once():
    from rfproteina.disease.generation_screen_results import screen_readings

    screen = {
        "call": "untested",
        "samples": [],
        "method_selection": {"selected": ["demo"], "skipped": {"demo": "missing_input"}},
    }
    readings = (
        *screen_readings(screen, None),
        ScreenReading("Run", "First", "not_evaluated"),
        ScreenReading("Run", "Second", "Not evaluated"),
        ScreenReading("Run", "Third", "NOT__EVALUATED"),
        ScreenReading("Run", "Other", "untested", ("input_blocker = data_missing",)),
    )
    run = replace(sample_report().runs[0], readings=readings, methods=("demo",))
    _, summary, metrics = _pages(GenerationReport("Mixed records", (run,)), ())
    assert "Missing input / Demo (skipped)" in summary
    assert "Data missing / Other" in summary
    chart, table = metrics.split("Measurements and notes")
    assert "6 0 2 1 Saved records" in chart
    assert chart.count("Not evaluated") == 1 and "Not evaluated 3" in chart
    assert "Skipped missing input" in table
    assert all(name in table for name in ("First", "Second", "Third"))


@pytest.mark.parametrize("review_layout", [True, False])
def test_oversized_metrics_summary_keeps_run_links_before_the_first_measurement(review_layout):
    readings = tuple(
        ScreenReading(
            "Run",
            f"Record-{i:02}",
            "w" * 90 + str(i),
            tuple(f"Detail-{i}-{j} = " + "long field " * 15 for j in range(8)) if not i else (),
        )
        for i in range(8)
    )
    report = GenerationReport("Summary", (replace(sample_report().runs[0], readings=readings),))
    pdf = pytest.importorskip("pypdf").PdfReader(
        BytesIO(render_generation_report_pdf(report, (), review_layout=review_layout))
    )
    pages = [" ".join(page.extract_text().split()) for page in pdf.pages]
    assert "Records by status" in pages[2] and "Screen or method" not in pages[2]
    assert "Screen or method" in pages[3] and "Record-00" in pages[3]
    assert _content_destinations(pdf, pdf.pages[1])[0] == 2
    for page, text in zip(list(pdf.pages)[2:], pages[2:], strict=True):
        assert "Run 01" in text and "P00001" in text and "Back to run 01" in text
        assert _content_destinations(pdf, page) == [1, 0]
    assert all(" ".join(pages).count(f"Record-{i:02}") == 1 for i in range(8))


def test_long_measurements_repeat_their_identity_and_keep_units_and_literal_text():
    readings = (
        ScreenReading(
            "Sample 1",
            "A & B <saved>",
            "recorded",
            ("unit = test_unit", "value = 0.001 mg/L", "note = " + "quality " * 1400 + "lastword"),
        ),
        ScreenReading("Sample 2", "New method", "reported", tuple(f"atom_counts / Item{i} = {i}" for i in range(9))),
    )
    run = replace(sample_report().runs[0], readings=readings)
    pages = _pages(GenerationReport("Long report", (run,)), ())[2:]
    assert len(pages) > 2
    assert all("A & B <saved>" in page and "Sample 1" in page for page in pages if "quality" in page)
    text = " ".join(pages)
    assert text.count("quality") == 1400 and text.count("lastword") == 1
    assert "unit = test_unit" in text and "value = 0.001 mg/L" in text
    assert all(text.count(f"Item{i} = {i}") == 1 for i in range(9))


def test_guide_page_numbers_links_and_repeated_run_headers_follow_actual_layout():
    run = replace(
        sample_report().runs[0],
        readings=(ScreenReading("Run", "One reading", "recorded"),),
        notes=tuple(f"Note {i:03}" for i in range(80)),
    )
    pdf = pytest.importorskip("pypdf").PdfReader(
        BytesIO(render_generation_report_pdf(GenerationReport("Many notes", (run,)), (), review_layout=True))
    )
    pages = [" ".join(page.extract_text().split()) for page in pdf.pages]
    assert "Benchmarks" not in pages[0] and "Structures" not in pages[0]
    assert "Run summaries Page 02" in pages[0] and f"Measurements Page {len(pages):02}" in pages[0]
    assert "Screening by run" in pages[1] and "Readable designs" in pages[1]
    assert "Note 079" in pages[-2] and len(pages) > 4

    assert _content_destinations(pdf, pdf.pages[0]) == [1, len(pages) - 1, 1]
    assert _content_destinations(pdf, pdf.pages[-1])[0] == 1
    assert all(_content_destinations(pdf, page) == [len(pages) - 1] for page in pdf.pages[1:-1])


@pytest.mark.parametrize("review_layout", [True, False], ids=["review", "classic"])
@pytest.mark.parametrize("case", ["overview", "runs", "hotspots", "full"])
def test_footer_markers_match_visible_sections_on_every_page(case, review_layout):
    from rfproteina.disease.generation_report_structures import StructurePanel

    run = sample_report().runs[0]
    sections = ["Generation and per-target results"]
    if case == "full":
        sections.extend(["Benchmark comparison", "Illustrated designs"])
        run = replace(
            run,
            structures=(StructurePanel("Sample 1", (), (), (), (), False),),
            notes=tuple(f"Note {i}" for i in range(65)),
        )
    if case in {"hotspots", "full"}:
        sections.append("Hotspot contact and screening success")
        readings = tuple(ScreenReading("Sample 1", f"Item {i}", "recorded") for i in range(45))
        run = replace(run, hotspot_conditioned=False, readings=readings)
    if case != "overview":
        sections.append("Screening by run")
    if run.readings:
        sections.append("Additional screening metrics")
    report = GenerationReport("Footer navigation", () if case == "overview" else (run,))
    benchmarks = DEFAULT_BENCHMARKS if case == "full" else ()
    payload = render_generation_report_pdf(report, benchmarks, review_layout=review_layout)
    pdf = pytest.importorskip("pypdf").PdfReader(BytesIO(payload))
    pages = [page.extract_text() for page in pdf.pages]
    assert [entry.title for entry in pdf.outline] == sections
    starts = [pdf.get_destination_page_number(entry) for entry in pdf.outline]
    assert starts == [next(i for i, text in enumerate(pages) if title.upper() in text) for title in sections]
    if case == "full":
        assert starts[-1] - starts[-2] > 1 and len(pages) - starts[-1] > 1
    for page in pdf.pages:
        links = [item.get_object() for item in page.get("/Annots", ())]
        markers = [link for link in links if link["/Rect"][3] < 48]
        bars = [args[0] for args, op in page.get_contents().operations if op == b"re" and args[1:] == [36, 13, 3]]
        if not review_layout:
            assert not markers and not bars
            continue
        assert bars == [374 + 16 * i for i in range(len(sections))]
        assert len(markers) == len(sections)
        assert links[-len(sections) :] == markers
        previous_right = 0
        for i, (link, title, start) in enumerate(zip(markers, sections, starts, strict=True)):
            assert link["/Subtype"] == "/Link" and link["/Contents"] == title
            assert pdf.get_page_number(link["/Dest"][0].get_object()) == start
            left, bottom, right, top = link["/Rect"]
            x = bars[i]
            assert previous_right <= left <= x and right >= x + 13
            assert 0 <= bottom <= 36 and 39 <= top < 48
            previous_right = right


def test_measurement_pagination_uses_printable_space_across_buffer_boundaries():
    records = tuple(ScreenReading("Run", f"Item-{i:03}", "reported", ("Count = 1",)) for i in range(130))
    run = replace(sample_report().runs[0], readings=records)
    pages = _pages(GenerationReport("Continuous table", (run,)), ())[2:]
    assert all("Screen or method" in p and "Run 01" in p for p in pages)
    assert "Item-127" in pages[-1] and "Item-129" in pages[-1]
    assert len({p.count("Item-") for p in pages[1:-1]}) == 1
    assert [word for p in pages for word in p.split() if word.startswith("Item-")] == [r.method for r in records]


def test_no_runs_or_optional_sections_leaves_no_dangling_guide_or_zero_result():
    (page,) = _pages(GenerationReport("Empty report", ()), ())
    assert "No generation runs were supplied" in page and "Output counts are unavailable" in page
    assert "Run summaries" not in page and "Select a run" not in page
    assert "0 / 0" not in page


def test_reference_plot_and_caption_use_each_series_own_counts():
    benchmarks = (
        Benchmark("First", "A", 1, 4, "Source A", (BenchmarkTarget("One", 1, 4),)),
        Benchmark("Second", "B", 3, 4, "Source B", (BenchmarkTarget("Two", 3, 4),)),
    )
    text = " ".join(_pages(sample_report(), benchmarks, review_layout=True))
    assert "overall rate for this series (25.0%)" in text and "overall rate for this series (75.0%)" in text
    assert text.count("0% 25% 50% 75% 100%") == 2
    assert "One 1 4 25.0%" in text and "Two 3 4 75.0%" in text


@pytest.mark.parametrize("review_layout", [False, True])
def test_sample_links_stay_in_their_run_and_require_unique_illustrations(review_layout):
    from rfproteina.disease.generation_report_structures import StructurePanel

    image = StructurePanel("Sample 1", (), (), (), (), False)
    runs = []
    for panels in ((image,), (image,), (image, image), (replace(image, label="Design 1"),)):
        rows = tuple(ScreenReading(scope, "Example", "recorded") for scope in ("Sample 1", "Sample 2", "Run"))
        runs.append(replace(sample_report().runs[0], structures=panels, readings=rows))
    pdf = pytest.importorskip("pypdf").PdfReader(
        BytesIO(
            render_generation_report_pdf(
                GenerationReport("Cross references", tuple(runs)), (), review_layout=review_layout
            )
        )
    )
    pages = [" ".join(page.extract_text().split()) for page in pdf.pages]
    details = [i for i, page in enumerate(pages) if "Records by status" in page]
    assert len(details) == 4
    for run_id, index in enumerate(details, 1):
        targets = _content_destinations(pdf, pdf.pages[index])
        if not review_layout:
            # The classic masthead links to the overview at page end, after the sample links.
            assert targets[-1] == 0
            targets.insert(1, targets.pop())
        assert "SCREENING BY RUN" in pages[targets[0]] and targets[1] == 0
        if run_id <= 2:
            assert len(targets) == 3 and f"Run {run_id:02} / Sample 1" in pages[targets[2]]
            assert _content_destinations(pdf, pdf.pages[targets[2]])[-1] == index
        else:
            assert len(targets) == 2


@pytest.mark.parametrize("classic", [False, True])
def test_both_historical_percent_charts_in_default_and_classic_layouts(classic):
    run = replace(sample_report().runs[0], hotspot_conditioned=False)
    report = GenerationReport("Classic", (run, replace(run, hotspot_conditioned=True)))
    options = {"review_layout": False} if classic else {}
    payload = render_generation_report_pdf(report, DEFAULT_BENCHMARKS, **options)
    pdf = pytest.importorskip("pypdf").PdfReader(BytesIO(payload))
    overview, benchmarks, hotspots, summary = [" ".join(p.extract_text().split()) for p in pdf.pages]
    if classic:
        assert "PROJECT H.U.M.A.N High Utility Molecular Affinity Nexus Classic" in overview
        assert "SCREENED / READABLE" not in overview and "Run summaries Page" not in overview
        assert "Share passing (0 to 100%)" in benchmarks and "REFERENCE SERIES" not in benchmarks
    else:
        assert "SCREENED / READABLE" in overview and "REFERENCE SERIES" in benchmarks
        assert "Benchmarks Page 02 Hotspots Page 03 Run summaries Page 04" in overview
        assert _content_destinations(pdf, pdf.pages[0])[:3] == [1, 2, 3]
    local, historical = hotspots.split("Historical screening comparison")
    chart, contact = historical.split("PD-L1 contact on the same target construct")
    scale = "0% 25% 50% 75% 100%"
    assert local.count(scale) == (0 if classic else 1)
    for section in (chart, contact):
        assert section.count(scale) == 1
        assert "Upper bar Unconditioned" in section and "Lower bar Hotspot-conditioned" in section
    assert "5/31 (16.1%)" in chart and "23/70 (32.9%)" in chart
    assert "9/31 (29.0%) 70/70 (100.0%)" in contact
    assert "22/31 (71.0%) 65/70 (92.9%)" in contact
    assert "9/31 (29.0%) 65/70 (92.9%)" in contact
    assert "2/31 (6.5%) 23/70 (32.9%)" in contact
    assert "Vote distribution" in summary and "Screen coverage" in summary


def test_existing_run_exports_default_to_clickable_sections_and_allow_classic_layout(tmp_path):
    from rfproteina.disease.generation_report import main

    source = tmp_path / "saved"
    (source / "inference_samples").mkdir(parents=True)
    for flag in ([], ["--review-layout"], ["--classic-layout"]):
        output = tmp_path / ((flag[0] if flag else "default") + ".pdf")
        assert main([str(source), "--output", str(output), *flag]) == 0
        reader = pytest.importorskip("pypdf").PdfReader(output)
        review = flag != ["--classic-layout"]
        assert ("SCREENED / READABLE" in reader.pages[0].extract_text()) is review
        assert ("REFERENCE SERIES" in reader.pages[1].extract_text()) is review
        assert ("Run summaries" in reader.pages[0].extract_text()) is review
