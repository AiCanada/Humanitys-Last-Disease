"""The same editable report travels from the first panel to the completed run."""

import json
from io import BytesIO

import pytest
from pypdf import PdfReader

from rfproteina.disease import cli, ui
from rfproteina.disease.generation_benchmarks import DEFAULT_BENCHMARKS, benchmark_json, validated_benchmarks
from rfproteina.disease.generation_report_controls import ReportForm
from rfproteina.disease.logs import redact_fields
from rfproteina.disease.longevity import LONGEVITY_SEARCH_ACTION
from tests.test_disease_binder import _design_runner, _run_cure, _run_panel
from tests.test_disease_longevity_search import _get, _results_by_accession


def _form(passed="3"):
    return {
        "generation_pdf": ["yes"],
        "report_editor": ["yes"],
        "benchmark_name": ["Independent comparison"],
        "benchmark_method": ["Recorded votes"],
        "benchmark_passed": [passed],
        "benchmark_total": ["10"],
        "benchmark_source": ["https://example.org/study"],
        "benchmark_targets": [""],
    }


def _text(payload):
    reader = PdfReader(BytesIO(payload))
    return "\n".join(page.extract_text() for page in reader.pages)


def test_both_pages_offer_the_report_and_keep_an_editable_reference(monkeypatch):
    monkeypatch.setattr(ui, "load_model_choices", lambda: {})
    for page in (ui.render_options(ui.OptionForm()), ui.render_inference(1)):
        assert page.count("Create and Export PDF report of generation") == 1
        assert 'name="generation_pdf" value="yes">' in page
        assert "Add benchmark" in page and "Remove benchmark" in page
        assert 'name="benchmark_passed" maxlength="9" value="59"' in page
        assert "PD-L1 (CD274) | 25 | 70" in page
    default = ReportForm.initial(True)
    assert default.benchmarks() == DEFAULT_BENCHMARKS
    assert validated_benchmarks(json.loads(benchmark_json(DEFAULT_BENCHMARKS))) == DEFAULT_BENCHMARKS
    first = ui.form_from_fields({**_form(), "disease": ["Example"]})
    args = cli.build_parser().parse_args(ui.to_argv(first))
    restored = ui._form_from_namespace(args)
    assert restored.generation_report == first.generation_report
    assert restored.generation_report.benchmarks()[0].passed == 3
    assert "Independent comparison" in ui.render_inference(1, generation_report=restored.generation_report)
    assert ui.draft_from_fields(_form("bad")).generation_report.rows[0][2] == "bad"


@pytest.mark.parametrize(("language", "enabled"), [("en", True), ("fr-CA", True), ("fr-CA", False)])
def test_report_language_round_trips_through_form_and_argv(language, enabled):
    fields = _form()
    if language == "fr-CA":
        fields["report_language"] = [language]
    if not enabled:
        del fields["generation_pdf"]

    form = ui.form_from_fields(fields)
    report = form.generation_report
    assert report.language == language
    assert report.enabled is enabled
    assert report.rows == ReportForm.initial().posted(_form()).rows
    for embedded in (False, True):
        markup = report.html(embedded=embedded)
        assert markup.count('name="report_language" value="fr-CA"') == (1 if language == "fr-CA" else 0)

    argv = ui.to_argv(form)
    assert argv.count("--report-language") == (1 if language == "fr-CA" else 0)
    args = cli.build_parser().parse_args(argv)
    assert args.report_language == language
    assert ui._form_from_namespace(args).generation_report == report


def test_report_language_retains_selection_until_explicitly_changed():
    default = ReportForm.initial()
    assert default.language == "en"
    french = default.posted({**_form(), "report_language": ["fr-CA"]})
    assert french.language == "fr-CA"
    assert french.posted(_form()) == french
    for invalid in (["fr"], ["fr-CA", "en"]):
        assert french.posted({**_form(), "report_language": invalid}) == french
    assert french.posted({**_form(), "report_language": ["en"]}) == default.posted(_form())


def test_saved_report_language_is_local_to_each_cli_export(tmp_path):
    run = tmp_path / "empty-run"
    run.mkdir()
    manifest = run / "generation.json"
    manifest.write_text("{}", encoding="utf-8")
    args = ["generation-report", str(run), "--report-benchmarks-json", "[]"]
    french = tmp_path / "fr.pdf"
    english = tmp_path / "en.pdf"

    assert cli.main([*args, "--output", str(french), "--report-language", "fr-CA"]) == 0
    assert cli.main([*args, "--output", str(english)]) == 0
    assert PdfReader(french).metadata.subject == "Exécutions de génération enregistrées"
    assert "Criblage par exécution" in _text(french.read_bytes())
    assert PdfReader(english).metadata.subject == "Saved generation runs"
    assert "Screening by run" in _text(english.read_bytes())
    assert manifest.read_text(encoding="utf-8") == "{}"


def test_confirmation_can_enable_disable_and_fix_a_report(tmp_path, monkeypatch):
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    pages = []

    def submit(html):
        pages.append(html)
        return {"accept": ["count"], "generations_per_structure": ["2"], **_form("15" if len(pages) == 1 else "4")}

    panel = ui.OptionPanel(submit)
    assert panel.confirm_inference(1)[0]
    assert len(pages) == 2
    assert 'role="alert"' in pages[-1] and 'value="15"' in pages[-1]
    assert panel.generation_report.enabled and panel.generation_report.benchmarks()[0].passed == 4
    disabled = ui.OptionPanel(lambda html: {"accept": ["yes"], "report_editor": ["yes"]})
    disabled.generation_report = panel.generation_report
    assert disabled.confirm_inference(1)[0] and not disabled.generation_report.enabled
    no_comparison = ReportForm.initial().posted({"generation_pdf": ["yes"], "report_editor": ["yes"]})
    assert no_comparison.enabled and no_comparison.benchmarks() == ()


def test_multiple_benchmarks_preserve_methods_and_reject_invalid_rows():
    fields = _form()
    assert "Independent comparison" not in str(redact_fields(fields))
    assert "example.org" not in str(redact_fields(fields))
    for key in tuple(fields):
        if key.startswith("benchmark_"):
            fields[key].append(fields[key][0])
    fields["benchmark_name"][1] = "Other series"
    fields["benchmark_method"][1] = "Other method"
    fields["benchmark_targets"][1] = "A | 2 | 5\nB | 1 | 5"
    first, second = ui.form_from_fields(fields).generation_report.benchmarks()
    assert first.method == "Recorded votes" and second.method == "Other method"
    assert len(second.targets) == 2
    fields["benchmark_passed"][1] = "4"
    with pytest.raises(ValueError, match="add up"):
        ui.form_from_fields(fields)
    for value in ("-1", "NaN", "4.5", "11", ""):
        with pytest.raises(ValueError):
            ui.form_from_fields(_form(value))
    with pytest.raises(ValueError):
        ui.form_from_fields({**_form(), "benchmark_source": ["/private/study"]})
    assert "&lt;img" in ui.draft_from_fields({**_form(), "benchmark_name": ["<img>"]}).generation_report.html()


@pytest.mark.parametrize(
    "source",
    [
        "Local copy: /tmp/demo/report.pdf",
        "Reference (/Volumes/Private/summary.csv)",
        'Archive "/private/library/item.json"',
        r"Archive \\server\share\summary.csv",
        "Report //server/share/summary.csv",
        "File=../reports/draft.pdf",
        "See https://example.org and /tmp/local.json",
    ],
)
def test_benchmarks_reject_local_paths_inside_citations(source):
    with pytest.raises(ValueError, match="local paths"):
        ReportForm.initial().posted({**_form(), "benchmark_source": [source]}).benchmarks()


def test_benchmark_web_references_and_slash_separators_are_preserved():
    source = "Study A / B, https://example.org/results/2026?article=/public/123 (A/B cohort)"
    (entry,) = ReportForm.initial().posted({**_form(), "benchmark_source": [source]}).benchmarks()
    assert entry.source == source


def test_export_keeps_damaged_study_titles_and_non_bmp_characters_searchable(tmp_path):
    from rfproteina.disease.generation_report import export_report
    from rfproteina.disease.generation_report_data import RunInput

    saved = {"disease_name": "Trial \ud800\x00\U0001f4c8"}
    (tmp_path / "generation.json").write_text(json.dumps(saved), encoding="utf-8")
    references = ReportForm.initial().posted({**_form(), "benchmark_name": ["Series \U0001d465"]}).benchmarks()
    output, payload = export_report(None, [RunInput(tmp_path)], tmp_path, references)
    assert output.read_bytes() == payload
    pdf = PdfReader(BytesIO(payload))
    study = "Trial [U+D800][U+0000][U+1F4C8]"
    assert pdf.metadata.subject == study and pdf.metadata.title.startswith(study)
    assert study in pdf.pages[0].extract_text()
    assert study in pdf.pages[1].extract_text() and "Series [U+1D465]" in pdf.pages[1].extract_text()


def test_editor_keeps_all_comparisons_and_all_target_rows():
    columns = _form()
    for key, values in columns.items():
        if key.startswith("benchmark_"):
            values *= 24
    columns["benchmark_name"] = [f"Panel {i}" for i in range(24)]
    columns["benchmark_total"][-1] = "102"
    columns["benchmark_passed"][-1] = "102"
    columns["benchmark_targets"][-1] = "\n".join(f"Target {i} | 1 | 1" for i in range(102))
    references = ReportForm.initial().posted(columns).benchmarks()
    assert len(references) == 24
    assert references[-1].targets[-1].label == "Target 101"


@pytest.fixture
def attachments(monkeypatch):
    attachments = []
    monkeypatch.setattr(
        ui.OptionPanel, "note_generation_report", lambda self, name, data: attachments.append((name, data))
    )
    return attachments


def test_pdf_matches_saved_bytes_and_reexports_without_running_models(tmp_path, monkeypatch, capsys, attachments):
    reference_file = tmp_path / "benchmarks.json"
    reference_file.write_text(benchmark_json(ui.form_from_fields(_form()).generation_report.benchmarks()))
    code, out_dir, _, stdout, stderr = _run_cure(
        tmp_path,
        monkeypatch,
        capsys,
        ["--all", "--confirm-inference", "--run", "--generation-pdf", "--report-benchmarks", str(reference_file)],
        runner=_design_runner,
    )
    assert code == 0, stderr
    assert "Saved generation report" in stdout and len(attachments) == 1
    name, data = attachments[0]
    assert (out_dir / "generation-reports" / name).read_bytes() == data
    text = _text(data)
    assert "Independent comparison" in text and "30.0%" in text
    assert "Asthma" in text
    assert "1ABC" in text and "P35225" in text
    saved = tmp_path / "re-export.pdf"
    args = ["generation-report", str(out_dir / "protein_1ABC_1"), "--output", str(saved)]
    assert cli.main(args) == 0
    existing = saved.read_bytes()
    assert "Asthma" in _text(existing)
    assert "16.9%" in _text(existing) and "Independent comparison" not in _text(existing)
    assert cli.main(args) == 2
    assert saved.read_bytes() == existing
    assert cli.main(["generation-report", str(out_dir), "--output", str(tmp_path / "empty.pdf")]) == 2
    assert not (tmp_path / "empty.pdf").exists()


def test_longevity_search_exports_the_confirmed_target_and_benchmark(tmp_path, monkeypatch, capsys, attachments):
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    out = tmp_path / "longevity"
    steps = []

    def exchange(page):
        form = page.partition("</form>")[0]
        if 'name="binder_kind"' in form:
            steps.append("landing")
            assert 'name="generation_pdf" value="yes">' in form
            return {"__action": [LONGEVITY_SEARCH_ACTION], "out_dir": [str(out)], **_form()}
        if 'name="pick"' in form:
            steps.append("picker")
            assert "5H64 entity 1 MTOR (P42345)" in form
            return {"pick": ["1"]}
        steps.append("confirmation")
        assert 'name="generation_pdf" value="yes" checked>' in form
        assert "Independent comparison" in form and 'name="benchmark_passed" maxlength="9" value="3"' in form
        return {"accept": ["count"], "generations_per_structure": ["1"], **_form("4")}

    code = _run_panel(
        monkeypatch,
        exchange,
        post=_results_by_accession({"P42345": ["5H64_1"]}),
        get=_get,
        read_json=lambda _: {},
        fetch=lambda _: b"data_source\n",
        runner=_design_runner,
    )
    captured = capsys.readouterr()
    assert code == 0, captured.err
    assert steps == ["landing", "picker", "confirmation"]
    [(name, data)] = attachments
    assert (out / "generation-reports" / name).read_bytes() == data
    text = _text(data)
    assert "Longevity and age-reversal research" in text
    assert "5H64" in text and "P42345" in text
    assert "Independent comparison" in text and "40.0%" in text


def test_no_pdf_for_an_unstarted_or_unrequested_run(tmp_path, monkeypatch, capsys):
    for i, flags in enumerate((["--generation-pdf"], ["--run"])):
        code, out, *_ = _run_cure(
            tmp_path,
            monkeypatch,
            capsys,
            ["--all", "--confirm-inference", *flags],
            out_dir=tmp_path / f"case-{i}",
            runner=_design_runner,
        )
        assert code == 0 and not (out / "generation-reports").exists()
