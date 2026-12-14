"""Opt-in PDF export after re-screening existing runs."""

import json

from pypdf import PdfReader

from rfproteina.disease import cli, generation_report, generation_report_pdf
from rfproteina.disease.generation_report_data import RunInput, build_generation_report


def _run(folder):
    samples = folder / "inference_samples"
    samples.mkdir(parents=True)
    (samples / "one_generated.cif").write_text("data_fixture\n", encoding="utf-8")
    record = {"disease_name": "Example study", "target_id": folder.name}
    (folder / "generation.json").write_text(json.dumps(record), encoding="utf-8")
    return folder


def _save_screen(folder, method, count):
    record = {
        "call": "untested",
        "requested_designs": count,
        "samples": [{"example_id": "one"}],
        "method_selection": {"selected": [method]},
    }
    (folder / "screen.json").write_text(json.dumps(record), encoding="utf-8")


def _screen(root, *flags):
    return cli.main(["--screen", str(root), "--log-file", str(root / "screen.log"), *flags])


def test_report_titles_preserve_safe_comparisons_and_exclude_paths_and_redactions():
    for title in ("Trial A / Trial B", "A/B comparison", "Study ABC1/ABC2"):
        assert build_generation_report(title, ()).disease == title
    for title in ("Study /tmp/private", "A/B/OUTPUT", "A/B.pdf", "../private", r"folder\private", "[redacted]"):
        assert build_generation_report(title, ()).disease == "Local study"


def test_report_preserves_saved_comparison_title_and_reads_screen_with_utf8_bom(tmp_path):
    directory = _run(tmp_path / "saved")
    title = "Trial A / Trial B"
    (directory / "generation.json").write_text(json.dumps({"disease_name": title}), encoding="utf-8-sig")
    _save_screen(directory, "saved_method", 1)
    screen = directory / "screen.json"
    screen.write_text(screen.read_text(encoding="utf-8"), encoding="utf-8-sig")
    report = build_generation_report(None, [RunInput(directory)])
    assert report.disease == title
    (run,) = report.runs
    assert run.screened == 1 and run.methods == ("saved_method",) and run.screen_call == "untested"


def test_screen_exports_once_with_confirmed_title_and_only_current_results(tmp_path, monkeypatch, capsys):
    for name in ("completed", "failed", "skipped"):
        _save_screen(_run(tmp_path / name), "old_method", 999)
    reference = {"name": "Local reference", "method": "Test panel", "passed": 2, "total": 5, "source": "Study"}
    path = tmp_path / "benchmarks.json"
    path.write_text(json.dumps([reference]), encoding="utf-8")
    seen = []

    def screen_one(folder, *args, **kwargs):
        seen.append(folder.name)
        if folder.name == "failed":
            raise OSError("Screen failed")
        if folder.name == "skipped":
            return False
        _save_screen(folder, "new_method", 1)
        return True

    reports = []
    render = generation_report_pdf.render_generation_report_pdf

    def capture(report, benchmarks):
        reports.append(report)
        return render(report, benchmarks)

    monkeypatch.setattr(cli, "_screen_one", screen_one)
    monkeypatch.setattr(generation_report_pdf, "render_generation_report_pdf", capture)
    assert _screen(tmp_path, "--generation-pdf", "--report-benchmarks", str(path)) == 1
    assert sorted(seen) == ["completed", "failed", "skipped"]
    assert "Screened 1 of 3 run(s), skipped 2." in capsys.readouterr().out
    (report,) = reports
    runs = {run.target: run for run in report.runs}
    assert runs["completed"].screened == 1 and runs["completed"].methods == ("new_method",)
    for outcome in ("failed", "skipped"):
        run = runs[outcome]
        assert run.status == "unknown" and run.generated == 1
        assert run.screened == 0 and not run.methods and run.refolds is None
        assert run.planned is None and run.missing is None
        assert any(f"Screening {outcome}" in note for note in run.notes)
    (pdf,) = (tmp_path / "generation-reports").glob("*.pdf")
    text = " ".join(page.extract_text() for page in PdfReader(pdf).pages)
    assert "Example study" in text and "Local reference" in text
    assert "old_method" not in text and "999" not in text


def test_partial_screen_labels_the_report_and_keeps_failure_exit(tmp_path, monkeypatch, capsys):
    found = _run(tmp_path / "found")

    def truncated(*args, **kwargs):
        raise cli.ScreenWalkTruncatedError([found], 10)

    monkeypatch.setattr(cli, "generation_directories", truncated)
    monkeypatch.setattr(cli, "_screen_one", lambda *args, **kwargs: True)
    assert _screen(tmp_path, "--generation-pdf") == 1
    assert "may be unscreened" in capsys.readouterr().out
    (pdf,) = (tmp_path / "generation-reports").glob("*.pdf")
    assert "Partial directory scan" in PdfReader(pdf).pages[0].extract_text()


def test_empty_or_unrequested_screen_skips_export_and_export_errors_are_reported(tmp_path, monkeypatch, capsys):
    calls = []

    def fail(*args, **kwargs):
        calls.append("export")
        raise OSError("No space left")

    monkeypatch.setattr(generation_report, "export_report", fail)
    monkeypatch.setattr(cli, "_screen_one", lambda *args, **kwargs: True)
    assert _screen(tmp_path, "--generation-pdf") == 0
    _run(tmp_path)
    assert _screen(tmp_path) == 0
    assert not calls
    assert _screen(tmp_path, "--generation-pdf") == 1
    assert calls == ["export"] and "No space left" in capsys.readouterr().err
    assert not (tmp_path / "generation-reports").exists()
