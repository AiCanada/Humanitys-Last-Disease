"""Render the program's PDF from indexed archives without saving a second copy."""

import stat
from pathlib import Path

from rfproteina.disease.generation_benchmarks import DEFAULT_BENCHMARKS
from rfproteina.disease.generation_report_data import RunInput, build_generation_report
from rfproteina.disease.generation_report_locale import report_language
from rfproteina.disease.generation_report_pdf import render_generation_report_pdf
from rfproteina.disease.screen import job_file_for_directory
from rfproteina.disease.structure_view import _fixed_labels, _spec_path
from rfproteina.disease.trace import _spec_path as _trace_spec_path


def _check_run(folder: Path) -> None:
    """The caller selects an indexed folder. Every reader must stay inside that folder."""
    if folder.resolve(strict=True) != folder or not folder.is_dir():
        raise ValueError("Select an available archived run.")
    pending = [folder]
    while pending:
        for path in pending.pop().iterdir():
            mode = path.lstat().st_mode
            if stat.S_ISDIR(mode) and not path.is_junction():
                pending.append(path)
            elif not stat.S_ISREG(mode):
                raise ValueError("An archived run contains a link or a special file.")

    markers = ("generation_plan.json", "generation.json", "screen.json")
    if not (folder / "inference_samples").is_dir() and not any((folder / name).is_file() for name in markers):
        raise ValueError("The selected folder contains no saved run data.")

    # The original readers also support live jobs, where metadata and source
    # structures can live outside the output directory. Only allow archived copies.
    def require_local(path: Path | None) -> None:
        if path is not None and (not path.is_relative_to(folder) or path.resolve(strict=True) != path):
            raise ValueError("The saved report references a file outside its archive folder.")

    require_local(job_file_for_directory(folder))
    require_local(_trace_spec_path(folder))
    spec = _spec_path(folder)
    if spec is not None:
        require_local(spec)
        require_local(_fixed_labels(spec)[1])


def render_saved_pdf(
    folders: list[Path], *, title: str, review_layout: bool, benchmarks: bool, language: str = "en"
) -> bytes:
    """Use the original generation report builder and renderer on selected saved runs."""
    if not folders or len(set(folders)) != len(folders):
        raise ValueError("Select one or more distinct saved runs.")
    for folder in folders:
        _check_run(folder)
    with report_language(language):
        report = build_generation_report(title.strip() or None, (RunInput(folder) for folder in folders))
    references = DEFAULT_BENCHMARKS if benchmarks else ()
    data = render_generation_report_pdf(report, references, review_layout=review_layout, language=language)
    if not data.startswith(b"%PDF-") or not data.rstrip().endswith(b"%%EOF"):
        raise ValueError("The report renderer returned an incomplete PDF.")
    return data
