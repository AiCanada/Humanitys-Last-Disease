"""Retired MetFrag must refuse new work while validating older results."""

from pathlib import Path
from runpy import run_path

import pytest

from rfproteina.disease import metfrag, metfrag_runtime


@pytest.fixture
def historical_record():
    return {
        "method": metfrag.METHOD,
        "endpoint": metfrag.ENDPOINT,
        "release": metfrag_runtime.RELEASE,
        "jar_sha256": metfrag_runtime.JAR_SHA256,
        "adduct": metfrag.ADDUCT,
        "status": "complete",
        "spectrum_sha256": "a" * 64,
        "scope": "candidate_table",
        "input_peak_count": 3,
        "precursor_mz": 200.0,
        "precursor_ppm": 10.0,
        "fragment_ppm": 20.0,
        "fragment_da": 0.0,
        "spectrum_file": "private-file.tsv",
        "candidates": [{
            "candidate_id": "historical-candidate",
            "candidate_sha256": "b" * 64,
            "neutral_monoisotopic_mass_da": 198.992723533379,
            "precursor_mass_error_ppm": 0.0,
            "status": "scored",
            "fragmenter_score": 2.0,
            "explained_peaks": 1,
            "used_peaks": 3,
            "smiles": "private-structure",
        }],
    }


def test_metfrag_returns_untested_without_reading_inputs(tmp_path, monkeypatch):
    def unexpected_open(*args, **kwargs):
        raise AssertionError("retired MetFrag must not read inputs or verify a JAR")

    monkeypatch.setattr(Path, "open", unexpected_open)
    assert metfrag.installed() is False
    assert metfrag_runtime.installed() is False
    with pytest.raises(metfrag.MetfragError, match="^retired_no_signal$"):
        metfrag.prepare(tmp_path, "unread")
    report = metfrag.screen_run(tmp_path, "unread")
    assert report["status"] == "untested"
    assert report["blocker"] == "retired_no_signal"
    assert report["candidates"] == []
    assert metfrag.report_view(report) == report


def test_metfrag_runtime_and_installer_decline(tmp_path):
    with pytest.raises(metfrag_runtime.MetfragRuntimeError, match="^retired_no_signal$"):
        metfrag_runtime.predict(
            b"", b"", precursor_mz=0, precursor_ppm=0, fragment_ppm=0, fragment_da=0,
        )
    with pytest.raises(metfrag_runtime.MetfragRuntimeError, match="^retired_no_signal$"):
        metfrag_runtime._verified_jar()
    installer = run_path(str(Path(__file__).resolve().parents[1] / "scripts" / "install_metfrag.py"))
    with pytest.raises(installer["InstallError"], match="^retired_no_signal$"):
        installer["install"](tmp_path / "local.jar")
    with pytest.raises(SystemExit, match="retired_no_signal"):
        installer["main"]()


def test_metfrag_saved_report_preserves_validated_fields_and_redacts_raw_inputs(historical_record):
    report = metfrag.report_view(historical_record)
    assert report["status"] == "complete"
    assert "spectrum_file" not in report
    assert "smiles" not in report["candidates"][0]
    assert report["candidates"][0]["explained_peaks"] == 1
    assert report["comparison"] == {
        "tested_nominations": 1,
        "distinct_structures": 1,
        "top_scoring_structures": 1,
    }


def test_metfrag_saved_report_rejects_bad_attestation_and_inconsistent_rows(historical_record):
    assert metfrag.report_view({**historical_record, "jar_sha256": "c" * 64})["blocker"] == "metfrag_invalid_report"
    historical_record["candidates"][0]["used_peaks"] = 2
    assert metfrag.report_view(historical_record)["blocker"] == "metfrag_invalid_report"


def test_metfrag_saved_report_retains_historical_runtime_blockers(tmp_path):
    old = {**metfrag.screen_run(tmp_path), "blocker": "metfrag_runtime_unavailable"}
    assert metfrag.report_view(old) == old


def test_metfrag_saved_plain_smiles_report_retains_its_sole_run_identity(historical_record):
    row = {**historical_record["candidates"][0], "candidate_id": "run_ligand"}
    raw = {**historical_record, "scope": "run_ligand", "candidates": [row]}
    assert metfrag.report_view(raw)["candidates"][0]["candidate_id"] == "run_ligand"
    renamed = {**row, "candidate_id": "another-sample"}
    for foreign in ([renamed], [row, renamed]):
        rejected = metfrag.report_view({**raw, "candidates": foreign})
        assert rejected["blocker"] == "metfrag_invalid_report" and rejected["candidates"] == []
