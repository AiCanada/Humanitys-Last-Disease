"""Separate distribution checks from genuine model execution."""

import importlib.util
import zipfile
from pathlib import Path

import pytest

from rfproteina.disease import local_screens, ocular_release
from rfproteina.disease.local_workers import flps


def test_ocular_audit_rejects_an_untrusted_bundle_before_parsing(tmp_path):
    pytest.importorskip("openpyxl")
    (tmp_path / "Sedykh_Ocutox_SuppInfo.xlsx").write_text("precomputed")
    with pytest.raises(ValueError, match="Invalid NIEHS"):
        ocular_release.audit(tmp_path)


def test_archived_ocular_comparisons_cannot_enable_inference():
    provider = local_screens.BY_KEY["ocular_toxicity_qsar"]
    root = provider.root / "source"
    if not root.exists() or not importlib.util.find_spec("openpyxl"):
        pytest.skip("The optional NIEHS audit files and workbook reader are required.")
    report = ocular_release.audit(root)
    assert report["model_descriptors"] == 813 and report["external_only_column"] == "MW"
    assert report["model_files"] == 96 and report["svm_identity_mismatches"] == 24
    assert report["missing_extra_trees_results"] == report["additional_dv_results"] == 24
    assert report["external_records"] == 673 and report["distinct_structures"] == 670
    assert report["matching_reference_fields"] == 8076 and report["excluded_records"] == 249
    assert report["applicability"] == {"YES": 661, "NO": 12} and report["component_overlap"] == 148
    assert report["table_6"]["metrics_checked"] == 72
    difference, = report["table_6"]["differences"]
    assert difference["endpoint"] == "EPA_IRR_HI_MIX" and difference["metric"] == "balanced_accuracy"
    assert difference["calculated_percent"] == 67 and difference["published_percent"] == 68
    assert difference["from_rounded_components_percent"] == 68
    assert report["table_6"]["balanced_accuracy_matches_using_displayed_components"] == 12
    assert report["table_6"]["borderline_exclusions_by_method"]["EPA_IRR_HI_MIX"] == 84
    assert not provider.installed()


def test_complete_dna_reference_contains_the_entire_github_prefix(monkeypatch):
    root = local_screens.BY_KEY["flps"].root
    if not (root / "fLPS2examples.tar.gz").is_file():
        pytest.skip("The optional McGill reference archive is unavailable.")
    monkeypatch.chdir(root)
    with zipfile.ZipFile(Path("source/fLPS2examples.zip")) as source:
        name, = [key for key in source.namelist() if key.startswith("fLPS2examples/output/human.promoters.")]
        complete = flps.full_reference(source, name)
        assert complete.startswith(source.read(name))
        assert len(complete.splitlines()) == 126201


def test_unpinned_dna_reference_is_rejected(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("fLPS2examples.tar.gz").write_bytes(b"partial archive")
    key = "fLPS2examples/output/human.promoters.example"
    with zipfile.ZipFile("examples.zip", "w") as archive:
        archive.writestr(key, b"incomplete")
    with zipfile.ZipFile("examples.zip") as archive, pytest.raises(ValueError, match="McGill"):
        flps.full_reference(archive, key)


def test_flps_requires_every_file_and_every_annotation():
    from scripts.verify_local_screen import FLPS_LINES, matches_flps_release

    checks = {name: {"expected": n, "observed": n} for name, n in FLPS_LINES.items()}
    assert len(checks) == 5 and matches_flps_release(checks)
    checks["YEAST.9490"]["first_difference"] = 2792
    assert not matches_flps_release(checks)
    del checks["YEAST.9490"]
    assert not matches_flps_release(checks)
