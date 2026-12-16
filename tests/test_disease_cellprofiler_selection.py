"""Archived image comparisons remain readable after retirement from all selection paths."""

import json

import pytest

from rfproteina.disease import cellprofiler_runtime, cellprofiler_stain, mcp_api, screen, screen_panel, screen_selection
from rfproteina.disease.validation_checks import candidate_validation_plan
from scripts import screen_extras


@pytest.fixture
def prepared(tmp_path, monkeypatch):
    image = pytest.importorskip("PIL.Image")
    run = tmp_path / "run"
    structures = run / "inference_samples"
    structures.mkdir(parents=True)
    for name in ("candidate_a", "candidate_b"):
        (structures / f"{name}_generated.cif").write_text("data_example\n")
    (run / "generation.json").write_text('{"binder_kind":"protein"}')
    image.new("L", (4, 4), 255).save(run / "roi.png")
    fields = {}
    for index, (name, role) in enumerate((("test", "candidate"), ("negative", "isotype_control")), start=1):
        image.new("RGB", (4, 4), (index * 50, 115, 223)).save(run / f"{name}.png")
        fields[name] = {
            "material": "human_frozen_tissue",
            "specimen_id": "section_1",
            "tissue": "Kidney",
            "region": "Cortex",
            "assay_batch": "batch_1",
            "acquisition_id": "scan_1",
            "role": role,
            "reagent_id": "ACDEFGHIKL" if role == "candidate" else "control_1",
            "image": f"{name}.png",
            "mask": "roi.png",
        }
    fields["test"]["candidate_id"] = "candidate_a"
    pair = {"candidate_id": "candidate_a", "comparison_id": "cmp_1", "test": "test", "negative": "negative"}
    manifest = {"stains": "hematoxylin_dab", "fields": fields, "comparisons": [pair]}
    (run / cellprofiler_stain.MANIFEST).write_text(json.dumps(manifest))
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    monkeypatch.setattr(cellprofiler_runtime, "installed", lambda: True)
    calls = []

    def measure_regions(regions):
        # Stand in for the external process. Attribution, image decoding, and
        # the reporter still operate on real PNG images and their mask.
        calls.append(len(regions))
        return [
            {"roi_pixels": int(mask.sum()), "mean_dab": 0.1 * i, "median_dab": 0.1 * i}
            for i, (_rgb, mask) in enumerate(regions, start=1)
        ]

    monkeypatch.setattr(cellprofiler_runtime, "measure_regions", measure_regions)
    return run, calls


def test_partial_panel_validation_remains_candidate_specific_after_retirement(prepared):
    run, calls = prepared
    path = run / cellprofiler_stain.MANIFEST
    panel = json.loads(path.read_text())
    first = panel["comparisons"][0]
    # The test image belongs to candidate_a. Reusing that field for candidate_b is a mismatch.
    panel["comparisons"].append({**first, "comparison_id": "cmp_2", "candidate_id": "candidate_b"})
    path.write_text(json.dumps(panel))

    for example, applicable, recommended, reason in (
        (None, True, False, "1 of 2"),
        ("candidate_a", True, True, "1 of 1"),
        ("candidate_b", False, False, "cellprofiler_control_mismatch"),
    ):
        ready, complete, detail = cellprofiler_stain.readiness(run, example)
        assert ready is applicable and complete is recommended
        assert reason in detail
        assert screen_selection.plan(run, "protein", example=example, available={"cellprofiler": True}) == ()
    assert not calls


def test_one_image_cannot_fill_both_roles_in_a_recommendation(prepared):
    run, calls = prepared
    path = run / cellprofiler_stain.MANIFEST
    panel = json.loads(path.read_text())
    panel["fields"]["negative"]["image"] = panel["fields"]["test"]["image"]
    path.write_text(json.dumps(panel))
    ready, complete, reason = cellprofiler_stain.readiness(run)
    assert not ready and not complete and "cellprofiler_image_conflict" in reason
    assert screen_selection.plan(run, "protein", available={"cellprofiler": True}) == ()
    assert not calls


def test_retired_staining_cannot_change_a_finished_run(prepared, monkeypatch):
    run, calls = prepared
    monkeypatch.setattr(cellprofiler_runtime, "installed", lambda: pytest.fail("Retired provider probed"))
    assert screen_selection.installations({"cellprofiler"}) == {"cellprofiler": False}
    for example, expected in ((None, True), ("candidate_a", True), ("candidate_b", False)):
        assert cellprofiler_stain.readiness(run, example)[:2] == (expected, expected)
        assert screen_selection.plan(run, "protein", example=example, available={"cellprofiler": True}) == ()
    baseline = screen.screen_generation(run, binder_kind="protein", target_id="", screen_selection="explicit")
    assert "cellprofiler" not in baseline["method_selection"]["attempted"]
    original = (run / "screen.json").read_bytes()
    for nominated in (True, False):
        if not nominated:
            (run / cellprofiler_stain.MANIFEST).unlink()
        with pytest.raises(ValueError, match="Retired screening methods.*cellprofiler"):
            screen.screen_generation(run, binder_kind="protein", target_id="", screen_methods=["cellprofiler"])
        assert (run / "screen.json").read_bytes() == original
        assert not calls


def test_retired_standalone_and_mcp_reject_both_candidates(prepared, capsys):
    run, calls = prepared
    arguments = {"directory": str(run), "methods": ["cellprofiler"]}
    candidates, _ = candidate_validation_plan((run,), None)
    assert {c.example_id for c in candidates} == {"candidate_a", "candidate_b"}
    for candidate in candidates:
        with pytest.raises(ValueError, match="Retired screening methods.*cellprofiler"):
            mcp_api.call_tool("run_selected_screens", {**arguments, "candidate_id": candidate.key})
        with pytest.raises(SystemExit) as stopped:
            screen_extras.main(["cellprofiler", str(run), "--candidate", candidate.example_id])
        assert stopped.value.code == 2 and "was retired" in capsys.readouterr().err
    assert not calls


def test_archived_run_and_candidate_image_fields_remain_attributable(prepared):
    run, calls = prepared
    for candidate, scope in ((None, "run"), ("candidate_a", "candidate")):
        source = cellprofiler_stain.measure(run, candidate)
        measured = screen_panel._redact_fresh_assay("cellprofiler", source)
        assert measured["scope"] == scope and measured["status"] == "reported"
        assert measured["manifest_sha256"] == source["manifest_sha256"]
        assert measured["provider_image_digest"] == cellprofiler_runtime.DIGEST
        (local,) = source["comparisons"]
        (public,) = measured["comparisons"]
        assert public["test"]["region"] == "Cortex" and public["negative"]["role"] == "isotype_control"
        assert public["test_minus_negative_mean_dab"] == local["test_minus_negative_mean_dab"]
        assert public["test_minus_negative_mean_dab"] == pytest.approx(-0.1)
        assert public["negative"] == local["negative"]
        assert public["test"]["image_sha256"] == local["test"]["image_sha256"]
        assert public["test"]["reagent_id"] == "[sequence omitted]"
        assert local["test"]["reagent_id"] == "ACDEFGHIKL"
    assert cellprofiler_stain.measure(run, "candidate_b")["blocker"] == "cellprofiler_candidate_not_nominated"
    assert calls == [2, 2]


def test_saved_image_projection_excludes_unknown_payloads_from_both_mcp_views(prepared):
    run, _ = prepared
    record = cellprofiler_stain.measure(run, "candidate_a")
    (row,) = record["comparisons"]
    record["raw_images"] = [12345678]
    row["test"]["export_path"] = "secret-file.png"
    row["negative"]["raw_mask"] = {"patient_name": "Private Name"}
    payload = {"method_selection": {"prepared_measurements": {"cellprofiler": record}}}
    response = mcp_api._verdict(payload, include_record=True)
    for surface in (response, response["record"]):
        saved = surface["method_selection"]["prepared_measurements"]["cellprofiler"]
        assert saved["reported"] == saved["attempted"] == 1
        assert saved["provider_image_digest"] == cellprofiler_runtime.DIGEST
        assert saved["comparisons"][0]["test_minus_negative_mean_dab"] == pytest.approx(-0.1)
        assert saved["comparisons"][0]["test"]["reagent_id"] == "[sequence omitted]"
        for value in ("secret-file.png", "patient_name", "Private Name", "12345678"):
            assert value not in json.dumps(saved)
    row["test"]["mean_dab"] = {"pixel_data": [12345678]}
    assert mcp_api._cellprofiler_view(record)["blocker"] == "cellprofiler_record_invalid"


def test_only_the_computed_image_identity_fields_get_the_digest_exemption():
    # A digest made entirely of allowed amino-acid letters trips the generic
    # sequence redactor. The exception only belongs to freshly hashed bytes.
    digest = "c" * 64
    field = {"image_sha256": digest, "mask_sha256": digest, "reagent_id": digest}
    record = {"manifest_sha256": digest, "comparisons": [{"test": field, "negative": field, "positive": field}]}
    result = screen_panel._redact_fresh_assay("cellprofiler", record)
    assert result["manifest_sha256"] == digest
    for role in ("test", "negative", "positive"):
        verified = result["comparisons"][0][role]
        assert verified["image_sha256"] == verified["mask_sha256"] == digest
        assert verified["reagent_id"] == "[sequence omitted]"
    selection = {"prepared_measurements": {"cellprofiler": record}}
    stored = mcp_api._verdict({"method_selection": selection}, include_record=True)
    assert digest not in json.dumps(stored)


def test_finished_run_inventory_refuses_a_linked_image_manifest(tmp_path, monkeypatch):
    outside = tmp_path / "outside.json"
    outside.write_text("{}")
    directory = tmp_path / "run"
    directory.mkdir()
    path = directory / cellprofiler_stain.MANIFEST
    try:
        path.symlink_to(outside)
    except OSError:
        pytest.skip("Creating symbolic links is unavailable on this filesystem")
    monkeypatch.setattr(screen, "_file_digest", lambda path: pytest.fail(f"Read external manifest bytes from {path}"))
    (entry,) = screen._supplied_inputs(directory)
    assert entry["link"] is True and entry["file"] == cellprofiler_stain.MANIFEST
    assert entry["digest"] == "cellprofiler_invalid_manifest"
