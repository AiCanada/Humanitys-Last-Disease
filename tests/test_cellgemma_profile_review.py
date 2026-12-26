"""Local CellGemma profile integrity and run input comparison, without model inference."""

import json
from dataclasses import replace

import pytest

from rfproteina.disease import catalogue_history, cellgemma
from rfproteina.disease.mcp_cellgemma import project_cellgemma
from tests.test_cellgemma_prompt_and_profile import _full_report
from tests.test_disease_cellgemma import _manifest, _snapshot


@pytest.fixture
def run(tmp_path, monkeypatch):
    model = tmp_path / "model"
    _snapshot(model)
    monkeypatch.setenv("CELLGEMMA_MODEL", str(model))
    _manifest(tmp_path)
    return tmp_path


def _screen(directory, *, measured=None):
    def measure(*_):
        return {**_full_report(), "ligand_candidates_sha256": None, **(measured or {})}

    return replace(cellgemma.SCREEN, measure=measure).run(directory, "compound_01")


@pytest.mark.parametrize(("field", "value"), [
    ("dataset", []), ("dataset", "missing"), ("control_assay_matched", 0), ("control_assay_matched", "false"),
    ("perturbation_kinds", "clinical"), ("perturbation_kinds", []), ("decoder_family", "clinical"),
    ("up_count", 2), ("up_count", True), ("down_count", 1), ("distinct_gene_count", 3),
    ("repeated_gene_count", 1), ("conflicting_gene_count", 1), ("first_gene", "OTHER"),
    ("first_direction", "downregulated"), ("first_lfc", True), ("first_lfc", -0.5),
    ("max_new_tokens", 1), ("max_new_tokens", 9000), ("generated_token_count", 0), ("generated_token_count", 1),
    ("generated_token_count", 1025),
])
def test_inconsistent_profile_metadata_cannot_be_exported(field, value):
    assert cellgemma.profile_csv({**_full_report(), field: value}) is None


@pytest.mark.parametrize(("field", "value"), [
    ("direction", "down"), ("direction", "other"), ("direction", []), ("model_rank", 1), ("model_rank", False),
    ("predicted_lfc", False), ("predicted_expression", True),
])
def test_signed_rows_are_typed_and_ranked_even_with_matching_digest(field, value):
    report = _full_report()
    report["genes"][0][field] = value
    if field.startswith("predicted_"):
        profile = report["expression_profile"]
        profile[field][2] = int(value)
        report["first_lfc"] = profile["predicted_lfc"][2]
        report["expression_profile_sha256"] = cellgemma._profile_digest(profile)
    assert cellgemma.profile_csv(report) is None


@pytest.mark.parametrize("delete", [False, True])
def test_discard_result_when_manifest_changes_during_execution(run, delete):
    def changed(*_):
        manifest = run / "cellgemma.json"
        if delete:
            manifest.unlink()
        else:
            _manifest(run, seed=19)
        return _full_report()

    result = replace(cellgemma.SCREEN, measure=changed).run(run, "compound_01")
    assert result["status"] == "untested" and "manifest" in result["blocker"].lower()
    assert "genes" not in result and "expression_profile" not in result
    assert result["method"] == "cellgemma" and result["candidate_id"] == "compound_01"


@pytest.mark.parametrize(("key", "value"), [
    ("seed", 44), ("temperature", 0.4), ("dataset", "sciplex"), ("manifest_sha256", "7" * 64),
    ("prompt_sha256", "5" * 64), ("control_sha256", "6" * 64), ("decoder_weights_sha256", "2" * 64),
    ("input_sha256", {"control_file": "8" * 64}), ("mean_delta_global_sha256", "9" * 64),
])
def test_profile_stays_bound_to_its_own_measurement_across_save_and_restore(run, key, value):
    fresh = _screen(run)
    assert fresh["status"] == "reported"
    assert len(fresh["expression_context_sha256"]) == 64
    row = {"id": "cellgemma", "status": "reported", "measurement": fresh}
    catalogue_history.save(run, None, [row])
    restored = catalogue_history.latest(run, None)[0]["measurement"]
    assert cellgemma.profile_csv(restored) == cellgemma.profile_csv(_full_report())
    assert cellgemma.profile_csv({**restored, key: value}) is None
    assert "expression_context_sha256" not in project_cellgemma(restored)


def test_profile_row_order_and_signs_are_bound_to_the_receipt(run):
    record = _screen(run)
    record["genes"][0]["direction"] = "down"
    record.update(up_count=0, down_count=1, first_direction="downregulated")
    assert cellgemma.profile_csv(record) is None


@pytest.fixture
def control_pair(run):
    control = run / "control.json"
    control.write_text(json.dumps({"genes": ["MYC", "TP53", "GAPDH"], "expression": [3, 0, 0]}))
    source = run / "source.json"
    source.write_text(json.dumps({"dataset": "tahoe", "gene_count": 3}))
    spec = _manifest(run, control_file=control.name, control_source_file=source.name)
    spec.pop("cell_index")
    manifest = run / "cellgemma.json"
    manifest.write_text(json.dumps(spec))
    return manifest, control, source


@pytest.mark.parametrize("key", ["control", "source"])
def test_transient_control_change_is_caught_even_if_restored_before_completion(run, control_pair, key):
    _, control, source = control_pair
    path = control if key == "control" else source
    original = path.read_bytes()

    def changed(directory, settings):
        try:
            path.write_bytes(original + b" ")
            job = cellgemma.prepare_job(directory, settings)
            return {**_full_report(), "control_sha256": job["control_sha256"],
                    "control_source_sha256": job["control_source_sha256"]}
        finally:
            path.write_bytes(original)

    result = replace(cellgemma.SCREEN, measure=changed).run(run, "compound_01")
    assert path.read_bytes() == original
    assert result["status"] == "untested" and "control" in result["blocker"].lower()
    assert "genes" not in result and "expression_profile" not in result


@pytest.mark.parametrize("field", ["control_sha256", "control_source_sha256"])
def test_older_profile_with_conflicting_control_identities_is_not_exportable(run, control_pair, field):
    report = _screen(run)
    del report["expression_context_sha256"]
    report.update(control_sha256=report["input_sha256"]["control_file"],
                  control_source_sha256=report["input_sha256"]["control_source_file"])
    assert cellgemma.inputs_match(run, report) is True
    assert cellgemma.profile_csv(report) is not None
    report[field] = "b" * 64
    assert cellgemma.inputs_match(run, report) is False
    assert cellgemma.profile_csv(report) is None


@pytest.mark.parametrize("change", ["manifest", "control", "source", "table", "missing", "link"])
def test_input_check_detects_stale_files_without_relying_on_the_model(run, control_pair, monkeypatch, change):
    manifest, control, source = control_pair
    report = _screen(run)
    monkeypatch.setattr(cellgemma, "model_dir", lambda: pytest.fail("must not load a model or reference control"))
    assert cellgemma.inputs_match(run, report) is True
    if change == "table":
        (run / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\ncompound_01\tC\n")
    elif change == "missing":
        source.unlink()
    elif change == "link":
        other = run / "second.json"
        other.write_bytes(source.read_bytes())
        source.unlink()
        try:
            source.symlink_to(other)
        except OSError:
            pytest.skip("Symbolic links are unavailable")
    else:
        path = {"control": control, "source": source, "manifest": manifest}[change]
        path.write_bytes(path.read_bytes() + b" ")
    assert cellgemma.inputs_match(run, report) is False
    assert cellgemma.profile_csv(report) is not None  # Historical evidence keeps its original meaning.


@pytest.mark.parametrize(("field", "invalid"), [
    ("candidate_id", "unrelated"), ("dataset", "sciplex"), ("cell_index", 1), ("seed", 19), ("seed", False),
])
def test_matching_file_hash_does_not_override_conflicting_receipt_metadata(run, field, invalid):
    fresh = _screen(run, measured={"cell_index": 0, "seed": 0})
    assert cellgemma.inputs_match(run, fresh) is True
    assert cellgemma.inputs_match(run, {**fresh, field: invalid}) is False


def test_input_check_recognizes_the_same_privacy_filtered_candidate(run):
    from rfproteina.disease.mcp_api import _redact

    label = "SAMPLELABEL" * 3
    _manifest(run, candidate_id=label)
    report = replace(cellgemma.SCREEN, measure=lambda *_: {
        **_full_report(), "ligand_candidates_sha256": None,
    }).run(run, label)
    filtered = _redact(label)
    assert filtered != label
    assert cellgemma.inputs_match(run, {**report, "candidate_id": filtered}) is True


def test_input_check_treats_old_or_incomplete_provenance_as_unknown(run):
    assert cellgemma.inputs_match(run, _full_report()) is None
    fresh = _screen(run)
    assert cellgemma.inputs_match(run, fresh) is True
    for field in ("input_sha256", "ligand_candidates_sha256", "manifest_sha256"):
        assert cellgemma.inputs_match(run, {k: v for k, v in fresh.items() if k != field}) is None


def test_profile_page_loads_assets_only_for_a_verified_local_result(run):
    from rfproteina.disease import screen_board, ui

    report = _screen(run)
    item = {"id": "cellgemma", "status": "reported", "measurement": report}
    compact = screen_board.cellgemma_result_html(report)
    assert "data:text/csv" not in compact and "Explore expression profile" not in compact
    detail = ui._scientific_result_detail(item, directory=run)
    page = ui._page("Synthetic", detail, "Close")
    assert page.count('href="data:text/csv;base64,') == 1
    assert 'data-genes="3" data-decoded="1" hidden' in page and "Explore expression profile" in page
    assert "function readProfile(" in page and "cellgemma-matches.csv" in page
    assert "fonts.googleapis.com" not in page
    assert "run inputs changed" not in page
    bad = {**item, "measurement": {**report, "prompt_sha256": "9" * 64}}
    for blocked in (bad, {**item, "status": "partial"}):
        view = ui._scientific_result_detail(blocked, directory=run)
        assert "could not be verified" in view
        assert "data:text/csv" not in view and "Explore expression profile" not in view
        assert "function readProfile(" not in ui._page("Synthetic", view, "Close")
    assert "function readProfile(" not in ui._page("Other", "<section>Another screen</section>", "Close")


def test_historical_profile_survives_input_changes_with_explicit_warning(run):
    from rfproteina.disease import screen_selection, ui

    item = {"id": "cellgemma", "status": "reported", "measurement": _screen(run)}
    catalogue_history.save(run, None, [item])
    saved = catalogue_history.latest(run, None)
    _manifest(run, seed=51)
    choices = screen_selection.plan(run, "ligand", available={"cellgemma": True})
    html = ui._scientific_screen_panel(choices, None, saved, kind="ligand", directory=run)
    assert "The run inputs changed or are unavailable" in html
    assert "Explore expression profile" in html
    assert "The run inputs changed" not in ui._scientific_result_detail(item)
    legacy = ui._scientific_result_detail({**item, "measurement": _full_report()}, directory=run)
    assert "lacks the file fingerprints" in legacy and "Explore expression profile" in legacy
