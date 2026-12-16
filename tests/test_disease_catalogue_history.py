"""Saved measurements remain visible after a finished run is reopened."""

import json

from rfproteina.disease import catalogue_methods, screen_board, screen_panel, screen_selection, ui


def _saved():
    return {
        "call": "insufficient_evidence",
        "method_selection": {"prepared_measurements": {
            "biogen_solubility": {"method": "biogen_solubility", "status": "reported", "candidate_id": "compound A",
                                  "solubility_ph": 6.8, "relation": "<", "log10_solubility": -2, "unit": "log10(ug/mL)"},
            "pknca": {"method": "pknca", "status": "partial", "candidate_id": "compound B",
                      "interval_time_unit": "h", "excluded_count": 1,
                      "records": [{"subject": "<script>danger</script>", "start": 0, "end": 8, "parameter": "cmax",
                                   "value": 0.00000125, "unit": "ng/mL", "undocumented": "hidden note"}]},
        }},
    }


def test_board_keeps_censored_measurements_and_native_subject_units():
    html = screen_board.render_closing([], [{"screen": _saved()}])
    assert "Previously recorded screening results" in html
    assert "pH 6.8 was &lt; -2 log10(ug/mL)" in html
    assert "cmax 1.25e-06 ng/mL" in html and "0 to 8 h" in html
    assert "One estimate was excluded or missing" in html
    assert "&lt;script&gt;danger&lt;/script&gt;" in html
    assert "<script>danger</script>" not in html and "hidden note" not in html
    assert not screen_board.catalogue_snapshot_html({"call": "insufficient_evidence"})


def test_all_catalogue_snapshot_labels_include_blockers_without_provider_execution():
    saved = {"method_selection": {"prepared_measurements": {
        key: {"status": "untested", "blocker": "Missing reference file."} for key in catalogue_methods.HISTORY_BY_KEY
    }}}
    html = screen_board.catalogue_snapshot_html(saved)
    assert html.count("Missing reference file.") == len(catalogue_methods.HISTORY_BY_KEY)
    for method in catalogue_methods.HISTORY_BY_KEY.values():
        assert method.label in html
    skipped = {"method_selection": {"skipped": {"copairs": "The profile table was missing."}}}
    assert "The profile table was missing." in screen_board.catalogue_snapshot_html(skipped)
    assert not screen_board.catalogue_snapshot_html(skipped, "compound A")


def test_mixed_legacy_receipt_reopens_without_restoring_retired_checkboxes(tmp_path, monkeypatch):
    from rfproteina.disease import catalogue_history, mcp_api

    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text("candidate_id\tsmiles\ncompound\tCCO\n")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    retired = {"flps", "ocular_toxicity_qsar"}
    old = [{"id": key, "status": "untested", "reason": f"Missing file for {key}."}
           for key in sorted(retired | {"pknca"})]
    with monkeypatch.context() as before:
        before.setattr(catalogue_history, "BY_KEY", catalogue_methods.HISTORY_BY_KEY)
        assert catalogue_history.save(tmp_path, None, old)
    assert catalogue_history.save(tmp_path, None, [row for row in old if row["id"] in retired]) is None
    saved = catalogue_history.latest(tmp_path, None)
    public = mcp_api.call_tool("read_screening_history", {"directory": str(tmp_path)})["results"]
    assert {row["id"] for row in saved} == {row["id"] for row in public} == retired | {"pknca"}
    choices = screen_selection.plan(tmp_path, "ligand", available=dict.fromkeys(retired | {"pknca"}, True))
    html = ui._scientific_screen_panel(choices, None, saved)
    assert "data-retired-screen-history" in html and "1 listed" in html and 'value="pknca"' in html
    for key in retired:
        assert f'Missing file for {key}.' in html and f'value="{key}"' not in html
    assert "data-retired-screen-history" not in ui._scientific_screen_panel(choices, None, [])


def test_standalone_finished_run_reopens_saved_values_and_respects_candidate(tmp_path, monkeypatch):
    (tmp_path / "screen.json").write_text(json.dumps(_saved()), encoding="utf-8")
    monkeypatch.setattr(ui, "candidate_validation_plan", lambda *_: ((), ()))
    monkeypatch.setattr(screen_panel, "choices_for", lambda *_, **__: ())
    monkeypatch.setattr(screen_panel, "candidates_for", lambda *_, **__: ())
    monkeypatch.setattr(screen_panel, "context", lambda *_: ("ligand", None))
    session = ui.BrowserSession()
    session.note_validation_runs([tmp_path], standalone=True)
    assert "cmax 1.25e-06 ng/mL" in session.done_page()
    selected = ui._saved_catalogue_snapshot(tmp_path, "compound A")
    assert "pH 6.8 was" in selected and "cmax" not in selected
    assert not ui._saved_catalogue_snapshot(tmp_path, "foreign")
    (tmp_path / "screen.json").write_text("invalid", encoding="utf-8")
    assert "data-catalogue-history" not in session.done_page()


def test_cached_result_is_labeled_as_previous_even_when_manifest_was_replaced():
    method = next(m for m in screen_selection.METHODS if m.key == "copairs")
    outcome = {"id": "copairs", "status": "reported", "measurement": {"mean_average_precision": 0.75}}
    for applicable in (True, False):
        choice = screen_selection.Choice(method, True, applicable, False, "Scoped.")
        html = ui._scientific_screen_panel([choice], (), [outcome])
        assert "Result from the previous execution (reported)" in html and "0.75" in html
        assert ("required inputs or provider are currently unavailable" in html) == (not applicable)
