"""Fresh and saved screening views share a per-design result across the three actual predictors."""

import json
from types import SimpleNamespace

import jsonschema

from rfproteina.disease import binder_refolds, mcp_api, screen_panel, screen_physical, screen_selection, ui
from rfproteina.disease.screen import format_screen_lines
from tests.helpers.disease import load_mcp_server


def _measurements(names):
    reports = {}
    for method in binder_refolds.METHODS:
        rows = []
        for index, name in enumerate(names):
            passed = index == 0
            rows.append({
                "example_id": name, "method": method, "status": "scored",
                "design_sha256": str(index + 1) * 64, "binder_chain": "B", "target_chains": ["A"],
                "meets_campaign_thresholds": passed,
                "metrics": {"ipsae_min": 0.5, "iptm": 0.5, "target_aligned_binder_ca_rmsd": 2.1 if passed else 2.2},
            })
        reports[method] = {"method": method, "status": "reported", "samples": rows}
    return reports


def test_selected_screens_expose_separate_summary_before_identity_redaction(tmp_path, monkeypatch):
    names = ("ACDEFGHIKLMN", "QRSTVWYACDEF")
    reports = _measurements(names)
    candidates = tuple(SimpleNamespace(example_id=name) for name in names)
    choices = tuple(screen_selection.Choice(method, True, True, True, "Available.")
                    for method in screen_selection.METHODS if method.key in binder_refolds.METHODS)
    calls = []

    def predict(directory, method, *, example):
        assert directory == tmp_path and example is None
        calls.append(method)
        return reports[method]

    monkeypatch.setattr(mcp_api, "_validation_scope", lambda *_a, **_k: (tmp_path, None))
    monkeypatch.setattr(screen_panel, "context", lambda *_a: ("protein", None))
    monkeypatch.setattr(screen_selection, "execution_plan", lambda *_a, **_k: (choices, binder_refolds.METHODS))
    # A candidate leaves the directory during screening. Both views must retain the initial cohort.
    monkeypatch.setattr(
        screen_physical.Structures, "candidates", property(lambda _self: candidates[:1] if calls else candidates)
    )
    monkeypatch.setattr(binder_refolds, "screen_run", predict)
    result = mcp_api.call_tool("run_selected_screens", {"directory": str(tmp_path), "methods": list(reports)})
    tools = {item["name"]: item for item in load_mcp_server()._TOOLS}
    jsonschema.validate(result, tools["run_selected_screens"]["outputSchema"])
    assert [row["id"] for row in result["results"]] == calls == list(binder_refolds.METHODS)
    combined = result["binder_refold_summary"]
    assert combined["counts"] == {"pass": 1, "fail": 1, "unresolved": 0}
    assert [row["example_id"] for row in combined["samples"]] == ["[sequence omitted]"] * 2
    assert [row["status"] for row in combined["samples"]] == ["pass", "fail"]
    html = ui.refold_summary_html(combined)
    assert "1/2 passed (50.0%), 1 failed, 0 unresolved" in html and all(name not in html for name in names)
    monkeypatch.setattr(screen_panel, "choices_for", lambda *_a: choices)
    calls.clear()
    session = ui.BrowserSession(opener=lambda _: None)
    session.note_validation_runs((tmp_path,))
    fields = [f"{ui.SCREENING_FIELD}={key}" for key in reports]
    assert session.run_results_action(ui.SCREENING_ACTION, fields) == "Returned 3 screening results."
    assert html in session.done_page()
    other = tmp_path / "other"
    other.mkdir()
    session.note_validation_runs((other,))
    assert "Two-of-three binder refold results" not in session.done_page()


def test_saved_browser_report_hides_sequence_ids_in_terminal_lines(tmp_path):
    name = "ACDEFGHIKLMN"
    reports = _measurements([name])
    screen = {
        "call": "insufficient_evidence",
        "method_selection": {"selected": list(reports), "structure_measurements": reports},
    }
    (tmp_path / "screen.json").write_text(json.dumps(screen))
    lines = format_screen_lines("target", "A", screen)
    assert any(name in line for line in lines)
    for page in (
        ui.render_closing(lines, [{"screen": screen}]),
        ui.render_closing(lines, []),
        ui._screen_readout(str(tmp_path)),
    ):
        assert name not in page and "[sequence omitted]" in page
        assert "ESMFold2 pass, Boltz-2 with MSA pass, OpenDDE pass" in page


def test_saved_candidate_view_derives_legacy_result_and_rejects_stale_totals(tmp_path):
    names = ("binder_<A>", "binder_B")
    reports = _measurements(names)
    screen = {
        "call": "insufficient_evidence",
        "method_selection": {"selected": list(reports), "structure_measurements": reports,
                             "binder_refold_summary": {"counts": {"pass": 999}}},
    }
    saved = tmp_path / "screen.json"
    saved.write_text(json.dumps(screen))
    selected_html = ui._saved_catalogue_snapshot(tmp_path, names[0])
    board = ui.render_closing([], [{"screen": screen, "entry_id": "target"}])
    assert "1/2 passed (50.0%), 1 failed, 0 unresolved" in board and "binder_&lt;A&gt;" in board
    assert "Saved two-of-three binder refold results" in selected_html
    assert "1/1 passed (100.0%), 0 failed, 0 unresolved" in selected_html
    assert "binder_&lt;A&gt;" in selected_html and names[1] not in selected_html
    assert not ui._saved_catalogue_snapshot(tmp_path, "other")
    assert not ui._saved_catalogue_snapshot(tmp_path, None, include_refolds=False)
    verdict = mcp_api._verdict(screen, include_record=True)
    for view in (verdict, verdict["record"]):
        assert view["method_selection"]["binder_refold_summary"]["counts"] == {"pass": 1, "fail": 1, "unresolved": 0}
    del screen["method_selection"]["structure_measurements"]
    screen["method_selection"]["selected"] = []
    verdict = mcp_api._verdict(screen, include_record=True)
    assert all("binder_refold_summary" not in view["method_selection"] for view in (verdict, verdict["record"]))
