"""Retired ExtraTrees attachments remain attributable without enabling the screen."""

import json

import pytest

from rfproteina.disease import screen_decisions, screen_inventory, screen_panel, screen_selection

KEY = "bindingdb_forest"


def test_saved_similarities_are_readable_without_selection_or_new_verdicts(tmp_path):
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    observations = []
    for name, value in (("med_02", 0.36), ("med_14", 0.6)):
        (folder / f"{name}_generated.cif").write_text(f"data_{name}\n")
        observations.append({
            "candidate_id": name, "endpoint": "ExtraTrees BSEP nearest training similarity",
            "unit": "count Tanimoto", "value": value,
        })
    (tmp_path / screen_inventory.ATTACHMENT).write_text(json.dumps({KEY: observations}))
    # A different producer's archive must not opt a saved ExtraTrees record into a rule.
    (tmp_path / "chemprop_bsep_reference.json").write_text("{}")
    assert KEY not in screen_selection.METHOD_IDS
    candidates = {c.example_id: c.key for c in screen_panel.candidates_for(tmp_path)}
    assert set(candidates) == {"med_02", "med_14"}
    for name in (None, *candidates):
        assert screen_selection.plan(tmp_path, "ligand", example=name, available={KEY: True}) == ()
        with pytest.raises(ValueError, match=f"Retired screening methods.*{KEY}"):
            screen_panel.run(tmp_path, candidates.get(name), "explicit", [KEY])
        evidence = screen_inventory.Evidence(tmp_path, name, kind="ligand")
        report = evidence.coverage(screen_inventory.BY_KEY[KEY], include_values=True)
        expected = [r for r in observations if name is None or r["candidate_id"] == name]
        assert report["method"] == KEY and report["status"] == "recorded"
        assert report["observations"] == [{**r, "source": screen_inventory.ATTACHMENT} for r in expected]
        saved = [
            {"candidate_id": r["candidate_id"], "decision": "undecided", "basis": "none", "reason": "Needs criteria"}
            for r in expected
        ]
        screen = {"method_selection": {
            "selected": [KEY], "attempted": [KEY], "candidate_id": name,
            "recorded_evidence": {KEY: report}, "candidate_decisions": {KEY: saved},
        }}
        assert screen_decisions.cli_measurement(screen, KEY) == report
        assert screen_decisions.recorded(screen) == {KEY: saved}
        assert screen_decisions.from_screen(screen) == {}
        for label in ("pass", "fail"):
            changed = [{**r, "decision": label, "basis": "approved"} for r in saved]
            assert screen_decisions.validated(changed) == changed
            assert not screen_decisions.replay(KEY, report, changed, example=name)
            assert not screen_decisions.replay("bindingdb_chemprop", report, changed, example=name)
