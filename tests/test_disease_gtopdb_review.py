"""Check saved GtoPdb count handling without a provider or new lookup."""

import json

import pytest

from rfproteina.disease import screen_decisions, screen_inventory, screen_panel, screen_selection

KEY = "gtopdb"


@pytest.fixture
def identity_count(tmp_path):
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    folder = tmp_path / "inference_samples"
    folder.mkdir()
    (folder / "example_generated.cif").write_text("data_example\n")
    assert KEY not in screen_selection.METHOD_IDS

    def select(value):
        count = {"candidate_id": "example", "endpoint": "GtoPdb exact InChIKey row count",
                 "value": value, "unit": "rows"}
        (tmp_path / screen_inventory.ATTACHMENT).write_text(json.dumps({KEY: [count]}))
        assert screen_selection.plan(tmp_path, "ligand", available={KEY: True}) == ()
        with pytest.raises(ValueError, match=f"Retired screening methods.*{KEY}"):
            screen_panel.run(tmp_path, None, "explicit", [KEY])
        evidence = screen_inventory.Evidence(tmp_path, None, kind="ligand")
        return evidence.coverage(screen_inventory.BY_KEY[KEY], include_values=True)

    return select


@pytest.mark.parametrize("value", [None, False, "", "NaN"])
def test_missing_or_invalid_count_is_never_an_automatic_zero(identity_count, value):
    report = identity_count(value)
    assert report["status"] == "untested" and report["attached_observations"] == 0
    assert report["observations"] == [] and not screen_decisions.evaluate(KEY, report)


@pytest.mark.parametrize("value", [0, 3])
def test_unverified_gtopdb_count_stays_a_measurement(identity_count, value):
    report = identity_count(value)
    assert report["method"] == KEY and report["status"] == "recorded"
    assert report["observations"] == [{
        "candidate_id": "example", "endpoint": "GtoPdb exact InChIKey row count",
        "value": value, "unit": "rows", "source": screen_inventory.ATTACHMENT,
    }]
    decision = {"candidate_id": "example", "decision": "undecided", "basis": "none", "reason": "Needs criteria"}
    screen = {"method_selection": {
        "selected": [KEY], "attempted": [KEY], "recorded_evidence": {KEY: report},
        "candidate_decisions": {KEY: [decision]},
    }}
    assert screen_decisions.cli_measurement(screen, KEY) == report
    assert screen_decisions.recorded(screen) == {KEY: [decision]}
    assert screen_decisions.from_screen(screen) == {}
    for label in ("pass", "fail"):
        changed = [{**decision, "decision": label, "basis": "approved"}]
        assert screen_decisions.validated(changed) == changed
        assert not screen_decisions.replay(KEY, report, changed)
