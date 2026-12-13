"""Generation reports only read local snapshots, including incomplete ones."""

import json
from dataclasses import asdict

import pytest

from rfproteina.disease import generation_report_data
from rfproteina.disease.binder_refold_summary import METHODS
from rfproteina.disease.generation_report_data import RunInput, build_generation_report
from rfproteina.disease.structures import StructureOption


def _json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data), encoding="utf-8")


def _sample(directory, name, text="data_fixture\n"):
    samples = directory / "inference_samples"
    samples.mkdir(parents=True, exist_ok=True)
    (samples / f"{name}_generated.cif").write_text(text, encoding="utf-8")


def _snapshot(directory):
    return {path.relative_to(directory): path.read_bytes() for path in directory.rglob("*") if path.is_file()}


def test_archive_keeps_unreadable_and_missing_separate_and_ignores_aggregate_pass_flags(tmp_path):
    _sample(tmp_path, "one")
    _sample(tmp_path, "two", "")
    _json(tmp_path / "generation_plan.json", {"schema_version": 1, "requested_designs": 3})
    _json(tmp_path / "generation.json", {"target_id": "EXAMPLE", "entry_id": "1ABC", "chain": "2"})
    _json(
        tmp_path / "screen.json",
        {
            "samples": [{"example_id": "one"}],
            "call": "screened_clear",
            "ppi_pass": True,
            "pre_oracle_pass": True,
            "binder_refold_summary": {"counts": {"pass": 999}},
            "method_selection": {"selected": ["unrelated"]},
        },
    )
    before = _snapshot(tmp_path)
    (run,) = build_generation_report("Demo", [RunInput(tmp_path, None, 0)]).runs
    assert (run.target, run.entry_id, run.chain) == ("EXAMPLE", "1ABC", "2")
    assert (run.status, run.planned, run.generated, run.unreadable, run.missing) == ("completed", 3, 1, 1, 1)
    assert run.screened == 1 and run.methods == ("unrelated",) and run.refolds is None
    assert _snapshot(tmp_path) == before


def _measurement(method, name, passed):
    return {
        "method": method,
        "example_id": name,
        "status": "scored",
        "design_sha256": "a" * 64,
        "binder_chain": "A",
        "target_chains": ["B"],
        "meets_campaign_thresholds": passed,
        "metrics": {"ipsae_min": 0.6, "iptm": 0.6 if passed else 0.1, "target_aligned_binder_ca_rmsd": 1.0},
    }


def test_native_trace_and_method_specific_votes_cover_only_the_saved_scope(tmp_path):
    for name in ("one", "two", "three", "four"):
        _sample(tmp_path, name)
    _json(
        tmp_path / "research_traces" / "one.json",
        {
            "target_structure": {"entry_id": "1ABC", "chain": "B"},
            "selected_target": {"accession": "TEST"},
        },
    )
    first, second, third = METHODS
    reports = {
        method: {"method": method, "samples": [_measurement(method, "one", True), _measurement(method, "two", False)]}
        for method in (first, second)
    }
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "samples": [{"example_id": name} for name in ("one", "two", "three")],
            "method_selection": {"selected": [first, second], "structure_measurements": reports},
        },
    )
    (run,) = build_generation_report("Demo", [RunInput(tmp_path)]).runs
    assert (run.target, run.entry_id, run.chain) == ("TEST", "1ABC", "B")
    assert run.planned is run.missing is None
    assert (run.generated, run.screened) == (4, 3)
    votes = run.refolds
    assert (votes.passed, votes.failed, votes.unresolved) == (1, 1, 1)
    assert votes.votes == {first: (1, 1, 1), second: (1, 1, 1), third: (0, 0, 3)}
    assert votes.sample_votes["Sample 1"] == {first: "pass", second: "pass", third: "untested"}
    assert votes.sample_votes["Sample 2"][first] == "fail"
    assert any("iptm = 0.6" in row.details and first in row.method for row in run.readings)
    assert any(row.scope == "Sample 3" and row.outcome == "unresolved" for row in run.readings)


def test_process_failures_and_unavailable_results_stay_in_report_without_private_paths(tmp_path):
    _sample(tmp_path, "one")
    _json(tmp_path / "screen.json", {"call": "screened_clear", "samples": [{"example_id": "one"}]})
    private = tmp_path / "private-files" / "local-name"
    option = StructureOption("protein", "private-name", str(private), "1", "local", False, "upload")
    report = build_generation_report(str(private), [RunInput(tmp_path, option, 1, 2), RunInput(None)])
    failed, unknown = report.runs
    assert failed.status == "failed" and failed.screened == 0 and failed.refolds is None
    assert failed.generated == 1 and failed.missing == 1
    assert unknown.status == "unknown" and unknown.missing is None
    text = json.dumps(asdict(report))
    assert "private" not in text and "local-name" not in text


def test_archive_without_a_trace_does_not_disclose_an_upload_stem(tmp_path):
    _json(tmp_path / "generation.json", {"target_id": "local-stem", "entry_id": "local-stem", "chain": "A"})
    report = build_generation_report("Example", [RunInput(tmp_path)])
    assert "local-stem" not in json.dumps(asdict(report))


@pytest.mark.parametrize("content", ["{", '{"call":"untested","samples":[{"example_id":"absent"}]}'])
def test_unreadable_or_orphaned_screen_never_supplies_a_pass(tmp_path, content):
    _sample(tmp_path, "one")
    (tmp_path / "screen.json").write_text(content, encoding="utf-8")
    _json(tmp_path / "run.job.json", {"target_id": "EXAMPLE"})
    (run,) = build_generation_report("Demo", [RunInput(tmp_path)]).runs
    assert run.target == "EXAMPLE" and run.generated == 1 and run.screened == 0
    assert run.refolds is None and run.notes


def test_replaced_screen_cannot_supply_votes_for_the_previous_snapshot(tmp_path, monkeypatch):
    _sample(tmp_path, "one")
    screen = {"call": "untested", "samples": [{"example_id": "one"}]}
    _json(tmp_path / "screen.json", screen)
    read = generation_report_data.read_screen

    def replace_then_read(directory):
        _json(directory / "screen.json", {**screen, "method_selection": {"selected": list(METHODS)}})
        return read(directory)

    monkeypatch.setattr(generation_report_data, "read_screen", replace_then_read)
    (run,) = build_generation_report("Demo", [RunInput(tmp_path)]).runs
    assert run.generated == 1 and run.screened == 0 and run.refolds is None
    assert any("withheld" in note for note in run.notes)


def test_stale_digest_prevents_saved_results_from_being_presented_as_current(tmp_path):
    _sample(tmp_path, "one")
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "screen_version": 21,
            "samples": [{"example_id": "one", "design_text_sha256": "b" * 64}],
            "method_selection": {"selected": list(METHODS)},
        },
    )
    (run,) = build_generation_report("Demo", [RunInput(tmp_path)]).runs
    assert run.generated == 1 and run.screened == 0 and run.refolds is None
    assert any("withheld" in note for note in run.notes)
    assert not run.readings


def test_screen_rows_preserve_method_units_and_skip_private_data(tmp_path):
    _sample(tmp_path, "private-sample")
    _json(tmp_path / "generation.json", {"disease_name": "Longevity and age-reversal research"})
    screen = {
        "call": "untested",
        "states": {"quality": "untested", "other": "hit"},
        "hits": ["other"],
        "untested": ["quality"],
        "samples": [{"example_id": "private-sample", "sequence_pass": False, "contact_ms": 0, "ca_rmsd": None}],
        "method_selection": {
            "selected": ["source_a", "source_b", "no_result", "unavailable"],
            "skipped": {"unavailable": "missing_input"},
            "choices": [{"id": "source_a", "performance": {"accuracy": 8888}}],
            "recorded_evidence": {
                "source_a": {
                    "status": "recorded",
                    "observations": [
                        {"candidate_id": "private-sample", "endpoint": "activity", "value": i, "unit": "mg/L"}
                        for i in range(12)
                    ],
                },
            },
            "prepared_measurements": {
                "source_b": {"status": "partial", "metrics": {"score": 0.42}, "path": "private-source"},
                "not_selected": {"score": 9999},
                "no_result": {"status": "untested", "blocker": "no_table"},
            },
        },
    }
    _json(tmp_path / "screen.json", screen)
    report = build_generation_report(None, [RunInput(tmp_path)])
    assert report.disease == "Longevity and age-reversal research"
    rows = report.runs[0].readings
    assert report.runs[0].hit_count == report.runs[0].untested_count == 1
    assert report.runs[0].screen_call == "untested"
    assert any(row.method == "quality" and row.outcome == "untested" for row in rows)
    assert any("contact_ms = 0" in row.details for row in rows)
    assert any("sequence_pass = no" in row.details for row in rows)
    assert any("ca_rmsd unavailable" in row.details for row in rows)
    assert sum("unit = mg/L" in row.details and row.scope == "Sample 1" for row in rows) == 12
    assert any(row.method == "Prepared / source_b" and "score = 0.42" in row.details for row in rows)
    assert any(row.outcome == "untested" and "blocker = no_table" in row.details for row in rows)
    assert any(row.outcome == "skipped" and "missing_input" in row.details for row in rows)
    assert all(term not in str(rows) for term in ("private", "8888", "9999"))


def test_legacy_and_mixed_archives_keep_results_at_their_recorded_scope(tmp_path):
    inputs = []
    for index in range(2):
        directory = tmp_path / str(index)
        inputs.append(RunInput(directory))
        _json(directory / "generation.json", {"disease_name": f"Study {index}"})
        _json(directory / "screen.json", {"call": "axis_hit", "states": {"test_axis": "hit"}})
    report = build_generation_report(None, inputs)
    assert report.disease == "Saved generation runs"
    assert build_generation_report("My report", inputs).disease == "My report"
    for run in report.runs:
        assert run.screened == 0 and run.refolds is None
        assert any("aggregate only" in note for note in run.notes)
        assert any(row.scope == "Aggregate" and row.method == "test_axis" for row in run.readings)
