"""Generation reports only read local snapshots, including incomplete ones."""

import hashlib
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
    (samples / f"{name}_generated.cif").write_text(text, encoding="utf-8", newline="\n")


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
        "design_sha256": hashlib.sha256(b"data_fixture\n").hexdigest(),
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


def test_without_a_printable_view_the_matching_file_is_still_required(tmp_path):
    _sample(tmp_path, "one", "data_replacement\n")
    _sample(tmp_path, "two")
    reports = {
        method: {"method": method, "samples": [_measurement(method, name, True) for name in ("one", "two")]}
        for method in METHODS[:2]
    }
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "samples": [{"example_id": "one"}, {"example_id": "two"}],
            "method_selection": {"selected": list(reports), "structure_measurements": reports},
        },
    )
    before = _snapshot(tmp_path)
    (run,) = build_generation_report("Test", [RunInput(tmp_path)]).runs
    assert not run.structures and run.screened == 2
    assert (run.refolds.passed, run.refolds.failed, run.refolds.unresolved) == (1, 0, 1)
    assert not any(row.scope == "Sample 1" and row.outcome == "scored" for row in run.readings)
    assert sum(row.scope == "Sample 2" and row.outcome == "scored" for row in run.readings) == 2
    assert _snapshot(tmp_path) == before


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


@pytest.mark.parametrize(
    ("endpoint", "value"),
    [("ca_rmsd", 0.0), ("ca_rmsd", 2.6275938580511138e-06), ("ca_rmsd_to_input.rmsd", 1.3765298717771657e-05)],
)
def test_saved_ca_rmsd_keeps_full_precision_in_both_report_rows(tmp_path, endpoint, value):
    _sample(tmp_path, "one")
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "samples": [{"example_id": "one", "ca_rmsd": value, "sequence_identity": 0.123456789}],
            "method_selection": {
                "selected": ["ca_rmsd"],
                "recorded_evidence": {
                    "ca_rmsd": {
                        "status": "recorded",
                        "observations": [{"candidate_id": "one", "endpoint": endpoint, "value": value}],
                    }
                },
            },
        },
    )
    (run,) = build_generation_report(None, [RunInput(tmp_path)]).runs
    sample = [row for row in run.readings if row.scope == "Sample 1"]
    (evaluation,) = [row for row in sample if row.method == "Evaluation"]
    (observation,) = [row for row in sample if row.method == "Recorded / ca_rmsd"]
    assert f"ca_rmsd = {value}" in evaluation.details
    assert "sequence_identity = 0.12345679" in evaluation.details
    assert f"value = {value}" in observation.details
    assert evaluation.outcome == observation.outcome == "Recorded"
    assert all(row.outcome not in {"pass", "fail"} for row in sample)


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


def test_saved_axis_verdicts_remain_distinct_without_double_counting_or_exposing_metadata(tmp_path):
    _sample(tmp_path, "one")
    block = {
        "alert_count": 1,
        "unrelated_count": 3,
        "verdicts": {
            "structure_alerts": {
                "state": "hit",
                "value": 1,
                "threshold": 0,
                "direction": "max",
                "threshold_source": "private source",
                "metadata": {"value": 8888},
            },
            "other": {"status": "untested", "blocker": "no_input", "value": None},
            "private_path": {"state": "hit", "value": 9999},
            "private/path": {"state": "hit"},
            "invalid": "ignored",
            "no_status": {"value": 7777},
        },
    }
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "samples": [{"example_id": "one"}],
            "ligand_alerts": block,
            "method_selection": {"selected": ["ligand_alerts"], "prepared_measurements": {"ligand_alerts": block}},
        },
    )
    (run,) = build_generation_report("Study", [RunInput(tmp_path)]).runs
    rows = [r for r in run.readings if "ligand_alerts" in r.method]
    assert [(r.scope, r.method, r.outcome, r.details) for r in rows] == [
        ("Run", "ligand_alerts", "Recorded", ("unrelated_count = 3",)),
        ("Run", "ligand_alerts / structure_alerts", "hit", ("value = 1", "threshold = 0", "direction = max")),
        ("Run", "ligand_alerts / other", "untested", ("blocker = no_input",)),
    ]


def test_nested_verdicts_keep_saved_sample_and_aggregate_scopes(tmp_path):
    _sample(tmp_path, "one")
    verdict = {"state": "clear", "value": 0, "unit": "mg/L", "min": 0, "max": 5}
    candidate = {"example_id": "one", "reading": 0, "verdicts": {"reading": verdict}}
    selection = {
        "selected": ["ligand_alerts"],
        "prepared_measurements": {
            "ligand_alerts": {"samples": [candidate, {**candidate, "example_id": "unknown"}]},
        },
    }
    _json(
        tmp_path / "screen.json",
        {"samples": [{"example_id": "one"}], "call": "untested", "method_selection": selection},
    )
    (run,) = build_generation_report("Study", [RunInput(tmp_path)]).runs
    (row,) = [r for r in run.readings if r.method.endswith(" / reading")]
    assert (row.scope, row.method, row.outcome) == ("Sample 1", "Prepared / ligand_alerts / reading", "clear")
    assert row.details == ("value = 0", "unit = mg/L", "min = 0", "max = 5")
    assert sum(r.scope == "Sample 1" for r in run.readings) == 1

    _json(tmp_path / "screen.json", {"call": "untested", "synthesis": {"verdicts": {"reading": verdict}}})
    (archive,) = build_generation_report("Study", [RunInput(tmp_path)]).runs
    (row,) = [r for r in archive.readings if r.method.startswith("synthesis")]
    assert (row.scope, row.method, row.outcome) == ("Aggregate", "synthesis / reading", "clear")


@pytest.mark.parametrize("issue", ["mismatch", "orphan", "replaced"])
@pytest.mark.parametrize("requested", [0, 900])
def test_rejected_snapshot_cannot_supply_plan_or_extra_outputs(tmp_path, monkeypatch, issue, requested):
    _sample(tmp_path, "one")
    sample = "missing" if issue == "orphan" else "one"
    saved = {"call": "untested", "requested_designs": requested, "samples": [{"example_id": sample}]}
    if issue == "mismatch":
        saved["job_mismatch"] = {"target": True}
    _json(tmp_path / "screen.json", saved)
    if issue == "replaced":
        read = generation_report_data.read_screen

        def replace_then_read(directory):
            _json(directory / "screen.json", {**saved, "new_field": 1})
            return read(directory)

        monkeypatch.setattr(generation_report_data, "read_screen", replace_then_read)

    (run,) = build_generation_report("Study", [RunInput(tmp_path)]).runs
    assert run.screened == 0 and run.planned is None and run.missing is None
    assert not any("outside the plan" in note for note in run.notes)
    (explicit,) = build_generation_report("Study", [RunInput(tmp_path, planned=3)]).runs
    assert (explicit.planned, explicit.missing) == (3, 2)


def test_conflicting_row_ids_cannot_supply_sample_labels_or_figure_links(tmp_path):
    for name in ("first", "second"):
        _sample(tmp_path, name)
    methods = {
        "mapped": {"samples": {"first": {"candidate_id": "second", "value": 11}}},
        "listed": {"samples": [{"example_id": "second", "candidate_id": "first", "value": 22}]},
        "scoped": {"candidate_id": "first", "observations": [{"candidate_id": "second", "value": 33}]},
        "nested": {"example_id": "second", "rows": [{"candidate_id": "first", "value": 34}]},
        "matched": {"samples": {"second": {"candidate_id": "second", "example_id": "second", "value": 44}}},
    }
    _json(
        tmp_path / "screen.json",
        {
            "call": "untested",
            "samples": [
                {"example_id": "first", "interface_quality": {"candidate_id": "second", "value": 10}},
                {"example_id": "second"},
            ],
            "method_selection": {"selected": list(methods), "prepared_measurements": methods},
        },
    )
    (run,) = build_generation_report("Study", [RunInput(tmp_path)]).runs
    assert [(r.scope, r.details) for r in run.readings if r.details] == [
        ("Separate record", ("value = 10",)),
        ("Separate record", ("value = 11",)),
        ("Separate record", ("value = 22",)),
        ("Separate record", ("value = 33",)),
        ("Separate record", ("value = 34",)),
        ("Sample 2", ("value = 44",)),
    ]
    assert all("first" not in str(r) and "second" not in str(r) for r in run.readings)


def test_partial_archive_uses_only_matching_current_traces_and_never_guesses(tmp_path):
    _sample(tmp_path, "one")
    _json(tmp_path / "generation.json", {"target_id": "TARGET"})
    path = tmp_path / "research_traces"
    old = {
        "example_id": "obsolete",
        "target_structure": {"entry_id": "OLD", "chain": "B"},
        "selected_target": {"accession": "OTHER"},
        "disease_input": {"confirmed_name": "Old study"},
    }
    new = {
        "example_id": "one",
        "structure_file": "inference_samples/one_generated.cif",
        "target_structure": {"entry_id": "NEW", "chain": "A"},
        "selected_target": {"accession": "TARGET"},
        "disease_input": {"confirmed_name": "Current study"},
    }
    _json(path / "old.json", old)
    _json(path / "wrong_file.json", {**old, "example_id": "one", "structure_file": "obsolete.cif"})
    _json(path / "current.json", new)
    report = build_generation_report(None, [RunInput(tmp_path)])
    (run,) = report.runs
    assert (report.disease, run.target, run.entry_id, run.chain) == ("Current study", "TARGET", "NEW", "A")

    _sample(tmp_path, "two")
    _json(path / "second.json", {**old, "example_id": "two"})
    (conflict,) = build_generation_report(None, [RunInput(tmp_path)]).runs
    assert (conflict.target, conflict.entry_id, conflict.chain) == ("TARGET", "", "")
    _json(path / "current.json", {**old, "example_id": "one"})
    (mismatch,) = build_generation_report(None, [RunInput(tmp_path)]).runs
    assert (mismatch.target, mismatch.entry_id, mismatch.chain) == ("TARGET", "", "")


def test_current_upload_trace_takes_precedence_over_complete_archive_labels(tmp_path):
    _sample(tmp_path, "one")
    _json(tmp_path / "generation.json", {"target_id": "private-target", "entry_id": "private-entry", "chain": "A"})
    _json(
        tmp_path / "research_traces" / "one.json",
        {"example_id": "one", "target_structure": {"source": "upload", "entry_id": "private-upload"}},
    )
    report = build_generation_report("Study", [RunInput(tmp_path)])
    (run,) = report.runs
    assert (run.target, run.entry_id, run.chain) == ("Local upload", "", "")
    assert "private" not in json.dumps(asdict(report))
