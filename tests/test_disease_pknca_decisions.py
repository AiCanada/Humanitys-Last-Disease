"""Peak sampling checks on controlled PKNCA tables, including subject-free public replay."""

import csv
import hashlib
import json
import math
import re
from copy import deepcopy

import pytest

from rfproteina.disease import catalogue_methods, mcp_screen_history, screen_decisions

METHOD = "pknca"
SUBJECT = "private-subject-012"
OTHER = "private-subject-034"
EXCLUSION = "private exclusion note"


def _interval(subject=SUBJECT, *, start=0.25, end=8.25, first=0, peak=1, last=8):
    # Native times are relative to start. Each subject and interval has its own three times.
    return [
        ("sample", subject, start, end, parameter, value, unit, "NA")
        for parameter, value, unit in (
            ("cmax", 3, "ng/mL"), ("auclast", 4, "hr*ng/mL"),
            ("tfirst", first, "hr"), ("tmax", peak, "hr"), ("tlast", last, "hr"),
        )
    ]


def _read(directory, rows, version="0.12.1"):
    path = directory / "pk.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("Analyte", "Subject", "start", "end", "PPTESTCD", "PPORRES", "PPORRESU", "exclude"))
        writer.writerows(rows)
    (directory / "pknca.json").write_text(json.dumps({
        "candidate_id": "sample", "analyte": "sample", "results": path.name,
        "time_unit": "hr", "pknca_version": version,
    }))
    report = catalogue_methods.BY_KEY[METHOD].run(directory, "sample")
    assert report["status"] in {"reported", "partial"}
    assert report["input_sha256"] == {"results": hashlib.sha256(path.read_bytes()).hexdigest()}
    return report


def _public(report):
    public = mcp_screen_history._measurement(METHOD, report["status"], report)
    assert "private" not in json.dumps(public)
    assert all("subject" not in row and "exclusion" not in row for row in public["records"])
    return json.loads(json.dumps(public))


def _check(report, expected):
    rows = screen_decisions.evaluate(METHOD, report, example="sample")
    row, = rows
    assert (row["candidate_id"], row["endpoint"]) == ("sample", "peak_sampling_coverage")
    assert row["decision"] == expected
    assert row["basis"] == ("none" if expected == "undecided" else "approved")
    assert "private" not in json.dumps(rows)
    assert screen_decisions.replay(METHOD, report, rows, example="sample") == rows
    return rows


def _no_call(report):
    rows = screen_decisions.evaluate(METHOD, report, example="sample")
    assert all((row["decision"], row["basis"]) == ("undecided", "none") for row in rows)


@pytest.mark.parametrize(("first", "peak", "last", "expected"), [
    (0, 0.125, 8, "pass"), (0, 0, 8, "fail"), (0, 8, 8, "fail"), (1, 1, 1, "fail"),
])
def test_every_subject_and_interval_counts_even_beyond_the_public_preview(tmp_path, first, peak, last, expected):
    rows = _interval() + _interval(OTHER) + _interval(
        start=8.25, end="Inf", first=first, peak=peak, last=last,
    )
    report = _read(tmp_path, rows)
    saved = _check(report, expected)
    public = _public(report)
    assert public["record_count"] == 15 and len(public["records"]) == 10
    assert {row["parameter"] for row in public["records"]} == {"cmax", "auclast", "tfirst", "tmax", "tlast"}
    boundary = int(expected == "fail")
    assert public["peak_sampling"] == {"interior": 3 - boundary, "boundary": boundary, "unresolved": 0}
    assert all(type(count) is int for count in public["peak_sampling"].values())
    assert re.fullmatch("[0-9a-f]{64}", public["timing_sha256"])
    assert screen_decisions.replay(METHOD, public, saved, example="sample") == saved
    assert not screen_decisions.replay(METHOD, public, saved, example="other")
    changed = deepcopy(report)
    changed["records"][13]["value"] = 2
    assert not screen_decisions.replay(METHOD, changed, saved, example="sample")
    changed_public = _public(changed)
    assert changed_public["records"] == public["records"]
    assert changed_public["timing_sha256"] != public["timing_sha256"]
    assert not screen_decisions.replay(METHOD, changed_public, saved, example="sample")


@pytest.mark.parametrize("problem", [
    "missing_first", "missing_peak", "missing_last", "missing_value", "excluded", "mixed_units",
    "peak_before_first", "peak_after_last", "reversed", "boundary_with_reversed_times",
    "negative_relative_time", "beyond_interval_duration",
])
def test_unresolved_interval_prevents_a_boundary_verdict(tmp_path, problem):
    first, peak, last = {
        "peak_before_first": (2, 1, 8), "peak_after_last": (0, 4, 2),
        "reversed": (3, 2, 1), "boundary_with_reversed_times": (3, 3, 1),
        "negative_relative_time": (-0.25, 1, 8), "beyond_interval_duration": (0, 1, 8.125),
    }.get(problem, (0, 1, 8))
    rows = _interval(OTHER, first=first, peak=peak, last=last)
    missing = {"missing_first": 2, "missing_peak": 3, "missing_last": 4}
    if problem in missing:
        del rows[missing[problem]]
    elif problem == "missing_value":
        rows[3] = (*rows[3][:5], "NA", "hr", "NA")
    elif problem == "excluded":
        rows[4] = (*rows[4][:-1], EXCLUSION)
    elif problem == "mixed_units":
        rows[3] = (*rows[3][:6], "min", "NA")
    report = _read(tmp_path, _interval(peak=0) + rows)
    saved = _check(report, "undecided")
    public = _public(report)
    assert public["peak_sampling"] == {"interior": 0, "boundary": 1, "unresolved": 1}
    assert screen_decisions.replay(METHOD, public, saved, example="sample") == saved


def test_concentration_alone_or_an_unsupported_release_cannot_decide_coverage(tmp_path):
    report = _read(tmp_path, _interval()[:1])
    assert report["status"] == "reported" and report["records"][0]["value"] == 3
    _no_call(report)
    _no_call(_read(tmp_path, _interval(), version="0.11.0"))


@pytest.mark.parametrize("changes", [
    {"method": "other"}, {"operation": "compute"}, {"candidate_id": "other"}, {"example_id": "other"},
    {"candidate_scope_unverified": True}, {"reported_provider_version": "invalid"},
    {"manifest_sha256": "bad"}, {"input_sha256": {}}, {"results_sha256": "a" * 64},
    {"excluded_count": 1}, {"status": "untested"}, {"blocker": "not verified"},
])
def test_replay_rejects_unverified_measurements_and_wrong_scope(tmp_path, changes):
    report = _read(tmp_path, _interval())
    saved = _check(report, "pass")
    assert not screen_decisions.evaluate(METHOD, report, example="other")
    changed = {**report, **changes}
    _no_call(changed)
    assert not screen_decisions.replay(METHOD, changed, saved, example="sample")


@pytest.mark.parametrize("changes", [
    {"value": True}, {"value": math.nan}, {"value": 0}, {"value": 1.5},
    {"unit": "min"}, {"subject": OTHER}, {"parameter": "tfirst"}, {"exclusion": EXCLUSION},
])
def test_replay_rechecks_original_subject_rows_including_changes_with_identical_counts(tmp_path, changes):
    report = _read(tmp_path, _interval())
    saved = _check(report, "pass")
    changed = deepcopy(report)
    assert changed["records"][3]["parameter"] == "tmax"
    changed["records"][3].update(changes)
    assert not screen_decisions.replay(METHOD, changed, saved, example="sample")
    if changes.get("value") is True or math.isnan(changes.get("value", 0)):
        _no_call(changed)


def test_public_replay_rejects_altered_counts_and_stale_digests(tmp_path):
    report = _read(tmp_path, _interval() + _interval(OTHER))
    saved = _check(report, "pass")
    public = _public(report)
    assert screen_decisions.replay(METHOD, public, saved, example="sample") == saved
    altered = deepcopy(public)
    altered["records"][3]["value"] = 2
    assert not screen_decisions.replay(METHOD, altered, saved, example="sample")
    for changed in (
        {"manifest_sha256": "e" * 64}, {"timing_sha256": "f" * 64},
        {"results_sha256": "b" * 64, "input_sha256": {"results": "b" * 64}},
        {"peak_sampling": {"interior": 1, "boundary": 0, "unresolved": 0}},
        {"peak_sampling": {"interior": 1, "boundary": 1, "unresolved": 0}},
        {"peak_sampling": {"interior": 2, "boundary": False, "unresolved": 0}},
    ):
        assert not screen_decisions.replay(METHOD, {**public, **changed}, saved, example="sample")
    assert not screen_decisions.replay(METHOD, public, [{**saved[0], "decision": "fail"}], example="sample")


def test_public_cli_and_full_record_can_only_replay_a_saved_result(tmp_path):
    from rfproteina.disease.mcp_api import _verdict

    report = _read(tmp_path, _interval() + _interval(OTHER, peak=0))
    saved = {METHOD: _check(report, "fail")}
    doc = {"call": "untested", "method_selection": {
        "selected": [METHOD], "attempted": [METHOD], "candidate_id": "sample",
        "prepared_measurements": {METHOD: report}, "candidate_decisions": saved,
    }}
    public = _verdict(doc, include_record=True)
    for view in (public, public["record"]):
        assert "private" not in json.dumps(view)
        assert screen_decisions.recorded(view) == saved
        assert not screen_decisions.from_screen(view)
        edited = deepcopy(view)
        edited["method_selection"]["prepared_measurements"][METHOD]["peak_sampling"]["interior"] = 2
        assert not screen_decisions.recorded(edited)
