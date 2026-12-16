"""PKNCA CSV integrity and recommendation checks using local format fixtures."""

import json

import pytest

from rfproteina.disease import catalogue_methods, screen_selection

HEADER = "Analyte,Subject,start,end,PPTESTCD,PPORRES,PPORRESU"
PEAK = "sample,S1,0.25,Inf,cmax,0,ng/mL"


@pytest.fixture
def table(tmp_path):
    (tmp_path / "inference_samples").mkdir()
    (tmp_path / "inference_samples" / "sample_generated.cif").write_text("data_fixture\n")
    (tmp_path / "pknca.json").write_text(json.dumps({
        "candidate_id": "sample", "analyte": "sample", "results": "results.csv",
        "pknca_version": "0.12.1", "time_unit": "hr",
    }))
    return tmp_path / "results.csv"


def _read(table, text, *, recommended):
    table.write_text(text, encoding="utf-8")
    choice, = screen_selection.plan(table.parent, "ligand", example="sample", available={"pknca": True})
    assert choice.recommended is recommended, choice.reason
    return catalogue_methods.BY_KEY["pknca"].run(table.parent, "sample")


@pytest.mark.parametrize(("column", "value"), [("", ""), (",exclude", ","), (",Exclude", ",NA")])
def test_peak_only_exports_keep_zero_and_allow_an_empty_exclusion(table, column, value):
    report = _read(table, f"{HEADER}{column}\n{PEAK}{value}\n", recommended=True)
    assert report["status"] == "reported" and report["excluded_count"] == 0
    row, = report["records"]
    assert row == {"subject": "S1", "start": 0.25, "end": "Inf", "parameter": "cmax", "value": 0, "unit": "ng/mL"}


def test_native_times_are_relative_to_interval_start_and_keep_original_units(table):
    report = _read(table, (
        '"Analyte","Subject","start","end","PPTESTCD","PPORRES","exclude","PPORRESU"\n'
        '"sample","S1",0.25,Inf,"auclast",4,NA,"hr*ng/mL"\n'
        '"sample","S1",0.25,Inf,"cmax",2,NA,"ng/mL"\n'
        '"sample","S1",0.25,Inf,"tmax",0,NA,"hr"\n'
        '"sample","S1",0.25,Inf,"tlast",7.75,NA,"hr"\n'
        '"sample","S1",0.25,Inf,"tfirst",0,NA,"hr"\n'
    ), recommended=True)
    assert report["status"] == "reported" and report["interval_time_unit"] == "hr"
    assert [(r["parameter"], r["value"], r["unit"]) for r in report["records"]] == [
        ("auclast", 4, "hr*ng/mL"), ("cmax", 2, "ng/mL"), ("tmax", 0, "hr"),
        ("tlast", 7.75, "hr"), ("tfirst", 0, "hr"),
    ]


@pytest.mark.parametrize(("extra_fields", "suffix"), [
    (",exclude", ""), (",Exclude,occasion", ",NA"), (",exclude,candidate_id", ","),
    (",exclude", ",NA,extra"), (",exclude", ',"'), (",exclude", ',"NA"broken'),
    (",exclude,Exclude", ",NA,withheld"), (",EXCLUDE, exclude ", ",withheld,"),
])
def test_malformed_or_ambiguous_rows_cannot_lose_an_exclusion(table, extra_fields, suffix):
    report = _read(table, f"{HEADER}{extra_fields}\n{PEAK}{suffix}\n", recommended=False)
    assert report["status"] == "untested" and report["blocker"]
    assert "records" not in report


def test_excluded_and_missing_time_estimates_remain_separate_from_valid_rows(table):
    report = _read(table, (
        f"{HEADER},Exclude\n{PEAK},NA\n"
        'sample,S1,0.25,+Inf,tfirst,0,hr,"excluded, see note"\n'
        "sample,S1,0.25,Inf,tlast,NA,NA,\n"
    ), recommended=False)
    assert report["status"] == "partial" and report["excluded_count"] == 2
    peak, first, last = report["records"]
    assert peak["value"] == 0 and peak["unit"] == "ng/mL"
    assert (first["parameter"], first["exclusion"]) == ("tfirst", "excluded, see note")
    assert (last["parameter"], last["exclusion"]) == ("tlast", "missing native estimate")
    assert all("value" not in row and "unit" not in row for row in (first, last))


@pytest.mark.parametrize("row", [
    f"{PEAK},other,", f"{PEAK},sample,withheld", "sample,S1,0.25,Inf,tlast,NaN,hr,sample,NA",
])
def test_unmatched_or_wholly_excluded_rows_are_untested(table, row):
    report = _read(table, f"{HEADER},candidate_id,EXCLUDE\n{row}\n", recommended=False)
    assert report["status"] == "untested" and report["blocker"]
    assert all("value" not in item for item in report.get("records", ()))


@pytest.mark.parametrize("column", ["Treatment", "occasion", "TRT", "OCC", "treatment_id", "Occasion_ID"])
def test_parameters_must_share_declared_context_within_a_subject_interval(table, column):
    report = _read(table, (
        f"{HEADER},{column}\n{PEAK},first\n"
        "sample,S1,0.250,+Inf,tlast,4,hr,second\n"
    ), recommended=False)
    assert report["status"] == "untested" and "Ambiguous" in report["blocker"]


def test_context_is_scoped_to_matching_candidate_subject_and_interval(table):
    report = _read(table, (
        f"{HEADER},Treatment,Occasion,candidate_id\n{PEAK},a,1,sample\n"
        "sample,S1,0.25,Inf,tfirst,0,hr,a,1,sample\n"
        "sample,S1,0.25,Inf,tfirst,1,hr,b,2,other\n"
        "sample,S2,0.25,Inf,tfirst,2,hr,b,2,sample\n"
        "sample,S1,0,0.25,tfirst,0,hr,b,3,sample\n"
    ), recommended=True)
    assert report["status"] == "reported"
    assert [(r["subject"], r["start"], r["value"]) for r in report["records"]] == [
        ("S1", 0.25, 0), ("S1", 0.25, 0), ("S2", 0.25, 2), ("S1", 0, 0),
    ]
