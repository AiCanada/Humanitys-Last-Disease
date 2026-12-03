"""Real table layouts, a published tcplfit2 reference curve and live optional assay packages."""

import csv
import json

import pytest

from rfproteina.disease.catalogue_assays import SCREENS, copairs, tcplfit2, thunor
from rfproteina.disease.catalogue_screen import InputError


def _write(path, headers, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(headers.split())
        writer.writerows(rows)


def _curve(tmp_path, method="hill", hitcall=0.956021717218218, ac50=2.2159108634366,
           conc="0.03|0.1|0.3|1|3|10|30|100", resp="0|0.2|0.1|0.4|0.7|0.9|0.6|1.2",
           above=1):
    # Numbers from USEPA's tcplfit2 vignette, concRespCore example 1.
    _write(tmp_path / "curves.tsv",
           "name assay fit_method cutoff n_gt_cutoff hitcall ac50 conc resp rmse top_over_cutoff errfun",
           [("A", "assay1", method, 1, above, hitcall, ac50, conc, resp, 0.175, 1.158, "dt4")])
    return {"candidate_id": "A", "result_file": "curves.tsv", "assay_id": "assay1", "concentration_unit": "uM"}


def test_tcplfit2_vignette_and_assay_matching(tmp_path):
    manifest = _curve(tmp_path)
    actual = tcplfit2(tmp_path, manifest)
    assert actual["status"] == "reported"
    assert actual["observations"] == 8 and actual["concentration_range"] == [0.03, 100]
    assert actual["hitcall"] == pytest.approx(0.956021717218218)
    assert actual["source_activity_call"] == "unknown"
    assert actual["ac50"] == pytest.approx(2.2159108634366)
    for foreign in ({"candidate_id": "B"}, {"assay_id": "assay2"}):
        with pytest.raises(InputError, match="matching"):
            tcplfit2(tmp_path, manifest | foreign)


def test_tcplfit2_preserves_source_inactive_call_for_in_range_ac50(tmp_path):
    # EPA's tcplfit2 vignette, Continuous Hitcalls to Activity Calls, row TP0001366A04.
    # The native wide example uses spid; the local export maps it to name and supplies its assay.
    # https://usepa.r-universe.dev/tcplfit2/doc/tcplfit2-vignette.html
    concentrations = "33.3|33.3|11.1|11.1|3.7|3.7|1.2|1.2|0.412|0.412|0.138|0.138"
    responses = (
        "14.241588492206|19.1216673578058|-3.07891005142325|7.41168525453178|-0.820165219082611|"
        "-12.1418077561676|-22.3145448053283|-35.4842551108272|-20.8913650574489|-13.3480046597061|"
        "-20.0477993163153|-9.30803670622222|13.206034965252|18.3599964502708|4.17372718383475|"
        "-0.0737962667919195|-5.93594175179967|-5.54182548769889|-20.2069872072094|-11.4178462374255|"
        "-25.7804936168726|-6.72059356652579|-22.4398977513081|-12.3721483402333"
    )
    row = ("TP0001366A04", "ACEA_AR_agonist_80hr", "poly1", 49.2830638452227, 0, 1.56536710902145e-9,
           16.65, f"{concentrations}|{concentrations}", responses, 14.8933395805865, 0.285116813596597, "dt4", 0)
    _write(tmp_path / "curves.tsv",
           "name assay fit_method cutoff n_gt_cutoff hitcall ac50 conc resp rmse top_over_cutoff errfun hitb", [row])
    result = tcplfit2(tmp_path, {
        "candidate_id": row[0], "result_file": "curves.tsv", "assay_id": row[1], "concentration_unit": "uM",
    })
    assert result["status"] == "reported"
    assert result["source_activity_call"] == "inactive"
    assert result["observations_over_cutoff"] == 0 and result["observations"] == 24
    assert result["hitcall"] == row[5] and result["ac50"] == 16.65
    assert result["concentration_range"] == [0.138, 33.3]
    assert "classified this series as inactive" in result["ac50_context"]


@pytest.mark.parametrize(("hitb", "activity"), [
    ("1", "active"), ("0.0", "inactive"), ("NA", "unknown"), ("", "unknown"), ("0.65", None),
])
def test_tcplfit2_uses_supplied_call_at_any_continuous_score(tmp_path, hitb, activity):
    manifest = _curve(tmp_path, hitcall=0.65)
    table = tmp_path / "curves.tsv"
    lines = table.read_text().splitlines()
    table.write_text(f"{lines[0]}\thitb\n{lines[1]}\t{hitb}\n")
    if activity is None:
        with pytest.raises(InputError, match="hitb"):
            tcplfit2(tmp_path, manifest)
    else:
        assert tcplfit2(tmp_path, manifest)["source_activity_call"] == activity


def test_tcplfit2_flat_is_a_reported_native_result_and_failed_fit_is_untested(tmp_path):
    manifest = _curve(tmp_path, "cnst", 0, "NA", "1|2|3", "0|0|0", 0)
    result = tcplfit2(tmp_path, manifest)
    assert result["status"] == "reported" and result["hitcall"] == 0 and result["ac50"] is None
    assert "Flat curve" in result["ac50_context"]
    zero = tcplfit2(tmp_path, _curve(tmp_path, hitcall=0))
    assert zero["ac50"] is not None and "zero" in zero["ac50_context"]
    extrapolated = tcplfit2(tmp_path, _curve(tmp_path, ac50=200))
    assert "outside" in extrapolated["ac50_context"]
    assert tcplfit2(tmp_path, _curve(tmp_path, "none", 0, "NA"))["status"] == "untested"
    with pytest.raises(InputError, match="paired measured"):
        tcplfit2(tmp_path, _curve(tmp_path, conc="1|2|3", resp="0|0"))
    # Upstream counts observations above the cutoff, including multiple replicates at one concentration.
    assert tcplfit2(tmp_path, _curve(tmp_path, conc="1|1|2|2", resp="2|2|2|0", above=3))[
        "observations_over_cutoff"
    ] == 3


def test_copairs_measures_cross_plate_retrieval_with_negatives(tmp_path):
    pytest.importorskip("copairs")
    rows = [
        ("A", "c", "p1", "A01", 1, 0), ("A", "c", "p2", "A01", 0.99, 0.01),
        ("B", "c", "p1", "B01", 0, 1), ("B", "c", "p2", "B01", 0.01, 0.99),
        ("B", "other", "p1", "B01", 1000, 1000),
    ]
    headers = "candidate_id condition_id plate_id well_id area texture"
    _write(tmp_path / "profiles.tsv", headers, rows)
    manifest = {"candidate_id": "A", "profiles_file": "profiles.tsv", "condition_id": "c",
                "feature_columns": ["area", "texture"]}
    result = copairs(tmp_path, manifest)
    assert result["status"] == "reported"
    assert result["mean_average_precision"] == pytest.approx(1.0)
    assert result["scored_candidate_profiles"] == result["comparison_profiles"] == 2
    assert result["tool_version"]
    # Swapping profiles on the second plate makes unrelated cross-plate wells rank first.
    _write(tmp_path / "profiles.tsv", headers, [rows[0], (*rows[1][:4], 0, 1),
                                               rows[2], (*rows[3][:4], 1, 0)])
    assert copairs(tmp_path, manifest)["mean_average_precision"] == pytest.approx(0.5)
    _write(tmp_path / "profiles.tsv", headers, [rows[0], rows[2]])
    with pytest.raises(InputError, match="distinct plates"):
        copairs(tmp_path, manifest)
    _write(tmp_path / "profiles.tsv", headers, rows + [rows[0]])
    with pytest.raises(InputError, match="distinct plate"):
        copairs(tmp_path, manifest)


def test_thunor_reports_measured_growth_and_matched_controls(tmp_path):
    pytest.importorskip("thunor")
    rows = []
    for well, drug, dose, double_hours in (("A1", "A", 1e-6, 48), ("B1", "", 0, 24), ("C1", "B", 1e-6, 12)):
        for t in (0, 24, 48, 72, 96):
            rows.append(("p1", well, "cells", drug, dose, "M", t, 100 * 2 ** (t / double_hours)))
    headers = "upid well cell.line drug1 drug1.conc drug1.units time cell.count"
    _write(tmp_path / "counts.tsv", headers, rows)
    manifest = {"candidate_id": "A", "cell_line": "cells", "plate_id": "p1",
                "concentration_molar": 1e-6, "counts_file": "counts.tsv"}
    result = thunor(tmp_path, manifest)
    assert result["status"] == "reported"
    assert result["treated_wells"] == result["control_wells"] == 1
    assert result["timepoints_per_well_range"] == [5, 5] and result["two_timepoint_wells"] == 0
    assert result["treated_median_doublings_per_hour"] == pytest.approx(1 / 48)
    assert result["control_median_doublings_per_hour"] == pytest.approx(1 / 24)
    assert result["tool_version"]
    with pytest.raises(InputError, match="matched zero-dose"):
        thunor(tmp_path, manifest | {"candidate_id": "unknown"})
    _write(tmp_path / "counts.tsv", headers, rows + [rows[0]])
    with pytest.raises(InputError, match="Duplicate"):
        thunor(tmp_path, manifest)
    # The letter/number spelling denotes the same physical well.
    _write(tmp_path / "counts.tsv", headers, rows + [("p1", "a01", "cells", "B", 1e-6, "M", 120, 200)])
    with pytest.raises(InputError, match="changes cell line, treatment"):
        thunor(tmp_path, manifest)


def test_negative_thunor_rate_can_accompany_a_higher_final_count(tmp_path):
    from rfproteina.disease import screen_board

    pytest.importorskip("thunor")
    treated = [10, 160, 80, 40, 20]
    control = [10, 20, 40, 80, 160]
    rows = []
    for well, label, dose, counts in (("A1", "A", 1e-6, treated), ("B1", "", 0, control)):
        for step, count in enumerate(counts):
            rows.append(("p1", well, "cells", label, dose, "M", step * 24, count))
    _write(tmp_path / "counts.tsv", "upid well cell.line drug1 drug1.conc drug1.units time cell.count", rows)
    result = thunor(tmp_path, {"candidate_id": "A", "cell_line": "cells", "plate_id": "p1",
                               "concentration_molar": 1e-6, "counts_file": "counts.tsv"})
    assert treated[-1] > treated[0]
    assert result["treated_median_doublings_per_hour"] == pytest.approx(-1 / 24)
    reading = " ".join(screen_board.catalogue_result_lines("thunor", result))
    assert "fitted time windows" in reading and "first and last counts" in reading


@pytest.mark.parametrize(("key", "invalid", "message"), [
    ("tcplfit2", {"assay_id": "assay1", "concentration_unit": "pIC50"}, "concentration unit"),
    ("copairs", {"condition_id": "c", "feature_columns": ["plate_id"]}, "feature column"),
    ("thunor", {"cell_line": "cells", "plate_id": "p1", "concentration_molar": 0}, "positive"),
])
def test_assay_settings_block_readiness_without_loading_provider(tmp_path, key, invalid, message):
    screen = next(item for item in SCREENS if item.key == key)
    (tmp_path / "input.tsv").write_text("header\n", encoding="utf-8")
    manifest = {"candidate_id": "A", screen.files[0]: "input.tsv", **invalid}
    (tmp_path / screen.manifest_name).write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(InputError, match=message):
        screen.inputs(tmp_path, "A")
