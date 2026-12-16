"""SCScore measurements and saved comparison ranks using the pinned local release."""

import json
import math
import re
from copy import deepcopy

import pytest

from rfproteina.disease import screen_decisions as sd
from rfproteina.disease import scscore, scscore_model
from tests.test_disease_scscore import _comparison, _table

METHOD = scscore.METHOD_ID
ENDPOINT = "synthetic_complexity"


@pytest.fixture(scope="module")
def reports(tmp_path_factory):
    if not scscore_model.weights_path().is_file():
        pytest.skip("The pinned SCScore checkpoint is unavailable locally.")
    assert scscore_model.installed()
    directory = tmp_path_factory.mktemp("scscore")
    _table(directory, [("a", "CCO"), ("alias", "[CH3:7][CH2:1]O"), ("b", "c1ccccc1")])
    _comparison(directory, ["b", "alias", "a"])
    complete = scscore.measure(directory)
    named = scscore.measure(directory, "alias")
    _comparison(directory, ["b", "missing", "a"])
    partial = scscore.measure(directory)
    return {"complete": complete, "named": named, "partial": partial}


def _saved(report, rows, example=None):
    selection = {
        "selected": [METHOD], "attempted": [METHOD], "prepared_measurements": {METHOD: report},
        "candidate_decisions": {METHOD: rows},
    }
    if example is not None:
        selection["candidate_id"] = example
    return {"method_selection": selection}


@pytest.mark.parametrize(("case", "example"), [("complete", None), ("named", "alias"), ("partial", None)])
def test_scores_keep_full_precision_and_only_complete_groups_show_ranks(reports, case, example):
    report = deepcopy(reports[case])
    assert report["status"] == ("partial" if case == "partial" else "scored")
    assert report["provider"]["weights_sha256"] == scscore_model.SHA256
    samples = report["samples"]
    if case == "complete":
        assert [s["comparison_rank"] for s in samples] == [2, 1, 1]
        assert samples[1]["compound_id"] == samples[2]["compound_id"]
    else:
        assert all("comparison_rank" not in s for s in samples)
    if case == "partial":
        assert report["scored"] == 2 and samples[1]["blocker"] == "candidate_missing_from_table"

    rows = sd.evaluate(METHOD, report, example=example)
    by_name = {row["candidate_id"]: row for row in rows}
    assert len(by_name) == len(rows)
    assert set(by_name) <= {s["candidate_id"] for s in samples}
    assert all((row["decision"], row["basis"]) == ("undecided", "none") for row in rows)
    for sample in samples:
        if sample["status"] == "scored":
            row = by_name[sample["candidate_id"]]
            assert row["endpoint"] == ENDPOINT
            reading = sd.display_reason(METHOD, row)
            assert str(sample["scscore"]) in reading
            if case == "complete":
                assert re.search(rf"\brank\D*{sample['comparison_rank']}\b", reading, re.IGNORECASE)
    if case != "complete":
        assert all("rank" not in sd.display_reason(METHOD, row).lower() for row in rows)
    assert sd.replay(METHOD, report, rows, example=example) == rows
    stored = json.loads(json.dumps(_saved(report, rows, example)))
    assert sd.recorded(stored) == {METHOD: rows}
    stored["method_selection"]["candidate_decisions"][METHOD][0].update(decision="pass", basis="approved")
    assert not sd.recorded(stored)


@pytest.mark.parametrize(("case", "example"), [("complete", "a"), ("named", "a"), ("partial", "b")])
def test_scoped_request_cannot_reuse_a_group_or_a_different_member(reports, case, example):
    report = reports[case]
    rows = sd.evaluate(METHOD, report, example="alias" if case == "named" else None)
    assert rows and not sd.evaluate(METHOD, report, example=example)
    assert not sd.replay(METHOD, report, rows, example=example)
    assert not sd.recorded(_saved(report, rows, example))


@pytest.mark.parametrize(("section", "field", "bad"), [
    ("report", "method", METHOD), ("report", "endpoint", "other"), ("report", "unit", "percentile"),
    ("report", "scale", [0, 5]), ("report", "scope", "candidate"), ("report", "candidate_scope_unverified", True),
    ("report", "status", "partial"), ("report", "comparison_size", 4), ("report", "attempted", 2),
    ("report", "scored", 2), ("report", "corpus_provenance", {}), ("report", "provider", None),
    ("provider", "revision", "0" * 40), ("provider", "weights_sha256", "0" * 64),
    ("provider", "model", "other"), ("provider", "fingerprint", {}),
    ("sample", "candidate_id", "alias"), ("sample", "compound_id", "invalid"), ("sample", "method", METHOD),
    ("sample", "scscore", True), ("sample", "scscore", math.nan), ("sample", "scscore", math.inf),
    ("sample", "scscore", 0.99), ("sample", "scscore", 5.01), ("sample", "scscore", "1.2"),
    ("sample", "comparison_rank", 1), ("sample", "comparison_rank", 3), ("sample", "comparison_rank", 2.0),
])
def test_invalid_measurements_or_provider_identity_cannot_support_the_comparison(reports, section, field, bad):
    report = deepcopy(reports["complete"])
    saved = sd.evaluate(METHOD, report)
    parts = {"report": report, "provider": report["provider"], "sample": report["samples"][0]}
    parts[section][field] = bad
    assert not sd.evaluate(METHOD, report)
    assert not sd.replay(METHOD, report, saved)


@pytest.mark.parametrize("field", ["candidate_id", "compound_id", "scscore", "comparison_rank"])
def test_missing_member_evidence_cannot_be_inferred_from_its_alias(reports, field):
    report = deepcopy(reports["complete"])
    del report["samples"][1][field]
    assert not sd.evaluate(METHOD, report)


@pytest.mark.parametrize("case", ["named", "partial"])
def test_forged_rank_on_a_non_comparison_is_rejected(reports, case):
    report = deepcopy(reports[case])
    example = "alias" if case == "named" else None
    saved = sd.evaluate(METHOD, report, example=example)
    report["samples"][0]["comparison_rank"] = 1
    assert not sd.evaluate(METHOD, report, example=example)
    assert not sd.replay(METHOD, report, saved, example=example)


def test_changed_scores_cannot_reuse_the_same_rank_or_disagree_across_aliases(reports):
    report = deepcopy(reports["complete"])
    saved = sd.evaluate(METHOD, report)
    member = report["samples"][0]
    member["scscore"] = math.nextafter(member["scscore"], 5.0)
    assert not sd.replay(METHOD, report, saved)
    assert not sd.recorded(_saved(report, saved))
    # Keep the dense ranks consistent so a disagreement between aliases is the only remaining error.
    report = deepcopy(reports["complete"])
    top, alias, original = report["samples"]
    alias["scscore"] = top["scscore"]
    alias["comparison_rank"] = top["comparison_rank"]
    assert alias["compound_id"] == original["compound_id"]
    assert not sd.evaluate(METHOD, report)


def test_already_resolved_comparison_has_no_model_measurements(tmp_path):
    _comparison(tmp_path, ["a", "b"], {
        "resolves_comparison": True, "verified_route_ref": "ELN-418", "procurement_costs_ref": "QUOTE-27",
    })
    report = scscore.measure(tmp_path)
    assert report["status"] == "skipped" and not report["samples"]
    assert not sd.evaluate(METHOD, report)
