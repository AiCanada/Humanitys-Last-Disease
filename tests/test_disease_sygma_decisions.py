"""SyGMa availability on controlled test fixtures, separate from real benchmark evidence."""

from copy import deepcopy

import pytest

from rfproteina.disease import ligand_metabolites as lm
from rfproteina.disease import mcp_api, screen_board, screen_panel, screen_selection, sygma_results
from rfproteina.disease import screen_decisions as sd
from rfproteina.disease import sygma_engine as engine
from tests.test_disease_ligand_metabolites import _toy


@pytest.fixture(autouse=True)
def _fixture_worker(monkeypatch):
    def run(smiles, phase1, phase2):
        key = engine.structure_id(smiles)
        if smiles == "CC":
            return {"compound_id": key, "status": "untested", "blocker": "sygma_parent_timeout", "products": []}
        return {
            "compound_id": key,
            "provider": {
                "rule_release": "1.1.0", "device": "cpu", "rule_sha256": dict(engine.RULE_HASHES),
                "rules_per_phase": {"phase1": 148, "phase2": 27},
            },
            **engine._enumerate(smiles, phase1, phase2, _toy()),
        }

    monkeypatch.setattr(lm, "_run", run)


def _report(*nominations, source="candidate_table"):
    return lm.profile(nominations, source=source)


def _record(report, rows, name=None):
    selection = {"selected": ["sygma"], "attempted": ["sygma"], "candidate_decisions": {"sygma": rows}}
    if name is not None:
        selection["candidate_id"] = name
    return {"method_selection": selection, "sygma": report}


@pytest.mark.parametrize(("drawing", "count", "verdict"), [("[12CH4]", 3, "pass"), ("C", 0, "fail")])
def test_both_outcomes_are_completed_and_public_views_keep_the_decision_only(drawing, count, verdict):
    report = _report(("first", drawing))
    original = deepcopy(report)
    rows = sd.evaluate("sygma", report, example="first")
    result, = rows
    assert report["status"] == "complete" and report["screened_parents"] == 1 and report["ranked_products"] == count
    assert result["endpoint"] == "sygma_prediction_availability"
    assert result["decision"] == verdict and result["basis"] == "approved"
    saved = _record(report, rows, "first")
    assert sd.recorded(saved) == {"sygma": rows}
    assert verdict in sd.format_lines(saved)[0]
    assert f'data-decision="{verdict}"' in screen_board.catalogue_snapshot_html(saved)
    public = mcp_api._verdict(saved, include_record=True)
    for view in (public, public["record"]):
        assert view["method_selection"]["candidate_decisions"] == {"sygma": rows}
        assert "structures" not in view["sygma"]
        assert sygma_results.visible_report(report, view["sygma"])
        assert not sd.evaluate("sygma", view["sygma"])
    assert report == original
    assert not sd.recorded(_record(report, [dict(result, reason="stale")]))
    assert not sd.recorded(_record(report, []))
    assert not sd.recorded(_record(report, rows, "other"))
    assert not sd.replay("sygma", report, rows, example="different")


def test_mixed_batch_uses_parent_ids_not_order_and_keeps_aliases_and_errors():
    report = _report(("one", "[12CH4]"), ("other", "C"), ("same", "[12CH4]"), ("timeout", "CC"),
                     ("invalid", "CC.C"), ("dup", "CCC"), ("dup", "CCCC"))
    report["parents"].reverse()
    assert report["status"] == "partial" and report["unique_parents"] == 3
    rows = sd.evaluate("sygma", report)
    assert {r["candidate_id"]: r["decision"] for r in rows} == {
        "one": "pass", "other": "fail", "same": "pass", "timeout": "undecided", "invalid": "undecided",
    }
    assert not sd.evaluate("sygma", report, example="one")
    assert all(r["basis"] == "none" for r in rows if r["decision"] == "undecided")
    assert sd.recorded(_record(report, rows)) == {"sygma": rows}


@pytest.mark.parametrize("blocker", [
    "sygma_worker_failed", "sygma_parent_timeout", "sygma_state_budget", "sygma_rule_archive_unavailable",
    "sygma_invalid_worker_report", "sygma_dependency_unavailable",
])
def test_errors_and_limits_are_never_an_absence_of_predictions(blocker):
    report = _report(("one", "CC"))
    report["parents"][0]["blocker"] = report["blocker"] = blocker
    assert not report["screened_parents"]
    row, = sd.evaluate("sygma", report)
    assert row["decision"] == "undecided" and row["basis"] == "none"
    bad_input = _report(("one", "CC.C"))
    row, = sd.evaluate("sygma", bad_input)
    assert row["decision"] == "undecided"


def test_filtered_products_can_leave_a_completed_search_empty():
    report = _report(("one", "C"))
    parent, = report["parents"]
    parent.update(size_filtered_structures=1, counts={"reaction_matches": 2, "unsanitizable_fragments": 0})
    row, = sd.evaluate("sygma", report)
    assert row["decision"] == "fail" and "no eligible products" in row["reason"]


@pytest.mark.parametrize(("field", "value"), [
    ("method", "wrong"), ("endpoint", "other"), ("corpus_provenance", {}), ("source", "run_ligand"),
    ("scenario", {"phase1_cycles": True, "phase2_cycles": 1}), ("candidate_scope_unverified", True),
    ("candidate_id", "other"), ("input_warning", "conflict"), ("status", "partial"), ("provider", {}),
    ("attempted", True), ("unique_parents", 2), ("screened_parents", 0), ("ranked_products", 1),
    ("parents_without_products", False), ("blocker", "sygma_worker_failed"), ("parents", []),
    ("structures", {}), ("inputs", [{"candidate_id": "one", "compound_id": "unverified"}]),
])
def test_malformed_summary_cannot_create_an_availability_failure(field, value):
    report = _report(("one", "C"))
    rows = sd.evaluate("sygma", report)
    report[field] = value
    assert not sd.evaluate("sygma", report)
    assert not sd.recorded(_record(report, rows))


def test_ranking_and_structure_checks_apply_to_complete_results():
    original = _report(("one", "[12CH4]"))
    rows = sd.evaluate("sygma", original)
    for field, value in (("rank", 3), ("path_score", float("nan")), ("exact_mass_da", 10**400),
                         ("product_id", "unknown"), ("pathway", []), ("pathway", [None]), ("method", "other")):
        report = deepcopy(original)
        report["parents"][0]["products"][0][field] = value
        assert not sd.replay("sygma", report, rows)
    for field, value in (("status", "no_products"), ("products", []), ("method", "other"),
                         ("counts", {}), ("size_filtered_structures", False), ("blocker", "error")):
        report = deepcopy(original)
        report["parents"][0][field] = value
        assert not sd.evaluate("sygma", report)
    report = deepcopy(original)
    report["structures"][report["inputs"][0]["compound_id"]] = "foreign"
    assert not sd.replay("sygma", report, rows)
    report = deepcopy(original)
    report["provider"]["rule_sha256"]["phase2"] = "a" * 64
    assert not sd.replay("sygma", report, rows)


def test_empty_report_requires_attribution_and_provider_evidence():
    report = _report(("one", "C"))
    parent = report["parents"][0]
    for changed in (dict(parent, status="ranked"), dict(parent, blocker="error"), dict(parent, counts=None),
                    dict(parent, compound_id="unknown"), dict(parent, products=[{}])):
        assert not sd.evaluate("sygma", dict(report, parents=[changed]))
    assert not sd.evaluate("sygma", dict(report, parents=[parent, parent]))
    assert not sd.evaluate("sygma", {k: v for k, v in report.items() if k != "provider"})
    assert not sd.evaluate("sygma", dict(report, inputs=[dict(report["inputs"][0], blocker="error")]))
    single = _report(("run_ligand", "C"), source="run_ligand")
    assert sd.evaluate("sygma", single)[0]["decision"] == "fail"
    assert not sd.evaluate("sygma", single, example="run_ligand")
    assert sd.evaluate("sygma", _report(("name", "C"), source="sdf"), example="name")[0]["decision"] == "fail"


def test_deleted_ranking_cannot_masquerade_as_no_products():
    report = _report(("one", "[12CH4]"))
    parent, = report["parents"]
    parent.update(products=[], status="no_products")
    report.update(ranked_products=0, parents_without_products=1)
    assert not sd.evaluate("sygma", report)
    report = _report(("one", "C"))
    report["parents"][0]["counts"]["reaction_matches"] = engine.MAX_OUTCOMES + 1
    assert not sd.evaluate("sygma", report)


@pytest.mark.parametrize("name", ["first", "ACDEFGHIKLMNPQRST"])
def test_panel_and_saved_service_do_not_leak_a_redacted_decision(name, tmp_path, monkeypatch):
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    (tmp_path / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\n{name}\tC\n")
    (tmp_path / "sygma.json").write_text("{}")
    monkeypatch.setattr(screen_selection, "installations", lambda keys: dict.fromkeys(keys, True))
    row, = screen_panel.run(tmp_path, None, "explicit", ["sygma"])
    report = lm.screen_run(tmp_path, kind="ligand")
    decisions = sd.evaluate("sygma", report)
    assert decisions and "structures" not in row["measurement"]
    public = mcp_api._verdict(_record(report, decisions), include_record=True)
    expected = decisions if name == "first" else []
    assert row.get("candidate_decisions", []) == expected
    for view in (public, public["record"]):
        assert view["method_selection"].get("candidate_decisions", {}).get("sygma", []) == expected
