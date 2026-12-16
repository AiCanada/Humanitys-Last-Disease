"""CREST receipt fixtures test parsing and replay only. They are not generation examples."""

from __future__ import annotations

import json
from copy import deepcopy

import pytest

from rfproteina.disease import crest, mcp_api, screen_panel
from rfproteina.disease import screen_decisions as sd


def _fixture(n=1, rejected=0, omitted=0):
    coordinates = tuple((float(i), 0.0, 0.0) for i in range(4))
    return {
        **crest._base(), "candidate_id": "A1", "structure_sha256": "a" * 64,
        "status": "partial" if rejected or omitted else "complete", "elements": ("C",) * 4,
        "rejected_conformers": rejected, "omitted_conformers": omitted,
        "conformers": [
            {"rank": i + 1, "energy_hartree": -50.0 + i / 8, "relative_energy_kcal_mol": i / 8 * 627.509474,
             "coordinates_angstrom": coordinates} for i in range(n)
        ],
    }


def _selection(report, rows):
    return {"selected": ["crest"], "attempted": ["crest"], "prepared_measurements": {"crest": report},
            "candidate_decisions": {"crest": rows}}


@pytest.mark.parametrize(("count", "rejected", "omitted"), [(1, 0, 0), (3, 0, 0), (1, 2, 0), (32, 1, 2015)])
def test_raw_and_projected_energies_replay_only_as_measurements(count, rejected, omitted):
    raw = _fixture(count, rejected, omitted)
    rows = sd.evaluate("crest", raw, example="A1")
    row, = rows
    assert (row["decision"], row["basis"], row["endpoint"]) == ("undecided", "none", crest.ENDPOINT)
    reading = sd.display_reason("crest", row)
    assert f"retained {count}, rejected {rejected}, omitted {omitted}" in reading
    assert "-50.0 Hartree" in reading and f"{(count - 1) / 8 * 627.509474} kcal/mol" in reading
    assert "SHA-256" not in reading
    assert not sd.evaluate("crest", raw, example="A2")
    selection = _selection(json.loads(json.dumps(raw)), rows)
    saved = {"method_selection": selection}
    assert sd.recorded(saved) == {"crest": rows}
    assert reading in sd.format_lines(saved)[0]
    projected = mcp_api._method_selection_view(selection, saved)
    assert projected["candidate_decisions"] == {"crest": rows}
    assert sd.recorded({"method_selection": projected}) == {"crest": rows}
    public = projected["prepared_measurements"]["crest"]
    assert public == screen_panel._redact_fresh_assay("crest", raw) == crest.report_view(raw)
    assert "coordinates_angstrom" not in json.dumps(public) and "elements" not in public
    assert sd.replay("crest", public, rows) == rows
    assert not sd.replay("crest", public, [dict(row, decision="pass", basis="approved")])


def test_replay_checks_the_whole_energy_table_and_identity_even_if_the_span_is_unchanged():
    report = _fixture(3)
    saved = sd.evaluate("crest", report)
    assert saved
    edited = deepcopy(report)
    edited["conformers"][1].update(energy_hartree=-50.0, relative_energy_kcal_mol=0.0)
    for changed in (edited, dict(report, candidate_id="A2"), dict(report, structure_sha256="a" * 63 + "1")):
        assert sd.evaluate("crest", changed)
        assert not sd.replay("crest", changed, saved)
        assert not sd.replay("crest", crest.report_view(changed), saved)


@pytest.mark.parametrize(("field", "bad"), [
    ("method", "crest"), ("release", "0"), ("executable_sha256", "0" * 64), ("endpoint", "another"),
    ("environment", "solution"), ("structure_sha256", "bad"), ("candidate_id", ""), ("status", "partial"),
    ("rejected_conformers", False), ("omitted_conformers", 1), ("rejected_conformers", -1),
    ("corpus_provenance", {}), ("blocker", "crest_provider_failure"), ("scope", "other"),
    ("elements", ["C"] * 3), ("elements", ["C", "C", "C", "H"]), ("elements", ["C", "C", "C", []]),
    ("conformers", []),
])
def test_unsupported_or_inconsistent_receipts_have_no_reading(field, bad):
    report = _fixture()
    rows = sd.evaluate("crest", report)
    report[field] = bad
    assert not sd.evaluate("crest", report)
    selection = _selection(report, rows)
    projected = mcp_api._method_selection_view(selection, {"method_selection": selection})
    assert "candidate_decisions" not in projected


@pytest.mark.parametrize(("field", "bad"), [
    ("rank", True), ("rank", 2), ("energy_hartree", float("nan")), ("relative_energy_kcal_mol", 1.0),
    ("relative_energy_kcal_mol", False), ("coordinates_angstrom", None), ("coordinates_angstrom", [(0, 1)] * 4),
    ("coordinates_angstrom", [(0, 1, 2)] * 3), ("coordinates_angstrom", [(0, True, 0)] * 4),
    ("coordinates_angstrom", [(0, 0, float("inf"))] * 4), ("unrecognized", 1),
])
def test_invalid_frame_cannot_survive_raw_replay(field, bad):
    report = _fixture()
    report["conformers"][0][field] = bad
    assert not sd.evaluate("crest", report)


def test_private_fields_are_all_or_none_and_masked_nominations_lose_their_reading():
    report = _fixture()
    public = crest.report_view(report)
    assert not sd.evaluate("crest", dict(public, elements=report["elements"]))
    assert not sd.evaluate("crest", dict(public, conformers=report["conformers"]))
    assert not sd.evaluate("crest", dict(crest._base(), blocker="crest_provider_failure"))
    report["candidate_id"] = "A" * 24
    rows = sd.evaluate("crest", report)
    assert rows
    selection = _selection(report, rows)
    projected = mcp_api._method_selection_view(selection, {"method_selection": selection})
    assert "candidate_decisions" not in projected
    assert "A" * 24 not in json.dumps(projected)
    assert projected["prepared_measurements"]["crest"]["candidate_id_withheld"]
