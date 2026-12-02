"""Check exact chemical-form and native outcome semantics of the offline Tox21 lookup."""

import json
import os
import sqlite3
from contextlib import closing

import pytest

from rfproteina.disease import tox21_interference as screen
from rfproteina.disease import tox21_reference as reference

rdkit = pytest.importorskip("rdkit")
BLUE = 720681
LUCIFERASE = 1224835


def _build(path):
    with closing(sqlite3.connect(path)) as db:
        db.executescript(reference.SCHEMA)
        db.executemany("INSERT INTO metadata VALUES (?,?)", [
            ("reference_version", "a" * 64), ("rdkit_version", rdkit.__version__),
            ("substance_projection_sha256", "c" * 64),
        ])
        db.executemany("INSERT INTO assays VALUES (?,?,?,?,?)", (
            (aid, "1.1", "b" * 64, label, 2) for aid, label in reference.ASSAYS.items()
        ))
        db.executemany("INSERT INTO samples VALUES (?,?)", [
            (10, reference.structure_key("O=C(O)C")), (11, reference.structure_key("CC(O)=O")),
            (12, reference.structure_key("C[C@H](O)C(=O)O.[Na+]")),
            (13, reference.structure_key("CC(O)C(=O)O")),
        ])
        db.executemany("INSERT INTO observations VALUES (?,?,?,?)", [
            (BLUE, 10, "Active", json.dumps([{"replicate": 1, "phenotype": "Fluorescent", "potency_um": 10}])),
            (BLUE, 11, "Inconclusive", json.dumps([{"replicate": 1, "phenotype": "Fluorescent", "potency_um": 14.1254}])),
            (LUCIFERASE, 11, "Inactive", "[]"), (BLUE, 12, "Inactive", "[]"), (BLUE, 13, "Inactive", "[]"),
        ])
        db.execute("INSERT INTO metadata VALUES ('content_sha256', ?)", (reference.content_digest(db),))
        db.commit()


@pytest.fixture
def local_reference(tmp_path, monkeypatch):
    path = tmp_path / "index.sqlite3"
    _build(path)
    with closing(sqlite3.connect(path)) as db:
        (logical_digest,) = db.execute("SELECT value FROM metadata WHERE name='content_sha256'").fetchone()
    assay_pins = {aid: ("b" * 64, "d" * 64, "1.1", 2) for aid in reference.ASSAYS}
    monkeypatch.setattr(screen.tox21_release, "RELEASE", "a" * 64)
    monkeypatch.setattr(screen.tox21_release, "ASSAY_PINS", assay_pins)
    monkeypatch.setattr(screen.tox21_release, "SUBSTANCE_SHA256", "c" * 64)
    monkeypatch.setattr(screen.tox21_release, "INDEX_CONTENT_SHA256", {rdkit.__version__: logical_digest})
    monkeypatch.setattr(reference, "index_path", lambda: path)
    return path


def _table(directory, *rows):
    (directory / screen.CANDIDATES_FILE).write_text(
        "candidate_id\tsmiles\n" + "".join(f"{name}\t{smiles}\n" for name, smiles in rows), encoding="utf-8"
    )


def test_separate_sample_calls_replicates_and_missing_conditions(tmp_path, local_reference):
    _table(tmp_path, ("acid", "CC(=O)O"))
    assert screen.installed()
    result = screen.run(tmp_path)
    assert result["status"] == "partial" and result["candidate_id"] == "acid"
    assert result["matched_sample_ids"] == [10, 11]
    assert result["reference_version"] == "a" * 64
    assert result["reference_content_sha256"] == screen.tox21_release.INDEX_CONTENT_SHA256[rdkit.__version__]
    assert result["rdkit_version"] == rdkit.__version__
    assert result["observed_conditions"] == 2 and result["total_conditions"] == 13
    conditions = {row["aid"]: row for row in result["conditions"]}
    blue = conditions[BLUE]
    assert blue["missing_sample_ids"] == [] and blue["revision"] == "1.1"
    assert [row["outcome"] for row in blue["observations"]] == ["Active", "Inconclusive"]
    assert blue["observations"][1]["replicates"] == [
        {"replicate": 1, "phenotype": "Fluorescent", "potency_um": 14.1254}
    ]
    luc = conditions[LUCIFERASE]
    assert luc["missing_sample_ids"] == [10] and luc["observations"] == [{"sid": 11, "outcome": "Inactive", "replicates": []}]
    assert conditions[720680]["missing_sample_ids"] == [10, 11] and not conditions[720680]["observations"]


@pytest.mark.parametrize("smiles", [
    "C[C@@H](O)C(=O)O.[Na+]", "C[C@H](O)C(=O)O", "CC(O)C(=O)O.[Na+]",
    "[13CH3][C@H](O)C(=O)O.[Na+]", "C[C@H](O)C(=O)[O-].[Na+]",
])
def test_close_graphs_cannot_inherit_a_result(tmp_path, local_reference, smiles):
    _table(tmp_path, ("related", smiles))
    result = screen.run(tmp_path)
    assert result["status"] == "untested" and result["matched_sample_ids"] == []
    assert "no exact" in result["blocker"]


def test_explicit_candidate_required_for_multi_input_and_duplicate_ids_rejected(tmp_path, local_reference):
    _table(tmp_path, ("one", "CC(=O)O"), ("two", "[Na+].C[C@H](O)C(=O)O"))
    assert "Choose one" in screen.run(tmp_path)["blocker"]
    assert screen.run(tmp_path, "two")["matched_sample_ids"] == [12]
    assert "no matching" in screen.run(tmp_path, "absent")["blocker"]
    _table(tmp_path, ("one", "CC(=O)O"), ("one", "C"))
    assert "more than once" in screen.run(tmp_path, "one")["blocker"]


def test_prepare_rejects_linked_or_unattributable_inputs(tmp_path):
    (tmp_path / "ligand_smiles.txt").write_text("CCO")
    with pytest.raises(screen.InputError, match="named candidate"):
        screen.prepare(tmp_path)
    _table(tmp_path, ("one", "*CC"))
    with pytest.raises(screen.InputError, match="molecular graph"):
        screen.prepare(tmp_path)
    linked = tmp_path / "linked"
    linked.mkdir()
    (linked / screen.CANDIDATES_FILE).symlink_to(tmp_path / screen.CANDIDATES_FILE)
    with pytest.raises(screen.InputError, match="regular"):
        screen.prepare(linked)


def test_source_atom_numbering_and_smiles_order_leave_chemical_identity_intact():
    assert reference.structure_key("[CH3:1]C(=O)[OH:2]") == reference.structure_key("OC(C)=O")


def test_change_after_lookup_drops_values_and_input_attestation(tmp_path, local_reference, monkeypatch):
    _table(tmp_path, ("one", "CC(=O)O"))
    original = screen._lookup

    def replacing(nomination):
        result = original(nomination)
        _table(tmp_path, ("one", "CCO"))
        return result

    monkeypatch.setattr(screen, "_lookup", replacing)
    result = screen.run(tmp_path, "one")
    assert result["status"] == "untested" and "changed" in result["blocker"]
    assert "conditions" not in result and "input_sha256" not in result


def test_reference_corruption_and_atomic_reinstallation(tmp_path, local_reference):
    _table(tmp_path, ("one", "CC(=O)O"))
    assert screen.installed()
    with closing(sqlite3.connect(local_reference)) as db:
        db.execute("UPDATE observations SET outcome='Active' WHERE outcome='Inconclusive'")
        db.commit()
    assert not screen.installed()
    assert "verification" in screen.run(tmp_path)["blocker"]
    new_index = tmp_path / "new.sqlite3"
    _build(new_index)
    os.replace(new_index, local_reference)
    assert screen.installed() and screen.run(tmp_path)["status"] == "partial"


def test_reference_with_missing_assay_cannot_report(tmp_path, local_reference):
    with closing(sqlite3.connect(local_reference)) as db:
        db.execute("DELETE FROM assays WHERE aid=720680")
        db.execute("UPDATE metadata SET value=? WHERE name='content_sha256'", (reference.content_digest(db),))
        db.commit()
    _table(tmp_path, ("one", "CC(=O)O"))
    assert not screen.installed()
    assert screen.run(tmp_path)["status"] == "untested"


def test_changed_payload_cannot_report_with_original_sqlite_header(tmp_path, local_reference):
    _table(tmp_path, ("one", "CC(=O)O"))
    assert screen.run(tmp_path)["status"] == "partial"
    stamp = local_reference.stat()
    previous = local_reference.read_bytes()
    modified = previous.replace(b"Inconclusive", b"InconclusivX", 1)
    assert modified != previous and modified[:100] == previous[:100]
    local_reference.write_bytes(modified)
    os.utime(local_reference, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    assert screen.run(tmp_path)["status"] == "untested"


def test_unspecified_stereo_is_explained_only_for_an_exact_match(tmp_path, local_reference):
    _table(tmp_path, ("form", "CC(O)C(=O)O"))
    assert "unspecified" in screen.run(tmp_path)["identity_note"]
    _table(tmp_path, ("form", "C[C@H](O)C(=O)O"))
    assert screen.run(tmp_path)["status"] == "untested"


def test_self_consistent_index_with_modified_measurements_fails_external_release_check(tmp_path, local_reference):
    _table(tmp_path, ("one", "CC(=O)O"))
    with closing(sqlite3.connect(local_reference)) as db:
        db.execute("UPDATE observations SET outcome='Active' WHERE outcome='Inconclusive'")
        db.execute("UPDATE metadata SET value=? WHERE name='content_sha256'", (reference.content_digest(db),))
        db.commit()
    assert not screen.installed() and screen.run(tmp_path)["status"] == "untested"


def test_named_ligand_from_cli_mcp_and_reopened_picker(tmp_path, local_reference, monkeypatch):
    from rfproteina.disease import catalogue_history, cli, mcp_api, screen_selection, ui

    method = screen.METHOD_ID
    (tmp_path / "generation.json").write_text('{"binder_kind":"ligand"}')
    _table(tmp_path, ("acid", "CC(=O)O"), ("unmatched", "CCO"))
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    # Keep the integration test independent of unrelated screening installations.
    discover = screen_selection.installations
    monkeypatch.setattr(screen_selection, "installations", lambda keys=None: discover({method}))
    assert cli.main(["--screen", str(tmp_path), "--screen-method", method, "--screen-candidate", "acid",
                     "--log-file", str(tmp_path / "cli.log")]) == 0
    saved = json.loads((tmp_path / "screen.json").read_text())["method_selection"]
    assert saved["candidate_id"] == "acid" and saved["attempted"] == [method]
    measured = saved["prepared_measurements"][method]
    assert measured["matched_sample_ids"] == [10, 11] and "manifest_sha256" not in measured

    scope = {"directory": str(tmp_path)}
    plan = mcp_api.call_tool("plan_screening", scope)
    ids = {row["label"]: row["id"] for row in plan["candidates"]}
    row, = mcp_api.call_tool("run_selected_screens", {**scope, "candidate_id": ids["acid"], "methods": [method]})[
        "results"
    ]
    assert row["status"] == "partial"
    for field in ("conditions", "reference_version", "reference_content_sha256", "input_sha256",
                  "candidate_structure_sha256"):
        assert row["measurement"][field] == measured[field]
    missing, = mcp_api.call_tool("run_selected_screens", {
        **scope, "candidate_id": ids["unmatched"], "methods": [method],
    })["results"]
    assert missing["status"] == "untested" and missing["measurement"]["matched_sample_ids"] == []

    session = ui.BrowserSession()
    session.note_validation_runs([tmp_path], standalone=True)
    selected = f"{ui.VALIDATION_CANDIDATE_FIELD}={ids['acid']}"
    session.run_results_action(ui.VALIDATION_SCOPE_ACTION, [selected])
    assert "saved" in session.run_results_action(ui.SCREENING_ACTION, [selected, f"{ui.SCREENING_FIELD}={method}"])
    restored, = catalogue_history.latest(tmp_path, ids["acid"])
    assert restored["measurement"]["conditions"] == measured["conditions"]
    assert not catalogue_history.latest(tmp_path, ids["unmatched"])
    reopened = ui.BrowserSession()
    reopened.note_validation_runs([tmp_path], standalone=True)
    reopened.run_results_action(ui.VALIDATION_SCOPE_ACTION, [selected])
    assert restored["recorded_at"] in reopened.done_page()
    written = mcp_api.call_tool("screen_directory", {
        **scope, "screen_candidate": "unmatched", "screen_methods": [method],
        "log_file": str(tmp_path / "screen-directory.log"),
    })
    assert written["exit_code"] == 0
    stored = written["runs"][0]["verdict"]["method_selection"]
    assert stored["candidate_id"] == "unmatched" and stored["selected"] == [method]
    assert stored["prepared_measurements"][method]["status"] == "untested"


def test_explicit_cli_candidate_cannot_change_run_wide_methods(tmp_path, capsys):
    from rfproteina.disease import cli

    code = cli.main(["--screen", str(tmp_path), "--screen-method", "ligand_alerts", "--screen-candidate", "one",
                     "--log-file", str(tmp_path / "cli.log")])
    assert code == 2 and "requires explicit catalogue methods" in capsys.readouterr().err
    assert not (tmp_path / "screen.json").exists()
