"""Test status against registered, actively written and damaged campaign ledgers."""

import importlib.util
import json
import sqlite3
from contextlib import closing
from pathlib import Path

import pytest

from rfproteina.disease.campaign_ledger_status import ledger_status

_SCRIPT = Path(__file__).resolve().parents[1] / "skills/rfd4-proteina-campaign/scripts/campaign_ledger.py"
_spec = importlib.util.spec_from_file_location("ledger_for_status_tests", _SCRIPT)
ledger = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ledger)


@pytest.fixture
def database(tmp_path):
    return ledger.initialize(tmp_path / "review #1%25", "sample", campaign_id="c")


def test_reads_registered_units_and_excludes_commands_paths_and_payloads(database, tmp_path):
    asset = tmp_path / "fixture.txt"
    asset.write_text("fixture", encoding="utf-8")
    with closing(ledger.connect(database)) as db, db:
        source = ledger.register_input(db, database, "input", asset)
        config = ledger.register_config(db, database, "config", asset)
        run = ledger.plan_run(
            db, input_id=source, config_id=config, phase="test", command="private-command", out_dir="private-output"
        )
        for label in ("a", "b"):
            ledger.register_design(db, database, design_id=label, run_id=run, cif_path=asset, chain_of_interest="X")
        for evaluation_id, role, status in (
            ("e1", "first", "completed"),
            ("e2", "first", "failed"),
            ("e3", "control", "completed"),
        ):
            ledger.register_oracle_evaluation(
                db,
                {
                    "evaluation_id": evaluation_id,
                    "design_id": "a",
                    "backend": "example",
                    "role": role,
                    "model": "version1",
                    "status": status,
                },
            )
        for prediction in ("p1", "p2"):
            ledger.register_oracle_prediction(
                db,
                database,
                {
                    "prediction_id": prediction,
                    "evaluation_id": "e1",
                    "cif_path": asset.name,
                },
                tmp_path,
            )
        ledger.record_metrics(db, {"design_id": "a", "evaluator": "reader", "values": {"example": 1}})
        db.execute("INSERT INTO criteria_sets VALUES ('s','c','version one','{}','today')")
        db.execute("INSERT INTO passer_evaluations VALUES ('d','a','s',0,'evaluated','today')")
    result = ledger_status(database)
    assert result["campaign"] == {"id": "c", "name": "sample"}
    assert result["registrations"]["inputs"] == result["registrations"]["configs"] == 1
    assert result["runs"] == {"total": 1, "groups": [{"phase": "test", "status": "planned", "count": 1}]}
    assert result["designs"] == {"total": 2, "groups": [{"status": "completed", "count": 2}]}
    assert result["oracle_evaluations"]["total"] == 3
    assert result["oracle_predictions"] == {
        "total": 2,
        "groups": [
            {"backend": "example", "role": "first", "model": "version1", "status": "completed", "count": 2},
        ],
    }
    assert result["completed_evaluations_without_prediction"] == 1
    assert result["metric_observations"]["total"] == 1
    assert result["criteria_sets"] == [
        {
            "id": "s",
            "name": "version one",
            "decisions": [{"status": "evaluated", "passed": False, "count": 1}],
            "designs_without_decision": 1,
        }
    ]
    assert "private-" not in json.dumps(result)


def test_wal_reports_committed_changes_and_preserves_directory(database):
    def snapshot():
        return {p.name: (p.stat().st_mtime_ns, p.read_bytes()) for p in database.parent.iterdir() if p.is_file()}

    with closing(sqlite3.connect(database)) as writer:
        assert writer.execute("PRAGMA journal_mode=WAL").fetchone()[0] == "wal"
        writer.execute("PRAGMA wal_autocheckpoint=0")
        writer.execute("UPDATE campaigns SET name='committed in WAL'")
        writer.commit()
        writer.execute("UPDATE campaigns SET name='uncommitted'")
        before = snapshot()
        assert ledger_status(database)["campaign"]["name"] == "committed in WAL"
        assert snapshot() == before
    before = snapshot()
    assert set(before) == {database.name}
    assert ledger_status(database)["campaign"]["name"] == "committed in WAL"
    assert snapshot() == before


def test_orphan_decision_cannot_stand_in_for_a_registered_design(database, tmp_path, capsys):
    from rfproteina.disease.campaign_status import main

    asset = tmp_path / "fixture.txt"
    asset.write_text("fixture", encoding="utf-8")
    with closing(ledger.connect(database)) as db, db:
        source = ledger.register_input(db, database, "input", asset)
        config = ledger.register_config(db, database, "config", asset)
        run = ledger.plan_run(db, input_id=source, config_id=config, phase="test", command="test", out_dir="output")
        ledger.register_design(db, database, design_id="registered", run_id=run, cif_path=asset, chain_of_interest="X")
        db.execute("INSERT INTO criteria_sets VALUES ('s','c','version one','{}','today')")

    # A copied or externally edited ledger can contain rows saved without FK enforcement.
    with closing(sqlite3.connect(database)) as db, db:
        db.execute("PRAGMA foreign_keys=OFF")
        db.execute("INSERT INTO passer_evaluations VALUES ('d','private-missing-id','s',1,'evaluated','today')")

    assert main([str(database)]) == 2
    output = capsys.readouterr()
    assert not output.out
    assert "passer_evaluations" in output.err and "designs" in output.err
    assert "private-missing-id" not in output.err

    with closing(ledger.connect(database)) as db, db:
        db.execute("DELETE FROM passer_evaluations WHERE id='d'")
    assert main([str(database)]) == 0
    criteria = json.loads(capsys.readouterr().out)["criteria_sets"]
    assert criteria[0]["designs_without_decision"] == 1
    assert criteria[0]["decisions"] == []


def test_busy_ledger_recovers_and_never_exposes_uncommitted_state(database):
    with closing(sqlite3.connect(database)) as writer:
        writer.execute("BEGIN EXCLUSIVE")
        writer.execute("UPDATE campaigns SET name='uncommitted'")
        with pytest.raises(ValueError, match="locked"):
            ledger_status(database)
        writer.rollback()
    assert ledger_status(database)["campaign"]["name"] == "sample"


@pytest.mark.parametrize("bad", ["missing", "foreign", "corrupt", "future", "directory"])
def test_invalid_databases_remain_untouched(tmp_path, bad):
    path = tmp_path / "ledger.sqlite"
    if bad in {"foreign", "future"}:
        with closing(sqlite3.connect(path)) as db:
            db.execute("CREATE TABLE unrelated (id INTEGER)")
            db.execute(f"PRAGMA user_version={1 if bad == 'foreign' else 99}")
    elif bad == "corrupt":
        path.write_bytes(b"incomplete")
    elif bad == "directory":
        path.mkdir()
    contents = path.read_bytes() if path.is_file() else None
    with pytest.raises((ValueError, OSError)):
        ledger_status(path)
    assert {p.name for p in tmp_path.iterdir()} == (set() if bad == "missing" else {path.name})
    if contents is not None:
        assert path.read_bytes() == contents
