"""Event replays, conflicts and interrupted worker streams in the campaign ledger."""

import importlib.util
import json
from contextlib import closing
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "skills/rfd4-proteina-campaign/scripts/campaign_ledger.py"
spec = importlib.util.spec_from_file_location("campaign_ledger", SCRIPT)
ledger = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ledger)


@pytest.fixture
def campaign(tmp_path):
    database = ledger.initialize(tmp_path, "test")
    source = tmp_path / "fixture.txt"
    source.write_text("fixture", encoding="utf-8")
    with closing(ledger.connect(database)) as connection:
        with connection:
            input_id = ledger.register_input(connection, database, "input", source)
            config_id = ledger.register_config(connection, database, "config", source)
            ledger.plan_run(
                connection, input_id=input_id, config_id=config_id, phase="test",
                command="fixture", out_dir="runs/test", run_id="run",
            )
        yield connection, database, tmp_path / "events.jsonl"


def _event(event_id, status):
    return {"type": "run_status", "run_id": "run", "event_id": event_id, "status": status}


def test_replay_matches_existing_ledger_encoding_and_keeps_latest_state(campaign):
    connection, database, events = campaign
    started = _event("start", "running")
    finished = _event("end", "completed")
    events.write_text("\n".join(map(json.dumps, (started, finished))), encoding="utf-8")
    assert ledger.ingest_events(connection, database, events) == {"imported": 2, "skipped": 0}
    stored = connection.execute("SELECT payload_json FROM imported_events WHERE event_id='start'").fetchone()[0]
    assert stored == json.dumps(started, sort_keys=True)

    # Simulate a replay by another worker with a different key order and spacing.
    events.write_text(json.dumps(dict(reversed(started.items())), separators=(",", ":")), encoding="utf-8")
    assert ledger.ingest_events(connection, database, events) == {"imported": 0, "skipped": 1}
    assert connection.execute("SELECT status FROM runs").fetchone()[0] == "completed"


def test_reused_id_with_changed_content_rolls_back_entire_import(campaign):
    connection, database, events = campaign
    started = _event("start", "running")
    events.write_text(json.dumps(started), encoding="utf-8")
    ledger.ingest_events(connection, database, events)
    finished = _event("end", "completed")
    conflicting = {**started, "details": "private-payload-marker"}
    events.write_text("\n".join(map(json.dumps, (finished, conflicting))), encoding="utf-8")
    with pytest.raises(ValueError, match=r"events\.jsonl:2: .*different content") as error:
        ledger.ingest_events(connection, database, events)
    assert "private-payload-marker" not in str(error.value)
    assert connection.execute("SELECT status FROM runs").fetchone()[0] == "running"
    assert [row[0] for row in connection.execute("SELECT event_id FROM imported_events")] == ["start"]
    events.write_text(json.dumps(finished), encoding="utf-8")
    assert ledger.ingest_events(connection, database, events)["imported"] == 1


@pytest.mark.parametrize(
    ("bad_line", "reason"),
    [
        (b'{"unfinished":', "UTF-8 JSON object"),
        (b'{"name":"\xff"}', "UTF-8 JSON object"),
        (b'["private-payload-marker"]', "expected a JSON object"),
        (b'{"event_id":"e","type":"private-payload-marker"}', "unsupported event type"),
        (b'{"type":"run_status","event_id":"e","status":"running"}', "missing required field"),
        (b'{"type":"run_status","event_id":"e","run_id":"private-payload-marker","status":"running"}', "unknown run_id"),
    ],
)
def test_invalid_event_identifies_physical_line_without_acknowledging_any_events(campaign, bad_line, reason):
    connection, database, events = campaign
    events.write_bytes(json.dumps(_event("start", "running")).encode() + b"\n\n" + bad_line)
    with pytest.raises(ValueError) as error:
        ledger.ingest_events(connection, database, events)
    assert "events.jsonl:3:" in str(error.value)
    assert reason in str(error.value)
    assert "private-payload-marker" not in str(error.value)
    assert connection.execute("SELECT COUNT(*) FROM imported_events").fetchone()[0] == 0
    assert connection.execute("SELECT status FROM runs").fetchone()[0] == "planned"


def test_cli_accepts_corrected_stream_after_unknown_run(campaign, capsys):
    connection, database, events = campaign
    event = _event("start", "running")
    events.write_text(json.dumps({**event, "run_id": "private-payload-marker"}), encoding="utf-8")
    args = ["ingest-events", "--database", str(database), str(events)]
    assert ledger.main(args) == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err.strip() == "events.jsonl:1: run_status references an unknown run_id"

    events.write_text(json.dumps(event), encoding="utf-8")
    assert ledger.main(args) == 0
    assert json.loads(capsys.readouterr().out) == {"imported": 1, "skipped": 0}
    assert connection.execute("SELECT status FROM runs").fetchone()[0] == "running"
