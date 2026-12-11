"""Content integrity and restart behavior of the campaign ledger archive."""

import hashlib
import importlib.util
from contextlib import closing
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "skills/rfd4-proteina-campaign/scripts/campaign_ledger.py"
spec = importlib.util.spec_from_file_location("campaign_ledger", SCRIPT)
ledger = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ledger)


@pytest.fixture
def campaign(tmp_path):
    database = ledger.initialize(tmp_path, "archive")
    source = tmp_path / "input.bin"
    source.write_bytes(b"first")
    with closing(ledger.connect(database)) as connection:
        yield connection, database, source


def test_copy_from_changed_source_never_registers_mismatched_bytes(campaign, monkeypatch):
    connection, database, source = campaign
    publish = ledger._publish_blob

    def replace_source_then_copy(path, *args):
        path.write_bytes(b"later")  # Identical length is enough to defeat size-only checks.
        return publish(path, *args)

    with monkeypatch.context() as patch:
        patch.setattr(ledger, "_publish_blob", replace_source_then_copy)
        with pytest.raises(ValueError, match="source changed"), connection:
            ledger.register_input(connection, database, "example", source)

    assert connection.execute("SELECT COUNT(*) FROM artifacts").fetchone()[0] == 0
    assert not any(path.is_file() for path in (database.parent / "artifacts").rglob("*"))
    with connection:
        ledger.register_input(connection, database, "example", source)
    row = connection.execute("SELECT * FROM artifacts").fetchone()
    assert (row["sha256"], row["size_bytes"]) == (hashlib.sha256(b"later").hexdigest(), 5)
    assert (database.parent / row["relative_path"]).read_bytes() == b"later"


def test_source_replaced_while_reading_is_rejected(campaign, monkeypatch):
    connection, database, source = campaign
    original_hash = ledger._sha256

    def replace_after_read(path):
        digest = original_hash(path)
        replacement = path.with_suffix(".replacement")
        replacement.write_bytes(b"later")
        replacement.replace(path)
        return digest

    monkeypatch.setattr(ledger, "_sha256", replace_after_read)
    with pytest.raises(ValueError, match="while it was being read"), connection:
        ledger.archive_artifact(connection, database, source, "fixture")
    assert connection.execute("SELECT COUNT(*) FROM artifacts").fetchone()[0] == 0


def test_duplicate_restores_missing_blob_using_registered_path(campaign):
    connection, database, source = campaign
    with connection:
        first = ledger.archive_artifact(connection, database, source, "fixture")
    row = connection.execute("SELECT relative_path FROM artifacts").fetchone()
    destination = database.parent / row["relative_path"]
    destination.unlink()
    renamed = source.with_suffix(".other")
    source.rename(renamed)
    with connection:
        assert ledger.archive_artifact(connection, database, renamed, "fixture") == first
    assert destination.read_bytes() == renamed.read_bytes()
    assert connection.execute("SELECT COUNT(*) FROM artifacts").fetchone()[0] == 1
    assert list(destination.parent.iterdir()) == [destination]


@pytest.mark.parametrize("registered", [True, False])
def test_corrupt_registered_or_unregistered_blob_is_preserved(campaign, registered):
    connection, database, source = campaign
    ledger.archive_artifact(connection, database, source, "fixture")
    row = connection.execute("SELECT relative_path FROM artifacts").fetchone()
    destination = database.parent / row["relative_path"]
    if registered:
        connection.commit()
    else:
        connection.rollback()
    destination.write_bytes(b"other")
    with pytest.raises(ValueError, match="differs from its recorded content"), connection:
        ledger.archive_artifact(connection, database, source, "fixture")
    assert destination.read_bytes() == b"other"
    assert connection.execute("SELECT COUNT(*) FROM artifacts").fetchone()[0] == int(registered)


def test_valid_blob_left_by_rollback_can_be_registered_without_recopy(campaign, monkeypatch):
    connection, database, source = campaign
    ledger.archive_artifact(connection, database, source, "fixture")
    connection.rollback()
    monkeypatch.setattr(ledger, "_publish_blob", lambda *_: pytest.fail("complete blob was recopied"))
    with connection:
        ledger.archive_artifact(connection, database, source, "fixture")
    assert ledger.reconcile(connection, database) == []


def test_interrupt_before_publication_leaves_archive_retryable(campaign, monkeypatch):
    connection, database, source = campaign

    def interrupt(*_):
        raise OSError("interrupted")

    with monkeypatch.context() as patch:
        patch.setattr(ledger.os, "replace", interrupt)
        with pytest.raises(OSError, match="interrupted"), connection:
            ledger.archive_artifact(connection, database, source, "fixture")
    assert not any(path.is_file() for path in (database.parent / "artifacts").rglob("*"))
    with connection:
        ledger.archive_artifact(connection, database, source, "fixture")
    assert ledger.reconcile(connection, database) == []


def test_config_hash_belongs_to_the_archived_snapshot(campaign, monkeypatch):
    connection, database, source = campaign
    archive = ledger.archive_artifact

    def archive_then_change_source(*args):
        artifact_id = archive(*args)
        source.write_bytes(b"later")
        return artifact_id

    monkeypatch.setattr(ledger, "archive_artifact", archive_then_change_source)
    with connection:
        ledger.register_config(connection, database, "fixture", source)
    row = connection.execute(
        "SELECT c.config_hash, a.sha256, a.relative_path FROM config_snapshots c "
        "JOIN artifacts a ON c.resolved_config_artifact_id = a.id"
    ).fetchone()
    assert row["config_hash"] == row["sha256"] == hashlib.sha256(b"first").hexdigest()
    assert (database.parent / row["relative_path"]).read_bytes() == b"first"
