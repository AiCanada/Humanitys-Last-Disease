"""Summarize the recorded state of a standard campaign ledger without changing it."""

from __future__ import annotations

import shutil
import sqlite3
import stat
import tempfile
from collections.abc import Iterator
from contextlib import closing, contextmanager
from pathlib import Path


def _file_state(path: Path) -> tuple[int, int, int, int] | None:
    try:
        info = path.stat()
    except FileNotFoundError:
        return None
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{path.name} must be a regular file.")
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


@contextmanager
def _reader_uri(path: Path) -> Iterator[str]:
    """Keep SQLite's WAL shared-memory bookkeeping outside the campaign directory."""
    initial = _file_state(path)
    if initial is None:
        raise FileNotFoundError(f"Campaign ledger {path.name} does not exist.")
    with path.open("rb") as handle:
        header = handle.read(20)
    if not header.startswith(b"SQLite format 3\x00"):
        raise ValueError(f"{path.name} is not a SQLite campaign ledger.")
    uri = path.as_uri() + "?mode=ro"
    if header[18:20] != b"\x02\x02":
        yield uri
        return

    # Even mode=ro can create -shm and -wal next to a WAL database. A clean,
    # checkpointed file needs neither. For an active WAL, SQLite must inspect
    # its commit frames, including commits not yet present in the main file.
    wal = path.with_name(path.name + "-wal")
    wal_state = _file_state(wal)

    def ensure_stable() -> None:
        if initial != _file_state(path) or wal_state != _file_state(wal):
            raise ValueError(f"{path.name} changed while reading the WAL snapshot. Read it again.")

    if wal_state is None:
        yield uri + "&immutable=1"
        ensure_stable()
        return
    with tempfile.TemporaryDirectory(prefix="campaign-status-") as tmp:
        copy = Path(tmp) / "snapshot.sqlite"
        shutil.copyfile(path, copy)
        shutil.copyfile(wal, copy.with_name(copy.name + "-wal"))
        ensure_stable()
        yield copy.as_uri() + "?mode=ro"


def _rows(db: sqlite3.Connection, query: str) -> list[dict]:
    return [dict(row) for row in db.execute(query)]


def _counts(db: sqlite3.Connection, query: str) -> dict:
    groups = _rows(db, query)
    return {"total": sum(row["count"] for row in groups), "groups": groups}


def _summary(db: sqlite3.Connection) -> dict:
    version = db.execute("PRAGMA user_version").fetchone()[0]
    if version != 1:
        raise ValueError(f"Unsupported campaign ledger schema version {version}. Expected version 1.")
    campaigns = _rows(db, "SELECT id, name FROM campaigns LIMIT 2")
    if len(campaigns) != 1:
        raise ValueError("The ledger must contain exactly one registered campaign.")
    # An orphan decision can cancel out a missing one, and joins can hide orphan predictions.
    # Check within the same read transaction used for all of the reported counts.
    violation = db.execute("PRAGMA main.foreign_key_check").fetchone()
    if violation is not None:
        raise ValueError(
            f"Campaign ledger contains a broken reference from {violation['table']} to {violation['parent']}."
        )
    runs = _counts(
        db, "SELECT phase, status, count(*) AS count FROM runs GROUP BY phase, status ORDER BY phase, status"
    )
    designs = _counts(db, "SELECT status, count(*) AS count FROM designs GROUP BY status ORDER BY status")
    criteria_sets = _rows(db, "SELECT id, name FROM criteria_sets ORDER BY id")
    by_set = {row["id"]: row for row in criteria_sets}
    for row in criteria_sets:
        row.update(decisions=[], designs_without_decision=designs["total"])
    for row in _rows(
        db,
        """SELECT criteria_set_id, status, passed, count(*) AS count FROM passer_evaluations
           GROUP BY criteria_set_id, status, passed ORDER BY criteria_set_id, status, passed""",
    ):
        criteria_set = by_set.get(row.pop("criteria_set_id"))
        if criteria_set is None or row["passed"] not in (0, 1):
            raise ValueError("Invalid criteria disposition in the campaign ledger.")
        row["passed"] = bool(row["passed"])
        criteria_set["decisions"].append(row)
        criteria_set["designs_without_decision"] -= row["count"]

    return {
        "source": "ledger",
        "schema_version": version,
        "campaign": campaigns[0],
        "registrations": dict(
            db.execute(
                """SELECT (SELECT count(*) FROM inputs) AS inputs,
                      (SELECT count(*) FROM config_snapshots) AS configs,
                      (SELECT count(*) FROM artifacts) AS artifacts,
                      (SELECT count(*) FROM imported_events) AS imported_events"""
            ).fetchone()
        ),
        "runs": runs,
        "designs": designs,
        "oracle_evaluations": _counts(
            db,
            """
            SELECT backend, role, model, status, count(*) AS count FROM oracle_evaluations
            GROUP BY backend, role, model, status ORDER BY backend, role, model, status
        """,
        ),
        "oracle_predictions": _counts(
            db,
            """
            SELECT e.backend, e.role, e.model, p.status, count(*) AS count FROM oracle_predictions p
            JOIN oracle_evaluations e ON e.id = p.evaluation_id
            GROUP BY e.backend, e.role, e.model, p.status ORDER BY e.backend, e.role, e.model, p.status
        """,
        ),
        "completed_evaluations_without_prediction": db.execute("""
            SELECT count(*) FROM oracle_evaluations WHERE status = 'completed'
            AND id NOT IN (SELECT evaluation_id FROM oracle_predictions)
        """).fetchone()[0],
        "metric_observations": _counts(
            db,
            """
            SELECT evaluator, status, count(*) AS count FROM metric_observations
            GROUP BY evaluator, status ORDER BY evaluator, status
        """,
        ),
        "criteria_sets": criteria_sets,
    }


def ledger_status(database: Path) -> dict:
    """Read one consistent snapshot. A recorded state makes no claim about a live worker."""
    try:
        with (
            _reader_uri(database.resolve(strict=True)) as uri,
            closing(sqlite3.connect(uri, uri=True, timeout=1)) as db,
        ):
            db.row_factory = sqlite3.Row
            db.execute("PRAGMA trusted_schema=OFF")
            db.execute("PRAGMA query_only=ON")
            db.execute("BEGIN")
            return _summary(db)
    except sqlite3.Error as exc:
        code = getattr(exc, "sqlite_errorcode", 0) & 0xFF
        if code in (sqlite3.SQLITE_BUSY, sqlite3.SQLITE_LOCKED):
            raise ValueError(f"Campaign ledger {database.name} is locked. Read it again.") from None
        raise ValueError(f"Cannot read campaign ledger {database.name}: {exc}") from None
