"""Start one Home-page execution for a saved run.

Proteina, each screen, and each binder refold have their own start. This module
names them and starts the one that was asked for. It does not probe whether a
screen is installed, and a test can replace the launcher so nothing is generated.
"""

from __future__ import annotations

import re
from pathlib import Path

from rfproteina.disease.binder_refold_summary import METHODS as REFOLD_IDS
from rfproteina.disease.dispatch import start_local
from rfproteina.disease.screen_selection import METHODS
from rfproteina.disease.shards import ORIGINAL_EXPERIMENT

_SPEC_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,80}\.yaml\Z")
_SPEC_LIMIT = 1_000_000
_REFOLDS = frozenset(REFOLD_IDS)


def offerings() -> dict[str, object]:
    """Proteina, every screen, and every refold, as labels only."""
    screens = []
    refolds = []
    for method in METHODS:
        row = {"id": method.key, "label": method.label}
        if method.key in _REFOLDS:
            refolds.append(row)
        else:
            screens.append(row)
    return {"proteina": {"id": "proteina", "label": "Proteina"}, "screens": screens, "refolds": refolds}


def start_proteina(run: Path) -> str:
    """Start generation from the one condition spec in ``run``.

    The new samples go to ``home-proteina`` inside that run. The reply names
    that folder and the process, not a path on this machine.
    """
    spec = _condition_spec(run)
    argv = [
        "rfd4-generate",
        f"inference_experiment={ORIGINAL_EXPERIMENT}",
        f"inputs={spec.name}",
        "out_dir=home-proteina",
        "+disease.host=local",
    ]
    command = " ".join(argv)
    sentence = "Proteina will generate from the condition spec in the selected run."
    try:
        pid = start_local(argv, cwd=spec.parent)
    except OSError as error:
        detail = error.strerror or "the program could not be started"
        return f"{sentence} Proteina did not start: {detail}. From that folder, run: {command}"
    return (
        f"{sentence} Proteina started, process {pid}. "
        f"Output goes to home-proteina in that run. Command: {command}"
    )


def start_screen(run: Path, method: str) -> str:
    """Run one listed screen on ``run`` and say how it finished."""
    label = _listed(method, "screens")
    if label is None:
        raise ValueError("Choose a listed screen.")
    return _execute(run, method, label)


def start_refold(run: Path, method: str) -> str:
    """Run one listed binder refold on ``run`` and say how it finished."""
    label = _listed(method, "refolds")
    if label is None:
        raise ValueError("Choose a listed refold.")
    return _execute(run, method, label)


def _listed(method: str, group: str) -> str | None:
    rows = offerings()[group]
    if not isinstance(rows, list):
        return None
    for row in rows:
        if row["id"] == method:
            return str(row["label"])
    return None


def _execute(run: Path, method: str, label: str) -> str:
    folder = _run_dir(run)
    from rfproteina.disease.screen_panel import run as run_methods

    try:
        results = run_methods(folder, None, "explicit", (method,))
    except (OSError, RuntimeError, ValueError):
        raise ValueError(f"{label} did not start.") from None
    return _outcome(label, results)


def _outcome(label: str, results: object) -> str:
    if not isinstance(results, list) or len(results) != 1 or not isinstance(results[0], dict):
        return f"{label} did not start."
    row = results[0]
    status = row.get("status")
    if type(status) is not str or not status.isidentifier():
        status = "untested"
    reason = _public_reason(row.get("reason"))
    if status == "inapplicable":
        detail = f" {reason}" if reason else ""
        return f"{label} was not started.{detail}"
    if reason and status in {"untested", "failed"}:
        return f"{label} finished as {status}. {reason}"
    return f"{label} finished with status {status}."


def _public_reason(value: object) -> str:
    """A short explanation that cannot carry a path from this machine."""
    if type(value) is not str:
        return ""
    text = " ".join(value.split())
    if not text or len(text) > 180 or any(mark in text for mark in ("\\", "/", ":")):
        return ""
    return text


def _run_dir(run: Path) -> Path:
    folder = Path(run).resolve()
    if not folder.is_dir():
        raise ValueError("Select a saved run.")
    return folder


def _condition_spec(run: Path) -> Path:
    folder = _run_dir(run)
    found: list[Path] = []
    for path in folder.iterdir():
        if path.is_symlink() or not path.is_file() or _SPEC_NAME.fullmatch(path.name) is None:
            continue
        try:
            if path.stat().st_size > _SPEC_LIMIT or path.resolve().parent != folder:
                continue
        except OSError:
            continue
        found.append(path)
    if len(found) != 1:
        raise ValueError("Proteina needs one condition spec in the selected run.")
    return found[0]
