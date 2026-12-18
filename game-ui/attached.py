"""Present a single existing local panel through the Game UI."""

from __future__ import annotations

import secrets
from collections.abc import Callable
from threading import RLock

if __package__:
    from .workflow import LIVE_PREFIX, WorkflowError
else:
    from workflow import LIVE_PREFIX, WorkflowError


class AttachedWorkflow:
    """An attachment can be reopened only while the original session is active."""

    def __init__(self, address: tuple[str, int], cancel: Callable[[], None]) -> None:
        host, port = address
        if host != "127.0.0.1" or isinstance(port, bool) or not isinstance(port, int) or not 1 <= port <= 65535:
            raise ValueError("The workflow needs a valid local panel address.")
        self._address = ("127.0.0.1", port)
        self._cancel: Callable[[], None] | None = cancel
        self._session = secrets.token_hex(16)
        self._lock = RLock()

    def status(self) -> dict[str, object]:
        with self._lock:
            if self._cancel is None:
                return {"attached": True, "running": False, "ready": False, "url": ""}
            return {
                "attached": True,
                "running": True,
                "ready": True,
                "url": LIVE_PREFIX + "/",
                "session": self._session,
            }

    def open(self) -> dict[str, object]:
        state = self.status()
        if not state["running"]:
            raise WorkflowError("The attached workflow has closed.")
        return state

    def upstream(self) -> tuple[str, int] | None:
        with self._lock:
            return self._address if self._cancel is not None else None

    def stop(self) -> dict[str, object]:
        with self._lock:
            if self._cancel is not None:
                try:
                    self._cancel()
                except ValueError:
                    # Keep the same session usable. The callback's exception
                    # can contain private details of the local panel.
                    raise WorkflowError("The workflow is busy. Wait for the current action to finish.") from None
                self._cancel = None
            return self.status()
