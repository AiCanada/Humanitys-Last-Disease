"""Attach the local Game UI to the current CLI form without forwarding command-line arguments."""

from __future__ import annotations

import importlib.util
import os
import sys
import threading
from collections.abc import Callable
from functools import lru_cache
from pathlib import Path
from types import ModuleType

_UI = Path(__file__).resolve().parents[3] / "game-ui"


@lru_cache(maxsize=1)
def _load_server() -> ModuleType:
    # Load the checkout as a private package. Adding this directory to
    # sys.path would shadow unrelated modules named library and workflow.
    spec = importlib.util.spec_from_file_location(
        "_human_game_ui", _UI / "serve.py", submodule_search_locations=[str(_UI)],
    )
    if spec is None or spec.loader is None:
        raise ImportError("Game UI is unavailable.")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        sys.modules.pop(spec.name, None)
        raise
    return module


class GameDesktop:
    """One loopback window with the same lifetime as the invoking terminal."""

    def __init__(self) -> None:
        self._module = _load_server()
        # Use the same asset map as the running server, including vendor files
        # outside game-ui. Never render an editor-free form in a partial install.
        for url, (path, _) in self._module.STATIC.items():
            if (url == "/" or url.endswith((".js", ".css"))) and not path.is_file():
                raise FileNotFoundError("The Game UI installation is incomplete.")
        self._server = self._module.GameServer(0)
        self._thread: threading.Thread | None = None

    def attach(self, port: int, cancel: Callable[[], None]) -> str:
        if self._thread is not None:
            raise RuntimeError("A workflow is already attached.")
        self._server.workflow = self._module.AttachedWorkflow(("127.0.0.1", port), cancel)
        thread = threading.Thread(target=self._server.serve_forever, name="Game UI", daemon=True)
        thread.start()
        self._thread = thread
        return self._server.origin + "/#disease"

    def close(self) -> None:
        if self._thread is not None:
            self._server.shutdown()
            self._thread.join(timeout=5)
            self._thread = None
        self._server.server_close()


def desktop_for_command(arguments: list[str]) -> GameDesktop | None:
    """Keep headless commands and the Cell relay on their existing contracts."""
    if os.environ.get("HUMAN_PANEL_CLIENT") in {"cell", "standalone"}:
        return None
    if any(arg in {"-h", "--help"} for arg in arguments):
        return None
    # Validation can open a results page directly and argparse accepts
    # abbreviated long options. The CLI remains the only parser of their values.
    if arguments and "--ui" not in arguments and not any(
        arg.startswith("--v") and "--validate-output".startswith(arg.partition("=")[0]) for arg in arguments
    ):
        return None
    try:
        return GameDesktop()
    except (ImportError, OSError):
        print("Game UI is unavailable. Opening the compatibility panel.", file=sys.stderr)
        return None
