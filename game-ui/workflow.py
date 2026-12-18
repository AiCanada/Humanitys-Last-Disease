"""Open the disease panel for the game UI without a second browser window.

The browser never opens the panel's own port. It stays on the game UI and asks
for ``/workflow/live/``, which is forwarded to the panel.
"""

from __future__ import annotations

import os
import re
import secrets
import subprocess
import sys
import threading
from pathlib import Path
from urllib.parse import parse_qsl, urlencode, urlsplit

REPOSITORY = Path(__file__).resolve().parent.parent
PANEL_URL = re.compile(r"^Option panel: (http://127\.0\.0\.1:\d+/)$")
LIVE_PREFIX = "/workflow/live"
_SESSION = re.compile(r"[0-9a-f]{32}")
_HTML_REWRITES = (
    ('action="/"', 'action="/workflow/live/"'),
    ("action='/'", "action='/workflow/live/'"),
    ('"/step/', '"/workflow/live/step/'),
    ("'/step/", "'/workflow/live/step/"),
    ('"/closed"', '"/workflow/live/closed"'),
    ("'/closed'", "'/workflow/live/closed'"),
    ('"/progress"', '"/workflow/live/progress"'),
    ("'/progress'", "'/workflow/live/progress'"),
    ('"/structure/', '"/workflow/live/structure/'),
    ("'/structure/", "'/workflow/live/structure/"),
    ('"/viewer/', '"/workflow/live/viewer/'),
    ("'/viewer/", "'/workflow/live/viewer/"),
    ('replace("/")', 'replace("/workflow/live/")'),
    ("replace('/')", "replace('/workflow/live/')"),
)


class WorkflowError(Exception):
    """The panel did not become ready. The message names no path."""


def live_target(path: str) -> str | None:
    """The panel path for one game UI request, or None when this is not the panel."""
    target, _, query = path.partition("?")
    if target != LIVE_PREFIX and not target.startswith(LIVE_PREFIX + "/"):
        return None
    suffix = target[len(LIVE_PREFIX):] or "/"
    if not suffix.startswith("/"):
        suffix = "/" + suffix
    parts = suffix.split("/")
    # A blank part in the middle is a double slash. The trailing slash is the root.
    if any(part == ".." for part in parts) or any(part == "" for part in parts[1:-1]):
        return None
    return suffix + (("?" + query) if query else "")


def panel_request(target: str) -> tuple[str, str]:
    """Split the browser session from a validated live target, keeping it out of the panel."""
    path, _, query = target.partition("?")
    session, slash, rest = path.removeprefix("/").partition("/")
    if slash and _SESSION.fullmatch(session):
        return session, "/" + rest + (("?" + query) if query else "")
    # The initial GET uses the public launch URL. Links within the document
    # carry the same ID in the path, including dynamically built fetch URLs.
    if path == "/" and query:
        pairs = parse_qsl(query, keep_blank_values=True)
        sessions = [value for name, value in pairs if name == "session"]
        if len(sessions) == 1 and _SESSION.fullmatch(sessions[0]):
            query = urlencode([(name, value) for name, value in pairs if name != "session"])
            return sessions[0], "/" + (("?" + query) if query else "")
    return "", target


def _live_prefix(session: str) -> str:
    return LIVE_PREFIX + ("/" + session if session else "")


def rewrite_location(location: str, upstream: tuple[str, int] | None = None, *, session: str = "") -> str:
    """Keep a panel redirect inside the game UI prefix."""
    if upstream is not None:
        root = f"http://{upstream[0]}:{upstream[1]}"
        if location == root or location.startswith(root + "/"):
            location = location[len(root):] or "/"
    prefix = _live_prefix(session)
    if location == prefix or location.startswith(prefix + "/"):
        return location
    if location.startswith("/") and not location.startswith("//"):
        if location == LIVE_PREFIX or location.startswith(LIVE_PREFIX + "/"):
            location = location[len(LIVE_PREFIX):]
        return prefix + location
    return location


def rewrite_panel_html(body: bytes, *, session: str = "") -> bytes:
    """Point the panel page at the game UI prefix. Other bodies stay as they are."""
    try:
        text = body.decode("utf-8")
    except UnicodeDecodeError:
        return body
    prefix = _live_prefix(session)
    text = re.sub(
        r"""\b(?:href|src)=["']/(?!/|workflow/live(?:/|["'?#]))""",
        lambda match: match[0][:-1] + prefix + "/",
        text,
    )
    for old, new in _HTML_REWRITES:
        text = text.replace(old, new.replace(LIVE_PREFIX, prefix))
    return text.encode("utf-8")


class DiseaseWorkflow:
    """One disease-panel process. A second open reuses it while it is serving."""

    def __init__(self, command: list[str] | None = None, cwd: Path | None = None) -> None:
        self.command = command or [
            sys.executable, "-B", "-m", "rfproteina.disease.cli", "--ui", "--panel-embed",
        ]
        self.cwd = cwd or REPOSITORY
        self._lock = threading.Lock()
        self._process: subprocess.Popen[bytes] | None = None
        self._session = ""
        self._url = ""
        self._failed = ""
        self._ready = threading.Event()

    def status(self) -> dict[str, object]:
        with self._lock:
            status = self._public()
            if status["running"]:
                status["session"] = self._session
            return status

    def open(self, timeout: float = 40) -> dict[str, object]:
        with self._lock:
            if self._alive() and self._url:
                return self._public()
            if not self._alive():
                self._start()
            ready = self._ready
        if not ready.wait(timeout):
            self.stop(opening=ready)
            raise WorkflowError("The disease workflow did not open.")
        with self._lock:
            if self._ready is not ready:
                raise WorkflowError("The disease workflow changed while opening.")
            if self._url and self._alive():
                return self._public()
            message = self._failed or "The disease workflow did not open."
        raise WorkflowError(message)

    def stop(self, *, opening: threading.Event | None = None) -> dict[str, object]:
        with self._lock:
            # A timeout from an earlier launch must never stop its replacement.
            if opening is not None and (self._ready is not opening or self._url):
                return self._public()
            process = self._process
            self._process = None
            self._session = ""
            self._url = ""
            self._failed = ""
            self._ready.set()
        if process is not None:
            stream = process.stdout
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait(timeout=5)
            if stream is not None and not stream.closed:
                stream.close()
        return {"running": False, "ready": False, "url": ""}

    def upstream(self) -> tuple[str, int] | None:
        """The panel address, or None when it is not serving. Only loopback is returned."""
        with self._lock:
            if not self._alive() or not self._url:
                return None
            parsed = urlsplit(self._url)
            if parsed.hostname != "127.0.0.1" or parsed.port is None:
                return None
            return "127.0.0.1", parsed.port

    def _start(self) -> None:
        """Start the panel. The caller holds the lock."""
        self._url = ""
        self._session = secrets.token_hex(16)
        self._failed = ""
        self._ready = threading.Event()
        environment = os.environ.copy()
        environment["PYTHONUNBUFFERED"] = "1"
        environment["PYTHONIOENCODING"] = "utf-8"
        self._process = subprocess.Popen(
            self.command,
            cwd=self.cwd,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        threading.Thread(target=self._read, args=(self._process,), daemon=True).start()

    def _read(self, process: subprocess.Popen[bytes]) -> None:
        stream = process.stdout
        try:
            if stream is not None:
                for raw in iter(stream.readline, b""):
                    line = raw.decode("utf-8", errors="replace").strip()
                    match = PANEL_URL.match(line)
                    if match is None:
                        continue
                    with self._lock:
                        if self._process is process:
                            self._url = match.group(1)
                            self._ready.set()
        except (OSError, ValueError):
            # stop() closes the pipe while this read is still going.
            pass
        process.wait()
        if stream is not None and not stream.closed:
            stream.close()
        with self._lock:
            if self._process is process and not self._url:
                self._failed = "The disease workflow did not open."
                self._ready.set()

    def _alive(self) -> bool:
        return self._process is not None and self._process.poll() is None

    def _public(self) -> dict[str, object]:
        running = self._alive()
        ready = running and bool(self._url)
        # The page embeds this path. The panel port stays on this machine.
        return {"running": running, "ready": ready, "url": LIVE_PREFIX + "/" if ready else ""}
