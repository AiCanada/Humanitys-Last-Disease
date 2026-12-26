"""Prepare this checkout's Game UI for the Windows shortcut without interrupting work."""

from __future__ import annotations

import argparse
import os
import re
import signal
import subprocess
import time
from contextlib import suppress
from pathlib import Path

SERVER = Path(__file__).resolve().parents[1] / "game-ui" / "serve.py"
PID = re.compile(r"\bpid=(\d+),")
# Start-GameUI.ps1 handles this result separately from startup errors.
REUSE_EXISTING = 10
RESERVED_PORTS = frozenset({4174, 4175})


def sockets(*options: str) -> list[str]:
    try:
        return subprocess.check_output(["ss", "-H", *options], text=True).splitlines()
    except (OSError, subprocess.CalledProcessError) as error:
        raise RuntimeError("Could not inspect the local WSL listeners.") from error


def launcher_identity(pid: int) -> str | None:
    """Return the start time if this process runs this checkout's launcher script."""
    process = Path("/proc") / str(pid)
    try:
        if process.stat().st_uid != os.geteuid():
            return None
        if not re.fullmatch(r"python(?:[23](?:\.\d+)?)?", (process / "exe").resolve(strict=True).name):
            return None
        args = (process / "cmdline").read_bytes().rstrip(b"\0").split(b"\0")
        index = 1
        while index < len(args) and args[index].startswith(b"-"):
            flag = args[index]
            if flag == b"--":
                index += 1
                break
            if flag in (b"-c", b"-m", b"-"):
                return None
            index += 2 if flag in (b"-W", b"-X", b"--check-hash-based-pycs") else 1
        script = Path(os.fsdecode(args[index]))
        if not script.is_absolute():
            script = (process / "cwd").resolve(strict=True) / script
        if not script.samefile(SERVER) or not script.parent.samefile(SERVER.parent):
            return None
        # /proc stat field 22, counting after the process name, which can contain spaces.
        return (process / "stat").read_text().rsplit(")", 1)[1].split()[19]
    except (OSError, IndexError):
        return None


def find_launchers(port: int) -> tuple[dict[int, str], set[int]]:
    """Only the requested loopback listener can be a restart candidate."""
    if port in RESERVED_PORTS:
        raise RuntimeError("Ports 4174 and 4175 are reserved for another program.")
    launchers: dict[int, str] = {}
    requested: set[int] = set()
    elsewhere: set[int] = set()
    for line in sockets("-ltnp"):
        columns = line.split(maxsplit=5)
        if len(columns) < 5:
            continue
        address = columns[3]
        owners = {int(pid) for pid in PID.findall(columns[5])} if len(columns) > 5 else set()
        if address.rsplit(":", 1)[-1] != str(port):
            elsewhere.update(owners)
            continue
        matching = {}
        for pid in owners:
            if (identity := launcher_identity(pid)) is not None:
                matching[pid] = identity
        if address != f"127.0.0.1:{port}" or not owners or owners != matching.keys():
            raise RuntimeError(f"Port {port} is already used by another program in WSL.")
        requested.update(owners)
        launchers.update(matching)
    if requested & elsewhere:
        raise RuntimeError("This listener also serves another port. Leave it running and choose a different port.")
    return launchers, requested


def busy_launchers(launchers: dict[int, str]) -> set[int]:
    connected = {int(pid) for row in sockets("-tnp", "state", "established") for pid in PID.findall(row)}
    busy = connected.intersection(launchers)
    for pid in launchers.keys() - busy:
        for task in (Path("/proc") / str(pid) / "task").glob("*/children"):
            try:
                if task.read_text().strip():
                    busy.add(pid)
                    break
            except FileNotFoundError:
                continue  # A single thread may disappear while others are still working.
    return busy


def prepare_launch(port: int, wait: float = 8, *, inspect_only: bool = False) -> int:
    launchers, requested = find_launchers(port)
    if not launchers or (inspect_only and not requested):
        return 0
    # An alternate port must never trigger cleanup of another running version.
    busy = requested if inspect_only else busy_launchers(launchers)
    if requested & busy:
        # Recheck ownership before asking Windows to open an existing page.
        current, owners = find_launchers(port)
        if owners != requested or any(current[pid] != launchers[pid] for pid in owners):
            raise RuntimeError("The Game UI listener changed during startup. Please try again.")
        return REUSE_EXISTING

    stopping = {}
    for pid, identity in launchers.items():
        if pid in busy or launcher_identity(pid) != identity:
            continue
        current, owners = find_launchers(port)
        if pid not in owners or current.get(pid) != identity:
            raise RuntimeError("The Game UI listener changed during startup. Please try again.")
        # Another browser or a child process can arrive after the first scan.
        if busy_launchers({pid: identity}):
            if pid in requested:
                raise RuntimeError("The Game UI became busy during startup. Please try again.")
            continue
        with suppress(ProcessLookupError):
            os.kill(pid, signal.SIGTERM)
            stopping[pid] = identity

    deadline = time.monotonic() + wait
    while stopping:
        current, _ = find_launchers(port)
        stopping = {pid: identity for pid, identity in stopping.items() if current.get(pid) == identity}
        if not stopping:
            break
        if time.monotonic() >= deadline:
            raise RuntimeError("A previous Game UI listener did not shut down. No forced stop was used.")
        time.sleep(0.25)
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("port", type=int, help="Port requested for the new launcher")
    parser.add_argument("--inspect", action="store_true", help="Only check ownership. Never stop any server.")
    args = parser.parse_args()
    if not 1 <= args.port <= 65535:
        parser.error("port must be between 1 and 65535")
    try:
        parser.exit(prepare_launch(args.port, inspect_only=args.inspect))
    except (OSError, RuntimeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
