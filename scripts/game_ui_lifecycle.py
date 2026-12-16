"""Stop this checkout's Game UI listeners before opening a new one in WSL."""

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


def find_launchers(port: int) -> dict[int, str]:
    launchers: dict[int, str] = {}
    for line in sockets("-ltnp"):
        columns = line.split(maxsplit=5)
        if len(columns) < 5:
            continue
        address = columns[3]
        owners = {int(pid) for pid in PID.findall(columns[5])} if len(columns) > 5 else set()
        matching = {}
        for pid in owners:
            if (identity := launcher_identity(pid)) is not None:
                matching[pid] = identity
        if address.rsplit(":", 1)[-1] == str(port) and (not owners or owners != matching.keys()):
            raise RuntimeError(f"Port {port} is already used by another program in WSL.")
        launchers.update(matching)
    return launchers


def busy_launchers(launchers: dict[int, str]) -> bool:
    connected = {int(pid) for row in sockets("-tnp", "state", "established") for pid in PID.findall(row)}
    for pid in launchers:
        if pid in connected:
            return True
        try:
            if any(task.read_text().strip() for task in (Path("/proc") / str(pid) / "task").glob("*/children")):
                return True
        except FileNotFoundError:
            continue  # The process or thread exited during the inspection.
    return False


def stop_launchers(port: int, wait: float = 8) -> None:
    deadline = time.monotonic() + wait
    while launchers := find_launchers(port):
        if not busy_launchers(launchers):
            break
        if time.monotonic() >= deadline:
            raise RuntimeError("A Game UI instance is still handling work. It was left running.")
        time.sleep(0.25)

    for pid, identity in launchers.items():
        if launcher_identity(pid) != identity:
            continue
        with suppress(ProcessLookupError):
            os.kill(pid, signal.SIGTERM)

    deadline = time.monotonic() + wait
    while find_launchers(port):
        if time.monotonic() >= deadline:
            raise RuntimeError("A previous Game UI listener did not shut down. No forced stop was used.")
        time.sleep(0.25)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("port", type=int, help="Port requested for the new launcher")
    args = parser.parse_args()
    if not 1 <= args.port <= 65535:
        parser.error("port must be between 1 and 65535")
    try:
        stop_launchers(args.port)
    except (OSError, RuntimeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
