"""Coordinate writers that publish verified screen inputs into a run directory."""

from __future__ import annotations

import os
import stat
import tempfile
import time
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path, PureWindowsPath


def _lock_stat(path: Path) -> os.stat_result:
    info = path.lstat()
    if (not stat.S_ISREG(info.st_mode)
            or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT):
        raise FileExistsError("The lock path is occupied by a non-regular file.")
    return info


@contextmanager
def input_writer_lock(path: Path) -> Iterator[None]:
    """Lock a stable file without replacing or truncating it. Closing releases the lock."""
    flags = os.O_RDWR | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        descriptor = os.open(path, flags | os.O_CREAT | os.O_EXCL, 0o600)
    except OSError as error:
        # Windows may report access denied when the occupying object is a directory.
        try:
            _lock_stat(path)
        except FileNotFoundError:
            raise error from None
        descriptor = os.open(path, flags)
    try:
        if not os.path.samestat(_lock_stat(path), os.fstat(descriptor)):
            raise FileExistsError("The lock path changed while it was opened.")
        if os.name == "nt":
            import msvcrt

            msvcrt.locking(descriptor, msvcrt.LK_LOCK, 1)
        else:
            import fcntl

            deadline = time.monotonic() + 10
            while True:
                try:
                    fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    if time.monotonic() >= deadline:
                        raise
                    time.sleep(0.05)
        if not os.path.samestat(_lock_stat(path), os.fstat(descriptor)):
            raise FileExistsError("The lock path changed while waiting for the lock.")
        yield
    finally:
        os.close(descriptor)


@contextmanager
def publish_new_files(directory: Path, pending: dict[str, bytes], *, prefix: str) -> Iterator[None]:
    """Link complete files in insertion order. Roll back this writer's links on failure."""
    if not pending:
        yield
        return
    for name in (*pending, prefix):
        if not name or name in {".", ".."} or ":" in name or PureWindowsPath(name).name != name:
            raise ValueError("Screen input staging requires plain filenames.")
    with tempfile.TemporaryDirectory(dir=directory, prefix=prefix) as staging_dir:
        staged = Path(staging_dir)
        published = []
        try:
            for name, payload in pending.items():
                path = staged / name
                with path.open("xb") as stream:
                    path.chmod(0o600)
                    stream.write(payload)
                    stream.flush()
                    os.fsync(stream.fileno())
            for name in pending:
                os.link(staged / name, directory / name)
                published.append(name)
            yield
        except BaseException:
            # A replacement that raced this transaction belongs to its author.
            for name in reversed(published):
                target = directory / name
                try:
                    if os.path.samestat(target.lstat(), (staged / name).stat()):
                        target.unlink()
                except FileNotFoundError:
                    continue
            raise
