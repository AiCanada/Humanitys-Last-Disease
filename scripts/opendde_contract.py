"""Small shared invariants of the OpenDDE score-file format."""

import hashlib
import json
import posixpath
import re
from collections.abc import Iterable
from pathlib import PurePosixPath, PureWindowsPath

SampleKey = tuple[str, int, int]


def score_path(value: str, root: str) -> PurePosixPath:
    """Canonicalize a score file's Windows, WSL or repository-relative path."""
    def normalized(text: str) -> str:
        path = PureWindowsPath(text).as_posix()
        drive = re.match(r"^([a-zA-Z]):/", path)
        if drive:
            return f"/mnt/{drive[1].lower()}/{path[drive.end():]}"
        return path

    return PurePosixPath(posixpath.normpath(posixpath.join(normalized(root), normalized(value))))


def inventory_sha256(samples: Iterable[SampleKey]) -> str:
    encoded = json.dumps(sorted(samples), separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def is_sha256(value: object) -> bool:
    return isinstance(value, str) and re.fullmatch(r"[a-f0-9]{64}", value) is not None
