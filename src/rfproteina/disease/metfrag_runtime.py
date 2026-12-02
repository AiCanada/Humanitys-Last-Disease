"""Historical MetFrag release metadata and a disabled runtime interface."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import NoReturn

RELEASE = "2.6.11"
JAR_NAME = f"MetFragCommandLine-{RELEASE}.jar"
JAR_URL = f"https://github.com/ipb-halle/MetFragRelaunched/releases/download/v{RELEASE}/{JAR_NAME}"
JAR_BYTES = 98_616_254
JAR_SHA256 = "8c55322fbc706c76df109dd886257262029695837bb1fb2211d4b88d945d8cfb"
TIMEOUT_SECONDS = 120
THREADS = 2

_UNAVAILABLE = "metfrag_runtime_unavailable"
_INTEGRITY = "metfrag_runtime_integrity"
_TIMEOUT = "metfrag_timeout"
_DISK = "metfrag_scratch_limit"
_FAILURE = "metfrag_provider_failure"
_OUTPUT = "metfrag_output_unreadable"
RETIRED = "retired_no_signal"
BLOCKERS = frozenset({_UNAVAILABLE, _INTEGRITY, _TIMEOUT, _DISK, _FAILURE, _OUTPUT, RETIRED})


class MetfragRuntimeError(RuntimeError):
    """A named refusal from the retired MetFrag runtime."""


def release_directory() -> Path:
    """Return the former install location without probing it."""

    return Path(sys.prefix) / "share" / "metfrag" / RELEASE


def _verified_jar() -> NoReturn:
    raise MetfragRuntimeError(RETIRED)


def installed() -> bool:
    return False


def predict(
    peaks: bytes, database: bytes, *, precursor_mz: float, precursor_ppm: float, fragment_ppm: float, fragment_da: float
) -> NoReturn:
    raise MetfragRuntimeError(RETIRED)
