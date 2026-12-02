"""Compatibility entrypoints for the retired TNP worker."""

from pathlib import Path
from typing import NoReturn

RETIRED = "retired_no_signal"


class ProfileError(ValueError):
    """A named refusal from the retired profiler."""


def profile(sequence: str, directory: Path) -> NoReturn:
    raise ProfileError(RETIRED)


def main() -> NoReturn:
    raise SystemExit(RETIRED)


if __name__ == "__main__":
    main()
