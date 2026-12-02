#!/usr/bin/env python3
"""Refuse installation of the retired MetFrag screen."""

from pathlib import Path
from typing import NoReturn

RETIRED = "retired_no_signal"


class InstallError(ValueError):
    """The prior MetFrag integration is no longer installable."""


def install(local_jar: Path | None = None) -> NoReturn:
    raise InstallError(RETIRED)


def main() -> NoReturn:
    raise SystemExit(f"MetFrag installation disabled: {RETIRED}")


if __name__ == "__main__":
    main()
