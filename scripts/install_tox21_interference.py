#!/usr/bin/env python3
"""Install the verified local reference for Tox21 assay interference."""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path
from zipfile import BadZipFile

from rfproteina.disease.tox21_interference_install import install
from rfproteina.disease.tox21_reference import index_path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, metavar="DIRECTORY",
                        help="use previously downloaded original CSV, description JSON and SID SDF files")
    args = parser.parse_args()
    try:
        report = install(index_path(), sources=args.sources)
    except (OSError, ValueError, sqlite3.Error, BadZipFile) as exc:
        print(f"Tox21 reference installation failed: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(report, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
