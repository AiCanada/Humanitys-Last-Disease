#!/usr/bin/env python
"""Export the two human assay inputs from the local EPA httk release, without running simulations."""

from __future__ import annotations

import hashlib
import os
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from rfproteina.disease import httk, httk_identity

_PACKAGE_ROWS = """
stopifnot(as.character(utils::packageVersion("httk")) == "2.7.4")
d <- as.data.frame(httk::chem.physical_and_invitro.data)
cols <- c("CAS", "DTXSID", "Human.Clint", "Human.Clint.Reference", "Human.Clint.pValue",
          "Human.Funbound.plasma", "Human.Funbound.plasma.Reference")
selected <- match(tolower(cols), tolower(names(d)))
stopifnot(!anyNA(selected), !anyDuplicated(selected))
utils::write.table(d[,selected], stdout(), sep="\\t", quote=FALSE, na="", row.names=FALSE, col.names=FALSE)
"""


def build_index(raw: bytes, identities: dict[tuple[str, str], str]) -> bytes:
    """Keep unambiguous human reference rows only. Never impute a missing measurement."""
    rows = [line.split("\t") for line in raw.decode("utf-8").splitlines()]
    if not rows or any(len(row) != 7 for row in rows):
        raise ValueError("Unexpected EPA httk assay table")
    cas = Counter(row[0] for row in rows)
    substances = Counter(row[1] for row in rows)
    return "".join(
        "\t".join(row) + "\n"
        for row in sorted(rows)
        if cas[row[0]] == substances[row[1]] == 1 and (row[0], row[1]) in identities
        and row[3] in httk._CLINT_REFERENCES and row[6] in httk._FUP_REFERENCES
    ).encode("ascii")


def export() -> bytes:
    executable = httk.runtime_path()
    if executable is None:
        raise ValueError("Configure the local R runtime for EPA httk 2.7.4 first.")
    identities = httk_identity.load_index()
    with tempfile.TemporaryDirectory() as work:
        data = subprocess.run(
            [str(executable), "--vanilla", "-e", _PACKAGE_ROWS], cwd=work,
            env={**os.environ, **dict.fromkeys(("TMPDIR", "TMP", "TEMP"), ".")},
            stdin=subprocess.DEVNULL, capture_output=True, check=True, timeout=60,
        ).stdout
    if len(data) > 8 * 1024**2:
        raise ValueError("Unexpected EPA httk reference size")
    return build_index(data, identities)


def install() -> Path:
    from rfproteina.disease import httk_quality

    target = httk_quality.index_path()
    if target.exists() or target.is_symlink():
        httk_quality.load_index()
        return target
    data = export()
    if hashlib.sha256(data).hexdigest() != httk_quality.INDEX_SHA256:
        raise ValueError("The EPA human assay index differs from the verified 2.7.4 release.")
    with tempfile.TemporaryDirectory(dir=target.parent) as staging:
        part = Path(staging) / "inputs.tsv"
        part.write_bytes(data)
        os.replace(part, target)
    httk_quality.load_index()
    return target


if __name__ == "__main__":
    try:
        install()
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        raise SystemExit("Could not verify the EPA httk human assay index.") from exc
    print("Verified human assay index for EPA httk 2.7.4.")
