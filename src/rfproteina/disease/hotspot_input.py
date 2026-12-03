"""Verify reviewed mmCIF content and preserve the exact input used for a hotspot choice."""

from __future__ import annotations

import hashlib
import io
import os
import re
import stat
from contextlib import suppress
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import hotspot_sources as sources

if TYPE_CHECKING:
    from biotite.structure.io.pdbx import CIFFile

_HOTSPOT_COLUMNS = frozenset({"condition_hotspot_1_atom", "hotspot_1_atom", "mask_hotspot_1_atom", "c_hot"})
_HAS_HOTSPOT_COLUMN = re.compile(
    r"(?i)(?<!\S)_atom_site\.(?:" + "|".join(sorted(_HOTSPOT_COLUMNS)) + r")(?=\s|$)"
)


def read_cif(text: str) -> CIFFile:
    from biotite.file import InvalidFileError
    from biotite.structure.io.pdbx import CIFFile

    try:
        cif = CIFFile.read(io.StringIO(text))
        if len(cif) != 1 or "atom_site" not in cif.block:
            raise ValueError("Expected one mmCIF block with an atom table.")
        return cif
    except (InvalidFileError, IndexError, KeyError) as exc:
        raise ValueError("Could not read the input's mmCIF atom table.") from exc


def hotspot_columns(cif: CIFFile) -> list[str]:
    return [name for name in cif.block["atom_site"] if name.casefold() in _HOTSPOT_COLUMNS]


def _without_columns(cif: CIFFile) -> str:
    table = cif.block["atom_site"]
    for name in hotspot_columns(cif):
        del table[name]
    return cif.serialize()


def without_file_hotspots(text: str) -> str:
    """Keep implicit hotspot columns out of the direct-CIF generation fallback."""
    if not _HAS_HOTSPOT_COLUMN.search(text):
        return text
    cif = read_cif(text)
    return _without_columns(cif) if hotspot_columns(cif) else text


def has_file_hotspots(text: str) -> bool:
    """Detect active or ambiguous hotspot marks in a direct generation input."""
    if not _HAS_HOTSPOT_COLUMN.search(text):
        return False
    cif = read_cif(text)
    return any(
        value.casefold() not in {"0", "false", ".", "?"}
        for name in hotspot_columns(cif)
        for value in cif.block["atom_site"][name].as_array(str)
    )


def reviewed_reference(cif: CIFFile) -> sources.ReviewedEntry | None:
    """Check the archive identity and coordinates, consuming this independent parse."""
    # Biotite preserves untouched categories in their original textual form.
    # Hash before reading entry.id so the category is serialized exactly as in
    # the reviewed archive fingerprint.
    digest = hashlib.sha256(_without_columns(cif).encode()).hexdigest()
    entry = cif.block.get("entry")
    if entry is None or "id" not in entry:
        return None
    file_id = sources.public_entry_id(str(entry["id"].as_item()))
    reviewed = sources.REVIEWED_ENTRIES.get(file_id)
    if reviewed is None or digest != reviewed.reference_sha256:
        return None
    return reviewed


def require_reviewed_input(text: str) -> None:
    message = "Hotspot selection requires the reviewed human 1YCR structure."
    try:
        reviewed = reviewed_reference(read_cif(text))
    except (ValueError, KeyError, IndexError) as exc:
        raise ValueError(message) from exc
    if reviewed is None:
        raise ValueError(message)


@dataclass(frozen=True)
class PinnedHotspotInput:
    path: Path
    digest: str
    data: bytes

    def check_destination(self) -> bool:
        """Return whether a matching, independent snapshot is already present."""
        try:
            before = self.path.lstat()
        except FileNotFoundError:
            return False
        if not stat.S_ISREG(before.st_mode) or before.st_nlink > 1:
            raise ValueError(f"Hotspot input snapshot {self.path.name} must be an independent regular file.")
        with self.path.open("rb") as handle:
            current = os.fstat(handle.fileno())
            if not stat.S_ISREG(current.st_mode) or not os.path.samestat(before, current):
                raise ValueError(f"Hotspot input snapshot {self.path.name} changed while it was being checked.")
            actual = hashlib.file_digest(handle, "sha256").hexdigest()
        after = self.path.lstat()
        if not stat.S_ISREG(after.st_mode) or after.st_nlink > 1 or not os.path.samestat(before, after):
            raise ValueError(f"Hotspot input snapshot {self.path.name} changed while it was being checked.")
        if actual != self.digest:
            raise ValueError(f"Hotspot input snapshot {self.path.name} has different bytes. It was not overwritten.")
        return True

    def write(self) -> None:
        """Save exact bytes without ever replacing an existing entry."""
        if self.check_destination():
            return
        try:
            handle = self.path.open("xb")
        except FileExistsError:
            # Another job with identical source bytes may have supplied it.
            if self.check_destination():
                return
            raise
        created = None
        try:
            with handle:
                created = os.fstat(handle.fileno())
                handle.write(self.data)
                handle.flush()
        except OSError:
            # Remove only our incomplete file, after closing the handle so this
            # also works when Windows refuses to unlink open files.
            with suppress(OSError):
                if created is not None and os.path.samestat(created, self.path.lstat()):
                    self.path.unlink()
            raise
        if not self.check_destination():
            raise ValueError(f"Hotspot input snapshot {self.path.name} disappeared before it could be used.")
