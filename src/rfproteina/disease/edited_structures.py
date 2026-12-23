"""Local copies from the structure editor. No caller-supplied paths or overwrites."""

from __future__ import annotations

import math
import os
import re
import stat
import unicodedata
from collections import Counter
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease.results_compare import looks_like_pdb

if TYPE_CHECKING:
    import gemmi

STRUCTURE_LIMIT = 12 * 1024 * 1024
REPOSITORY = Path(__file__).resolve().parents[3]
# JSON escaping can expand every byte of a file (and the name).
SAVE_REQUEST_LIMIT = 2 * STRUCTURE_LIMIT + 4096
_RESERVED = re.compile(r"(?:CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\.|$)", re.IGNORECASE)
_PDB_ORDER = re.compile(r"REMARK 950 HUMAN BOND (\d{1,6}) (\d{1,5}) (\d{1,5}) ([0-3])\s*")


def copy_name(name: object, extension: str) -> str:
    if not isinstance(name, str) or extension not in ("pdb", "cif"):
        raise ValueError("Choose a name and a supported coordinate format.")
    stem = re.sub(r"\.(?:mmcif|cif|pdb)$", "", unicodedata.normalize("NFC", name.strip()), flags=re.IGNORECASE)
    if (
        not re.fullmatch(r"[\w -][\w .()-]{0,79}", stem)
        or stem.endswith((" ", "."))
        or ".." in stem
        or _RESERVED.match(stem)
        or len(stem.encode()) > 220
    ):
        raise ValueError("Use a name of up to 80 letters, numbers, spaces, hyphens or underscores.")
    return f"{stem}.{extension}"


def edited_bonds(block: gemmi.cif.Block) -> list[list[int]]:
    """Translate persistent site IDs to renderer rows. Zero overrides a distance-inferred bond."""
    import gemmi

    entries = block.find_mmcif_category("_human_bond.")
    if not entries:
        return []
    ids = [gemmi.cif.as_string(value) for value in block.find_values("_atom_site.id")]
    rows = {key: i for i, key in enumerate(ids)}
    models = [gemmi.cif.as_string(v) or "1" for v in block.find_values("_atom_site.pdbx_PDB_model_num")]
    table = block.find("_human_bond.", ["atom_id_1", "atom_id_2", "value_order"])
    if len(rows) != len(ids) or "" in rows or len(table) != len(entries) or (models and len(models) != len(ids)):
        raise ValueError("Bonds need unique atom identifiers and an order.")
    pairs: dict[tuple[int, int], int] = {}
    for first, second, order in table:
        left = rows.get(gemmi.cif.as_string(first))
        right = rows.get(gemmi.cif.as_string(second))
        if (
            left is None or right is None or left == right or order not in ("0", "1", "2", "3")
            or (models and models[left] != models[right])
        ):
            raise ValueError("A bond has invalid endpoints or order.")
        key = (min(left, right), max(left, right))
        if key in pairs:
            raise ValueError("A bond is listed more than once.")
        pairs[key] = int(order)
    return [[a, b, order] for (a, b), order in pairs.items()]


def read_edited_cif(content: str) -> gemmi.cif.Document:
    import gemmi

    try:
        document = gemmi.cif.read_string(content)
        block = document.sole_block()
        coords = block.find("_atom_site.", ["Cartn_x", "Cartn_y", "Cartn_z"])
        if not coords or not all(abs(gemmi.cif.as_number(v)) < 2**128 - 2**103 for row in coords for v in row):
            raise ValueError
        ids = [gemmi.cif.as_string(v) for v in block.find_values("_atom_site.id")]
        if len(ids) != len(coords) or len(set(ids)) != len(ids) or "" in ids:
            raise ValueError
        edited_bonds(block)
    except (RuntimeError, ValueError, IndexError) as error:
        raise ValueError("Check the mmCIF atom identifiers, coordinates and bonds.") from error
    return document


def _check_cif_sites(block: gemmi.cif.Block) -> None:
    """Reject tables that have coordinates but no usable atom identities."""
    import gemmi

    count = len(block.find_values("_atom_site.id"))
    for fields in (("type_symbol",), ("label_atom_id", "auth_atom_id"), ("label_comp_id", "auth_comp_id")):
        columns = [block.find_values("_atom_site." + field) for field in fields]
        available = [column for column in columns if len(column) == count]
        if not available or any(
            not any(gemmi.cif.as_string(col[i]).strip() for col in available) for i in range(count)
        ):
            raise ValueError("Check the mmCIF atom identifiers, coordinates and bonds.")


def _check_pdb(content: str) -> None:
    """Validate frame-local serials, optional global CONECT and editor overrides."""
    frames: list[set[int]] = []
    model_numbers: set[int] = set()
    frame: int | None = None
    connections: list[tuple[int | None, int, int]] = []
    overrides: set[tuple[int, int, int]] = set()
    try:
        for line in content.splitlines():
            if line.startswith("MODEL "):
                number = int(line[6:].strip())
                if frame is not None or number in model_numbers or (frames and not model_numbers):
                    raise ValueError
                model_numbers.add(number)
                frame = len(frames)
                frames.append(set())
            elif line.startswith("ENDMDL"):
                if frame is None or not frames[frame]:
                    raise ValueError
                frame = None
            elif line.startswith(("ATOM  ", "HETATM")):
                if not frames:
                    frames.append(set())
                if model_numbers and frame is None:
                    raise ValueError
                serial = int(line[6:11])
                serials = frames[frame or 0]
                if (
                    serial < 1 or serial in serials or len(line) < 54 or not line[12:16].strip()
                    or not line[17:20].strip() or not line[22:26].strip()
                    or not all(abs(float(line[i:i + 8])) < 2**128 - 2**103 for i in (30, 38, 46))
                    or not all(math.isfinite(float(v)) for v in (line[54:60], line[60:66]) if v.strip())
                ):
                    raise ValueError
                int(line[22:26])
                serials.add(serial)
            elif line.startswith("CONECT"):
                start = int(line[6:11])
                ends = Counter(int(line[i:i + 5]) for i in range(11, 31, 5) if line[i:i + 5].strip())
                if not ends or start in ends or max(ends.values()) > 3:
                    raise ValueError
                connections.extend((frame, start, end) for end in ends)
            elif line.startswith("REMARK 950 HUMAN BOND "):
                match = _PDB_ORDER.fullmatch(line)
                if not match:
                    raise ValueError
                ordinal, left, right, _ = map(int, match.groups())
                key = (ordinal - 1, min(left, right), max(left, right))
                if left == right or key in overrides:
                    raise ValueError
                overrides.add(key)
        if not frames or frame is not None:
            raise ValueError
        for index, a, b in connections:
            records = frames if index is None else [frames[index]]
            if not any(a in row and b in row for row in records):
                raise ValueError
        if any(i < 0 or i >= len(frames) or a not in frames[i] or b not in frames[i] for i, a, b in overrides):
            raise ValueError
    except (ValueError, OverflowError, IndexError) as error:
        raise ValueError("Check the PDB atom identifiers, coordinates and bonds.") from error


def validate_copy(content: object, extension: str) -> bytes:
    """A copy must be readable by the same viewer that will reopen it."""
    from rfproteina.disease.secondary_structure import secondary_structure_view

    if not isinstance(content, str) or not content or re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f\ud800-\udfff]", content):
        raise ValueError("Choose a readable coordinate file.")
    data = content.encode()
    if len(data) > STRUCTURE_LIMIT:
        raise ValueError("The edited copy exceeds the 12 MiB structure limit.")
    if extension == "cif":
        _check_cif_sites(read_edited_cif(content).sole_block())
    elif extension == "pdb" and looks_like_pdb(content):
        _check_pdb(content)
    else:
        raise ValueError("Choose a matching coordinate format.")
    try:
        secondary_structure_view(content, require_coordinates=True)
    except (RuntimeError, ValueError, IndexError, KeyError) as error:
        raise ValueError("The edited copy cannot be reopened in the viewer.") from error
    return data


def save_edited_structure(repository: Path, payload: object) -> str:
    """Publish only a complete copy, with exclusive creation even on simultaneous saves."""
    if not isinstance(payload, dict) or set(payload) != {"name", "format", "content"}:
        raise ValueError("Expected a name, format and coordinate file.")
    name = copy_name(payload["name"], payload["format"])
    data = validate_copy(payload["content"], payload["format"])
    folder = repository.resolve(strict=True)
    for part in ("disease_runs", "edited_structures"):
        folder /= part
        folder.mkdir(exist_ok=True)
        info = folder.lstat()
        if not stat.S_ISDIR(info.st_mode) or getattr(info, "st_reparse_tag", 0) or folder.resolve() != folder:
            raise ValueError("The edited structures folder is unavailable.")
    destination = folder / name
    with destination.open("xb") as stream:
        try:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        except OSError:
            stream.close()
            destination.unlink(missing_ok=True)
            raise
    return name
