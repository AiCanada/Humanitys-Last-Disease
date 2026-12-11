"""Verify reviewed mmCIF content and preserve the exact input used for a hotspot choice."""

from __future__ import annotations

import hashlib
import io
import json
import os
import re
import stat
from contextlib import suppress
from dataclasses import dataclass, replace
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

from rfproteina.disease import hotspot_sources as sources

if TYPE_CHECKING:
    from biotite.structure.io.pdbx import CIFFile

    from rfproteina.disease.hotspots import HotspotPatch
    from rfproteina.disease.structures import StructureOption

_HOTSPOT_COLUMNS = frozenset({"condition_hotspot_1_atom", "hotspot_1_atom", "mask_hotspot_1_atom", "c_hot"})
_HAS_HOTSPOT_COLUMN = re.compile(
    r"(?i)(?<!\S)_atom_site\.(?:" + "|".join(sorted(_HOTSPOT_COLUMNS)) + r")(?=\s|$)"
)


def read_cif(text: str) -> CIFFile:
    from biotite.file import DeserializationError, InvalidFileError
    from biotite.structure.io.pdbx import CIFFile

    try:
        cif = CIFFile.read(io.StringIO(text))
        if len(cif) != 1 or "atom_site" not in cif.block:
            raise ValueError("Expected one mmCIF block with an atom table.")
        return cif
    except (DeserializationError, InvalidFileError, IndexError, KeyError) as exc:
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
    if reviewed is None or reviewed is not sources.REVIEWED_ENTRIES["1YCR"]:
        raise ValueError(message)


def _replay_target(selection: dict, cif: CIFFile, chain: str) -> StructureOption:
    from rfproteina.disease.structures import StructureOption, structure_selector

    entry = str(cif.block["entry"]["id"].as_item())
    # A prepared archive job from an older release can still identify its original
    # row by the stored selector. Never guess the source or label for an upload.
    info = selection.get("target", {"entry_id": entry, "chain": chain, "group": "protein", "source": "rcsb"})
    if (not isinstance(info, dict) or set(info) != {"entry_id", "chain", "group", "source"}
            or not all(isinstance(value, str) and value for value in info.values())):
        raise ValueError("Missing the selected study target.")
    option = StructureOption(info["group"], "", info["entry_id"], info["chain"], "", False, info["source"])
    archived = option.source == "rcsb" and sources.public_entry_id(option.entry_id) == entry
    if (option.source != "upload" and not archived) or structure_selector(option) != selection.get("selector"):
        raise ValueError("The study receipt identifies a different archive, source or chain.")
    return option


def _replay_choices(path: Path, text: str, chain: str, binder_kind: str, selection: dict) -> HotspotPatch:
    from rfproteina.disease.hotspot_preview import HotspotPreview, validate_choices
    from rfproteina.disease.structures import structure_selector

    cif = read_cif(text)
    target = _replay_target(selection, cif, chain)
    submitted = selection["choices"]
    if (not isinstance(submitted, list) or not submitted
            or not all(isinstance(row, dict) and isinstance(row.get("choice_id"), str) for row in submitted)):
        raise ValueError("The study receipt must contain the selected evidence.")
    if any(row.get("source") not in {"Supported by a study", "Reference-complex interface", "Picked in 3D viewer"}
           for row in submitted):
        raise ValueError("These atoms do not belong to eligible study or viewer evidence.")
    preview = HotspotPreview([target], [path], binder_kind)
    # Free picks on the individually fingerprinted picker references can be
    # reconstructed from their exact manifest without a publication lookup.
    if any(row["source"] != "Picked in 3D viewer" or row.get("reference_interface") for row in submitted):
        preview.run()
    selector = structure_selector(target)
    chosen = []
    for row in submitted:
        if row["source"] == "Picked in 3D viewer":
            view = preview.viewer_payload(selector)
            if not view or not view["view_id"]:
                raise ValueError("These coordinates have no authorized 3D selection.")
            atoms = {(r[1], r[2]): r[0] for r in view["atoms"]}
            serials = [str(atoms[(p["label_seq_id"], atom)]) for p in row["positions"] for atom in p["label_atom_ids"]]
            choice, = preview.apply_viewer_choices({selector: view["view_id"] + "|" + ",".join(serials)})[selector]
            chosen.append(choice)
        else:
            chosen.append(row["choice_id"])
    if len(set(chosen)) != len(chosen):
        raise ValueError("The study receipt repeats a selection.")
    card = preview.snapshot()[selector]
    if target.entry_id == "2FID":
        # The first publication of this reviewed site predated the method field.
        old = tuple(
            card.bind(replace(i, choice_id=None, experimental_method=None)) for i in card.evidence
            if i.source == "Supported by a study" and i.choice_id and i.experimental_method
        )
        card = replace(card, evidence=(*card.evidence, *old))
    patch, verified = validate_choices(target, path, card, tuple(chosen))
    records = {item.choice_id: item.record() for item in verified}
    if any(json.dumps(records.get(row["choice_id"]), sort_keys=True) != json.dumps(row, sort_keys=True)
           for row in submitted):
        raise ValueError("The recorded hotspot evidence differs from the verified study or viewer selection.")
    return patch


def verify_study_selection(
    text: str, chain: str, span: tuple[int, int], binder_kind: str, selection: dict, expected: HotspotPatch,
) -> HotspotPatch:
    """Re-derive a selected patch from public evidence on immutable input bytes."""
    raw = text.encode("utf-8")
    if selection.get("mode") != "selected" or hashlib.sha256(raw).hexdigest() != selection.get("input_sha256"):
        raise ValueError("The study selection does not match the verified input.")
    with TemporaryDirectory(prefix="hotspot-study-") as directory:
        path = Path(directory) / "input.cif"
        path.write_bytes(raw)
        try:
            cif = read_cif(text)
            if reviewed_reference(cif) is sources.REVIEWED_ENTRIES["1YCR"]:
                from rfproteina.disease.hotspots import resolve_study_atoms

                if "target" in selection:
                    _replay_target(selection, read_cif(text), chain)
                request = tuple((n, atom) for n, names in expected.residues for atom in names)
                patch = resolve_study_atoms(path, chain, *span, request, source_text=text)
            else:
                patch = _replay_choices(path, text, chain, binder_kind, selection)
        except (KeyError, TypeError, IndexError, OSError, ValueError) as exc:
            raise ValueError(f"Could not verify the selected hotspot evidence: {exc}") from exc
    if patch != expected or patch.chain != chain:
        raise ValueError("The verified study selection and requested hotspot atoms differ.")
    return patch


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
