"""Resolve explicitly requested PPI hotspots against the generation input."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

from rfproteina.disease.hotspot_input import require_reviewed_input

HotspotRequest = tuple[tuple[int, str | None], ...]
PPI_BINDER_KINDS = frozenset({"protein", "peptide"})
_ATOM = r"[A-Z][A-Z0-9]{0,3}"
_SITE = re.compile(rf"([0-9]{{1,9}})(?::({_ATOM}))?", re.ASCII)
_BACKBONE = frozenset({"N", "CA", "C", "O", "OXT"})


def parse_hotspots(text: str | None, binder_kind: str) -> HotspotRequest:
    """Read comma-separated mmCIF label_seq_id or label_seq_id:atom entries."""
    if text is None or not text.strip():
        return ()
    if binder_kind.casefold() not in PPI_BINDER_KINDS:
        raise ValueError("Target hotspots apply only to protein and peptide binder generation.")
    sites: dict[tuple[int, str | None], None] = {}
    for token in text.split(","):
        match = _SITE.fullmatch(token.strip().upper())
        if match is None or int(match[1]) < 1:
            raise ValueError("Enter comma-separated hotspot residue numbers or residue:atom pairs.")
        sites[(int(match[1]), match[2])] = None
    return tuple(sites)


@dataclass(frozen=True)
class HotspotPatch:
    """The exact target atoms selected in the numbering used by the source CIF."""

    chain: str
    residues: tuple[tuple[int, tuple[str, ...]], ...]

    def selections(self) -> list[str]:
        """Return native atom selectors, with no user-supplied selector code."""
        return [
            f"sel('{self.chain}/*/{number}/[{','.join(atoms)}]') and not has_nan_coord()"
            for number, atoms in self.residues
        ]

    def record(self) -> dict[str, object]:
        """Record the effective, not just the requested, conditioning."""
        return {
            "condition": "C_HOT",
            "label_asym_id": self.chain,
            "residue_numbering": "label_seq_id",
            "residues": [
                {"label_seq_id": number, "label_atom_ids": list(atoms)} for number, atoms in self.residues
            ],
        }


def resolve_hotspots(
    source: Path, chain: str, start: int, end: int, request: HotspotRequest, *, source_text: str | None = None,
) -> HotspotPatch:
    """Resolve a manual request only on the verified public manual-entry reference."""
    try:
        text = source.read_bytes().decode("utf-8") if source_text is None else source_text
        require_reviewed_input(text)
    except (OSError, ValueError, KeyError) as exc:
        raise ValueError(f"Could not read {source.name} as a hotspot mmCIF input: {exc}") from exc
    return resolve_study_atoms(source, chain, start, end, request, source_text=text)


def resolve_study_atoms(
    source: Path, chain: str, start: int, end: int, request: HotspotRequest, *, source_text: str | None = None,
) -> HotspotPatch:
    """Read observed atoms for a study or inspection. Job authorization is separate."""
    import numpy as np

    from rfproteina.inference_utils.condition_spec import load_condition_spec_inputs

    try:
        text = source.read_bytes().decode("utf-8") if source_text is None else source_text
        with TemporaryDirectory(prefix="hotspot-input-") as directory:
            snapshot = Path(directory) / "input.cif"
            snapshot.write_bytes(text.encode("utf-8"))
            arr = load_condition_spec_inputs([snapshot])
    except (OSError, ValueError, KeyError) as exc:
        raise ValueError(f"Could not read {source.name} as a hotspot mmCIF input: {exc}") from exc

    eligible = (arr.chain_id == chain) & np.isfinite(arr.coord).all(axis=-1) & ~np.isin(arr.element, ("H", "D"))
    resolved: dict[int, set[str]] = {}
    for number, atom in request:
        if not start <= number <= end:
            raise ValueError(f"Hotspot {number} is outside target chain {chain}'s {start}-{end} span.")
        rows = eligible & (arr.res_id == number)
        available = {str(name) for name in arr.atom_name[rows] if re.fullmatch(_ATOM, str(name))}
        if not available:
            raise ValueError(f"Hotspot residue {number} has no resolved heavy atoms on target chain {chain}.")
        if atom is not None:
            if atom not in available:
                raise ValueError(f"Hotspot atom {number}:{atom} is missing or unresolved on target chain {chain}.")
            names = {atom}
        else:
            names = available - _BACKBONE
            if not names and "CA" in available and set(arr.res_name[rows]) == {"GLY"}:
                names = {"CA"}
            if not names:
                raise ValueError(f"Hotspot residue {number} has no resolved side-chain atoms. Name a specific atom.")
        resolved.setdefault(number, set()).update(names)
    return HotspotPatch(chain, tuple((number, tuple(sorted(atoms))) for number, atoms in sorted(resolved.items())))
