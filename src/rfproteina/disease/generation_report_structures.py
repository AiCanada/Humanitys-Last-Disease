"""Read the existing results viewer's display data for a local generation report."""

from collections import Counter, defaultdict
from collections.abc import Mapping
from dataclasses import dataclass, field
from math import isfinite
from pathlib import Path
from re import fullmatch

import gemmi

from rfproteina.disease.design_spec import cif_text
from rfproteina.disease.results_actions import binder_sequences
from rfproteina.disease.screen import sample_cifs
from rfproteina.disease.secondary_structure import pdb_view_cif, secondary_structure_view
from rfproteina.disease.structure_view import structure_trios
from rfproteina.utils.metrics_files import file_sha256


@dataclass(frozen=True)
class Backbone:
    chain: str
    points: tuple[tuple[float, float, float], ...]
    codes: str = ""
    numbers: tuple[int, ...] = ()
    guides: tuple[tuple[float, float, float] | None, ...] = ()


@dataclass(frozen=True)
class RefoldScores:
    """Values in the saved method's native units, with no aggregate or re-scoring."""

    ipsae_min: float
    iptm: float
    pose_rmsd: float


@dataclass(frozen=True)
class StructurePanel:
    label: str
    source: tuple[Backbone, ...]
    target: tuple[Backbone, ...]
    binder: tuple[Backbone, ...]
    sequences: tuple[tuple[str, str], ...] = field(repr=False)
    original: bool
    scores: dict[str, RefoldScores] = field(default_factory=dict)


_READ_ERRORS = (OSError, ValueError, RuntimeError, IndexError, KeyError, OverflowError)


def _observed(atoms: dict, row: int) -> tuple[float, float, float] | None:
    """Keep zero occupancy and missing coordinates out of the printed trace."""
    try:
        occupancy = float(atoms["occupancy"][row] or "1") if "occupancy" in atoms else 1.0
        point = tuple(float(atoms["Cartn_" + axis][row] or "") for axis in "xyz")
    except (KeyError, ValueError):
        return None
    return point if occupancy > 0 and isfinite(occupancy) and all(map(isfinite, point)) else None


def _guide(
    atoms: dict, spans: list[int], model: str, chain: str, number: int, alt: str
) -> tuple[float, float, float] | None:
    """Use only observed C and O sites from the viewer's own residue spans."""
    sites = {}
    for start, stop in zip(spans[::2], spans[1::2], strict=True):
        for row in range(start, stop + 1):
            name = atoms["label_atom_id"][row]
            if name not in ("C", "O") or atoms["label_asym_id"][row] != chain:
                continue
            if "pdbx_PDB_model_num" in atoms and (atoms["pdbx_PDB_model_num"][row] or "1") != model:
                continue
            if atoms["label_seq_id"][row] != str(number):
                continue
            alternate = atoms["label_alt_id"][row] if "label_alt_id" in atoms else None
            if alternate and alternate != alt:
                continue
            if (point := _observed(atoms, row)) and sites.setdefault(name, point) != point:
                return None
    if "C" in sites and "O" in sites and sites["C"] != sites["O"]:
        return tuple(o - c for o, c in zip(sites["O"], sites["C"], strict=True))
    return None


def _backbones(text: str, chains: tuple[str, ...]) -> dict[str, Backbone]:
    """Match viewer annotations to their exact atom rows in the first displayed model.

    Never substitute an author ID or a navigator's side-chain anchor. Minimal
    files can still provide a plain trace without any conformation records.
    """
    try:
        try:
            display = secondary_structure_view(text)
        except _READ_ERRORS:
            display = {"cif": pdb_view_cif(text)}
        block = gemmi.cif.read_string(display.get("cif", text)).sole_block()
        atoms = block.get_mmcif_category("_atom_site.")
        model = (atoms["pdbx_PDB_model_num"][0] or "1") if "pdbx_PDB_model_num" in atoms else "1"
    except _READ_ERRORS:
        return {}
    if not all(key in atoms for key in ("label_asym_id", "label_atom_id", "label_seq_id")):
        return {}
    selected = {name: defaultdict(list) for name in chains if fullmatch(r"[A-Za-z0-9_-]{1,12}", name)}
    for row, atom in enumerate(atoms["label_atom_id"]):
        chain = atoms["label_asym_id"][row]
        if atom != "CA" or chain not in selected:
            continue
        if "pdbx_PDB_model_num" in atoms and (atoms["pdbx_PDB_model_num"][row] or "1") != model:
            continue
        if "type_symbol" in atoms and (atoms["type_symbol"][row] or "C").upper() != "C":
            continue
        number = atoms["label_seq_id"][row] or ""
        if not number.isdecimal() or len(number) > 12 or not (point := _observed(atoms, row)):
            continue
        alt = (atoms["label_alt_id"][row] or "") if "label_alt_id" in atoms else ""
        occupancy = float(atoms["occupancy"][row] or "1") if "occupancy" in atoms else 1.0
        rank = (-occupancy, bool(alt), alt != "A", alt)
        selected[chain][int(number)].append((rank, row, point))

    codes = ["?"] * len(atoms["label_atom_id"])
    for start, stop, code, *_ in display.get("secondary_structure", ()):
        codes[start : stop + 1] = [code] * (stop - start + 1)
    observed = {
        (chain, number): (anchor, spans)
        for anchor, frame, chain, number, spans in display.get("secondary_residues", ())
        if frame == model and chain in selected
    }
    traces = {}
    for chain, residues in selected.items():
        points, marks, numbers, guides = [], [], [], []
        for number, options in sorted(residues.items()):
            rank, row, point = min(options)
            if any(r == rank and other != point for r, _, other in options):
                continue
            anchor, spans = observed.get((chain, number), (None, ()))
            if anchor is not None and row != anchor:
                continue
            code = codes[row] if anchor == row else "?"
            points.append(point)
            numbers.append(number)
            marks.append(code)
            guides.append(_guide(atoms, spans, model, chain, number, rank[-1]) if code == "E" else None)
        if points:
            traces[chain] = Backbone(chain, tuple(points), "".join(marks), tuple(numbers), tuple(guides))
    return traces


def _sequences(text: str, binder: tuple[Backbone, ...]) -> tuple[tuple[str, str], ...]:
    """Only show an explicitly saved, uniquely attributed viewer sequence."""
    if not binder:
        return ()
    try:
        block = gemmi.cif.read_string(text).sole_block()
        strands = Counter(
            name.strip()
            for row in block.find_values("_entity_poly.pdbx_strand_id")
            for name in gemmi.cif.as_string(row).split(",")
        )
        catalog = [{"sample": "display", "complex_token": "local", "binder_chains": [b.chain]} for b in binder]
        raw = text.encode("utf-8")
        saved = binder_sequences(catalog, lambda _: raw)
    except _READ_ERRORS:
        return ()
    return tuple(
        (trace.chain, item.sequence)
        for trace, item in zip(binder, saved, strict=True)
        if item.found
        and item.strand == trace.chain
        and strands[trace.chain] == 1
        and fullmatch("[A-Z]+", item.sequence)
    )


def _digest(path: Path) -> str | None:
    try:
        return file_sha256(path)
    except OSError:
        return None


def _matching_scores(
    rows: Mapping[str, Mapping], digest: str, target: tuple[Backbone, ...], binder: tuple[Backbone, ...],
    directory: Path, path: Path,
) -> dict[str, RefoldScores]:
    """Bind accepted results to the actual illustrated complex, including its chain roles."""
    if not target or len(binder) != 1:
        return {}
    scores = {}
    from rfproteina.disease.archive_redaction import digest_matches

    target_ids = sorted(trace.chain for trace in target)
    for method, row in rows.items():
        if (
            not digest_matches(directory, path, row["design_sha256"], digest)
            or row["binder_chain"] != binder[0].chain
            or sorted(row["target_chains"]) != target_ids
        ):
            continue
        metrics = row["metrics"]
        scores[method] = RefoldScores(metrics["ipsae_min"], metrics["iptm"], metrics["target_aligned_binder_ca_rmsd"])
    return scores


def structure_panels(
    directory: Path,
    entry_id: str,
    chain: str,
    sample_order: tuple[str, ...],
    *,
    scored_rows: Mapping[str, Mapping[str, Mapping]] | None = None,
) -> tuple[StructurePanel, ...]:
    """Join saved views to this run's own screen ordinals without exposing sample names."""
    try:
        designs = {name: number for number, name in enumerate(sample_cifs(directory), 1)}
        trios = structure_trios(directory, entry_id=entry_id, chain=chain)
    except _READ_ERRORS:
        return ()
    counts = Counter(sample_order)
    order = {name: n for n, name in enumerate(sample_order, 1) if name and counts[name] == 1}
    panels = []
    originals = {}
    for trio in sorted(trios, key=lambda item: order.get(item.sample, len(sample_order) + 1)):
        if trio.sample not in designs:
            continue
        label = f"Sample {order[trio.sample]}" if trio.sample in order else f"Design {designs[trio.sample]}"
        rows = scored_rows.get(trio.sample, {}) if scored_rows and trio.sample in order else {}
        digest = _digest(trio.complex_file) if rows else None
        text = cif_text(trio.complex_file)
        if not text:
            continue
        traces = _backbones(text, trio.target_chains + trio.binder_chains)
        shared = set(trio.target_chains).intersection(trio.binder_chains)
        target = tuple(traces[c] for c in trio.target_chains if c in traces and c not in shared)
        binder = tuple(traces[c] for c in trio.binder_chains if c in traces and c not in shared)
        if not target and not binder:
            continue
        source = ()
        if trio.disease_file != trio.complex_file:
            key = (trio.disease_file, trio.disease_chains)
            if key not in originals:
                original = cif_text(trio.disease_file)
                originals[key] = tuple(_backbones(original, trio.disease_chains).values()) if original else ()
            source = originals[key]
        scores = {}
        if digest and digest == _digest(trio.complex_file):
            scores = _matching_scores(rows, digest, target, binder, directory, trio.complex_file)
        panels.append(
            StructurePanel(label, source or target, target, binder, _sequences(text, binder), bool(source), scores)
        )
    return tuple(panels)
