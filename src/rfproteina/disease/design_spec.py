"""Write a condition spec that fixes one protein chain from a downloaded CIF.

The spec is the design problem ``rfd4-generate`` already reads. A protein binder
is 60-110 residues and a peptide binder is 8-20. The target chain keeps its
backbone internal coordinates and its sequence. Explicit target hotspots add
an atom-level condition. Ligand and nucleic binders do not get a
protein contig. The class label stays on the annotated CIF, not on extra atoms.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import zlib
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from rfproteina.disease.hotspot_input import PinnedHotspotInput
from rfproteina.disease.hotspots import HotspotPatch, HotspotRequest, resolve_hotspots

_BACKBONE = frozenset({"N", "CA", "C", "O"})
_LENGTHS = {"protein": "60-110", "peptide": "8-20"}
_MISSING = frozenset({".", "?"})
#: What one structure's CIF text may expand to, for a compressed file only. A
#: compressed file's size on disk does not bound what it decompresses into, so
#: the bound is taken after. A plain file is read whole, as it always was.
_TEXT_LIMIT = 64 * 1024 * 1024


def cif_text(source_cif: Path) -> str | None:
    """A structure's CIF text, decompressed by the suffix the file carries.

    The screen reads ``*_generated.cif.zst`` and ``*_generated.cif.gz`` designs,
    so a compressed path reaches this module through ``follow_up``, and
    ``inputs=...monomer-short.cif.zst`` is the documented way to run the model
    in the first place. Read as plain text a compressed design raised
    ``UnicodeDecodeError``, and the inverse-folding spec was silently not
    written for it.

    None when the file will not open, will not decompress, or will not decode.
    ``zstandard`` is not a declared dependency of this package -- it arrives
    with the model stack -- so a ``.zst`` file on a machine without it reads as
    unreadable rather than raising.
    """
    name = source_cif.name
    compressed = name.endswith((".zst", ".gz", ".gzip"))
    errors: tuple[type[BaseException], ...] = (OSError, EOFError, ValueError, MemoryError, zlib.error)
    try:
        if name.endswith(".zst"):
            try:
                import zstandard
            except ImportError:
                return None
            errors = (*errors, zstandard.ZstdError)
            with source_cif.open("rb") as handle:
                # ``stream_reader`` rather than ``decompress``, which demands an
                # embedded content size these writers do not always set.
                raw = zstandard.ZstdDecompressor().stream_reader(handle).read(_TEXT_LIMIT + 1)
        elif name.endswith((".gz", ".gzip")):
            with gzip.open(source_cif, "rb") as handle:
                raw = handle.read(_TEXT_LIMIT + 1)
        else:
            raw = source_cif.read_bytes()
    except errors:
        return None
    if compressed and len(raw) > _TEXT_LIMIT:
        return None
    try:
        return raw.decode("utf-8")
    except UnicodeError:
        return None


def structure_stem(source_cif: Path) -> str:
    """A structure's name without its format suffix or its compression.

    ``Path.stem`` takes one suffix off, so ``binder_0_generated.cif.zst`` named
    its spec ``binder_0_generated.cif.yaml``.
    """
    name = source_cif.name
    for compression in (".zst", ".gzip", ".gz"):
        if name.endswith(compression):
            name = name[: -len(compression)]
            break
    return Path(name).stem


def write_design_spec(
    source_cif: Path,
    work_dir: Path,
    *,
    chain: str,
    binder_kind: str,
    hotspots: HotspotRequest = (),
) -> Path | None:
    """Write ``{stem}.yaml`` beside ``source_cif``, or return None when no spec applies.

    ``chain`` is the RCSB entity id, or a label or author chain id. The contig
    uses the label chain id, which is what a preserved segment addresses.
    """
    spec = prepare_design_spec(source_cif, work_dir, chain=chain, binder_kind=binder_kind, hotspots=hotspots)
    return None if spec is None else spec.write()


@dataclass(frozen=True)
class PreparedDesignSpec:
    """A validated design spec and its resolved hotspot patch, if one was requested."""

    path: Path
    text: str
    hotspot_patch: HotspotPatch | None
    hotspot_input: PinnedHotspotInput | None = None

    def write(self) -> Path:
        """Save the rendered condition spec."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        if self.hotspot_input is not None:
            self.hotspot_input.write()
        self.path.write_text(self.text, encoding="utf-8", newline="\n")
        return self.path


def prepare_design_spec(
    source_cif: Path,
    work_dir: Path,
    *,
    chain: str,
    binder_kind: str,
    hotspots: HotspotRequest = (),
    hotspot_patch: HotspotPatch | None = None,
    hotspot_decision: bool = False,
    source_text: str | None = None,
    prefer_label_chain: bool = False,
    study_selection: dict | None = None,
) -> PreparedDesignSpec | None:
    """Validate the design request before any job artifacts are written.

    Conditioned jobs resolve atoms on a copy of the verified input and name a
    content-addressed sibling. Preparation validates every output before the
    job writer saves the sibling beside its spec.
    """
    if hotspots and hotspot_patch is not None:
        raise ValueError("Choose manual or preview hotspots, not both.")
    conditioned = bool(hotspots or hotspot_patch)
    length = _LENGTHS.get(binder_kind.casefold())
    if length is None:
        if conditioned:
            raise ValueError("Target hotspots apply only to protein and peptide binder generation.")
        return None
    if not chain.strip():
        if conditioned:
            raise ValueError("Target hotspots need a selected protein chain.")
        return None
    text = cif_text(source_cif) if source_text is None else source_text
    if text is None:
        if conditioned:
            raise ValueError(f"The hotspot input {source_cif.name} could not be read.")
        return None
    snapshot = None
    if conditioned:
        raw = text.encode("utf-8")
        digest = hashlib.sha256(raw).hexdigest()
        snapshot = PinnedHotspotInput(work_dir / f"hotspot-input-{digest}.cif", digest, raw)
    quoted = _yaml_quote(snapshot.path.name if snapshot else source_cif.name)
    if quoted is None:
        return None
    span = _polymer_span(text, chain.strip(), strict=conditioned, prefer_label_chain=prefer_label_chain)
    if span is None:
        if conditioned:
            raise ValueError(f"Target hotspots need a protein chain in mmCIF. Could not resolve chain {chain}.")
        return None
    asym, start, end = span
    patch = None
    if snapshot is not None:
        if hotspot_patch is not None:
            if hotspot_patch.chain != asym:
                raise ValueError(f"Hotspot choice is for chain {hotspot_patch.chain}, not resolved chain {asym}.")
            hotspots = tuple((number, atom) for number, atoms in hotspot_patch.residues for atom in atoms)
        if study_selection is not None and hotspot_patch is not None:
            from rfproteina.disease.hotspot_input import verify_study_selection

            patch = verify_study_selection(text, asym, (start, end), binder_kind, study_selection, hotspot_patch)
        else:
            patch = resolve_hotspots(source_cif, asym, start, end, hotspots, source_text=text)
        if not patch.residues or (hotspot_patch is not None and patch != hotspot_patch):
            raise ValueError("The hotspot patch does not match the resolved atoms on the reviewed structure.")
        snapshot.check_destination()
    return PreparedDesignSpec(
        work_dir / f"{structure_stem(source_cif)}.yaml",
        _render(quoted, length, asym, start, end, patch=patch, hotspot_decision=hotspot_decision),
        patch,
        snapshot,
    )


def _polymer_span(
    text: str, chain: str, *, strict: bool = False, prefer_label_chain: bool = False,
) -> tuple[str, int, int] | None:
    residues = _backbone_residues(text)
    if prefer_label_chain:
        chosen = [row for row in residues if row[0] == chain]
        if not chosen:
            # Older saved selections can contain a unique author-only ID. Never
            # borrow it when the requested label exists but has no usable backbone.
            chosen = [row for row in residues if row[2] == chain]
            if chosen and (len({row[0] for row in chosen}) != 1 or _declared_label(text, chain)):
                raise ValueError(f"Chain {chain} does not identify a unique protein with a resolved backbone.")
    else:
        chosen = [row for row in residues if row[1] == chain]
        if not chosen:
            chosen = [row for row in residues if chain in {row[0], row[2]}]
    if not chosen:
        return None
    by_asym: dict[str, set[int]] = {}
    order: list[str] = []
    for asym, _entity, _auth, seq in chosen:
        if asym not in by_asym:
            order.append(asym)
            by_asym[asym] = set()
        by_asym[asym].add(seq)
    if strict and len(order) != 1:
        raise ValueError(f"Chain {chain} is ambiguous in this file (label chains {', '.join(order)}).")
    asym = max(order, key=lambda name: (len(by_asym[name]), -order.index(name)))
    if not asym.isascii() or not asym.isalpha():
        return None
    seq_ids = sorted(by_asym[asym])
    # A missing residue number stays inside the span. The contig keeps every
    # residue that exists in that range and does not require a filled sequence.
    return asym, seq_ids[0], seq_ids[-1]


def _declared_label(text: str, chain: str) -> bool:
    from biotite.file import DeserializationError, InvalidFileError
    from biotite.structure.io.pdbx import CIFFile

    try:
        block = CIFFile.read(io.StringIO(text)).block
        return any(chain in block[table][column].as_array(str) for table, column in (
            ("struct_asym", "id"), ("atom_site", "label_asym_id"),
        ) if table in block and column in block[table])
    except (DeserializationError, InvalidFileError, KeyError, IndexError) as exc:
        raise ValueError(f"Could not verify whether {chain} is a deposited label in this CIF.") from exc


def _backbone_residues(text: str) -> list[tuple[str, str, str, int]]:
    """Label chain, entity id, author chain, and sequence id for complete backbone residues."""
    grouped: dict[tuple[str, int], set[str]] = {}
    identity: dict[tuple[str, int], tuple[str, str]] = {}
    for row in _atom_site_rows(text):
        if row.get("group_PDB") != "ATOM":
            continue
        asym = row.get("label_asym_id", "")
        entity = row.get("label_entity_id", "")
        auth = row.get("auth_asym_id", "")
        seq = _seq_id(row.get("label_seq_id", ""))
        atom = row.get("label_atom_id", "")
        if not asym or seq is None or atom not in _BACKBONE:
            continue
        key = (asym, seq)
        grouped.setdefault(key, set()).add(atom)
        identity.setdefault(key, (entity, auth))
    residues: list[tuple[str, str, str, int]] = []
    for (asym, seq), atoms in grouped.items():
        if atoms != _BACKBONE:
            continue
        entity, auth = identity[(asym, seq)]
        residues.append((asym, entity, auth, seq))
    return residues


def _atom_site_rows(text: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    index = 0
    found: list[dict[str, str]] = []
    while index < len(lines):
        if lines[index].strip() != "loop_":
            index += 1
            continue
        index += 1
        tags: list[str] = []
        while index < len(lines) and lines[index].lstrip().startswith("_"):
            tags.append(lines[index].strip().split()[0])
            index += 1
        width = len(tags)
        is_atom = bool(tags) and tags[0].startswith("_atom_site.")
        columns = [tag.removeprefix("_atom_site.") for tag in tags]
        pending: list[str] = []
        while True:
            if width and len(pending) >= width:
                row, pending = pending[:width], pending[width:]
                if is_atom:
                    found.append(dict(zip(columns, row, strict=True)))
                continue
            if index >= len(lines):
                break
            line = lines[index]
            if not pending and _ends_loop(line):
                break
            if line.startswith(";"):
                index = _consume_text_field(lines, index)
                pending.append("")
                continue
            pending.extend(_tokenize(line))
            index += 1
    return found


def _ends_loop(line: str) -> bool:
    stripped = line.strip()
    return stripped in {"", "#"} or stripped.startswith(("loop_", "data_", "save_", "_", "global_"))


def _consume_text_field(lines: list[str], index: int) -> int:
    index += 1
    while index < len(lines) and lines[index].strip() != ";":
        index += 1
    if index < len(lines):
        index += 1
    return index


def _tokenize(line: str) -> list[str]:
    tokens: list[str] = []
    cursor = 0
    while cursor < len(line):
        if line[cursor].isspace():
            cursor += 1
            continue
        if line[cursor] in {'"', "'"}:
            quote = line[cursor]
            cursor += 1
            start = cursor
            while cursor < len(line) and line[cursor] != quote:
                cursor += 1
            tokens.append(line[start:cursor])
            cursor += 1
            continue
        start = cursor
        while cursor < len(line) and not line[cursor].isspace():
            cursor += 1
        tokens.append(line[start:cursor])
    return tokens


def _seq_id(token: str) -> int | None:
    if token in _MISSING:
        return None
    try:
        value = int(token)
    except ValueError:
        return None
    if value < 0:
        return None
    return value


def _yaml_quote(value: str) -> str | None:
    if any(char in value for char in '"\\\n\r'):
        return None
    return f'"{value}"'


def backbone_spans(source_cif: Path) -> dict[str, tuple[int, int]]:
    """Label chain to the first and last residue that has N, CA, C, and O."""
    text = cif_text(source_cif)
    if text is None:
        raise ValueError(f"{source_cif.name} could not be read.")
    grouped: dict[str, list[int]] = {}
    for asym, _entity, _auth, seq in _backbone_residues(text):
        if not asym.isascii() or not asym.isalpha():
            continue
        grouped.setdefault(asym, []).append(seq)
    spans: dict[str, tuple[int, int]] = {}
    for asym, seq_ids in grouped.items():
        ordered = sorted(set(seq_ids))
        spans[asym] = (ordered[0], ordered[-1])
    return spans


_REFOLD_LABELS = {"af3": "AlphaFold 3", "local": "a local refold"}
_EDITED_DIR = "edited-inverse-fold"
_RUN_DIR = "run"


_PARTIAL = {
    "refine": (0.8, 0.8, "partial-refine"),
    "diversify": (0.3, 0.3, "partial-diversify"),
}


def partial_diffusion_command(mode: str) -> str:
    """A local partial-diffusion command. Names stay inside the post-design folder.

    ``refine`` starts near the end of the trajectory, so the fold stays close to
    the structure that was given. ``diversify`` starts earlier, so the model can
    leave a design that missed a filter. Neither value is a distance.
    """
    if mode not in _PARTIAL:
        raise ValueError("Choose refine or diversify.")
    backbone, latent, out_dir = _PARTIAL[mode]
    from rfproteina.disease.shards import ORIGINAL_EXPERIMENT

    return " ".join((
        "rfd4-generate",
        f"inference_experiment={ORIGINAL_EXPERIMENT}",
        f"inputs=partial-{mode}.yaml",
        f"generation.args.partial_t_backbone={backbone}",
        f"generation.args.partial_t_latent={latent}",
        "recycle_strategy=medium/front_loaded",
        "num_replicates=8",
        "batch_size=1",
        f"out_dir={out_dir}",
        "+disease.host=local",
    ))


def prepare_partial_diffusion(
    structure: bytes, destination: Path, *, mode: str, designed_chain: str,
) -> tuple[str, str]:
    """Copy a finished complex and write a target-fixed partial-diffusion command.

    The target backbone and sequence stay conditioned. The binder is the part
    that is noised and denoised. Proteina is not started.
    """
    command = partial_diffusion_command(mode)
    destination.mkdir(parents=True, exist_ok=True)
    edited = destination / "structure.cif"
    edited.write_bytes(structure)
    try:
        write_partial_diffusion_spec(edited, destination, designed_chain=designed_chain, mode=mode)
    except ValueError:
        edited.unlink(missing_ok=True)
        raise
    (destination / f"{mode}-command.txt").write_text(command + "\n", encoding="utf-8", newline="\n")
    if mode == "refine":
        what = (
            "Partial diffusion will add a little noise and denoise the binder, "
            "to refine its geometry while staying close to this complex."
        )
    else:
        what = (
            "Partial diffusion will add more noise and denoise the binder, "
            "to explore variants when this design misses a filter."
        )
    sentence = (
        f"{what} The target backbone and sequence stay fixed. The files are structure.cif and "
        f"partial-{mode}.yaml, in post-design next to the structure."
    )
    return sentence, command


def inverse_folding_command() -> str:
    """The local inverse-folding command, with names relative to its input folder.

    The working directory is the folder that holds ``inverse_folding.yaml``.
    Nothing in the command is a path on this machine.
    """
    from rfproteina.disease.shards import ORIGINAL_EXPERIMENT

    return " ".join((
        "rfd4-generate",
        f"inference_experiment={ORIGINAL_EXPERIMENT}",
        "inputs=inverse_folding.yaml",
        f"out_dir={_RUN_DIR}",
        "+disease.host=local",
        "generation=inverse_folding",
        "recycle_strategy=medium/flat",
        "num_replicates=8",
        "batch_size=1",
    ))


def prepare_edited_inverse_fold(
    edited_cif: bytes,
    destination: Path,
    *,
    designed_chain: str,
    refold: Sequence[str] = (),
) -> tuple[str, str]:
    """Write an inverse-folding input for an edited structure and say what was not run.

    The edited coordinates are the backbone Proteina would hold fixed. The designed
    chain's sequence is what that run would redesign. A refold is recorded only when
    one was asked for, and neither the sequence model nor the refold is started here.
    The sentence names files, not the directory that holds them.
    """
    if any(name not in _REFOLD_LABELS for name in refold):
        raise ValueError("An optional refold is not one this page prepares.")
    destination.mkdir(parents=True, exist_ok=True)
    edited = destination / "edited-structure.cif"
    edited.write_bytes(edited_cif)
    try:
        write_inverse_folding_spec(edited, destination, designed_chain=designed_chain)
    except ValueError:
        edited.unlink(missing_ok=True)
        raise
    command = inverse_folding_command()
    (destination / "command.txt").write_text(command + "\n", encoding="utf-8", newline="\n")
    if refold:
        _write_refold_request(destination, refold, status="waiting_for_sequence")
    sentence = (
        f"Proteina inverse-folding input is ready for chain {designed_chain}. "
        "That chain keeps this edited backbone and its sequence will be redesigned. "
        "Every other chain stays fixed. The files are edited-structure.cif and "
        "inverse_folding.yaml, in edited-inverse-fold next to the structure you edited."
    )
    if refold:
        names = ", ".join(_REFOLD_LABELS[name] for name in refold)
        sentence += (
            f" Optional refold recorded and not started: {names}. "
            "It applies only after that new sequence exists."
        )
    else:
        sentence += " No optional refold was selected."
    return sentence, command


def read_edited_sequence(destination: Path, *, designed_chain: str, refold: Sequence[str] = ()) -> str:
    """Read a finished inverse-folding sequence, and write a refold FASTA if one was asked for.

    The sequence is the polymer sequence in the generated structure, not the
    sequence the edited coordinates already carried. When that run has not been
    done, the sentence says so and repeats the command. A refold file is written
    only once a sequence exists.
    """
    if any(name not in _REFOLD_LABELS for name in refold):
        raise ValueError("An optional refold is not one this page prepares.")
    spec = destination / "inverse_folding.yaml"
    if not spec.is_file():
        raise ValueError("Prepare the Proteina sequence input before reading a designed sequence.")
    if refold:
        _write_refold_request(destination, refold, status="waiting_for_sequence")
    text, sample = _generated_text(destination / _RUN_DIR)
    if text is None:
        return (
            "No designed sequence yet. Proteina has not written a structure in "
            f"edited-inverse-fold/{_RUN_DIR}. From the edited-inverse-fold folder, run: "
            f"{inverse_folding_command()}"
        )
    from rfproteina.disease.screen import _polymer_sequences

    named = _polymer_sequences(text)
    sequence = named.get(designed_chain)
    if not sequence:
        raise ValueError(f"The generated structure {sample} has no sequence for chain {designed_chain}.")
    sentence = (
        f"Designed sequence for chain {designed_chain} from {sample}, "
        f"{len(sequence)} residues: {sequence}"
    )
    stored = _stored_refold(destination)
    methods = list(refold) or stored
    if methods:
        written = _write_refold_fasta(destination, text, designed_chain)
        _write_refold_request(destination, methods, status="fasta_ready" if written else "waiting_for_sequence")
        names = ", ".join(_REFOLD_LABELS[name] for name in methods)
        if written:
            sentence += (
                f" Optional refold FASTA written and not started: {names}. "
                "The request is edited-inverse-fold/refold/edited.fasta."
            )
        else:
            sentence += f" Optional refold recorded and not started: {names}."
    return sentence


def _write_refold_request(destination: Path, refold: Sequence[str], *, status: str) -> None:
    import json

    (destination / "refold-request.json").write_text(
        json.dumps({"methods": list(refold), "status": status}, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )


def _stored_refold(destination: Path) -> list[str]:
    import json

    path = destination / "refold-request.json"
    if not path.is_file():
        return []
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    methods = payload.get("methods") if isinstance(payload, dict) else None
    if not isinstance(methods, list):
        return []
    return [name for name in methods if name in _REFOLD_LABELS]


def finished_inverse_fold_text(destination: Path) -> str | None:
    """The structure Proteina wrote for an edited inverse-folding run, if it has."""
    text, _sample = _generated_text(destination / _RUN_DIR)
    return text


def _generated_text(run_dir: Path) -> tuple[str | None, str]:
    from rfproteina.disease.screen import _cif_text, _generated_cifs

    found = _generated_cifs(run_dir)
    if not found:
        return None, ""
    text = _cif_text(found[0])
    return text, found[0].name


def _write_refold_fasta(destination: Path, text: str, designed_chain: str) -> bool:
    from rfproteina.disease.refold_export import design_fasta

    made = design_fasta(text, example_id="edited", chain_of_interest=designed_chain)
    if isinstance(made, str):
        return False
    fasta, _chains, _residues = made
    folder = destination / "refold"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "edited.fasta").write_text(fasta, encoding="utf-8", newline="\n")
    return True


def write_inverse_folding_spec(
    generated_cif: Path,
    fresh_dir: Path,
    *,
    designed_chain: str,
) -> Path:
    """Write a condition spec that keeps this backbone and redesigns the designed chain.

    The designed chain gets backbone internal coordinates only. Its sequence and its
    sidechains stay free. Each other chain keeps its backbone and its sequence. The
    contig is those existing residue spans. No hotspot is set, and the file is written
    only inside ``fresh_dir``.
    """
    if not generated_cif.is_file():
        raise ValueError(f"{generated_cif.name} is not a generated structure.")
    spans = backbone_spans(generated_cif)
    designed = _resolve_chain(spans, designed_chain)
    if designed is None:
        raise ValueError("The designed chain is not in the generated structure.")
    targets = sorted(name for name in spans if name != designed)
    if not targets:
        raise ValueError("The generated structure has no target chain to keep.")
    fresh_dir.mkdir(parents=True, exist_ok=True)
    dest = fresh_dir / "inverse_folding.yaml"
    if dest.resolve() == generated_cif.resolve():
        raise ValueError("The inverse-folding spec would overwrite the generated structure.")
    quoted = _spec_input(generated_cif, fresh_dir)
    dest.write_text(_render_inverse(quoted, spans, designed, targets), encoding="utf-8", newline="\n")
    return dest


def write_partial_diffusion_spec(
    generated_cif: Path,
    fresh_dir: Path,
    *,
    designed_chain: str,
    mode: str,
) -> Path:
    """Write a spec that lets partial diffusion move the binder and holds the target.

    The contig is the existing binder and target spans. Only the target is
    conditioned, on backbone coordinates and sequence. The binder is left free
    so the noise schedule can change it.
    """
    if mode not in _PARTIAL:
        raise ValueError("Choose refine or diversify.")
    if not generated_cif.is_file():
        raise ValueError(f"{generated_cif.name} is not a generated structure.")
    spans = backbone_spans(generated_cif)
    designed = _resolve_chain(spans, designed_chain)
    if designed is None:
        raise ValueError("The designed chain is not in the generated structure.")
    targets = sorted(name for name in spans if name != designed)
    if not targets:
        raise ValueError("The generated structure has no target chain to keep.")
    fresh_dir.mkdir(parents=True, exist_ok=True)
    dest = fresh_dir / f"partial-{mode}.yaml"
    if dest.resolve() == generated_cif.resolve():
        raise ValueError("The partial-diffusion spec would overwrite the generated structure.")
    quoted = _spec_input(generated_cif, fresh_dir)
    dest.write_text(_render_partial(quoted, spans, designed, targets), encoding="utf-8", newline="\n")
    return dest


def _resolve_chain(spans: dict[str, tuple[int, int]], chain: str) -> str | None:
    text = chain.strip()
    if text in spans:
        return text
    letter = text.split("_", 1)[0]
    if letter in spans:
        return letter
    return None


def _spec_input(generated_cif: Path, fresh_dir: Path) -> str:
    source = generated_cif.resolve()
    try:
        relative = source.relative_to(fresh_dir.resolve(), walk_up=True)
    except ValueError:
        relative = source
    quoted = _yaml_quote(relative.as_posix())
    if quoted is None:
        raise ValueError("The generated structure path cannot be stored in the condition spec.")
    return quoted


def _span_token(asym: str, start: int, end: int) -> str:
    return f"{asym}{start}" if start == end else f"{asym}{start}-{end}"


def _render_inverse(
    quoted_name: str,
    spans: dict[str, tuple[int, int]],
    designed: str,
    targets: list[str],
) -> str:
    tokens = [_span_token(designed, *spans[designed])]
    for target in targets:
        tokens.append("/0")
        tokens.append(_span_token(target, *spans[target]))
    backbone = [
        f"        - select: \"sel('{chain}/*/*/[N,CA,C,O]') and not has_nan_coord()\"" for chain in (designed, *targets)
    ]
    sequence = [f"        - select: \"sel('{target}')\"" for target in targets]
    lines = [
        "# Inverse folding keeps the designed backbone and redesigns its sequence.",
        "# The target keeps its backbone and its sequence. No hotspot is set.",
        "binder:",
        f"  input: {quoted_name}",
        f'  contig: "{", ".join(tokens)}"',
        "  conditions:",
        "    C_CRDGRP:",
        "      1:",
        *backbone,
        "    C_SEQ:",
        "      true:",
        *sequence,
        "",
    ]
    return "\n".join(lines)


def _render_partial(
    quoted_name: str,
    spans: dict[str, tuple[int, int]],
    designed: str,
    targets: list[str],
) -> str:
    tokens = [_span_token(designed, *spans[designed])]
    for target in targets:
        tokens.append("/0")
        tokens.append(_span_token(target, *spans[target]))
    backbone = [
        f"        - select: \"sel('{target}/*/*/[N,CA,C,O]') and not has_nan_coord()\"" for target in targets
    ]
    sequence = [f"        - select: \"sel('{target}')\"" for target in targets]
    lines = [
        "# Partial diffusion moves the binder. The target backbone and sequence stay fixed.",
        "binder:",
        f"  input: {quoted_name}",
        f'  contig: "{", ".join(tokens)}"',
        "  conditions:",
        "    C_CRDGRP:",
        "      1:",
        *backbone,
        "    C_SEQ:",
        "      true:",
        *sequence,
        "",
    ]
    return "\n".join(lines)


def _render(
    quoted_name: str, length: str, asym: str, start: int, end: int, *, patch: HotspotPatch | None = None,
    hotspot_decision: bool = False,
) -> str:
    span = f"{asym}{start}" if start == end else f"{asym}{start}-{end}"
    backbone = f"sel('{asym}/*/*/[N,CA,C,O]') and not has_nan_coord()"
    sequence = f"sel('{asym}')"
    if patch is not None:
        comment = "# Target hotspots use the source mmCIF label_seq_id numbering.\n"
    elif hotspot_decision:
        comment = "# No hotspot was selected.\n"
    else:
        comment = "# No hotspot is set because the deposit does not name an interface.\n"
    spec = comment + (
        "binder:\n"
        f"  input: {quoted_name}\n"
        f'  contig: "{length}, /0, {span}"\n'
        "  conditions:\n"
        "    C_CRDGRP:\n"
        "      1:\n"
        f'        - select: "{backbone}"\n'
        "    C_SEQ:\n"
        "      true:\n"
        f'        - select: "{sequence}"\n'
    )
    if patch is not None:
        spec += "    C_HOT:\n      true:\n"
        spec += "".join(f'        - select: "{selector}"\n' for selector in patch.selections())
    return spec
