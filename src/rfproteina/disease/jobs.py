"""Write the generation input for one downloaded structure."""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass
from pathlib import Path

from rfproteina.disease.class_tokens import CLASS_CONDITION_DIM, inference_class_record
from rfproteina.disease.design_spec import PreparedDesignSpec, prepare_design_spec, structure_stem
from rfproteina.disease.hotspot_input import without_file_hotspots
from rfproteina.disease.hotspots import HotspotPatch, HotspotRequest
from rfproteina.disease.publish import repository_relative, write_text_atomically
from rfproteina.disease.tokens import INFERENCE_CLASS


def write_job(
    source_cif: Path,
    work_dir: Path,
    *,
    binder_kind: str = "protein",
    target_id: str = "",
    chain: str = "",
    hotspots: HotspotRequest = (),
) -> dict:
    """Write an annotated CIF that asks for a clear combination and no search reward.

    Generation is not started. The source coordinates are copied unchanged.
    ``binder_kind`` selects which liability axes the request marks clear.
    A protein or peptide binder also gets a condition spec when ``chain`` is a
    parsed protein polymer. ``design_spec`` is null when that spec was not written.
    """
    return prepare_job(
        source_cif, work_dir, binder_kind=binder_kind, target_id=target_id, chain=chain, hotspots=hotspots,
    ).write()


@dataclass(frozen=True)
class PreparedJob:
    annotated: Path
    receipt: Path
    annotated_text: str
    design: PreparedDesignSpec | None
    binder_kind: str
    target_id: str
    selection: dict | None

    def write(self) -> dict:
        self.annotated.parent.mkdir(parents=True, exist_ok=True)
        design = None if self.design is None else self.design.write()
        self.annotated.write_text(self.annotated_text, encoding="utf-8")
        spec = {
            "annotated_cif": repository_relative(self.annotated),
            "design_spec": None if design is None else repository_relative(design),
            "class_name": "requested_clear",
            "binder_kind": self.binder_kind,
            "target_id": self.target_id,
            "class_condition_dim": CLASS_CONDITION_DIM,
            "search": None,
            "generation_started": False,
        }
        if self.design is not None and self.design.hotspot_patch is not None:
            spec["hotspot_conditioning"] = self.design.hotspot_patch.record()
        if self.selection is not None:
            selection = self.selection
            if self.design is not None and self.design.hotspot_input is not None:
                selection = {
                    **selection,
                    "generation_spec_sha256": hashlib.sha256(self.design.text.encode("utf-8")).hexdigest(),
                    "generation_input_cif": self.design.hotspot_input.path.name,
                }
            spec["hotspot_selection"] = selection
        write_text_atomically(self.receipt, json.dumps(spec, indent=2))
        return spec


def check_job_destinations(work_dir: Path, stem: str, *, requested: bool) -> None:
    """Check every filename the job writer or generator will use before writing."""
    if work_dir.exists() and (not work_dir.is_dir() or not os.access(work_dir, os.W_OK | os.X_OK)):
        raise ValueError("The job directory is not writable.")
    for name in (f"{stem}.yaml", f"{stem}.annotated.cif", f"{stem}.job.json", stem):
        path = work_dir / name
        regular = path.is_dir() if name == stem else path.is_file()
        if path.is_symlink() or (path.exists() and not regular):
            raise ValueError(f"Job destination {name} has the wrong type. Choose a fresh output directory.")
        if regular and not os.access(path, os.W_OK):
            raise ValueError(f"Job destination {name} is not writable.")
    check_hotspot_destination(work_dir, stem, requested=requested)


def prepare_job(
    source_cif: Path,
    work_dir: Path,
    *,
    binder_kind: str = "protein",
    target_id: str = "",
    chain: str = "",
    hotspots: HotspotRequest = (),
    hotspot_patch: HotspotPatch | None = None,
    selection: dict | None = None,
    prefer_label_chain: bool = False,
) -> PreparedJob:
    stem = structure_stem(source_cif)
    check_job_destinations(work_dir, stem, requested=bool(hotspots or hotspot_patch))
    source_text = None
    mode = selection.get("mode") if selection is not None else None
    if hotspots or hotspot_patch is not None or mode in {"manual", "selected"}:
        expected_mode = "manual" if hotspots else "selected"
        if (selection is None and not hotspots) or (selection is not None and mode != expected_mode):
            raise ValueError("Hotspot conditioning requires a matching verified hotspot selection.")
        if not hotspots and hotspot_patch is None:
            raise ValueError("An accepted hotspot selection is missing its verified atom patch.")
        raw = source_cif.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if selection is None:
            selection = {"mode": "manual", "choices": [], "input_sha256": digest}
        elif selection.get("input_sha256") != digest:
            raise ValueError("The input file no longer matches the accepted hotspot digest.")
        source_text = raw.decode("utf-8")
    resolved_chain = chain.strip() or _chain_from_name(source_cif)
    prepared = prepare_design_spec(
        source_cif,
        work_dir,
        chain=resolved_chain,
        binder_kind=binder_kind,
        hotspots=hotspots,
        hotspot_patch=hotspot_patch,
        hotspot_decision=selection is not None,
        source_text=source_text,
        prefer_label_chain=prefer_label_chain,
        study_selection=selection if mode == "selected" else None,
    )
    if prepared is None and (work_dir / f"{stem}.yaml").exists():
        raise ValueError(
            f"An existing condition spec would replace this job's input for {stem}. Choose a fresh directory."
        )
    # The condition-spec parser ignores all input conditions. The direct-CIF
    # fallback must explicitly drop hotspot columns too. Keep the download intact.
    text = without_file_hotspots(source_cif.read_text(encoding="utf-8") if source_text is None else source_text)
    record = inference_class_record(INFERENCE_CLASS, binder_kind=binder_kind, target_id=target_id)
    return PreparedJob(
        work_dir / f"{stem}.annotated.cif", work_dir / f"{stem}.job.json",
        text.rstrip() + "\n" + record, prepared, binder_kind, target_id, selection,
    )


def check_hotspot_destination(work_dir: Path, stem: str, *, requested: bool) -> None:
    """Keep new and archived hotspot runs from reusing an existing output tree."""
    if not (work_dir / stem).exists():
        return
    previous = work_dir / f"{stem}.yaml"
    if not requested:
        if not previous.is_file():
            return
        with previous.open(encoding="utf-8") as handle:
            if not any(line.strip().startswith("C_HOT:") for line in handle):
                return
    raise ValueError("This target already has generation output. Choose a fresh output directory for hotspot runs.")


def _chain_from_name(source_cif: Path) -> str:
    _prefix, separator, chain = source_cif.stem.rpartition("_")
    if not separator:
        return ""
    return chain
