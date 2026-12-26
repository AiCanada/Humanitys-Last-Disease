"""Review saved generations and deliver a checked, selection-scoped laboratory ZIP."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import stat
import tempfile
from collections import Counter, defaultdict
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from datetime import date
from itertools import groupby
from pathlib import Path, PurePosixPath
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile

import gemmi
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from rfproteina.disease import handoff_reference, screen, target_interface_attribution
from rfproteina.disease.archive_redaction import (
    CIF_SUFFIXES,
    FILENAME,
    archived_entry,
    digest_matches,
    redact_cif_author,
)
from rfproteina.disease.binder_refold_summary import CAMPAIGN_CRITERIA, METHODS
from rfproteina.disease.bond_angle_calibration import pinned_reference_digest
from rfproteina.disease.bond_angle_screen import CALIBRATION_BARS, CALIBRATION_METHOD, validate_calibration
from rfproteina.disease.campaign_receipts import parse_campaign_json
from rfproteina.disease.codon_design import (
    CodingDesign,
    DesignConstraintError,
    DesignSearchLimitError,
    optimize_coding_sequence,
)
from rfproteina.disease.generation_report_data import RunInput, _identity, _saved_study
from rfproteina.disease.generation_report_locale import report_language, tr
from rfproteina.disease.handoff_evidence import (
    MetricTable,
    Observation,
    experimental,
    experimental_snapshot,
    metric_interest,
    metric_tables,
    observations,
    read_saved_screen,
    refold_identity,
    refold_rows,
    refold_verdicts,
    screen_identity,
)
from rfproteina.disease.handoff_molecules import (
    Component,
    MolecularIdentity,
    chain_signatures,
    identify,
    whole_fixed_chains,
)
from rfproteina.disease.handoff_protein import DEFAULT_TAG, PROTEIN_METRIC_FIELDS, compute_protein_metrics
from rfproteina.disease.handoff_qualification import REVIEW_FILE, ExperimentalReview, reconcile_experiment
from rfproteina.disease.pdbcheck_screen import PDBCHECK_BARS
from rfproteina.disease.publish import scrub_for_upload, scrubbed_json
from rfproteina.disease.structure_view import _fixed_labels, _spec_path
from rfproteina.disease.synthesis import screen_sequence
from rfproteina.disease.synthesis import verdicts as synthesis_verdicts
from rfproteina.disease.trace import VALIDATION_FILE
from rfproteina.disease.validation_checks import SYNTHESIS_REVIEW_RECEIPT, _candidates, _inventory
from rfproteina.utils.metrics_files import RECEIPT, file_sha256, file_version

if __package__:
    from .handoff_assessment import ASSESSMENTS_FILE, assess_candidate
    from .handoff_guide import BLOCK_SIZE, render_guide
    from .handoff_request import RESPONSE_FIELDS, Brief, parse_brief, shareable_title
    from .handoff_request import InvalidBriefError as InvalidBriefError
    from .handoff_submission import submission_note
    from .handoff_summary import (
        GUIDE_NAME,
        NOTE_NAME,
        SUMMARY_NAME,
        measurement_totals,
        modality_label,
        qualification_totals,
        recorded_status,
        render_summary,
    )
    from .library import ordered_reads
    from .report_export import _check_run, render_saved_pdf
else:
    from handoff_assessment import ASSESSMENTS_FILE, assess_candidate
    from handoff_guide import BLOCK_SIZE, render_guide
    from handoff_request import RESPONSE_FIELDS, Brief, parse_brief, shareable_title
    from handoff_request import InvalidBriefError as InvalidBriefError
    from handoff_submission import submission_note
    from handoff_summary import (
        GUIDE_NAME,
        NOTE_NAME,
        SUMMARY_NAME,
        measurement_totals,
        modality_label,
        qualification_totals,
        recorded_status,
        render_summary,
    )
    from library import ordered_reads
    from report_export import _check_run, render_saved_pdf


class ArchiveChangedError(ValueError):
    pass


class InvalidSelectionError(ValueError):
    pass


_PRIVATE_KEY = re.compile(
    r"(?:^|[_-])(?:api[_-]?key|password|secret|credential|authorization|access[_-]?token|"
    r"private[_-]?key|username|hostname|account)(?:$|[_-])",
    re.I,
)
_STRUCTURE_SUFFIXES = (*CIF_SUFFIXES, ".pdb", ".pdb.gz", ".pdb.zst")
_RUN_PROVENANCE = {
    "generation.json",
    "generation_plan.json",
    FILENAME,
    "config.yaml",
    "effective_config.yaml",
    "resolved_config.yaml",
    SYNTHESIS_REVIEW_RECEIPT,
}
_STATUS_COLUMNS = ("run_id", "candidate_id", "scope", "evidence", "method", "status", "blocker", "source")
_OBS_COLUMNS = (
    "run_id",
    "candidate_id",
    "scope",
    "method",
    "source",
    "record_location",
    "verification",
    "recorded_verdict",
    "blocker",
    "field",
    "value",
    "value_type",
    "unit",
    "scale",
    "operator",
    "threshold",
    "corpus_provenance",
    "context_json",
)
_ARTIFACT_COLUMNS = (
    "path",
    "run_id",
    "candidate_id",
    "kind",
    "status",
    "blocker",
    "source",
    "original_sha256",
    "original_digest_basis",
    "archived_sha256",
    "exported_sha256",
    "size",
)
_SYNTHESIS_REQUEST_NAME = "Synthesis-Request-Draft.csv"
_SYNTHESIS_REQUEST_COLUMNS = (
    "run_id", "candidate_id", "component_id", "status", "coding_sequence_file", "coding_genbank_file",
    "cloning_plan_file", "coding_dna_sha256", "coding_length_bp", "coding_gc_fraction",
    "coding_host_profile", "codon_profile_sha256", "encoded_tag_name", "encoded_tag_position",
    "encoded_tag_protein_sequence", "tag_encoded_in_insert", "excluded_coding_dna_motifs",
    "production_route_review", "vendor", "vector", "assembly_method", "flank_5p", "flank_3p",
    "insertion_junctions", "order_reference",
)
_INVENTORY_KINDS = (
    "candidate_index",
    "component_index",
    "generated_design",
    "designed_sequence",
    "proposed_production_sequences",
    "proposed_coding_insert_fasta",
    "proposed_coding_insert_genbank",
    "proposed_cloning_plan",
    "proposed_synthesis_request_draft",
    "cif_derived_molecular_graph",
    "isomeric_smiles",
    "saved_ligand_nomination",
    "matched_saved_molecular_graph",
    "laboratory_workbook",
    "package_guide",
    "full_run_generation_report",
    "evidence_status",
    "recorded_metrics",
    "candidate_assessments",
    "experimental_records",
    "method_evidence",
    "conditioning_input",
    "run_provenance",
    "refold_record",
    "refold_prediction",
    "refold_confidence",
    "research_trace",
    "submission_note",
    "handoff_summary",
    "recipient_guide",
    "other_verified_artifacts",
)
_TAGGED_FASTA = "sequences_tagged.fasta"
_SYNTHESIS_METHODS = {"protein": "Recombinant (E. coli pET)", "peptide": "SPPS"}
_DISULFIDE_FIELDS = ("disulfide_pairs", "disulfide_pair_residues", "disulfide_basis", "redox_guidance")


class _ExactProteinSequence(str):
    """A residue-verified protein sequence or its computed production sequence."""


def _digest(data: bytes | memoryview) -> str:
    return hashlib.sha256(data).hexdigest()


def _clean(value: object, memo: dict[str, str] | None = None) -> object:
    """Keep recorded numbers and scientific names while scrubbing private text."""
    # A preview repeats thousands of keys, labels and statuses. Never reuse
    # redaction results between documents, or retain arbitrary large text.
    if memo is None:
        memo = {}
    if isinstance(value, dict):
        return {
            _clean(str(key), memo): "[redacted]" if _PRIVATE_KEY.search(str(key)) else _clean(item, memo)
            for key, item in value.items()
        }
    if isinstance(value, list | tuple):
        return [_clean(item, memo) for item in value]
    if isinstance(value, _ExactProteinSequence):
        # A real amino-acid sequence can resemble a credential. Preserve the
        # verified molecular identity already delivered in CIF and FASTA.
        return value
    if isinstance(value, str):
        if value in memo:
            return memo[value]
        cleaned = scrub_for_upload(value)
        if len(value) <= 256 and len(memo) < 4096:
            memo[value] = cleaned
        return cleaned
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    return value


def _json(value: object) -> str:
    return json.dumps(_clean(value), ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def _read_json(path: Path) -> dict:
    try:
        value = parse_campaign_json(path.read_text(encoding="utf-8-sig"))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError, RecursionError):
        return {}


def _local_file(root: Path, raw: object) -> Path | None:
    if not isinstance(raw, str) or not raw:
        return None
    name = PurePosixPath(raw.replace("\\", "/"))
    if name.is_absolute() or any(part in {"..", "."} or ":" in part for part in name.parts):
        return None
    path = root.joinpath(*name.parts)
    try:
        if path.is_file() and path.resolve(strict=True) == path and path.is_relative_to(root):
            return path
    except (OSError, RuntimeError):
        pass
    return None


def _stored_file(root: Path, raw: object) -> Path | None:
    """Resolve only an explicit saved run-relative path or its relocated sample path."""
    if not isinstance(raw, str):
        return None
    relative = screen._samples_location(raw)
    name = relative or raw
    found = _local_file(root, name)
    if found is not None:
        return found
    plain = name.removesuffix(".zst").removesuffix(".gzip").removesuffix(".gz")
    if plain.endswith(".cif"):
        candidates = [path for suffix in ("", ".zst", ".gz", ".gzip") if (path := _local_file(root, plain + suffix))]
        if candidates and len({screen._design_text(path) for path in candidates}) == 1:
            return candidates[0]
    return None


@dataclass(frozen=True)
class FileState:
    sha: str
    size: int
    version: tuple[int, ...]


def _snapshot(folder: Path) -> dict[Path, FileState]:
    """Hash every saved file, including evidence outside the viewer's index."""
    try:
        if folder.resolve(strict=True) != folder or not folder.is_dir():
            raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")
    except OSError as exc:
        raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.") from exc

    def changed(error: OSError) -> None:
        raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.") from error

    def read(path: Path) -> tuple[Path, FileState] | None:
        try:
            before = path.lstat()
            if path.is_junction() or path.resolve(strict=True) != path:
                raise InvalidSelectionError("An archived run contains a link or a special file.")
            if stat.S_ISDIR(before.st_mode):
                return None
            if not stat.S_ISREG(before.st_mode):
                raise InvalidSelectionError("An archived run contains a link or a special file.")
            digest = file_sha256(path)
            if file_version(before) != file_version(path.stat()):
                raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")
            return path, FileState(digest, before.st_size, file_version(before))
        except OSError as exc:
            raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.") from exc

    def paths() -> Iterator[Path]:
        for parent, dirs, names in folder.walk(on_error=changed):
            # Refuse junctions before allowing walk() to descend.
            for name in dirs:
                if read(parent / name) is not None:
                    raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")
            for name in names:
                yield parent / name

    return dict(result for result in ordered_reads(read, paths()) if result is not None)


def _revision(runs: list[tuple[str, Path, dict[Path, FileState]]]) -> str:
    value = [
        (key, [(p.relative_to(folder).as_posix(), state.sha, state.version) for p, state in sorted(files.items())])
        for key, folder, files in runs
    ]
    return _digest(json.dumps(value, separators=(",", ":")).encode())


def _safe_name(value: str) -> str:
    name = re.sub(r"[^A-Za-z0-9._-]", "_", value).strip(". ")[:66] or "file"
    if re.fullmatch(r"(?:CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\..*)?", name, re.I):
        name = "file_" + name
    return name


def _source_name(folder: Path, path: Path, suffix: str | None = None) -> str:
    relative = path.relative_to(folder).as_posix()
    name = path.name.removesuffix(".zst").removesuffix(".gzip").removesuffix(".gz")
    stem = Path(name).stem
    extension = suffix if suffix is not None else Path(name).suffix.lower()
    return f"{_safe_name(stem)}-{_digest(relative.encode())[:10]}{extension}"


def _candidate_id(run_id: str, folder: Path, path: Path) -> str:
    key = (path.parent.relative_to(folder) / screen._design_stem(path.name)).as_posix()
    return f"{run_id}-{_digest(key.encode())[:20]}"


@dataclass
class RefoldArtifact:
    method: str
    record: dict
    source: Path
    files: dict[str, Path]
    blocker: str = ""


@dataclass
class Candidate:
    id: str
    example: str
    path: Path
    identity: MolecularIdentity
    raw_sha: str
    decoded_sha: str
    screen_status: str
    screen_blocker: str
    refold_status: str
    refolds: list[dict]
    experimental: dict
    metrics: list[dict]
    artifacts: list[RefoldArtifact] = field(default_factory=list)
    gaps: list[str] = field(default_factory=list)
    target_interface: dict = field(default_factory=dict)
    pdbcheck: dict = field(default_factory=dict)
    calibrated_bond_angle_status: str = "not_recorded"
    calibrated_bond_angle_blocker: str = ""
    calibrated_angles: dict = field(default_factory=dict)
    reference_matches: bool = False
    experiment_review: ExperimentalReview = field(default_factory=ExperimentalReview)
    public_reference: dict = field(default_factory=dict)

    @property
    def selectable(self) -> bool:
        return bool(self.identity.designed and self.decoded_sha and not self.identity.blocker)

    @property
    def pdbcheck_status(self) -> str:
        if not self.pdbcheck:
            return "not_recorded"
        if self.pdbcheck.get("status") != "reported":
            return "unresolved"
        if self.pdbcheck["steric"] > PDBCHECK_BARS["steric_max"]:
            return "fail"
        if self.pdbcheck["tight"] > PDBCHECK_BARS["tight_max"]:
            return "review"
        return "pass"

    @property
    def pdbcheck_blocker(self) -> str:
        status = self.pdbcheck_status
        if status == "fail":
            return "pdbcheck_steric_limit"
        if status == "review":
            return "pdbcheck_tight_review"
        if status == "not_recorded":
            return "pdbcheck_not_recorded"
        return self.pdbcheck.get("blocker", "")

    @property
    def suggested(self) -> bool:
        return (self.selectable and self.identity.verified_roles and self.refold_status == "pass"
                and not self.target_interface.get("qualification_blocker")
                and self.pdbcheck_status not in {"fail", "review", "unresolved"}
                and self.experiment_review.status not in {"fail", "unresolved"}
                and self.calibrated_bond_angle_status != "fail"
                and self.calibrated_bond_angle_blocker != "calibrated_bond_angle_conflicting_receipts")

    @property
    def computational_verdict(self) -> str:
        # A recorded numeric result is still shown when the archived reference
        # differs. It cannot establish a verified failure or pass on this scale.
        if (self.target_interface.get("qualification_blocker")
                or (self.calibrated_bond_angle_status == "fail" and self.reference_matches)
                or self.refold_status == "fail" or self.pdbcheck_status == "fail"):
            return "fail"
        return "unresolved" if self.computational_blockers else "pass"

    @property
    def scientific_qualification_status(self) -> str:
        if self.computational_verdict == "fail" or self.experiment_review.status == "fail":
            return "verified_fail"
        # A pass describes only the checked, recorded criteria for this candidate.
        return "incomplete" if self.scientific_qualification_blockers else "verified_pass"

    @property
    def computational_blockers(self) -> list[str]:
        reasons = []
        if self.identity_status != "verified" or self.screen_status != "verified":
            reasons.append("qualification_identity_unverified")
        if blocker := self.target_interface.get("qualification_blocker") or self.target_interface.get("blocker"):
            reasons.append(blocker)
        elif self.target_interface.get("qualification_status") != "intended_contact_observed":
            reasons.append("qualification_intended_contact_unconfirmed")
        if self.pdbcheck_blocker:
            reasons.append(self.pdbcheck_blocker)
        if self.calibrated_bond_angle_status in {"pass", "fail"} and not self.reference_matches:
            reasons.append("calibrated_bond_angle_reference_mismatch")
        elif self.calibrated_bond_angle_blocker:
            reasons.append(self.calibrated_bond_angle_blocker)
        elif self.calibrated_bond_angle_status != "pass":
            reasons.append("calibrated_bond_angle_not_recorded")
        if self.refold_status == "fail":
            reasons.append("refold_criterion_failed")
        elif self.refold_status == "unresolved":
            reasons.append("refold_criterion_unresolved")
        elif self.refold_status != "pass":
            reasons.append("qualification_refold_not_applicable")
        return reasons

    @property
    def scientific_qualification_blockers(self) -> list[str]:
        reasons = self.computational_blockers
        if self.experiment_review.blocker:
            reasons.append(self.experiment_review.blocker)
        elif self.experiment_review.status != "pass":
            reasons.append("experimental_qualification_not_established")
        return reasons

    @property
    def identity_status(self) -> str:
        if not self.selectable:
            return "blocked"
        return "verified" if self.identity.verified_roles else "usable_unverified"


@dataclass
class ReviewedRun:
    id: str
    folder: Path
    files: dict[Path, FileState]
    record: dict
    disease: str
    target: str
    entry: str
    chain: str
    modality: str
    inputs: list[Path]
    provenance: list[Path]
    tables: list[MetricTable]
    observations: list[Observation]
    candidates: list[Candidate] = field(default_factory=list)
    conditioning_input: Path | None = None
    readable_inputs: list[Path] = field(default_factory=list)
    conditioning_decoded_sha: str = ""
    prediction_claims: dict[Path, set[Path]] = field(default_factory=dict)
    traces: dict[str, list[tuple[Path, dict]]] = field(default_factory=dict)
    bench: tuple[dict | None, str, bool] = (None, "No attachment found.", False)


@dataclass
class Review:
    runs: list[ReviewedRun]
    revision: str

    def unchanged(self) -> None:
        try:
            saved = _revision([(run.id, run.folder, _snapshot(run.folder)) for run in self.runs])
            current = _with_references(saved, self.runs)
        except InvalidSelectionError as exc:
            raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.") from exc
        if current != self.revision:
            raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")


def _source_files(folder: Path, files: dict[Path, FileState]) -> tuple[list[Path], list[Path]]:
    inputs, provenance = [], []
    for path in files:
        relative = path.relative_to(folder)
        if (len(relative.parts) == 1 or relative.parts[0] in {"inputs", "input", "targets"}) and (
            path.name.lower().endswith(_STRUCTURE_SUFFIXES)
            and "_generated." not in path.name
            and "_refolded." not in path.name
        ):
            inputs.append(path)
        elif (
            (
                len(relative.parts) == 1
                and (path.name in _RUN_PROVENANCE or path.name.endswith((".job.json", ".source.json", ".yaml", ".yml")))
            )
            or (relative.parts[0] == ".hydra" and path.suffix in {".yaml", ".yml"})
            or (path.name == RECEIPT and relative.parts[0] in {"inference_metrics", "evaluation_metrics"})
        ):
            provenance.append(path)
    return sorted(inputs), sorted(provenance)


def _decoded(path: Path) -> bytes:
    text = screen._design_text(path)
    if not text or not text.strip():
        raise ValueError("A selected molecular structure could not be read.")
    if path.name.lower().endswith((".pdb", ".pdb.gz", ".pdb.zst")):
        if not len(gemmi.read_pdb_string(text)):
            raise ValueError("A selected molecular structure could not be read.")
        return text.encode("utf-8")
    block = gemmi.cif.read_string(text).sole_block()
    if not block.find_values("_atom_site.label_asym_id"):
        raise ValueError("A selected molecular structure could not be read.")
    return redact_cif_author(text).encode("utf-8")


def _input_available(path: Path) -> bool:
    try:
        return bool(_decoded(path))
    except (OSError, ValueError, RuntimeError):
        return False


def _structure_suffix(path: Path) -> str:
    return ".pdb" if path.name.lower().endswith((".pdb", ".pdb.gz", ".pdb.zst")) else ".cif"


def _prediction_mapping(candidate: Candidate, prediction: Path, record: dict) -> tuple[dict, str]:
    from rfproteina.disease.binder_refold_metrics import chain_sequences

    try:
        try:
            reference, folded = chain_sequences(candidate.path), chain_sequences(prediction)
        except (ValueError, OSError, RuntimeError, KeyError, ImportError):
            ligand_smiles = tuple(item.smiles for item in candidate.identity.components if item.smiles)
            reference = chain_signatures(screen._design_text(candidate.path) or "", ligand_smiles)
            folded = chain_signatures(screen._design_text(prediction) or "", ligand_smiles)
        mapping = record.get("chain_mapping")
        if not mapping and reference == folded:
            mapping = {chain: chain for chain in reference}
        if not mapping:
            possibilities = {
                chain: [name for name, identity in folded.items() if identity == value]
                for chain, value in reference.items()
            }
            if all(len(names) == 1 for names in possibilities.values()):
                mapping = {chain: names[0] for chain, names in possibilities.items()}
        if (
            not isinstance(mapping, dict)
            or set(mapping) != set(reference)
            or set(mapping.values()) != set(folded)
            or len(set(mapping.values())) != len(mapping)
        ):
            return {}, "prediction_chain_mapping_unverified"
        if any(folded[mapping[chain]] != seq for chain, seq in reference.items()):
            return {}, "prediction_chain_identity_mismatch"
        return mapping, ""
    except (ValueError, OSError, RuntimeError, KeyError, TypeError, ImportError):
        return {}, "prediction_chain_identity_unverified"


def _binder_artifacts(run: ReviewedRun, candidate: Candidate, saved: dict) -> list[RefoldArtifact]:
    """Read only recorded predictions for this sample, including earlier attempts."""
    results = []
    current = refold_rows(saved, candidate.example)
    for method in METHODS:
        root = run.folder / "binder_refolds" / method / _digest(candidate.example.encode())
        records = {path: _read_json(path) for path in sorted(root.glob("*/screen_result.json"))}
        for row in current.get(method, []):
            raw = row.get("artifacts_directory")
            if isinstance(raw, str):
                receipt = _local_file(run.folder, raw + "/screen_result.json")
                if receipt and receipt not in records:
                    records[receipt] = _read_json(receipt)
                elif receipt is None:
                    # A row itself can name the artifacts when the attempt receipt was omitted.
                    parent = PurePosixPath(raw)
                    if not parent.is_absolute() and ".." not in parent.parts:
                        records.setdefault(run.folder.joinpath(*parent.parts) / "screen_result.json", dict(row))
        for source, record in records.items():
            if record.get("method") != method or record.get("example_id") != candidate.example:
                continue
            source_root = source.parent
            reason = refold_identity(
                run.folder,
                candidate.path,
                candidate.raw_sha,
                candidate.identity,
                record,
                record_path=source if source.is_file() else None,
            )
            if reason:
                results.append(RefoldArtifact(method, record, source, {}, reason))
                continue
            raw_files = record.get("artifacts")
            files = (
                {
                    key: path
                    for key, raw in raw_files.items()
                    if key in {"prediction", "confidence", "summary", "pae"}
                    and (path := _local_file(source_root, raw)) in run.files
                }
                if isinstance(raw_files, dict)
                else {}
            )
            prediction = files.get("prediction")
            if prediction is None or not _input_available(prediction):
                results.append(RefoldArtifact(method, record, source, {}, "prediction_missing_or_unreadable"))
                continue
            mapping, reason = _prediction_mapping(candidate, prediction, record)
            if reason:
                results.append(RefoldArtifact(method, record, source, {}, reason))
                continue
            if mapping and "chain_mapping" not in record:
                record = {**record, "verified_prediction_chain_mapping": mapping}
            results.append(RefoldArtifact(method, record, source, files))
    return results


def _evaluation_artifacts(run: ReviewedRun, candidate: Candidate) -> list[RefoldArtifact]:
    results = []
    seen = set()
    for table in run.tables:
        row, blocker = table.rows.get(candidate.path, ({}, None))
        if blocker or table.status == "unverified":
            continue
        workflow = table.path.parent.parent
        linked = []
        for key, value in row.items():
            if not key.endswith("refolded_structure_path") or not value:
                continue
            method = key.removesuffix("refolded_structure_path").rstrip(".") or "evaluation_oracle"
            prediction = _stored_file(workflow, value)
            prefix = key.removesuffix("refolded_structure_path")
            confidence = _stored_file(workflow, row.get(prefix + "confidence_json_path"))
            linked.append((method, prediction, confidence, value))
        if row:
            # Older evaluator rows can omit artifact columns. Their canonical
            # sample-directory and oracle filename still provide a scoped link.
            sample = row.get("example_id", "")
            locations = {candidate.path.parent: screen._design_stem(candidate.path.name)}
            same_sample = sum(other.get("example_id") == sample for other, reason in table.rows.values() if not reason)
            if same_sample == 1 and re.fullmatch(r"[A-Za-z0-9_.-]+", sample) and sample not in {".", ".."}:
                stage = "evaluation_samples" if table.path.parent.name == "evaluation_metrics" else "inference_samples"
                locations[workflow / stage / sample] = sample
            for path in run.files:
                stem = locations.get(path.parent)
                plain = path.name.removesuffix(".zst").removesuffix(".gzip").removesuffix(".gz")
                if not stem or not plain.startswith(stem + "_") or not plain.endswith("_refolded.cif"):
                    continue
                if any(
                    other != candidate.path
                    and other.parent == path.parent
                    and len(other_stem := screen._design_stem(other.name)) > len(stem)
                    and plain.startswith(other_stem + "_")
                    for other in table.rows
                ):
                    continue
                oracle = plain[len(stem) + 1 : -len("_refolded.cif")]
                if not oracle or any(item[1] == path for item in linked):
                    continue
                confidence = path.with_name(plain.removesuffix("_refolded.cif") + "_confidences.json")
                linked.append(
                    (
                        oracle,
                        path,
                        confidence if confidence in run.files else None,
                        path.relative_to(run.folder).as_posix(),
                    )
                )
        for method, prediction, confidence, value in linked:
            if prediction is not None and prediction in seen:
                continue
            if prediction is not None:
                seen.add(prediction)
            record = {
                "method": method,
                "example_id": candidate.example,
                "source_table": table.path.relative_to(run.folder).as_posix(),
                "metric_table_status": table.status,
                "recorded_prediction": value,
            }
            if prediction is None or not _input_available(prediction):
                results.append(RefoldArtifact(method, record, table.path, {}, "prediction_missing_or_unreadable"))
                continue
            if run.prediction_claims.get(prediction, {candidate.path}) != {candidate.path}:
                results.append(RefoldArtifact(method, record, table.path, {}, "refold_artifact_shared_or_mismatched"))
                continue
            mapping, reason = _prediction_mapping(candidate, prediction, record)
            if reason:
                results.append(RefoldArtifact(method, record, table.path, {}, reason))
                continue
            files = {"prediction": prediction}
            if confidence:
                files["confidence"] = confidence
            record["verified_prediction_chain_mapping"] = mapping
            results.append(RefoldArtifact(method, record, table.path, files))
    return results


def _designs(folder: Path) -> list[tuple[str, Path, tuple[Path, ...]]]:
    inventory = _inventory(folder)
    measured = screen.sample_cifs(folder)
    names = {path: name for name, path in measured.items()}
    result = []
    occupied = set()
    for item in _candidates(inventory):
        path = next(
            (p for p in item.files if p in names),
            max(item.files, key=lambda p: screen._DESIGN_SUFFIXES.index(screen._design_suffix(p))),
        )
        name = names.get(path) or item.example_id or screen._design_stem(path.name)
        result.append((name, path, item.files))
        occupied.update(item.files)
    for path in screen._refused_designs(folder, list(measured.values())):
        if path not in occupied:
            result.append((screen._sample_id(path) or path.stem, path, (path,)))
    return result


def _missing_predictions(candidate: Candidate) -> Iterator[str]:
    for reading in candidate.refolds:
        if (candidate.refold_status != "not_applicable" or reading["recorded_status"]) and not any(
            item.method == reading["method"] and item.files for item in candidate.artifacts
        ):
            yield f"{reading['method']}: {reading['blocker'] or 'attributable_prediction_unavailable'}"


def _workflow_tables(folder: Path, designs: list[Path]) -> dict[Path, list[MetricTable]]:
    """Keep repeated sample IDs in nested workflow runs in their own metric namespace."""
    grouped = defaultdict(list)
    for design in designs:
        # Each follow-up workflow writes a separate inference_samples directory
        # and sibling metrics. A missing child table must never borrow a parent row.
        parts = design.relative_to(folder).parts
        index = max((i for i, part in enumerate(parts[:-1]) if part in {"inference_samples", "evaluation_samples"}),
                    default=0)
        grouped[folder.joinpath(*parts[:index])].append(design)
    result = {}
    for workflow, paths in grouped.items():
        tables = metric_tables(workflow, paths)
        for path in paths:
            result[path] = tables
    return result


def _review_run(
    run_id: str, folder: Path, files: dict[Path, FileState], *, lookup_missing_references: bool = False
) -> ReviewedRun:
    _check_run(folder)
    record = _read_json(folder / "generation.json")
    target, entry, chain = _identity(RunInput(folder))
    modality = record.get("binder_kind", "")
    if modality not in {"protein", "peptide", "nucleic", "ligand"}:
        modality = ""
    inventory = _designs(folder)
    tables_by_path = _workflow_tables(folder, [path for _, path, _ in inventory])
    tables = list({table.path: table for group in tables_by_path.values() for table in group}.values())
    saved, screen_error = read_saved_screen(folder)
    duplicates = Counter(name for name, _, _ in inventory)
    known = {name for name, count in duplicates.items() if count == 1}
    inputs, provenance = _source_files(folder, files)
    readings = observations(folder, saved, known)
    angle_readings = defaultdict(list)
    contact_readings = defaultdict(list)
    for reading in readings:
        if reading.method == "pdbcheck" and reading.context.get("pdbcheck_measurement") is True:
            contact_readings[reading.example].append(reading)
        if reading.method == CALIBRATION_METHOD and reading.locator.endswith("/calibrated"):
            angle_readings[reading.example].append(reading)
    provenance = sorted(set(provenance) | {
        folder / reading.source for reading in readings
        if reading.context.get("native_screen_receipt") is True and folder / reading.source in files
    })
    run = ReviewedRun(
        run_id,
        folder,
        files,
        record,
        _saved_study(folder) or "",
        target,
        entry,
        chain,
        modality,
        inputs,
        provenance,
        tables,
        readings,
    )
    run.bench = experimental_snapshot(folder)
    validation = files.get(folder / VALIDATION_FILE)
    review_file = files.get(folder / REVIEW_FILE)
    reviews = None
    if review_file:
        reviews = _read_json(folder / REVIEW_FILE) if review_file.size <= 16 * 1024 * 1024 else {}
    traces = defaultdict(list)
    for path in sorted((folder / "research_traces").glob("*.json")):
        trace = _read_json(path)
        if isinstance(name := trace.get("example_id"), str) and name in known:
            traces[name].append((path, trace))
    run.traces = dict(traces)
    claims = defaultdict(set)
    for table in tables:
        for path, (row, blocker) in table.rows.items():
            if not blocker:
                for key, value in row.items():
                    if key.endswith("refolded_structure_path") and (
                        prediction := _stored_file(table.path.parent.parent, value)
                    ):
                        claims[prediction].add(path)
    run.prediction_claims = dict(claims)
    spec = _spec_path(folder)
    fixed = whole_fixed_chains(spec)
    _, source = _fixed_labels(spec) if spec else ([], None)
    run.readable_inputs = [path for path in inputs if _input_available(path)]
    if source in run.readable_inputs:
        run.conditioning_input = source
    source_text = screen._design_text(run.conditioning_input) if run.conditioning_input else None
    if source_text:
        run.conditioning_decoded_sha = _digest(source_text.encode("utf-8"))
    for name, path, copies in inventory:
        digest = files[path].sha
        text = screen._design_text(path)
        decoded_sha = _digest(text.encode("utf-8")) if text else ""
        candidate_tables = tables_by_path[path]
        interest, interest_verified, chain_reason = metric_interest(candidate_tables, path)
        if not text:
            identity = MolecularIdentity([], blocker="structure_unreadable_or_invalid")
        elif len(copies) > 1 and any(screen._design_text(copy) != text for copy in copies if copy != path):
            identity = MolecularIdentity([], blocker="conflicting_structure_copies")
        else:
            identity = identify(
                text, folder, name, modality, fixed=fixed, interest=interest, verified_interest=interest_verified
            )
        if chain_reason:
            identity.verified_roles = False
        status, reason = screen_identity(folder, saved, name, path, decoded_sha)
        if screen_error or name not in known:
            status = "missing" if screen_error == "screen_not_recorded" else "unverified"
            reason = screen_error or "candidate_example_id_ambiguous"
        refold_status, refolds = refold_verdicts(folder, path, digest, identity, saved, name, status)
        metric_records = []
        for table in candidate_tables:
            row, blocker = table.rows.get(path, ({}, None))
            metric_records.append(
                {
                    "source": table.path.relative_to(folder).as_posix(),
                    "stage": table.stage,
                    "status": table.status if row or table.status == "unverified" else "missing",
                    "blocker": blocker or table.blocker or ("metrics_row_absent" if not row else ""),
                    "values": row,
                }
            )
        candidate = Candidate(
            _candidate_id(run_id, folder, path),
            name,
            path,
            identity,
            digest,
            decoded_sha,
            status,
            reason,
            refold_status,
            refolds,
            experimental(folder, name if name in known else "", known, snapshot=run.bench),
            metric_records,
        )
        if name in known and candidate.selectable:
            candidate.artifacts = _binder_artifacts(run, candidate, saved) + _evaluation_artifacts(run, candidate)
        candidate.experiment_review = reconcile_experiment(
            reviews, candidate.experimental, example=name if name in known else "",
            validation_sha256=validation.sha if validation else "", decoded_design_sha256=decoded_sha,
            target=target, entry=entry, chain=chain,
        )
        candidate.pdbcheck = _current_contacts(run, candidate, contact_readings.get(name, []))
        receipts = angle_readings.get(name, [])
        current = _current_calibrations(run, candidate, receipts)
        if len(current) == 1:
            candidate.calibrated_angles = current[0]
            if text and current[0].get("status") in {"reported", "partial"}:
                candidate.reference_matches = _matches_angle_reference(
                    text, current[0]["reference_sha256"], partial=current[0]["status"] == "partial"
                )
        candidate.calibrated_bond_angle_status, candidate.calibrated_bond_angle_blocker = _calibrated_angle_verdict(
            current, recorded=bool(receipts)
        )
        if (name in known and candidate.selectable and identity.verified_roles and text and source_text
                and all(item.modality in {"protein", "peptide"} for item in identity.designed)
                and identity.targets and all(item.modality == "protein" for item in identity.targets)):
            attribution = target_interface_attribution.measure(
                source_text, text, run.target,
                binders=[item.chain for item in identity.designed], targets=[item.chain for item in identity.targets],
            )
            if attribution["status"] != "not_applicable":
                candidate.target_interface = attribution
                if (lookup_missing_references
                        and attribution.get("blocker") == "target_interface_intended_reference_unmapped"):
                    candidate.public_reference = handoff_reference.lookup(source_text, run.entry, attribution)
                run.observations.append(Observation(
                    target_interface_attribution.METHOD_ID,
                    run.conditioning_input.relative_to(run.folder).as_posix(),
                    "/_struct_ref_seq", name, attribution, {"derived_target_interface": True},
                ))
        gaps = []
        if identity.blocker:
            gaps.append(identity.blocker)
        elif not identity.verified_roles:
            gaps.append(chain_reason or "chain_assignment_unverified")
        if not run.readable_inputs or len(run.readable_inputs) != len(inputs):
            gaps.append("conditioning_input_missing_or_unreadable")
        elif not run.conditioning_input:
            gaps.append("conditioning_input_assignment_unresolved")
        if not run.target or not run.entry or not run.chain:
            gaps.append("target_identity_not_fully_recorded")
        if blocker := (candidate.target_interface.get("qualification_blocker")
                       or candidate.target_interface.get("blocker")):
            gaps.append(blocker)
        if candidate.calibrated_bond_angle_status == "unresolved":
            gaps.append(candidate.calibrated_bond_angle_blocker)
        if candidate.experiment_review.status == "unresolved":
            gaps.append(candidate.experiment_review.blocker)
        if not provenance:
            gaps.append("run_provenance_missing")
        matched_traces = _trace_records(run, candidate)
        if not matched_traces:
            gaps.append("candidate_research_trace_missing")
        elif not candidate.experimental["record"]:
            trace_path, trace = matched_traces[0]
            bench = trace.get("experimental_validation")
            if isinstance(bench, dict) and isinstance(bench.get("status"), str):
                candidate.experimental.update(
                    scope="research_trace",
                    status=bench["status"],
                    record=bench,
                    source=trace_path.relative_to(run.folder).as_posix(),
                    blocker="bench_record_scope_unverified",
                )
        for reading in metric_records:
            if reading["status"] != "verified":
                gaps.append(f"{reading['source']}: {reading['blocker'] or reading['status']}")
        if status != "verified":
            gaps.append(reason)
        if refold_status == "unresolved":
            gaps.append("refold_criterion_unresolved")
        for reading in refolds:
            if reading["recorded_status"] and reading["blocker"]:
                gaps.append(f"{reading['method']}: {reading['blocker']}")
        for artifact in candidate.artifacts:
            if artifact.blocker:
                gaps.append(f"{artifact.method}: {artifact.blocker}")
            elif not {"confidence", "summary", "pae"} & artifact.files.keys():
                gaps.append(f"{artifact.method}: confidence_file_missing")
        gaps.extend(_missing_predictions(candidate))
        for item in identity.components:
            if item.role != "designed" and item.blocker:
                gaps.append(f"{item.chain}: {item.blocker}")
            if item.sequence_status == "cif_only_modified_chemistry":
                gaps.append(f"{item.chain}: {item.sequence_status}")
            if item.role == "designed" and item.mol and not item.nominations:
                gaps.append("separate_saved_nomination_absent")
        if candidate.experimental["status"] in {"not_recorded", "not_performed"}:
            gaps.append("experimental_evidence_not_recorded")
        if candidate.experimental["blocker"] == "bench_record_scope_unverified":
            gaps.append("bench_record_scope_unverified")
        if not candidate.experimental["synthesis_receipt"]:
            gaps.append("synthesis_review_receipt_absent")
        candidate.gaps = list(dict.fromkeys(gap for gap in gaps if gap))
        run.candidates.append(candidate)
    return run


def _with_references(saved: str, runs: list[ReviewedRun]) -> str:
    """Pin the exact local selection and any public context shown during preview."""
    refs = [(c.id, c.public_reference) for run in runs for c in run.candidates if c.public_reference]
    return _digest(_json([saved, refs]).encode()) if refs else saved


def review_runs(
    folders: dict[str, Path], *, revision: str | None = None, lookup_missing_references: bool = False
) -> Review:
    snapshots = [(key, folder, _snapshot(folder)) for key, folder in folders.items()]
    current = _revision(snapshots)
    if not lookup_missing_references and revision is not None and revision != current:
        raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")
    runs = [_review_run(*item, lookup_missing_references=lookup_missing_references) for item in snapshots]
    current = _with_references(current, runs)
    if revision is not None and revision != current:
        raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")
    reviewed = Review(runs, current)
    reviewed.unchanged()
    return reviewed


def _reading_status(record: object) -> str:
    if isinstance(record, dict):
        return next(
            (
                str(record[key])
                for key in ("verdict", "decision", "status", "state", "call", "result")
                if isinstance(record.get(key), str | bool | int | float)
            ),
            "recorded",
        )
    return "recorded"


def _observation_verification(run: ReviewedRun, reading: Observation, candidate: Candidate | None) -> tuple[str, str]:
    """Verify each native receipt against the individual model it actually read."""
    if candidate is None:
        return "recorded_run_scope", ""
    if reading.context.get("derived_target_interface") is True:
        source = run.folder / reading.source
        if (source not in run.files or source != run.conditioning_input
                or reading.record != candidate.target_interface
                or reading.record.get("source_decoded_sha256") != run.conditioning_decoded_sha
                or reading.record.get("design_decoded_sha256") != candidate.decoded_sha):
            return "unverified", "target_interface_source_residue_mismatch"
        if reading.record.get("status") == "reported":
            return "verified", ""
        return "untested", reading.record.get("blocker", "target_interface_structure_unavailable")
    if reading.context.get("native_screen_receipt") is True:
        source = run.folder / reading.source
        if source not in run.files:
            return "unverified", "screen_receipt_source_missing"
        recorded = reading.context.get("input_sha256")
        blocker = reading.record.get("blocker", "") if isinstance(reading.record, dict) else ""
        if not recorded or not candidate.decoded_sha:
            return "untested", blocker or "screen_receipt_design_digest_unavailable"
        if not digest_matches(run.folder, candidate.path, recorded, candidate.decoded_sha, decoded=True,
                              record_path=source):
            return "unverified", "screen_receipt_design_digest_mismatch"
        if _reading_status(reading.record) == "untested":
            return "untested", blocker
        return "verified", ""
    if reading.method in METHODS and reading.locator.startswith("/method_selection/structure_measurements"):
        vote = next(row for row in candidate.refolds if row["method"] == reading.method)
        return ("verified" if vote["verdict"] in {"pass", "fail"} else "unverified"), vote["blocker"]
    if reading.source == "screen.json":
        return candidate.screen_status, candidate.screen_blocker if candidate.screen_status == "unverified" else ""
    return "recorded_unverified", ""


def _current_contacts(run: ReviewedRun, candidate: Candidate, readings: Sequence[Observation]) -> dict:
    """Require agreement across current PDBCheck observations, excluding stale designs."""
    if not readings:
        return {}
    current = []
    for reading in readings:
        verification, _ = _observation_verification(run, reading, candidate)
        if verification not in {"verified", "untested"} or not reading.context.get("input_sha256"):
            continue
        for sample in reading.record.get("samples", [reading.record]):
            if sample.get("candidate_id") == candidate.example and sample not in current:
                current.append(sample)
    if len(current) > 1:
        return {"status": "unresolved", "blocker": "pdbcheck_conflicting_receipts"}
    return current[0] if current else {"status": "unresolved", "blocker": "pdbcheck_result_unverified"}


def _matches_angle_reference(text: str, digest: str, *, partial: bool = False) -> bool:
    """Use modeled residues only. Polymer sequences can include unresolved residues."""
    try:
        block = gemmi.cif.read_string(text).sole_block()
        components = {gemmi.cif.as_string(name) for name in block.find_values("_atom_site.label_comp_id")}
    except (RuntimeError, ValueError):
        return False
    return bool(digest) and digest == pinned_reference_digest(components, partial=partial)


def _current_calibrations(
    run: ReviewedRun, candidate: Candidate, readings: Sequence[Observation]
) -> list[dict]:
    """Use only current, individually verified calibrated records on their own scale."""
    current = []
    for reading in readings:
        verification, _ = _observation_verification(run, reading, candidate)
        if verification in {"verified", "untested"} and reading.context.get("input_sha256") and (
            record := validate_calibration(reading.record)
        ) and record not in current:
            current.append(record)
    return current


def _calibrated_angle_verdict(current: list[dict], *, recorded: bool) -> tuple[str, str]:
    if not recorded:
        return "not_recorded", ""
    if len(current) > 1:
        return "unresolved", "calibrated_bond_angle_conflicting_receipts"
    if not current:
        return "unresolved", "calibrated_bond_angle_result_unverified"
    record = current[0]
    if record["status"] == "untested":
        return "unresolved", record["blocker"]
    if record["status"] != "reported":
        return "unresolved", "calibrated_bond_angle_incomplete_coverage"
    if record["outlier_count"] > CALIBRATION_BARS["outlier_count_max"]:
        return "fail", "calibrated_bond_angle_outlier_limit"
    return "pass", ""


def _reading_summary(run: ReviewedRun, candidate: Candidate, reading: Observation) -> str:
    status = _reading_status(reading.record)
    if reading.context.get("derived_target_interface") is True:
        verification, blocker = _observation_verification(run, reading, candidate)
        if verification == "verified":
            return f"{reading.method}: {reading.record['qualification_status']}"
        return f"{reading.method}: {verification} ({blocker})"
    if reading.context.get("native_screen_receipt") is True:
        verification, blocker = _observation_verification(run, reading, candidate)
        if verification != "verified":
            return f"{reading.method}: {verification} ({blocker or status})"
    return f"{reading.method}: {status}"


def _preview_observation(run: ReviewedRun, candidate: Candidate, reading: Observation) -> dict:
    verification, blocker = _observation_verification(run, reading, candidate)
    return {
        "method": reading.method,
        "source": reading.source,
        "record": reading.record,
        "scope": "candidate",
        "verification": verification,
        "blocker": blocker,
        "context": reading.context,
    }


def _metric_summary(candidate: Candidate) -> str:
    readings = []
    for table in candidate.metrics:
        values = [
            f"{key} = {value}"
            for key, value in table["values"].items()
            if value
            and (
                key.endswith((".pass", "_rmsd", ".rmsd", "iptm", "ipsae_min", "sequence_identity"))
                or key == "pre_oracle_pass"
            )
        ]
        readings.append(f"{table['source']} ({table['status']})" + ("\n" + "\n".join(values) if values else ""))
    return "\n".join(readings)


def _exact_protein_sequence(item: Component) -> bool:
    return (
        item.modality in _SYNTHESIS_METHODS
        and item.sequence_status == "exact"
        and not item.blocker
        and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", item.sequence) is not None
    )


def _component_row(run: ReviewedRun, candidate: Candidate, item: Component) -> dict:
    prefix = f"runs/{run.id}/candidates/{candidate.id}"
    identifier = f"{_safe_name(item.chain)}-{_digest(item.chain.encode())[:8]}"
    sequence = item.sequence
    if _exact_protein_sequence(item):
        sequence = _ExactProteinSequence(sequence)
    coding_prefix = f"{prefix}/sequences/{identifier}" if (
        item.role == "designed" and item.modality == "protein"
        and run.modality == "protein" and _exact_protein_sequence(item)
    ) else ""
    return {
        "run_id": run.id,
        "candidate_id": candidate.id,
        "component_id": identifier,
        "chain": item.chain,
        "entity": item.entity,
        "author_chains": item.author_chains,
        "modality": item.modality,
        "role": item.role,
        "polymer_type": item.polymer_type,
        "monomers": " ".join(item.monomers),
        "declared_sequence": sequence if sequence == item.declared_sequence else item.declared_sequence,
        "sequence": sequence,
        "sequence_status": item.sequence_status,
        "identity_blocker": item.blocker,
        "identity_status": "unverified" if item.blocker else "verified" if item.role == "designed" else "recorded_cif",
        "smiles": item.smiles,
        "charge": item.charge,
        "stereochemistry": item.stereochemistry,
        "chemistry_source": item.chemistry_source,
        "design_file": prefix + "/design.cif",
        "sequence_file": f"{prefix}/sequences/{identifier}.fasta" if item.sequence and item.role == "designed" else "",
        "coding_sequence_file": coding_prefix + "-coding.fasta" if coding_prefix else "",
        "coding_genbank_file": coding_prefix + "-coding.gb" if coding_prefix else "",
        "cloning_plan_file": coding_prefix + "-cloning.json" if coding_prefix else "",
        "coding_host": "",
        "coding_method": "",
        "codon_profile_source": "",
        "codon_profile_sha256": "",
        "coding_excluded_sites": "",
        "coding_route_review": "",
        "coding_gc_fraction": "",
        "coding_length_bp": "",
        "coding_dna_sha256": "",
        "chemistry_file": f"{prefix}/chemistry/{identifier}.mol" if item.mol and item.role == "designed" else "",
    }


def _protein_component_fields(run: ReviewedRun, item: Component) -> dict:
    fields = dict.fromkeys(
        (*PROTEIN_METRIC_FIELDS, *_DISULFIDE_FIELDS, "synthesis_method_basis", "tagged_sequence_file"), ""
    )
    if item.role != "designed" or item.modality not in _SYNTHESIS_METHODS:
        return fields
    method = _SYNTHESIS_METHODS.get(run.modality, "")
    fields["synthesis_method_basis"] = "proposed_from_saved_binder_kind" if method else "saved_binder_kind_unavailable"
    pairs = item.disulfide_pairs
    basis = item.disulfide_basis
    interchain = any(left[0] != right[0] for left, right in pairs)
    annotated_intrachain = len(pairs) if basis == "cif_annotated" and not interchain else None
    fields.update(
        disulfide_pairs=len(pairs) if pairs or basis == "no_cysteine" else "",
        disulfide_pair_residues="; ".join(f"{left[0]}:C{left[1]}-{right[0]}:C{right[1]}" for left, right in pairs),
        disulfide_basis=basis,
    )
    if pairs:
        guidance = (
            "Use nonreducing conditions when the recorded bridges are required. DTT/TCEP can disrupt those bridges."
        )
        if method == _SYNTHESIS_METHODS["protein"]:
            guidance += " Consider an oxidizing expression host such as E. coli SHuffle."
        if interchain:
            guidance += " An interchain bridge requires review of the linked chains and assembly."
        if basis == "ambiguous":
            guidance += " Resolve the incomplete or ambiguous CIF annotations first."
    elif basis == "no_cysteine":
        guidance = "The native sequence contains no cysteines. Select buffer redox conditions for the assay."
    else:
        guidance = (
            "Disulfide status requires confirmation. If free thiols are intended, consider a compatible reducing "
            "buffer (DTT/TCEP) to limit unintended disulfides. Preserve any required bridges."
        )
    fields["redox_guidance"] = guidance
    if _exact_protein_sequence(item):
        fields.update(compute_protein_metrics(item.sequence, method, annotated_intrachain_pairs=annotated_intrachain))
        fields["aa_seq_native"] = _ExactProteinSequence(fields["aa_seq_native"])
        if fields["aa_seq_tagged"]:
            fields["aa_seq_tagged"] = _ExactProteinSequence(fields["aa_seq_tagged"])
    else:
        fields.update(
            synthesis_method=method,
            auto_qc_flags=(
                "WARN: Exact unmodified protein sequence unavailable; review CIF chemistry and production route"
            ),
        )
    fields["tagged_sequence_file"] = _TAGGED_FASTA if fields["aa_seq_tagged"] else ""
    return fields


def normalize_coding_excluded_sites(value: object) -> tuple[str, ...]:
    """Validate literal motifs to exclude from either strand of the coding insert."""
    message = "Choose up to 12 unique coding-insert motifs, each 4-20 A/C/G/T bases."
    if not isinstance(value, list) or len(value) > 12:
        raise InvalidSelectionError(message)
    motifs = []
    for item in value:
        if not isinstance(item, str):
            raise InvalidSelectionError(message)
        motif = item.strip().upper()
        if not 4 <= len(motif) <= 20 or set(motif) - set("ACGT") or motif in motifs:
            raise InvalidSelectionError(message)
        motifs.append(motif)
    return tuple(motifs)


def _reverse_complement(dna: str) -> str:
    return dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _coding_genbank(row: dict, dna: str, host: str) -> bytes:
    """Describe the proposed linear insert, not a vector or completed plasmid."""
    protein = str(row["aa_seq_tagged"])
    if str(Seq(dna).translate(table=1, cds=True)) != protein:
        raise ValueError("The proposed insert is not a complete coding sequence for this construct.")
    locus = _digest(f"{row['candidate_id']}|{row['component_id']}|{host}|{_digest(dna.encode('ascii'))}".encode())[:16]
    record = SeqRecord(Seq(dna), id=locus, name=locus, description="proposed synthetic coding insert")
    record.annotations.update(molecule_type="DNA", topology="linear", data_file_division="SYN")
    record.features = [
        SeqFeature(FeatureLocation(0, len(dna)), type="source", qualifiers={
            "organism": "synthetic construct", "mol_type": "other DNA",
        }),
        SeqFeature(FeatureLocation(0, len(dna)), type="CDS", qualifiers={
            "product": "proposed His6-TEV tagged protein", "translation": protein,
            "codon_start": "1", "transl_table": "1",
            "note": f"Host codon profile: {host}; confirm vector and junctions before synthesis",
        }),
        SeqFeature(FeatureLocation(0, 3 * len(DEFAULT_TAG)), type="misc_feature", qualifiers={
            "note": "proposed N-terminal His6-TEV tag",
        }),
        SeqFeature(FeatureLocation(3 * len(DEFAULT_TAG), len(dna) - 3), type="misc_feature", qualifiers={
            "note": "native designed protein sequence",
        }),
    ]
    stream = io.StringIO()
    SeqIO.write(record, stream, "genbank")
    return stream.getvalue().encode("ascii")


def _design_coding_insert(row: dict, host: str, excluded_sites: tuple[str, ...]) -> CodingDesign:
    """Use the same translation and motif checks for preflight and export."""
    design = optimize_coding_sequence(
        str(row["aa_seq_tagged"]), host,
        forbidden_sites={f"excluded_{index}": motif for index, motif in enumerate(excluded_sites, 1)},
    )
    if any(motif in design.dna or _reverse_complement(motif) in design.dna for motif in excluded_sites):
        raise AssertionError("An excluded motif remained in the proposed coding insert.")
    return design


def _export_coding_insert(
    package: Package, run: ReviewedRun, candidate: Candidate, row: dict, host: str,
    excluded_sites: tuple[str, ...],
) -> None:
    """Add a translation-checked coding draft and an unfilled cloning handoff."""
    design = _design_coding_insert(row, host, excluded_sites)
    dna = design.dna
    excluded = [
        {"motif": motif, "reverse_complement": _reverse_complement(motif)} for motif in excluded_sites
    ]
    dna_sha = _digest(dna.encode("ascii"))
    route_review = (
        "Selected codon profile differs from the saved-run E. coli pET production proposal. "
        "Confirm the expression cassette, vector, and His6-TEV tag for this host before ordering."
        if host != "ecoli" else ""
    )
    row.update(
        coding_host=host,
        coding_method=design.method,
        codon_profile_source=design.profile_source,
        codon_profile_sha256=design.profile_sha256,
        coding_excluded_sites="; ".join(excluded_sites),
        coding_route_review=route_review,
        coding_gc_fraction=design.gc_fraction,
        coding_length_bp=len(dna),
        coding_dna_sha256=dna_sha,
    )
    header = f">{candidate.id}|chain={_safe_name(row['chain'])}|component={row['component_id']}|host={host}\n"
    fasta = header + "\n".join(dna[start:start + 80] for start in range(0, len(dna), 80)) + "\n"
    package.add(row["coding_sequence_file"], fasta.encode("ascii"), "proposed_coding_insert_fasta",
                run=run, candidate=candidate)
    package.add(row["coding_genbank_file"], _coding_genbank(row, dna, host), "proposed_coding_insert_genbank",
                run=run, candidate=candidate)
    screen = screen_sequence(dna)
    plan = {
        "schema_version": 1,
        "status": "proposed_coding_insert_only",
        "candidate_id": candidate.id,
        "component_id": row["component_id"],
        "source_design_file": row["design_file"],
        "coding_sequence_file": row["coding_sequence_file"],
        "coding_genbank_file": row["coding_genbank_file"],
        "coding_dna_sha256": dna_sha,
        "coding_length_bp": len(dna),
        "terminal_stop_codon": design.stop_codon,
        "translated_protein_sha256": _digest(str(row["aa_seq_tagged"]).encode("ascii")),
        "translation_verified": True,
        "expression_host_profile": host,
        "profile_organism": design.organism,
        "codon_profile_source": design.profile_source,
        "codon_profile_sha256": design.profile_sha256,
        "codon_profile_cds": design.profile_cds,
        "codon_profile_codons": design.profile_codons,
        "genetic_code": design.genetic_code,
        "coding_method": design.method,
        "coding_warnings": list(design.warnings),
        "coding_excluded_sites": excluded,
        "coding_excluded_sites_scope": "coding_insert_only",
        "coding_excluded_sites_verified_absent": True,
        "route_review_flags": [route_review] if route_review else [],
        "saved_run_production_route": row["synthesis_method"],
        "tag": {"name": "His6-TEV", "position": "N-terminal", "protein_sequence": DEFAULT_TAG,
                "encoded_in_insert": True, "basis": "proposed_E_coli_pET_construct"},
        "synthesis_screen": {"method": screen.method, "measurements": screen.as_record(),
                             "suggested_verdicts": synthesis_verdicts(screen)},
        "vendor": None,
        "vendor_order_status": "not_ordered",
        "vector": None,
        "assembly_method": None,
        "insertion_junctions": None,
        "plasmid_status": "not_cloned",
        "review_before_order": [
            "Confirm expression host, vector sequence, promoter, reading frame, and tag architecture.",
            "Specify vendor, assembly strategy, junctions or restriction sites, and any required flanks.",
            "Review sequence-level synthesis flags with the chosen vendor and verify the final construct sequence.",
        ],
    }
    package.add(row["cloning_plan_file"], _json(plan).encode("utf-8"), "proposed_cloning_plan",
                run=run, candidate=candidate)


def _synthesis_request_row(row: dict) -> dict:
    """Reference the verified insert while leaving laboratory order decisions open."""
    request = dict.fromkeys(_SYNTHESIS_REQUEST_COLUMNS, "")
    request.update(
        run_id=row["run_id"],
        candidate_id=row["candidate_id"],
        component_id=row["component_id"],
        status="proposed_insert_not_ordered",
        coding_sequence_file=row["coding_sequence_file"],
        coding_genbank_file=row["coding_genbank_file"],
        cloning_plan_file=row["cloning_plan_file"],
        coding_dna_sha256=row["coding_dna_sha256"],
        coding_length_bp=row["coding_length_bp"],
        coding_gc_fraction=row["coding_gc_fraction"],
        coding_host_profile=row["coding_host"],
        codon_profile_sha256=row["codon_profile_sha256"],
        encoded_tag_name="His6-TEV",
        encoded_tag_position="N-terminal",
        encoded_tag_protein_sequence=DEFAULT_TAG,
        tag_encoded_in_insert="yes",
        excluded_coding_dna_motifs=row["coding_excluded_sites"],
        production_route_review=row["coding_route_review"],
    )
    return request


def _calibration_fields(candidate: Candidate) -> dict:
    """Use measurement counts for the fraction, retaining incomplete coverage separately."""
    record = candidate.calibrated_angles
    summary = ""
    if record.get("measured_angle_count"):
        measured, total = record["measured_angle_count"], record["angle_count"]
        outliers, cutoff = record["outlier_count"], record["threshold_sigma"]
        limit = CALIBRATION_BARS["outlier_count_max"]
        summary = tr(
            f"CCTBX geostd · {measured}/{total} angles measured · {outliers} with |Z| > {cutoff:g} "
            f"· local limit {limit} · max |Z| {record['max_absolute_z']:.3f}",
            f"CCTBX geostd · {measured}/{total} angles mesurés · {outliers} avec |Z| > {cutoff:g} "
            f"· limite locale {limit} · |Z| maximal {record['max_absolute_z']:.3f}",
        )
        for key, en, fr in (
            ("unmeasurable_count", "Unmeasurable angles", "Angles non mesurables"),
            ("missing_reference_count", "Angles without a reference", "Angles sans référence"),
            ("missing_connectivity_count", "Angles missing connectivity", "Angles sans connectivité"),
            ("components_without_reference", "Components outside coverage", "Composants non couverts"),
        ):
            if record.get(key):
                summary += f" · {tr(en, fr)} {record[key]}"
    return {
        "calibrated_bond_angle_summary": summary,
        "calibrated_bond_angle_total": record.get("angle_count", ""),
        "calibrated_bond_angle_measured": record.get("measured_angle_count", ""),
        "calibrated_bond_angle_unmeasurable": record.get("unmeasurable_count", ""),
        "calibrated_bond_angle_missing_reference": record.get("missing_reference_count", ""),
        "calibrated_bond_angle_missing_connectivity": record.get("missing_connectivity_count", ""),
        "calibrated_bond_angle_excluded_components": record.get("components_without_reference", ""),
        "calibrated_bond_angle_outliers": record.get("outlier_count", ""),
        "calibrated_bond_angle_threshold_sigma": record.get("threshold_sigma", ""),
        "calibrated_bond_angle_outlier_limit": CALIBRATION_BARS["outlier_count_max"] if record else "",
        "calibrated_bond_angle_rms_z": record.get("rms_z", ""),
        "calibrated_bond_angle_max_absolute_z": record.get("max_absolute_z", ""),
        "calibrated_bond_angle_reference_sha256": record.get("reference_sha256", ""),
        "calibrated_bond_angle_reference_match": (
            candidate.reference_matches if record.get("status") in {"reported", "partial"} else ""
        ),
    }


def _candidate_row(run: ReviewedRun, candidate: Candidate, own: Sequence[Observation]) -> dict:
    prefix = f"runs/{run.id}/candidates/{candidate.id}"
    verified = [
        reading for reading in own
        if reading.example == candidate.example
        and (reading.context.get("native_screen_receipt") or reading.context.get("derived_target_interface")
             or (reading.source == "screen.json" and not reading.locator))
        and _observation_verification(run, reading, candidate)[0] == "verified"
    ]
    assessment = assess_candidate(run, candidate, verified)
    interface = candidate.target_interface
    pairs = interface.get("heavy_atom_pairs", {}) if interface.get("status") == "reported" else {}
    input_file = ""
    if run.conditioning_input:
        name = _source_name(run.folder, run.conditioning_input, _structure_suffix(run.conditioning_input))
        input_file = f"runs/{run.id}/inputs/{name}"
    return {
        "candidate_id": candidate.id,
        "run_id": run.id,
        "original_run_id": run.record.get("run_id", ""),
        "original_run_name": run.folder.name,
        "example_id": candidate.example,
        "original_structure": candidate.path.relative_to(run.folder).as_posix(),
        "disease": run.disease,
        "target": run.target,
        "entry_id": run.entry,
        "target_chain": run.chain,
        "modality": run.modality or ", ".join(dict.fromkeys(item.modality for item in candidate.identity.designed)),
        "identity_status": candidate.identity_status,
        "identity_basis": candidate.identity.basis,
        "identity_blocker": candidate.identity.blocker,
        "designed_chains": ", ".join(item.chain for item in candidate.identity.designed),
        "target_chains": ", ".join(item.chain for item in candidate.identity.targets),
        "selectable": candidate.selectable,
        "suggested": candidate.suggested,
        "selection_basis": "User-selected verified passer"
        if candidate.suggested
        else "User-selected for manual review",
        "refold_status": candidate.refold_status,
        "pdbcheck_status": candidate.pdbcheck_status,
        "pdbcheck_steric": candidate.pdbcheck.get("steric", ""),
        "pdbcheck_tight": candidate.pdbcheck.get("tight", ""),
        "pdbcheck_blocker": candidate.pdbcheck_blocker,
        "target_interface_status": candidate.target_interface.get("qualification_status", ""),
        "target_interface_accession": candidate.target_interface.get("intended_accession", ""),
        "target_interface_intended_pairs": pairs.get("intended", ""),
        "target_interface_carrier_pairs": pairs.get("fusion_carrier", ""),
        "target_interface_blocker": candidate.target_interface.get("qualification_blocker", "")
        or candidate.target_interface.get("blocker", ""),
        "calibrated_bond_angle_status": candidate.calibrated_bond_angle_status,
        "calibrated_bond_angle_blocker": candidate.calibrated_bond_angle_blocker,
        **_calibration_fields(candidate),
        "computational_review_status": assessment["review_status"],
        "computational_verdict": assessment["verdict"],
        "computational_blockers": "\n".join(assessment["blockers"]),
        "computational_measurement_sets": len(assessment["measurements"]),
        "computational_review_reference": ASSESSMENTS_FILE,
        "computational_review": assessment,
        "public_reference_status": candidate.public_reference.get("status", ""),
        "public_reference_accession": candidate.public_reference.get("sifts_accession", ""),
        "public_reference_deposited": ", ".join(candidate.public_reference.get("deposited_accessions", [])),
        "experimental_review_status": candidate.experiment_review.status,
        "experimental_review_blocker": candidate.experiment_review.blocker,
        "experimental_review_id": candidate.experiment_review.record.get("review_id", ""),
        "scientific_qualification_status": candidate.scientific_qualification_status,
        "scientific_qualification_blockers": "\n".join(candidate.scientific_qualification_blockers),
        "refold_summary": "\n".join(
            f"{row['method']} {row['verdict']} "
            f"{_json(row['metrics']) if row['metrics'] else ''} {row['blocker']}".rstrip()
            for row in candidate.refolds
        ),
        "metric_summary": _metric_summary(candidate),
        "screen_status": candidate.screen_status,
        "screen_summary": "\n".join(
            [
                f"Screen identity: {candidate.screen_status}",
                *dict.fromkeys(_reading_summary(run, candidate, row) for row in own),
            ]
        ),
        "experimental_status": f"{candidate.experimental['scope']} / {candidate.experimental['status']}",
        "experimental_reference": "evidence/experimental_records.csv" if candidate.experimental["record"] else "",
        "recorded_experiment": _json(candidate.experimental["record"]) if candidate.experimental["record"] else "",
        "synthesis_receipt": "available" if candidate.experimental["synthesis_receipt"] else "missing",
        "completeness": "incomplete" if candidate.gaps else "complete",
        "gaps": "\n".join(candidate.gaps),
        "design_file": prefix + "/design.cif",
        "inputs_directory": f"runs/{run.id}/inputs/",
        "conditioning_input": input_file,
        "refolds_directory": prefix + "/refolds/",
        "evidence_reference": "evidence/evidence_status.csv",
        "archive_design_sha256": candidate.raw_sha,
        "decoded_design_sha256": candidate.decoded_sha,
    }


def _run_files(run: ReviewedRun) -> dict:
    """Keep run-wide file availability separate from each candidate's evidence gaps."""
    available, missing = [], []
    if run.readable_inputs:
        available.append("conditioning_input")
    if not run.inputs:
        missing.append("conditioning_input_missing")
    elif len(run.readable_inputs) != len(run.inputs):
        missing.append("conditioning_input_unreadable")
    readable = sum(_optional_provenance(path) is not None for path in run.provenance)
    if readable:
        available.append("run_provenance")
    if not run.provenance:
        missing.append("run_provenance_missing")
    elif readable != len(run.provenance):
        missing.append("provenance_file_unreadable")
    return {"name": run.folder.name, "target": run.target, "available": available, "missing": missing}


def _candidate_files(run: ReviewedRun, candidate: Candidate, components: Sequence[dict]) -> dict:
    """Only count file categories that can be included. A missing observation alone isn't a missing file."""
    if not candidate.selectable:
        return {"available": [], "missing": [candidate.identity.blocker or "design_unavailable"], "artifacts": []}
    available = {"generated_design"}
    missing = []
    if any(component.get("tagged_sequence_file") for component in components):
        available.add("proposed_production_sequences")
    if any(component.get("coding_sequence_file") and component.get("aa_seq_tagged") for component in components):
        available.update((
            "proposed_coding_insert_fasta", "proposed_coding_insert_genbank", "proposed_cloning_plan",
            "proposed_synthesis_request_draft",
        ))
    if _trace_records(run, candidate):
        available.add("research_trace")
    else:
        missing.append("candidate_research_trace_missing")
    for component in candidate.identity.designed:
        if component.sequence:
            available.add("designed_sequence")
        elif component.sequence_status != "not_applicable":
            missing.append(component.sequence_status)
        if component.mol:
            available.add("chemistry")
            if not component.nominations:
                missing.append("separate_saved_nomination_absent")
    artifacts = []
    for item in candidate.artifacts:
        roles = []
        if item.blocker:
            missing.append(f"{item.method}: {item.blocker}")
        else:
            available.add("refold_prediction")
            for role, path in item.files.items():
                if role != "prediction":
                    _, reason = _confidence_file(path)
                    if reason:
                        missing.append(f"{item.method}: {reason}")
                        continue
                    available.add("refold_confidence")
                roles.append(role)
            if not {"confidence", "summary", "pae"} & item.files.keys():
                missing.append(f"{item.method}: confidence_file_missing")
        artifacts.append({"method": item.method, "available": roles, "blocker": item.blocker})
    missing.extend(_missing_predictions(candidate))
    return {"available": sorted(available), "missing": list(dict.fromkeys(missing)), "artifacts": artifacts}


def _blocker_explanations(*records: object) -> list[dict[str, str]]:
    """Reuse the board's vocabulary while retaining exact codes in saved evidence."""
    from rfproteina.disease.screen_board import blocker_description

    explanations = {}

    def collect(value: object) -> None:
        if not isinstance(value, str):
            return
        description = blocker_description(value) or blocker_description(value.rsplit(": ", 1)[-1])
        if description is not None:
            explanations[description["blocker"]] = description

    def visit(value: object) -> None:
        if isinstance(value, dict):
            for key, item in value.items():
                if isinstance(key, str) and (key == "blocker" or key.endswith("_blocker")):
                    collect(item)
                elif isinstance(key, str) and key.endswith("_blockers") and isinstance(item, str):
                    for blocker in item.splitlines():
                        collect(blocker)
                elif key in {"gaps", "missing", "missing_files"} and isinstance(item, list):
                    for gap in item:
                        collect(gap)
                visit(item)
        elif isinstance(value, list):
            for item in value:
                visit(item)

    for record in records:
        visit(record)
    return list(explanations.values())


def preview(review: Review) -> dict:
    candidates = []
    run_evidence = {}
    run_files = {}
    for run in review.runs:
        run_files[run.id] = _run_files(run)
        available_inputs = [p.relative_to(run.folder).as_posix() for p in run.readable_inputs]
        readings = defaultdict(list)
        for item in run.observations:
            readings[item.example or ""].append(item)
        run_evidence[run.id] = [
            {
                "method": item.method,
                "source": item.source,
                "record": item.record,
                "scope": "run",
                "verification": "recorded_run_scope",
                "context": item.context,
            }
            for item in readings.get("", ())
        ]
        run_explanations = _blocker_explanations(run_evidence[run.id], run_files[run.id])
        for candidate in run.candidates:
            own = readings.get(candidate.example, ())
            row = _candidate_row(run, candidate, own)
            components = []
            for item in candidate.identity.components:
                component = _component_row(run, candidate, item)
                if row["selectable"] and item.role == "designed" and item.modality in _SYNTHESIS_METHODS:
                    component.update(_protein_component_fields(run, item))
                components.append(component)
            files = _candidate_files(run, candidate, components)
            row.update(
                components=components,
                metrics=candidate.metrics,
                refolds=candidate.refolds,
                experimental=candidate.experimental,
                experimental_review=candidate.experiment_review.record,
                evidence=[_preview_observation(run, candidate, reading) for reading in own],
                artifacts=files["artifacts"],
                available_files=files["available"],
                missing_files=files["missing"],
                available_inputs=available_inputs,
                gaps=candidate.gaps,
            )
            explanations = {
                item["blocker"]: item for item in (*run_explanations, *_blocker_explanations(row))
            }
            row["blocker_explanations"] = list(explanations.values())
            candidates.append(row)
    return _clean(
        {
            "archive_revision": review.revision,
            "response_fields": RESPONSE_FIELDS,
            "runs": [run.id for run in review.runs],
            "candidates": candidates,
            "run_files": run_files,
            "run_evidence": run_evidence,
            "counts": {
                "total": len(candidates),
                "suggested": sum(row["suggested"] for row in candidates),
                "incomplete": sum(bool(row["gaps"]) for row in candidates),
                "blocked": sum(not row["selectable"] for row in candidates),
            },
        }
    )


def _checked_coding_selection(
    review: Review, ids: list[str], coding_host: str, coding_excluded_sites: list[str] | None,
) -> tuple[set[str], tuple[str, ...]]:
    choices = {item.id: item for run in review.runs for item in run.candidates}
    if not ids or len(set(ids)) != len(ids) or any(key not in choices or not choices[key].selectable for key in ids):
        raise InvalidSelectionError("Choose one or more available handoff candidates.")
    if not isinstance(coding_host, str) or coding_host not in {"ecoli", "yeast", "cho"}:
        raise InvalidSelectionError("Choose a supported coding host: E. coli, yeast, or CHO.")
    excluded_sites = normalize_coding_excluded_sites(
        [] if coding_excluded_sites is None else coding_excluded_sites
    )
    return set(ids), excluded_sites


def preflight_coding_inserts(
    review: Review, ids: list[str], *, coding_host: str = "ecoli",
    coding_excluded_sites: list[str] | None = None,
) -> dict:
    """Check the exact selected coding inserts without creating package files."""
    selected, excluded_sites = _checked_coding_selection(review, ids, coding_host, coding_excluded_sites)
    review.unchanged()
    components = []
    for run in review.runs:
        for candidate in run.candidates:
            if candidate.id not in selected:
                continue
            for item in candidate.identity.components:
                if item.role != "designed":
                    continue
                row = _component_row(run, candidate, item)
                if not row["coding_sequence_file"]:
                    continue
                row.update(_protein_component_fields(run, item))
                if not row["aa_seq_tagged"]:
                    continue
                result = {
                    "candidate_id": candidate.id,
                    "component_id": row["component_id"],
                    "chain": row["chain"],
                    "coding_sequence_file": row["coding_sequence_file"],
                    "status": "ready",
                    "coding_length_bp": None,
                    "coding_gc_fraction": None,
                    "coding_dna_sha256": "",
                    "coding_method": "",
                    "codon_profile_sha256": "",
                    "warnings": [],
                    "error": None,
                }
                try:
                    design = _design_coding_insert(row, coding_host, excluded_sites)
                    _coding_genbank(row, design.dna, coding_host)
                except DesignConstraintError as error:
                    result.update(status="infeasible", error=str(error))
                except DesignSearchLimitError as error:
                    result.update(status="search_limit", error=str(error))
                except ValueError as error:
                    result.update(status="invalid_construct", error=str(error))
                else:
                    result.update(
                        coding_length_bp=len(design.dna),
                        coding_gc_fraction=design.gc_fraction,
                        coding_dna_sha256=_digest(design.dna.encode("ascii")),
                        coding_method=design.method,
                        codon_profile_sha256=design.profile_sha256,
                        warnings=list(design.warnings),
                    )
                components.append(result)
    review.unchanged()
    ready_count = sum(component["status"] == "ready" for component in components)
    return {
        "archive_revision": review.revision,
        "coding_host": coding_host,
        "coding_excluded_sites": list(excluded_sites),
        "components": components,
        "eligible_count": len(components),
        "ready_count": ready_count,
        "blocked_count": len(components) - ready_count,
    }


def _csv(rows: list[dict], columns: Sequence[str] = ()) -> bytes:
    keys = list(dict.fromkeys([*columns, *(key for row in rows for key in row)]))
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=keys, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(
            {
                key: _json(value) if isinstance(value, dict | tuple | list) else _clean(value)
                for key, value in row.items()
            }
        )
    return buffer.getvalue().encode("utf-8")


def _safe_member(name: str) -> bool:
    path = PurePosixPath(name)
    return (
        not path.is_absolute()
        and path.as_posix() == name
        # The manifest and printable guide must be able to show the exact member name safely.
        and scrub_for_upload(name) == name
        and not any(part in {"", ".", ".."} for part in path.parts)
        and not re.search(r'[\\:<>"|?*\x00-\x1f]', name)
        and all(
            not part.endswith((" ", "."))
            and not re.fullmatch(r"(?:CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\..*)?", part, re.I)
            for part in path.parts
        )
    )


class Package:
    """Write the ZIP once, and keep its artifact index as an inventory of what was delivered."""

    def __init__(self, archive: ZipFile):
        self.archive = archive
        self.artifacts: list[dict] = []
        self.blocks: dict[str, list[str]] = {}
        self.table_rows: dict[tuple[str, str], dict[str, list[str]]] = {}
        self.names: set[str] = set()

    def _claim(self, name: str) -> None:
        if not _safe_member(name) or name.casefold() in self.names:
            raise ValueError("An unsafe or duplicate package filename was generated.")
        self.names.add(name.casefold())

    def _source(self, run: ReviewedRun | None, source: Path | None) -> dict:
        if run is None or source is None or source not in run.files:
            return {}
        saved = run.files[source]
        if file_sha256(source) != saved.sha:
            raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")
        kind = (
            "cif"
            if source.name.lower().endswith(CIF_SUFFIXES)
            else "metrics"
            if source.parent.name.endswith("_metrics")
            else ""
        )
        if source.name == RECEIPT:
            kind = "aggregation_receipt"
        elif source.name in {"screen.json", "screen_result.json"}:
            kind = "screen_record"
        receipt = archived_entry(run.folder, source, saved.sha, kind) if kind else None
        return {
            "source": source.relative_to(run.folder).as_posix(),
            "archived_sha256": saved.sha,
            "original_sha256": receipt["original_sha256"] if receipt else saved.sha,
            "original_digest_basis": "pre_redaction_receipt" if receipt else "saved_archive_bytes",
        }

    def add(
        self,
        name: str,
        data: bytes,
        kind: str,
        *,
        run: ReviewedRun | None = None,
        candidate: Candidate | None = None,
        source: Path | None = None,
    ) -> str:
        self._claim(name)
        info = self._source(run, source)
        # The sender can view the exact note directly from the downloaded Blob.
        self.archive.writestr(name, data, compress_type=ZIP_STORED if name == NOTE_NAME else None)
        if len(data) > BLOCK_SIZE:
            view = memoryview(data)
            self.blocks[name] = [_digest(view[i : i + BLOCK_SIZE]) for i in range(0, len(data), BLOCK_SIZE)]
        self.artifacts.append(
            {
                "path": name,
                "kind": kind,
                "status": "available",
                "run_id": run.id if run else "",
                "candidate_id": candidate.id if candidate else "",
                **info,
                "exported_sha256": _digest(data),
                "size": len(data),
            }
        )
        return name

    def table(self, path: str, rows: list[dict], columns: Sequence[str], kind: str) -> None:
        """Index spreadsheet rows, including quoted fields with embedded newlines."""
        self.add(path, _csv(rows, columns), kind)
        start = 2  # Row 1 holds the column names.
        for key, group in groupby(rows, key=lambda row: (row["run_id"], row["candidate_id"])):
            end = start + sum(1 for _ in group) - 1
            ranges = self.table_rows.setdefault(key, {}).setdefault(path, [])
            ranges.append(str(start) if start == end else f"{start}-{end}")
            start = end + 1

    def copy(self, name: str, source: Path, kind: str, *, run: ReviewedRun, candidate: Candidate | None = None) -> str:
        """Stream an unchanged binary artifact rather than buffering a potentially large confidence array."""
        self._claim(name)
        info = self._source(run, source)
        digest = hashlib.sha256()
        blocks = []
        size = 0
        with source.open("rb") as stream, self.archive.open(name, "w", force_zip64=True) as output:
            while chunk := stream.read(BLOCK_SIZE):
                digest.update(chunk)
                if run.files[source].size > BLOCK_SIZE:
                    blocks.append(_digest(chunk))
                size += len(chunk)
                output.write(chunk)
        if blocks:
            self.blocks[name] = blocks
        if digest.hexdigest() != info.get("archived_sha256"):
            raise ArchiveChangedError("The saved archive changed. Review handoff candidates again.")
        self.artifacts.append(
            {
                "path": name,
                "kind": kind,
                "status": "available",
                "run_id": run.id,
                "candidate_id": candidate.id if candidate else "",
                **info,
                "exported_sha256": digest.hexdigest(),
                "size": size,
            }
        )
        return name

    def gap(
        self,
        kind: str,
        blocker: str,
        run: ReviewedRun,
        candidate: Candidate | None = None,
        *,
        source: Path | None = None,
        status: str = "missing",
    ) -> None:
        self.artifacts.append(
            {
                "path": "",
                "kind": kind,
                "status": status,
                "blocker": blocker,
                "run_id": run.id,
                "candidate_id": candidate.id if candidate else "",
                **self._source(run, source),
            }
        )
        if candidate is not None and blocker not in candidate.gaps:
            candidate.gaps.append(blocker)


def _provenance_bytes(path: Path) -> bytes:
    if path.suffix == ".json":
        raw = path.read_bytes()
        record = json.loads(raw)
        clean = _clean(record)
        # Preserve the exact receipt/record when its saved content is already safe.
        return (
            raw
            if clean == record and scrub_for_upload(raw.decode("utf-8-sig")) == raw.decode("utf-8-sig")
            else scrubbed_json(clean).encode("utf-8")
        )
    if path.suffix in {".yaml", ".yml"}:
        import yaml

        text = path.read_text(encoding="utf-8-sig")
        try:
            record = yaml.safe_load(text)
        except yaml.YAMLError as exc:
            raise ValueError("A provenance file could not be read.") from exc
        clean = _clean(record)
        return (
            scrub_for_upload(text).encode("utf-8")
            if clean == record
            else yaml.safe_dump(clean, sort_keys=False, allow_unicode=True).encode("utf-8")
        )
    raw = path.read_bytes()
    text = raw.decode("utf-8-sig")
    cleaned = scrub_for_upload(text)
    return raw if cleaned == text else cleaned.encode("utf-8")


def _optional_provenance(path: Path) -> bytes | None:
    try:
        return _provenance_bytes(path)
    except (OSError, ValueError, TypeError, RuntimeError):
        return None


def _confidence_file(path: Path) -> tuple[bytes | None, str]:
    if path.suffix == ".npz":
        return None, ""  # Streamed directly from the archive.
    if path.suffix != ".json":
        return None, "unsupported_confidence_format"
    data = _optional_provenance(path)
    return data, "" if data is not None else "confidence_unreadable"


def _trace_records(run: ReviewedRun, candidate: Candidate) -> list[tuple[Path, dict]]:
    return [
        (path, trace)
        for path, trace in run.traces.get(candidate.example, [])
        if trace.get("structure_file") in (None, "", "not_recorded", candidate.path.relative_to(run.folder).as_posix())
    ]


def _export_run_files(package: Package, run: ReviewedRun, selected: list[Candidate]) -> None:
    root = f"runs/{run.id}"
    if not run.inputs:
        package.gap("conditioning_input", "conditioning_input_missing", run)
    for path in run.inputs:
        try:
            data = _decoded(path)
        except (OSError, ValueError, RuntimeError):
            package.gap("conditioning_input", "conditioning_input_unreadable", run, source=path)
            continue
        suffix = _structure_suffix(path)
        package.add(
            f"{root}/inputs/{_source_name(run.folder, path, suffix)}", data, "conditioning_input", run=run, source=path
        )
    selected_examples = {item.example for item in selected}
    native_sources = {
        run.folder / reading.source for reading in run.observations
        if reading.context.get("native_screen_receipt") is True
    }
    selected_sources = {
        run.folder / reading.source for reading in run.observations
        if reading.context.get("native_screen_receipt") is True
        and (not reading.example or reading.example in selected_examples)
    }
    for path in run.provenance:
        if path in native_sources and path not in selected_sources:
            continue
        data = _optional_provenance(path)
        if data is None:
            package.gap("run_provenance", "provenance_file_unreadable", run, source=path)
            continue
        package.add(f"{root}/provenance/{_source_name(run.folder, path)}", data, "run_provenance", run=run, source=path)
    if not run.provenance:
        package.gap("run_provenance", "run_provenance_missing", run)
    # A trace belongs to the exact recorded sample and structure path.
    for candidate in selected:
        traces = _trace_records(run, candidate)
        if not traces:
            package.gap("research_trace", "candidate_research_trace_missing", run, candidate)
        for path, _ in traces:
            package.add(
                f"{root}/candidates/{candidate.id}/provenance/{_source_name(run.folder, path)}",
                _provenance_bytes(path),
                "research_trace",
                run=run,
                candidate=candidate,
                source=path,
            )


def _export_candidate(
    package: Package, run: ReviewedRun, candidate: Candidate, coding_host: str,
    coding_excluded_sites: tuple[str, ...],
) -> list[dict]:
    prefix = f"runs/{run.id}/candidates/{candidate.id}"
    try:
        text = screen._design_text(candidate.path)
        if not text or _digest(text.encode("utf-8")) != candidate.decoded_sha:
            raise ArchiveChangedError(
                "A selected molecular structure could not be read. Review handoff candidates again."
            )
        data = _decoded(candidate.path)
    except (OSError, ValueError, RuntimeError) as exc:
        raise ArchiveChangedError(
            "A selected molecular structure could not be read. Review handoff candidates again."
        ) from exc
    package.add(prefix + "/design.cif", data, "generated_design", run=run, candidate=candidate, source=candidate.path)
    components = []
    for item in candidate.identity.components:
        row = _component_row(run, candidate, item)
        row.update(_protein_component_fields(run, item))
        components.append(row)
        if item.role != "designed":
            continue
        if row["coding_sequence_file"] and row["aa_seq_tagged"]:
            _export_coding_insert(package, run, candidate, row, coding_host, coding_excluded_sites)
        if item.sequence:
            fasta = (
                f">{candidate.id}|chain={_safe_name(item.chain)}|component={row['component_id']}\n"
                + "\n".join(item.sequence[i : i + 80] for i in range(0, len(item.sequence), 80))
                + "\n"
            )
            package.add(
                row["sequence_file"],
                fasta.encode("ascii"),
                "designed_sequence",
                run=run,
                candidate=candidate,
                source=candidate.path,
            )
        elif item.sequence_status != "not_applicable":
            package.gap("designed_sequence", item.sequence_status, run, candidate, source=candidate.path)
        if item.mol:
            chemistry = f"{prefix}/chemistry/{row['component_id']}"
            package.add(
                row["chemistry_file"],
                item.mol.encode("utf-8"),
                "cif_derived_molecular_graph",
                run=run,
                candidate=candidate,
                source=candidate.path,
            )
            package.add(
                chemistry + ".smi",
                (item.smiles + "\n").encode("utf-8"),
                "isomeric_smiles",
                run=run,
                candidate=candidate,
                source=candidate.path,
            )
            if item.nominations:
                for source, nomination in item.nominations:
                    suffix = source.suffix if source.suffix in {".sdf", ".mol"} else ".smi"
                    name = (
                        chemistry + "-saved-" + _digest(source.relative_to(run.folder).as_posix().encode())[:8] + suffix
                    )
                    package.add(
                        name,
                        (scrub_for_upload(nomination).rstrip() + "\n").encode("utf-8"),
                        "matched_saved_molecular_graph",
                        run=run,
                        candidate=candidate,
                        source=source,
                    )
            else:
                package.gap("saved_ligand_nomination", "separate_saved_nomination_absent", run, candidate)
    for artifact in candidate.artifacts:
        if artifact.blocker:
            package.gap(
                "refold_prediction",
                f"{artifact.method}: {artifact.blocker}",
                run,
                candidate,
                source=artifact.source,
                status="unverified",
            )
            continue
        prediction = artifact.files["prediction"]
        prediction_id = _digest(prediction.relative_to(run.folder).as_posix().encode())[:12]
        refold = f"{prefix}/refolds/{_safe_name(artifact.method)}-{prediction_id}"
        package.add(
            refold + "/record.json",
            (_json(artifact.record) + "\n").encode("utf-8"),
            "refold_record",
            run=run,
            candidate=candidate,
            source=artifact.source,
        )
        for role, path in artifact.files.items():
            if role == "prediction":
                package.add(
                    refold + "/prediction" + _structure_suffix(path),
                    _decoded(path),
                    "refold_prediction",
                    run=run,
                    candidate=candidate,
                    source=path,
                )
                continue
            confidence, reason = _confidence_file(path)
            if reason:
                package.gap("refold_confidence", f"{artifact.method}: {reason}", run, candidate, source=path)
            elif confidence is not None:
                package.add(
                    refold + f"/{role}.json", confidence, "refold_confidence", run=run, candidate=candidate, source=path
                )
            else:
                package.copy(refold + f"/{role}.npz", path, "refold_confidence", run=run, candidate=candidate)
        if not {"confidence", "summary", "pae"} & artifact.files.keys():
            package.gap("refold_confidence", f"{artifact.method}: confidence_file_missing", run, candidate)
    for blocker in _missing_predictions(candidate):
        package.gap("refold_prediction", blocker, run, candidate)
    return components


def _status(
    run: ReviewedRun,
    candidate: Candidate | None,
    evidence: str,
    status: str,
    blocker: str = "",
    *,
    method: str = "",
    source: str = "",
    scope: str = "",
) -> dict:
    return {
        "run_id": run.id,
        "candidate_id": candidate.id if candidate else "",
        "scope": scope or ("candidate" if candidate else "run"),
        "evidence": evidence,
        "method": method,
        "status": status,
        "blocker": blocker,
        "source": source,
    }


def _metric_fields(metrics: dict) -> list[dict]:
    result = []
    for key, value in metrics["values"].items():
        unit = metrics["values"].get(f"{key}_unit", "")
        threshold = metrics["values"].get(f"{key}_threshold", "")
        result.append({"metric": key, "value": value, "unit": unit, "threshold": threshold})
    return result


def _leaf_rows(value: object, pointer: str = "", metadata: dict | None = None) -> Iterator[tuple[str, object, dict]]:
    """Keep exact saved scalar values and the metadata of their own enclosing record."""
    metadata = dict(metadata or {})
    if isinstance(value, dict) and value:
        for key in ("unit", "units", "scale", "threshold", "direction", "operator", "corpus_provenance", "blocker"):
            if key in value:
                metadata[key] = value[key]
        for key, item in value.items():
            escape = str(key).replace("~", "~0").replace("/", "~1")
            yield from _leaf_rows(item, f"{pointer}/{escape}", metadata)
    elif isinstance(value, list) and value:
        for index, item in enumerate(value):
            yield from _leaf_rows(item, f"{pointer}/{index}", metadata)
    else:
        yield pointer or "/", value, metadata


def _observation_rows(run: ReviewedRun, reading: Observation, candidate: Candidate | None) -> list[dict]:
    verification, blocker = _observation_verification(run, reading, candidate)
    rows = []
    source = run.folder / reading.source
    for pointer, value, metadata in _leaf_rows(reading.record, metadata=reading.context):
        criterion = (
            CAMPAIGN_CRITERIA.get(pointer.rsplit("/", 1)[-1])
            if (
                reading.method in METHODS
                and "/metrics/" in pointer
                and reading.locator.startswith("/method_selection/structure_measurements")
            )
            else None
        )
        unit = criterion[2] if criterion else metadata.get("unit", metadata.get("units", ""))
        scale = metadata.get("scale", "")
        if reading.method == "pdbcheck" and reading.context.get("pdbcheck_measurement"):
            field_name = pointer.rsplit("/", 1)[-1]
            if field_name in {"steric", "tight", "polar", "carbon"}:
                unit, scale = "count", "PDBCheck interchain heavy-atom contacts"
            if field_name in {"steric", "tight"}:
                criterion = ("<=", PDBCHECK_BARS[field_name + "_max"])
        if reading.method == CALIBRATION_METHOD:
            field_name = pointer.rsplit("/", 1)[-1]
            if pointer == "/outlier_count":
                criterion = ("<=", CALIBRATION_BARS["outlier_count_max"])
            elif pointer == "/max_absolute_z":
                criterion = ("<=", CALIBRATION_BARS["outlier_abs_z_max"])
            if field_name in {"rms_z", "max_absolute_z", "z", "outlier_abs_z_max", "threshold_sigma"}:
                unit, scale = "dimensionless", "CCTBX geostd standardized restraint deviation"
            elif field_name.endswith("_deg"):
                unit, scale = "degrees", "CCTBX geostd restraint geometry"
            elif field_name in {"angle_count", "measured_angle_count", "missing_reference_count",
                                "missing_connectivity_count", "unmeasurable_count", "outlier_count",
                                "outlier_count_max", "outlier_details_omitted"}:
                unit, scale = "count", "CCTBX geostd angle counts"
            elif field_name == "components_without_reference":
                unit, scale = "count", "CCTBX geostd component coverage"
        rows.append(
            {
                "run_id": run.id,
                "candidate_id": candidate.id if candidate else "",
                "scope": "candidate" if candidate else "run",
                "method": reading.method,
                "source": reading.source,
                "source_sha256": run.files[source].sha if source in run.files else "",
                "record_location": reading.locator,
                "verification": verification,
                "recorded_verdict": _reading_status(reading.record),
                "blocker": blocker or metadata.get("blocker", ""),
                "field": pointer,
                "value": value,
                "value_type": type(value).__name__,
                "unit": unit,
                "scale": scale,
                "operator": criterion[0] if criterion else metadata.get("operator", metadata.get("direction", "")),
                "threshold": criterion[1] if criterion else metadata.get("threshold", ""),
                "corpus_provenance": metadata.get("corpus_provenance", ""),
                "context_json": reading.context,
            }
        )
    return rows


def _experiment_rows(run: ReviewedRun, selected: list[Candidate]) -> list[dict]:
    rows = []
    bench = experimental(run.folder, "", {item.example for item in run.candidates}, snapshot=run.bench)
    records = []
    if bench["run_record"]:
        records.append((None, bench))
    records.extend(
        (candidate, candidate.experimental) for candidate in selected if candidate.experimental["scope"] != "run"
    )
    for candidate in selected:
        review = candidate.experiment_review
        if review.record:
            records.append((candidate, {
                "scope": "candidate", "source": REVIEW_FILE, "record": review.record, "status": review.status,
                "blocker": review.blocker, "synthesis_receipt": candidate.experimental["synthesis_receipt"],
            }))
    for candidate, bench in records:
        scope = bench["scope"]
        source = bench.get("source", VALIDATION_FILE) if bench["record"] else ""
        values = list(_leaf_rows(bench["record"])) if bench["record"] else [("", "", {})]
        for pointer, value, _ in values:
            rows.append(
                {
                    "run_id": run.id,
                    "candidate_id": candidate.id if candidate else "",
                    "scope": scope,
                    "source": source,
                    "source_sha256": run.files[run.folder / source].sha
                    if source and run.folder / source in run.files
                    else "",
                    "status": bench["status"],
                    "blocker": bench["blocker"],
                    "field": pointer,
                    "value": value,
                    "value_type": type(value).__name__,
                    "synthesis_receipt_available": bench["synthesis_receipt"],
                }
            )
    return rows


def _readme(review: Review, candidates: list[dict], components: list[dict], brief: Brief | None = None) -> bytes:
    selected_runs = len({row["run_id"] for row in candidates})
    suggested = sum(row["suggested"] for row in candidates)
    instructions = []
    if brief:
        instructions = ["## " + tr("Recipient instructions", "Consignes au destinataire"), ""]
        # Indented literal text keeps supplied instructions out of Markdown links and images.
        instructions.extend(f"    {label} · {value}" for label, value in brief.details())
        if brief.reply:
            instructions.extend(
                [
                    "",
                    tr(
                        "Complete each requested field on every applicable row. Save a copy and check it in "
                        "Start-Here.html before returning it. Check additional items yourself.",
                        "Remplissez les champs requis des lignes applicables. Vérifiez la copie enregistrée dans "
                        "Start-Here.html avant le retour. Vérifiez vous-même les pièces supplémentaires.",
                    ),
                ]
            )
        instructions.append("")
    proteins = [row for row in components if row.get("auto_qc_flags")]
    flagged = sum(row["auto_qc_flags"] != "OK" for row in proteins)
    constructs = sum(bool(row.get("aa_seq_tagged")) for row in proteins)
    protein_notes = []
    if proteins:
        protein_notes = [
            "## " + tr("Theoretical protein construct properties", "Propriétés théoriques des protéines à produire"),
            "",
            tr(
                f"- Designed protein or peptide components · {len(proteins)}\n"
                f"- Proposed sequences · {constructs}\n"
                f"- Components with QC flags · {flagged}",
                f"- Composants protéiques ou peptidiques conçus · {len(proteins)}\n"
                f"- Séquences proposées · {constructs}\n"
                f"- Composants avec alertes QC · {flagged}",
            ),
            "",
            tr(
                "The component manifest and Constructs worksheet give the exact native sequence when available, "
                "the proposed production route based on the saved binder type, the full production sequence, "
                "length, molecular weight (Da), theoretical pI, A280 molar extinction (M⁻¹ cm⁻¹), cysteine count, "
                "disulfide annotations and automated QC flags. Confirm the proposed route and construct "
                "with the laboratory. "
                f"For recombinant protein, the proposed E. coli pET N-terminal His6-TEV tag is `{DEFAULT_TAG}`. "
                "TEV cleavage leaves the final glycine of the tag before the native sequence. "
                "SPPS peptides use the native sequence. Modified chemistry and unknown production routes require "
                "manual review, and unavailable construct values are blank.",
                "Le manifeste des composants et la feuille Constructs donnent la séquence native exacte si disponible, "
                "la méthode de production proposée selon le type de liant enregistré, la séquence de production "
                "complète, la longueur, la masse moléculaire (Da), le pI théorique, le coefficient d'extinction "
                "molaire A280 (M⁻¹ cm⁻¹), le nombre de cystéines, les ponts disulfure annotés et les alertes QC "
                "automatiques. Confirmez la "
                "méthode et la construction avec le laboratoire. "
                "Pour une protéine recombinante, l'étiquette N-terminale His6-TEV proposée pour E. coli pET est "
                f"`{DEFAULT_TAG}`. "
                "Le clivage TEV laisse la glycine finale de l'étiquette avant la séquence native. "
                "Les peptides SPPS utilisent la séquence native. La chimie modifiée et les méthodes inconnues "
                "exigent un examen manuel. Les valeurs indisponibles sont laissées vides.",
            ),
            "",
            tr(
                "- **NanoDrop / UV-Vis.** Use `ext_coeff_m1cm1` with the correct path length and construct "
                "molecular weight. The selected coefficient uses validated intrachain disulfide annotations when "
                "available and otherwise assumes maximal cystine pairing. Reduced and maximally paired estimates "
                "are supplied for the production and native sequences. With no W or Y, A280 may be near zero "
                "even when protein is present. The TEV tag contains Tyr, so the signal can fall after cleavage. "
                "Consider A205 or a compatible Bradford/BCA assay if A280 is weak.\n"
                "- **Disulfides and redox.** `disulfide_pairs` counts validated CIF bridges involving the chain. "
                "`disulfide_pair_residues` gives the native CIF chain and residue positions. Interchain bridges "
                "appear on each participating component. An ambiguous annotation may contain incomplete counts. "
                "Blank counts mean the pairing is unknown. `max_intrachain_disulfide_pairs` is the maximum possible "
                "from sequence alone. DTT/TCEP can reduce required bridges. Review reducing buffers for intended "
                "free thiols and consider an oxidizing host such as E. coli SHuffle for a disulfide-bearing "
                "recombinant construct. Follow the component's `redox_guidance`.\n"
                "- **SDS-PAGE / intact LC-MS.** Match `aa_seq_tagged` to `mw_da_tagged` before TEV cleavage. "
                "Biopython ProtParam gives the average theoretical mass of the reduced, unmodified construct "
                "with free termini. `mw_da_tagged_oxidized` accounts for the loss of two hydrogens per validated "
                "intrachain bridge when the annotations support that calculation. `mw_da_native` describes the "
                "exact native sequence, while TEV cleavage of the proposed tag leaves an additional glycine. "
                "SDS-PAGE migration gives an approximate apparent mass. For intact LC-MS, "
                "confirm oxidation state, processing and any chemical modifications.",
                "- **NanoDrop / UV-Vis.** Utilisez `ext_coeff_m1cm1` avec le trajet optique et la masse moléculaire "
                "appropriés. Le coefficient retenu utilise les ponts intrachaîne validés si disponibles, sinon "
                "un appariement maximal en cystine. Les estimations pour les formes réduite et appariée sont "
                "fournies pour les séquences de production et native. Sans W ni Y, l'A280 peut être presque nulle "
                "même si la protéine est présente. L'étiquette TEV contient une Tyr et le signal peut diminuer "
                "après clivage. Envisagez l'A205 ou un dosage Bradford/BCA compatible si l'A280 est faible.\n"
                "- **Ponts disulfure et état rédox.** `disulfide_pairs` compte les ponts CIF validés qui impliquent "
                "la chaîne. `disulfide_pair_residues` donne les chaînes et les positions natives des résidus. "
                "Chaque pont interchaîne figure sur les deux composants. Une annotation ambiguë peut donner un "
                "compte incomplet. Un compte vide indique un appariement inconnu. `max_intrachain_disulfide_pairs` "
                "est le maximum possible selon la séquence seule. Le DTT et le TCEP peuvent réduire les ponts "
                "requis. Évaluez les tampons réducteurs pour les thiols libres attendus et envisagez un hôte "
                "oxydant comme E. coli SHuffle pour la production recombinante avec des ponts disulfure. Consultez "
                "`redox_guidance` pour chaque composant.\n"
                "- **SDS-PAGE / LC-MS intacte.** Associez `aa_seq_tagged` à `mw_da_tagged` avant le clivage TEV. "
                "Biopython ProtParam donne la masse moyenne théorique de la construction réduite, non modifiée, "
                "avec des extrémités libres. `mw_da_tagged_oxidized` tient compte de la perte de deux hydrogènes "
                "par pont intrachaîne validé lorsque les annotations le permettent. `mw_da_native` décrit la "
                "séquence native exacte, tandis que le clivage TEV de l'étiquette proposée laisse une glycine "
                "supplémentaire. La migration SDS-PAGE donne une masse apparente approximative. Pour la "
                "LC-MS intacte, confirmez l'état d'oxydation, la maturation et les modifications chimiques.",
            ),
            "",
            tr("Quantification and disulfide references", "Références sur la quantification et les ponts disulfure")
            + " · [NanoDrop One User Guide](https://tools.thermofisher.com/content/sfs/manuals/3091-NanoDrop-One-Help-UG-en.pdf)"
            + " · [NEB SHuffle](https://www.neb.com/faqs/how-do-shuffle-strains-aid-in-cytoplasmic-disulfide-bond-formation)"
            + " · [Disulfide assignment by mass spectrometry](https://pmc.ncbi.nlm.nih.gov/articles/PMC6647852/)",
            "",
        ]
        if constructs:
            protein_notes.extend(
                [
                    tr(
                        f"`{_TAGGED_FASTA}` contains the proposed production sequences for the selected components. "
                        "Match the candidate and component IDs to the manifest. The individual sequence files under "
                        "`runs/` give the native designed sequences.",
                        f"`{_TAGGED_FASTA}` contient les séquences de production proposées des composants "
                        "sélectionnés. "
                        "Faites correspondre les ID des candidats et des composants avec le manifeste. Les fichiers "
                        "de séquence individuels sous `runs/` donnent les séquences natives conçues.",
                    ),
                    "",
                ]
            )
    coding = [row for row in components if row.get("coding_sequence_file") and row.get("coding_host")]
    if coding:
        hosts = ", ".join(sorted({row["coding_host"] for row in coding}))
        protein_notes.extend([
            "## " + tr("Proposed DNA synthesis and cloning", "Synthèse d'ADN et clonage proposés"),
            "",
            tr(
                f"{len(coding)} translation-checked coding inserts use the selected host profile ({hosts}). "
                "Each recombinant component has a DNA FASTA, a linear insert GenBank record, and a cloning-plan JSON. "
                "The N-terminal His6-TEV tag is encoded in the insert. Codon choice is a sequence heuristic; "
                "it does not verify expression yield or vendor acceptance. The cloning plan records suggested "
                "synthesis checks and leaves the vendor, vector, assembly method, and junctions "
                "open for laboratory review. "
                "No vendor order or physical plasmid is represented by these files.",
                f"{len(coding)} inserts codants vérifiés par retraduction utilisent "
                f"le profil de l'hôte choisi ({hosts}). "
                "Chaque composant recombinant possède un FASTA d'ADN, un fichier GenBank "
                "de l'insert linéaire et un plan de clonage JSON. L'étiquette His6-TEV "
                "N-terminale est codée dans l'insert. Le choix des codons est une méthode "
                "fondée sur la séquence; il ne confirme ni le rendement d'expression ni "
                "l'acceptation par un fournisseur. Le plan laisse le fournisseur, le vecteur, "
                "la méthode d'assemblage "
                "et les jonctions à vérifier par le laboratoire. Ces fichiers ne représentent ni une commande "
                "passée ni un plasmide physique.",
            ),
            "",
        ])
        protein_notes.extend([
            tr(
                "`Synthesis-Request-Draft.csv` is a batch worksheet that references each exact coding FASTA "
                "by path and SHA-256. Vendor, vector, assembly method, 5' and 3' flanks, insertion junctions, "
                "and order reference are blank for laboratory review. This draft does not record an order.",
                "`Synthesis-Request-Draft.csv` est une fiche groupée qui renvoie à chaque FASTA d'ADN codant "
                "exact par son chemin et sa somme SHA-256. Le fournisseur, le vecteur, la méthode d'assemblage, "
                "les flancs 5' et 3', les jonctions d'insertion et la référence de commande restent vides "
                "pour l'examen du laboratoire. Ce brouillon ne représente pas une commande.",
            ),
            "",
        ])
        if any(row.get("coding_excluded_sites") for row in coding):
            protein_notes.extend([
                tr(
                    "Selected motifs were checked absent from both strands of each proposed coding insert. "
                    "This check does not cover vector junctions or added synthesis flanks.",
                    "L'absence des motifs choisis a été vérifiée sur les deux brins de chaque insert codant proposé. "
                    "Cette vérification ne couvre pas les jonctions du vecteur ni les flancs ajoutés pour la synthèse.",
                ),
                "",
            ])
        if any(row.get("coding_route_review") for row in coding):
            protein_notes.extend([
                tr(
                    "**Production-route review required.** A yeast or CHO codon profile does not change the "
                    "saved-run E. coli pET production proposal or its His6-TEV tag. Review the host-compatible "
                    "expression cassette and tag before using these inserts for an order.",
                    "**Révision de la voie de production requise.** Un profil de codons de levure ou de CHO "
                    "ne change pas la proposition E. coli pET du dossier ni son étiquette His6-TEV. Vérifiez "
                    "la cassette d'expression et l'étiquette adaptées à l'hôte avant toute commande.",
                ),
                "",
            ])
    lines = [
        "# PROJECT H.U.M.A.N. " + tr("Wet Lab Handoff", "Transfert au laboratoire"),
        "",
        tr(
            f"See `{NOTE_NAME}` for the submission message and record index.",
            f"Consultez `{NOTE_NAME}` pour le message de transfert et l'index des dossiers.",
        ),
        "",
        *instructions,
        tr(f"Shortlisted records · {len(candidates)}", f"Dossiers présélectionnés · {len(candidates)}"),
        tr(
            f"Runs represented · {selected_runs} of {len(review.runs)}",
            f"Exécutions représentées · {selected_runs} sur {len(review.runs)}",
        ),
        tr(f"Suggested by structural checks · {suggested}", f"Suggestions des contrôles structuraux · {suggested}"),
        qualification_totals(candidates),
        measurement_totals(candidates),
        tr("Archive revision", "Révision de l'archive") + f" `{review.revision}`.",
        "",
        tr(
            f"Extract the ZIP, then open `{GUIDE_NAME}` in a browser. Choose the extracted folder to check your copy "
            "before editing. The offline guide maps each record to its files, spreadsheet rows and workbook cells. "
            f"Use `{SUMMARY_NAME}` for a printable shortlist, recorded gaps and a guide to the files in this ZIP.",
            f"Extrayez le ZIP et ouvrez `{GUIDE_NAME}` dans un navigateur. Choisissez le dossier extrait pour vérifier "
            "les fichiers avant de les modifier. Ce guide hors ligne indique les fichiers, les lignes des tableaux "
            f"et les cellules du classeur de chaque dossier. Imprimez `{SUMMARY_NAME}` pour consulter la présélection, "
            "les lacunes et la liste des fichiers.",
        ),
        "",
        tr("Keep the original workbook.", "Conservez le classeur original.")
        if brief and not brief.reply
        else tr(
            "Keep the original `Lab-Submission.xlsx` unchanged. Open a working copy outside the extracted folder. "
            "Match the full candidate ID across sheets. Use the blue cells in Review for comments. "
            "Ask the sender about any unknowns before returning the file.",
            "Conservez l'original de `Lab-Submission.xlsx`. Travaillez sur une copie hors du dossier extrait. "
            "Utilisez l'ID complet du candidat pour le repérer dans chaque feuille. Inscrivez vos commentaires "
            "dans les cellules bleues de la feuille Review. En cas de doute, demandez des précisions à l'expéditeur "
            "avant de retourner le classeur.",
        ),
        "",
        "## " + tr("Selected molecules", "Molécules sélectionnées"),
        "",
        *[
            f"- `{row['candidate_id']}` | {row['example_id']} | "
            f"{row['target'] or tr('Target unavailable', 'Cible inconnue')} | "
            f"{modality_label(row['modality'])} | {recorded_status(row['identity_status'], identity=True)} | "
            f"{tr('two-of-three', 'deux sur trois')} {recorded_status(row['refold_status'])} | "
            f"PDBCheck {recorded_status(row['pdbcheck_status'])} | "
            f"{tr('calibrated bond angles', 'angles de liaison étalonnés')} "
            f"{recorded_status(row['calibrated_bond_angle_status'])} | "
            f"{tr('experimental review', 'examen expérimental')} "
            f"{recorded_status(row['experimental_review_status'])} | "
            f"{tr('scientific qualification', 'qualification scientifique')} "
            f"{recorded_status(row['scientific_qualification_status'])}"
            + (f" | {row['calibrated_bond_angle_summary']}" if row['calibrated_bond_angle_summary'] else "")
            + (" | " + ", ".join(row["scientific_qualification_blockers"].splitlines())
               if row["scientific_qualification_blockers"] else "")
            for row in candidates
        ],
        "",
        *protein_notes,
        "## " + tr("Files", "Fichiers"),
        "",
        tr(
            "- `Full-Run-Generation-Report.pdf` covers every selected saved run "
            "and includes designs outside the shortlist.\n"
            "- `candidates.csv` and `molecular_components.csv` identify the selected designs and each component, "
            "with relative file references.\n"
            "- `evidence/candidate_assessments.json` contains automated computational reviews, measurements, "
            "sources and blockers by candidate. Public mappings describe the deposited target only.\n"
            "- `evidence/` contains literal recorded generation and evaluation metrics, individual screening methods, "
            "experimental records and blockers.\n"
            "- `runs/` contains available conditioning inputs and run provenance, "
            "with molecular files for the selected candidates. "
            "Refolds retain their saved orientation.\n"
            "- `artifacts.csv` lists the delivered files and the available original, archived "
            "and exported SHA-256 digests. The original digest identifies the pre-redaction source "
            "when a matching receipt is present, or the saved archive "
            "bytes otherwise. Compare each file with `exported_sha256` and `size` in bytes. "
            "Rows without a path describe gaps. The manifest omits its own checksum.",
            "- `Full-Run-Generation-Report.pdf` couvre toutes les exécutions choisies, même les conceptions hors "
            "présélection.\n"
            "- `evidence/candidate_assessments.json` présente les examens de calcul automatisés, les mesures, "
            "les sources et les obstacles par candidat. Les références publiques décrivent la cible déposée.\n"
            "- `candidates.csv` et `molecular_components.csv` donnent les ID des candidats et des composants ainsi que "
            "les chemins relatifs des fichiers.\n"
            "- `evidence/` regroupe les mesures de génération et d'évaluation, les méthodes de criblage, "
            "les données expérimentales et les obstacles consignés.\n"
            "- `runs/` contient les entrées de conditionnement et la provenance disponibles, ainsi que les fichiers "
            "moléculaires des candidats choisis. Les repliements conservent leur orientation d'origine.\n"
            "- `artifacts.csv` liste les fichiers livrés et les sommes SHA-256 disponibles. La somme originale "
            "correspond "
            "au fichier avant caviardage si un reçu concorde, sinon au fichier archivé. Comparez les fichiers reçus "
            "aux champs `exported_sha256` et `size` (octets). Une ligne sans chemin indique une lacune. "
            "Le manifeste exclut sa propre somme de contrôle.",
        ),
        "",
        "## " + tr("Evidence interpretation", "Interprétation des données"),
        "",
        tr(
            "The structural suggestion uses at least two qualifying ESMFold2, Boltz2 MSA and OpenDDE measurements. "
            "Each qualifying method requires minimum ipSAE ≥ 0.5, ipTM ≥ 0.5 and "
            "target-aligned binder Cα RMSD < 2.2 Å, "  # noqa: RUF001
            "with verified identity and chain roles.\n"
            "Method-specific values, verdicts and corpus provenance retain their own recorded scope and scale. "
            "Run-level records are identified as such. Legacy, missing and mismatched observations are labelled with "
            "their evidence status. A manual selection remains a user decision.\n"
            "The original molecular representation is available in the CIF where a faithful FASTA "
            "cannot be established. "
            "An available synthesis-review receipt records attachment availability. "
            "Experimental records preserve their original scope.",
            "Une suggestion structurale exige au moins deux méthodes conformes parmi ESMFold2, Boltz2 MSA et OpenDDE. "
            "Chaque méthode doit satisfaire aux critères ipSAE minimal ≥ 0,5, ipTM ≥ 0,5 et RMSD des Cα du liant après "  # noqa: RUF001
            "alignement sur la cible < 2,2 Å. L'identité et les rôles des chaînes doivent être vérifiés.\n"
            "Chaque méthode conserve ses valeurs, son verdict, la provenance du corpus, sa portée et son échelle. "
            "Les données globales, antérieures, absentes ou discordantes sont indiquées comme telles. "
            "La sélection manuelle relève de l'utilisateur.\n"
            "Si le format FASTA est insuffisant, consultez le CIF pour la représentation originale. "
            "Un reçu d'examen de synthèse indique la disponibilité de la pièce jointe. Les données expérimentales "
            "conservent leur portée d'origine.",
        ),
        "",
        "## " + tr("Recorded gaps", "Lacunes consignées"),
        "",
    ]
    lines.extend(
        f"- `{row['candidate_id']}` — "
        + (row["gaps"].replace("\n", " | ") or tr("No recorded gaps.", "Aucune lacune."))
        for row in candidates
    )
    return (scrub_for_upload("\n".join(lines)) + "\n").encode("utf-8")


def _validate_zip(path: Path, artifacts: list[dict]) -> None:
    expected = {}
    for row in artifacts:
        name = row["path"]
        if bool(name) != (row["status"] == "available") or name in expected or name == "artifacts.csv":
            raise ValueError("The wet lab handoff archive could not be verified.")
        if name:
            expected[name] = (row["exported_sha256"], row["size"])
    # The manifest cannot list itself. Verify its exact contents against the export inventory too.
    manifest = _csv(artifacts, _ARTIFACT_COLUMNS)
    expected["artifacts.csv"] = (_digest(manifest), len(manifest))
    required = {
        "README.md",
        GUIDE_NAME,
        NOTE_NAME,
        SUMMARY_NAME,
        "Lab-Submission.xlsx",
        "Full-Run-Generation-Report.pdf",
        "candidates.csv",
        "molecular_components.csv",
        "artifacts.csv",
        "evidence/evidence_status.csv",
        "evidence/generation_metrics.csv",
        "evidence/evaluation_metrics.csv",
        "evidence/experimental_records.csv",
        ASSESSMENTS_FILE,
    }
    with ZipFile(path) as archive:
        names = archive.namelist()
        if (
            len({name.casefold() for name in names}) != len(names)
            or not all(_safe_member(name) for name in names)
            or not required <= set(names)
            or set(names) != expected.keys()
        ):
            raise ValueError("The wet lab handoff archive could not be verified.")

        def verify(name: str) -> None:
            checksum, size = expected[name]
            # Reading to EOF also checks the ZIP CRC, including for streamed binary members.
            if archive.getinfo(name).file_size != size:
                raise ValueError("The wet lab handoff archive could not be verified.")
            with archive.open(name) as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != checksum or stream.tell() != size:
                    raise ValueError("The wet lab handoff archive could not be verified.")

        # The first members can all be small even when large binaries follow.
        large = sum(size >= BLOCK_SIZE for _, size in expected.values()) > 1
        for _ in ordered_reads(verify, expected, large_files=large):
            pass


def package_inventory(path: Path) -> dict[str, int]:
    """Summarize the manifest of a ZIP successfully verified by create_package."""
    invalid = "The wet lab handoff archive inventory could not be verified."
    counts = dict.fromkeys(_INVENTORY_KINDS, 0)
    with ZipFile(path) as archive:
        # Matching totals alone cannot detect a duplicate row concealing a
        # missing file. Consume each actual member exactly once by its path.
        members = archive.infolist()
        pending = {item.filename: item.file_size for item in members}
        if (
            "artifacts.csv" not in pending
            or len({name.casefold() for name in pending}) != len(members)
            or not all(_safe_member(name) for name in pending)
        ):
            raise ValueError(invalid)
        del pending["artifacts.csv"]
        with (
            archive.open("artifacts.csv") as stream,
            io.TextIOWrapper(stream, encoding="utf-8-sig", newline="") as manifest,
        ):
            rows = csv.DictReader(manifest, strict=True)
            columns = rows.fieldnames or []
            if len(set(columns)) != len(columns) or not {"path", "status", "kind"} <= set(columns):
                raise ValueError(invalid)
            for row in rows:
                name, kind, status = row["path"], row["kind"], row["status"]
                if None in row or None in row.values() or not kind or not status or kind == "manifest":
                    raise ValueError(invalid)
                if bool(name) != (status == "available"):
                    raise ValueError(invalid)
                if not name:
                    continue
                size = pending.pop(name, None)
                if size is None or ("size" in row and row["size"] != str(size)):
                    raise ValueError(invalid)
                counts[kind if kind in counts else "other_verified_artifacts"] += 1
        if pending:
            raise ValueError(invalid)
    counts["manifest"] = 1
    return counts


def _create_package_staged(
    review: Review,
    ids: list[str],
    output: Path,
    *,
    title: str,
    review_layout: bool,
    benchmarks: bool,
    language: str,
    brief: dict | None = None,
    coding_host: str = "ecoli",
    coding_excluded_sites: list[str] | None = None,
) -> tuple[int, int, int]:
    """Build and check the ZIP. Return the note offset, file size and cover size in bytes."""
    if __package__:
        from .handoff_workbook import build_workbook
    else:
        from handoff_workbook import build_workbook

    selected, excluded_sites = _checked_coding_selection(review, ids, coding_host, coding_excluded_sites)
    title = shareable_title(title)
    instructions = parse_brief(brief, review.revision, ids)
    review.unchanged()
    candidates, components, statuses, experiments = [], [], [], []
    metrics = {"generation": [], "evaluation": []}
    methods = defaultdict(list)
    with output.open("w+b") as stream, ZipFile(stream, "w", compression=ZIP_DEFLATED, allowZip64=True) as archive:
        package = Package(archive)
        pdf = render_saved_pdf(
            [run.folder for run in review.runs],
            title=title,
            review_layout=review_layout,
            benchmarks=benchmarks,
            language=language,
        )
        package.add("Full-Run-Generation-Report.pdf", pdf, "full_run_generation_report")
        for run in review.runs:
            shortlist = [item for item in run.candidates if item.id in selected]
            _export_run_files(package, run, shortlist)
            by_example = {item.example: item for item in shortlist}
            readings = defaultdict(list)
            native_statuses = set()
            for reading in run.observations:
                if reading.example and reading.example not in by_example:
                    continue
                readings[reading.example].append(reading)
                candidate = by_example.get(reading.example)
                methods[reading.method].extend(_observation_rows(run, reading, candidate))
                if reading.context.get("native_screen_receipt") is True:
                    verification, blocker = _observation_verification(run, reading, candidate)
                    key = (reading.example, reading.method, reading.source, verification, blocker)
                    if key not in native_statuses:
                        statuses.append(_status(run, candidate, "native_screen_receipt", verification, blocker,
                                                method=reading.method, source=reading.source,
                                                scope="candidate" if candidate else "run"))
                        native_statuses.add(key)
            experiments.extend(_experiment_rows(run, shortlist))
            bench = experimental(run.folder, "", {item.example for item in run.candidates}, snapshot=run.bench)
            if bench["run_record"]:
                statuses.append(
                    _status(run, None, "experimental_record", bench["status"], source=VALIDATION_FILE, scope="run")
                )
            for candidate in shortlist:
                components.extend(_export_candidate(package, run, candidate, coding_host, excluded_sites))
                candidates.append(_candidate_row(run, candidate, readings.get(candidate.example, ())))
                statuses.append(
                    _status(run, candidate, "molecular_identity", candidate.identity_status, candidate.identity.blocker)
                )
                if candidate.target_interface:
                    statuses.append(_status(
                        run, candidate, "target_interface_attribution",
                        candidate.target_interface["qualification_status"],
                        candidate.target_interface.get("qualification_blocker", "")
                        or candidate.target_interface.get("blocker", ""),
                        method=target_interface_attribution.METHOD_ID,
                        source=run.conditioning_input.relative_to(run.folder).as_posix(),
                    ))
                statuses.append(_status(
                    run, candidate, "pdbcheck_contacts", candidate.pdbcheck_status,
                    candidate.pdbcheck_blocker, method="pdbcheck",
                ))
                statuses.append(_status(
                    run, candidate, "calibrated_bond_angle", candidate.calibrated_bond_angle_status,
                    candidate.calibrated_bond_angle_blocker, method=CALIBRATION_METHOD,
                ))
                statuses.append(_status(
                    run, candidate, "experimental_review", candidate.experiment_review.status,
                    candidate.experiment_review.blocker, method=candidate.experiment_review.record.get("method", ""),
                    source=REVIEW_FILE if candidate.experiment_review.status != "not_recorded" else "",
                ))
                statuses.append(_status(
                    run, candidate, "scientific_qualification", candidate.scientific_qualification_status,
                    "\n".join(candidate.scientific_qualification_blockers),
                ))
                statuses.append(
                    _status(
                        run,
                        candidate,
                        "screen_identity",
                        candidate.screen_status,
                        candidate.screen_blocker,
                        source="screen.json",
                    )
                )
                for table in candidate.metrics:
                    statuses.append(
                        _status(
                            run,
                            candidate,
                            table["stage"] + "_metrics",
                            table["status"],
                            table["blocker"],
                            source=table["source"],
                        )
                    )
                    for reading in _metric_fields(table):
                        metrics[table["stage"]].append(
                            {
                                "run_id": run.id,
                                "candidate_id": candidate.id,
                                "source": table["source"],
                                "source_sha256": run.files[run.folder / table["source"]].sha,
                                "status": table["status"],
                                "blocker": table["blocker"],
                                **reading,
                            }
                        )
                for reading in candidate.refolds:
                    statuses.append(
                        _status(
                            run,
                            candidate,
                            "structural_refold",
                            reading["verdict"],
                            reading["blocker"],
                            method=reading["method"],
                            source="screen.json",
                        )
                    )
                    for key, criterion in reading["criteria"].items():
                        methods[reading["method"]].append(
                            {
                                "run_id": run.id,
                                "candidate_id": candidate.id,
                                "scope": "candidate",
                                "method": reading["method"],
                                "source": "screen.json",
                                "record_location": "verified_refold_summary",
                                "verification": reading["verdict"],
                                "recorded_verdict": reading["recorded_status"],
                                "blocker": reading["blocker"],
                                "field": key,
                                "value": reading["metrics"].get(key),
                                "value_type": "measurement",
                                **criterion,
                                "corpus_provenance": reading["corpus_provenance"],
                                "context_json": {
                                    "binder_chain": reading["binder_chain"],
                                    "target_chains": reading["target_chains"],
                                    "chain_mapping": reading["chain_mapping"],
                                },
                            }
                        )
                bench = candidate.experimental
                if bench["scope"] != "run":
                    statuses.append(
                        _status(
                            run,
                            candidate,
                            "experimental_record",
                            bench["status"],
                            bench["blocker"],
                            source=bench.get("source", VALIDATION_FILE),
                            scope=bench["scope"],
                        )
                    )
                statuses.append(
                    _status(
                        run,
                        candidate,
                        "synthesis_review_receipt",
                        "available" if bench["synthesis_receipt"] else "missing",
                        "" if bench["synthesis_receipt"] else "synthesis_review_receipt_absent",
                        source=SYNTHESIS_REVIEW_RECEIPT,
                    )
                )
                for gap in candidate.gaps:
                    if gap == candidate.target_interface.get("qualification_blocker"):
                        # The attributed negative finding already has a status row and a real file.
                        continue
                    statuses.append(_status(run, candidate, "completeness", "incomplete", gap))
                    package.gap("evidence_availability", gap, run, candidate)
        assessments = [row.pop("computational_review") for row in candidates]
        document = {"schema_version": 1, "archive_revision": review.revision, "candidates": assessments}
        package.add(ASSESSMENTS_FILE, _json(document).encode("utf-8"), "candidate_assessments")
        candidate_rows = [_clean(row) for row in candidates]
        component_rows = [_clean(row) for row in components]
        package.table(
            "candidates.csv",
            candidate_rows,
            ("candidate_id", "run_id", "original_run_id", "example_id"),
            "candidate_index",
        )
        package.table(
            "molecular_components.csv",
            component_rows,
            ("candidate_id", "component_id", "chain", "role"),
            "component_index",
        )
        requests = [
            _synthesis_request_row(row)
            for row in component_rows if row.get("coding_sequence_file") and row.get("coding_host")
        ]
        if requests:
            package.table(
                _SYNTHESIS_REQUEST_NAME, requests, _SYNTHESIS_REQUEST_COLUMNS,
                "proposed_synthesis_request_draft",
            )
        fasta = []
        for row in component_rows:
            sequence = row.get("aa_seq_tagged")
            if sequence:
                fasta.append(
                    f">{row['candidate_id']}|chain={_safe_name(row['chain'])}|component={row['component_id']}"
                    f"|MW={row['mw_da_tagged']}Da|pI={row['pi_theoretical']}\n"
                    + "\n".join(sequence[i : i + 80] for i in range(0, len(sequence), 80))
                    + "\n"
                )
        if fasta:
            package.add(_TAGGED_FASTA, "".join(fasta).encode("ascii"), "proposed_production_sequences")
        package.table("evidence/evidence_status.csv", statuses, _STATUS_COLUMNS, "evidence_status")
        for stage, rows in metrics.items():
            package.table(
                f"evidence/{stage}_metrics.csv",
                rows,
                ("run_id", "candidate_id", "source", "status", "blocker", "metric", "value", "unit", "threshold"),
                "recorded_metrics",
            )
        package.table(
            "evidence/experimental_records.csv",
            experiments,
            ("run_id", "candidate_id", "scope", "status", "source", "field", "value"),
            "experimental_records",
        )
        for method, rows in sorted(methods.items()):
            name = f"{_safe_name(method)}-{_digest(method.encode())[:10]}.csv"
            package.table(f"evidence/methods/{name}", rows, _OBS_COLUMNS, "method_evidence")
        locations = {}
        checks = {}
        columns = {}
        exported_on = date.today().isoformat()
        run_index = [(run.id, run.folder.name, run.target, run.disease) for run in review.runs]
        with report_language(language):
            workbook = build_workbook(
                candidate_rows,
                component_rows,
                run_count=len(review.runs),
                revision=review.revision,
                locations=locations,
                brief=instructions,
                checks=checks,
                columns=columns,
            )
            readme = _readme(review, candidate_rows, component_rows, instructions)
            note, cover_length = submission_note(
                candidate_rows,
                package.artifacts,
                locations,
                checks=checks,
                runs=run_index,
                title=title,
                exported_on=exported_on,
                revision=review.revision,
                brief=instructions,
            )
        package.add("Lab-Submission.xlsx", workbook, "laboratory_workbook")
        package.add("README.md", readme, "package_guide")
        package.add(NOTE_NAME, note, "submission_note")
        # Use the actual seekable stream position, independent of ZIP headers and UTF-8 lengths.
        note_start = stream.tell() - len(note)
        stream.seek(note_start)
        if stream.read(len(note)) != note:
            raise ValueError("The wet lab handoff archive could not be verified.")
        package.add(
            SUMMARY_NAME,
            render_summary(
                candidate_rows,
                [*package.artifacts, {"path": GUIDE_NAME, "kind": "recipient_guide"}],
                title=title,
                studies=[run.disease for run in review.runs],
                revision=review.revision,
                language=language,
                locations=locations,
                brief=instructions,
                exported_on=exported_on,
            ),
            "handoff_summary",
        )
        # The guide is the last manifest row. It can check all preceding bytes without hashing itself.
        manifest_prefix = _csv(package.artifacts, _ARTIFACT_COLUMNS)
        package.add(
            GUIDE_NAME,
            render_guide(
                candidate_rows,
                package.artifacts,
                locations,
                package.blocks,
                table_rows=package.table_rows,
                brief=instructions,
                checks=checks,
                columns=columns,
                runs=run_index,
                title=title,
                revision=review.revision,
                language=language,
                exported_on=exported_on,
                manifest_prefix=manifest_prefix,
            ),
            "recipient_guide",
        )
        archive.writestr("artifacts.csv", _csv(package.artifacts, _ARTIFACT_COLUMNS))
    _validate_zip(output, package.artifacts)
    review.unchanged()
    return note_start, len(note), cover_length


def create_package(
    review: Review,
    ids: list[str],
    output: Path,
    *,
    title: str,
    review_layout: bool,
    benchmarks: bool,
    language: str,
    brief: dict | None = None,
    coding_host: str = "ecoli",
    coding_excluded_sites: list[str] | None = None,
) -> tuple[int, int, int]:
    """Publish a verified handoff ZIP without replacing an existing output."""
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Preserving existing handoff output: {output.name}")
    with tempfile.NamedTemporaryFile(prefix=".wet-lab-handoff-", suffix=".tmp", dir=output.parent,
                                     delete=False) as temporary:
        staged = Path(temporary.name)
    try:
        note = _create_package_staged(
            review, ids, staged, title=title, review_layout=review_layout,
            benchmarks=benchmarks, language=language, brief=brief, coding_host=coding_host,
            coding_excluded_sites=coding_excluded_sites,
        )
        # A hard link publishes the complete file atomically and fails if output appeared meanwhile.
        os.link(staged, output)
        return note
    finally:
        staged.unlink(missing_ok=True)
