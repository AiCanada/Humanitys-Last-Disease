"""Witness the permitted changes to scientific files in a new saved generation."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
from functools import lru_cache
from pathlib import Path

from rfproteina.disease.publish import scrub_for_upload
from rfproteina.utils.metrics_files import (
    PRIMARY,
    RECEIPT,
    csv_records,
    file_sha256,
    file_version,
    job_tables,
    verified_receipt,
)

FILENAME = "archive_redaction.json"
VERSION = 1
AUTHOR_ITEM = re.compile(r"^(_entry\.author[ \t]+)(\S.*?)[ \t]*$", re.MULTILINE)
CIF_SUFFIXES = (".cif", ".mmcif", ".cif.gz", ".cif.gzip", ".cif.zst", ".mmcif.gz", ".mmcif.zst")
_PATH_COLUMNS = {
    "designed_structure_path",
    "refolded_structure_path",
    "input_json_path",
    "output_base_dir",
    "dataset_name",
    "ckpt_path",
    "oracle_ckpt_path",
    "oracle_input_path",
    "oracle_output_path",
    "confidence_json_path",
}


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _regular(root: Path, path: Path) -> bool:
    try:
        return path.is_file() and path.resolve(strict=True) == path and path.is_relative_to(root)
    except (OSError, RuntimeError):
        return False


def redact_cif_author(text: str) -> str:
    """Preserve the original serialization apart from the singleton author item."""
    if "_entry.author" not in text:
        return text
    changed = AUTHOR_ITEM.sub(r"\1.", text)
    if changed == text:
        return text
    try:
        return (
            changed if _cif_content(text, require_atoms=False) == _cif_content(changed, require_atoms=False) else text
        )
    except (ValueError, RuntimeError, ImportError):
        return text


def _cif_content(text: str, *, require_atoms: bool = True) -> tuple:
    import gemmi

    block = gemmi.cif.read_string(text).sole_block()
    categories = {}
    for name in block.get_mmcif_category_names():
        fields = block.get_mmcif_category(name)
        if name.lower() == "_entry.":
            fields = {key: value for key, value in fields.items() if key.lower() != "author"}
        if fields:
            categories[name] = fields
    if require_atoms and not categories.get("_atom_site.", {}).get("label_asym_id"):
        raise ValueError("Structure has no labelled atoms.")
    return block.name, categories


def _metric_content_unchanged(before: bytes, after: bytes) -> bool:
    """A scrubbed path may change; all other CSV cells must be identical."""
    try:
        with (
            io.StringIO(before.decode("utf-8-sig"), newline="") as left,
            io.StringIO(after.decode("utf-8-sig"), newline="") as right,
        ):
            originals, archived = csv_records(left), csv_records(right)
            header = next(originals)
            if header != next(archived) or len(set(header)) != len(header) or not all(header):
                return False
            for original, changed in zip(originals, archived, strict=True):
                if len(original) != len(header) or len(changed) != len(header):
                    return False
                for name, old, new in zip(header, original, changed, strict=True):
                    locator = name in _PATH_COLUMNS or name.rsplit(".", 1)[-1] in _PATH_COLUMNS
                    if old != new and (not locator or scrub_for_upload(old) != new):
                        return False
    except (ValueError, OSError, csv.Error, StopIteration):
        return False
    return True


def _screen_content_unchanged(before: bytes, after: bytes) -> bool:
    """A redacted locator can move while saved method and candidate data stay identical."""
    try:
        left = json.loads(before, object_pairs_hook=_unique)
        right = json.loads(after, object_pairs_hook=_unique)
    except (ValueError, RecursionError):
        return False

    def equivalent(old: object, new: object, field: str = "") -> bool:
        if type(old) is not type(new):
            return False
        if isinstance(old, dict):
            return old.keys() == new.keys() and all(equivalent(old[key], new[key], key) for key in old)
        if isinstance(old, list):
            return len(old) == len(new) and all(equivalent(a, b, field) for a, b in zip(old, new, strict=False))
        if old == new:
            return True
        locator = field in _PATH_COLUMNS or field in {
            "path",
            "file",
            "directory",
            "source",
            "input",
            "output",
            "metrics_file",
        }
        return (
            isinstance(old, str)
            and (locator or field.endswith(("_path", "_file", "_directory")))
            and scrub_for_upload(old) == new
        )

    return equivalent(left, right)


def _metrics_sources(root: Path) -> dict[Path, dict]:
    """Only a publication which verified before redaction can supply a receipt bridge."""
    sources = {}
    for directory in (root / "inference_metrics", root / "evaluation_metrics"):
        primary, receipt_path = directory / PRIMARY, directory / RECEIPT
        files = {path for path in (*directory.glob("*.csv"), *job_tables(directory)) if _regular(root, path)}
        if not files:
            continue
        receipt_hash = ""
        blocker = "metrics_receipt_absent"
        try:
            if _regular(root, receipt_path):
                receipt_hash = file_sha256(receipt_path)
                blocker = "metrics_provenance_unreadable"
                if _regular(root, primary):
                    receipt, blocker = verified_receipt(directory, file_sha256(primary), allow_archive_redaction=False)
                    if receipt is not None and not blocker:
                        reports = {directory / name: digest for name, digest in receipt.reports.items()}
                        if any(
                            not _regular(root, path) or file_sha256(path) != digest for path, digest in reports.items()
                        ):
                            blocker = "metrics_provenance_mismatch"
                        if file_sha256(receipt_path) != receipt_hash:
                            blocker = "metrics_provenance_mismatch"
        except (OSError, ValueError):
            blocker = "metrics_provenance_unreadable"
        for path in files:
            sources[path] = {
                "receipt": receipt_path.relative_to(root).as_posix(),
                "receipt_sha256": receipt_hash,
                "source_publication_blocker": blocker or "",
            }
        if receipt_path in files:
            sources[receipt_path] = {"receipt_sha256": receipt_hash, "source_publication_blocker": blocker or ""}
    return sources


def capture(root: Path, scrub_limit: int) -> dict[str, dict]:
    """Inspect the copied source snapshot before any archive text is rewritten."""
    from rfproteina.disease.screen import _design_text

    root = root.resolve()
    metrics = _metrics_sources(root)
    witnesses = {}
    for path in sorted(root.rglob("*")):
        if not _regular(root, path):
            continue
        cif = path.name.lower().endswith(CIF_SUFFIXES)
        screen_record = path == root / "screen.json" or (
            path.name == "screen_result.json" and "binder_refolds" in path.parts
        )
        if not cif and path not in metrics and not screen_record:
            continue
        try:
            before = path.stat()
            digest = file_sha256(path)
            entry = {
                "original_sha256": digest,
                "original_mtime_ns": before.st_mtime_ns,
                "kind": "cif",
                "verified": False,
            }
            expected = digest
            if cif:
                text = _design_text(path)
                if text:
                    changed = (
                        redact_cif_author(text)
                        if path.suffix.lower() == ".cif" and before.st_size <= scrub_limit
                        else text
                    )
                    entry["original_text_sha256"] = _sha(text.encode("utf-8"))
                    entry["archived_text_sha256"] = _sha(changed.encode("utf-8"))
                    if changed != text:
                        expected = entry["archived_text_sha256"]
                    try:
                        original_content = _cif_content(text)
                        entry["verified"] = changed == text or original_content == _cif_content(changed)
                    except (RuntimeError, ValueError, ImportError):
                        entry["blocker"] = "source_structure_unverified"
                else:
                    entry["blocker"] = "source_structure_unreadable"
            elif screen_record:
                entry["kind"] = "screen_record"
                # The archived record digest binds any pre-existing observations
                # to the source snapshot, even when an input checksum was stale.
                if before.st_size <= scrub_limit:
                    raw = path.read_bytes()
                    changed = scrub_for_upload(raw.decode("utf-8")).encode("utf-8")
                    expected = _sha(changed)
                    entry["verified"] = _screen_content_unchanged(raw, changed)
                else:
                    entry["verified"] = True  # The archive leaves this file's bytes alone.
            elif path.name == RECEIPT:
                entry.update(kind="aggregation_receipt", **metrics[path])
                entry["verified"] = not entry["source_publication_blocker"]
            else:
                entry.update(kind="metrics", **metrics[path])
                entry["verified"] = not entry["source_publication_blocker"]
                if before.st_size <= scrub_limit:
                    raw = path.read_bytes()
                    changed = scrub_for_upload(raw.decode("utf-8")).encode("utf-8")
                    if _sha(raw) != digest or not _metric_content_unchanged(raw, changed):
                        entry.update(verified=False, blocker="scientific_metric_redaction_unverified")
                    expected = _sha(changed)
            if file_sha256(path) != digest or path.stat().st_mtime_ns != before.st_mtime_ns:
                continue
            witnesses[path.relative_to(root).as_posix()] = {**entry, "archived_sha256": expected}
        except (OSError, ValueError, RuntimeError, ImportError):
            continue
    return witnesses


def finish(root: Path, run_id: str, witnesses: dict[str, dict]) -> dict:
    """Confirm the predicted transformations against the actual archived bytes."""
    root = root.resolve()
    files = {}
    for name, entry in witnesses.items():
        path = root / name
        try:
            if not _regular(root, path):
                continue
            actual = file_sha256(path)
            verified = entry["verified"] and actual == entry["archived_sha256"]
            if "receipt" in entry and entry["receipt_sha256"]:
                verified = verified and file_sha256(root / entry["receipt"]) == entry["receipt_sha256"]
            files[name] = {
                **entry,
                "archived_sha256": actual,
                "verified": verified,
                "archived_mtime_ns": path.stat().st_mtime_ns,
                "transformation": "unchanged"
                if entry["original_sha256"] == actual
                else (
                    "cif_author"
                    if entry["kind"] == "cif"
                    else "metric_paths"
                    if entry["kind"] == "metrics"
                    else "text_redaction"
                ),
            }
        except OSError:
            continue
    return {
        "version": VERSION,
        "run_id": run_id,
        "generation_sha256": file_sha256(root / "generation.json"),
        "files": files,
    }


def _unique(pairs: list[tuple]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate redaction receipt fields.")
    return result


@lru_cache(maxsize=32)
def _bound_receipt(path: Path, version: tuple, metadata: Path, metadata_version: tuple) -> dict:
    payload = json.loads(path.read_bytes(), object_pairs_hook=_unique)
    raw = metadata.read_bytes()
    record = json.loads(raw, object_pairs_hook=_unique)
    if (
        file_version(path.stat()) != version
        or file_version(metadata.stat()) != metadata_version
        or payload["version"] != VERSION
        or not isinstance(record["run_id"], str)
        or not record["run_id"]
        or payload["run_id"] != record["run_id"]
        or payload["generation_sha256"] != _sha(raw)
    ):
        raise ValueError("The archive redaction receipt does not match the saved run.")
    return payload


@lru_cache(maxsize=512)
def _stable_sha(path: Path, version: tuple) -> str:
    digest = file_sha256(path)
    if file_version(path.stat()) != version:
        raise ValueError("The archive file changed while it was being read.")
    return digest


def _current_sha(path: Path) -> str:
    return _stable_sha(path, file_version(path.stat()))


def archived_entry(root: Path, path: Path, current: str, kind: str) -> dict | None:
    """Find one exact archived file in its own versioned, run-bound receipt."""
    try:
        root, path = root.absolute(), path.absolute()
        receipt_path, record_path = root / FILENAME, root / "generation.json"
        if not all(_regular(root, p) for p in (path, receipt_path, record_path)):
            return None
        receipt = _bound_receipt(
            receipt_path, file_version(receipt_path.stat()), record_path, file_version(record_path.stat())
        )
        entry = receipt["files"][path.relative_to(root).as_posix()]
        if (
            entry["kind"] != kind
            or entry["archived_sha256"] != current
            or _current_sha(path) != current
            or not re.fullmatch(r"[0-9a-f]{64}", entry["original_sha256"])
        ):
            return None
        return entry
    except (OSError, ValueError, KeyError, AttributeError, TypeError, RuntimeError):
        return None


def verified_entry(root: Path, path: Path, current: str, kind: str) -> dict | None:
    """Accept only a transformation which preserved a validated source."""
    entry = archived_entry(root, path, current, kind)
    transforms = {
        "cif": {"unchanged", "cif_author"},
        "metrics": {"unchanged", "metric_paths"},
        "aggregation_receipt": {"unchanged"},
    }
    if not entry or entry.get("verified") is not True or entry.get("transformation") not in transforms.get(kind, set()):
        return None
    if kind == "metrics":
        aggregation = root.absolute() / entry["receipt"]
        directory = path.absolute().parent
        if directory.name == "individual_job_results":
            directory = directory.parent
        try:
            if aggregation != directory / RECEIPT or not _regular(root.absolute(), aggregation):
                return None
            if _current_sha(aggregation) != entry["receipt_sha256"]:
                return None
        except (OSError, ValueError, KeyError, TypeError):
            return None
    return entry


def publication_blocker(directory: Path, primary_digest: str) -> str | None:
    """An originally invalid receipt must stay invalid after a scrubbed path happens to match it."""
    root, path, receipt = directory.parent, directory / PRIMARY, directory / RECEIPT
    if not (root / FILENAME).is_file():
        return None
    try:
        old_receipt = archived_entry(root, receipt, _current_sha(receipt), "aggregation_receipt")
        entry = archived_entry(root, path, primary_digest, "metrics")
        if old_receipt and entry and entry.get("receipt_sha256") == old_receipt["original_sha256"]:
            return entry.get("source_publication_blocker") or (
                None if entry.get("verified") else "metrics_provenance_mismatch"
            )
    except (OSError, ValueError):
        pass
    return None


def digest_matches(
    root: Path,
    path: Path,
    recorded: object,
    current: str | None,
    *,
    decoded: bool = False,
    record_path: Path | None = None,
) -> bool:
    """Compare a saved structural checksum, allowing a verified archive author redaction."""
    if not isinstance(recorded, str) or current is None:
        return False
    if not (root / FILENAME).is_file():
        return recorded.lower() == current
    try:
        raw = _current_sha(path) if decoded else current
        entry = archived_entry(root, path, raw, "cif")
        evidence = record_path or root / "screen.json"
        old_record = (
            archived_entry(root, evidence, _current_sha(evidence), "screen_record") if evidence.is_file() else None
        )
    except (OSError, ValueError):
        return False
    if entry and old_record:
        # The same saved observation must match the bytes it was originally
        # measured against, even if redaction accidentally produced its digest.
        return bool(
            entry.get("verified")
            and old_record.get("verified")
            and (
                entry.get("archived_text_sha256") == current and entry.get("original_text_sha256") == recorded.lower()
                if decoded
                else entry["original_sha256"] == recorded.lower()
            )
        )
    if recorded.lower() == current:
        return True
    if not entry or entry.get("verified") is not True:
        return False
    return (
        entry.get("archived_text_sha256") == current and entry.get("original_text_sha256") == recorded.lower()
        if decoded
        else entry["original_sha256"] == recorded.lower()
    )
