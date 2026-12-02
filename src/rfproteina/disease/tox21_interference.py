"""Find deposited optical and luciferase counterscreen observations for an exact molecular form."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import sqlite3
import stat
from collections.abc import Iterator
from contextlib import closing, contextmanager
from dataclasses import dataclass
from importlib.util import find_spec
from pathlib import Path

from rfproteina.disease import corpus_provenance, ligand_admet, ligand_inputs, tox21_reference, tox21_release
from rfproteina.disease.catalogue_screen import InputError, local_file

METHOD_ID = tox21_reference.KEY
CANDIDATES_FILE = "ligand_candidates.tsv"
_INSTALL = "Install the verified Tox21 assay-interference reference with scripts/install_tox21_interference.py."
_CORRUPT = "The local Tox21 reference failed verification. Reinstall the reference before screening."
_verified_file: tuple[tuple, bytes] | None = None


@dataclass(frozen=True)
class Nomination:
    candidate_id: str
    structure: str
    table_sha256: str
    identity_note: str | None


def _candidate_bytes(directory: Path) -> bytes:
    try:
        path = local_file(directory, CANDIDATES_FILE, ligand_admet.MAX_INPUT_BYTES)
        return ligand_inputs.read_regular(path, ligand_admet.MAX_INPUT_BYTES, CANDIDATES_FILE, ValueError)
    except (OSError, ValueError) as error:
        raise InputError("Supply a readable, regular ligand_candidates.tsv with named candidate structures.") from error


def prepare(directory: Path, candidate: str | None = None) -> Nomination:
    """Resolve exactly one named ligand from a bounded, internally consistent table snapshot."""
    raw = _candidate_bytes(directory)
    try:
        rows = ligand_inputs.named_rows_from_bytes(raw, max_rows=ligand_admet.MAX_CANDIDATES)
    except (UnicodeError, csv.Error, ValueError) as error:
        raise InputError("Supply a bounded UTF-8 table with the candidate_id and smiles columns.") from error
    if candidate is not None:
        if not isinstance(candidate, str) or not ligand_admet.valid_candidate_id(candidate):
            raise InputError("Choose a named ligand from the candidate table.")
        rows = list(ligand_inputs.nominated_rows(rows, candidate))
    if not rows:
        raise InputError("The candidate table contains no matching named ligand.")
    if len(rows) > 1:
        if candidate is None:
            raise InputError("Choose one named ligand for Tox21 screening in this multi-candidate run.")
        raise InputError("The candidate ID occurs more than once in the ligand table.")
    row = rows[0]
    if len(row) != 2 or not ligand_admet.valid_candidate_id(row[0]):
        raise InputError("The selected candidate requires a valid ID and one complete SMILES.")
    try:
        from rdkit import Chem

        key = tox21_reference.structure_key(row[1])
    except ImportError as error:
        raise InputError("Install RDKit to verify the nominated chemical structure.") from error
    if key is None:
        raise InputError("The selected candidate requires a supported molecular graph in SMILES.")
    stereo = Chem.FindPotentialStereo(Chem.MolFromSmiles(key))
    unspecified = any(center.specified != Chem.StereoSpecified.Specified for center in stereo)
    note = ("Some stereochemistry is unspecified in the matched structures. "
            "The observations apply only to the form recorded by the source.") if unspecified else None
    return Nomination(row[0], key, hashlib.sha256(raw).hexdigest(), note)


def _stamp(path: Path) -> tuple:
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode) or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
        raise InputError(_CORRUPT)
    with path.open("rb") as stream:
        if not os.path.samestat(info, os.fstat(stream.fileno())):
            raise InputError("The Tox21 reference changed while opening it. Run the screen again.")
        # The SQLite header also changes on commit on filesystems with coarse timestamps.
        header = stream.read(100)
    return (path, info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns, header)


def _verify(connection: sqlite3.Connection) -> None:
    import rdkit

    if connection.execute("PRAGMA user_version").fetchone() != (tox21_reference.SCHEMA_VERSION,):
        raise InputError(_CORRUPT)
    metadata = dict(connection.execute("SELECT name,value FROM metadata"))
    if metadata.get("rdkit_version") != rdkit.__version__:
        raise InputError("Reinstall the Tox21 reference with the current RDKit version to verify chemical identities.")
    expected_content = tox21_release.INDEX_CONTENT_SHA256.get(rdkit.__version__)
    if expected_content is None:
        versions = ", ".join(sorted(tox21_release.INDEX_CONTENT_SHA256))
        raise InputError(f"Use a validated RDKit version for this Tox21 reference ({versions}).")
    if (metadata.get("reference_version") != tox21_release.RELEASE
            or metadata.get("substance_projection_sha256") != tox21_release.SUBSTANCE_SHA256):
        raise InputError(_CORRUPT)
    expected_assays = {
        (aid, csv_digest, revision, count) for aid, (csv_digest, _, revision, count) in tox21_release.ASSAY_PINS.items()
    }
    observed = set(connection.execute("SELECT aid,source_sha256,revision,row_count FROM assays"))
    if expected_assays != observed or tox21_release.ASSAY_PINS.keys() != tox21_reference.ASSAYS.keys():
        raise InputError(_CORRUPT)
    if connection.execute("PRAGMA quick_check(1)").fetchone() != ("ok",):
        raise InputError(_CORRUPT)
    if metadata.get("content_sha256") != expected_content:
        raise InputError(_CORRUPT)
    if tox21_reference.content_digest(connection) != expected_content:
        raise InputError(_CORRUPT)


@contextmanager
def _reference(*, for_lookup: bool = False) -> Iterator[sqlite3.Connection]:
    """Keep the verified database open for the lookup, including across an atomic replacement."""
    global _verified_file
    path = tox21_reference.index_path().absolute()
    for _ in range(2):
        try:
            before = _stamp(path)
        except FileNotFoundError as error:
            raise InputError(_INSTALL) from error
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)) as connection:
            connection.execute("PRAGMA trusted_schema=OFF")
            cached = _verified_file
            if for_lookup or cached is None or before != cached[0]:
                with path.open("rb") as source:
                    fingerprint = hashlib.file_digest(source, "sha256").digest()
                if cached != (before, fingerprint):
                    _verify(connection)
                cached = before, fingerprint
            if _stamp(path) != before:
                continue
            _verified_file = cached
            yield connection
            return
    raise InputError("The Tox21 reference was replaced while opening it. Run the screen again.")


def installed() -> bool:
    if find_spec("rdkit") is None:
        return False
    try:
        with _reference():
            return True
    except (ImportError, OSError, ValueError, TypeError, sqlite3.Error):
        return False


def _lookup(nomination: Nomination) -> dict:
    with _reference(for_lookup=True) as connection:
        metadata = dict(connection.execute(
            "SELECT name,value FROM metadata WHERE name IN ('reference_version','content_sha256','rdkit_version')"
        ))
        samples = [sid for (sid,) in connection.execute(
            "SELECT sid FROM samples WHERE structure_key=? ORDER BY sid", (nomination.structure,),
        )]
        base = {
            "reference_version": metadata["reference_version"], "reference_content_sha256": metadata["content_sha256"],
            "rdkit_version": metadata["rdkit_version"], "matched_sample_ids": samples,
            "total_conditions": len(tox21_reference.ASSAYS),
        }
        if not samples:
            return {**base, "status": "untested", "observed_conditions": 0,
                    "blocker": "The verified reference has no exact deposited substance match for this chemical form."}
        if nomination.identity_note:
            base["identity_note"] = nomination.identity_note
        assays = {aid: (revision, digest) for aid, revision, digest in connection.execute(
            "SELECT aid,revision,source_sha256 FROM assays"
        )}
        by_assay: dict[int, list[dict]] = {aid: [] for aid in tox21_reference.ASSAYS}
        for aid, sid, outcome, encoded in connection.execute(
            "SELECT o.aid,o.sid,o.outcome,o.replicates_json FROM samples AS s JOIN observations AS o ON s.sid=o.sid "
            "WHERE s.structure_key=? ORDER BY o.aid,o.sid", (nomination.structure,),
        ):
            by_assay[aid].append({"sid": sid, "outcome": outcome, "replicates": json.loads(encoded)})
    conditions = []
    for aid, label in tox21_reference.ASSAYS.items():
        results = by_assay[aid]
        present = {row["sid"] for row in results}
        revision, digest = assays[aid]
        conditions.append({
            "aid": aid, "label": label, "revision": revision, "source_sha256": digest, "observations": results,
            "missing_sample_ids": [sid for sid in samples if sid not in present],
        })
    observed = sum(bool(condition["observations"]) for condition in conditions)
    if not observed:
        return {**base, "conditions": conditions, "observed_conditions": 0, "status": "untested",
                "blocker": "The matched substance has no deposited observation in these thirteen conditions."}
    return {**base, "conditions": conditions, "observed_conditions": observed,
            "status": "partial" if any(condition["missing_sample_ids"] for condition in conditions) else "reported"}


def run(directory: Path, candidate: str | None = None) -> dict:
    receipt = {"method": METHOD_ID, "operation": "native_result_reader",
               "corpus_provenance": corpus_provenance.declare(METHOD_ID)}
    try:
        nomination = prepare(directory, candidate)
        receipt.update(candidate_id=nomination.candidate_id)
        result = _lookup(nomination)
        if hashlib.sha256(_candidate_bytes(directory)).hexdigest() != nomination.table_sha256:
            raise InputError("The candidate table changed during lookup. Run the screen again.")
    except InputError as error:
        return {**receipt, "status": "untested", "blocker": str(error)}
    except (ImportError, OSError, ValueError, TypeError, KeyError, sqlite3.Error):
        return {**receipt, "status": "untested", "blocker": _CORRUPT}
    return {**result, **receipt, "input_sha256": {CANDIDATES_FILE: nomination.table_sha256},
            "candidate_structure_sha256": hashlib.sha256(nomination.structure.encode("ascii")).hexdigest()}
