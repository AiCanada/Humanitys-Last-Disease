"""Acquire the original Tox21 assay deposits and prepare the offline reference."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import sqlite3
import tempfile
import time
import zipfile
from collections import Counter, defaultdict
from collections.abc import Callable
from contextlib import closing
from email.message import Message
from functools import lru_cache
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
BULK = "https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data"
_CHUNK = 180
_MAX_CSV = 96 * 1024 * 1024
_Pin = tuple[str, str, str, int]
_Canonicalizer = Callable[[str], str | None]


class InstallError(ValueError):
    """A reference source failed to meet the pinned release contract."""


def _download(request: Request, limit: int, *, range_header: str = "") -> tuple[bytes, Message]:
    for attempt in range(4):
        try:
            with urlopen(request, timeout=90) as response:
                if range_header and (response.status != 206 or response.headers.get("Content-Range") != range_header):
                    raise InstallError("The PubChem archive did not return the requested byte range.")
                data = response.read(limit + 1)
                if len(data) > limit:
                    raise InstallError("The downloaded PubChem source exceeded its size limit.")
                return data, response.headers
        except HTTPError as exc:
            if attempt == 3 or exc.code not in {408, 429, 500, 502, 503, 504}:
                raise
        except (TimeoutError, URLError):
            if attempt == 3:
                raise
        time.sleep(2 ** attempt)
    raise AssertionError("download retry loop exhausted")


class _RangeFile(io.RawIOBase):
    """Allow zipfile to read individual assay members from an NCBI bulk archive."""

    def __init__(self, url: str):
        self.url = url
        _, headers = _download(Request(url, method="HEAD"), 0)
        self.size = int(headers["Content-Length"])
        self.position = 0

    def seek(self, offset: int, whence: int = 0) -> int:
        self.position = (0, self.position, self.size)[whence] + offset
        return self.position

    def tell(self) -> int:
        return self.position

    def read(self, size: int = -1) -> bytes:
        stop = self.size if size < 0 else min(self.position + size, self.size)
        start = self.position
        if stop <= start:
            return b""
        if start < 0 or stop - start > 32 * 1024 * 1024:
            raise InstallError("Invalid member range in a PubChem archive.")
        requested = f"{start}-{stop - 1}"
        data, _ = _download(Request(self.url, headers={"Range": f"bytes={requested}"}), stop - start,
                            range_header=f"bytes {requested}/{self.size}")
        if len(data) != stop - start:
            raise InstallError("Incomplete PubChem archive member.")
        self.position = stop
        return data


def acquire_assays(destination: Path, aids: list[int]) -> None:
    groups = defaultdict(list)
    for aid in aids:
        groups[((aid - 1) // 1000) * 1000].append(aid)
    for offset, requested in groups.items():
        basename = f"{offset + 1:07d}_{offset + 1000:07d}"
        with zipfile.ZipFile(_RangeFile(f"{BULK}/{basename}.zip")) as archive:
            for aid in requested:
                names = [n for n in archive.namelist() if n.split("/")[-1] == f"{aid}.csv.gz"]
                if len(names) != 1:
                    raise InstallError(f"Bulk archive has no unique CSV member for AID {aid}.")
                with archive.open(names[0]) as zipped, gzip.GzipFile(fileobj=zipped) as source:
                    raw = source.read(_MAX_CSV + 1)
                if not 0 < len(raw) <= _MAX_CSV:
                    raise InstallError(f"Invalid size for AID {aid}.")
                (destination / f"{aid}.csv").write_bytes(raw)
                description, _ = _download(Request(f"{PUBCHEM}/assay/aid/{aid}/description/JSON"), 3_000_000)
                (destination / f"{aid}.json").write_bytes(description)


def _source_sids(destination: Path, aids: list[int]) -> list[int]:
    unique = set()
    for aid in aids:
        with (destination / f"{aid}.csv").open(encoding="utf-8", newline="") as source:
            unique.update(int(row["PUBCHEM_SID"]) for row in csv.DictReader(source) if row["PUBCHEM_SID"].isdigit())
    return sorted(unique)


def acquire_substances(destination: Path, sids: list[int]) -> None:
    for start in range(0, len(sids), _CHUNK):
        selected = ",".join(str(sid) for sid in sids[start:start + _CHUNK])
        data, _ = _download(Request(f"{PUBCHEM}/substance/sid/{selected}/record/SDF"), 16 * 1024 * 1024)
        (destination / f"substances-{start // _CHUNK:03d}.sdf").write_bytes(data)


def _sdf_projection(data: bytes) -> bytes:
    """OEChem puts the live export timestamp in the generated second molfile header line."""
    stamp = rb"(?m)(\A|^\$\$\$\$\n)([^\n]*\n  -OEChem-)\d{10}([23]D *)$"
    return re.sub(stamp, rb"\1\g<2>0000000000\3", data.replace(b"\r\n", b"\n"))


def _read(path: Path, limit: int, expected: str | None = None) -> bytes:
    with path.open("rb") as source:
        data = source.read(limit + 1)
    if not 0 < len(data) <= limit:
        raise InstallError(f"Invalid source size for {path.name}.")
    if expected and hashlib.sha256(data).hexdigest() != expected:
        raise InstallError(f"The SHA-256 of {path.name} differs from the pinned release.")
    return data


_NUMERIC = {"Potency": "potency_um", "Fit_CurveClass": "curve_class", "Efficacy": "efficacy_pct"}
_TEXT = {"Phenotype": "phenotype", "Curve_Description": "curve_description", "Analysis Comment": "analysis_comment"}


def _replicate_columns(header: list[str]) -> list[dict[str, int]]:
    indexes = {key: pos for pos, key in enumerate(header)}
    indexes_required = {
        "PUBCHEM_RESULT_TAG", "PUBCHEM_SID", "PUBCHEM_EXT_DATASOURCE_SMILES", "PUBCHEM_ACTIVITY_OUTCOME",
    }
    if len(indexes) != len(header) or not indexes_required.issubset(indexes):
        raise InstallError("The PubChem assay CSV header has missing or duplicate columns.")
    prefix = "Phenotype-Replicate_"
    numbers = sorted(int(k.removeprefix(prefix)) for k in header if k.startswith(prefix))
    if not numbers or numbers != list(range(1, len(numbers) + 1)):
        raise InstallError("Expected consecutively numbered PubChem replicate fields.")
    try:
        return [{name: indexes[f"{source}-Replicate_{i}"] for source, name in (_NUMERIC | _TEXT).items()}
                for i in numbers]
    except KeyError as exc:
        raise InstallError("PubChem replicate columns are incomplete.") from exc


def _replicates(row: list[str], columns: list[dict[str, int]]) -> list[dict]:
    result = []
    for n, fields in enumerate(columns, 1):
        values = {}
        for key, pos in fields.items():
            if pos >= len(row) or not row[pos]:
                continue
            value = row[pos]
            if key in _NUMERIC.values():
                value = float(value)
                if not math.isfinite(value):
                    raise InstallError("Nonfinite value in the PubChem assay deposit.")
            values[key] = value
        if values:
            result.append({"replicate": n, **values})
    return result


def _import_assay(connection: sqlite3.Connection, directory: Path, aid: int, pin: _Pin,
                  keys: dict[int, set[str | None]], canonicalize: _Canonicalizer) -> None:
    csv_sha, description_sha, revision, expected_rows = pin
    description = json.loads(_read(directory / f"{aid}.json", 3_000_000, description_sha))
    assay = description["PC_AssayContainer"][0]["assay"]["descr"]
    source_version = f"{assay['aid']['version']}.{assay['revision']}"
    if assay["aid"]["id"] != aid or source_version != revision or not assay["name"]:
        raise InstallError(f"The source identity or revision for AID {aid} differs from the release.")
    data = _read(directory / f"{aid}.csv", _MAX_CSV, csv_sha)
    reader = csv.reader(io.TextIOWrapper(io.BytesIO(data), encoding="utf-8", newline=""), strict=True)
    header = next(reader)
    columns = _replicate_columns(header)
    sid_pos = header.index("PUBCHEM_SID")
    graph_pos = header.index("PUBCHEM_EXT_DATASOURCE_SMILES")
    outcome_pos = header.index("PUBCHEM_ACTIVITY_OUTCOME")
    tag_pos = header.index("PUBCHEM_RESULT_TAG")
    saw_units = False
    count = 0
    for row in reader:
        tag = row[tag_pos]
        if tag == "RESULT_UNIT":
            saw_units = all(row[fields["potency_um"]] == "MICROMOLAR" and row[fields["efficacy_pct"]] == "PERCENT"
                            for fields in columns)
        if tag.startswith("RESULT_"):
            continue
        if not saw_units or not tag.isdigit() or len(row) > len(header):
            raise InstallError(f"Invalid data row or replicate units in AID {aid}.")
        sid = int(row[sid_pos])
        outcome = row[outcome_pos]
        if sid <= 0 or outcome not in {"Active", "Inactive", "Inconclusive"}:
            raise InstallError(f"Unrecognised deposited identity or activity outcome in AID {aid}.")
        keys[sid].add(canonicalize(row[graph_pos]))
        values = json.dumps(_replicates(row, columns), separators=(",", ":"), allow_nan=False)
        connection.execute("INSERT INTO incoming VALUES (?,?,?,?)", (aid, sid, outcome, values))
        count += 1
    if count != expected_rows:
        raise InstallError(f"Row count for AID {aid} differs from the pinned release.")
    connection.execute("INSERT INTO assays VALUES (?,?,?,?,?)", (aid, revision, csv_sha, assay["name"], count))


def _substances(directory: Path, sids: list[int], canonicalize: _Canonicalizer,
                expected_digest: str) -> dict[int, str | None]:
    """Read exact deposited SID graphs. Every SID and shard must be accounted for."""
    from rdkit import Chem

    digest = hashlib.sha256()
    keys = {}
    for start in range(0, len(sids), _CHUNK):
        data = _sdf_projection(_read(directory / f"substances-{start // _CHUNK:03d}.sdf", 16 * 1024 * 1024))
        digest.update(data)
        expected = set(sids[start:start + _CHUNK])
        # Inspect SID even when RDKit cannot parse the mol block. Such samples remain excluded.
        records = data.split(b"$$$$\n")
        if records[-1].strip():
            raise InstallError("Truncated PubChem substance SDF.")
        for record in records[:-1]:
            match = re.search(rb"(?m)^> <PUBCHEM_SUBSTANCE_ID>\n([0-9]+)\n", record)
            if not match:
                raise InstallError("A substance record is missing its PubChem SID.")
            sid = int(match[1])
            if sid not in expected or sid in keys:
                raise InstallError("A PubChem SDF record has a duplicate or unexpected SID.")
            expected.remove(sid)
            end = record.find(b"\nM  END\n")
            key = None
            if end != -1:
                molecule = Chem.MolFromMolBlock(record[:end + 8].decode("utf-8"), strictParsing=True)
                if (molecule is not None and not molecule.GetStereoGroups() and molecule.GetNumAtoms() > 0
                        and not any(atom.HasQuery() or atom.GetAtomicNum() == 0 for atom in molecule.GetAtoms())
                        and not any(bond.HasQuery() for bond in molecule.GetBonds())):
                    key = canonicalize(Chem.MolToSmiles(molecule, isomericSmiles=True))
            keys[sid] = key
        if expected:
            raise InstallError("The PubChem substance shard is missing a requested SID.")
    if digest.hexdigest() != expected_digest:
        raise InstallError("The deposited substance structures differ from the pinned release.")
    return keys


def _build(database: Path, directory: Path, pins: dict[int, _Pin], substance_sha: str, release: str) -> dict:
    import rdkit
    from rdkit import rdBase

    from rfproteina.disease import tox21_reference as ref

    canonicalize = lru_cache(maxsize=32768)(ref.structure_key)
    keys = defaultdict(set)
    with closing(sqlite3.connect(database)) as conn, conn, rdBase.BlockLogs():
        conn.executescript(ref.SCHEMA)
        conn.execute("CREATE TEMP TABLE incoming(aid INT,sid INT,outcome TEXT,"
                     "replicates_json TEXT,PRIMARY KEY(aid,sid))")
        for aid, pin in sorted(pins.items()):
            _import_assay(conn, directory, aid, pin, keys, canonicalize)
        deposited = _substances(directory, sorted(keys), canonicalize, substance_sha)
        exclusions = Counter()
        for sid, assay_forms in sorted(keys.items()):
            key = deposited.get(sid)
            if not key:
                exclusions["missing_or_unsupported_substance_graph"] += 1
            elif None in assay_forms:
                exclusions["missing_or_unsupported_assay_graph"] += 1
            elif assay_forms != {key}:
                exclusions["conflicting_graphs"] += 1
            else:
                conn.execute("INSERT INTO samples VALUES (?,?)", (sid, key))
        conn.execute("INSERT INTO observations SELECT i.* FROM incoming i JOIN samples s ON i.sid=s.sid")
        coverage = {
            "assays": len(pins), "source_rows": conn.execute("SELECT count(*) FROM incoming").fetchone()[0],
            "source_sids": len(keys), "matched_sids": len(keys) - sum(exclusions.values()),
            "matched_rows": conn.execute("SELECT count(*) FROM observations").fetchone()[0],
            "matched_structures": conn.execute("SELECT count(DISTINCT structure_key) FROM samples").fetchone()[0],
            "excluded_sids_by_reason": dict(exclusions),
            "matched_rows_by_aid": dict(conn.execute("SELECT aid,count(*) FROM observations GROUP BY aid ORDER BY 1")),
        }
        metadata = {"reference_version": release, "rdkit_version": rdkit.__version__,
                    "coverage": json.dumps(coverage, sort_keys=True), "substance_projection_sha256": substance_sha}
        conn.executemany("INSERT INTO metadata VALUES (?,?)", sorted(metadata.items()))
        conn.execute("INSERT INTO metadata VALUES ('content_sha256',?)", (ref.content_digest(conn),))
        if (conn.execute("PRAGMA integrity_check").fetchone() != ("ok",)
                or conn.execute("PRAGMA foreign_key_check").fetchone()):
            raise InstallError("The staged Tox21 SQLite index did not pass validation.")
        if not coverage["matched_rows"]:
            raise InstallError("No PubChem assay rows could be attributed to a tested structure.")
    return {"reference_version": release, **coverage}


def _verify_controls(database: Path) -> None:
    """These two real fluorescent signals had different depositor conclusions; the third had no fit."""
    with closing(sqlite3.connect(database)) as conn:
        for sid, outcome, potency in ((144203936, "Active", 10), (144204354, "Inconclusive", 14.1254),
                                      (144205123, "Inactive", None)):
            row = conn.execute("SELECT outcome,replicates_json FROM observations WHERE aid=720681 AND sid=?",
                               (sid,)).fetchone()
            if not row or row[0] != outcome:
                raise InstallError(f"The native control for SID {sid} failed source replay.")
            replicates = json.loads(row[1])
            if not replicates or replicates[0].get("potency_um") != potency:
                raise InstallError(f"The native control for SID {sid} has the wrong concentration.")
        if conn.execute("SELECT 1 FROM observations WHERE aid=1224835 AND sid=144205123").fetchone():
            raise InstallError("The absent luciferase observation for the sulfate control was incorrectly reported.")


def install(target: Path, *, sources: Path | None = None) -> dict:
    import rdkit

    from rfproteina.disease.tox21_release import ASSAY_PINS, INDEX_CONTENT_SHA256, RELEASE, SUBSTANCE_SHA256

    supported_sha = INDEX_CONTENT_SHA256.get(rdkit.__version__)
    if not supported_sha:
        raise InstallError(f"This Tox21 reference has no verified index digest for RDKit {rdkit.__version__}.")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".tox21-staging-", dir=target.parent) as temporary:
        staging = Path(temporary)
        if sources is None:
            sources = staging / "sources"
            sources.mkdir()
            aids = sorted(ASSAY_PINS)
            acquire_assays(sources, aids)
            for aid, pin in ASSAY_PINS.items():
                _read(sources / f"{aid}.csv", _MAX_CSV, pin[0])
            acquire_substances(sources, _source_sids(sources, aids))
        database = staging / "index.sqlite3"
        report = _build(database, sources, ASSAY_PINS, SUBSTANCE_SHA256, RELEASE)
        _verify_controls(database)
        with closing(sqlite3.connect(database)) as conn:
            checksum = conn.execute("SELECT value FROM metadata WHERE name='content_sha256'").fetchone()
            if checksum != (supported_sha,):
                raise InstallError("The staged Tox21 content differs from the verified release.")
        with database.open("rb") as file:
            os.fsync(file.fileno())
        # Close SQLite first. On Windows a concurrent reader can briefly delay replacement.
        for attempt in range(6):
            try:
                os.replace(database, target)
                break
            except PermissionError:
                if attempt == 5:
                    raise
                time.sleep(0.1 * (attempt + 1))
        if os.name == "posix":
            descriptor = os.open(target.parent, os.O_RDONLY | os.O_DIRECTORY)
            try:
                os.fsync(descriptor)
            finally:
                os.close(descriptor)
        return report
