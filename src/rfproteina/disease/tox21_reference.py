"""Shared storage and chemical identity contract for the local Tox21 assay reference."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path

from rfproteina.disease import ligand_inputs
from rfproteina.disease.screening_tools import data_dir

KEY = "tox21_interference"
SCHEMA_VERSION = 1
ASSAYS = {
    1224835: "Firefly luciferase inhibition",
    720678: "HEK293 cells, blue fluorescence (460 nm)",
    720680: "HEK293 cells, green fluorescence (535 nm)",
    720679: "HEK293 cells, red fluorescence (590 nm)",
    720681: "HEK293 cell-free medium, blue fluorescence (460 nm)",
    720682: "HEK293 cell-free medium, green fluorescence (535 nm)",
    720683: "HEK293 cell-free medium, red fluorescence (590 nm)",
    720687: "HepG2 cells, blue fluorescence (460 nm)",
    720675: "HepG2 cells, green fluorescence (535 nm)",
    720674: "HepG2 cells, red fluorescence (590 nm)",
    720685: "HepG2 cell-free medium, blue fluorescence (460 nm)",
    720686: "HepG2 cell-free medium, green fluorescence (535 nm)",
    720684: "HepG2 cell-free medium, red fluorescence (590 nm)",
}

SCHEMA = """
PRAGMA user_version=1;
PRAGMA foreign_keys=ON;
CREATE TABLE metadata (
    name TEXT PRIMARY KEY NOT NULL,
    value TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE assays (
    aid INTEGER PRIMARY KEY,
    revision TEXT NOT NULL,
    source_sha256 TEXT NOT NULL,
    title TEXT NOT NULL,
    row_count INTEGER NOT NULL CHECK (row_count > 0)
);
CREATE TABLE samples (
    sid INTEGER PRIMARY KEY,
    structure_key TEXT NOT NULL
);
CREATE INDEX samples_by_structure ON samples(structure_key);
CREATE TABLE observations (
    aid INTEGER NOT NULL REFERENCES assays(aid),
    sid INTEGER NOT NULL REFERENCES samples(sid),
    outcome TEXT NOT NULL,
    replicates_json TEXT NOT NULL,
    PRIMARY KEY (aid, sid)
) WITHOUT ROWID;
CREATE INDEX observations_by_sample ON observations(sid);
"""


def index_path() -> Path:
    return data_dir(KEY, "index.sqlite3")


def structure_key(smiles: str) -> str | None:
    """Canonicalize the complete deposited graph, retaining components, isotopes, charge and stereo."""
    from rdkit import Chem

    if not isinstance(smiles, str) or not 0 < len(smiles) <= 4096:
        return None
    try:
        molecule = ligand_inputs.parse_nominated_smiles(smiles, Chem, remove_hs=True)
        if molecule is None or not 0 < molecule.GetNumAtoms() <= 512 or molecule.GetStereoGroups():
            return None
        for atom in molecule.GetAtoms():
            if atom.GetAtomicNum() == 0 or atom.HasQuery():
                return None
            # Atom mapping identifies source positions and does not change the chemical form.
            atom.SetAtomMapNum(0)
        return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
    except (ValueError, RuntimeError, OverflowError):
        return None


def content_digest(connection: sqlite3.Connection) -> str:
    """Hash the logical payload in primary-key order, independent of SQLite file layout."""
    digest = hashlib.sha256()
    for name, query in (
        ("metadata", "SELECT name,value FROM metadata WHERE name != 'content_sha256' ORDER BY name"),
        ("assays", "SELECT aid,revision,source_sha256,title,row_count FROM assays ORDER BY aid"),
        ("samples", "SELECT sid,structure_key FROM samples ORDER BY sid"),
        ("observations", "SELECT aid,sid,outcome,replicates_json FROM observations ORDER BY aid,sid"),
    ):
        digest.update(name.encode("ascii") + b"\n")
        for row in connection.execute(query):
            encoded = json.dumps(list(row), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
            digest.update(encoded.encode("utf-8") + b"\n")
    return digest.hexdigest()
