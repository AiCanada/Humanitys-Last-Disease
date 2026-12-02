"""Verify source-substance matching, source integrity, and transactional activation."""

import csv
import hashlib
import json
import sqlite3
from contextlib import closing

import pytest

from rfproteina.disease import tox21_interference_install as installer
from rfproteina.disease import tox21_release


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def sources(tmp_path):
    from rdkit import Chem

    folder = tmp_path / "sources"
    folder.mkdir()
    aid = 720681
    description = folder / f"{aid}.json"
    description.write_text(json.dumps({"PC_AssayContainer": [{"assay": {"descr": {
        "aid": {"id": aid, "version": 2}, "revision": 1, "name": "Test blue fluorescence",
    }}}]}))
    # Include separate samples with the same structure, a salt mismatch and an empty source graph.
    samples = [(144203936, "CCO", "CCO", "Active", "Fluorescent", "10"),
               (144204354, "CCO", "CCO", "Inconclusive", "Fluorescent", "14.1254"),
               (144205123, "N.Cl", "N.Cl", "Inactive", "Inactive", ""),
               (4, "N", "N.Cl", "Active", "Fluorescent", "10"),
               (5, "", "N", "Inactive", "Inactive", "")]
    table = folder / f"{aid}.csv"
    with table.open("w", newline="") as file:
        writer = csv.writer(file)
        prefix = ["PUBCHEM_RESULT_TAG", "PUBCHEM_SID", "PUBCHEM_EXT_DATASOURCE_SMILES", "PUBCHEM_ACTIVITY_OUTCOME"]
        writer.writerow(prefix + [f"{key}-Replicate_1" for key in
                                  ("Phenotype", "Potency", "Efficacy", "Fit_CurveClass", "Curve_Description",
                                   "Analysis Comment")])
        writer.writerow(["RESULT_UNIT", "", "", "", "", "MICROMOLAR", "PERCENT", "NONE", "", ""])
        for tag, (sid, assay_smiles, _, outcome, phenotype, value) in enumerate(samples, 1):
            writer.writerow([tag, sid, assay_smiles, outcome, phenotype, value, "", "", "", ""])
    sdf = folder / "substances-000.sdf"
    records = []
    for sid, _, deposited, *_ in samples:
        block = Chem.MolToMolBlock(Chem.MolFromSmiles(deposited))
        records.append(f"{block}> <PUBCHEM_SUBSTANCE_ID>\n{sid}\n\n$$$$\n")
    sdf.write_bytes("".join(records).encode())
    pins = {aid: (_sha(table), _sha(description), "2.1", len(samples))}
    return folder, pins, _sha(sdf)


def test_real_reader_with_exact_and_mismatched_forms(tmp_path, sources):
    folder, pins, digest = sources
    db = tmp_path / "built.sqlite3"
    report = installer._build(db, folder, pins, digest, "fixture")
    assert report["matched_rows"] == 3 and report["matched_structures"] == 2
    assert report["excluded_sids_by_reason"] == {"conflicting_graphs": 1, "missing_or_unsupported_assay_graph": 1}
    installer._verify_controls(db)
    with closing(sqlite3.connect(db)) as conn:
        assert conn.execute("SELECT count(*) FROM samples WHERE structure_key='CCO'").fetchone() == (2,)


def test_missing_sid_in_complete_shard_is_an_error(sources):
    folder, _, digest = sources
    with pytest.raises(installer.InstallError, match="missing a requested SID"):
        installer._substances(folder, [4, 5, 8, 144203936, 144204354, 144205123], str, digest)


def test_only_export_timestamps_are_excluded_from_the_substance_pin():
    original = b"42\n  -OEChem-11292605112D\n\n\nM  END\n$$$$\n"
    later = original.replace(b"1129260511", b"1129260522")
    assert installer._sdf_projection(original) == installer._sdf_projection(later)
    assert installer._sdf_projection(original.replace(b"2D", b"3D")) != installer._sdf_projection(later)
    note = b"> <COMMENT>\n  -OEChem-11292605112D\n\n"
    with_note = original.replace(b"$$$$", note + b"$$$$")
    assert note in installer._sdf_projection(with_note)


def test_source_damage_and_interrupted_download_preserve_working_index(tmp_path, sources, monkeypatch):
    import rdkit

    folder, pins, digest = sources
    expected = tmp_path / "independent.sqlite3"
    installer._build(expected, folder, pins, digest, "fixture")
    with closing(sqlite3.connect(expected)) as conn:
        index_hash, = conn.execute("SELECT value FROM metadata WHERE name='content_sha256'").fetchone()
    monkeypatch.setattr(tox21_release, "ASSAY_PINS", pins)
    monkeypatch.setattr(tox21_release, "SUBSTANCE_SHA256", digest)
    monkeypatch.setattr(tox21_release, "RELEASE", "fixture")
    monkeypatch.setattr(tox21_release, "INDEX_CONTENT_SHA256", {rdkit.__version__: index_hash})
    active = tmp_path / "published" / "index.sqlite3"
    installer.install(active, sources=folder)
    initial = active.read_bytes()
    with (folder / "720681.csv").open("ab") as file:
        file.write(b"altered")
    with pytest.raises(installer.InstallError, match="SHA-256"):
        installer.install(active, sources=folder)
    assert active.read_bytes() == initial

    def interrupted(destination, aids):
        raise TimeoutError("download interrupted")

    monkeypatch.setattr(installer, "acquire_assays", interrupted)
    with pytest.raises(TimeoutError):
        installer.install(active)
    assert active.read_bytes() == initial
    assert list(active.parent.iterdir()) == [active]
