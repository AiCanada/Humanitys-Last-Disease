"""Exercise the archive and SIFTS trust boundary on the real holdout deposit."""

import gzip
import hashlib
import io
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from rfproteina.disease import hotspot_references as references
from rfproteina.disease.hotspot_preview import read_cif
from tests.helpers.hotspot_archive import archive_cif

_FIXTURES = Path(__file__).parent / "fixtures" / "hotspot_preview" / "reference_interfaces"


@pytest.fixture
def holdout(tmp_path):
    raw = archive_cif("7GY5")
    path = tmp_path / "7GY5.cif"
    path.write_bytes(raw)
    cif = read_cif(raw.decode())
    download = references.match_download("7GY5", "A", hashlib.sha256(raw).hexdigest(), cif=cif)
    assert download is not None
    assert not download.mapping, "The holdout must resolve from its own live-format SIFTS record."
    return download, raw, path, cif


def test_archive_mismatch_precedes_mapping_lookup(holdout):
    download, raw, path, cif = holdout
    calls = []

    def wrong_archive(url, accept):
        calls.append(url)
        return raw + b"# different archive revision"

    with pytest.raises(ValueError, match="differs from the public archive"):
        references.map_interface(download, cif, path, (1, 385), read=wrong_archive)
    assert calls == ["https://files.rcsb.org/download/7GY5.cif"]


def test_sifts_outage_is_an_incomplete_lookup(holdout):
    download, raw, path, cif = holdout

    def unavailable(url, accept):
        if url.endswith(".cif"):
            return raw
        raise TimeoutError("SIFTS timeout")

    with pytest.raises(OSError, match="SIFTS"):
        references.map_interface(download, cif, path, (1, 385), read=unavailable)


@pytest.mark.parametrize("case", ["wrong accession", "different residue", "duplicate", "outside span"])
def test_holdout_rejects_incompatible_mapping(holdout, case):
    download, raw, path, cif = holdout
    with gzip.open(_FIXTURES / "7GY5-sifts.xml.gz") as handle:
        tree = ET.parse(handle)
    residue = tree.find(".//{*}residue[@dbResNum='286']")
    assert residue is not None
    cross = residue.find("{*}crossRefDb[@dbSource='UniProt']")
    assert cross is not None
    if case == "wrong accession":
        cross.set("dbAccessionId", "OTHER")
    elif case == "different residue":
        residue.set("dbResName", "ALA")
    elif case == "duplicate":
        residue.append(cross)
    xml = io.BytesIO()
    tree.write(xml, encoding="utf-8")
    sifts = gzip.compress(xml.getvalue())
    high = 280 if case == "outside span" else 385
    with pytest.raises(ValueError):
        references.map_interface(download, cif, path, (1, high), read=lambda url, _: raw if url.endswith(".cif") else sifts)


def test_unreviewed_dose_series_cannot_borrow_a_reference(holdout):
    _, raw, _, _ = holdout
    modified = raw.replace(b"G_1002087", b"G_1002088")
    assert references.match_download(
        "7GY5", "A", hashlib.sha256(modified).hexdigest(), cif=read_cif(modified.decode()),
    ) is None


def test_unpinned_trypsin_uses_its_own_sifts_and_archive(monkeypatch):
    raw = archive_cif("6YZC")
    monkeypatch.setattr(references, "_PINNED", {})
    cif = read_cif(raw.decode())
    candidate = references.match_download("6YZC", "A", hashlib.sha256(raw).hexdigest(), cif=cif)
    assert candidate is not None and not candidate.mapping
    sifts = (_FIXTURES / "6YZC-sifts.xml.gz").read_bytes()
    seen = []

    def fetch(url, accept):
        seen.append(url)
        return raw if url.endswith(".cif") else sifts

    mapping, digest = references._public_mapping(candidate, fetch)
    assert seen == ["https://files.rcsb.org/download/6YZC.cif", references._sifts_url("6YZC")]
    assert [(row.canonical, row.author, row.label) for row in mapping] == [(194, 189, 171), (228, 227, 205)]
    assert digest == hashlib.sha256(gzip.decompress(sifts)).hexdigest()


@pytest.mark.parametrize(("field", "old", "replacement"), [
    ("entity_src_nat", "9913", "10116"),
    ("pdbx_entity_nonpoly", "AMH", "GBA"),
    ("pdbx_entity_instance_feature", "SUBJECT OF INVESTIGATION", "ADDITIVE"),
])
def test_trypsin_requires_exact_species_and_ligand_context(monkeypatch, field, old, replacement):
    from biotite.structure.io.pdbx import CIFColumn

    raw = archive_cif("6YZC")
    monkeypatch.setattr(references, "_PINNED", {})
    cif = read_cif(raw.decode())
    category = cif.block[field]
    column = {"entity_src_nat": "pdbx_ncbi_taxonomy_id", "pdbx_entity_nonpoly": "comp_id",
              "pdbx_entity_instance_feature": "feature_type"}[field]
    category[column] = CIFColumn([replacement if value == old else str(value) for value in category[column].as_array(str)])
    assert references.match_download("6YZC", "A", hashlib.sha256(raw).hexdigest(), cif=cif) is None


def test_calcium_only_trypsin_uses_its_own_archive_and_sifts(tmp_path):
    raw = gzip.decompress((_FIXTURES / "3PTN.cif.gz").read_bytes())
    path = tmp_path / "3PTN.cif"
    path.write_bytes(raw)
    cif = read_cif(raw.decode())
    digest = hashlib.sha256(raw).hexdigest()
    assert references.match_download("3PTN", "B", digest, cif=cif) is None  # Calcium, author chain A
    assert references.match_download("3PTN", "A", digest) is None
    download = references.match_download("3PTN", "A", digest, cif=cif)
    assert download is not None and not download.mapping
    responses = {
        "https://files.rcsb.org/download/3PTN.cif": raw,
        references._sifts_url("3PTN"): (_FIXTURES / "3PTN-sifts.xml.gz").read_bytes(),
    }
    patch, receipt = references.map_interface(download, cif, path, (1, 223), read=lambda url, _: responses.pop(url))
    assert not responses
    assert dict(patch.residues) == {171: ("OD2",), 205: ("O",)}
    assert receipt["reference_entry"] == "4Y0Y"
    assert receipt["target_auth_chain"] == "A"
    assert [(p["uniprot_position"], p["auth_seq_id"]) for p in receipt["positions"]] == [(194, 189), (228, 227)]


@pytest.mark.parametrize(("category", "column", "value"), [
    ("entity_src_gen", "pdbx_gene_src_ncbi_taxonomy_id", "9606"),
    ("entity_poly", "nstd_monomer", "yes"),
    ("struct_ref", "entity_id", "2"),
    ("pdbx_entity_nonpoly", "comp_id", ["ATP", "HOH"]),
])
def test_calcium_only_context_rejects_conflicting_archive_metadata(category, column, value):
    from biotite.structure.io.pdbx import CIFColumn

    raw = gzip.decompress((_FIXTURES / "3PTN.cif.gz").read_bytes())
    cif = read_cif(raw.decode())
    cif.block[category][column] = CIFColumn(value)
    assert references.match_download("3PTN", "A", hashlib.sha256(raw).hexdigest(), cif=cif) is None


def test_residue_map_uses_author_chain_for_a_different_label_chain():
    from biotite.structure.io.pdbx import CIFColumn

    raw = gzip.decompress((_FIXTURES / "3PTN.cif.gz").read_bytes())
    cif = read_cif(raw.decode())
    asym = cif.block["struct_asym"]
    asym["id"] = CIFColumn(["X" if value == "A" else value for value in asym["id"].as_array(str)])
    buffer = io.StringIO()
    cif.write(buffer)
    renamed = buffer.getvalue().encode()
    download = references.match_download("3PTN", "X", hashlib.sha256(renamed).hexdigest(), cif=cif)
    assert download is not None and (download.chain, download.author_chain) == ("X", "A")
    assert references.match_download("3PTN", "A", download.sha256, cif=cif) is None
    sifts = (_FIXTURES / "3PTN-sifts.xml.gz").read_bytes()
    mappings, _ = references._public_mapping(download, lambda url, _: renamed if url.endswith(".cif") else sifts)
    assert [row.canonical for row in mappings] == [194, 228]
