"""Inspect the evidence on each verified copy of the archived folliculin domain."""

import gzip
import hashlib
from pathlib import Path

import pytest

from rfproteina.disease import hotspot_references, hotspot_sources
from rfproteina.disease.hotspot_preview import HotspotPreview, read_cif
from rfproteina.disease.structures import StructureOption, structure_selector


@pytest.mark.parametrize("chain", ["A", "B"])
def test_3v42_maps_proposed_motif_to_exact_chain_atoms_without_a_generation_choice(tmp_path, monkeypatch, chain):
    fixture = Path(__file__).parent / "fixtures/hotspot_preview/reference_interfaces/3V42.cif.gz"
    path = tmp_path / "folliculin.cif"
    raw = gzip.decompress(fixture.read_bytes())
    path.write_bytes(raw)
    target = StructureOption("protein", "Q8NFG4", "3V42", chain, "Folliculin", False, "rcsb")
    monkeypatch.setattr(hotspot_sources, "lookup_publications", lambda *a, **kw: hotspot_sources.PublicationLookup())
    preview = HotspotPreview([target], [path], "protein")
    preview.run()
    card = preview.snapshot()[structure_selector(target)]
    notes = {item.citation.title: item for item in card.evidence if item.source == "Study annotation"}
    motif = notes["Proposed USP7 recognition motif in folliculin"]
    assert "Figure 6G" in motif.citation.locator and "S8" in motif.citation.locator
    assert "unmeasured" in motif.explanation
    assert "aggregation" in notes["Folliculin variants tested for FNIP2 binding"].explanation
    assert motif.inspection_positions == tuple(range(174, 181))
    assert notes["Phosphorylation of full-length folliculin"].inspection_positions == (66, 197, 202)
    atoms = preview.viewer_payload(card.selector)["inspection_atoms"]
    expected = {66: "SER", 174: "LYS", 175: "VAL", 176: "LYS", 177: "VAL", 178: "LEU",
                179: "PHE", 180: "LYS", 197: "SER", 202: "SER"}
    assert len(atoms) == len(expected) and {a[1]: a[3] for a in atoms} == expected
    table = read_cif(raw.decode()).block["atom_site"]
    fields = ("auth_asym_id", "auth_seq_id", "auth_atom_id", "auth_comp_id", "Cartn_x", "Cartn_y", "Cartn_z")
    rows = list(zip(*(table[field].as_array(str) for field in fields), strict=True))
    for serial, label, name, comp, x, y, z, displayed_chain in atoms:
        auth_chain, auth_seq, auth_atom, auth_comp, *xyz = rows[serial]
        assert (displayed_chain, auth_chain) == (chain, chain)
        assert (int(auth_seq), auth_atom, auth_comp) == (label + 340, "CA", expected[label])
        assert (name, comp, x, y, z) == (auth_atom, auth_comp, *map(float, xyz))
    assert card.recommendation["state"] == "review_only"
    assert not any(item.choice_id for item in card.evidence)
    assert hotspot_references.match_download("3V42", "C", card.sha256) is None
    changed_digest = hashlib.sha256(raw + b"# modified").hexdigest()
    assert hotspot_references.match_download("3V42", chain, changed_digest) is None
