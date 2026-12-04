"""Verify the Penengo crystal forms against their own deposited copies and primary study."""

import gzip
import hashlib
import math
from pathlib import Path

import pytest

from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import HotspotPreview, read_cif, validate_choices
from rfproteina.disease.structures import StructureOption, structure_selector

_FIXTURE = Path(__file__).parent / "fixtures" / "hotspot_preview" / "penengo"
_DIGESTS = {
    "2C7M": "66d09c3a6d4c460b7f2807c4b1a6e785ecef97617bb4c653a07052f3fdafeda2",
    "2C7N": "935ffc06ea90e01c870a64a68208a8c7e5b6c8608b44e59f83ebbc0af392f3b7",
}

# Closest deposited heavy-atom pair using author residue numbers.
_CONTACTS = {
    "2C7M": [
        ("B", "44", "CD1", "A", "59", "CA", 3.584),
    ],
    "2C7N": [
        ("B", "44", "CD1", "A", "61", "CD1", 3.464),
        ("D", "44", "CD1", "C", "58", "CA", 3.619),
        ("F", "44", "CD1", "E", "61", "CD2", 3.622),
        ("H", "44", "CD1", "G", "61", "CD2", 3.670),
        ("J", "44", "CG2", "I", "57", "CD2", 3.627),
        ("L", "44", "CG2", "K", "57", "CD2", 3.724),
        ("H", "58", "OD1", "I", "36", "OG", 2.526),
        ("J", "58", "OD1", "C", "36", "OG", 2.409),
    ],
}


def _download(entry, tmp_path):
    data = gzip.decompress((_FIXTURE / f"{entry}.cif.gz").read_bytes())
    assert hashlib.sha256(data).hexdigest() == _DIGESTS[entry]
    path = tmp_path / f"{entry}.cif"
    path.write_bytes(data)
    return path


@pytest.mark.parametrize("entry", _DIGESTS)
def test_all_curated_pairs_are_present_in_the_deposited_asymmetric_unit(entry, tmp_path):
    cif = read_cif(_download(entry, tmp_path).read_text(encoding="utf-8"))
    table = cif.block["atom_site"]
    fields = ("group_PDB", "type_symbol", "label_asym_id", "auth_seq_id", "label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z")
    atoms = {
        (chain, number, atom): (float(x), float(y), float(z))
        for group, element, chain, number, atom, x, y, z in zip(*(table[key].as_array(str) for key in fields), strict=True)
        if group == "ATOM" and element not in {"H", "D"}
    }
    sites = sources.REVIEWED_ENTRIES[entry].sites
    assert {(site.chain, number, site.partner) for site in sites for number, _ in site.positions} == {
        (target, number, partner) for target, number, _, partner, _, _, _ in _CONTACTS[entry]
    }
    for target, number, atom, partner, other_number, other_atom, distance in _CONTACTS[entry]:
        assert math.dist(atoms[target, number, atom], atoms[partner, other_number, other_atom]) == pytest.approx(
            distance, abs=0.001,
        )


def test_downloaded_crystal_forms_use_their_own_evidence_and_target_chains(tmp_path, monkeypatch):
    papers = sources._articles((_FIXTURE / "pubmed.xml").read_bytes(), {"16499958"}, inspect_text=True)
    assert len(papers) == 1
    lookups = []

    def lookup(entry, *, inspect_text, selected_chains=(), reference_pmids=(), deposited_primary=None):
        assert inspect_text
        lookups.append(entry)
        return sources.PublicationLookup(primary=papers[0].citation, publications=papers)

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    paths = {entry: _download(entry, tmp_path) for entry in _DIGESTS}
    cases = [("2C7M", "A", ()), ("2C7M", "B", (44,)), ("2C7N", "B", (44,)), ("2C7N", "J", (44, 58))]
    options = [StructureOption("protein", "", entry, chain, "Rabex-5 complex", False, "rcsb") for entry, chain, _ in cases]
    preview = HotspotPreview(options, [paths[option.entry_id] for option in options], "protein")
    preview.run()
    assert sorted(lookups) == sorted(paths)
    for option, (entry, chain, positions) in zip(options, cases, strict=True):
        card = preview.snapshot()[structure_selector(option)]
        choices = [item for item in card.evidence if item.choice_id]
        assert sorted(item.patch.residues[0][0] for item in choices) == list(positions)
        for item in choices:
            assert item.citation.url == "https://pubmed.ncbi.nlm.nih.gov/16499958/"
            assert item.experimental_method == "X-ray crystallography"
        if len(choices) == 1:
            assert card.recommendation["choice_id"] == choices[0].choice_id
            patch, _ = validate_choices(option, paths[entry], card, (choices[0].choice_id,))
            assert patch.chain == chain and patch.residues == ((44, ("CB", "CD1", "CG1", "CG2")),)
        else:
            assert card.recommendation["state"] == ("choose_site" if choices else "none")
