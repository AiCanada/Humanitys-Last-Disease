"""Check both documented interfaces against their specific copies in the 2FIF deposit."""

import gzip
import hashlib
import math
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest

from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import HotspotPreview, read_cif, validate_choices
from rfproteina.disease.structures import StructureOption, structure_selector

_FIXTURE = Path(__file__).parent / "fixtures" / "hotspot_preview" / "2FIF"


@pytest.fixture
def downloaded(tmp_path, monkeypatch):
    path = tmp_path / "2FIF.cif"
    raw = gzip.decompress((_FIXTURE / "2FIF.cif.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == "8833fe673a3896f238107849d41dc939d39d13ef792581976f3fae97f821d656"
    path.write_bytes(raw)

    def read(url, accept):
        if url == sources.RCSB + "2FIF":
            return (b'{"rcsb_id":"2FIF","rcsb_primary_citation":{"pdbx_database_id_PubMed":16462746,'
                    b'"title":"Structural basis for ubiquitin recognition and autoubiquitination by Rabex-5"}}')
        if url == "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/2fif":
            return b'{"2fif":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'
        query = parse_qs(urlsplit(url).query)
        if "esearch.fcgi?" in url:
            assert query["term"] == ['PDB/2FIF[si] OR "2FIF"[tiab]']
            return b'{"esearchresult":{"count":"1","retstart":"0","retmax":"1","idlist":["16462746"]}}'
        if "efetch.fcgi?" in url:
            assert query["id"] == ["16462746"]
            return (_FIXTURE / "pubmed.xml").read_bytes()
        pytest.fail(f"Unexpected source lookup {url}")

    monkeypatch.setattr(sources, "_get", read)
    return path


def test_reviewed_sites_match_contacts_in_the_asymmetric_unit(downloaded):
    table = read_cif(downloaded.read_text(encoding="utf-8")).block["atom_site"]
    fields = (
        "group_PDB", "type_symbol", "label_asym_id", "auth_seq_id", "label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z",
    )
    atoms = [
        (chain, number, atom, (float(x), float(y), float(z)))
        for group, element, chain, number, atom, x, y, z in zip(*(table[k].as_array(str) for k in fields), strict=True)
        if group == "ATOM" and element not in {"H", "D"}
    ]
    # The archive has three copies of each molecule. Only chain E has the
    # second reported interface within the deposited coordinate set.
    contacts = {
        ("A", "44", "B"): ("CD1", "61", "CD1", 3.561),
        ("C", "44", "D"): ("CG2", "57", "CD1", 3.830),
        ("E", "44", "F"): ("CG2", "54", "CB", 3.875),
        ("E", "58", "B"): ("OD2", "36", "OG", 2.502),
    }
    assert {
        (site.chain, number, site.partner)
        for site in sources.REVIEWED_ENTRIES["2FIF"].sites for number, _ in site.positions
    } == set(contacts)
    for (chain, number, partner), expected in contacts.items():
        target_atoms = [a for a in atoms if a[:2] == (chain, number)]
        partner_atoms = [a for a in atoms if a[0] == partner]
        distance, atom, other_number, other_atom = min(
            (math.dist(a[3], b[3]), a[2], b[1], b[2]) for a in target_atoms for b in partner_atoms
        )
        assert (atom, other_number, other_atom) == expected[:3]
        assert distance == pytest.approx(expected[3], abs=0.001)


def test_recommendation_and_3d_selection_respect_the_selected_copy(downloaded):
    options = [
        StructureOption("protein", "P0CH28" if chain in "ACE" else "O18973", "2FIF", chain,
                        "Bovine ubiquitin" if chain in "ACE" else "Bovine Rabex-5", False, "rcsb")
        for chain in "ABCDEF"
    ]
    preview = HotspotPreview(options, [downloaded] * len(options), "protein")
    preview.run()
    cards = preview.snapshot()
    expected = {"A": {44}, "C": {44}, "E": {44, 58}}
    sidechains = {44: ("CB", "CD1", "CG1", "CG2"), 58: ("CB", "CG", "OD1", "OD2")}
    for option in options:
        card = cards[structure_selector(option)]
        sites = {e.patch.residues[0][0]: e for e in card.evidence if e.choice_id}
        assert set(sites) == expected.get(option.chain, set())
        for number, study in sites.items():
            assert study.citation.url == "https://pubmed.ncbi.nlm.nih.gov/16462746/"
            assert study.experimental_method == "X-ray crystallography"
            patch, _ = validate_choices(option, downloaded, card, (study.choice_id,))
            assert patch.chain == option.chain
            assert patch.residues == ((number, sidechains[number]),)
        if option.chain in "AC":
            assert card.recommendation["choice_id"] == sites[44].choice_id
        elif option.chain == "E":
            assert card.recommendation["state"] == "choose_site" and card.recommendation["choice_id"] is None
        else:
            assert card.recommendation["state"] == "none"

    target = next(option for option in options if option.chain == "E")
    selector = structure_selector(target)
    view = preview.viewer_payload(selector)
    atom, = (row for row in view["atoms"] if row[1:4] == [58, "OD2", "ASP"])
    assert atom[7] == "E"
    choice = preview.apply_viewer_choices({selector: f"{view['view_id']}|{atom[0]}"})
    picked, _ = validate_choices(target, downloaded, preview.snapshot()[selector], choice[selector])
    assert picked.chain == "E" and picked.residues == ((58, ("OD2",)),)
