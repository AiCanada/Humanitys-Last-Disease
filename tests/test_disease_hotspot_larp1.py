"""LARP1's poly(A) study and PABPC1 study use the same isoform, but different domains."""

import hashlib

import pytest

from rfproteina.disease import hotspot_references, hotspot_sources
from rfproteina.disease.hotspot_preview import HotspotPreview, read_cif
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import _render_hotspot_inspection
from tests.helpers.hotspot_archive import archive_cif


@pytest.mark.parametrize("archive_ok", [True, False])
def test_rna_mutagenesis_maps_to_selected_protein_with_no_ppi_choice(tmp_path, monkeypatch, archive_ok):
    raw = archive_cif("7SOU")
    file = tmp_path / "download.cif"
    file.write_bytes(raw)
    option = StructureOption("protein", "", "7SOU", "A", "LARP1", False, "rcsb")
    monkeypatch.setattr(hotspot_sources, "lookup_publications",
                        lambda *args, **kwargs: hotspot_sources.PublicationLookup())

    def archived(url, accept):
        assert (url, accept) == ("https://files.rcsb.org/download/7SOU.cif", "chemical/x-mmcif")
        return raw if archive_ok else raw + b"# new revision"

    monkeypatch.setattr(hotspot_sources, "_get", archived)
    preview = HotspotPreview([option], [file], "protein")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    assert not any(e.choice_id or e.patch for e in card.evidence)
    notes = [e for e in card.evidence if e.source == "Study annotation"]
    if not archive_ok:
        assert card.recommendation["state"] == "incomplete"
        assert not notes and not card.inspection_atoms
        return
    assert card.recommendation["state"] == "review_only"
    assert [note.citation.url.split("/")[-2] for note in notes] == ["35979957", "33292040"]
    assert notes[0].inspection_positions == (22, 25, 37)
    assert notes[0].record()["inspection_residues"] == [
        {"label_seq_id": 22, "auth_seq_id": 333}, {"label_seq_id": 25, "auth_seq_id": 336},
        {"label_seq_id": 37, "auth_seq_id": 348},
    ]
    assert "Inspect CIF residue 22 (author 333) in 3D" in _render_hotspot_inspection(card, notes[0])
    assert not notes[1].inspection_positions and "outside the construct" in notes[1].explanation
    view = preview.viewer_payload(card.selector)
    atom_table = read_cif(raw.decode()).block["atom_site"]
    assert [(row[1], row[2], row[3], row[-1], atom_table["auth_seq_id"].as_array(int)[row[0]])
            for row in view["inspection_atoms"]] == [
        (22, "CA", "GLN", "A", 333), (25, "CA", "TYR", "A", 336), (37, "CA", "PHE", "A", 348),
    ]


@pytest.mark.parametrize(("original", "changed"), [
    (b"Q6PKG0-3", b"Q6PKG0-1"),
    (b"35979957", b"12345678"),
    (b"2 polyribonucleotide no no AAAAAA", b"2 polyribonucleotide no no AAGAAA"),
    (b"A 1 22 GLN 22 333 333 GLN GLN", b"A 1 22 GLN 22 333 334 GLN GLN"),
    (b"323 ? 410 ? 323 410", b"400 ? 487 ? 323 410"),
])
def test_incompatible_paper_isoform_rna_or_residue_cannot_borrow_the_study(original, changed):
    raw = archive_cif("7SOU")
    assert original in raw
    changed_cif = raw.replace(original, changed)
    assert hotspot_references.match_download(
        "7SOU", "A", hashlib.sha256(changed_cif).hexdigest(), cif=read_cif(changed_cif.decode()),
    ) is None
