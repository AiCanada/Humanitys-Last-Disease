"""The plant CK2 heterotetramer study establishes its partner at assembly-level resolution."""

from rfproteina.disease.hotspot_references import match_download


def test_ck2_partner_evidence_is_pinned_to_the_archived_alpha_chain():
    archive_sha256 = "dd07183e21dc9094e2659c72ed4bcf0c6d2900fdb80f4082aea5c6a7eba91b31"
    match = match_download("9TFX", "A", archive_sha256)
    assert match is not None and match.interface is None
    assert {note.url for note in match.notes} == {
        "https://doi.org/10.1101/2025.11.27.691040", "https://pubmed.ncbi.nlm.nih.gov/7696877/",
    }
    assert all(note.positions == () for note in match.notes)
    assert match_download("9TFX", "AAAA", archive_sha256) is None  # Author chain, not label chain.
    assert match_download("9TFY", "A", archive_sha256) is None
    assert match_download("9TFX", "A", "0" * 64) is None
