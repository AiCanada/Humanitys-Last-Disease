"""Preserve unpublished deposition titles without presenting entry links as papers."""

import json

import pytest

from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import Card, _file_citations, _merge_bibliography, read_cif
from rfproteina.disease.ui import _render_hotspot_evidence


def test_malformed_cif_block_uses_the_public_preview_error():
    with pytest.raises(ValueError, match="Could not read the input's mmCIF atom table"):
        read_cif("data_9xyz\n_atom_site.label_atom_id O\nloop_\n")


def _file_card(title="Unpublished <study>", journal="To be Published"):
    cif = read_cif(
        f"data_9xyz\n_atom_site.label_atom_id O\n_citation.id primary\n_citation.title '{title}'\n"
        f"_citation.journal_abbrev '{journal}'\n_citation.pdbx_database_id_DOI ?\n_citation.pdbx_database_id_PubMed ?\n"
    )
    evidence, primary = _file_citations(cif)
    return Card("sel", "9XYZ", "A", sha256="a" * 64, evidence=evidence, primary_reference=primary)


def _lookup(citation):
    def read(url, accept):
        if url == sources.RCSB + "9XYZ":
            return json.dumps({"rcsb_id": "9XYZ", "rcsb_primary_citation": citation}).encode()
        if "esearch.fcgi" in url:
            return b'{"esearchresult":{"count":"0","retmax":"0","retstart":"0","idlist":[]}}'
        if "efetch.fcgi" in url:
            return (b"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>123</PMID><Article>"
                    b"<ArticleTitle>Unpublished &lt;study&gt;</ArticleTitle></Article></MedlineCitation>"
                    b"</PubmedArticle></PubmedArticleSet>")
        assert "related_publications/9xyz" in url
        return b'{"9xyz":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'

    return sources.lookup_publications("9XYZ", inspect_text=False, read=read)


@pytest.mark.parametrize("journal", ["To be Published", "To Be Published", " TO   BE PUBLISHED "])
def test_unpublished_file_primary_retains_title_without_an_article_or_external_link(journal):
    card = _file_card(journal=journal)
    (item,) = card.record()["evidence"]
    assert item["deposition_reference"] == {
        "title": "Unpublished <study>", "sources": ["Downloaded mmCIF"], "status": "to_be_published", "archive_url": None,
    }
    assert item["citation"] is None and card.primary_reference is None and not card.reading_recommendations
    html = _render_hotspot_evidence(card, manual=False)
    assert "Unpublished &lt;study&gt;" in html and "To be Published" in html
    assert "<a " not in html and "data-citation-review" not in html


def test_archive_fallback_is_a_single_deposition_reference_with_only_a_structure_link():
    card = _file_card()
    lookup = _lookup({"title": "Unpublished <study>", "journal_abbrev": "To Be Published"})
    final = _merge_bibliography(card, lookup, list(card.evidence))
    (item,) = final.evidence
    assert item.deposition_reference.status == "to_be_published"
    assert item.deposition_reference.sources == ("Downloaded mmCIF", "RCSB PDB")
    assert item.deposition_reference.archive_url == "https://www.rcsb.org/structure/9XYZ"
    assert not final.reading_recommendations and final.primary_reference is None
    html = _render_hotspot_evidence(final, manual=False)
    assert html.count("<a ") == 1 and "View structure entry at RCSB PDB" in html
    assert html.count("Unpublished &lt;study&gt;") == 1 and "data-citation-review" not in html


def test_new_archive_paper_keeps_the_original_deposition_status_separate_even_for_same_title():
    card = _file_card()
    lookup = _lookup({"title": "Unpublished <study>", "pdbx_database_id_PubMed": 123})
    final = _merge_bibliography(card, lookup, list(card.evidence))
    assert len(final.evidence) == 2
    assert final.evidence[0].deposition_reference.status == "to_be_published"
    (reading,) = final.reading_recommendations
    assert reading.citation.url == final.primary_reference.url == "https://pubmed.ncbi.nlm.nih.gov/123/"
    assert reading.sources == ("RCSB PDB", "PubMed")
    assert _render_hotspot_evidence(final, manual=False).count("data-citation-review") == 1


def test_archive_title_only_does_not_infer_unpublished_status_from_a_title():
    card = _file_card(title="File title")
    lookup = _lookup({"title": "A different archive title"})
    final = _merge_bibliography(card, lookup, list(card.evidence))
    assert [item.deposition_reference.status for item in final.evidence] == ["to_be_published", "no_article_identifier"]
    assert final.primary_reference is None and not final.reading_recommendations
