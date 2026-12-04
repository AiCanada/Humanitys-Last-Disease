"""Multi-source reading suggestions follow the selected file, paper identifiers and editorial status."""

import re
from dataclasses import replace

from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_bibliography import Relevance, paper_identities, suggest_reading
from rfproteina.disease.hotspot_preview import HotspotPreview, _file_citations, read_cif
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import _render_hotspot_evidence


def test_downloads_merge_identifiers_and_retain_source_specific_reading(tmp_path, monkeypatch):
    public = StructureOption("ligand", "", "9XYZ", "L", "Public file", False, "rcsb")
    upload = replace(public, entry_id="private", source="upload")
    path = tmp_path / "public.cif"
    path.write_text(
        "data_9XYZ\n_entry.id 9XYZ\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O\n"
        "_citation.id primary\n_citation.title 'Deposited reference'\n_citation.pdbx_database_id_DOI 10.5555/example\n"
    )
    local_path = tmp_path / "upload.cif"
    local_path.write_bytes(path.read_bytes())
    pubmed_xml = b"""<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>123</PMID>
        <Article><ArticleTitle>Archive study</ArticleTitle></Article></MedlineCitation>
        <PubmedData><ArticleIdList><ArticleId IdType="doi">10.5555/Example</ArticleId>
        </ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>"""
    (paper,) = sources._articles(pubmed_xml, {"123"}, inspect_text=False)
    secondary = sources.Citation("Linked paper", "https://pubmed.ncbi.nlm.nih.gov/456/")
    lookups = []
    pending_keys = []

    def lookup(entry, *, inspect_text, selected_chains=(), reference_pmids=(), deposited_primary=None):
        lookups.append((entry, inspect_text))
        pending = preview.snapshot()[structure_selector(public)]
        pending_keys.extend(re.findall(r'value="(review-[0-9a-f]+)"', _render_hotspot_evidence(pending, manual=False)))
        return sources.PublicationLookup(primary=paper.citation, publications=(paper,),
                                         linked_citations=(paper.citation, secondary), pdbe_record_count=2)

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    preview = HotspotPreview([public, upload], [path, local_path], "ligand")
    preview.run()
    assert lookups == [("9XYZ", False)]
    cards = preview.snapshot()
    downloaded = cards[structure_selector(public)]
    private = cards[structure_selector(upload)]
    first, second = downloaded.record()["reading_recommendations"]
    assert set(first["sources"]) == {"Downloaded mmCIF", "RCSB PDB", "PubMed", "PDBe"}
    assert "primary publication" in first["reason"]
    assert second["citation"]["url"] == secondary.url
    assert second["sources"] == ["PDBe"] and "explicit mention" in second["reason"]
    assert len(downloaded.evidence) == 2
    assert all(item.choice_id is None for item in downloaded.evidence)
    assert downloaded.primary_reference.url == paper.citation.url
    html = _render_hotspot_evidence(downloaded, manual=False)
    assert html.count("Suggested reading 1") == html.count("Suggested reading 2") == 1
    assert html.count("data-citation-review") == 2
    assert len(pending_keys) == 1 and f'data-review-aliases="{pending_keys[0]}"' in html
    assert "2 retrieved" in html and downloaded.record()["pdbe_record_count"] == 2
    (local_suggestion,) = private.reading_recommendations
    assert local_suggestion.sources == ("Downloaded mmCIF",)
    assert local_suggestion.citation.url == "https://doi.org/10.5555/example"


def test_reading_uses_verified_finding_first_and_only_unambiguous_identifier_matches():
    doi = "https://doi.org/10.5555/work"
    file_ref = sources.Citation("A reused title", doi)
    linked = sources.Citation("A reused title", "https://pubmed.ncbi.nlm.nih.gov/123/", doi_url=doi)
    conflicting = replace(linked, url="https://pubmed.ncbi.nlm.nih.gov/789/")
    study = sources.Citation("A reused title", "https://pubmed.ncbi.nlm.nih.gov/456/")
    records = [(file_ref, "File", Relevance.PRIMARY), (linked, "Index", Relevance.INDEX_MATCH),
               (study, "Index", Relevance.VERIFIED_STUDY)]
    aliases = paper_identities(row[0] for row in records)
    supported, primary = suggest_reading(records, aliases, set())
    assert supported.citation == study
    assert primary.sources == ("File", "Index")
    assert suggest_reading(records, aliases, {linked.url}) == (supported,)
    assert paper_identities([file_ref, linked, conflicting]) == {}
    assert paper_identities([linked, replace(linked, doi_url=doi + "2")]) == {}


def test_file_citations_resolve_a_primary_doi_using_a_later_row_and_reject_conflicting_identifiers():
    header = ("data_local\n_atom_site.label_atom_id O\nloop_\n_citation.id\n_citation.title\n"
              "_citation.pdbx_database_id_PubMed\n_citation.pdbx_database_id_DOI\n")
    rows = "primary ? ? 10.5555/ABC\nsecond Study 123 ?\nthird ? 123 10.5555/abc\n"
    evidence, primary = _file_citations(read_cif(header + rows))
    assert len(evidence) == 1 and primary == evidence[0].citation
    assert primary.title == "Study" and primary.url == "https://pubmed.ncbi.nlm.nih.gov/123/"
    assert primary.doi_url == "https://doi.org/10.5555/abc"
    evidence, primary = _file_citations(read_cif(header + rows + "fourth ? 123 10.5555/another\n"))
    assert len(evidence) == 2 and primary.url == "https://doi.org/10.5555/ABC"


def test_editorial_notice_from_a_pdbe_lookup_also_applies_to_the_file_doi(tmp_path, monkeypatch):
    option = StructureOption("ligand", "", "9XYZ", "L", "Public file", False, "rcsb")
    path = tmp_path / "public.cif"
    path.write_text(
        "data_9XYZ\n_entry.id 9XYZ\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O\n"
        "_citation.id primary\n_citation.pdbx_database_id_DOI 10.5555/original\n",
    )
    cite = sources.Citation("Original", "https://pubmed.ncbi.nlm.nih.gov/123/", doi_url="https://doi.org/10.5555/original")
    notice = sources.PublicationNotice("retracted", "PubMed identifies this paper as retracted.", "789")
    annotated = sources.Publication("123", cite, notices=(notice,))
    monkeypatch.setattr(sources, "lookup_publications", lambda *args, **kwargs: sources.PublicationLookup(
        linked_citations=(cite,), linked_publications=(annotated,), pdbe_record_count=1,
    ))
    preview = HotspotPreview([option], [path], "ligand")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    assert card.reading_recommendations == ()
    (original,) = card.evidence
    assert original.publication_notices == (notice,)
    assert "Related PubMed record 789" in _render_hotspot_evidence(card, manual=False)
