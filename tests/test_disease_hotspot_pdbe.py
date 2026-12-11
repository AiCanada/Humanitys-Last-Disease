"""Exact-entry PDBe bibliography, transport failures and coverage reporting."""

import json
from urllib.parse import parse_qs, urlsplit

import pytest

from rfproteina.disease import hotspot_pdbe as pdbe
from rfproteina.disease import hotspot_sources as sources


def _papers(pmids):
    rows = "".join(
        f"<PubmedArticle><MedlineCitation><PMID>{pmid}</PMID><Article><ArticleTitle>Paper {pmid}</ArticleTitle>"
        "<Abstract><AbstractText>Text that need not be inspected.</AbstractText></Abstract></Article>"
        "</MedlineCitation></PubmedArticle>" for pmid in pmids
    )
    return f"<PubmedArticleSet>{rows}</PubmedArticleSet>".encode()


def _lookup(entry, *, pdbe_id="9xyz", archive_available=True, search_ids=(), fetch=_papers):
    def read(url, accept):
        if url == pdbe.RELATED_PUBLICATIONS + "9xyz":
            assert accept == "application/json"
            if isinstance(entry, Exception):
                raise entry
            return json.dumps({pdbe_id: entry}).encode()
        if url == sources.RCSB + "9XYZ":
            if not archive_available:
                raise TimeoutError()
            return b'{"rcsb_id":"9XYZ","rcsb_primary_citation":{"title":"Deposition paper"}}'
        if "esearch.fcgi?" in url:
            return json.dumps({"esearchresult": {
                "count": str(len(search_ids)), "retmax": str(len(search_ids)), "retstart": "0", "idlist": search_ids,
            }}).encode()
        assert "efetch.fcgi?" in url and accept == "application/xml"
        return fetch(parse_qs(urlsplit(url).query)["id"][0].split(","))

    return sources.lookup_publications("pdb_00009xyz", inspect_text=False, read=read)


def test_only_exact_entry_mentions_are_kept_with_distinct_articles_and_reviews():
    article = {"pubmed_id": "11", "title": " Article\n  title ", "doi": "10.5555/ident"}
    review = {"pubmed_id": 12, "title": "Review title"}
    unrelated = {"pubmed_id": "13", "title": "A paper on the protein"}
    result = _lookup({
        "appears_without_citation": {"Articles": [article, article], "Reviews": [review]},
        "cited_by": {"Articles": [unrelated]}, "uniprot_publications": {"Articles": [unrelated]},
    }, pdbe_id="PDB_00009XYZ")
    assert result.problems == () and result.discovery_problem is None
    assert result.pdbe_record_count == 2 and result.publications == ()
    assert [paper.pmid for paper in result.linked_publications] == ["11", "12"]
    assert not any(paper.passages for paper in result.linked_publications)
    first, second = result.linked_citations
    assert first.title == "Article title" and first.url == "https://pubmed.ncbi.nlm.nih.gov/11/"
    assert first.doi_url == "https://doi.org/10.5555/ident"
    assert "article mentioning PDB 9XYZ" in first.locator
    assert "review mentioning PDB 9XYZ" in second.locator


def test_empty_result_and_unavailable_provider_have_distinct_outcomes():
    empty = _lookup({"appears_without_citation": {"Articles": [], "Reviews": []}},
                    fetch=lambda _: pytest.fail("empty result must not request article records"))
    assert empty.pdbe_record_count == 0 and not empty.discovery_problem
    for broken in (TimeoutError(), {"unexpected": {}}, {"appears_without_citation": {"renamed": []}}):
        failed = _lookup(broken)
        assert failed.pdbe_record_count is None and failed.linked_citations == ()
        assert failed.discovery_problem == "PDBe entry-mention lookup unavailable"
        assert failed.primary.title == "Deposition paper" and not failed.problems


def test_other_provider_failure_preserves_entry_mentions_while_an_entry_mismatch_discards_them():
    entry = {"appears_without_citation": {"Articles": [{"pubmed_id": 19}], "Reviews": []}}
    result = _lookup(entry, archive_available=False)
    assert result.problems == ("RCSB entry or primary citation unavailable",)
    assert result.linked_citations[0].title == "PubMed 19" and result.discovery_problem is None
    mismatched = _lookup(entry, pdbe_id="9xxz")
    assert mismatched.pdbe_record_count is None and mismatched.discovery_problem and not mismatched.linked_citations


def test_partial_response_retains_valid_records_and_reports_its_limit():
    rows = [
        {"pubmed_id": str(i), "title": f"Paper {i}"} for i in range(1, 27)
    ]
    rows.extend([None, {"pubmed_id": "<script>"}, {"pubmed_id": "1", "doi": "10.5555/a"},
                 {"pubmed_id": "1", "doi": "10.5555/b"}])
    result = _lookup({"appears_without_citation": {"Articles": rows, "Reviews": {}}})
    assert result.pdbe_record_count == len(result.linked_citations) == 24
    assert result.linked_citations[0].doi_url is None
    assert "Some PDBe entry-mention records could not be read" in result.discovery_problem
    assert "first 24 of 26 distinct" in result.discovery_problem
    assert not result.problems


def test_pdbe_editorial_checks_skip_already_attempted_ids_keep_notices_and_report_partial_batches():
    rows = [{"pubmed_id": n} for n in range(1, 13)]
    batches = []

    def fetch(pmids):
        batches.append(pmids)
        if pmids == ["1", "2"]:
            return _papers(["1"])  # PMID 2 must still count as attempted.
        if pmids == ["11", "12"]:
            raise TimeoutError()
        return _papers(pmids).replace(
            b"<PMID>3</PMID>", b"<PMID>3</PMID><CommentsCorrectionsList>"
            b'<CommentsCorrections RefType="RetractionIn"><PMID>88</PMID></CommentsCorrections>'
            b"</CommentsCorrectionsList>",
        )

    result = _lookup({"appears_without_citation": {"Articles": rows, "Reviews": []}},
                     search_ids=["1", "2"], fetch=fetch)
    assert batches == [["1", "2"], [str(n) for n in range(3, 11)], ["11", "12"]]
    assert [p.pmid for p in result.publications] == ["1"]
    assert result.problems == ("PubMed returned no usable record for PMID 2",)
    assert result.search_coverage.record() == {"matched": 2, "returned": 2, "fetched": 1, "limit": 24}
    assert result.pdbe_record_count == 12 and "editorial checks" in result.discovery_problem
    assert [p.pmid for p in result.linked_publications] == [str(n) for n in range(3, 11)]
    assert result.linked_publications[0].notices[0].related_pmid == "88"
    assert not any(paper.passages for paper in result.linked_publications)


def test_reject_non_public_ids_before_using_the_transport():
    with pytest.raises(ValueError, match="public PDB identifier"):
        pdbe.entry_mentions("local/private.cif", lambda *_: pytest.fail("unexpected external request"))


def test_duplicate_pdbe_identifiers_preserve_only_unambiguous_doi_mappings():
    rows = [{"pubmed_id": pmid, "doi": doi} for pmid, dois in (
        ("1", ("10.5555/A", None, "10.5555/a")), ("2", (None, "10.5555/b")),
        ("3", ("10.5555/c", "10.5555/d", None, "10.5555/c")),
    ) for doi in dois]
    result = _lookup({"appears_without_citation": {"Articles": rows, "Reviews": []}})
    assert [cite.doi_url for cite in result.linked_citations] == ["https://doi.org/10.5555/a", "https://doi.org/10.5555/b", None]


def test_duplicate_pdbe_records_fill_placeholder_titles_without_changing_source_order():
    result = _lookup({"appears_without_citation": {
        "Articles": [{"pubmed_id": "21", "title": "?"}, {"pubmed_id": "22", "title": "Second paper"}],
        "Reviews": [{"pubmed_id": "21", "title": "  Complete\n  title "}, {"pubmed_id": "22", "title": "Other title"}],
    }})
    first, second = result.linked_citations
    assert result.pdbe_record_count == 2
    assert first.title == "Complete title" and first.url == "https://pubmed.ncbi.nlm.nih.gov/21/"
    assert "article mentioning PDB 9XYZ" in first.locator
    assert second.title == "Second paper" and second.url == "https://pubmed.ncbi.nlm.nih.gov/22/"
