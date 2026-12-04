"""A protein bibliography and a reviewed source assertion have different scopes."""

import hashlib
import json
from collections import Counter
from dataclasses import replace
from urllib.parse import parse_qs, urlsplit

import pytest

from rfproteina.disease import hotspot_sources as sources


def _entity(entity, chains, accession):
    return {
        "rcsb_polymer_entity_container_identifiers": {"entry_id": "9XYZ", "asym_ids": chains, "entity_id": entity},
        "rcsb_entity_source_organism": [{"ncbi_scientific_name": "Homo sapiens"}],
        "rcsb_polymer_entity_align": [{
            "provenance_source": "SIFTS", "reference_database_name": "UniProt",
            "reference_database_accession": accession, "aligned_regions": [{"ref_beg_seq_id": 3, "length": 21}],
        }],
        "rcsb_polymer_entity": {"pdbx_description": "Example protein"},
    }


def test_review_bibliography_scoped_to_rcsb_chain_and_deduplicated_by_entity():
    calls = Counter()
    def read(url, accept):
        calls[url] += 1
        path, query = urlsplit(url).path, parse_qs(urlsplit(url).query)
        if "polymer_entity_instance" in path:
            chain = path.rsplit("/", 1)[-1]
            return json.dumps({"rcsb_polymer_entity_instance_container_identifiers": {
                "entry_id": "9XYZ", "asym_id": chain, "entity_id": "1" if chain in {"A", "B"} else "2",
            }}).encode()
        if "polymer_entity/" in path:
            entity = path.rsplit("/", 1)[-1]
            return json.dumps(_entity(entity, ["A", "B"] if entity == "1" else ["C"],
                                      "P0DMV8" if entity == "1" else "P00760")).encode()
        if path.endswith("esearch.fcgi"):
            assert query["retmax"] == ["8"] and query["sort"] == ["relevance"]
            assert "Homo sapiens" in query["term"][0]
            ids = ["22", "33"] if "P0DMV8" in query["term"][0] else ["22", "44"]
            return json.dumps({"esearchresult": {"idlist": ids, "count": "2", "retmax": "2", "retstart": "0"}}).encode()
        assert path.endswith("efetch.fcgi") and "22" not in query["id"][0].split(",")
        pmid, = query["id"]
        return (f"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>{pmid}</PMID>"
                f"<Article><ArticleTitle>Paper {pmid}</ArticleTitle></Article>"
                "</MedlineCitation></PubmedArticle></PubmedArticleSet>").encode()

    original = sources.Publication("22", sources.Citation("Earlier paper", "https://pubmed.ncbi.nlm.nih.gov/22/"))
    searches = sources._protein_searches("9XYZ", ["1", "2"], ("A", "B", "C"), read, {"22": original})
    lookup = sources.PublicationLookup(publications=(original,), protein_searches=searches)
    assert len(searches) == 2 and set(calls.values()) == {1}
    for chain, private_match in [("A", "33"), ("B", "33"), ("C", "44")]:
        result = lookup.for_chain(chain)
        assert [p.pmid for p in result.publications] == ["22", private_match]
        assert result.publications[0] is original
        assert result.publications[1].reference_locator is None
        search, = result.protein_searches
        assert search.record()["reference_ranges"] == [[3, 23]]
        assert search.coverage.record() == {"matched": 2, "returned": 2, "fetched": 2, "limit": 8}
    assert lookup.for_chain("D").publications == (original,)


def test_chimera_and_unconfirmed_chain_never_issue_a_protein_query():
    mixed = _entity("1", ["A"], "P0DMV8")
    mixed["rcsb_entity_source_organism"].append({"ncbi_scientific_name": "Bos taurus"})
    def read(url, accept):
        assert url.endswith("/polymer_entity/9XYZ/1")
        return json.dumps(mixed).encode()
    for chain in ("A", "B"):
        search, = sources._protein_searches("9XYZ", ["1"], (chain,), read, {})
        assert search.problem and not search.query and not search.publications


@pytest.mark.parametrize("deposited", [["A"], "AA", {"A": True}, None])
def test_single_entity_corroborates_each_requested_label(deposited):
    entity = _entity("1", deposited, "P0DMV8")
    calls = []
    def read(url, accept):
        calls.append(url)
        if url.endswith("/polymer_entity/9XYZ/1"):
            return json.dumps(entity).encode()
        assert deposited == ["A"] and "esearch.fcgi" in url
        return b'{"esearchresult":{"count":"0","idlist":[],"retmax":"0","retstart":"0"}}'
    rows = sources._protein_searches("9XYZ", ["1"], ("A", "C"), read, {})
    if deposited == ["A"]:
        valid, = [row for row in rows if not row.problem]
        missing, = [row for row in rows if row.problem]
        assert valid.chains == ("A",) and valid.coverage.matched == 0
        assert missing.chains == ("C",) and missing.coverage is None
        assert len(calls) == 2
    else:
        assert all(row.problem and not row.coverage for row in rows)
        assert len(calls) == 1


@pytest.mark.parametrize("figure_status", ["current", "different", "timeout"])
def test_pinned_study_is_independent_of_entry_search_and_requires_a_current_primary_source(monkeypatch, figure_status):
    content = b"test-source-version"
    monkeypatch.setattr(sources, "_SHOMURA_SHA256", hashlib.sha256(content).hexdigest())
    def read(url, accept):
        if url == sources.RCSB + "7GY4":
            return b'{"rcsb_id":"7GY4"}'
        if url.endswith("related_publications/7gy4"):
            return b'{"7gy4":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'
        if "esearch.fcgi" in url:
            return b'{"esearchresult":{"count":"0","idlist":[],"retmax":"0","retstart":"0"}}'
        if "efetch.fcgi" in url:
            requested = parse_qs(urlsplit(url).query)["id"]
            if requested == ["9830037"]:
                raise TimeoutError
            assert requested == ["15694338"]
            return (b"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>15694338</PMID><Article>"
                    b"<ArticleTitle>Study</ArticleTitle><Abstract><AbstractText>Primary text.</AbstractText></Abstract>"
                    b"</Article></MedlineCitation><PubmedData><ArticleIdList>"
                    b'<ArticleId IdType="doi">10.1016/j.molcel.2004.12.023</ArticleId></ArticleIdList>'
                    b"</PubmedData></PubmedArticle></PubmedArticleSet>")
        assert url == sources._SHOMURA_FIGURE
        if figure_status == "timeout":
            raise TimeoutError
        return content if figure_status == "current" else b"revised"

    result = sources.lookup_publications("7GY4", inspect_text=True, read=read, reference_pmids=("15694338",))
    paper, = result.publications
    assert bool(paper.reference_locator) == (figure_status == "current")
    assert bool(result.problems) == (figure_status != "current")
    if figure_status == "different":
        assert "did not verify" in result.problems[0]
    elif figure_status == "timeout":
        assert "was unavailable" in result.problems[0]
    assert "independent HspBP1" in result.discovery_problem
    assert result.search_coverage.record() == {"matched": 0, "returned": 0, "fetched": 0, "limit": 24}


def test_reference_requires_clean_paper_doi_abstract_and_primary_figure(monkeypatch):
    figure = b"offline figure fixture"
    monkeypatch.setattr(sources, "_SHOMURA_SHA256", hashlib.sha256(figure).hexdigest())
    doi = "https://doi.org/10.1016/j.molcel.2004.12.023"
    cite = sources.Citation("HspBP1", "https://pubmed.ncbi.nlm.nih.gov/15694338/", doi_url=doi)
    pub = sources.Publication("15694338", cite, ("Primary abstract.",))
    fetched = []
    def read(url, accept):
        fetched.append(url)
        return figure
    for invalid in (replace(pub, passages=()), replace(pub, pmid="42"),
                    replace(pub, citation=replace(cite, doi_url=None)),
                    replace(pub, notices=(sources.PublicationNotice("correction", "Editorial correction"),))):
        assert sources._verified_reference(invalid, read) is None
    assert not fetched
    assert "Figure 5A" in sources._verified_reference(pub, read) and fetched == [sources._SHOMURA_FIGURE]
    assert sources._verified_reference(pub, lambda *_: b"revised figure") is None


def test_hspbp1_domain_assay_requires_correct_paper_and_affirmative_sentence():
    sentence = "The ATPase domain of Hsp70 demonstrated binding to HspBP1."
    citation = sources.Citation("Domain assay", "", doi_url=sources.doi_url("10.1074/jbc.273.49.32883"))
    paper = sources.Publication("9830037", citation, ("Other findings. " + sentence,))
    assert paper.supports_hspbp1_domain()
    assert paper.reference_locator is None
    for other in (replace(paper, pmid="15694338"), replace(paper, citation=replace(citation, doi_url=None)),
                  replace(paper, passages=("No evidence that " + sentence,)), replace(paper, passages=()),
                  replace(paper, notices=(sources.PublicationNotice("correction", "Correction"),))):
        assert not other.supports_hspbp1_domain()


@pytest.mark.parametrize("status", [
    "correct", "temporary network failure", "wrong PMID", "wrong DOI", "updated", "abstract only", "changed",
])
def test_ye_reference_verifies_version_and_two_separate_results_paragraphs(monkeypatch, status):
    expected = ("assay result", "crystal contact")
    monkeypatch.setattr(sources, "_YE_PASSAGES", {hashlib.sha256(p.encode()).hexdigest() for p in expected})
    doi = "10.1039/c4sc03227f"
    pub = sources.Publication("29449928", sources.Citation("Ye", "", doi_url=sources.doi_url(doi)), ("PubMed",))
    identifier = "42" if status == "wrong PMID" else pub.pmid
    doi_text = "10.0000/another" if status == "wrong DOI" else doi
    version = "2" if status == "updated" else "1"
    paragraphs = "<p>Assay <i>result</i>.</p><p>Crystal contact</p>"
    if status == "changed":
        paragraphs = paragraphs.replace("contact", "change")
    section = "abstract" if status == "abstract only" else "body"
    doc = (f'<article><front><article-meta><article-id pub-id-type="pmid">{identifier}</article-id>'
           f'<article-id pub-id-type="doi">{doi_text}</article-id>'
           f'<article-id pub-id-type="pmcid-ver">PMC5669249.{version}</article-id></article-meta></front>'
           f"<{section}>{paragraphs}</{section}></article>").encode()
    calls = []
    def read(url, accept):
        calls.append(url)
        if url == sources._YE_JATS and status == "temporary network failure":
            raise TimeoutError
        return doc
    assert bool(sources._verified_reference(pub, read)) == (status in ("correct", "temporary network failure"))
    assert calls == ([sources._YE_JATS, sources._YE_EUROPE_PMC] if status == "temporary network failure"
                     else [sources._YE_JATS])
