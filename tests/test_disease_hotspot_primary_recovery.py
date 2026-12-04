"""Recover a deposited article only after checking both file and publication identity."""

import hashlib
import json
from urllib.parse import parse_qs, urlsplit

import pytest

from rfproteina.disease import hotspot_sources as sources


_CIF = b"data_2TCI\n_entry.id 2TCI\n"
_PMID = "7492558"
_DOI = "10.1021/bi00047a022"


def _lookup(*, rest=None, archive=_CIF, article_doi=_DOI, chains=("A",), indexed=False):
    calls = []
    def read(url, accept):
        calls.append(url)
        if url == sources.RCSB + "2TCI":
            if rest is None:
                raise TimeoutError("unavailable")
            return json.dumps({"rcsb_id": "2TCI", "rcsb_primary_citation": rest}).encode()
        if url == "https://files.rcsb.org/download/2TCI.cif":
            return archive
        if "esearch.fcgi" in url:
            ids = [_PMID] if indexed else []
            return json.dumps({"esearchresult": {"count": str(len(ids)), "idlist": ids,
                               "retstart": "0", "retmax": str(len(ids))}}).encode()
        if url.endswith("/related_publications/2tci"):
            return b'{"2tci":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'
        assert "efetch.fcgi" in url
        requested, = parse_qs(urlsplit(url).query)["id"]
        return (f"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>{requested}</PMID>"
                "<Article><ArticleTitle>Structure report</ArticleTitle><Abstract><AbstractText>Finding.</AbstractText>"
                "</Abstract><PublicationTypeList><PublicationType>Retracted Publication</PublicationType>"
                "</PublicationTypeList></Article></MedlineCitation><PubmedData><ArticleIdList>"
                f'<ArticleId IdType="doi">{article_doi}</ArticleId></ArticleIdList></PubmedData>'
                "</PubmedArticle></PubmedArticleSet>").encode()

    deposited = sources.DepositedPrimary(hashlib.sha256(_CIF).hexdigest(), _PMID, sources.doi_url(_DOI))
    return sources.lookup_publications("2TCI", inspect_text=True, read=read,
                                       selected_chains=chains, deposited_primary=deposited), calls


@pytest.mark.parametrize("rest", [None, {}, {"pdbx_database_id_DOI": _DOI}])
def test_missing_rest_primary_fetches_file_primary_once_for_selected_chains(rest):
    lookup, calls = _lookup(rest=rest, chains=("A", "B"))
    paper, = lookup.publications
    assert paper.pmid == _PMID and paper.notices[0].kind == "retracted"
    assert "verified archive" in paper.citation.locator
    assert not paper.passages and paper.reference_locator is None
    assert lookup.search_coverage.fetched == 0
    assert sum(url.endswith(".cif") for url in calls) == sum("efetch.fcgi" in url for url in calls) == 1
    assert ("RCSB entry or primary citation unavailable" in lookup.problems) == (rest is None)


@pytest.mark.parametrize(("options", "retrieved", "diagnostic"), [
    ({"archive": _CIF + b"# changed"}, False, "differs"),
    ({"rest": {"pdbx_database_id_DOI": "10.1234/other"}}, False, "conflicts"),
    ({"article_doi": "10.1234/other"}, True, "did not confirm the DOI"),
    ({"rest": {"title": "An unpublished study", "journal_abbrev": "To be published"}}, False, "conflicts"),
    ({"chains": ()}, False, None),
])
def test_primary_fallback_rejects_unverified_or_conflicting_input(options, retrieved, diagnostic):
    lookup, calls = _lookup(**options)
    assert not lookup.publications
    assert any("efetch.fcgi" in url for url in calls) == retrieved
    if diagnostic:
        assert diagnostic in lookup.discovery_problem


@pytest.mark.parametrize("options", [
    {"rest": {"pdbx_database_id_PubMed": _PMID}},
    {"rest": {"pdbx_database_id_PubMed": "123"}},
    {"indexed": True},
])
def test_resolved_or_independently_retrieved_primary_skips_extra_requests(options):
    lookup, calls = _lookup(**options)
    assert len(lookup.publications) == 1
    assert not any(url.endswith(".cif") for url in calls)
    assert sum("efetch.fcgi" in url for url in calls) == 1
