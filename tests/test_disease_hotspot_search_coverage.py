"""PubMed result windows and independent EFetch failures in hotspot preview."""

import json
from urllib.parse import parse_qs, urlsplit

import pytest

from rfproteina.disease import hotspot_sources as sources


def _page(ids, *, total=None, **fields):
    return {
        "count": str(len(ids) if total is None else total), "retmax": str(len(ids)),
        "retstart": "0", "idlist": ids, **fields,
    }


def _papers(pmids):
    records = "".join(
        f"<PubmedArticle><MedlineCitation><PMID>{pmid}</PMID><Article><ArticleTitle>Paper {pmid}</ArticleTitle>"
        "</Article></MedlineCitation></PubmedArticle>" for pmid in pmids
    )
    return f"<PubmedArticleSet>{records}</PubmedArticleSet>".encode()


def _lookup(page, *, fetch=_papers, primary=None):
    batches = []

    def read(url, accept):
        if url == sources.RCSB + "9XYZ":
            return json.dumps({"rcsb_id": "9XYZ", "rcsb_primary_citation": {"pdbx_database_id_PubMed": primary}}).encode()
        if url == "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/9xyz":
            return b'{"9xyz":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'
        query = parse_qs(urlsplit(url).query)
        if "esearch.fcgi?" in url:
            assert query["retstart"] == ["0"] and query["retmax"] == ["24"]
            assert query["sort"] == ["pub_date"]
            result = page(query["term"][0]) if callable(page) else page
            return json.dumps({"esearchresult": result}).encode()
        assert "efetch.fcgi?" in url
        ids = query["id"][0].split(",")
        batches.append(ids)
        return fetch(ids)

    return sources.lookup_publications("9XYZ", inspect_text=False, read=read), batches


def test_bounded_window_reports_query_total_and_separately_fetches_the_archive_paper():
    ids = [str(i) for i in range(1, 25)]
    result, batches = _lookup(_page(ids, total=39), primary="99")
    assert result.search_coverage.record() == {"matched": 39, "returned": 24, "fetched": 24, "limit": 24}
    assert result.problems == ("The PubMed search returned the first 24 of 39 matching records",)
    assert [pmid for batch in batches for pmid in batch] == ["99", *ids]
    assert [len(batch) for batch in batches] == [8, 8, 8, 1]
    assert len(result.publications) == 25


def test_failed_and_incomplete_batches_leave_successful_search_and_archive_citations():
    ids = [str(i) for i in range(1, 19)]

    def fetch(batch):
        if batch[0] == "8":
            raise TimeoutError()
        if batch[0] == "16":
            return _papers(["17", "18"])
        return _papers(batch)

    result, batches = _lookup(_page(ids), primary="99", fetch=fetch)
    assert len(batches) == 3
    assert [p.pmid for p in result.publications] == ["99", *ids[:7], "17", "18"]
    assert result.search_coverage.record() == {"matched": 18, "returned": 18, "fetched": 9, "limit": 24}
    assert result.problems == (
        "PubMed publication records unavailable for PMID 8, 9, 10, 11, 12, 13, 14, 15 (request timed out)",
        "PubMed returned no usable record for PMID 16",
    )


def test_duplicate_pmid_with_a_titleless_notice_does_not_displace_other_records():
    def fetch(batch):
        duplicate = (
            b"<PubmedArticle><MedlineCitation><PMID>11</PMID><Article><PublicationTypeList>"
            b"<PublicationType>Retracted Publication</PublicationType></PublicationTypeList></Article>"
            b"</MedlineCitation></PubmedArticle>"
        )
        return _papers(batch).replace(b"</PubmedArticleSet>", duplicate + b"</PubmedArticleSet>")

    result, _ = _lookup(_page(["11", "12"]), fetch=fetch)
    assert [p.pmid for p in result.publications] == ["12"]
    assert result.search_coverage.record() == {"matched": 2, "returned": 2, "fetched": 1, "limit": 24}
    assert any("duplicate" in problem.casefold() for problem in result.problems)


@pytest.mark.parametrize(("page", "matched", "returned"), [
    ({"idlist": ["11"]}, None, ["11"]),
    (_page(["11"], count=True), None, ["11"]),
    (_page(["11"], retstart="1"), 1, ["11"]),
    (_page(["11"], retmax="0"), 1, ["11"]),
    (_page(["11", "11"]), 2, ["11"]),
    (_page(["11", "xyz"]), 2, ["11"]),
    (_page(["11"], total=2), 2, ["11"]),
])
def test_malformed_windows_preserve_valid_ids_for_review(page, matched, returned):
    result, _ = _lookup(page)
    assert [p.pmid for p in result.publications] == returned
    assert result.search_coverage.matched == matched
    assert result.search_coverage.returned == result.search_coverage.fetched == len(returned)
    assert result.problems == ("The PubMed result page had incomplete or inconsistent coverage",)


def test_empty_page_and_incorrectly_interpreted_queries_have_distinct_outcomes():
    result, batches = _lookup(_page([], warninglist={"outputmessages": ["No items found."]}))
    assert not batches and not result.problems
    assert result.search_coverage.record() == {"matched": 0, "returned": 0, "fetched": 0, "limit": 24}
    for message in ({"errorlist": {"fieldsnotfound": ["field"]}}, {"warninglist": {"phrasesignored": ["term"]}}):
        result, _ = _lookup(_page(["11"], **message))
        assert [p.pmid for p in result.publications] == ["11"]
        assert result.problems == ("PubMed reported a problem interpreting the search query",)


def test_unavailable_search_preserves_independently_identified_archive_citation():
    result, _ = _lookup({"idlist": "11"}, primary="99")
    assert result.problems == ("PubMed search unavailable",)
    assert [p.pmid for p in result.publications] == ["99"]
    assert result.search_coverage.record() == {"matched": None, "returned": 0, "fetched": 0, "limit": 24}


@pytest.mark.parametrize(("empty_field", "kept", "empty", "translated"), [
    ("Secondary Source ID", '"9XYZ"[tiab]', "PDB/9XYZ[si]", '"9XYZ"[Title/Abstract]'),
    ("Title/Abstract", "PDB/9XYZ[si]", '"9XYZ"[tiab]', '"pdb 9xyz"[Secondary Source ID]'),
])
def test_missing_accession_rechecked_in_each_field_and_fetched_once(empty_field, kept, empty, translated):
    missing = {"phrasesnotfound": ["9XYZ"], "fieldsnotfound": []}
    combined = 'PDB/9XYZ[si] OR "9XYZ"[tiab]'
    pages = {
        combined: _page(["12", "11"], querytranslation=translated, errorlist=missing),
        empty: _page([], querytranslation=empty, errorlist=missing, warninglist={"outputmessages": ["No items found."]}),
        kept: _page(["12", "11"], querytranslation=translated),
    }
    requests = []

    def page(term):
        requests.append(term)
        return pages[term]

    result, batches = _lookup(page, primary="12")
    assert requests == [combined, empty, kept]
    assert batches == [["12", "11"]] and result.problems == ()
    assert result.search_coverage.record() == {
        "matched": 2, "returned": 2, "fetched": 2, "limit": 24, "confirmed_empty_field": empty_field,
    }


@pytest.mark.parametrize("fault", [
    "wrong_phrase", "another_error", "irrelevant_translation", "nonempty_other_arm", "wrong_empty_translation",
    "malformed_empty_page", "replayed_other_results", "unavailable", "warning",
])
def test_ambiguous_or_failed_confirmation_retains_original_partial_result(fault):
    missing = {"phrasesnotfound": ["9XYZ"], "fieldsnotfound": []}
    combined = 'PDB/9XYZ[si] OR "9XYZ"[tiab]'
    translation = '"9XYZ"[Title/Abstract]'
    pages = {
        combined: _page(["11"], querytranslation=translation, errorlist=missing),
        "PDB/9XYZ[si]": _page([], querytranslation="PDB/9XYZ[si]", errorlist=missing),
        '"9XYZ"[tiab]': _page(["11"], querytranslation=translation),
    }
    if fault == "wrong_phrase":
        pages[combined]["errorlist"] = {"phrasesnotfound": ["XYZ"]}
    elif fault == "another_error":
        pages[combined]["errorlist"] = {**missing, "fieldsnotfound": ["bad"]}
    elif fault == "irrelevant_translation":
        pages[combined]["querytranslation"] = '"9XYZ"[All Fields]'
    elif fault == "nonempty_other_arm":
        pages["PDB/9XYZ[si]"] = _page(["12"], querytranslation="PDB/9XYZ[si]")
    elif fault == "wrong_empty_translation":
        pages["PDB/9XYZ[si]"]["querytranslation"] = "ignored"
    elif fault == "malformed_empty_page":
        pages["PDB/9XYZ[si]"]["retmax"] = "1"
    elif fault == "replayed_other_results":
        pages['"9XYZ"[tiab]']["idlist"] = ["12"]
    elif fault == "warning":
        pages["PDB/9XYZ[si]"]["warninglist"] = {"phrasesignored": ["9XYZ"]}

    def page(term):
        if fault == "unavailable" and term != combined:
            raise TimeoutError()
        return pages[term]

    result, batches = _lookup(page)
    assert result.problems == ("PubMed reported a problem interpreting the search query",)
    assert result.search_coverage.confirmed_empty_field is None
    assert [p.pmid for p in result.publications] == ["11"] and batches == [["11"]]


@pytest.mark.parametrize("warning", [
    {"quotedphrasesnotfound": ['"9XYZ"[tiab]']},
    {"quotedphrasesnotfound": ['"9XXZ"[tiab]']},
    {"quotedphrasesnotfound": ['"9XYZ"[ti]']},
    {"quotedphrasesnotfound": ['"9XYZ"[tiab]'], "phrasesignored": ["extra"]},
])
def test_only_the_exact_empty_quoted_field_can_leave_a_valid_accession_match(warning):
    tiab, si = '"9XYZ"[tiab]', "PDB/9XYZ[si]"
    translated = '"pdb 9xyz"[Secondary Source ID]'
    pages = {
        f"{si} OR {tiab}": _page(["11"], querytranslation=translated, warninglist=warning),
        tiab: _page([], querytranslation=tiab, warninglist={**warning, "outputmessages": ["No items found."]}),
        si: _page(["11"], querytranslation=translated),
    }
    result, _ = _lookup(pages.__getitem__)
    if warning == {"quotedphrasesnotfound": [tiab]}:
        assert result.search_coverage.confirmed_empty_field == "Title/Abstract" and not result.problems
    else:
        assert result.search_coverage.confirmed_empty_field is None
        assert result.problems == ("PubMed reported a problem interpreting the search query",)


@pytest.mark.parametrize("fault", [None, "extra_warning", "wrong_translation", "positive_field", "inconsistent_window",
                                   "wrong_phrase", "network_failure"])
def test_empty_union_requires_independent_consistent_field_results_and_reports_both_fields(fault):
    from rfproteina.disease.hotspot_preview import Card
    from rfproteina.disease.ui import _render_hotspot_evidence

    si, tiab = "PDB/9XYZ[si]", '"9XYZ"[tiab]'
    union = f"{si} OR {tiab}"
    missing = {"phrasesnotfound": ["9XYZ"], "fieldsnotfound": []}
    warning = {"quotedphrasesnotfound": [tiab], "phrasesignored": [], "outputmessages": ["No items found."]}
    pages = {
        union: _page([], querytranslation=union, errorlist=missing, warninglist=warning),
        si: _page([], querytranslation=si, errorlist=missing, warninglist={"outputmessages": ["No items found."]}),
        tiab: _page([], querytranslation=tiab, warninglist=warning),
    }
    if fault == "extra_warning":
        pages[union]["warninglist"] = {**warning, "phrasesignored": ["other"]}
    elif fault == "wrong_translation":
        pages[union]["querytranslation"] = "9XYZ[All Fields]"
    elif fault == "positive_field":
        pages[tiab] = _page(["11"], querytranslation=tiab)
    elif fault == "inconsistent_window":
        pages[si]["retmax"] = "1"
    elif fault == "wrong_phrase":
        pages[tiab]["warninglist"] = {**warning, "quotedphrasesnotfound": ['"OTHER"[tiab]']}

    def read(term):
        if fault == "network_failure" and term == tiab:
            raise TimeoutError()
        return pages[term]

    result, batches = _lookup(read, primary="11")
    coverage = result.search_coverage
    assert batches == [["11"]] and (coverage.matched, coverage.returned, coverage.fetched) == (0, 0, 0)
    card = Card("selector", "9XYZ", "A", search_coverage=coverage)
    html = _render_hotspot_evidence(card, manual=False)
    if fault is None:
        assert result.problems == () and coverage.record()["confirmed_empty_fields"] == ["Secondary Source ID", "Title/Abstract"]
        assert "confirmed_empty_field" not in coverage.record()
        assert html.count("PubMed confirmed zero matches") == 1
        assert "both Secondary Source ID and Title/Abstract" in html
    else:
        assert result.problems == ("PubMed reported a problem interpreting the search query",)
        assert "confirmed_empty_fields" not in coverage.record() and "PubMed confirmed zero" not in html
