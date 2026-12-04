"""PubMed editorial metadata is scoped to its article and to the direction of the link."""

import xml.etree.ElementTree as ET
from dataclasses import replace

import pytest

from rfproteina.disease import hotspot_sources as sources

_CLAIM = sources.ReviewedSite("example", "A", "B", "123", "Abstract", ("measured outcome",), (), "Example finding")


def _article(pmid="123", *, types=(), links=()):
    record = ET.Element("PubmedArticle")
    item = ET.SubElement(record, "MedlineCitation")
    ET.SubElement(item, "PMID").text = pmid
    article = ET.SubElement(item, "Article")
    ET.SubElement(article, "ArticleTitle").text = "Example article"
    abstract = ET.SubElement(article, "Abstract")
    ET.SubElement(abstract, "AbstractText").text = "The measured outcome was recorded."
    publication_types = ET.SubElement(article, "PublicationTypeList")
    for term, identifier in types:
        ET.SubElement(publication_types, "PublicationType", UI=identifier).text = term
    comments = ET.SubElement(item, "CommentsCorrectionsList")
    for relation, linked_pmid in links:
        entry = ET.SubElement(comments, "CommentsCorrections", RefType=relation)
        ET.SubElement(entry, "RefSource").text = "Example journal"
        if linked_pmid is not None:
            ET.SubElement(entry, "PMID").text = linked_pmid
    return record


def _read(*records, inspect_text=True):
    document = ET.Element("PubmedArticleSet")
    document.extend(records)
    return sources._articles(ET.tostring(document), {"123", "456"}, inspect_text=inspect_text)


@pytest.mark.parametrize(("relation", "kind"), [
    ("RetractionIn", "retracted"), ("RetractionOf", "retraction_notice"),
    ("ExpressionOfConcernIn", "concern"), ("ExpressionOfConcernFor", "concern_notice"),
    ("ErratumIn", "correction"), ("ErratumFor", "correction_notice"),
    ("CorrectedandRepublishedIn", "corrected_and_republished"),
    ("RetractedandRepublishedIn", "retracted_and_republished"), ("UpdateIn", "updated"),
])
def test_notice_identifies_affected_record_and_relationship(relation, kind):
    paper, other = _read(_article(links=[(relation, "456")]), _article("456"))
    notice, = paper.notices
    assert (notice.kind, notice.related_pmid) == (kind, "456")
    assert notice.reason.endswith(".") and not paper.passages
    assert not replace(paper, passages=("measured outcome",)).supports(_CLAIM)
    assert other.supports(replace(_CLAIM, pmid="456")) and not other.notices


@pytest.mark.parametrize(("term", "identifier", "kind"), [
    ("Retraction Notice", "", "retraction_notice"),
    ("Retraction of Publication", "", "retraction_notice"),
    ("Retracted Publication", "", "retracted"),
    ("Published Erratum", "", "correction_notice"),
    ("Expression of Concern", "", "concern_notice"),
    ("", "D016440", "retraction_notice"), ("", "D016441", "retracted"),
    ("", "D016425", "correction_notice"), ("", "D000075742", "concern_notice"),
])
def test_notice_from_publication_type_without_related_record(term, identifier, kind):
    (paper,) = _read(_article(types=[(term, identifier)]), inspect_text=False)
    assert [(notice.kind, notice.related_pmid) for notice in paper.notices] == [(kind, None)]


@pytest.mark.parametrize("linked", [None, "?", "9/invalid"])
def test_relationship_without_valid_related_pmid_is_kept_for_review(linked):
    (paper,) = _read(_article(links=[("ErratumIn", linked)]))
    (notice,) = paper.notices
    assert notice.kind == "correction" and notice.related_pmid is None
    assert "retract" not in notice.reason.casefold()


def test_duplicate_and_distinct_notices_have_stable_order_and_keep_links():
    links = [("ErratumIn", "311"), ("RetractionIn", "222"), ("ErratumIn", "3"), ("ErratumIn", "311")]
    types = [("Retracted Publication", "D016441")]
    (paper,) = _read(_article(types=types, links=links))
    (reordered,) = _read(_article(types=types, links=list(reversed(links))), inspect_text=False)
    assert paper.notices == reordered.notices
    assert [(item.kind, item.related_pmid) for item in paper.notices] == [
        ("retracted", "222"), ("correction", "3"), ("correction", "311"),
    ]


def test_replacement_and_unrelated_metadata_keep_their_own_evidence():
    record = _article(
        types=[("Corrected and Republished Article", "")],
        links=[(relation, "456") for relation in ("CorrectedandRepublishedFrom", "RetractedandRepublishedFrom",
               "UpdateOf", "RepublishedIn", "CommentIn", "ReprintOf")],
    )
    # A paper may discuss editorial notices as a subject.
    mesh = ET.SubElement(record.find("MedlineCitation"), "MeshHeadingList")
    heading = ET.SubElement(mesh, "MeshHeading")
    ET.SubElement(heading, "DescriptorName", UI="D012180").text = "Retraction Notice as Topic"
    (paper,) = _read(record)
    assert not paper.notices and paper.supports(_CLAIM)


@pytest.mark.parametrize(("anchors", "passages", "expected"), [
    ((), ("a measured outcome",), False),
    (("measured", "..."), ("a measured outcome",), False),
    (("measured",), ("an unmeasured outcome",), False),
    (("item 17",), ("item 170 was measured",), False),
    (("measured", "outcome"), ("We measured this", "The outcome was recorded"), False),
    (("pre-measured", "item 17"), ("PRE-measured: item 17.",), True),
])
def test_reviewed_anchors_require_complete_words_in_one_passage(anchors, passages, expected):
    (paper,) = _read(_article())
    assert replace(paper, passages=passages).supports(replace(_CLAIM, anchors=anchors)) is expected
