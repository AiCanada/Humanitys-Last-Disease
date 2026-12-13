"""Exercise the study rules independently of live deposits, database coverage and optional models."""

import json
import re
from dataclasses import replace

import pytest

from rfproteina.disease import cli, ui
from rfproteina.disease.longevity import LONGEVITY_TARGETS, LongevityTarget
from rfproteina.disease.longevity_recommendations import (
    REVIEW_METHOD,
    REVIEW_QUESTIONS,
    ReviewMatch,
    recommend_reviews,
)
from rfproteina.disease.longevity_studies import LONGEVITY_STUDIES, Evidence
from tests.helpers.disease import block_live_calls

TARGETS = {t.accession: t for t in LONGEVITY_TARGETS}
PAPERS = {s.pmid: s for s in LONGEVITY_STUDIES}


def _reviews(question="both", studies=LONGEVITY_STUDIES):
    return {r.target.symbol: r for r in recommend_reviews(TARGETS, studies, question=question)}


def test_panel_coverage_does_not_imply_efficacy_or_prioritize_jellyfish_links():
    rows = _reviews()
    assert list(rows) == sorted(t.symbol for t in LONGEVITY_TARGETS)
    assert {s.evidence for s in LONGEVITY_STUDIES} == set(Evidence)
    assert {symbol for symbol, r in rows.items() if r.match == ReviewMatch.MATCH} == {"KL"}
    assert {symbol for symbol, r in rows.items() if r.match == ReviewMatch.MIXED} == {"IGF1R", "TERT"}
    assert {symbol for symbol, r in rows.items() if r.match == ReviewMatch.NULL} == {"SIRT1"}
    assert len([r for r in rows.values() if r.match == ReviewMatch.GAP]) == 15
    for row in rows.values():
        assert all(row.target.symbol in s.symbols for s in row.studies)
        assert set(row.notes) <= {s.pmid for s in row.studies}
        assert all(s.evidence != Evidence.COMPARISON for s in row.studies)
        assert row.record()["method"] == REVIEW_METHOD
    assert all((s.evidence == Evidence.COMPARISON) == (not s.symbols) for s in LONGEVITY_STUDIES)
    assert _reviews(studies=[s for s in LONGEVITY_STUDIES if s.symbols]) == rows


def test_same_paper_or_different_order_cannot_change_any_recommendation():
    reversed_targets = dict(reversed(list(TARGETS.items())))
    for question in REVIEW_QUESTIONS:
        expected = recommend_reviews(TARGETS, question=question)
        assert recommend_reviews(reversed_targets, reversed(LONGEVITY_STUDIES * 2), question=question) == expected
    paper = PAPERS[19915151]
    with pytest.raises(ValueError, match="19915151"):
        recommend_reviews(TARGETS, [paper, replace(paper, evidence=Evidence.GENETIC_NULL)])
    with pytest.raises(ValueError, match="27984723"):
        recommend_reviews(TARGETS, [replace(PAPERS[27984723], evidence=Evidence.MODEL)])


def test_association_null_and_subgroup_findings_survive_changes_of_question():
    human, mammal = _reviews("human"), _reviews("mammal")
    assert human["SIRT1"].match == ReviewMatch.NULL
    assert mammal["SIRT1"].match == ReviewMatch.MIXED
    assert human["SIRT1"].action != mammal["SIRT1"].action
    assert mammal["SIRT1"].basis[Evidence.MODEL_NULL] == [20975665, 23941528]
    assert human["TERT"].match == ReviewMatch.MIXED
    assert mammal["TERT"].match == ReviewMatch.MATCH
    assert human["IGF1R"].match == ReviewMatch.MATCH
    assert mammal["IGF1R"].match == ReviewMatch.MIXED
    assert {12483226, 22132081, 23898955} <= set(mammal["IGF1R"].notes)
    assert mammal["SIRT6"].match == ReviewMatch.MIXED
    assert human["APOE"].match == human["FOXO3"].match == ReviewMatch.MATCH
    assert mammal["APOE"].missing == ("target-specific mammalian survival",)
    assert human["FGF21"].missing == ("human genetics",)
    assert human["FGF21"].basis[Evidence.MARKER] == [29955888, 39302236]
    assert human["MTOR"].match == ReviewMatch.GAP
    assert mammal["MTOR"].basis[Evidence.CONTEXT] == [33977284]
    assert mammal["MTOR"].basis[Evidence.MODEL] == [23994476]
    combined = _reviews()
    assert combined["SIRT1"].comparisons == {
        "human genetics": ReviewMatch.NULL,
        "target-specific mammalian survival": ReviewMatch.MIXED,
    }
    assert combined["TERT"].comparisons == {
        "human genetics": ReviewMatch.MIXED,
        "target-specific mammalian survival": ReviewMatch.MATCH,
    }
    assert combined["IGF1R"].comparisons == {
        "human genetics": ReviewMatch.MATCH,
        "target-specific mammalian survival": ReviewMatch.MIXED,
    }


def test_sensitivity_recomputes_the_answer_with_each_distinct_paper_omitted():
    human = _reviews("human")
    assert human["TERT"].sensitivity == {19915151: ReviewMatch.NULL, 22136229: ReviewMatch.MATCH}
    assert human["FOXO3"].sensitivity == {}
    assert _reviews("mammal")["SRSF1"].sensitivity == {42875585: ReviewMatch.GAP}
    assert _reviews()["IGF1R"].sensitivity == {18316725: ReviewMatch.GAP}
    for question in REVIEW_QUESTIONS:
        for review in _reviews(question).values():
            for study in review.studies:
                remaining = [s for s in review.studies if s.pmid != study.pmid]
                [changed] = recommend_reviews({review.target.accession: review.target}, remaining, question=question)
                assert review.sensitivity.get(study.pmid, review.match) == changed.match
                assert (study.pmid in review.sensitivity) == (review.match != changed.match)


def test_related_outcomes_orthologs_and_joint_interventions_do_not_stand_in_for_single_targets():
    rows = _reviews("mammal")
    for symbol in ("MYC", "KLF4", "POU5F1", "SOX2", "CDKN2A", "PRKAA2", "TFEB", "NAMPT"):
        assert rows[symbol].match == ReviewMatch.GAP
    assert rows["MYC"].basis[Evidence.COMBINATION] == [27984723, 36251933]
    assert rows["SOX2"].basis[Evidence.COMBINATION] == [27984723, 36251933, 38381405, 39259812]
    assert 32485135 in rows["CDKN2A"].notes
    assert 28281664 in rows["PRKAA2"].basis[Evidence.INDIRECT]
    assert 36419219 in rows["TFEB"].basis[Evidence.ORTHOLOG]
    assert rows["NAMPT"].basis[Evidence.INDIRECT] == [31204283]
    for symbol in ("KL", "APOE"):
        assert 32282020 in rows[symbol].basis[Evidence.CONTEXT]


def test_empty_catalog_and_unknown_question_are_explicit():
    assert recommend_reviews({}) == []
    [review] = recommend_reviews({"test": LongevityTarget("UNKNOWN", "test")})
    assert review.match == ReviewMatch.GAP and len(review.missing) == 2
    assert not review.studies and "No recommendation" in review.action
    with pytest.raises(ValueError, match="Unknown longevity review question"):
        recommend_reviews(TARGETS, question="bogus")


def test_context_and_null_results_never_get_upgraded_by_repeated_reports():
    context = PAPERS[33977284]
    papers = [replace(context, pmid=n) for n in range(1, 40)]
    assert _reviews("human", papers)["MTOR"].match == ReviewMatch.GAP
    association = PAPERS[19915151]
    mixed = [replace(association, pmid=n) for n in range(1, 40)] + [PAPERS[22136229]]
    review = _reviews("human", mixed)["TERT"]
    assert review.match == ReviewMatch.MIXED and review.sensitivity == {22136229: ReviewMatch.MATCH}
    only_null = _reviews("mammal", [PAPERS[23941528]])["SIRT1"]
    assert only_null.match == ReviewMatch.NULL


def test_picker_links_each_review_to_visible_sources_and_preserves_the_paper_list():
    page = ui._longevity_studies_html(TARGETS)
    reviews, studies = page.split('id="longevity-papers"', 1)
    assert "Longevity research recommendations" in reviews
    for question in REVIEW_QUESTIONS:
        assert f'data-longevity-reviews="{question}"' in reviews
    assert reviews.count('class="review-target"') == len(TARGETS) * len(REVIEW_QUESTIONS)
    assert "Without " in reviews
    assert 'name="pick"' not in reviews
    citations = set(re.findall(r'href="#longevity-study-(\d+)"', reviews))
    assert citations == {str(s.pmid) for s in LONGEVITY_STUDIES if s.symbols}
    for pmid in citations:
        assert studies.count(f'id="longevity-study-{pmid}"') == 1
    assert ui._longevity_studies_html({}) == ""


def test_offline_question_and_machine_readable_recommendations(monkeypatch, capsys):
    block_live_calls(monkeypatch)
    monkeypatch.setattr(cli, "start_log", lambda *a: pytest.fail("no session for offline review"))
    assert cli.main(["longevity-studies", "--recommendations-json", "--question", "human", "TERT", "O14746"]) == 0
    output = json.loads(capsys.readouterr().out)
    assert output == json.loads(json.dumps([_reviews("human")["TERT"].record()]))
    assert cli.main(["longevity-studies", "--recommendations", "--question", "mammal", "SRSF1"]) == 0
    text = capsys.readouterr().out
    assert "Without PMID 42875585" in text and "Missing evidence" in text
    assert "https://doi.org/" not in text and "TERT" not in text
