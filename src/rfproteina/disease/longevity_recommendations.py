"""Recommend a literature review question for each target using curated study annotations."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from enum import StrEnum

from rfproteina.disease.longevity import LongevityTarget
from rfproteina.disease.longevity_studies import LONGEVITY_STUDIES, Evidence, LongevityStudy

REVIEW_METHOD = "longevity-review-v1"
REVIEW_EXPLANATION = (
    "These questions identify papers to review. A match means the studies report a difference in either direction. "
    "Mixed results include null comparisons or variation by subgroup or setting. Gaps refer only to this collection. "
    "Paper counts, structures, database coverage and model ratings carry no weight."
)
REVIEW_QUESTIONS = {
    "both": "Compare human genetics with mammalian survival",
    "human": "Review human genetic associations with longevity",
    "mammal": "Review target-specific mammalian survival studies",
}
_GENETICS = {Evidence.GENETIC, Evidence.GENETIC_NULL}
_MAMMAL = {Evidence.MODEL, Evidence.MODEL_VARIABLE, Evidence.MODEL_NULL}


class ReviewMatch(StrEnum):
    """Coverage of the requested question. These categories do not grade efficacy."""

    MATCH = "Matches the question"
    MIXED = "Mixed or context-dependent findings"
    NULL = "Only null results for a required comparison"
    GAP = "Missing evidence"


def _comparison(difference: bool, null: bool, variable: bool = False) -> ReviewMatch:
    if not difference and not variable:
        return ReviewMatch.NULL if null else ReviewMatch.GAP
    return ReviewMatch.MIXED if null or variable else ReviewMatch.MATCH


def _assess(kinds: set[Evidence], question: str) -> dict[str, ReviewMatch]:
    results = {}
    if question in {"human", "both"}:
        results["human genetics"] = _comparison(Evidence.GENETIC in kinds, Evidence.GENETIC_NULL in kinds)
    if question in {"mammal", "both"}:
        results["target-specific mammalian survival"] = _comparison(
            Evidence.MODEL in kinds, Evidence.MODEL_NULL in kinds, Evidence.MODEL_VARIABLE in kinds
        )
    return results


def _overall(results: Mapping[str, ReviewMatch]) -> ReviewMatch:
    """A required missing or null comparison cannot be rescued by findings from a different method."""
    for status in (ReviewMatch.GAP, ReviewMatch.NULL, ReviewMatch.MIXED):
        if status in results.values():
            return status
    return ReviewMatch.MATCH


_RESULT_TEXT = {
    ReviewMatch.MATCH: "difference reported",
    ReviewMatch.MIXED: "mixed or context-dependent",
    ReviewMatch.NULL: "null findings only",
    ReviewMatch.GAP: "missing from this collection",
}


@dataclass(frozen=True)
class ReviewRecommendation:
    """One review question, the evidence used and its study-specific qualifications."""

    target: LongevityTarget
    action: str
    studies: tuple[LongevityStudy, ...]
    question: str
    comparisons: dict[str, ReviewMatch]
    # Keyed by the omitted PMID. This measures dependence on one paper, not independent replication.
    sensitivity: dict[int, ReviewMatch]

    @property
    def match(self) -> ReviewMatch:
        return _overall(self.comparisons)

    @property
    def missing(self) -> tuple[str, ...]:
        return tuple(name for name, status in self.comparisons.items() if status == ReviewMatch.GAP)

    @property
    def rationale(self) -> str:
        return " ".join(f"{name.capitalize()} — {_RESULT_TEXT[status]}." for name, status in self.comparisons.items())

    @property
    def basis(self) -> dict[Evidence, list[int]]:
        groups: dict[Evidence, list[int]] = {}
        for study in self.studies:
            groups.setdefault(study.evidence, []).append(study.pmid)
        return groups

    @property
    def notes(self) -> dict[int, str]:
        return {study.pmid: study.review_note for study in self.studies if study.review_note}

    def record(self) -> dict:
        return {
            "method": REVIEW_METHOD,
            "symbol": self.target.symbol,
            "accession": self.target.accession,
            "action": self.action,
            "question": self.question,
            "match": self.match.value,
            "comparisons": {name: _RESULT_TEXT[status] for name, status in self.comparisons.items()},
            "missing": list(self.missing),
            "changed_match_if_omitted": {pmid: result.value for pmid, result in self.sensitivity.items()},
            "evidence": {kind.value: pmids for kind, pmids in self.basis.items()},
            "notes": self.notes,
        }


def _review_action(kinds: set[Evidence], question: str) -> str:
    """Choose a question within one target. A null finding stays visible regardless of paper count."""
    if question == "human" and kinds & _GENETICS:
        kinds = kinds & _GENETICS
    elif question == "mammal" and kinds & _MAMMAL:
        kinds = kinds - _GENETICS - {Evidence.MARKER}
    if Evidence.MODEL_VARIABLE in kinds:
        kinds = kinds | {Evidence.MODEL}
    if Evidence.GENETIC_NULL in kinds and Evidence.GENETIC in kinds:
        return "Compare variants and cohorts to understand why human associations differ."
    if Evidence.MODEL_NULL in kinds and Evidence.MODEL in kinds:
        return "Compare animal models with and without a survival effect before generalizing."
    if Evidence.GENETIC_NULL in kinds:
        return "Check which variants and populations the null genetic findings cover."
    if Evidence.MODEL_NULL in kinds:
        return "Review the null survival result before drawing conclusions from related outcomes."
    if Evidence.GENETIC in kinds and Evidence.MODEL in kinds:
        return "Compare the human genetic association with animal survival, keeping causal claims separate."
    if Evidence.MARKER in kinds and Evidence.MODEL in kinds:
        return "Check whether health status could explain the human biomarker association seen alongside animal data."
    if Evidence.GENETIC in kinds:
        return "Check allele, population and outcome definitions before generalizing the human association."
    if Evidence.MARKER in kinds:
        return "Check for confounding and reverse causation in the human biomarker results."
    if Evidence.MODEL in kinds and Evidence.INDIRECT in kinds:
        return "Check which animal survival findings isolate the target and which have other explanations."
    if Evidence.MODEL in kinds and Evidence.ORTHOLOG in kinds:
        return "Compare survival across species and check for sex-specific effects within each model."
    if Evidence.MODEL_VARIABLE in kinds:
        return "Compare subgroups and settings before generalizing the animal survival result."
    if Evidence.MODEL in kinds:
        return "Check how sex, model and sample size limit the animal survival findings."
    if Evidence.COMBINATION in kinds:
        return "Review the factors together. The survival studies cannot isolate this factor's contribution."
    if Evidence.ORTHOLOG in kinds:
        return "Check whether the model organism's gene and pathway measurements apply to the human protein."
    if Evidence.INDIRECT in kinds:
        return "Check target attribution. The survival evidence is indirect."
    if Evidence.CONTEXT in kinds:
        return "Seek survival evidence. The available findings cover related outcomes only."
    return "No recommendation available. No target-specific studies were found."


def recommend_reviews(
    targets: Mapping[str, LongevityTarget],
    studies: Iterable[LongevityStudy] = LONGEVITY_STUDIES,
    *,
    question: str = "both",
) -> list[ReviewRecommendation]:
    """Use each primary PMID once per matched protein, even for shared PDB entities and papers."""
    if question not in REVIEW_QUESTIONS:
        raise ValueError(f"Unknown longevity review question {question!r}")
    by_symbol = {target.symbol: target for target in targets.values()}
    papers: dict[str, list[LongevityStudy]] = {symbol: [] for symbol in by_symbol}
    seen: dict[int, LongevityStudy] = {}
    for study in studies:
        if study.pmid in seen:
            if seen[study.pmid] != study:
                raise ValueError(f"Conflicting longevity annotations for PMID {study.pmid}")
            continue
        seen[study.pmid] = study
        if study.evidence == Evidence.COMPARISON:
            continue
        if len(study.symbols) > 1 and study.evidence not in {Evidence.COMBINATION, Evidence.CONTEXT}:
            raise ValueError(f"Shared PMID {study.pmid} needs a joint or contextual annotation")
        for symbol in set(study.symbols).intersection(by_symbol):
            papers[symbol].append(study)

    reviews = []
    for symbol, target in sorted(by_symbol.items()):
        selected = tuple(sorted(papers[symbol], key=lambda paper: paper.pmid))
        kinds = {s.evidence for s in selected}
        comparisons = _assess(kinds, question)
        match = _overall(comparisons)
        sensitivity = {}
        for omitted in selected:
            remaining = {s.evidence for s in selected if s.pmid != omitted.pmid}
            alternative = _overall(_assess(remaining, question))
            if alternative != match:
                sensitivity[omitted.pmid] = alternative
        action = _review_action(kinds, question)
        reviews.append(ReviewRecommendation(target, action, selected, question, comparisons, sensitivity))
    return reviews
