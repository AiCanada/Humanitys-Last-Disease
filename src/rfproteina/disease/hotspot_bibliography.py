"""Prioritize traceable reading for one structure without assigning sites to papers."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from enum import IntEnum

from rfproteina.disease.hotspot_sources import Citation


class Relevance(IntEnum):
    VERIFIED_STUDY = 0
    PRIMARY = 1
    ENTRY_REFERENCE = 2
    ENTRY_MENTION = 3
    INDEX_MATCH = 4
    PROTEIN_MATCH = 5


_REASONS = {
    Relevance.VERIFIED_STUDY: "Contains a reviewed finding for this chain and interaction.",
    Relevance.PRIMARY: "Designated as a primary publication for this structure.",
    Relevance.ENTRY_REFERENCE: "Listed as a reference for this structure.",
    Relevance.ENTRY_MENTION: "PDBe records an explicit mention of this PDB entry in the paper.",
    Relevance.INDEX_MATCH: "Returned by a literature lookup for this entry.",
    Relevance.PROTEIN_MATCH: "Returned by a literature lookup for the selected protein and organism.",
}


@dataclass(frozen=True)
class ReadingSuggestion:
    citation: Citation
    reason: str
    sources: tuple[str, ...]
    urls: tuple[str, ...]

    def record(self) -> dict[str, object]:
        return {"citation": self.citation.record(), "reason": self.reason, "sources": list(self.sources)}


def paper_identities(citations: Iterable[Citation]) -> dict[str, str]:
    """Merge a DOI and PMID only on an explicit, unambiguous cross-reference."""
    pmids_by_doi: dict[str, set[str]] = defaultdict(set)
    dois_by_pmid: dict[str, set[str]] = defaultdict(set)
    for cite in citations:
        if cite.doi_url and cite.url.startswith("https://pubmed.ncbi.nlm.nih.gov/"):
            pmid, doi = cite.url.casefold(), cite.doi_url.casefold()
            pmids_by_doi[doi].add(pmid)
            dois_by_pmid[pmid].add(doi)
    aliases = {}
    for doi, pmids in pmids_by_doi.items():
        if len(pmids) == 1:
            (pmid,) = pmids
            if len(dois_by_pmid[pmid]) == 1:
                aliases[doi] = pmid
    return aliases


def suggest_reading(
    records: Iterable[tuple[Citation, str, Relevance]], aliases: dict[str, str], flagged: set[str],
) -> tuple[ReadingSuggestion, ...]:
    """Select the first three distinct works by relevance, preserving source order for ties."""
    grouped: dict[str, list[tuple[Citation, str, Relevance]]] = {}
    for cite, source, relevance in records:
        url = cite.url.casefold()
        key = aliases.get(url, url)
        if key in flagged or not url.startswith(("https://doi.org/", "https://pubmed.ncbi.nlm.nih.gov/")):
            continue
        grouped.setdefault(key, []).append((cite, source, relevance))
    suggestions = []
    for group in sorted(grouped.values(), key=lambda group: min(row[2] for row in group))[:3]:
        cite, _, relevance = min(group, key=lambda row: row[2])
        suggestions.append(ReadingSuggestion(
            cite, _REASONS[relevance], tuple(dict.fromkeys(row[1] for row in group)),
            tuple(dict.fromkeys(row[0].url.casefold() for row in group)),
        ))
    return tuple(suggestions)
