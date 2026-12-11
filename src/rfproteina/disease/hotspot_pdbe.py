"""Entry-level reading from PDBe's text-mined PDB accession mentions."""

from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Callable
from dataclasses import replace
from http.client import HTTPException

from rfproteina.disease.hotspot_sources import Citation, doi_url, public_entry_id, publication_link

RELATED_PUBLICATIONS = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/"
_LIMIT = 24


def entry_mentions(
    entry_id: str, read: Callable[[str, str], bytes],
) -> tuple[tuple[Citation, ...], int | None, str | None]:
    """Read PDBe's exact-entry mentions, keeping articles and reviews identifiable."""
    entry_id = public_entry_id(entry_id)
    if entry_id is None:
        raise ValueError("PDBe lookup needs a public PDB identifier.")
    try:
        payload = json.loads(read(RELATED_PUBLICATIONS + entry_id.lower(), "application/json"))
        if not isinstance(payload, dict) or len(payload) != 1:
            raise ValueError("Expected one entry in the PDBe response.")
        key, data = next(iter(payload.items()))
        if public_entry_id(key) != entry_id or not isinstance(data, dict):
            raise ValueError("PDBe returned a different or invalid entry.")
        # cited_by links to the deposition paper, and uniprot_publications
        # links to a protein. Neither guarantees the article mentions this PDB ID.
        mentions = data.get("appears_without_citation")
        if not isinstance(mentions, dict) or not any(group in mentions for group in ("Articles", "Reviews")):
            raise ValueError("PDBe returned no readable entry-mention section.")
    except (OSError, HTTPException, ValueError, RecursionError):
        return (), None, "PDBe entry-mention lookup unavailable"

    records: dict[str, Citation] = {}
    dois: dict[str, set[str]] = defaultdict(set)
    incomplete = False
    for group, kind in (("Articles", "article"), ("Reviews", "review")):
        rows = mentions.get(group)
        if not isinstance(rows, list):
            incomplete = True
            continue
        for row in rows:
            if not isinstance(row, dict):
                incomplete = True
                continue
            # PDBe identifies these article records by PMID. A DOI from the
            # same record is an additional identifier for bibliography merging.
            link = publication_link(row.get("pubmed_id"), None)
            if not link:
                incomplete = True
                continue
            url, fallback = link
            title = row.get("title")
            title = " ".join(title.split()) if isinstance(title, str) else ""
            locator = f"PDBe {kind} mentioning PDB {entry_id} without citing its deposition paper"
            cite = Citation(title if title not in {"", ".", "?"} else fallback, url, locator)
            previous = records.setdefault(url, cite)
            if previous.title == fallback and cite.title != fallback:
                records[url] = replace(previous, title=cite.title)
            if doi := doi_url(row.get("doi")):
                dois[url].add(doi.casefold())

    issues = []
    if incomplete:
        issues.append("Some PDBe entry-mention records could not be read")
    if len(records) > _LIMIT:
        issues.append(f"Showing the first {_LIMIT} of {len(records)} distinct PDBe entry mentions")
    # A conflicting DOI cannot identify a second source as the same paper.
    citations = tuple(
        replace(cite, doi_url=next(iter(dois[url]))) if len(dois[url]) == 1 else cite
        for url, cite in list(records.items())[:_LIMIT]
    )
    return citations, len(citations), ". ".join(issues) or None
