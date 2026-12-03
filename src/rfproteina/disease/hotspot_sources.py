"""Public evidence for hotspot preview. Search results are not site annotations."""

from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from collections.abc import Callable
from dataclasses import dataclass
from http.client import HTTPException
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from rfproteina.disease.limits import slot

RCSB = "https://data.rcsb.org/rest/v1/core/entry/"
PUBMED = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SITE_DEFINITION = "https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/struct_site.html"
_PDB_ID = re.compile(r"(?:[0-9][A-Z0-9]{3}|PDB_[A-Z0-9]{8})", re.ASCII)
_PMID = re.compile(r"[1-9][0-9]{0,11}", re.ASCII)
_REPLY_LIMIT = 2 * 1024 * 1024


@dataclass(frozen=True)
class ReviewedSite:
    """A human-reviewed claim about a named site, not candidates mined from text."""

    site: str
    chain: str
    partner: str
    pmid: str
    locator: str
    anchors: tuple[str, ...]
    positions: tuple[tuple[str, str], ...]  # author residue number and component ID
    finding: str


@dataclass(frozen=True)
class ReviewedEntry:
    # Fingerprint of the reviewed CIF, excluding only hotspot columns.
    # Exact input bytes are hashed separately for every choice.
    reference_sha256: str
    sites: tuple[ReviewedSite, ...]


# Only reviewed, identified non-pathogenic research interactions have selectable
# evidence. An archive ID, taxonomy flag, host species or an article by itself
# is not enough to establish this scope (e.g. a host/pathogen complex).
REVIEWED_ENTRIES = {
    "1YCR": ReviewedEntry(
        reference_sha256="cb3e6953e9714ea3b49520583e898211f7c0250889b8a2e3e4c48dc1cd569bc1",
        sites=(
            ReviewedSite(
                site="p53 triad at the human MDM2 interface",
                chain="B",
                partner="A",
                pmid="8875929",
                locator="Abstract, the passage describing the interface and p53 triad",
                anchors=("the interface relies on", "Phe19, Trp23, and Leu26", "insert deep into the MDM2 cleft"),
                positions=(("19", "PHE"), ("23", "TRP"), ("26", "LEU")),
                finding="Kussie et al. identified three p53 side chains that anchor the peptide in MDM2's cleft.",
            ),
        ),
    ),
}


@dataclass(frozen=True)
class Citation:
    title: str
    url: str
    locator: str = ""

    def record(self) -> dict[str, str]:
        return {"title": self.title, "url": self.url, "locator": self.locator}


@dataclass(frozen=True)
class Publication:
    pmid: str
    citation: Citation
    passages: tuple[str, ...] = ()

    def supports(self, site: ReviewedSite) -> bool:
        # Each reviewed claim must be present in a single actual source passage.
        # Titles, snippets, and unrelated abstracts are never promoted.
        anchors = tuple(_plain(anchor) for anchor in site.anchors)
        return self.pmid == site.pmid and any(
            all(anchor in passage for anchor in anchors) for passage in map(_plain, self.passages)
        )


@dataclass(frozen=True)
class PublicationLookup:
    primary: Citation | None = None
    publications: tuple[Publication, ...] = ()
    problems: tuple[str, ...] = ()
    archive_site: bool = False


def public_entry_id(value: str) -> str | None:
    found = value.strip().upper()
    if not _PDB_ID.fullmatch(found):
        return None
    if found.startswith("PDB_0000") and _PDB_ID.fullmatch(found[-4:]):
        return found[-4:]
    return found


def permits_selection_source(source: str, entry_id: str, *, predicted: bool) -> bool:
    """Check source metadata before the downloaded coordinates are verified."""
    return not predicted and (
        source == "upload" or (source == "rcsb" and public_entry_id(entry_id) in REVIEWED_ENTRIES)
    )


def _plain(text: str) -> str:
    return " ".join(re.findall(r"[a-z0-9]+", text.casefold()))


def _eutils(endpoint: str, **parameters: str) -> str:
    return f"{PUBMED}{endpoint}.fcgi?{urlencode({'db': 'pubmed', 'tool': 'humanitys_last_disease', **parameters})}"


def _get(url: str, accept: str) -> bytes:
    request = Request(url, headers={"Accept": accept, "User-Agent": "Humanitys-Last-Disease hotspot preview"})
    with slot(url), urlopen(request, timeout=6) as response:
        data = response.read(_REPLY_LIMIT + 1)
    if not data or len(data) > _REPLY_LIMIT:
        raise ValueError("Empty or oversized source response.")
    return data


def _pmid(value: object) -> str | None:
    match = str(value)
    return match if _PMID.fullmatch(match) else None


def _title(element: ET.Element | None) -> str:
    return "" if element is None else " ".join("".join(element.itertext()).split())


def _articles(data: bytes, wanted: set[str], *, inspect_text: bool) -> tuple[Publication, ...]:
    try:
        tree = ET.fromstring(data)
    except LookupError as exc:
        # ElementTree uses LookupError for an unknown XML character encoding.
        raise ValueError("Unsupported PubMed XML encoding.") from exc
    if tree.tag != "PubmedArticleSet" or tree.find("ERROR") is not None:
        raise ValueError("Expected PubMed article records.")
    results = []
    for item in tree.findall("PubmedArticle/MedlineCitation"):
        pmid = _pmid(item.findtext("PMID"))
        title = _title(item.find("Article/ArticleTitle"))
        if pmid not in wanted or not title:
            continue
        publication_types = {_title(node).casefold() for node in item.findall("Article/PublicationTypeList/*")}
        primary = not publication_types.intersection({"review", "retracted publication", "retraction of publication"})
        passages = ()
        if inspect_text and primary:
            passages = tuple(_title(p) for p in item.findall("Article/Abstract/AbstractText"))
        results.append(Publication(pmid, Citation(title, f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"), passages))
    return tuple(results)


def lookup_publications(
    entry_id: str, *, inspect_text: bool, read: Callable[[str, str], bytes] | None = None,
) -> PublicationLookup:
    """Look up one public entry and its literature, once for all its chains."""
    entry_id = public_entry_id(entry_id)
    if entry_id is None:
        raise ValueError("Publication lookup needs a public PDB identifier.")
    read = _get if read is None else read
    primary = None
    primary_id = None
    archive_site = False
    problems: list[str] = []
    # Even with a failed archive request, a PubMed query for the public ID may
    # still find bibliographic context. Neither failure is reported as no match.
    try:
        entry = json.loads(read(RCSB + entry_id, "application/json"))
        if not isinstance(entry, dict) or public_entry_id(str(entry.get("rcsb_id", ""))) != entry_id:
            raise ValueError("RCSB did not confirm the requested ID.")
        citation = entry.get("rcsb_primary_citation") or {}
        primary_id = _pmid(citation.get("pdbx_database_id_PubMed"))
        if isinstance(citation.get("title"), str):
            url = (
                f"https://pubmed.ncbi.nlm.nih.gov/{primary_id}/"
                if primary_id else f"https://www.rcsb.org/structure/{entry_id}"
            )
            primary = Citation(citation["title"], url, "RCSB primary citation")
        archive_site = bool(entry.get("struct_site"))
    except (OSError, HTTPException, ValueError, AttributeError):
        problems.append("RCSB entry or primary citation unavailable")
    reviewed = REVIEWED_ENTRIES.get(entry_id) if inspect_text else None
    wanted = {site.pmid for site in reviewed.sites} if reviewed else set()
    if primary_id:
        wanted.add(primary_id)
    try:
        query = f'PDB/{entry_id}[si] OR "{entry_id}"[tiab]'
        term = _eutils("esearch", term=query, retmode="json", retmax="8")
        result = json.loads(read(term, "application/json"))["esearchresult"]
        ids = result["idlist"]
        if not isinstance(ids, list) or "ERROR" in result:
            raise ValueError("Expected an ESearch ID list.")
        wanted.update(pmid for value in ids[:8] if (pmid := _pmid(value)))
    except (OSError, HTTPException, ValueError, TypeError, KeyError):
        problems.append("PubMed search unavailable")
    publications = ()
    if wanted:
        try:
            url = _eutils("efetch", id=",".join(sorted(wanted)), retmode="xml")
            publications = _articles(read(url, "application/xml"), wanted, inspect_text=reviewed is not None)
            if wanted - {p.pmid for p in publications}:
                problems.append("One or more PubMed records unavailable")
        except (OSError, HTTPException, ValueError, ET.ParseError):
            problems.append("PubMed publication records unavailable")
    return PublicationLookup(primary, publications, tuple(problems), archive_site)
