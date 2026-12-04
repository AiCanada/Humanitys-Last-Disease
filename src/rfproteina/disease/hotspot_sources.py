"""Public evidence for hotspot preview. Search results are not site annotations."""

from __future__ import annotations

import hashlib
import json
import re
import socket
import time
import xml.etree.ElementTree as ET
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from email.utils import parsedate_to_datetime
from http.client import HTTPException, IncompleteRead
from typing import Literal
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

from rfproteina.disease.limits import slot

RCSB = "https://data.rcsb.org/rest/v1/core/entry/"
PUBMED = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
_NCBI_WEB_EUTILS = "https://www.ncbi.nlm.nih.gov/entrez/eutils/"
SITE_DEFINITION = "https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/struct_site.html"
_PDB_ID = re.compile(r"(?:[0-9][A-Z0-9]{3}|PDB_[A-Z0-9]{8})", re.ASCII)
_PMID = re.compile(r"[1-9][0-9]{0,11}", re.ASCII)
_DOI = re.compile(r"(?:https?://(?:dx\.)?doi\.org/|doi:\s*)?(10\.[0-9]{4,9}/[^\s\x00-\x1f\x7f]+)", re.IGNORECASE)
_REPLY_LIMIT = 2 * 1024 * 1024
_SEARCH_LIMIT = 24
_FETCH_BATCH = 8
_PROTEIN_SEARCH_LIMIT = 8
_QUERY_PROBLEM = "PubMed reported a problem interpreting the search query"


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
    experimental_method: str | None = None


@dataclass(frozen=True)
class ReviewedEntry:
    # Fingerprint of the reviewed CIF, excluding only hotspot columns.
    # Exact input bytes are hashed separately for every choice.
    reference_sha256: str
    sites: tuple[ReviewedSite, ...]


def _bovine_ubiquitin_iuim(chain: str, partner: str) -> ReviewedSite:
    return ReviewedSite(
        site="Ubiquitin recognition by the Rabex-5 inverted motif",
        chain=chain,
        partner=partner,
        pmid="16462746",
        locator="Abstract, description of the first ubiquitin-binding site",
        anchors=("inverted ubiquitin-interacting motif", "canonical Ile44 hydrophobic patch on ubiquitin"),
        positions=(("44", "ILE"),),
        finding="Lee et al. identify Ile44 as the centre of the ubiquitin surface bound by the Rabex-5 motif.",
        experimental_method="X-ray crystallography",
    )


def _human_rabex_miu(chain: str, partner: str) -> ReviewedSite:
    return ReviewedSite(
        site="Ubiquitin binding to the human Rabex-5 MIU helix",
        chain=chain, partner=partner, pmid="16499958",
        locator="Abstract, MIU and canonical ubiquitin surface. Contact verified in the deposited coordinates.",
        anchors=("motif interacting with ubiquitin", "opposite orientation", "Ile44(Ub)-based surface"),
        positions=(("44", "ILE"),),
        finding="The Penengo et al. structure places the Ile44 side chain of ubiquitin against the Rabex-5 MIU helix.",
        experimental_method="X-ray crystallography",
    )


def _human_rabex_ruz(chain: str, partner: str) -> ReviewedSite:
    return ReviewedSite(
        site="Ubiquitin binding to the human Rabex-5 zinc finger",
        chain=chain, partner=partner, pmid="16499958",
        locator="Abstract, RUZ binding surface. Contact verified in the deposited coordinates.",
        anchors=("Rabex-5 ubiquitin binding zinc finger", "surface of Ub centered on Asp58(Ub)"),
        positions=(("58", "ASP"),),
        finding="Penengo et al. identified the ubiquitin surface centred on Asp58 at the Rabex-5 zinc finger.",
        experimental_method="X-ray crystallography",
    )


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
                experimental_method="X-ray crystallography",
            ),
            ReviewedSite(
                site="p53 triad at the human MDM2 interface",
                chain="B",
                partner="A",
                pmid="20226197",
                locator="Abstract checked at lookup. Residue-level MDM2 results reviewed in Table 3.",
                anchors=(
                    "(17-28)p53 (ETFSDLWKLLPE)", "Phe, Trp, and Leu dominate",
                    "(17-28)p53 binding to MDM2", "Ala scanning mutational analysis of PMI and (17-28)p53",
                ),
                positions=(("19", "PHE"), ("23", "TRP"), ("26", "LEU")),
                finding=(
                    "Li et al. found that replacing p53 Phe19 or Trp23 with alanine weakened MDM2 binding "
                    "beyond reliable quantification. Replacing Leu26 also reduced binding."
                ),
                experimental_method="Alanine scanning with a surface plasmon resonance competition assay",
            ),
        ),
    ),
    "2FID": ReviewedEntry(
        reference_sha256="2ce87fae66be771b94ea6e1c93c9cb272caa0d1061a21e6375718d5e73f860c7",
        sites=(_bovine_ubiquitin_iuim("A", "B"),),
    ),
    "2C7M": ReviewedEntry(
        reference_sha256="347ef343f42a99a354ad544149039ba254c69f6950b67e085e7523c54add7333",
        sites=(_human_rabex_miu("B", "A"),),
    ),
    "2C7N": ReviewedEntry(
        reference_sha256="e1985f2127a690f3a7764904c4ea6ab16cbf106cd3aaed69de0256fc13970676",
        sites=(
            _human_rabex_miu("B", "A"), _human_rabex_miu("D", "C"), _human_rabex_miu("F", "E"),
            _human_rabex_miu("H", "G"), _human_rabex_miu("J", "I"), _human_rabex_miu("L", "K"),
            _human_rabex_ruz("H", "I"), _human_rabex_ruz("J", "C"),
        ),
    ),
    "2FIF": ReviewedEntry(
        reference_sha256="da9ddd6008a0fd4b18e97815360ba5666171f9fa6b26b65491ab6a457bc08670",
        sites=(
            _bovine_ubiquitin_iuim("A", "B"),
            _bovine_ubiquitin_iuim("C", "D"),
            _bovine_ubiquitin_iuim("E", "F"),
            ReviewedSite(
                site="Ubiquitin recognition by the Rabex-5 A20 zinc finger",
                chain="E",
                partner="B",
                pmid="16462746",
                locator="Abstract, description of the second ubiquitin-binding site",
                anchors=("diaromatic patch on the A20 zinc finger", "polar region centered on Asp58 of ubiquitin"),
                positions=(("58", "ASP"),),
                finding="Lee et al. observed the Rabex-5 A20 zinc finger binding the surface around ubiquitin Asp58.",
                experimental_method="X-ray crystallography",
            ),
        ),
    ),
}


@dataclass(frozen=True)
class Citation:
    title: str
    url: str
    locator: str = ""
    # An explicit cross-reference helps merge bibliography records. It is
    # discovery metadata and does not participate in a study choice's identity.
    doi_url: str | None = field(default=None, compare=False, repr=False)
    entry_reference_status: Literal["to_be_published", "no_article_identifier"] | None = None

    def record(self) -> dict[str, str]:
        record = {"title": self.title, "url": self.url, "locator": self.locator}
        if self.entry_reference_status:
            record["entry_reference_status"] = self.entry_reference_status
        return record


def to_be_published(journal: object) -> bool:
    return isinstance(journal, str) and " ".join(journal.casefold().split()) == "to be published"


@dataclass(frozen=True)
class DepositedPrimary:
    """The file and article identifiers from a single mmCIF primary-citation row."""

    sha256: str
    pmid: str
    doi_url: str | None


@dataclass(frozen=True)
class PublicationNotice:
    """Editorial metadata about one PubMed record, with the related record when known."""

    kind: str
    reason: str
    related_pmid: str | None = None


# NLM assigns reciprocal links. An "In" link can point to a notice or
# replacement; "For" and "Of" identify a notice about a different article.
# Plain reprints, comments, and links from a replacement to its predecessor
# carry no editorial restriction on the current paper.
_NOTICE_RELATIONS = {
    "RetractionIn": "retracted",
    "RetractedandRepublishedIn": "retracted_and_republished",
    "ExpressionOfConcernIn": "concern",
    "CorrectedandRepublishedIn": "corrected_and_republished",
    "ErratumIn": "correction",
    "UpdateIn": "updated",
    "RetractionOf": "retraction_notice",
    "ExpressionOfConcernFor": "concern_notice",
    "ErratumFor": "correction_notice",
}
_NOTICE_TYPES = {
    "D016441": "retracted", "retracted publication": "retracted",
    "D016440": "retraction_notice", "retraction notice": "retraction_notice",
    "retraction of publication": "retraction_notice",
    "D000075742": "concern_notice", "expression of concern": "concern_notice",
    "D016425": "correction_notice", "published erratum": "correction_notice",
}
# Display the strongest evidence first, independently of publisher XML ordering.
_NOTICE_REASONS = {
    "retracted_and_republished": "PubMed identifies this paper as retracted and links a republished version.",
    "retracted": "PubMed identifies this paper as retracted.",
    "concern": "PubMed links an expression of concern about this paper.",
    "corrected_and_republished": "PubMed links a corrected and republished version of this paper.",
    "correction": "PubMed links a correction. Its effect on the cited finding needs review.",
    "updated": "PubMed links a later update. The cited finding needs review against that version.",
    "retraction_notice": "This PubMed record is a retraction notice about another paper.",
    "concern_notice": "This PubMed record is an expression of concern about another paper.",
    "correction_notice": "This PubMed record is a correction notice for another paper.",
}


@dataclass(frozen=True)
class Publication:
    pmid: str
    citation: Citation
    passages: tuple[str, ...] = ()
    notices: tuple[PublicationNotice, ...] = ()
    reference_locator: str | None = None

    def supports_hspbp1_domain(self) -> bool:
        """Raynes and Guerriero assayed binding to a domain, without resolving a residue."""
        if self.notices or self.pmid != "9830037" or self.citation.doi_url != doi_url("10.1074/jbc.273.49.32883"):
            return False
        sentence = "the atpase domain of hsp70 demonstrated binding to hspbp1"
        return any(sentence == _plain(part) for passage in self.passages for part in re.split(r"[.!?]", passage))

    def supports(self, site: ReviewedSite) -> bool:
        # Each reviewed claim must be present in a single actual source passage.
        # Titles, snippets, and unrelated abstracts are never promoted.
        if self.notices or self.pmid != site.pmid:
            return False
        anchors = tuple(_plain(anchor) for anchor in site.anchors)
        if not anchors or not all(anchors):
            return False
        phrases = tuple(f" {anchor} " for anchor in anchors)
        for passage in self.passages:
            words = f" {_plain(passage)} "
            if all(phrase in words for phrase in phrases):
                return True
        return False


@dataclass(frozen=True)
class SearchCoverage:
    """Reported total, distinct valid search IDs, and usable records from those IDs."""

    matched: int | None
    returned: int
    fetched: int
    confirmed_empty_field: str | None = None
    confirmed_empty_fields: tuple[str, ...] = ()
    limit: int = _SEARCH_LIMIT

    def record(self) -> dict[str, str | int | list[str] | None]:
        record: dict[str, str | int | list[str] | None] = {
            "matched": self.matched, "returned": self.returned, "fetched": self.fetched, "limit": self.limit,
        }
        if self.confirmed_empty_field:
            record["confirmed_empty_field"] = self.confirmed_empty_field
        if len(self.confirmed_empty_fields) > 1:
            record["confirmed_empty_fields"] = list(self.confirmed_empty_fields)
        return record


@dataclass(frozen=True)
class ProteinSearch:
    """Bibliography for particular deposited chains of one polymer entity."""

    chains: tuple[str, ...]
    accession: str = ""
    organism: str = ""
    reference_ranges: tuple[tuple[int, int], ...] = ()
    coverage: SearchCoverage | None = None
    publications: tuple[Publication, ...] = ()
    problem: str | None = None
    name: str = ""
    query: str = ""
    initial_query: str = ""
    initial_matched: int | None = None
    recovery: str = ""

    def record(self) -> dict[str, object]:
        return {
            "chains": list(self.chains), "accession": self.accession, "organism": self.organism,
            "name": self.name, "query": self.query,
            **({"initial_query": self.initial_query, "initial_matched": self.initial_matched,
                "recovery": self.recovery} if self.recovery else {}),
            "reference_ranges": [list(segment) for segment in self.reference_ranges],
            "coverage": self.coverage.record() if self.coverage else None, "problem": self.problem,
        }


@dataclass(frozen=True)
class PublicationLookup:
    primary: Citation | None = None
    publications: tuple[Publication, ...] = ()
    problems: tuple[str, ...] = ()
    archive_site: bool = False
    search_coverage: SearchCoverage | None = None
    linked_citations: tuple[Citation, ...] = ()
    discovery_problem: str | None = None
    pdbe_record_count: int | None = None
    linked_publications: tuple[Publication, ...] = ()
    protein_searches: tuple[ProteinSearch, ...] = ()

    def for_chain(self, chain: str | None) -> PublicationLookup:
        """Keep another selected entity's protein bibliography off this card."""
        if not self.protein_searches:
            return self
        searches = tuple(search for search in self.protein_searches if chain in search.chains)
        found = {paper.pmid: paper for paper in self.publications}
        for search in searches:
            for paper in search.publications:
                if paper.pmid not in found:
                    locator = f"PubMed protein search for {search.accession} ({search.organism})"
                    found[paper.pmid] = replace(paper, citation=replace(paper.citation, locator=locator))
        trouble = dict.fromkeys(part for part in (
            self.discovery_problem, *(search.problem for search in searches)
        ) if part)
        return replace(self, publications=tuple(found.values()), protein_searches=searches,
                       discovery_problem=". ".join(trouble) or None)


def public_entry_id(value: str) -> str | None:
    found = value.strip().upper()
    if not _PDB_ID.fullmatch(found):
        return None
    if found.startswith("PDB_0000") and _PDB_ID.fullmatch(found[-4:]):
        return found[-4:]
    return found


def permits_selection_source(source: str, entry_id: str, *, predicted: bool) -> bool:
    """Check source metadata for manual entry before verifying the downloaded coordinates."""
    return not predicted and (
        source == "upload" or (source == "rcsb" and public_entry_id(entry_id) == "1YCR")
    )


def _plain(text: str) -> str:
    return " ".join(re.findall(r"[a-z0-9]+", text.casefold()))


def _eutils(endpoint: str, **parameters: str) -> str:
    return f"{PUBMED}{endpoint}.fcgi?{urlencode({'db': 'pubmed', 'tool': 'humanitys_last_disease', **parameters})}"


def _temporary_connection_failure(exc: BaseException) -> bool:
    reason = exc.reason if isinstance(exc, URLError) else exc
    if isinstance(reason, socket.gaierror):
        return reason.errno == socket.EAI_AGAIN
    return isinstance(reason, ConnectionError | TimeoutError | IncompleteRead)


def _get(url: str, accept: str) -> bytes:
    headers = {"Accept": accept, "User-Agent": "Humanitys-Last-Disease hotspot preview"}
    request = Request(url, headers=headers)
    for attempt in range(2):
        delay = 1.0
        transport_failure = False
        try:
            # Both NCBI hostnames serve the same E-Utilities; charge the
            # alternate host to the same per-process rate and concurrency limit.
            with slot(url), urlopen(request, timeout=6) as response:
                data = response.read(_REPLY_LIMIT + 1)
            break
        except HTTPError as exc:
            exc.close()
            if attempt or exc.code not in {408, 429, 500, 502, 503, 504}:
                raise
            retry_after = exc.headers.get("Retry-After") if exc.headers else None
            if retry_after is not None:
                delay = _retry_delay(retry_after)
                if delay > 6:
                    raise
        except (URLError, socket.gaierror, ConnectionError, TimeoutError, IncompleteRead) as exc:
            if attempt or not _temporary_connection_failure(exc):
                raise
            transport_failure = True
        if transport_failure and url.startswith(PUBMED):
            request = Request(_NCBI_WEB_EUTILS + url.removeprefix(PUBMED), headers=headers)
        time.sleep(delay)
    if not data or len(data) > _REPLY_LIMIT:
        raise ValueError("Empty or oversized source response.")
    return data


def _retry_delay(value: str) -> float:
    """Respect Retry-After. An unreadable value defers retries to a later preview."""
    value = value.strip()
    if re.fullmatch(r"[0-9]{1,10}", value):
        return float(value)
    try:
        date = parsedate_to_datetime(value)
        if date.tzinfo is not None:
            return max(0.0, date.timestamp() - time.time())
    except (TypeError, ValueError, OverflowError, OSError):
        pass
    return float("inf")


def pubmed_id(value: object) -> str | None:
    """Return a numeric PubMed identifier suitable for a citation URL."""
    match = str(value).strip()
    return match if _PMID.fullmatch(match) else None


def publication_link(raw_pmid: object, raw_doi: object) -> tuple[str, str] | None:
    """Resolve the public identifiers in a deposited citation to a link and fallback caption."""
    pmid = pubmed_id(raw_pmid)
    if pmid:
        return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/", f"PubMed {pmid}"
    match = _DOI.fullmatch(raw_doi.strip()) if isinstance(raw_doi, str) else None
    if match:
        return "https://doi.org/" + quote(match[1], safe="/"), match[1]
    return None


def doi_url(value: object) -> str | None:
    link = publication_link(None, value)
    return link[0] if link else None


def _title(element: ET.Element | None) -> str:
    return "" if element is None else " ".join("".join(element.itertext()).split())


def _publication_notices(item: ET.Element, types: set[str]) -> tuple[PublicationNotice, ...]:
    related: dict[str, set[str]] = {kind: set() for term in types if (kind := _NOTICE_TYPES.get(term))}
    for relation in item.findall("CommentsCorrectionsList/CommentsCorrections"):
        kind = _NOTICE_RELATIONS.get(relation.get("RefType", ""))
        if kind:
            pmids = related.setdefault(kind, set())
            if pmid := pubmed_id(relation.findtext("PMID")):
                pmids.add(pmid)
    notices = []
    for kind, reason in _NOTICE_REASONS.items():
        if kind in related:
            # A relationship may have a bibliographic RefSource and no PMID.
            # Keep its editorial meaning even when we cannot link the record.
            for pmid in sorted(related[kind], key=int) or (None,):
                notices.append(PublicationNotice(kind, reason, pmid))
    return tuple(notices)


def _articles(
    data: bytes, wanted: set[str], *, inspect_text: bool, duplicate_ids: set[str] | None = None,
) -> tuple[Publication, ...]:
    try:
        tree = ET.fromstring(data)
    except LookupError as exc:
        # ElementTree uses LookupError for an unknown XML character encoding.
        raise ValueError("Unsupported PubMed XML encoding.") from exc
    if tree.tag != "PubmedArticleSet" or tree.find("ERROR") is not None:
        raise ValueError("Expected PubMed article records.")
    # Detect competing copies before checking their contents. A titleless
    # retraction record still contradicts an apparently clean copy of the same PMID.
    records: dict[str, ET.Element | None] = {}
    for article in tree.findall("PubmedArticle"):
        item = article.find("MedlineCitation")
        if item is None:
            continue
        pmid = pubmed_id(item.findtext("PMID"))
        if pmid is not None and pmid in wanted:
            records[pmid] = None if pmid in records else article
    results = []
    for pmid, article in records.items():
        if article is None:
            if duplicate_ids is not None:
                duplicate_ids.add(pmid)
            continue
        item = article.find("MedlineCitation")
        assert item is not None
        title = _title(item.find("Article/ArticleTitle"))
        if not title:
            continue
        publication_types = set()
        for node in item.findall("Article/PublicationTypeList/PublicationType"):
            publication_types.update((_title(node).casefold(), node.get("UI", "")))
        notices = _publication_notices(item, publication_types)
        passages = ()
        if inspect_text and not notices and "review" not in publication_types:
            passages = tuple(_title(p) for p in item.findall("Article/Abstract/AbstractText"))
        dois = {
            url.casefold() for node in article.findall("PubmedData/ArticleIdList/ArticleId[@IdType='doi']")
            if (url := doi_url(node.text))
        }
        citation = Citation(title, f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                            doi_url=next(iter(dois)) if len(dois) == 1 else None)
        results.append(Publication(pmid, citation, passages, notices))
    return tuple(results)


def _page_number(value: object) -> int | None:
    # ESearch JSON uses decimal strings. Reject negatives, booleans and huge fields.
    text = str(value)
    return int(text) if re.fullmatch(r"[0-9]{1,12}", text, re.ASCII) else None


def _search_result(
    query: str, read: Callable[[str, str], bytes], *, limit: int = _SEARCH_LIMIT, sort: str = "pub_date",
) -> dict:
    url = _eutils("esearch", term=query, sort=sort, retmode="json", retstart="0", retmax=str(limit))
    response = json.loads(read(url, "application/json"))
    if not isinstance(response, dict) or response.get("error") or response.get("ERROR"):
        raise ValueError("Invalid ESearch response.")
    result = response["esearchresult"]
    if not isinstance(result, dict) or result.get("error") or result.get("ERROR"):
        raise ValueError("Invalid ESearch result.")
    return result


def _search_page(result: dict, limit: int = _SEARCH_LIMIT) -> tuple[int | None, list[str], list[str]]:
    raw_ids = result["idlist"]
    if not isinstance(raw_ids, list):
        raise ValueError("Expected an ESearch ID list.")
    ids = list(dict.fromkeys(pmid for value in raw_ids[:limit] if (pmid := pubmed_id(value))))
    matched = _page_number(result.get("count"))
    problems = []
    if (
        matched is None or _page_number(result.get("retstart")) != 0
        or _page_number(result.get("retmax")) != len(raw_ids) or len(ids) != len(raw_ids)
        or len(ids) != min(matched, limit)
    ):
        problems.append("The PubMed result page had incomplete or inconsistent coverage")
    elif matched > limit:
        problems.append(f"The PubMed search returned the first {limit} of {matched} matching records")
    errors = result.get("errorlist", {})
    warnings = result.get("warninglist", {})
    if not isinstance(errors, dict) or any(errors.values()) or not isinstance(warnings, dict) or any(
        messages for kind, messages in warnings.items() if kind != "outputmessages"
    ):
        problems.append(_QUERY_PROBLEM)
    return matched, ids, problems


def _only_missing_accession(result: dict, entry_id: str, empty_query: str, *, both: bool = False) -> bool:
    errors, warnings = result.get("errorlist", {}), result.get("warninglist", {})
    if not isinstance(errors, dict) or not isinstance(warnings, dict):
        return False
    if warnings.get("outputmessages", []) not in ([], ["No items found."]):
        return False
    errors = {key: value for key, value in errors.items() if value}
    warnings = {key: value for key, value in warnings.items() if value and key != "outputmessages"}
    if both:
        return errors == {"phrasesnotfound": [entry_id]} and warnings == {"quotedphrasesnotfound": [empty_query]}
    if errors:
        return errors == {"phrasesnotfound": [entry_id]} and not warnings
    # For an empty quoted TIAB term, NCBI names the complete fielded
    # expression in a warning. It still must be the precise omitted arm.
    return empty_query == f'"{entry_id}"[tiab]' and warnings == {"quotedphrasesnotfound": [empty_query]}


def _confirm_empty_field(entry_id: str, query: str, read: Callable[[str, str], bytes]) -> bool:
    result = _search_result(query, read)
    count, ids, problems = _search_page(result)
    empty_phrase = problems == [_QUERY_PROBLEM] and _only_missing_accession(result, entry_id, query)
    warnings = result.get("warninglist", {})
    return (count == 0 and not ids and (not problems or empty_phrase)
            and isinstance(warnings, dict) and warnings.get("outputmessages", []) in ([], ["No items found."])
            and str(result.get("querytranslation", "")).casefold() == query.casefold())


def _entry_search(
    entry_id: str, read: Callable[[str, str], bytes],
) -> tuple[int | None, list[str], list[str], tuple[str, ...]]:
    # NLM indexes a source/accession pair in SI and literal entry mentions in TIAB.
    si, tiab = f"PDB/{entry_id}[si]", f'"{entry_id}"[tiab]'
    query = f"{si} OR {tiab}"
    combined = _search_result(query, read)
    count, ids, problems = _search_page(combined)
    fields = {
        f'"{entry_id}"[Title/Abstract]'.casefold(): (tiab, si, "Secondary Source ID"),
        f'"pdb {entry_id}"[Secondary Source ID]'.casefold(): (si, tiab, "Title/Abstract"),
    }
    translation = str(combined.get("querytranslation", "")).casefold()
    # PubMed can omit an empty OR clause and flag only its accession. Other
    # diagnostics and truncated or malformed pages retain their original status.
    if problems != [_QUERY_PROBLEM]:
        return count, ids, problems, ()
    try:
        if (
            not ids and count == 0 and translation == query.casefold()
            and _only_missing_accession(combined, entry_id, tiab, both=True)
            and all(_confirm_empty_field(entry_id, term, read) for term in (si, tiab))
        ):
            return 0, [], [], ("Secondary Source ID", "Title/Abstract")
        if ids and translation in fields:
            kept_query, empty_query, field = fields[translation]
            if (
                _only_missing_accession(combined, entry_id, empty_query)
                and _confirm_empty_field(entry_id, empty_query, read)
            ):
                kept = _search_result(kept_query, read)
                kept_count, kept_ids, kept_problems = _search_page(kept)
                if (
                    kept_count == count and set(kept_ids) == set(ids) and not kept_problems
                    and str(kept.get("querytranslation", "")).casefold() == translation
                ):
                    return count, ids, [], (field,)
    except (OSError, HTTPException, ValueError, TypeError, KeyError):
        # The combined page remains usable for bibliographic review.
        pass
    return count, ids, problems, ()


def _fetch_batches(
    pmids: list[str], read: Callable[[str, str], bytes], *, inspect_text: bool,
) -> tuple[tuple[Publication, ...], tuple[str, ...]]:
    publications = []
    problems = []
    for start in range(0, len(pmids), _FETCH_BATCH):
        batch = pmids[start:start + _FETCH_BATCH]
        try:
            url = _eutils("efetch", id=",".join(batch), retmode="xml")
            duplicate_ids: set[str] = set()
            papers = _articles(
                read(url, "application/xml"), set(batch), inspect_text=inspect_text, duplicate_ids=duplicate_ids,
            )
            publications.extend(papers)
            if duplicate_ids:
                problems.append("Duplicate PubMed records were excluded for PMID " + ", ".join(sorted(duplicate_ids)))
            missing = set(batch) - {p.pmid for p in papers} - duplicate_ids
            if missing:
                problems.append("PubMed returned no usable record for PMID " + ", ".join(sorted(missing, key=int)))
        except (OSError, HTTPException, ValueError, ET.ParseError) as exc:
            # Report only controlled classifications and the public identifiers.
            # Arbitrary exception strings can include private resolver/proxy details.
            reason = exc.reason if isinstance(exc, URLError) else exc
            if isinstance(exc, HTTPError):
                cause = f"HTTP {exc.code}"
            elif isinstance(reason, socket.gaierror):
                cause = "temporary DNS failure" if reason.errno == socket.EAI_AGAIN else "DNS resolution failed"
            elif isinstance(reason, TimeoutError):
                cause = "request timed out"
            elif isinstance(reason, IncompleteRead):
                cause = "incomplete response"
            elif isinstance(exc, ValueError | ET.ParseError):
                cause = "invalid or unreadable PubMed response"
            else:
                cause = "transport unavailable"
            problems.append(f"PubMed publication records unavailable for PMID {', '.join(batch)} ({cause})")
    return tuple(publications), tuple(dict.fromkeys(problems))


_SHOMURA_FIGURE = "https://ars.els-cdn.com/content/image/1-s2.0-S1097276505010105-gr5_lrg.jpg"
_SHOMURA_SHA256 = "ec6f83645fdba5e874157448fae32bf103b58fefba24b17eca5eda811d09902e"
_YE_JATS = "https://pmc-oa-opendata.s3.amazonaws.com/PMC5669249.1/PMC5669249.1.xml"
_YE_EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5669249/fullTextXML"
_YE_PASSAGES = frozenset({
    # The inhibitor-activity experiment and the WT water-mediated contacts, respectively.
    "dedd22102895b1d5340489bd542470a2ffb7b0a11e30858d4bb8e845f93c4201",
    "0219124e52892dc0ed4509610094ecd488559795fec6e8b9752ed34308cce8f3",
})
_REFERENCE_DOIS = {"15694338": "10.1016/j.molcel.2004.12.023", "29449928": "10.1039/c4sc03227f"}


def _verified_reference(paper: Publication, read: Callable[[str, str], bytes]) -> str | None:
    """Check the specific reviewed primary material, independent of search rank."""
    doi = _REFERENCE_DOIS.get(paper.pmid)
    if not doi or paper.notices or not paper.passages or paper.citation.doi_url != doi_url(doi):
        return None
    if paper.pmid == "15694338":
        figure = read(_SHOMURA_FIGURE, "image/jpeg")
        if hashlib.sha256(figure).hexdigest() == _SHOMURA_SHA256:
            return ("Figure 5A labels Ser281 and Glu283. The accompanying Results discuss Thr273. "
                    "The contacts are mapped from the deposited 1XQS coordinates.")
        return None
    # Both services distribute PMC's JATS. Only a failed connection permits
    # trying the other service. A received revision or conflicting passage
    # is evidence in its own right and must not be replaced by an older copy.
    try:
        data = read(_YE_JATS, "application/xml")
    except (OSError, HTTPException) as exc:
        if not _temporary_connection_failure(exc):
            raise
        data = read(_YE_EUROPE_PMC, "application/xml")
    article = ET.fromstring(data)
    meta = article.find("front/article-meta") if article.tag == "article" else None
    if meta is None or any(
        [_title(node) for node in meta.findall(f"article-id[@pub-id-type='{kind}']")] != [expected]
        for kind, expected in (("pmid", paper.pmid), ("doi", doi), ("pmcid-ver", "PMC5669249.1"))
    ):
        return None
    paragraphs = {
        hashlib.sha256(_plain(_title(p)).encode()).hexdigest() for p in article.findall("body//p")
    }
    if _YE_PASSAGES.issubset(paragraphs):
        return ("Results, inhibitor activity assay and wild-type water-mediated contacts. "
                "The authors refer to Figure S14 and Table S4.")
    return None


def _search_phrase(value: object) -> str:
    # Only public archive names enter this query. Strip PubMed operators and
    # delimiters before treating the entire name as a quoted literal.
    return " ".join(re.findall(r"[A-Za-z0-9-]+", value))[:120] if isinstance(value, str) else ""


def _entity_query(entity: dict, chains: tuple[str, ...]) -> ProteinSearch:
    mappings = [m for m in entity.get("rcsb_polymer_entity_align", ()) if isinstance(m, dict)
                and m.get("provenance_source") == "SIFTS" and m.get("reference_database_name") == "UniProt"]
    organisms = entity.get("rcsb_entity_source_organism") or []
    if len(mappings) != 1 or len(organisms) != 1 or not isinstance(organisms[0], dict):
        raise ValueError("RCSB did not identify one source organism and SIFTS accession for this chain")
    mapping, source = mappings[0], organisms[0]
    accession = mapping.get("reference_database_accession")
    organism = _search_phrase(source.get("ncbi_scientific_name"))
    if not isinstance(accession, str) or not organism or not re.fullmatch(
        r"[A-Z0-9]{6,10}(?:-[1-9][0-9]*)?", accession,
    ):
        raise ValueError("RCSB protein identity is incomplete")
    segments = []
    for region in mapping.get("aligned_regions") or ():
        start, length = region.get("ref_beg_seq_id"), region.get("length")
        if type(start) is not int or type(length) is not int or min(start, length) < 1:
            raise ValueError("RCSB reference numbering is incomplete")
        segments.append((start, start + length - 1))
    if not segments:
        raise ValueError("RCSB did not identify a reference span for this chain")
    genes = [_search_phrase(g.get("value")) for g in source.get("rcsb_gene_name") or [] if isinstance(g, dict)]
    name = _search_phrase((entity.get("rcsb_polymer_entity") or {}).get("pdbx_description"))
    names = list(dict.fromkeys(word for word in (name, *genes) if len(word) > 1))[:4]
    accession_query = f'"{accession}"[All Fields]'
    if names:
        aliases = " OR ".join(f'"{word}"[tiab]' for word in names)
        accession_query += f' OR (({aliases}) AND "{organism}"[All Fields])'
    term = f"({accession_query}) AND (binding[tiab] OR interface[tiab] OR interaction[tiab])"
    return ProteinSearch(chains, accession, organism, tuple(sorted(set(segments))), name=name, query=term)


def _reviewed_protein_name(accession: str, taxon: object, read: Callable[[str, str], bytes]) -> str:
    """Resolve a construct label to the recommended name for the same accession and source organism."""
    if type(taxon) is not int or taxon < 1:
        return ""
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.json?fields=accession,organism_id,protein_name"
    record = json.loads(read(url, "application/json"))
    if (record.get("primaryAccession") != accession or record.get("entryType") != "UniProtKB reviewed (Swiss-Prot)"
            or (record.get("organism") or {}).get("taxonId") != taxon):
        return ""
    return _search_phrase(record["proteinDescription"]["recommendedName"]["fullName"]["value"])


def _protein_search_page(
    search: ProteinSearch, entity: dict, read: Callable[[str, str], bytes],
) -> tuple[ProteinSearch, int | None, list[str], list[str]]:
    """Keep the original response unless a second, explicit identity query can be verified."""
    response = _search_result(search.query, read, limit=_PROTEIN_SEARCH_LIMIT, sort="relevance")
    count, ids, issues = _search_page(response, _PROTEIN_SEARCH_LIMIT)
    original = search, count, ids, issues
    window_notice = f"The PubMed search returned the first {_PROTEIN_SEARCH_LIMIT} of {count} matching records"
    if [issue for issue in issues if issue != window_notice] != [_QUERY_PROBLEM]:
        return original
    warnings = response.get("warninglist")
    outputs = warnings.get("outputmessages") if isinstance(warnings, dict) else None
    if not isinstance(warnings, dict) or any(v for k, v in warnings.items() if k not in {
        "quotedphrasesnotfound", "outputmessages",
    }) or (outputs and not (count == 0 and outputs == ["No items found."])):
        return original
    errors = response.get("errorlist", {})
    if not isinstance(errors, dict) or any(errors.values()):
        return original
    rejected = warnings.get("quotedphrasesnotfound")
    if not isinstance(rejected, list) or not rejected or not all(isinstance(x, str) for x in rejected):
        return original
    # These tokens came from the fielded query generated above, with quoted, sanitized public identifiers.
    aliases = re.findall(r'"([^"]+)"\[tiab\]', search.query)
    unknown = {token.casefold() for token in rejected}
    accession = f'"{search.accession}"[All Fields]'.casefold()
    terms = {f'"{name}"[tiab]'.casefold() for name in aliases}
    if accession not in unknown or not unknown <= terms | {accession}:
        return original
    names = [name for name in aliases if f'"{name}"[tiab]'.casefold() not in unknown]
    source = entity["rcsb_entity_source_organism"][0]
    species = f'"{search.organism}"[All Fields]'
    reason = "An exact follow-up search reproduced the count and ordered PubMed IDs using the indexed aliases."
    try:
        if not ids:
            if count != 0:
                return original
            if (source.get("ncbi_taxonomy_id") == 9606 and search.organism == "Homo sapiens"
                    and "human" in (source.get("ncbi_common_names") or []) and names):
                # NLM MeSH descriptor D006801 explicitly identifies NCBI taxon 9606.
                species = f'({species} OR "Humans"[MeSH Terms])'
                names = names[:1]
                reason = "The original query returned zero. The follow-up included the NLM Humans indexing term."
            elif not names:
                # A decorated construct name can be absent from PubMed. Obtain the recommended
                # name from the exact reviewed accession, and require the same source taxon.
                name = _reviewed_protein_name(search.accession, source.get("ncbi_taxonomy_id"), read)
                if len(name) < 2 or name.casefold() in {alias.casefold() for alias in aliases}:
                    return original
                names = [name]
                reason = ("The original query returned zero. The follow-up used the reviewed UniProt name "
                          "for the same accession and organism.")
            else:
                return original
        if not names:
            return original
        targets = " OR ".join(f'"{name}"[Title/Abstract]' for name in names)
        if len(names) > 1:
            targets = "(" + targets + ")"
        interaction = '("binding"[Title/Abstract] OR "interface"[Title/Abstract] OR "interaction"[Title/Abstract])'
        query = f"{targets} AND {species} AND {interaction}"
        if ids and str(response.get("querytranslation", "")).casefold() != query.casefold():
            return original
        followup = _search_result(query, read, limit=_PROTEIN_SEARCH_LIMIT, sort="relevance")
        matched, found, problems = _search_page(followup, _PROTEIN_SEARCH_LIMIT)
        truncation = f"The PubMed search returned the first {_PROTEIN_SEARCH_LIMIT} of {matched} matching records"
        if (not found or any(p != truncation for p in problems)
                or str(followup.get("querytranslation", "")).casefold() != query.casefold()
                or (ids and (count != matched or ids != found))):
            return original
    except (HTTPException, OSError, ValueError, TypeError, KeyError, AttributeError, RecursionError):
        return original
    search = replace(search, query=query, initial_query=search.query, initial_matched=count, recovery=reason)
    return search, matched, found, problems


def _protein_searches(
    entry_id: str, entity_ids: list[str], chains: tuple[str, ...], read: Callable[[str, str], bytes],
    attempted: dict[str, Publication | None],
) -> tuple[ProteinSearch, ...]:
    """Ask once per selected entity. These results are bibliographic leads only."""
    base = RCSB.removesuffix("entry/")
    by_entity: dict[str, list[str]] = {}
    results: list[ProteinSearch] = []
    errors = (HTTPException, OSError, ValueError, KeyError, TypeError, AttributeError, RecursionError)
    for chain in dict.fromkeys(chains):
        if not isinstance(chain, str) or not re.fullmatch(r"[A-Za-z0-9]{1,16}", chain):
            continue
        try:
            if len(entity_ids) == 1:
                entity = entity_ids[0]
            else:
                data = json.loads(read(f"{base}polymer_entity_instance/{entry_id}/{chain}", "application/json"))
                ids = data["rcsb_polymer_entity_instance_container_identifiers"]
                entity = ids["entity_id"]
                if ids["entry_id"] != entry_id or ids["asym_id"] != chain or entity not in entity_ids:
                    raise ValueError("RCSB chain identity mismatch")
            by_entity.setdefault(entity, []).append(chain)
        except errors:
            results.append(ProteinSearch((chain,), problem="RCSB could not confirm the selected protein chain"))
    for entity, members in by_entity.items():
        search = ProteinSearch(tuple(members))
        try:
            data = json.loads(read(f"{base}polymer_entity/{entry_id}/{entity}", "application/json"))
            ids = data["rcsb_polymer_entity_container_identifiers"]
            deposited = ids.get("asym_ids")
            if (ids["entry_id"] != entry_id or ids["entity_id"] != entity or
                    not isinstance(deposited, list) or not all(isinstance(c, str) for c in deposited)):
                raise ValueError("RCSB polymer entity or its deposited chain identifiers could not be verified")
            # A single polymer entity can have many copies. The shortcut above
            # does not prove that every requested chain belongs to that entity.
            confirmed = tuple(chain for chain in members if chain in deposited)
            for chain in members:
                if chain not in confirmed:
                    results.append(ProteinSearch((chain,), problem="RCSB did not list this chain in the entity"))
            if not confirmed:
                continue
            search = ProteinSearch(confirmed)
            search = _entity_query(data, confirmed)
        except errors:
            issue = "RCSB could not confirm a unique protein, organism and construct span"
            results.append(replace(search, problem=issue))
            continue
        try:
            search, matched, pmids, problems = _protein_search_page(search, data, read)
            new = [pmid for pmid in pmids if pmid not in attempted]
            records, missing = _fetch_batches(new, read, inspect_text=False)
            attempted.update(dict.fromkeys(new))
            attempted.update((p.pmid, p) for p in records)
            papers = tuple(p for pmid in pmids if (p := attempted.get(pmid)) is not None)
            if len(papers) < len(pmids) and not missing:
                missing = ("One or more PubMed records unavailable",)
            coverage = SearchCoverage(matched, len(pmids), len(papers), limit=_PROTEIN_SEARCH_LIMIT)
            # The requested window is an intentional limit. The three counts
            # already report it; retain other diagnostics such as malformed results.
            if matched is not None and matched > _PROTEIN_SEARCH_LIMIT:
                truncated = (f"The PubMed search returned the first {_PROTEIN_SEARCH_LIMIT} "
                             f"of {matched} matching records")
                problems = [problem for problem in problems if problem != truncated]
            issue = ". ".join((*problems, *missing))
            search = replace(search, coverage=coverage, publications=papers,
                             problem=f"Protein search for {search.accession}: {issue}" if issue else None)
        except errors:
            search = replace(search, problem=f"PubMed protein search unavailable for {search.accession}")
        results.append(search)
    return tuple(results)


def _recover_deposited_primary(
    entry_id: str, deposited: DepositedPrimary, archive: Citation | None,
    attempted: dict[str, Publication | None], read: Callable[[str, str], bytes],
) -> tuple[Publication | None, str | None]:
    """Check a file-only primary PMID independently before adding it to the bibliography."""
    from rfproteina.disease.sources import cif_url

    if not pubmed_id(deposited.pmid) or not re.fullmatch(r"[0-9a-f]{64}", deposited.sha256):
        return None, None
    archive_doi = archive.doi_url if archive else None
    dois = {doi.casefold() for doi in (deposited.doi_url, archive_doi) if doi}
    if len(dois) > 1 or (archive and archive.entry_reference_status == "to_be_published"):
        return None, "The downloaded primary citation conflicts with the current RCSB primary citation"
    try:
        public_file = read(cif_url(entry_id), "chemical/x-mmcif")
    except (OSError, HTTPException, ValueError):
        return None, "The public CIF was unavailable for verification of the deposited primary citation"
    if hashlib.sha256(public_file).hexdigest() != deposited.sha256:
        return None, "The downloaded CIF differs from the public copy used to verify its primary citation"
    if deposited.pmid in attempted:
        paper = attempted[deposited.pmid]
    else:
        records, problems = _fetch_batches([deposited.pmid], read, inspect_text=False)
        if problems:
            return None, ". ".join(problems)
        paper = next(iter(records), None)
    if paper is None:
        return None, "The deposited primary publication was unavailable from PubMed"
    if dois and (paper.citation.doi_url or "").casefold() not in dois:
        return None, "PubMed did not confirm the DOI of the deposited primary citation"
    cite = replace(paper.citation, locator="Primary PMID from the verified archive mmCIF")
    return Publication(paper.pmid, cite, notices=paper.notices), None


def lookup_publications(
    entry_id: str, *, inspect_text: bool, read: Callable[[str, str], bytes] | None = None,
    selected_chains: tuple[str, ...] = (), reference_pmids: tuple[str, ...] = (),
    deposited_primary: DepositedPrimary | None = None,
) -> PublicationLookup:
    """Look up one public entry and its literature, once for all its chains."""
    from rfproteina.disease.hotspot_pdbe import entry_mentions

    entry_id = public_entry_id(entry_id)
    if entry_id is None:
        raise ValueError("Publication lookup needs a public PDB identifier.")
    read = _get if read is None else read
    primary = None
    primary_id = None
    archive_site = False
    entity_ids: list[str] = []
    problems: list[str] = []
    # Even with a failed archive request, a PubMed query for the public ID may
    # still find bibliographic context. Neither failure is reported as no match.
    try:
        entry = json.loads(read(RCSB + entry_id, "application/json"))
        if not isinstance(entry, dict) or public_entry_id(str(entry.get("rcsb_id", ""))) != entry_id:
            raise ValueError("RCSB did not confirm the requested ID.")
        citation = entry.get("rcsb_primary_citation") or {}
        primary_id = pubmed_id(citation.get("pdbx_database_id_PubMed"))
        link = publication_link(primary_id, citation.get("pdbx_database_id_DOI"))
        title = citation.get("title")
        title = " ".join(title.split()) if isinstance(title, str) else ""
        if title in {".", "?"}:
            title = ""
        if link or title:
            url, label = link or (f"https://www.rcsb.org/structure/{entry_id}", title)
            status = None
            if not link:
                status = ("to_be_published" if to_be_published(citation.get("journal_abbrev"))
                          else "no_article_identifier")
            primary = Citation(
                title or label, url, "RCSB primary citation", doi_url(citation.get("pdbx_database_id_DOI")), status,
            )
        archive_site = bool(entry.get("struct_site"))
        raw_entities = (entry.get("rcsb_entry_container_identifiers") or {}).get("polymer_entity_ids")
        if isinstance(raw_entities, list):
            entity_ids = [e for e in raw_entities if isinstance(e, str) and re.fullmatch(r"[1-9][0-9]{0,8}", e)]
    except (OSError, HTTPException, ValueError, AttributeError):
        problems.append("RCSB entry or primary citation unavailable")
    reviewed = REVIEWED_ENTRIES.get(entry_id) if inspect_text else None
    pinned = [site.pmid for site in reviewed.sites] if reviewed else []
    reference_ids = {pmid for pmid in reference_pmids if pmid in _REFERENCE_DOIS} if inspect_text else set()
    pinned.extend(sorted(reference_ids, key=int))
    if primary_id:
        pinned.append(primary_id)
    search_ids: list[str] = []
    matched = None
    empty_fields: tuple[str, ...] = ()
    try:
        matched, search_ids, page_problems, empty_fields = _entry_search(entry_id, read)
        problems.extend(page_problems)
    except (OSError, HTTPException, ValueError, TypeError, KeyError):
        problems.append("PubMed search unavailable")
    # Keep successes from other batches, including the independently identified
    # primary/curated paper when the search page or a later EFetch request fails.
    wanted = list(dict.fromkeys([*pinned, *search_ids]))
    publications, fetch_problems = _fetch_batches(
        wanted, read, inspect_text=reviewed is not None or bool(reference_ids),
    )
    problems.extend(fetch_problems)
    checked = []
    for paper in publications:
        if paper.pmid in reference_ids and not paper.notices:
            try:
                locator = _verified_reference(paper, read)
            except (OSError, HTTPException):
                problems.append(f"The reviewed primary source for PMID {paper.pmid} was unavailable")
            except (ValueError, LookupError, ET.ParseError):
                problems.append(f"The reviewed primary source for PMID {paper.pmid} could not be read")
            else:
                if locator:
                    paper = replace(paper, reference_locator=locator)
                else:
                    problems.append(f"The source records for PMID {paper.pmid} did not verify the reviewed finding")
        checked.append(paper)
    publications = tuple(checked)
    fetched = len(set(search_ids).intersection(p.pmid for p in publications))
    coverage = SearchCoverage(matched, len(search_ids), fetched, empty_fields[0] if len(empty_fields) == 1 else None,
                              empty_fields)
    context_problem = None
    if "15694338" in reference_ids and "9830037" not in wanted:
        # Look up the independent partner-domain assay separately. Failure of
        # this optional retrieval must not discard the primary structural study.
        domain_records, missing = _fetch_batches(["9830037"], read, inspect_text=True)
        publications += domain_records
        wanted.append("9830037")
        if missing:
            context_problem = "The independent HspBP1 domain-binding paper was unavailable"
    mentions, pdbe_record_count, discovery_problem = entry_mentions(entry_id, read)
    # PDBe records are normalized to distinct, validated PubMed URLs. Check
    # only additional PMIDs, without retrying records already attempted above.
    attempted = set(wanted)
    mention_ids = [cite.url.rstrip("/").rsplit("/", 1)[-1] for cite in mentions]
    linked_publications, linked_problems = _fetch_batches(
        [pmid for pmid in mention_ids if pmid not in attempted], read, inspect_text=False,
    )
    if linked_problems:
        discovery_problem = ". ".join(part for part in (
            discovery_problem, "PubMed editorial checks for PDBe entry mentions are incomplete", *linked_problems,
        ) if part)
    if context_problem:
        discovery_problem = ". ".join(part for part in (discovery_problem, context_problem) if part)
    attempted_papers: dict[str, Publication | None] = dict.fromkeys((*wanted, *mention_ids))
    attempted_papers.update((p.pmid, p) for p in (*publications, *linked_publications))
    protein_searches = (
        _protein_searches(entry_id, entity_ids, selected_chains, read, attempted_papers) if entity_ids else ()
    )
    if selected_chains and deposited_primary and primary_id is None and not any(
        p.pmid == deposited_primary.pmid for p in (*publications, *linked_publications)
    ):
        recovered, issue = _recover_deposited_primary(entry_id, deposited_primary, primary, attempted_papers, read)
        if recovered:
            publications += (recovered,)
        if issue:
            discovery_problem = ". ".join(part for part in (discovery_problem, issue) if part)
    return PublicationLookup(
        primary, publications, tuple(dict.fromkeys(problems)), archive_site, coverage,
        linked_citations=mentions, discovery_problem=discovery_problem, pdbe_record_count=pdbe_record_count,
        linked_publications=linked_publications, protein_searches=protein_searches,
    )
