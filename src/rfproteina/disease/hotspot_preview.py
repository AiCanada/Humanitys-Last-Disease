"""Read-only hotspot evidence and file-bound selections shared by all clients."""

from __future__ import annotations

import hashlib
import json
import math
import re
import secrets
import threading
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import suppress
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING, Literal, TypedDict

from rfproteina.disease import hotspot_references as references
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.design_spec import _polymer_span
from rfproteina.disease.hotspot_bibliography import ReadingSuggestion, Relevance, paper_identities, suggest_reading
from rfproteina.disease.hotspot_input import hotspot_columns, read_cif, reviewed_reference
from rfproteina.disease.hotspot_partners import (
    CoordinatePartners,
    DepositedAssembly,
    assembly_context,
    coordinate_partners,
    deposited_assemblies,
)
from rfproteina.disease.hotspots import (
    PPI_BINDER_KINDS,
    HotspotPatch,
    parse_hotspots,
    resolve_hotspots,
    resolve_study_atoms,
)
from rfproteina.disease.logs import log
from rfproteina.disease.secondary_structure import secondary_structure_view
from rfproteina.disease.structures import StructureOption, structure_selector

if TYPE_CHECKING:
    from biotite.structure.io.pdbx import CIFFile

_HASH = re.compile(r"[0-9a-f]{64}", re.ASCII)
_CHOICE = re.compile(r"([0-9a-f]{64})\.[0-9a-f]{64}", re.ASCII)
_ATOM = re.compile(r"[A-Z][A-Z0-9]{0,3}", re.ASCII)
_SERIAL = re.compile(r"0|[1-9][0-9]*", re.ASCII)
_FILE_CITATION = "Cited in this file"
_PICKER_SOURCE = "Picked in 3D viewer"
_STUDY_SOURCE = "Supported by a study"
_REFERENCE_SOURCE = "Reference-complex interface"
_SELECTABLE_STUDY_SOURCES = frozenset({_STUDY_SOURCE, _REFERENCE_SOURCE})
_STUDY_REVIEW = "Study needs review"
_PUBLICATION_WORKERS = 3
_DISPLAY_CACHE_ENTRIES = 8
_DISPLAY_ENTRY_BYTES = 1024 * 1024
_REOPEN_VIEW = "the 3D view is no longer current for this structure. Reopen the viewer to pick atoms."


def input_digest(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


@dataclass(frozen=True)
class StudyFinding:
    citation: sources.Citation
    finding: str
    experimental_method: str | None

    def record(self) -> dict[str, object]:
        record: dict[str, object] = {"citation": self.citation.record(), "finding": self.finding}
        if self.experimental_method:
            record["experimental_method"] = self.experimental_method
        return record


@dataclass(frozen=True)
class DepositionReference:
    """A primary title in a structure record for which no article identifier was supplied."""

    title: str
    status: Literal["to_be_published", "no_article_identifier"]
    sources: tuple[str, ...]
    archive_url: str | None = None

    def record(self) -> dict[str, object]:
        return {"title": self.title, "status": self.status,
                "sources": list(self.sources), "archive_url": self.archive_url}


@dataclass(frozen=True)
class Evidence:
    source: str
    explanation: str
    citation: sources.Citation | None = None
    patch: HotspotPatch | None = None
    choice_id: str | None = None
    site: str = ""
    experimental_method: str | None = None
    publication_notices: tuple[sources.PublicationNotice, ...] = ()
    supporting_findings: tuple[StudyFinding, ...] = ()
    deposition_reference: DepositionReference | None = None
    reference_interface: dict[str, object] | None = None
    inspection_positions: tuple[int, ...] = ()
    inspection_numbering: tuple[tuple[int, int], ...] = ()

    def record(self) -> dict[str, object]:
        record = {
            "source": self.source,
            "explanation": self.explanation,
            "citation": self.citation.record() if self.citation else None,
            "site": self.site,
            "positions": self.patch.record()["residues"] if self.patch else [],
            "choice_id": self.choice_id,
        }
        if self.experimental_method:
            record["experimental_method"] = self.experimental_method
        if self.publication_notices:
            record["publication_notices"] = [
                {"kind": note.kind, "reason": note.reason, "related_pmid": note.related_pmid}
                for note in self.publication_notices
            ]
        if self.supporting_findings:
            record["supporting_findings"] = [finding.record() for finding in self.supporting_findings]
        if self.deposition_reference:
            record["deposition_reference"] = self.deposition_reference.record()
        if self.reference_interface is not None:
            record["reference_interface"] = self.reference_interface
        if self.inspection_positions:
            record["inspection_positions"] = list(self.inspection_positions)
        if self.inspection_numbering:
            record["inspection_residues"] = [
                {"label_seq_id": label, "auth_seq_id": author} for label, author in self.inspection_numbering
            ]
        return record


def _deposition_evidence(reference: DepositionReference) -> Evidence:
    explanation = (
        'The deposition lists this work as “To be Published” and supplies no PMID or DOI.'
        if reference.status == "to_be_published" else "The deposition names this work and supplies no PMID or DOI."
    )
    return Evidence("Deposited primary reference", explanation, deposition_reference=reference)


class Recommendation(TypedDict):
    state: Literal["recommended", "choose_site", "pending", "incomplete", "review_only", "none"]
    choice_id: str | None
    reason: str


@dataclass(frozen=True)
class Card:
    selector: str
    structure_id: str
    requested_chain: str
    status: str = "Searching"
    explanation: str = "Checking the input and looking for public evidence. You can continue now."
    chain: str | None = None
    sha256: str | None = None
    evidence: tuple[Evidence, ...] = ()
    primary_reference: sources.Citation | None = None
    search_coverage: sources.SearchCoverage | None = None
    reading_recommendations: tuple[ReadingSuggestion, ...] = ()
    discovery_problem: str | None = None
    pdbe_record_count: int | None = None
    # Preserve a checked file citation if a lookup displays its other identifier.
    review_url_aliases: tuple[tuple[str, str], ...] = ()
    coordinate_partner_check: CoordinatePartners | None = None
    literature_problems: tuple[str, ...] = ()
    assemblies: tuple[DepositedAssembly, ...] = ()
    inspection_atoms: tuple[_ViewerAtom, ...] = ()
    protein_searches: tuple[sources.ProteinSearch, ...] = ()

    @property
    def recommendation(self) -> Recommendation:
        """Offer one existing bound choice only after this chain's evidence has settled."""
        if self.status == "Searching":
            return {"state": "pending", "choice_id": None, "reason": "Waiting for this structure's evidence."}
        if self.status in {"Search incomplete", "Input changed or is unavailable"}:
            return {"state": "incomplete", "choice_id": None, "reason": self.explanation}
        if self.status == "No protein partner in coordinates":
            return {"state": "none", "choice_id": None, "reason": self.explanation}
        if self.status in {"Literature matching unavailable", "Bibliographic review only", _STUDY_REVIEW}:
            return {"state": "review_only", "choice_id": None, "reason": self.explanation}

        studies = [item for item in self.evidence if item.source in _SELECTABLE_STUDY_SOURCES and item.choice_id]
        unresolved = any(item.source == "For review" and item.site for item in self.evidence)
        if unresolved:
            return {
                "state": "choose_site" if studies else "review_only", "choice_id": None,
                "reason": "A study site has conflicting or unresolved evidence for this chain.",
            }
        if len(studies) > 1:
            return {
                "state": "choose_site", "choice_id": None,
                "reason": "Several distinct study sites qualify. Choose the site for this job.",
            }
        if self.status == "Choices available" and len(studies) == 1:
            return {"state": "recommended", "choice_id": studies[0].choice_id, "reason": studies[0].explanation}
        for item in self.evidence:
            if item.source == _STUDY_REVIEW:
                return {"state": "review_only", "choice_id": None, "reason": item.explanation}
        return {"state": "none", "choice_id": None, "reason": "No single study-backed site qualifies for this chain."}

    def record(self) -> dict[str, object]:
        return {
            "selector": self.selector,
            "structure_id": self.structure_id,
            "requested_chain": self.requested_chain,
            "label_asym_id": self.chain,
            "input_sha256": self.sha256,
            "status": self.status,
            "explanation": self.explanation,
            "evidence": [item.record() for item in self.evidence],
            "recommendation": self.recommendation,
            "coordinate_partner_check": (
                self.coordinate_partner_check.record() if self.coordinate_partner_check else None
            ),
            "literature_problems": list(self.literature_problems),
            "protein_searches": [search.record() for search in self.protein_searches],
            "deposited_assemblies": [assembly.record() for assembly in self.assemblies],
            "primary_reference": self.primary_reference.record() if self.primary_reference else None,
            "search_coverage": self.search_coverage.record() if self.search_coverage else None,
            "reading_recommendations": [paper.record() for paper in self.reading_recommendations],
            "discovery_problem": self.discovery_problem,
            "pdbe_record_count": self.pdbe_record_count,
        }

    def bind(self, item: Evidence) -> Evidence:
        assert self.sha256 is not None and self.chain is not None and item.patch is not None
        identity = ("hotspot-choice-v1", self.selector, self.chain, self.sha256, item.record())
        key = hashlib.sha256(json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        return replace(item, choice_id=f"{self.sha256}.{key}")


@dataclass(frozen=True)
class _Local:
    card: Card
    path: Path
    public_id: str
    span: tuple[int, int] | None
    reviewed: sources.ReviewedEntry | None
    cif: CIFFile | None
    archive_site: bool
    public_download: bool = False
    reference: references.ReviewedDownload | None = None


# CIF row serial, label sequence ID, label atom ID, label component ID, xyz, label chain.
_ViewerAtom = tuple[int, int, str, str, float, float, float, str]


class HotspotSelectionError(ValueError):
    """A submitted hotspot selection could not be attached to its structure card."""

    def __init__(self, selector: str, message: str) -> None:
        super().__init__(message)
        self.selector = selector


class ViewerSelectionError(HotspotSelectionError):
    """A submitted 3D pick was refused."""


class EvidenceSelectionError(HotspotSelectionError):
    """A submitted evidence choice was refused."""


@dataclass(frozen=True)
class _ViewManifest:
    view_id: str
    card: Card
    span: tuple[int, int]
    atoms: tuple[_ViewerAtom, ...]
    study: Evidence | None = None
    manual_hotspots: str | None = None
    manual_serials: tuple[int, ...] = ()

    @classmethod
    def for_local(cls, local: _Local, manual_hotspots: str | None, binder_kind: str, text: str) -> _ViewManifest | None:
        if local.span is None or local.card.chain is None or not (atoms := _pickable_atoms(local)):
            return None
        serials = ()
        if manual_hotspots is not None:
            request = parse_hotspots(manual_hotspots, binder_kind)
            patch = resolve_hotspots(local.path, local.card.chain, *local.span, request, source_text=text)
            by_label = {(row[1], row[2]): row[0] for row in atoms}
            # Refuse the whole edit if even one original atom is ambiguous or missing from the viewer.
            serials = tuple(sorted(by_label[n, atom] for n, names in patch.residues for atom in names))
            if not serials:
                return None
        return cls(
            secrets.token_hex(32), local.card, local.span, atoms,
            manual_hotspots=manual_hotspots, manual_serials=serials,
        )

    @classmethod
    def for_observed_site(cls, card: Card) -> _ViewManifest | None:
        """Expose only verified target rows from the recommended interface in this download."""
        if not card.inspection_atoms:
            return None
        recommended = card.recommendation["choice_id"]
        study = next((e for e in card.evidence if e.choice_id and e.choice_id == recommended and e.patch
                      and e.reference_interface and e.reference_interface.get("observed_in_download") is True), None)
        if study is None or study.patch is None:
            return None
        expected = {(n, atom) for n, names in study.patch.residues for atom in names}
        atoms = tuple(row for row in card.inspection_atoms if row[-1] == card.chain and (row[1], row[2]) in expected)
        if {(row[1], row[2]) for row in atoms} != expected or len(atoms) != len(expected) or not atoms:
            return None
        numbers = [row[1] for row in atoms]
        return cls(secrets.token_hex(32), card, (min(numbers), max(numbers)), atoms, study)

    def matches_evidence(self, current: Card) -> bool:
        return self.study is None or self.study.choice_id == current.recommendation["choice_id"]

    def selection(self, patch: HotspotPatch) -> Evidence:
        if self.study is None:
            return Evidence(_PICKER_SOURCE, "Atoms explicitly selected on the downloaded CIF.", patch=patch)
        receipt = self.study.reference_interface
        assert receipt is not None
        selected = {(n, atom) for n, names in patch.residues for atom in names}
        positions = [row for row in receipt["positions"] if (row["label_seq_id"], row["label_atom_id"]) in selected]
        return replace(self.study, source=_PICKER_SOURCE, choice_id=None, patch=patch,
                       explanation="Target atoms selected in 3D from the observed study interface.",
                       reference_interface={**receipt, "positions": positions})

    def resolve_serials(self, serials: str) -> tuple[tuple[int, str], ...]:
        """Translate canonical browser row IDs using only this verified view."""
        allowed = {row[0]: (row[1], row[2]) for row in self.atoms}
        width = len(str(max(allowed)))
        if not serials:
            raise ValueError("select at least one atom in the 3D viewer.")
        # Reject an oversized request before allocating a split list or parsing integers.
        if len(serials) > len(allowed) * (width + 1) - 1:
            raise ValueError("the 3D selection exceeds the verified atom set.")
        selected = []
        used: set[int] = set()
        for value in serials.split(","):
            if len(value) > width or not _SERIAL.fullmatch(value):
                raise ValueError("the 3D selection contains an invalid atom row ID. Pick the atoms again.")
            serial = int(value)
            if serial in used:
                raise ValueError("the 3D selection contains a duplicate atom. Pick the atoms again.")
            if serial not in allowed:
                raise ValueError("a picked atom is not eligible in this 3D view.")
            used.add(serial)
            selected.append(allowed[serial])
        return tuple(selected)


def _file_choices(
    card: Card, cif: CIFFile, path: Path, span: tuple[int, int], *, selectable: bool,
) -> tuple[Evidence, ...]:
    names = hotspot_columns(cif)
    if not names:
        return ()
    atoms = cif.block["atom_site"]
    if len(names) != 1:
        return (Evidence("For review", "The file contains multiple hotspot columns and their intent is ambiguous."),)
    values = [value.casefold() for value in atoms[names[0]].as_array(str)]
    if any(value not in {"1", "0", "true", "false", ".", "?"} for value in values):
        return (Evidence("For review", "The file has hotspot marks in an unrecognized format."),)
    marked = [i for i, value in enumerate(values) if value in {"1", "true"}]
    if not marked:
        return ()
    description = "The file's author designated these atoms. The selection keeps exactly the marked atoms."
    try:
        chains = atoms["label_asym_id"].as_array(str)
        indices = [i for i in marked if chains[i] == card.chain]
        if not indices:
            return ()
        if not selectable:
            return (Evidence(
                "Marked in this file",
                "This file's author marked atoms on this chain. The marks are not selectable here.",
            ),)
        assert card.chain is not None
        numbers = atoms["label_seq_id"].as_array(str)
        letters = atoms["label_atom_id"].as_array(str)
        alternates = atoms["label_alt_id"].as_array(str)
        if any(alternates[i] not in {".", "?"} for i in indices):
            raise ValueError("An alternate conformer is marked and cannot be kept as an exact atom choice.")
        if any(not _ATOM.fullmatch(letters[i]) for i in indices):
            raise ValueError("A marked atom does not have an unambiguous label atom ID.")
        request = tuple((int(numbers[i]), str(letters[i])) for i in indices)
        if len(set(request)) != len(request):
            raise ValueError("The file marks more than one instance of the same atom.")
        patch = resolve_hotspots(path, card.chain, *span, request)
        return (card.bind(Evidence("Marked in this file", description, patch=patch)),)
    except (ValueError, OSError, KeyError) as exc:
        return (Evidence("For review", f"The file marks could not be applied to the selected chain. {exc}"),)


def _file_citations(cif: CIFFile) -> tuple[tuple[Evidence, ...], sources.Citation | None]:
    """Read the file bibliography and its explicitly identified primary paper."""
    from biotite.file import DeserializationError, InvalidFileError

    try:
        citations = cif.block.get("citation")
        if citations is None:
            return (), None
        fields = {
            key.casefold(): citations[key].as_array(str) for key in citations
            if key.casefold() in {"id", "pdbx_database_id_pubmed", "pdbx_database_id_doi", "title", "journal_abbrev"}
        }
        missing = ("",) * citations.row_count
        if any(len(field) != len(missing) for field in fields.values()):
            return (), None
    except (DeserializationError, InvalidFileError, ValueError, KeyError, IndexError):
        return (), None

    references: list[tuple[sources.Citation, str, bool]] = []
    evidence: list[Evidence] = []
    # Count even rows with unusable identifiers. Conflicting primary labels
    # cannot be resolved by dropping the rows whose link happens to be absent.
    primary_rows = [i for i, label in enumerate(fields.get("id", ())) if label.strip().casefold() == "primary"]
    primary_row = primary_rows[0] if len(primary_rows) == 1 else None
    rows = zip(
        fields.get("pdbx_database_id_pubmed", missing),
        fields.get("pdbx_database_id_doi", missing),
        fields.get("title", missing),
        fields.get("journal_abbrev", missing),
        strict=True,
    )
    for i, (raw_id, raw_doi, raw_title, journal) in enumerate(rows):
        link = sources.publication_link(raw_id, raw_doi)
        title = " ".join(raw_title.split())
        if title in {".", "?"}:
            title = ""
        if link is None:
            if title and i == primary_row and sources.to_be_published(journal):
                reference = DepositionReference(title, "to_be_published", ("Downloaded mmCIF",))
                evidence.append(_deposition_evidence(reference))
            continue
        url, identifier = link
        locator = "mmCIF primary citation" if i == primary_row else "mmCIF citation table"
        citation = sources.Citation(title, url, locator, doi_url=sources.doi_url(raw_doi))
        references.append((citation, identifier, i == primary_row))
    # Check all rows before deduplicating. A later duplicate may carry the
    # only cross-reference, or contradict the DOI assigned to an earlier PMID.
    aliases = paper_identities(cite for cite, _, _ in references)
    doi_by_pmid = {pmid: doi for doi, pmid in aliases.items()}
    works: dict[str, tuple[sources.Citation, str, bool]] = {}
    titles: dict[str, str] = {}
    for cite, fallback, is_primary in references:
        url = cite.url.casefold()
        key = aliases.get(url, url)
        if cite.title:
            titles.setdefault(key, cite.title)
        if is_primary or key not in works:
            works[key] = (cite, fallback, is_primary)
    primary = None
    for key, (cite, fallback, is_primary) in works.items():
        cite = replace(cite, title=cite.title or titles.get(key, fallback),
                       url=key if key in doi_by_pmid else cite.url, doi_url=doi_by_pmid.get(key))
        evidence.append(Evidence(_FILE_CITATION, "The mmCIF lists this paper as a reference for the structure.", cite))
        if is_primary:
            primary = cite
    return tuple(evidence), primary


def _deposited_reading(
    evidence: tuple[Evidence, ...], primary: sources.Citation | None,
) -> list[tuple[sources.Citation, str, Relevance]]:
    return [
        (item.citation, "Downloaded mmCIF",
         Relevance.PRIMARY if primary and item.citation.url == primary.url else Relevance.ENTRY_REFERENCE)
        for item in evidence if item.source == _FILE_CITATION and item.citation
    ]


def _local(
    card: Card, option: StructureOption, path: Path, binder_kind: str, *, viewer_bytes: bytes | None = None,
) -> Card | _Local:
    from biotite.file import DeserializationError, InvalidFileError

    try:
        raw = path.read_bytes() if viewer_bytes is None else viewer_bytes
        digest = hashlib.sha256(raw).hexdigest()
        card = replace(card, sha256=digest)
        text = raw.decode("utf-8")
        cif = read_cif(text)
        return _inspect_cif(card, option, path, binder_kind, cif, text, for_viewer=viewer_bytes is not None)
    except (ValueError, OSError, DeserializationError, InvalidFileError, KeyError, IndexError):
        return replace(card, status="Search incomplete", explanation="The input could not be read as mmCIF.")


def _inspect_cif(
    card: Card, option: StructureOption, path: Path, binder_kind: str, cif: CIFFile, text: str, *, for_viewer: bool,
) -> Card | _Local:
    entry = cif.block.get("entry")
    file_id = sources.public_entry_id(str(entry["id"].as_item())) if entry is not None and "id" in entry else None
    selected_id = sources.public_entry_id(option.entry_id) if option.source == "rcsb" and not option.predicted else None
    reviewed = sources.REVIEWED_ENTRIES.get(file_id) if file_id is not None else None
    differs_from_reference = False
    matching_source = not option.predicted and (
        option.source == "upload" or (option.source == "rcsb" and selected_id == file_id)
    )
    if reviewed and matching_source:
        if reviewed_reference(read_cif(text)) != reviewed:
            reviewed = None
            differs_from_reference = True
    else:
        reviewed = None
    public_id = file_id if reviewed else (selected_id if selected_id == file_id else None)
    citations, primary = ((), None) if for_viewer else _file_citations(cif)
    deposited = _deposited_reading(citations, primary)
    aliases = paper_identities(cite for cite, _, _ in deposited)
    card = replace(card, primary_reference=primary, reading_recommendations=suggest_reading(deposited, aliases, set()))

    try:
        span = _polymer_span(text, option.chain, strict=True, prefer_label_chain=option.prefers_label_chain)
        if span is None:
            raise ValueError(f"Could not resolve a protein chain for {option.chain} in this file.")
        partners = coordinate_partners(cif, span[0]) if not for_viewer and binder_kind in PPI_BINDER_KINDS else None
        assemblies = deposited_assemblies(cif, span[0]) if partners is not None else ()
        card = replace(card, chain=span[0], coordinate_partner_check=partners, assemblies=assemblies)
    except ValueError as exc:
        card = replace(card, status="Search incomplete", explanation=str(exc), evidence=citations)
        if public_id is not None and not for_viewer:
            # Archive references describe the whole entry, including its nonpolymer components.
            return _Local(card, path, public_id, None, None, None, "struct_site" in cif.block)
        return card

    evidence = ()
    if not for_viewer:
        selectable = bool(reviewed and file_id == "1YCR" and binder_kind in PPI_BINDER_KINDS)
        evidence = _file_choices(card, cif, path, span[1:], selectable=selectable)
    if differs_from_reference:
        evidence += (Evidence(
            "For review", "The file differs from the reviewed archive version. No site can be applied.",
        ),)
    card = replace(card, evidence=evidence + citations)
    public_download = selected_id is not None and selected_id == file_id
    reference = None
    if not for_viewer and matching_source and file_id and card.sha256 and binder_kind in PPI_BINDER_KINDS:
        # An upload can identify a reviewed archive file by its exact digest.
        # Only a selected archive download may also match by construct metadata.
        reference = references.match_download(file_id, span[0], card.sha256, cif=cif if public_download else None)
        if reference is not None:
            public_id = file_id
    if public_id is None:
        explanation = (
            "This upload has no verified public identity. References and annotations come from the file."
            if option.source == "upload"
            else "The input did not verify the selected public entry. Literature cannot be matched to this file."
        )
        return replace(card, status="Literature matching unavailable", explanation=explanation)
    return _Local(
        card, path, public_id, span[1:], reviewed, cif if reviewed or reference else None, "struct_site" in cif.block,
        public_download, reference,
    )


def _pickable_atoms(local: _Local) -> tuple[_ViewerAtom, ...]:
    """Map the vendored viewer's zero-based CIF row serials to exact label atoms."""
    if local.reviewed is None or local.cif is None or local.span is None:
        return ()
    table = local.cif.block["atom_site"]
    fields = (
        "label_asym_id", "label_seq_id", "label_atom_id", "label_comp_id", "type_symbol", "label_alt_id",
        "group_PDB", "pdbx_PDB_model_num", "Cartn_x", "Cartn_y", "Cartn_z",
    )
    if any(field not in table for field in fields) or len(set(table["pdbx_PDB_model_num"].as_array(str))) != 1:
        return ()
    rows = zip(*(table[field].as_array(str) for field in fields), strict=True)
    found: dict[tuple[int, str], _ViewerAtom] = {}
    ambiguous: set[tuple[int, str]] = set()
    seen: set[tuple[int, str]] = set()
    low, high = local.span
    for serial, (chain, number, atom, residue, element, alt, group, _model, x, y, z) in enumerate(rows):
        if chain != local.card.chain or not number.isascii() or not number.isdecimal() or not _ATOM.fullmatch(atom):
            continue
        number = int(number)
        if not max(low, 1) <= number <= high or group != "ATOM" or element.upper() in {"H", "D"}:
            continue
        key = (number, atom)
        if alt not in {".", "?"} or key in seen:
            ambiguous.add(key)
        seen.add(key)
        if key in ambiguous:
            continue
        try:
            point = float(x), float(y), float(z)
        except ValueError:
            continue
        if all(map(math.isfinite, point)):
            found[key] = (serial, number, str(atom), str(residue), *point, str(chain))
    return tuple(row for key, row in found.items() if key not in ambiguous)


def _study_patch(local: _Local, claim: sources.ReviewedSite) -> HotspotPatch:
    assert local.cif is not None and local.span is not None
    table = local.cif.block["atom_site"]
    fields = ("label_asym_id", "auth_seq_id", "label_seq_id", "label_comp_id", "pdbx_PDB_ins_code")
    rows = set(zip(*(table[field].as_array(str) for field in fields), strict=True))
    check = local.card.coordinate_partner_check
    if check is None or claim.partner not in check.protein_chains:
        raise ValueError("The study's protein partner is not identifiable in the same coordinate model as the chain.")
    numbers = []
    for number, name in claim.positions:
        mapped = {(seq, comp, code) for chain, auth, seq, comp, code in rows if chain == claim.chain and auth == number}
        if len(mapped) != 1:
            raise ValueError(f"Author position {name} {number} does not map uniquely to chain {claim.chain}.")
        seq, comp, code = mapped.pop()
        if code not in {".", "?"} or comp != name or not str(seq).isdigit():
            raise ValueError(f"Author position {name} {number} does not match the residue in chain {claim.chain}.")
        numbers.append((int(seq), None))
    return resolve_study_atoms(local.path, claim.chain, *local.span, tuple(numbers))


def _inspection_rows(local: _Local, requested: set[tuple[int, str]]) -> tuple[_ViewerAtom, ...]:
    """Identify the CIF rows retained by the generation parser, including its choice of conformer."""
    import numpy as np

    from rfproteina.inference_utils.condition_spec import load_condition_spec_inputs

    assert local.cif is not None
    arr = load_condition_spec_inputs([local.path])
    target = arr[arr.chain_id == local.card.chain]
    coords = {}
    for number, atom, point in zip(target.res_id, target.atom_name, target.coord, strict=True):
        key = int(number), str(atom)
        if key in requested and np.isfinite(point).all():
            if key in coords:
                raise ValueError("The generation input contains multiple instances of a requested atom.")
            coords[key] = point

    table = local.cif.block["atom_site"]
    fields = ("label_asym_id", "label_seq_id", "label_atom_id", "label_comp_id", "occupancy",
              "Cartn_x", "Cartn_y", "Cartn_z")
    rows = zip(*(table[field].as_array(str) for field in fields), strict=True)
    matched = {}
    for serial, (chain, seq, atom, comp, occupancy, x, y, z) in enumerate(rows):
        if chain != local.card.chain or not seq.isascii() or not seq.isdecimal():
            continue
        key = int(seq), str(atom)
        if key not in coords or not 0 < float(occupancy) <= 1:
            continue
        point = float(x), float(y), float(z)
        # AtomWorks stores float32 coordinates. Compare at that same precision.
        if np.array_equal(np.asarray(point, dtype=coords[key].dtype), coords[key]):
            if key in matched:
                raise ValueError("A requested atom matches multiple coordinate rows in the downloaded file.")
            matched[key] = (serial, key[0], key[1], str(comp), *point, str(chain))
    if matched.keys() != requested:
        raise ValueError("The inspected atoms do not match the generation coordinates for the selected chain.")
    return tuple(matched[key] for key in sorted(matched))


def _reference_evidence(
    local: _Local, publications: dict[str, sources.Publication],
) -> tuple[list[Evidence], tuple[_ViewerAtom, ...], str | None]:
    reference = local.reference
    assert reference is not None and local.cif is not None and local.span is not None
    evidence = []
    inspection = []
    if reference.verify_note_archive:
        try:
            references.verify_archive(reference, sources._get)
        except (OSError, ValueError) as exc:
            return evidence, (), str(exc)
    for note in reference.notes:
        positions = note.positions
        if positions:
            try:
                inspection.extend(_inspection_rows(local, {(number, "CA") for number in positions}))
            except (ValueError, KeyError, OSError):
                positions = ()
        evidence.append(Evidence(
            "Study annotation", note.finding, sources.Citation(note.title, note.url, note.locator),
            inspection_positions=positions,
            inspection_numbering=tuple(zip(positions, note.author_positions, strict=True))
            if positions and note.author_positions else (),
        ))
    claim = reference.interface
    if claim is None:
        return evidence, tuple(inspection), None
    domain_study = publications.get("9830037")
    if claim.pmid == "15694338" and domain_study and domain_study.supports_hspbp1_domain():
        evidence.append(Evidence(
            "Partner binding study",
            "Raynes and Guerriero observed HSPBP1 binding to the Hsp70 ATPase domain. "
            "Their assay establishes domain binding and does not resolve individual contacts.",
            replace(domain_study.citation, locator="Abstract, binding to the Hsp70 ATPase domain"),
        ))
    paper = publications.get(claim.pmid)
    if paper and paper.notices:
        evidence.append(Evidence(
            _STUDY_REVIEW, "The reference study has a publication notice. Review its current status.",
            paper.citation, site=claim.site,
        ))
        return evidence, tuple(inspection), None
    if paper is None or not paper.reference_locator:
        return evidence, tuple(inspection), "The primary source for the reference interface could not be verified"
    citation = replace(paper.citation, locator=paper.reference_locator)
    try:
        patch, provenance = references.map_interface(reference, local.cif, local.path, local.span)
        rows = _inspection_rows(local, {(number, atom) for number, atoms in patch.residues for atom in atoms})
    except OSError:
        return evidence, tuple(inspection), "The reference interface could not be checked against the archive"
    except (ValueError, KeyError) as exc:
        evidence.append(Evidence("For review", str(exc), citation, site=claim.site))
        return evidence, tuple(inspection), None
    observed = provenance.get("observed_in_download") is True
    evidence.append(local.card.bind(Evidence(
        _STUDY_SOURCE if observed else _REFERENCE_SOURCE,
        claim.deposited_finding if observed else claim.finding, citation, patch, site=claim.site,
        experimental_method=claim.experimental_method, reference_interface=provenance,
    )))
    return evidence, (*inspection, *rows), None


def _merge_bibliography(card: Card, lookup: sources.PublicationLookup, evidence: list[Evidence]) -> Card:
    reading = _deposited_reading(card.evidence, card.primary_reference)
    archive_primary = lookup.primary
    if archive_primary and archive_primary.entry_reference_status:
        deposit = DepositionReference(
            archive_primary.title, archive_primary.entry_reference_status, ("RCSB PDB",), archive_primary.url,
        )
        for index, item in enumerate(evidence):
            local = item.deposition_reference
            if local and local.title.casefold() == deposit.title.casefold():
                # An archive title alone cannot establish a publication. Use the
                # entry link as provenance for the deposited title.
                evidence[index] = _deposition_evidence(replace(
                    local, sources=(*local.sources, "RCSB PDB"), archive_url=deposit.archive_url,
                ))
                break
        else:
            evidence.append(_deposition_evidence(deposit))
        archive_primary = None
    if archive_primary:
        reading.append((archive_primary, "RCSB PDB", Relevance.PRIMARY))
    for item in evidence:
        if item.source in _SELECTABLE_STUDY_SOURCES and item.choice_id and item.citation:
            reading.append((item.citation, "PubMed", Relevance.VERIFIED_STUDY))
            reading.extend(
                (finding.citation, "PubMed", Relevance.VERIFIED_STUDY) for finding in item.supporting_findings
            )
    publications = lookup.publications + lookup.linked_publications
    protein_pmids = {paper.pmid for search in lookup.protein_searches for paper in search.publications}
    reading.extend(
        (paper.citation, "PubMed", Relevance.PROTEIN_MATCH if paper.pmid in protein_pmids else Relevance.INDEX_MATCH)
        for paper in publications
    )
    reading.extend((cite, "PDBe", Relevance.ENTRY_MENTION) for cite in lookup.linked_citations)
    aliases = paper_identities(cite for cite, _, _ in reading)

    def paper_key(cite: sources.Citation) -> str:
        url = cite.url.casefold()
        return aliases.get(url, url)

    visible = {paper_key(item.citation): item.citation for item in evidence if item.citation}
    visible.update((paper_key(f.citation), f.citation) for item in evidence for f in item.supporting_findings)
    references = []
    if archive_primary:
        references.append(Evidence(
            "For review", "The archive lists this as the entry's primary citation.", archive_primary,
        ))
    references.extend(
        Evidence("For review", "This citation does not establish a hotspot for the selected chain and interaction.",
                 paper.citation) for paper in lookup.publications
    )
    references.extend(item for item in card.evidence if item.source == _FILE_CITATION)
    references.extend(Evidence("For review", "This publication is linked to the structure entry.", cite)
                      for cite in lookup.linked_citations)
    references.extend(Evidence("For review", "PubMed returned this paper for a PDBe entry mention.", paper.citation)
                      for paper in lookup.linked_publications)
    for reference in references:
        if reference.citation and (key := paper_key(reference.citation)) not in visible:
            evidence.append(reference)
            visible[key] = reference.citation

    notices = {paper_key(p.citation): p.notices for p in publications if p.notices}
    flagged_urls = set(notices)
    # A DOI can appear on competing PMID records. Withhold the DOI-only reading
    # suggestion if one carries a notice, without transferring that notice to a different PMID.
    flagged_urls.update(p.citation.doi_url.casefold() for p in publications if p.notices and p.citation.doi_url)
    ranked = suggest_reading(reading, aliases, flagged_urls)
    review_aliases = tuple(
        (visible[key].url, item.citation.url) for item in card.evidence
        if item.source == _FILE_CITATION and item.citation and (key := paper_key(item.citation)) in visible
        and visible[key].url != item.citation.url
    )
    annotated = tuple(
        replace(item, publication_notices=notes) if item.citation and (notes := notices.get(paper_key(item.citation)))
        else item for item in evidence
    )
    primary = card.primary_reference or archive_primary
    if primary:
        shown = visible.get(paper_key(primary))
        if shown and shown.url != primary.url:
            primary = shown
    return replace(
        card, evidence=annotated, primary_reference=primary, search_coverage=lookup.search_coverage,
        reading_recommendations=tuple(replace(paper, citation=visible[paper_key(paper.citation)]) for paper in ranked),
        discovery_problem=lookup.discovery_problem, pdbe_record_count=lookup.pdbe_record_count,
        review_url_aliases=review_aliases, literature_problems=lookup.problems,
        protein_searches=lookup.protein_searches,
    )


def _finish(local: _Local, lookup: sources.PublicationLookup, binder_kind: str) -> Card:
    card = local.card
    # The pending card already exposes its file bibliography. Prefer the reviewed
    # passage or archive citation for the same URL once public evidence arrives.
    evidence = [item for item in card.evidence if item.source != _FILE_CITATION]
    publications = {p.pmid: p for p in lookup.publications}
    # A site described by the archive is never classified as a hotspot.
    if lookup.archive_site or local.archive_site:
        evidence.append(Evidence(
            "For review", "An archive binding-site annotation does not establish a hotspot for this interaction.",
            sources.Citation("wwPDB binding-site definition", sources.SITE_DEFINITION),
        ))
    by_site: dict[str, list[tuple[str, HotspotPatch, StudyFinding]]] = {}
    mapping_failed: set[str] = set()
    supported_pmids: dict[str, int] = {}
    unavailable = [card.explanation.rstrip(".")] if local.span is None else []
    if local.reviewed is not None and binder_kind in PPI_BINDER_KINDS:
        for claim in local.reviewed.sites:
            if claim.chain != card.chain:
                continue
            paper = publications.get(claim.pmid)
            if paper and paper.notices:
                evidence.append(Evidence(
                    _STUDY_REVIEW, "The supporting paper has an editorial notice or a revised publication status.",
                    paper.citation, site=claim.site,
                ))
                continue
            if paper is None or not paper.supports(claim):
                unavailable.append("The reviewed passage could not be confirmed in accessible primary text")
                continue
            cite = replace(paper.citation, locator=claim.locator)
            try:
                patch = _study_patch(local, claim)
            except (ValueError, OSError, KeyError) as exc:
                mapping_failed.add(claim.site)
                evidence.append(Evidence("For review", str(exc), cite, site=claim.site))
                continue
            finding = StudyFinding(cite, claim.finding, claim.experimental_method)
            by_site.setdefault(claim.site, []).append((claim.partner, patch, finding))
            supported_pmids[cite.url] = int(paper.pmid)
    for site, proposals in by_site.items():
        issue = None
        if site in mapping_failed:
            issue = "A study could not be mapped to the selected chain and its interaction partner."
        elif len({partner for partner, _, _ in proposals}) > 1:
            issue = "Sources identify different interaction partners for this site."
        elif len({patch for _, patch, _ in proposals}) > 1:
            issue = "Sources disagree on where this site maps in the selected chain."
        if issue:
            evidence.extend(
                Evidence("For review", issue, finding.citation, site=site)
                for _, _, finding in dict.fromkeys(proposals)
            )
            continue
        # Numeric PMID order is stable across registry and PubMed response order,
        # including when a newer record has a longer identifier.
        first, *others = sorted(
            {finding for _, _, finding in proposals},
            key=lambda item: (supported_pmids[item.citation.url], item.citation.locator, item.finding,
                              item.experimental_method or "", item.citation.title),
        )
        evidence.append(card.bind(Evidence(
            _STUDY_SOURCE, first.finding, first.citation, proposals[0][1], site=site,
            experimental_method=first.experimental_method, supporting_findings=tuple(others),
        )))
    if local.reference:
        mapped, inspection, issue = _reference_evidence(local, publications)
        card = replace(card, inspection_atoms=inspection)
        evidence.extend(mapped)
        if issue:
            unavailable.append(issue)
    card = _merge_bibliography(card, lookup, evidence)

    # A file could be edited during an outbound request, or even while the native
    # parser was resolving sites. Discard the now-stale choices, including local ones.
    try:
        current = input_digest(local.path)
    except OSError:
        current = None
    if current != card.sha256:
        return replace(
            card, status="Search incomplete", explanation="The input file changed during preview.",
            evidence=(), primary_reference=None, search_coverage=None,
            reading_recommendations=(), discovery_problem=None, pdbe_record_count=None, review_url_aliases=(),
            coordinate_partner_check=None, literature_problems=(), assemblies=(),
            inspection_atoms=(), protein_searches=(),
        )
    check = card.coordinate_partner_check
    assembly_note = assembly_context(check, card.assemblies) if check else ""
    if local.reference is not None:
        # Independent literature discovery may be partial even when the named
        # primary paper and the mapping to this download have been verified.
        site = next((item for item in card.evidence if item.reference_interface and item.choice_id), None)
        if site is not None:
            explanation = ("Select the interface observed in this download to use it."
                           if site.reference_interface.get("observed_in_download")
                           else "Select the mapped interface to use it.")
            return replace(card, status="Choices available", explanation=explanation)
        if unavailable:
            details = dict.fromkeys([*unavailable, *lookup.problems])
            return replace(card, status="Search incomplete", explanation=". ".join(details) + ".")
        review = next((item for item in card.evidence if item.source == _STUDY_REVIEW), None)
        if review:
            return replace(card, status=_STUDY_REVIEW, explanation=review.explanation)
        contextual = next((
            item for item in card.evidence
            if item.source == "Study annotation" or (item.source == "For review" and item.site)
        ), None)
        if contextual:
            return replace(card, status="Bibliographic review only", explanation=" ".join(
                part for part in (contextual.explanation, assembly_note) if part
            ))
    if check and check.state == "absent" and card.chain and not any(item.choice_id for item in card.evidence):
        # A literature outage cannot introduce a second protein into this file.
        # Preserve provider diagnostics independently of the coordinate decision.
        reason = " ".join(part for part in (check.explanation(card.chain), assembly_note) if part)
        return replace(card, status="No protein partner in coordinates", explanation=reason)
    problems = tuple(dict.fromkeys([*lookup.problems, *unavailable]))
    if problems:
        explanation = ". ".join(problems) + "."
        if assembly_note:
            explanation += " " + assembly_note
        return replace(card, status="Search incomplete", explanation=explanation)
    if any(item.choice_id for item in card.evidence):
        return replace(
            card, status="Choices available", explanation="Select only the sites you want to use.",
        )
    if any(item.source == _STUDY_REVIEW for item in card.evidence):
        return replace(
            card, status=_STUDY_REVIEW, explanation="Review the publication notice for the cited site.",
        )
    if local.reviewed is None or binder_kind not in PPI_BINDER_KINDS:
        reason = (
            "No reviewed study maps a hotspot to the selected chain and a specific partner in these coordinates."
            if local.reviewed is None else "Automatic hotspot selection applies to protein and peptide binder jobs."
        )
        return replace(
            card, status="Bibliographic review only",
            explanation=" ".join(part for part in (assembly_note, reason) if part),
        )
    return replace(
        card, status="No documented hotspot found", explanation="No evidence qualifies for this chain and interaction.",
    )


def _deposited_primary(members: list[_Local]) -> sources.DepositedPrimary | None:
    """One primary citation from identical public downloads with a resolved chain."""
    candidates = set()
    for local in members:
        if not local.public_download or local.span is None:
            continue
        cite = local.card.primary_reference
        prefix = "https://pubmed.ncbi.nlm.nih.gov/"
        if not cite or not local.card.sha256 or not cite.url.startswith(prefix):
            return None
        pmid = sources.pubmed_id(cite.url.removeprefix(prefix).rstrip("/"))
        if not pmid:
            return None
        candidates.add(sources.DepositedPrimary(local.card.sha256, pmid, cite.doi_url))
    return next(iter(candidates)) if len(candidates) == 1 else None


@dataclass(slots=True)
class _ViewerAnnotations:
    """Share only display metadata between cards showing the same bytes."""

    lock: threading.Lock = field(default_factory=threading.Lock)
    encoded: bytes | None = None

    def read(self, text: str) -> dict[str, object]:
        # One parser per digest. Other structures and page polling remain independent.
        with self.lock:
            if self.encoded is not None:
                return json.loads(self.encoded)
            view = secondary_structure_view(text)
            # Picks refer to the original rows. Never use a normalized CIF or a split model.
            keys = ("secondary_structure", "secondary_residues", "component_residues")
            data = {} if "cif" in view else {key: view[key] for key in keys if view.get(key)}
            # A serialized snapshot bounds retained memory and gives each response
            # its own mutable lists. Large previews still render normally.
            encoded = json.dumps(data, separators=(",", ":")).encode("utf-8")
            if len(encoded) <= _DISPLAY_ENTRY_BYTES:
                self.encoded = encoded
            return data


class HotspotPreview:
    """An in-memory preview. Stopping a page never waits for its public requests."""

    def __init__(self, selected: list[StructureOption], paths: list[Path], binder_kind: str) -> None:
        self._inputs = tuple(zip(selected, paths, strict=True))
        self._binder_kind = binder_kind
        self._lock = threading.Lock()
        self._stop = threading.Event()
        self._revision = 0
        self._cards = {}
        self._viewer_inputs = {}
        # Serialize reads for a card so an earlier read cannot replace a newer
        # manifest after spending longer verifying its CIF. Other cards and
        # progress polling do not need to wait for that read or verification.
        self._viewer_locks = {}
        self._viewer_manifests: dict[str, _ViewManifest] = {}
        self._viewer_annotations: OrderedDict[str, _ViewerAnnotations] = OrderedDict()
        for row, path in self._inputs:
            key = structure_selector(row)
            self._cards[key] = Card(key, row.entry_id, row.chain)
            self._viewer_inputs[key] = row, path
            self._viewer_locks[key] = threading.Lock()

    def snapshot(self) -> dict[str, Card]:
        return self.snapshot_with_revision()[1]

    @property
    def revision(self) -> int:
        """Read the evidence revision without copying any structure cards."""
        with self._lock:
            return self._revision

    def snapshot_with_revision(self) -> tuple[int, dict[str, Card]]:
        with self._lock:
            return self._revision, dict(self._cards)

    def viewer_payload(
        self, selector: str, *, allow_picks: bool = True, manual_hotspots: str | None = None,
    ) -> dict[str, object] | None:
        """Serve downloaded text with an authoritative, per-view atom manifest."""
        source = self._viewer_inputs.get(selector)
        if source is None:
            return None
        with self._viewer_locks[selector]:
            return self._viewer_payload(selector, source, allow_picks=allow_picks, manual_hotspots=manual_hotspots)

    def _viewer_payload(
        self, selector: str, source: tuple[StructureOption, Path], *, allow_picks: bool, manual_hotspots: str | None,
    ) -> dict[str, object] | None:
        if self._stop.is_set():
            return None
        option, path = source
        try:
            raw = path.read_bytes()
            text = raw.decode("utf-8")
        except (OSError, UnicodeError):
            with self._lock:
                if not self._stop.is_set():
                    self._viewer_manifests.pop(selector, None)
            return None
        digest = hashlib.sha256(raw).hexdigest()
        supports_picks = self._binder_kind in PPI_BINDER_KINDS
        with self._lock:
            if self._stop.is_set():
                return None
            manifest = self._viewer_manifests.get(selector)
            current = self._cards[selector]
            inspection = current.inspection_atoms if current.sha256 == digest else ()
            if manifest and (not allow_picks or not supports_picks or manifest.card.sha256 != digest
                             or manifest.manual_hotspots != manual_hotspots
                             or not manifest.matches_evidence(current)):
                del self._viewer_manifests[selector]
                manifest = None
            annotations = self._viewer_annotations.get(digest)
            if annotations is None:
                annotations = self._viewer_annotations[digest] = _ViewerAnnotations()
                if len(self._viewer_annotations) > _DISPLAY_CACHE_ENTRIES:
                    self._viewer_annotations.popitem(last=False)
            else:
                self._viewer_annotations.move_to_end(digest)
        payload: dict[str, object] = {"cif": text, "sha256": digest, "atoms": [], "view_id": None}
        with suppress(ImportError, ValueError, RuntimeError):
            payload.update(annotations.read(text))
        if inspection:
            payload["inspection_atoms"] = [list(row) for row in inspection]
        if not allow_picks:
            return {**payload, "notice": "View only while using the manual hotspot list."}
        if not supports_picks:
            return {**payload, "notice": "View only. Hotspots apply to protein and peptide binder jobs."}
        if manual_hotspots is not None and (
            len(self._viewer_inputs) != 1
            or not sources.permits_selection_source(option.source, option.entry_id, predicted=option.predicted)
        ):
            return {**payload, "notice": "The manual hotspot list requires one verified target."}
        if manifest is None and inspection and manual_hotspots is None:
            manifest = _ViewManifest.for_observed_site(current)
        if manifest is None:
            with suppress(ValueError, KeyError, IndexError, TypeError, ImportError):
                card = Card(selector, option.entry_id, option.chain)
                local = _local(card, option, path, self._binder_kind, viewer_bytes=raw)
                if isinstance(local, _Local):
                    manifest = _ViewManifest.for_local(local, manual_hotspots, self._binder_kind, text)
            if manifest is None:
                if manual_hotspots is not None:
                    return {**payload, "notice": "The complete manual list could not be matched to this view."}
                return {
                    **payload, "notice": "View only. This file and chain do not have a verified reference for picking.",
                }
        with self._lock:
            if self._stop.is_set() or not manifest.matches_evidence(self._cards[selector]):
                return None
            self._viewer_manifests[selector] = manifest
        return {
            **payload,
            "atoms": [list(row) for row in manifest.atoms],
            **({"manual_serials": list(manifest.manual_serials)} if manual_hotspots is not None else {}),
            "view_id": manifest.view_id,
            "notice": "Rotate and zoom to your area, then click highlighted-chain atoms to add or remove them.",
        }

    def apply_viewer_choices(
        self, posted: dict[str, str], *, manual_hotspots: str | None = None,
    ) -> dict[str, tuple[str, ...]]:
        """Validate all opt-ins before attaching any viewer evidence to the preview."""
        checked: dict[str, tuple[_ViewManifest, Evidence]] = {}
        for selector, payload in posted.items():
            source = self._viewer_inputs.get(selector)
            if source is None or self._binder_kind not in PPI_BINDER_KINDS:
                raise ViewerSelectionError(
                    selector, "3D hotspot picks need a selected, verified protein or peptide target.",
                )
            option, path = source
            label = f"{option.entry_id} chain {option.chain}"
            if not isinstance(payload, str):
                raise ViewerSelectionError(selector, f"{label}: the 3D selection must contain atom row IDs.")
            view_id, _, serials = payload.partition("|")
            with self._lock:
                manifest = self._viewer_manifests.get(selector)
            if (
                manifest is None
                or manifest.manual_hotspots != manual_hotspots
                or not _HASH.fullmatch(view_id)
                or not secrets.compare_digest(view_id, manifest.view_id)
            ):
                raise ViewerSelectionError(selector, f"{label}: {_REOPEN_VIEW}")
            try:
                if input_digest(path) != manifest.card.sha256:
                    raise ValueError("the input file changed since opening the 3D viewer. Reopen it to pick atoms.")
                requested = manifest.resolve_serials(serials)
                assert manifest.card.chain is not None
                patch = resolve_study_atoms(path, manifest.card.chain, *manifest.span, requested)
                if input_digest(path) != manifest.card.sha256:
                    raise ValueError("the input file changed while verifying the 3D selection.")
                resolved = {(number, atom) for number, atoms in patch.residues for atom in atoms}
                if patch.chain != manifest.card.chain or resolved != set(requested):
                    raise ValueError("the picked atoms do not match the generation input. Reopen the 3D viewer.")
            except OSError as exc:
                raise ViewerSelectionError(selector, f"{label}: the input file is no longer readable.") from exc
            except (ValueError, KeyError, ImportError) as exc:
                raise ViewerSelectionError(selector, f"{label}: {exc}") from exc
            checked[selector] = manifest, manifest.card.bind(manifest.selection(patch))

        choices = {}
        with self._lock:
            for selector, (manifest, _) in checked.items():
                if (self._viewer_manifests.get(selector) is not manifest
                        or not manifest.matches_evidence(self._cards[selector])):
                    verified = manifest.card
                    label = f"{verified.structure_id} chain {verified.requested_chain}"
                    raise ViewerSelectionError(selector, f"{label}: {_REOPEN_VIEW}")
            if checked:
                # This opt-in is final for the page. Freeze its background
                # evidence before publishing and retire its viewer capabilities.
                self._stop.set()
                self._viewer_manifests.clear()
                self._viewer_annotations.clear()
            for selector, (manifest, evidence) in checked.items():
                verified = manifest.card
                current = self._cards[selector]
                if (current.sha256, current.chain) != (verified.sha256, verified.chain):
                    current = verified
                other = tuple(item for item in current.evidence if item.source != _PICKER_SOURCE)
                self._cards[selector] = replace(current, evidence=(*other, evidence))
                assert evidence.choice_id is not None
                choices[selector] = (evidence.choice_id,)
                self._revision += 1
        return choices

    def validate_evidence_choices(self, choices: dict[str, tuple[str, ...]]) -> None:
        """Check evidence before accepting visual picks or leaving confirmation."""
        cards = self.snapshot()
        for selector, choice_ids in choices.items():
            source = self._viewer_inputs.get(selector)
            if source is None:
                raise EvidenceSelectionError(selector, "That hotspot evidence belongs to a different confirmation.")
            option, path = source
            card = cards.get(selector)
            label = f"{option.entry_id} chain {option.chain}"
            try:
                _check_choice_ids(selector, choice_ids)
                validate_choices(option, path, card, choice_ids)
            except OSError as exc:
                self._discard_changed_evidence(selector, path, card)
                raise EvidenceSelectionError(selector, f"{label}: the input file is no longer readable.") from exc
            except ValueError as exc:
                self._discard_changed_evidence(selector, path, card)
                raise EvidenceSelectionError(selector, str(exc)) from exc

    def _discard_changed_evidence(self, selector: str, path: Path, card: Card | None) -> None:
        """Do not offer the same expired checkbox again on the retry page."""
        if card is None or card.sha256 is None:
            return
        try:
            if input_digest(path) == card.sha256:
                return
        except OSError:
            pass
        with self._lock:
            current = self._cards.get(selector)
            if current is not None and current.sha256 == card.sha256 and not self._stop.is_set():
                self._cards[selector] = replace(
                    current,
                    status="Input changed or is unavailable",
                    explanation="The previous hotspot evidence is no longer verified for this file.",
                    chain=None,
                    sha256=None,
                    evidence=(),
                    primary_reference=None,
                    search_coverage=None,
                    reading_recommendations=(),
                    discovery_problem=None,
                    pdbe_record_count=None,
                    review_url_aliases=(),
                    coordinate_partner_check=None,
                    literature_problems=(),
                    assemblies=(),
                    inspection_atoms=(),
                    protein_searches=(),
                )
                self._revision += 1

    def retain_viewer_drafts(self, posted: dict[str, str]) -> dict[str, str]:
        """Keep drafts whose issued view still matches the downloaded file."""
        with self._lock:
            manifests = {key: self._viewer_manifests.get(key) for key in posted}
        retained = {}
        for selector, payload in posted.items():
            view_id, _, serials = payload.partition("|")
            manifest = manifests[selector]
            if manifest is None or manifest.view_id != view_id:
                continue
            try:
                manifest.resolve_serials(serials)
                if input_digest(self._viewer_inputs[selector][1]) != manifest.card.sha256:
                    continue
            except (OSError, ValueError):
                continue
            with self._lock:
                if not self._stop.is_set() and self._viewer_manifests.get(selector) is manifest:
                    retained[selector] = payload
        return retained

    def start(self) -> None:
        threading.Thread(target=self.run, name="hotspot-preview", daemon=True).start()

    def stop(self) -> None:
        with self._lock:
            self._stop.set()
            self._viewer_annotations.clear()

    def _update(self, card: Card, *, expected: Card | None = None) -> None:
        with self._lock:
            if self._stop.is_set() or (expected is not None and self._cards.get(card.selector) is not expected):
                return
            self._cards[card.selector] = card
            self._revision += 1

    def _mark_incomplete(self, card: Card, path: Path, explanation: str) -> None:
        if self._stop.is_set():
            return
        # Keep verified file citations and annotations only while the bytes still match.
        self._discard_changed_evidence(card.selector, path, card)
        self._update(replace(card, status="Search incomplete", explanation=explanation), expected=card)

    def run(self) -> None:
        groups: dict[str, list[_Local]] = {}
        for option, path in self._inputs:
            if self._stop.is_set():
                return
            card = self._cards[structure_selector(option)]
            try:
                local = _local(card, option, path, self._binder_kind)
            except Exception as error:
                log().error("Hotspot input inspection failed for %s (%s)", card.selector, type(error).__name__)
                self._mark_incomplete(card, path, "The input annotations could not be read.")
                continue
            if isinstance(local, Card):
                self._update(local, expected=card)
            else:
                self._update(local.card, expected=card)
                groups.setdefault(local.public_id, []).append(local)
        if not groups:
            return
        # Each entry publishes as soon as its lookup finishes. The request
        # transport applies the existing per-host rate and concurrency limits.
        with ThreadPoolExecutor(max_workers=min(_PUBLICATION_WORKERS, len(groups))) as pool:
            futures = {pool.submit(self._lookup_entry, members): members for members in groups.values()}
            for future in as_completed(futures):
                try:
                    future.result()
                except Exception as error:
                    members = futures[future]
                    log().error(
                        "Hotspot publication lookup failed for %s (%s)", members[0].public_id, type(error).__name__,
                    )
                    for local in members:
                        self._mark_incomplete(
                            local.card, local.path, "The public evidence lookup could not be completed.",
                        )

    def _lookup_entry(self, members: list[_Local]) -> None:
        if self._stop.is_set():
            return
        reference_pmids = tuple(dict.fromkeys(
            m.reference.interface.pmid for m in members if m.reference and m.reference.interface
        ))
        needs_primary_text = bool(reference_pmids) or any(m.reviewed for m in members)
        lookup = sources.lookup_publications(
            members[0].public_id,
            inspect_text=self._binder_kind in PPI_BINDER_KINDS and needs_primary_text,
            selected_chains=tuple(dict.fromkeys(m.card.chain for m in members if m.public_download and m.card.chain)),
            reference_pmids=reference_pmids,
            deposited_primary=_deposited_primary(members),
        )
        for local in members:
            if self._stop.is_set():
                return
            # Confirmation may invalidate this file while its lookup is finishing.
            try:
                card = _finish(local, lookup.for_chain(local.card.chain), self._binder_kind)
            except Exception as error:
                log().error("Hotspot evidence mapping failed for %s (%s)", local.card.selector, type(error).__name__)
                self._mark_incomplete(
                    local.card, local.path, "The public evidence could not be checked for this chain.",
                )
                continue
            self._update(card, expected=local.card)


def _check_choice_ids(selector: str, choices: tuple[str, ...]) -> None:
    if not _HASH.fullmatch(selector) or any(not _CHOICE.fullmatch(choice) for choice in choices):
        raise ValueError("A hotspot choice needs SELECTOR=CHOICE_ID from hotspot preview.")
    if len(set(choices)) != len(choices):
        raise ValueError("The same hotspot choice was submitted more than once for a structure.")


def parse_choices(values: list[str] | tuple[str, ...]) -> dict[str, tuple[str, ...]]:
    grouped: dict[str, list[str]] = {}
    for value in values:
        selector, _, choice = value.partition("=")
        grouped.setdefault(selector, []).append(choice)
    result = {selector: tuple(choices) for selector, choices in grouped.items()}
    for selector, choices in result.items():
        _check_choice_ids(selector, choices)
    return result


def validate_choices(
    option: StructureOption, path: Path, card: Card | None, choices: tuple[str, ...],
) -> tuple[HotspotPatch, tuple[Evidence, ...]]:
    """Re-bind only accepted choices after checking the exact bytes once more."""
    label = f"{option.entry_id} chain {option.chain}"
    if not choices:
        raise ValueError(f"{label}: omit the structure from the selection to use no hotspots.")
    digest = input_digest(path)
    if any(choice.partition(".")[0] != digest for choice in choices):
        raise ValueError(f"{label}: the input file changed since hotspot preview.")
    if card is None or card.selector != structure_selector(option) or card.sha256 != digest or card.chain is None:
        raise ValueError(f"{label}: the hotspot preview is missing or does not match this file and chain.")
    by_id = {item.choice_id: item for item in card.evidence if item.choice_id and item.patch}
    if set(choices) - by_id.keys():
        raise ValueError(f"{label}: a hotspot choice is unavailable, or belongs to another structure or chain.")
    selected = tuple(by_id[key] for key in sorted(choices))
    atoms: dict[int, set[str]] = {}
    for item in selected:
        for number, names in item.patch.residues:
            atoms.setdefault(number, set()).update(names)
    return HotspotPatch(card.chain, tuple((i, tuple(sorted(names))) for i, names in sorted(atoms.items()))), selected
