"""Read-only hotspot evidence and file-bound selections shared by all clients."""

from __future__ import annotations

import hashlib
import json
import math
import re
import secrets
import threading
from contextlib import suppress
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.design_spec import _polymer_span
from rfproteina.disease.hotspot_input import hotspot_columns, read_cif, reviewed_reference
from rfproteina.disease.hotspots import PPI_BINDER_KINDS, HotspotPatch, resolve_hotspots
from rfproteina.disease.structures import StructureOption, structure_selector

if TYPE_CHECKING:
    from biotite.structure.io.pdbx import CIFFile

_HASH = re.compile(r"[0-9a-f]{64}", re.ASCII)
_CHOICE = re.compile(r"([0-9a-f]{64})\.[0-9a-f]{64}", re.ASCII)
_ATOM = re.compile(r"[A-Z][A-Z0-9]{0,3}", re.ASCII)
_SERIAL = re.compile(r"0|[1-9][0-9]*", re.ASCII)
_PICKER_SOURCE = "Picked in 3D viewer"
_REOPEN_VIEW = "the 3D view is no longer current for this structure. Reopen the viewer to pick atoms."
def input_digest(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


@dataclass(frozen=True)
class Evidence:
    source: str
    explanation: str
    citation: sources.Citation | None = None
    patch: HotspotPatch | None = None
    choice_id: str | None = None
    site: str = ""

    def record(self) -> dict[str, object]:
        return {
            "source": self.source,
            "explanation": self.explanation,
            "citation": self.citation.record() if self.citation else None,
            "site": self.site,
            "positions": self.patch.record()["residues"] if self.patch else [],
            "choice_id": self.choice_id,
        }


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
    span: tuple[int, int]
    reviewed: sources.ReviewedEntry | None
    cif: CIFFile | None
    archive_site: bool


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


def _local(
    card: Card, option: StructureOption, path: Path, binder_kind: str, *, viewer_bytes: bytes | None = None,
) -> Card | _Local:
    try:
        raw = path.read_bytes() if viewer_bytes is None else viewer_bytes
        digest = hashlib.sha256(raw).hexdigest()
        card = replace(card, sha256=digest)
        text = raw.decode("utf-8")
        cif = read_cif(text)
    except (ValueError, OSError):
        return replace(card, status="Search incomplete", explanation="The input could not be read as mmCIF.")

    entry = cif.block.get("entry")
    file_id = sources.public_entry_id(str(entry["id"].as_item())) if entry is not None and "id" in entry else None
    selected_id = sources.public_entry_id(option.entry_id) if option.source == "rcsb" and not option.predicted else None
    reviewed = sources.REVIEWED_ENTRIES.get(file_id) if file_id is not None else None
    differs_from_reference = False
    if (
        reviewed and sources.permits_selection_source(option.source, option.entry_id, predicted=option.predicted)
        and (selected_id is None or selected_id == file_id)
    ):
        if reviewed_reference(read_cif(text)) is None:
            reviewed = None
            differs_from_reference = True
    else:
        reviewed = None
    public_id = file_id if reviewed else (selected_id if selected_id == file_id else None)

    try:
        span = _polymer_span(text, option.chain, strict=True)
        if span is None:
            raise ValueError(f"Could not resolve a protein chain for {option.chain} in this file.")
        card = replace(card, chain=span[0])
    except ValueError as exc:
        return replace(card, status="Search incomplete", explanation=str(exc))

    evidence = ()
    if viewer_bytes is None:
        selectable = bool(reviewed and binder_kind in PPI_BINDER_KINDS)
        evidence = _file_choices(card, cif, path, span[1:], selectable=selectable)
    if differs_from_reference:
        evidence += (Evidence(
            "For review", "The file differs from the reviewed archive version. No site can be applied.",
        ),)
    if public_id is None:
        explanation = (
            "This upload has no verified public identity. Only local annotations were inspected."
            if option.source == "upload"
            else "The input did not verify the selected public entry. Literature cannot be matched to this file."
        )
        return replace(card, status="Literature matching unavailable", explanation=explanation, evidence=evidence)
    # Unreviewed entries need only bibliographic context. Don't retain their
    # coordinate tables in memory while their requests are running.
    return _Local(
        replace(card, evidence=evidence), path, public_id, span[1:], reviewed, cif if reviewed else None,
        "struct_site" in cif.block,
    )


def _pickable_atoms(local: _Local) -> tuple[_ViewerAtom, ...]:
    """Map the vendored viewer's zero-based CIF row serials to exact label atoms."""
    if local.reviewed is None or local.cif is None:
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
    assert local.cif is not None
    table = local.cif.block["atom_site"]
    fields = ("label_asym_id", "auth_seq_id", "label_seq_id", "label_comp_id", "pdbx_PDB_ins_code")
    rows = set(zip(*(table[field].as_array(str) for field in fields), strict=True))
    if claim.partner not in {row[0] for row in rows} or claim.partner == claim.chain:
        raise ValueError("The study's interaction partner is not identifiable in the file.")
    numbers = []
    for number, name in claim.positions:
        mapped = {(seq, comp, code) for chain, auth, seq, comp, code in rows if chain == claim.chain and auth == number}
        if len(mapped) != 1:
            raise ValueError(f"Author position {name} {number} does not map uniquely to chain {claim.chain}.")
        seq, comp, code = mapped.pop()
        if code not in {".", "?"} or comp != name or not str(seq).isdigit():
            raise ValueError(f"Author position {name} {number} does not match the residue in chain {claim.chain}.")
        numbers.append((int(seq), None))
    return resolve_hotspots(local.path, claim.chain, *local.span, tuple(numbers))


def _finish(local: _Local, lookup: sources.PublicationLookup, binder_kind: str) -> Card:
    card = local.card
    evidence = list(card.evidence)
    publications = {p.pmid: p for p in lookup.publications}
    # Entries outside the reviewed scope are references only. In particular this
    # does not map residues or retrieve claim text for toxin/pathogen interactions.
    if local.reviewed is None and lookup.primary:
        evidence.append(Evidence(
            "For review", "Bibliographic context only. This interaction is not verified for hotspot selection.",
            lookup.primary,
        ))
    # A site described by the archive is never classified as a hotspot.
    if lookup.archive_site or local.archive_site:
        evidence.append(Evidence(
            "For review", "An archive binding-site annotation does not establish a hotspot for this interaction.",
            sources.Citation("wwPDB binding-site definition", sources.SITE_DEFINITION),
        ))
    by_site: dict[str, list[tuple[HotspotPatch, Evidence]]] = {}
    mapping_failed: set[str] = set()
    used: set[str] = set()
    unavailable = []
    if local.reviewed is not None and binder_kind in PPI_BINDER_KINDS:
        for claim in local.reviewed.sites:
            if claim.chain != card.chain:
                continue
            paper = publications.get(claim.pmid)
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
            item = Evidence("Supported by a study", claim.finding, cite, patch, site=claim.site)
            by_site.setdefault(claim.site, []).append((patch, item))
            used.add(claim.pmid)
    for site, proposals in by_site.items():
        if site in mapping_failed or len({patch.residues for patch, _ in proposals}) > 1:
            evidence.extend(
                Evidence(
                    "For review", "Sources disagree on where this site maps in the selected chain.",
                    item.citation, site=site,
                )
                for _, item in proposals
            )
        else:
            evidence.append(card.bind(proposals[0][1]))
    for paper in lookup.publications:
        if paper.pmid not in used:
            evidence.append(Evidence(
                "For review", "This citation does not establish a hotspot for the selected chain and interaction.",
                paper.citation,
            ))
    if lookup.primary and not any(item.citation and item.citation.url == lookup.primary.url for item in evidence):
        evidence.append(Evidence(
            "For review", "The archive's primary citation does not establish a hotspot for this chain.", lookup.primary,
        ))

    # A file could be edited during an outbound request, or even while the native
    # parser was resolving sites. Discard the now-stale choices, including local ones.
    try:
        current = input_digest(local.path)
    except OSError:
        current = None
    if current != card.sha256:
        return replace(
            card, status="Search incomplete", explanation="The input file changed during preview.", evidence=(),
        )
    problems = tuple(dict.fromkeys([*lookup.problems, *unavailable]))
    if problems:
        return replace(
            card, status="Search incomplete", explanation=". ".join(problems) + ".", evidence=tuple(evidence),
        )
    if any(item.choice_id for item in evidence):
        return replace(
            card, status="Choices available", explanation="Select only the sites you want to use.",
            evidence=tuple(evidence),
        )
    return replace(
        card, status="No documented hotspot found", explanation="No evidence qualifies for this chain and interaction.",
        evidence=tuple(evidence),
    )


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

    def viewer_payload(self, selector: str, *, allow_picks: bool = True) -> dict[str, object] | None:
        """Serve downloaded text with an authoritative, per-view atom manifest."""
        source = self._viewer_inputs.get(selector)
        if source is None:
            return None
        with self._viewer_locks[selector]:
            return self._viewer_payload(selector, source, allow_picks=allow_picks)

    def _viewer_payload(
        self, selector: str, source: tuple[StructureOption, Path], *, allow_picks: bool,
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
            if manifest and (not allow_picks or not supports_picks or manifest.card.sha256 != digest):
                del self._viewer_manifests[selector]
                manifest = None
        payload: dict[str, object] = {"cif": text, "sha256": digest, "atoms": [], "view_id": None}
        if not allow_picks:
            return {**payload, "notice": "View only while using the manual hotspot list."}
        if not supports_picks:
            return {**payload, "notice": "View only. Hotspots apply to protein and peptide binder jobs."}
        if manifest is None:
            with suppress(ValueError, KeyError, IndexError, TypeError, ImportError):
                card = Card(selector, option.entry_id, option.chain)
                local = _local(card, option, path, self._binder_kind, viewer_bytes=raw)
                if isinstance(local, _Local) and (atoms := _pickable_atoms(local)):
                    manifest = _ViewManifest(secrets.token_hex(32), local.card, local.span, atoms)
            if manifest is None:
                return {
                    **payload, "notice": "View only. This file and chain do not have a verified reference for picking.",
                }
            with self._lock:
                if self._stop.is_set():
                    return None
                self._viewer_manifests[selector] = manifest
        return {
            **payload,
            "atoms": [list(row) for row in manifest.atoms],
            "view_id": manifest.view_id,
            "notice": "Rotate and zoom to your area, then click highlighted-chain atoms to add or remove them.",
        }

    def apply_viewer_choices(self, posted: dict[str, str]) -> dict[str, tuple[str, ...]]:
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
                or not _HASH.fullmatch(view_id)
                or not secrets.compare_digest(view_id, manifest.view_id)
            ):
                raise ViewerSelectionError(selector, f"{label}: {_REOPEN_VIEW}")
            try:
                if input_digest(path) != manifest.card.sha256:
                    raise ValueError("the input file changed since opening the 3D viewer. Reopen it to pick atoms.")
                requested = manifest.resolve_serials(serials)
                assert manifest.card.chain is not None
                patch = resolve_hotspots(path, manifest.card.chain, *manifest.span, requested)
                if input_digest(path) != manifest.card.sha256:
                    raise ValueError("the input file changed while verifying the 3D selection.")
                resolved = {(number, atom) for number, atoms in patch.residues for atom in atoms}
                if patch.chain != manifest.card.chain or resolved != set(requested):
                    raise ValueError("the picked atoms do not match the generation input. Reopen the 3D viewer.")
            except OSError as exc:
                raise ViewerSelectionError(selector, f"{label}: the input file is no longer readable.") from exc
            except (ValueError, KeyError, ImportError) as exc:
                raise ViewerSelectionError(selector, f"{label}: {exc}") from exc
            selection = Evidence(_PICKER_SOURCE, "Atoms explicitly selected on the downloaded CIF.", patch=patch)
            checked[selector] = manifest, manifest.card.bind(selection)

        choices = {}
        with self._lock:
            for selector, (manifest, _) in checked.items():
                if self._viewer_manifests.get(selector) is not manifest:
                    verified = manifest.card
                    label = f"{verified.structure_id} chain {verified.requested_chain}"
                    raise ViewerSelectionError(selector, f"{label}: {_REOPEN_VIEW}")
            if checked:
                # This opt-in is final for the page. Freeze its background
                # evidence before publishing and retire its viewer capabilities.
                self._stop.set()
                self._viewer_manifests.clear()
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

    def _update(self, card: Card, *, expected: Card | None = None) -> None:
        with self._lock:
            if self._stop.is_set() or (expected is not None and self._cards.get(card.selector) is not expected):
                return
            self._cards[card.selector] = card
            self._revision += 1

    def run(self) -> None:
        groups: dict[str, list[_Local]] = {}
        for option, path in self._inputs:
            if self._stop.is_set():
                return
            card = self._cards[structure_selector(option)]
            try:
                local = _local(card, option, path, self._binder_kind)
            except (OSError, ValueError, KeyError, ImportError):
                self._update(replace(
                    card, status="Search incomplete", explanation="The input annotations could not be read.",
                ))
                continue
            if isinstance(local, Card):
                self._update(local)
            else:
                self._update(local.card)
                groups.setdefault(local.public_id, []).append(local)
        for entry, members in groups.items():
            if self._stop.is_set():
                return
            lookup = sources.lookup_publications(
                entry, inspect_text=self._binder_kind in PPI_BINDER_KINDS and any(m.reviewed for m in members),
            )
            for local in members:
                if self._stop.is_set():
                    return
                # Confirmation may invalidate this file while its lookup is finishing.
                self._update(_finish(local, lookup, self._binder_kind), expected=local.card)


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
