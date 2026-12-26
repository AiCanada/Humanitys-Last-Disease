"""One-hop AlphaFold Kinome predictions for the original structure checklist."""

from __future__ import annotations

import re
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field, replace
from datetime import UTC, datetime
from http.client import HTTPException
from itertools import batched
from pathlib import Path

from rfproteina.disease.hotspot_sources import public_entry_id
from rfproteina.disease.publish import scrubbed_json, write_text_atomically
from rfproteina.disease.research import LookupMissError
from rfproteina.disease.sources import (
    _UNIPROT_ACCESSION,
    ALPHAFOLD_API,
    ALPHAFOLD_ENTRY,
    MAX_STRUCTURE_ROWS,
    RCSB_SEARCH_URL,
    GetJson,
    PostJson,
    ReadValue,
    alphafold_api_url,
    alphafold_match,
    alphafold_uniprot,
    experimental_record,
    rcsb_accession_query,
    rcsb_entity_id,
    rcsb_options_from_results,
)
from rfproteina.disease.structures import KINASES, StructureOption, structure_campaigns

KINOME_API = f"{ALPHAFOLD_ENTRY}/api/kinase-annotations"
KINOME_LICENSE = "https://creativecommons.org/licenses/by-nc/4.0/"
CONFIDENCE = ("high", "very high")
PER_SITE = 3
PER_PROTEIN = 10
_ACCESSION = re.compile(rf"{_UNIPROT_ACCESSION}(?:-[1-9][0-9]*)?")
_LOOKUP_ERRORS = (OSError, HTTPException, ValueError, LookupMissError)
_RCSB_GRAPHQL = "https://data.rcsb.org/graphql"
# One request per batch, even when ten kinases each have twenty deposits.
# Asym IDs are needed to match a listed chain to a numeric search entity.
_ENTRIES = """
query KinomeEntries($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    struct { title }
    struct_keywords { pdbx_keywords text }
    rcsb_entry_info {
      structure_determination_methodology nonpolymer_entity_count branched_entity_count
      polymer_entity_count_DNA polymer_entity_count_RNA polymer_entity_count_nucleic_acid_hybrid
    }
    polymer_entities {
      rcsb_polymer_entity_container_identifiers {
        entity_id asym_ids uniprot_ids
        reference_sequence_identifiers { database_name database_accession database_isoform }
      }
    }
  }
}
"""


@dataclass(frozen=True)
class Prediction:
    substrate: str
    site: str
    confidence: str
    kinase: str
    name: str
    score: float


@dataclass(frozen=True)
class LookupFailure:
    source: str
    identifier: str
    reason: str


@dataclass
class KinomeSearch:
    """All row numbers refer to returned_structures.json, irrespective of display sorting."""

    substrates: dict[str, list[int]] = field(default_factory=dict)
    skipped_rows: list[int] = field(default_factory=list)
    predictions: list[Prediction] = field(default_factory=list)
    matches: dict[str, list[int]] = field(default_factory=dict)
    no_predictions: list[str] = field(default_factory=list)
    no_structures: list[str] = field(default_factory=list)
    failures: list[LookupFailure] = field(default_factory=list)
    retrieved_at: str = field(default_factory=lambda: datetime.now(UTC).isoformat())

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        record = {
            "version": 1,
            "source": "AlphaFold Kinome",
            "license": "CC BY-NC 4.0",
            "license_url": KINOME_LICENSE,
            "endpoints": {
                "annotations": KINOME_API,
                "pdb_search": RCSB_SEARCH_URL,
                "pdb_entities": _RCSB_GRAPHQL,
                "model": ALPHAFOLD_API,
            },
            "settings": {
                "confidence_threshold": CONFIDENCE[0],
                "confidence_classes": CONFIDENCE,
                "kinases_per_site": PER_SITE,
                "kinases_per_protein": PER_PROTEIN,
                "ranking": "Highest kinase score per site, then best score per kinase across sites",
                "experimental_rows_per_kinase": MAX_STRUCTURE_ROWS,
                "fallback": "AlphaFold DB F1 for the exact accession",
            },
            **asdict(self),
        }
        write_text_atomically(directory / "alphafold_kinome.json", scrubbed_json(record))


def _accession(value: object) -> str:
    text = value.strip().upper() if isinstance(value, str) and value.isascii() else ""
    return text if _ACCESSION.fullmatch(text) else ""


def _annotations(substrate: str, read: ReadValue) -> tuple[list[Prediction], str]:
    """Retain every qualifying site for the selected kinases, including repeat hits."""
    try:
        payload = read(f"{KINOME_API}/{substrate}?confidence_threshold={CONFIDENCE[0]}")
    except _LOOKUP_ERRORS:
        return [], "Lookup failed"
    results = payload.get("results") if isinstance(payload, dict) else None
    if not isinstance(results, list):
        return [], "Invalid response"
    sites: dict[str, dict[str, Prediction]] = {}
    problem = ""
    for item in results:
        if not isinstance(item, dict) or _accession(item.get("substrate_accession")) != substrate:
            problem = "Invalid substrate record"
            continue
        confidence = str(item.get("confidence_classification")).strip().lower()
        if confidence in ("very low", "low", "medium"):
            continue
        residue = item.get("unp_residue_name")
        number = item.get("unp_residue_number")
        kinases = item.get("kinases")
        if (
            confidence not in CONFIDENCE
            or residue not in ("S", "T")
            or type(number) is not int
            or number < 1
            or not isinstance(kinases, list)
        ):
            problem = "Invalid site record"
            continue
        site = f"{residue}{number}"
        hits = sites.setdefault(site, {})
        for kinase in kinases:
            accession = _accession(kinase.get("kinase_accession")) if isinstance(kinase, dict) else ""
            score = kinase.get("score") if accession else None
            if type(score) not in (int, float) or not 0 <= score <= 1:
                problem = "Invalid kinase record"
                continue
            if accession not in hits or hits[accession].score < score:
                name = str(kinase.get("kinase_name") or "").strip()
                hits[accession] = Prediction(substrate, site, confidence, accession, name, score)

    top = [p for hits in sites.values() for p in sorted(hits.values(), key=lambda p: -p.score)[:PER_SITE]]
    top.sort(key=lambda p: -p.score)  # Preserve API order for tied scores.
    selected = set(list(dict.fromkeys(p.kinase for p in top))[:PER_PROTEIN])
    return [p for p in top if p.kinase in selected], problem


def _entries(ids: Sequence[str], post: PostJson, result: KinomeSearch) -> dict[str, dict]:
    """Index only requested deposits. A partial GraphQL answer can still have usable entries."""
    entries: dict[str, dict] = {}
    for batch in batched(dict.fromkeys(ids), 100):
        try:
            reply = post(_RCSB_GRAPHQL, {"query": _ENTRIES, "variables": {"ids": list(batch)}})
            data = reply.get("data") if isinstance(reply, dict) else None
            items = data.get("entries") if isinstance(data, dict) else None
        except _LOOKUP_ERRORS:
            items = None
        for item in items if isinstance(items, list) else []:
            entry = public_entry_id(str(item.get("rcsb_id"))) if isinstance(item, dict) else None
            if entry in batch and isinstance(item.get("polymer_entities"), list):
                entries[entry] = item
        for entry in batch:
            if entry not in entries:
                result.failures.append(LookupFailure("RCSB PDB", entry, "Missing deposit metadata"))
    return entries


def _entity(entry: dict, chain: str) -> tuple[str, set[str]]:
    """Match a polymer entity or label chain. Preserve explicit isoforms and ambiguous fusions."""
    for polymer in entry.get("polymer_entities", []):
        ids = polymer.get("rcsb_polymer_entity_container_identifiers") if isinstance(polymer, dict) else None
        if not isinstance(ids, dict):
            continue
        entity = str(ids.get("entity_id") or "")
        chains = ids.get("asym_ids")
        if not chain or (chain != entity and not (isinstance(chains, list) and chain in chains)):
            continue
        refs = ids.get("reference_sequence_identifiers")
        if isinstance(refs, list) and refs:
            values = [
                ref.get("database_isoform") or ref.get("database_accession")
                for ref in refs
                if isinstance(ref, dict) and ref.get("database_name") == "UniProt"
            ]
        else:
            values = ids.get("uniprot_ids")
        accessions = {_accession(value) for value in values} if isinstance(values, list) else set()
        return entity, accessions - {""}
    return "", set()


def _model_id(row: StructureOption) -> str:
    """Expand RCSB's compact AlphaFold archive ID without dropping the fragment."""
    value = row.entry_id.strip().upper()
    match = re.fullmatch(rf"AF_AF({_UNIPROT_ACCESSION})(F[0-9]+)", value)
    return f"AF-{match[1]}-{match[2]}" if match else value


def _substrates(rows: Sequence[StructureOption], post: PostJson, result: KinomeSearch) -> dict[str, dict]:
    pending: dict[int, str] = {}
    resolved: dict[int, str] = {}
    for number, row in enumerate(rows, 1):
        if not row.kinome_input or row.group not in {"protein", "gene"}:
            continue
        resolved[number] = ""
        if row.source == "upload":
            continue
        direct = _accession(row.accession) if row.group == "protein" else ""
        model = alphafold_uniprot(_model_id(row))
        if direct and model and direct != model:
            continue
        if direct or model:
            resolved[number] = direct or model
        elif entry := public_entry_id(row.entry_id):
            pending[number] = entry

    entries = _entries(list(pending.values()), post, result)
    for number, entry in pending.items():
        _, accessions = _entity(entries.get(entry, {}), rows[number - 1].chain)
        if len(accessions) == 1:
            resolved[number] = next(iter(accessions))
    for number, accession in resolved.items():
        if accession:
            result.substrates.setdefault(accession, []).append(number)
        else:
            result.skipped_rows.append(number)
    return entries


def _pdb_hits(kinase: str, post: PostJson) -> tuple[list[str], str]:
    query = rcsb_accession_query(kinase)
    query["request_options"]["results_content_type"] = ["experimental"]
    try:
        payload = post(RCSB_SEARCH_URL, query)
    except _LOOKUP_ERRORS:
        return [], "Lookup failed"
    hits = payload.get("result_set") if isinstance(payload, dict) else None
    if not isinstance(hits, list):
        return [], "Invalid response"
    ids = [rcsb_entity_id(hit) for hit in hits[:MAX_STRUCTURE_ROWS]]
    return list(dict.fromkeys(i for i in ids if i)), "Invalid entity identifier" if None in ids else ""


def _fallback(kinase: str, read: ReadValue, result: KinomeSearch) -> list[StructureOption]:
    entry = f"AF-{kinase}-F1"
    # The prediction endpoint lists isoforms under their parent. Match the
    # full model ID exactly, as the coordinate downloader does.
    url = alphafold_api_url(entry)
    if not url:
        result.failures.append(LookupFailure("AlphaFold DB", kinase, "No exact model match"))
        return []
    try:
        payload = read(url)
    except LookupMissError:
        payload = []
    except _LOOKUP_ERRORS:
        result.failures.append(LookupFailure("AlphaFold DB", kinase, "Lookup failed"))
        return []
    model = alphafold_match(payload, entry)
    if model and model["accession"].upper() in (kinase, entry) and re.fullmatch(r"[A-Za-z0-9]+", model["chain"]):
        return [StructureOption("protein", kinase, entry, model["chain"], model["title"], True, "alphafold")]
    if payload == []:
        result.no_structures.append(kinase)
    else:
        result.failures.append(LookupFailure("AlphaFold DB", kinase, "No exact model match"))
    return []


def _structures(
    kinase: str, hits: list[str], entries: dict[str, dict], read: ReadValue, get: GetJson, result: KinomeSearch
) -> list[StructureOption]:
    if not hits:
        return _fallback(kinase, read, result)
    verified = []
    records = {}
    for identifier in hits:
        entry, _, entity = identifier.rpartition("_")
        record = entries.get(entry)
        if record is None:
            continue
        if not experimental_record(record) or kinase not in _entity(record, entity)[1]:
            result.failures.append(LookupFailure("RCSB PDB", f"{kinase} / {identifier}", "Unverified match"))
            continue
        verified.append({"identifier": identifier})
        records[entry] = record
    # Unavailable metadata cannot establish that no experimental structure exists.
    return rcsb_options_from_results(
        [(kinase, "protein", {"result_set": verified})],
        get=get,
        records=records,
        row_limit=MAX_STRUCTURE_ROWS,
        include_companions=False,
    )[:MAX_STRUCTURE_ROWS]


def search_kinome(
    original: Sequence[StructureOption],
    *,
    read: ReadValue,
    post: PostJson,
    get: GetJson,
    progress: Callable[[int, int, str], None] | None = None,
) -> tuple[list[StructureOption], KinomeSearch]:
    """Append verified kinase structures in stable order, querying only the original proteins."""
    result = KinomeSearch()
    entries = _substrates(original, post, result)
    with ThreadPoolExecutor(max_workers=3) as pool:
        annotations = pool.map(lambda key: _annotations(key, read), result.substrates)
        for index, (substrate, (predictions, error)) in enumerate(zip(result.substrates, annotations, strict=True)):
            if progress:
                progress(index + 1, len(result.substrates), substrate)
            if error:
                result.failures.append(LookupFailure("AlphaFold Kinome", substrate, error))
            elif not predictions:
                result.no_predictions.append(substrate)
            result.predictions.extend(predictions)

        kinases = list(dict.fromkeys(p.kinase for p in result.predictions))
        searches = pool.map(lambda key: _pdb_hits(key, post), kinases)
        hits: dict[str, list[str]] = {}
        for index, (kinase, (ids, error)) in enumerate(zip(kinases, searches, strict=True)):
            if progress:
                progress(index + 1, len(kinases), kinase)
            if error:
                result.failures.append(LookupFailure("RCSB PDB", kinase, error))
                if not ids:
                    continue
            hits[kinase] = ids

    requested = [key.rpartition("_")[0] for ids in hits.values() for key in ids]
    entries.update(_entries([entry for entry in requested if entry not in entries], post, result))
    rows = list(original)
    listed: dict[tuple[str, str], int] = {}
    for number, row in enumerate(rows, 1):
        # Keep every saved slot. Only this search's verified hits earn the badge.
        if KINASES in row.campaigns:
            rows[number - 1] = replace(row, campaigns=tuple(name for name in row.campaigns if name != KINASES))
        if row.group not in {"protein", "gene"} or row.source == "upload":
            continue
        entry = public_entry_id(row.entry_id) or _model_id(row)
        listed.setdefault((entry, row.chain), number)
        if entry.startswith("AF-") and row.chain == "1":
            # RCSB lists the model's polymer entity as 1. AlphaFold DB uses chain A.
            listed.setdefault((entry, "A"), number)
        entity, _ = _entity(entries.get(entry, {}), row.chain)
        if entity:
            listed.setdefault((entry, entity), number)

    for kinase, ids in hits.items():
        for option in _structures(kinase, ids, entries, read, get, result):
            key = (option.entry_id, option.chain)
            if key not in listed:
                rows.append(replace(option, kinome_input=False))
                listed[key] = len(rows)
            number = listed[key]
            existing = rows[number - 1]
            classes = tuple(dict.fromkeys((*structure_campaigns(existing), *structure_campaigns(option), KINASES)))
            rows[number - 1] = replace(existing, campaigns=classes, predicted=option.predicted, methodology_known=True)
            result.matches.setdefault(kinase, []).append(number)
    return rows, result
