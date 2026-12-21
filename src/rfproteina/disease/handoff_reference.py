"""Optional public target metadata for an unresolved deposited reference.

Only a PDB entry and polymer entity go to RCSB. The response is context about
the deposited target and can never be a candidate measurement or an assay.
"""

from __future__ import annotations

import hashlib
import re
from datetime import UTC, datetime
from functools import lru_cache
from http.client import HTTPException, HTTPSConnection

import gemmi

from rfproteina.disease.campaign_receipts import parse_campaign_json
from rfproteina.disease.handoff_molecules import _rows
from rfproteina.disease.limits import USER_AGENT, slot
from rfproteina.disease.target_liability import uniprot_accession

_ENTRY = re.compile(r"[1-9][A-Z0-9]{3}")
_ENTITY = re.compile(r"[1-9][0-9]{0,5}")
_LIMIT = 2 * 1024 * 1024
_HOST = "data.rcsb.org"


@lru_cache(maxsize=64)
def _read(entry: str, entity: str) -> tuple[dict, str, str]:
    """Reuse successful public responses during a launcher session. Do not follow redirects."""
    if not _ENTRY.fullmatch(entry) or not _ENTITY.fullmatch(entity):
        raise ValueError("Invalid public structure identifier")
    path = f"/rest/v1/core/polymer_entity/{entry}/{entity}"
    with slot(f"https://{_HOST}{path}"):
        connection = HTTPSConnection(_HOST, timeout=6)
        try:
            connection.request("GET", path, headers={"Accept": "application/json", "User-Agent": USER_AGENT})
            response = connection.getresponse()
            if response.status != 200:
                raise OSError("Public reference unavailable")
            raw = response.read(_LIMIT + 1)
        finally:
            connection.close()
    if len(raw) > _LIMIT:
        raise ValueError("Oversized public reference")
    payload = parse_campaign_json(raw.decode("utf-8"))
    if not isinstance(payload, dict):
        raise ValueError("Invalid public reference")
    return payload, hashlib.sha256(raw).hexdigest(), datetime.now(UTC).isoformat()


def _regions(payload: dict, accession: str, length: int) -> list[dict]:
    """Require a single unambiguous SIFTS alignment on the exact reference scale."""
    records = [
        row for row in payload.get("rcsb_polymer_entity_align", [])
        if isinstance(row, dict) and row.get("provenance_source") == "SIFTS"
        and row.get("reference_database_name") == "UniProt"
    ]
    if len(records) != 1 or records[0].get("reference_database_accession") != accession:
        return []
    mapped = []
    last = last_reference = 0
    for region in records[0].get("aligned_regions", []):
        if not isinstance(region, dict):
            return []
        start, count, ref = (region.get(k) for k in ("entity_beg_seq_id", "length", "ref_beg_seq_id"))
        if not all(type(n) is int and 0 < n <= 10_000_000 for n in (start, count, ref)):
            return []
        last_end = start + count - 1
        if start <= last or ref <= last_reference or last_end > length:
            return []
        mapped.append({"entity_begin": start, "entity_end": last_end, "reference_begin": ref})
        last, last_reference = last_end, ref + count - 1
    return mapped


def lookup(source: str, entry: str, interface: dict) -> dict:
    """Check an exact public entity only after saved residue mapping could not identify the target."""
    if interface.get("blocker") != "target_interface_intended_reference_unmapped":
        return {}
    accession = uniprot_accession(interface.get("intended_accession", ""))
    chains = interface.get("chains", [])
    entry = entry.upper() if isinstance(entry, str) else ""
    if not _ENTRY.fullmatch(entry) or not accession or not isinstance(chains, list) or len(chains) != 1:
        return {}
    chain = chains[0]
    try:
        if not all(isinstance(chain[key], str) and chain[key] for key in ("chain", "author_chain")):
            return {}
        local = sorted({row["accession"] for row in chain["segments"]})
        if not all(isinstance(code, str) and code for code in local) or accession in local:
            return {}
        block = gemmi.cif.read_string(source).sole_block()
        if [gemmi.cif.as_string(v).upper() for v in block.find_values("_entry.id")] != [entry]:
            return {}
        entity, = [r["entity_id"] for r in _rows(block, "_struct_asym.") if r.get("id") == chain["chain"]]
        if not _ENTITY.fullmatch(entity):
            return {}
        polymer, = [r for r in _rows(block, "_entity_poly.") if r.get("entity_id") == entity]
        sequence = "".join(polymer["pdbx_seq_one_letter_code_can"].split())
        if not sequence or not re.fullmatch("[A-Z]+", sequence):
            return {}
    except (KeyError, RuntimeError, TypeError, ValueError):
        return {}
    result = {
        "scope": "deposited_target_only", "source": "RCSB PDB / SIFTS",
        "entry_id": entry, "entity_id": entity, "chain": chain["chain"], "author_chain": chain["author_chain"],
        "deposited_accessions": local, "requested_accession": accession,
        "url": f"https://www.rcsb.org/structure/{entry}",
        "request_url": f"https://{_HOST}/rest/v1/core/polymer_entity/{entry}/{entity}",
        "source_decoded_sha256": interface.get("source_decoded_sha256", ""),
    }
    try:
        payload, digest, checked = _read(entry, entity)
        result.update(response_sha256=digest, retrieved_at=checked)
        identifiers = payload["rcsb_polymer_entity_container_identifiers"]
        canonical = payload["entity_poly"]["pdbx_seq_one_letter_code_can"]
        labels, authors = identifiers["asym_ids"], identifiers["auth_asym_ids"]
        if (identifiers["entry_id"] != entry or identifiers["entity_id"] != entity
                or not isinstance(labels, list) or not isinstance(authors, list) or len(labels) != len(authors)
                or labels.count(chain["chain"]) != 1 or authors.count(chain["author_chain"]) != 1
                or authors[labels.index(chain["chain"])] != chain["author_chain"]
                or not isinstance(canonical, str) or "".join(canonical.split()) != sequence):
            return {**result, "status": "entity_mismatch"}
        mapped = _regions(payload, accession, len(sequence))
        if not mapped:
            return {**result, "status": "no_exact_alignment"}
        return {
            **result, "status": "alternate_mapping" if local and local != [accession] else "reference_mapping",
            "sifts_accession": accession, "regions": mapped, "polymer_length": len(sequence),
        }
    except (HTTPException, OSError, ValueError, KeyError, TypeError, RecursionError):
        return {**result, "status": "unavailable"}
