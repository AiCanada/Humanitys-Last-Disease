"""Read structure identifiers from the first column of a local CSV."""

from __future__ import annotations

import csv
import re
from collections.abc import Callable
from pathlib import Path

from rfproteina.disease.hotspot_sources import public_entry_id
from rfproteina.disease.sources import (
    _UNIPROT_ACCESSION,
    alphafold_uniprot,
    is_alphafold_id,
    is_gene_symbol,
    is_rcsb_model_id,
)
from rfproteina.disease.structures import StructureOption

_UNIPROT = re.compile(rf"{_UNIPROT_ACCESSION}(?:-[0-9]+)?")
_GENE_HEADERS = {"GENE", "GENEID", "GENESYMBOL", "HGNC"}
_HEADERS = {
    "ID",
    "IDENTIFIER",
    "ACCESSION",
    "ENTRY",
    "ENTRYID",
    "STRUCTURE",
    "STRUCTUREID",
    "STRUCTUREIDENTIFIER",
    "PROTEINID",
    "PDB",
    "PDBID",
    "PDBCODE",
    "PDBENTRYID",
    "ALPHAFOLD",
    "ALPHAFOLDID",
    "ALPHAFOLDENTRYID",
    "UNIPROT",
    "UNIPROTID",
    "UNIPROTACCESSION",
    *_GENE_HEADERS,
}


def _identifier(value: str, *, gene_column: bool) -> str | None:
    """Recognize archive identifiers first and avoid treating free text as a gene."""
    if not value.isascii():
        return None
    entry = value.upper()
    if pdb := public_entry_id(entry):
        return pdb
    if is_alphafold_id(entry) or is_rcsb_model_id(entry) or _UNIPROT.fullmatch(entry):
        return entry
    # Allow a space between a symbol and its numeric part, never join words,
    # quoted lines, or fragments of an otherwise malformed archive identifier.
    symbol = re.sub(r"(?<=[A-Z]) +(?=[0-9])", "", entry)
    if not is_gene_symbol(symbol) or (not gene_column and not any(c.isdigit() for c in symbol)):
        return None
    return symbol


def read_structure_ids(path: Path) -> tuple[str, ...]:
    """Return distinct IDs in file order. Validate the entire file before returning any IDs."""
    if path.suffix.lower() != ".csv":
        raise ValueError("Choose a .csv file containing structure IDs in the first column.")

    identifiers: dict[str, None] = {}
    first = True
    gene_column = False
    try:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream, strict=True, skipinitialspace=True)
            while True:
                # A quoted field may span lines. Report the start of the failing record.
                row_number = reader.line_num + 1
                row = next(reader, None)
                if row is None:
                    break
                if not any(cell.strip() for cell in row):
                    continue
                value = row[0].strip()
                if not value:
                    raise ValueError(f"CSV row {row_number} is missing a structure ID in the first column.")
                header = re.sub(r"[ _-]+", "", value.upper())
                is_header = value.isascii() and value[0].isalpha() and header in _HEADERS
                if first:
                    first = False
                    if is_header:
                        gene_column = header in _GENE_HEADERS
                        continue
                entry = None if is_header else _identifier(value, gene_column=gene_column)
                if not entry:
                    raise ValueError(
                        f"Invalid structure ID on CSV row {row_number}. Use a PDB ID, AlphaFold ID, "
                        "UniProt accession, or gene symbol. For letters only, use a Gene ID header."
                    )
                identifiers[entry] = None
    except csv.Error as exc:
        raise ValueError(f"Malformed CSV row {row_number}. Check the field lengths and quotation marks.") from exc
    except UnicodeDecodeError as exc:
        raise ValueError("The structure CSV must be encoded as UTF-8.") from exc
    except OSError as exc:
        raise ValueError(f"Cannot read the structure CSV. {exc.strerror}") from exc

    if not identifiers:
        raise ValueError("The CSV contains no structure IDs in the first column.")
    return tuple(identifiers)


def csv_structure_options(path: Path) -> list[StructureOption]:
    """List requests locally. The regular downloader checks the selected archive entries."""
    options: dict[str, StructureOption] = {}
    for value in read_structure_ids(path):
        model = is_rcsb_model_id(value)
        if not (public_entry_id(value) or model or is_alphafold_id(value) or _UNIPROT.fullmatch(value)):
            # Reading the file stays offline. The caller resolves validated
            # symbols before presenting the list of available records.
            options[value] = StructureOption(
                group="gene",
                accession=value,
                entry_id=value,
                chain="",
                title=f"Gene {value}",
                predicted=False,
                source="gene",
                methodology_known=False,
            )
            continue
        # Use the first AlphaFold fragment for a bare accession. Preserve explicit
        # isoforms and fragment numbers, including other fragments of the same protein.
        entry_id = f"AF-{value}-F1" if _UNIPROT.fullmatch(value) else value
        if entry_id in options:
            continue
        accession = alphafold_uniprot(entry_id)
        predicted = model or bool(accession)
        label = "RCSB model" if model else ("AlphaFold" if accession else "PDB")
        options[entry_id] = StructureOption(
            group="protein",
            accession=accession or entry_id,
            entry_id=entry_id,
            chain="1" if model else "A",
            title=f"{label} {entry_id}",
            predicted=predicted,
            source="alphafold" if accession else "rcsb",
            # No experimental method has been checked for a bare PDB ID.
            methodology_known=predicted,
        )
    return list(options.values())


def expand_gene_options(
    rows: list[StructureOption],
    resolve: Callable[[str], list[StructureOption]],
) -> list[StructureOption]:
    """Replace each gene ID with the deposited structures ``resolve`` returns.

    PDB, AlphaFold, and UniProt rows pass through. A gene with no deposited
    structure is an error, not an empty download.
    """
    expanded: list[StructureOption] = []
    seen: set[tuple[str, str]] = set()
    for row in rows:
        batch = resolve(row.entry_id) if row.source == "gene" else [row]
        if not batch:
            raise ValueError(f"No deposited structures found for gene {row.entry_id}.")
        for item in batch:
            if item.source == "gene":
                raise ValueError(f"Gene {item.entry_id} was not resolved to a deposited structure.")
            key = (item.entry_id.upper(), item.chain)
            if key in seen:
                continue
            seen.add(key)
            expanded.append(item)
    return expanded


def merge_imported_options(
    records: list[StructureOption], imported: list[StructureOption], *, append: bool = False
) -> tuple[list[StructureOption], set[StructureOption]]:
    """Preselect one row per imported entry and chain. Append to an already numbered checklist."""
    existing = {}
    for row in records:
        existing.setdefault((row.entry_id.upper(), row.chain), row)
    added = []
    checked = set()
    for row in imported:
        key = (row.entry_id.upper(), row.chain)
        if key not in existing:
            existing[key] = row
            added.append(row)
        checked.add(existing[key])
    return (records + added if append else added + records), checked
