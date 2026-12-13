"""Read structure identifiers from the first column of a local CSV."""

from __future__ import annotations

import csv
import re
from pathlib import Path

from rfproteina.disease.hotspot_sources import public_entry_id
from rfproteina.disease.sources import _UNIPROT_ACCESSION, alphafold_uniprot, is_alphafold_id
from rfproteina.disease.structures import StructureOption

_UNIPROT = re.compile(rf"{_UNIPROT_ACCESSION}(?:-[0-9]+)?")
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
}


def read_structure_ids(path: Path) -> tuple[str, ...]:
    """Return distinct IDs in file order. Validate the entire file before returning any IDs."""
    if path.suffix.lower() != ".csv":
        raise ValueError("Choose a .csv file containing structure IDs in the first column.")

    identifiers: dict[str, None] = {}
    first = True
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
                entry = value.upper()
                if first:
                    first = False
                    if entry[0].isalpha() and re.sub(r"[ _-]+", "", entry) in _HEADERS:
                        continue
                pdb = public_entry_id(entry)
                if not value.isascii() or not (pdb or is_alphafold_id(entry) or _UNIPROT.fullmatch(entry)):
                    raise ValueError(
                        f"Invalid structure ID on CSV row {row_number}. "
                        "The first column must contain a PDB ID, AlphaFold ID or UniProt accession."
                    )
                identifiers[pdb or entry] = None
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
        # Use the first AlphaFold fragment for a bare accession. Preserve explicit
        # isoforms and fragment numbers, including other fragments of the same protein.
        entry_id = f"AF-{value}-F1" if _UNIPROT.fullmatch(value) else value
        if entry_id in options:
            continue
        accession = alphafold_uniprot(entry_id)
        predicted = bool(accession)
        options[entry_id] = StructureOption(
            group="protein",
            accession=accession or entry_id,
            entry_id=entry_id,
            chain="A",
            title=f"AlphaFold {entry_id}" if predicted else f"PDB {entry_id}",
            predicted=predicted,
            source="alphafold" if predicted else "rcsb",
            # No experimental method has been checked for a bare PDB ID.
            methodology_known=predicted,
        )
    return list(options.values())
