"""Shared UniProt and AlphaFold identifiers for both search and saved structures."""

import re

# Try ten-character accessions first so a FASTA search cannot stop after six.
UNIPROT_ACCESSION_PATTERN = (
    r"(?:[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){2}" r"|[OPQ][0-9][A-Z0-9]{3}[0-9]" r"|[A-NR-Z][0-9][A-Z0-9]{3}[0-9])"
)
ALPHAFOLD_ID = re.compile(rf"^AF-(?P<body>{UNIPROT_ACCESSION_PATTERN}(?:-\d+)?)-F\d+$", re.IGNORECASE)
_COMPACT_ALPHAFOLD = re.compile(rf"AF_AF({UNIPROT_ACCESSION_PATTERN})(F[0-9]+)")
_KINOME_ACCESSION = re.compile(rf"{UNIPROT_ACCESSION_PATTERN}(?:-[1-9][0-9]*)?")


def kinome_accession(value: object) -> str:
    """Normalize a complete UniProt accession, preserving an explicit isoform."""
    text = value.strip().upper() if isinstance(value, str) and value.isascii() else ""
    return text if _KINOME_ACCESSION.fullmatch(text) else ""


def expanded_model_id(entry_id: str) -> str:
    """Expand RCSB's compact AlphaFold archive ID without dropping the fragment."""
    value = entry_id.strip().upper()
    match = _COMPACT_ALPHAFOLD.fullmatch(value)
    return f"AF-{match[1]}-{match[2]}" if match else value


def alphafold_uniprot(entry_id: str) -> str:
    """UniProt accession carried by an AF id, including an isoform such as ``P00533-4``."""
    match = ALPHAFOLD_ID.fullmatch(entry_id.strip())
    return match.group("body").upper() if match else ""
