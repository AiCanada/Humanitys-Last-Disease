"""Curated human reference targets for a read-only RCSB longevity search."""

from collections.abc import Mapping
from dataclasses import dataclass

from rfproteina.disease.lookup import Disease
from rfproteina.disease.sources import GetJson, PostJson, collect_rcsb_options, rcsb_accession_query
from rfproteina.disease.structures import StructureOption

LONGEVITY_SEARCH_ACTION = "longevity-search"
LONGEVITY_SEARCH_LABEL = "Life Extensions/Longevity Search"
LONGEVITY_CONTEXT = Disease("Longevity and age-reversal research", "research:longevity")


@dataclass(frozen=True)
class LongevityTarget:
    """A human protein and the primary study behind its inclusion."""

    symbol: str
    accession: str
    research: str
    pmid: int


LONGEVITY_TARGETS = (
    LongevityTarget("SIRT1", "Q96EB6", "Brain SIRT1 and lifespan in mice", 24011076),
    LongevityTarget("MTOR", "P42345", "mTOR inhibition and lifespan in mice", 19587680),
    LongevityTarget("PRKAA2", "P54646", "AMPK signaling and lifespan in yeast, worms, and flies", 42810392),
    LongevityTarget("NAMPT", "P43490", "NAD metabolism in aging mouse neural stem cells", 24811750),
    LongevityTarget("FOXO3", "O43524", "Genetic variation associated with human longevity", 18765803),
    LongevityTarget("TERT", "O14746", "Tissue recovery in telomerase-deficient mice", 21113150),
)
LONGEVITY_PANEL = tuple((target.symbol, target.accession) for target in LONGEVITY_TARGETS)
LONGEVITY_ACCESSIONS = tuple(accession for _, accession in LONGEVITY_PANEL)
LONGEVITY_ROWS_PER_TARGET = 6
LONGEVITY_MIN_POLYMER_LENGTH = 60
LONGEVITY_SCOPE_NOTE = (
    "Research associations only. These structures do not demonstrate human age reversal or lifespan extension."
)


def structure_hit_label(row: StructureOption, targets: Mapping[str, LongevityTarget]) -> str:
    """Identify a live panel match by its PDB polymer entity in both pickers."""
    target = targets.get(row.accession)
    if target is not None and row.source == "rcsb" and row.chain.isdecimal():
        return f"{row.entry_id} entity {row.chain} {target.symbol} ({row.accession}) {row.title}"
    return f"{row.entry_id} chain {row.chain} {row.accession} {row.title}"


def _longevity_query(accession: str) -> dict:
    query = rcsb_accession_query(accession, rows=LONGEVITY_ROWS_PER_TARGET)
    # The same accession can identify an assay peptide or a protein domain.
    # Filter on the matched entity before RCSB paginates the results.
    length = {
        "type": "terminal",
        "service": "text",
        "parameters": {
            "attribute": "entity_poly.rcsb_sample_sequence_length",
            "operator": "greater_or_equal",
            "value": LONGEVITY_MIN_POLYMER_LENGTH,
        },
    }
    query["query"] = {"type": "group", "logical_operator": "and", "nodes": [query["query"], length]}
    query["request_options"]["results_content_type"] = ["experimental"]
    return query


def search_longevity_structures(
    *,
    post: PostJson,
    get: GetJson,
    records: dict[str, dict] | None = None,
) -> list[StructureOption]:
    """Find experimental PDB entries that map to the curated human accessions."""

    queries = ((accession, "protein", _longevity_query(accession)) for accession in LONGEVITY_ACCESSIONS)
    return collect_rcsb_options(
        queries,
        post=post,
        get=get,
        records=records,
        row_limit=LONGEVITY_ROWS_PER_TARGET,
        include_companions=False,
    )
