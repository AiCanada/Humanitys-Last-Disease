"""Curated human reference targets for a read-only RCSB longevity search."""

from collections.abc import Callable, Iterator, Mapping
from dataclasses import dataclass
from http.client import HTTPException

from rfproteina.disease.hotspot_sources import public_entry_id
from rfproteina.disease.longevity_studies import LONGEVITY_STUDIES, LongevityStudy
from rfproteina.disease.lookup import Disease
from rfproteina.disease.sources import (
    RCSB_SEARCH_URL,
    GetJson,
    PostJson,
    rcsb_accession_query,
    rcsb_options_from_results,
)
from rfproteina.disease.structures import StructureOption

LONGEVITY_SEARCH_ACTION = "longevity-search"
LONGEVITY_SEARCH_LABEL = "Life Extensions/Longevity Search"
LONGEVITY_CONTEXT = Disease("Longevity and age-reversal research", "research:longevity")


@dataclass(frozen=True)
class JellyfishComparison:
    """A pathway comparison and the jellyfish paper that supplies the observation."""

    pmid: int
    text: str


@dataclass(frozen=True)
class LongevityTarget:
    """One human protein to look up in RCSB, regardless of how many studies cite it."""

    symbol: str
    accession: str
    comparison: JellyfishComparison | None = None

    @property
    def label(self) -> str:
        return f"{self.symbol} ({self.accession})"


LONGEVITY_TARGETS = (
    LongevityTarget(
        "SIRT1",
        "Q96EB6",
        JellyfishComparison(
            43166466,
            "Histone deacetylase inhibition triggered life cycle reversal alongside chromatin remodeling. "
            "The study did not establish a specific role for SIRT1.",
        ),
    ),
    LongevityTarget(
        "MTOR",
        "P42345",
        JellyfishComparison(
            43166466,
            "Suppression of PI3K-AKT signaling during reverse development connects to the nutrient-sensing "
            "pathway upstream of mTOR.",
        ),
    ),
    LongevityTarget(
        "PRKAA2",
        "P54646",
        JellyfishComparison(
            36037356,
            "During stress-induced reversal, redox gene expression changed across stages, including cyst formation. "
            "The link to AMPK is a comparison with metabolic stress responses.",
        ),
    ),
    LongevityTarget(
        "NAMPT",
        "P43490",
        JellyfishComparison(
            36037356,
            "Redox regulation and DNA repair during reprogramming provide a comparison with NAD⁺ metabolism. "
            "A requirement for NAMPT or NAD⁺ remains unproven.",
        ),
    ),
    LongevityTarget(
        "FOXO3",
        "O43524",
        JellyfishComparison(
            43166466,
            "FoxO transcription factors became active during reverse development as RAS/PI3K-AKT signaling declined.",
        ),
    ),
    LongevityTarget(
        "TERT",
        "O14746",
        JellyfishComparison(
            36037356,
            "The jellyfish species differed in POT1, a protein that protects chromosome ends and helps "
            "regulate telomere maintenance.",
        ),
    ),
    LongevityTarget("SIRT6", "Q8N6T7"),
    LongevityTarget("KL", "Q9UEF7"),
    LongevityTarget("IGF1R", "P08069"),
    LongevityTarget("APOE", "P02649"),
    LongevityTarget("CDKN2A", "P42771"),
    LongevityTarget("POU5F1", "Q01860"),
    LongevityTarget("SOX2", "P48431"),
    LongevityTarget("KLF4", "O43474"),
    LongevityTarget("MYC", "P01106"),
    LongevityTarget("SRSF1", "Q07955"),
    LongevityTarget("CISD2", "Q8N5K1"),
    LongevityTarget("TFEB", "P19484"),
    LongevityTarget("FGF21", "Q9NSA1"),
)
LONGEVITY_PANEL = tuple((target.symbol, target.accession) for target in LONGEVITY_TARGETS)
LONGEVITY_ACCESSIONS = tuple(accession for _, accession in LONGEVITY_PANEL)
LONGEVITY_ROWS_PER_TARGET = 6
LONGEVITY_MIN_POLYMER_LENGTH = 60
LONGEVITY_SCOPE_NOTE = (
    "Some studies examine related proteins or pathways in other species. "
    "These structures do not demonstrate human age reversal or lifespan extension."
)


def longevity_study_groups(targets: Mapping[str, LongevityTarget]) -> dict[str, list[LongevityStudy]]:
    """Group each paper once under the matching human targets or its model organism."""
    if not targets:
        return {}
    labels = {target.symbol: target.label for target in targets.values()}
    groups: dict[str, list[LongevityStudy]] = {}
    for study in LONGEVITY_STUDIES:
        if study.symbols:
            heading = ", ".join(labels[symbol] for symbol in study.symbols if symbol in labels)
            if not heading:
                continue
        else:
            heading = "Turritopsis dohrnii (immortal jellyfish)"
        groups.setdefault(heading, []).append(study)
    return groups


def longevity_study_sections(
    targets: Mapping[str, LongevityTarget],
) -> Iterator[tuple[str, list[LongevityStudy], JellyfishComparison | None]]:
    """Keep comparisons alongside the matched target and cite the shared papers once."""
    comparisons = {target.label: target.comparison for target in targets.values() if target.comparison}
    for heading, studies in longevity_study_groups(targets).items():
        yield heading, studies, comparisons.get(heading)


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


@dataclass(frozen=True)
class LongevitySearch:
    """One selectable row per entity, with all matching targets retained for attribution."""

    rows: list[StructureOption]
    targets: dict[str, LongevityTarget]
    summary: str
    warnings: tuple[str, ...]


def _experimental_record(record: dict) -> bool:
    if not isinstance(record, dict) or not isinstance(record.get("struct", {}), dict):
        return False
    info = record.get("rcsb_entry_info")
    if not isinstance(info, dict):
        return False
    return str(info.get("structure_determination_methodology")).strip().lower() == "experimental"


def _entity_id(hit: object) -> str | None:
    """Require a polymer entity. A missing entity must never turn into a guessed chain A."""
    identifier = hit.get("identifier") if isinstance(hit, dict) else None
    if not isinstance(identifier, str) or not identifier.isascii():
        return None
    entry, _, entity = identifier.strip().rpartition("_")
    pdb = public_entry_id(entry)
    if not pdb or not entity.isdecimal() or entity.startswith("0"):
        return None
    return f"{pdb}_{entity}"


def search_longevity_panel(
    *,
    post: PostJson,
    get: GetJson,
    records: dict[str, dict] | None = None,
    progress: Callable[[int, int, str], None] | None = None,
) -> LongevitySearch:
    """Keep partial results visible without treating a failed lookup as a negative finding."""
    matches: dict[str, list[LongevityTarget]] = {}
    missing: list[str] = []
    warnings: list[str] = []
    results = []
    for index, target in enumerate(LONGEVITY_TARGETS):
        if progress:
            progress(index, len(LONGEVITY_TARGETS), target.symbol)
        try:
            response = post(RCSB_SEARCH_URL, _longevity_query(target.accession))
            hits = response.get("result_set") if isinstance(response, dict) else None
            if not isinstance(hits, list):
                raise ValueError("invalid RCSB result set")
        except (OSError, ValueError, HTTPException) as exc:
            warnings.append(f"{target.symbol} lookup failed: {exc}")
            continue
        if not hits:
            missing.append(target.symbol)
            continue
        entities = [_entity_id(hit) for hit in hits[:LONGEVITY_ROWS_PER_TARGET]]
        if None in entities:
            warnings.append(f"{target.symbol} returned invalid polymer entity identifiers.")
        rows = []
        for identifier in dict.fromkeys(entities):
            if identifier is None:
                continue
            if identifier not in matches:
                rows.append({"identifier": identifier})
            matches.setdefault(identifier, []).append(target)
        if rows:
            results.append((target.accession, "protein", {"result_set": rows}))

    if progress:
        progress(len(LONGEVITY_TARGETS), len(LONGEVITY_TARGETS), "Checking experimental records")

    def experimental_entry(url: str) -> dict:
        record = get(url)
        return record if _experimental_record(record) else {}

    cache = {key: record for key, record in (records or {}).items() if _experimental_record(record)}
    options = rcsb_options_from_results(
        results,
        get=experimental_entry,
        records=cache,
        row_limit=LONGEVITY_ROWS_PER_TARGET,
        include_companions=False,
    )
    if records is not None:
        records.update(cache)
    verified = [row for row in options if row.entry_id in cache]
    matched: set[str] = set()
    shared: list[str] = []
    skipped: dict[str, list[str]] = {}
    for identifier, targets in matches.items():
        entry, _, entity = identifier.rpartition("_")
        if entry not in cache:
            skipped.setdefault(entry, []).extend(t.symbol for t in targets)
            continue
        matched.update(t.accession for t in targets)
        if len(targets) > 1:
            shared.append(f"{entry} entity {entity} matches {', '.join(t.symbol for t in targets)}.")
    if skipped:
        details = ", ".join(f"{entry} ({', '.join(dict.fromkeys(names))})" for entry, names in skipped.items())
        warnings.append(f"Skipped entries without verified experimental metadata: {details}.")
    if warnings and not verified:
        raise ValueError(" ".join(dict.fromkeys(warnings)))
    noun = "entity" if len(verified) == 1 else "entities"
    summary = (
        f"RCSB PDB returned {len(verified)} experimental {noun} "
        f"for {len(matched)} of {len(LONGEVITY_TARGETS)} human targets."
    )
    if missing:
        summary += f" No matches for {', '.join(missing)}."
    if shared:
        summary += " " + " ".join(shared)
    return LongevitySearch(
        verified,
        {t.accession: t for t in LONGEVITY_TARGETS if t.accession in matched},
        summary,
        tuple(warnings),
    )


def search_longevity_structures(
    *,
    post: PostJson,
    get: GetJson,
    records: dict[str, dict] | None = None,
) -> list[StructureOption]:
    """List structures for callers that require a complete lookup."""
    result = search_longevity_panel(post=post, get=get, records=records)
    if result.warnings:
        raise ValueError(" ".join(result.warnings))
    return result.rows
