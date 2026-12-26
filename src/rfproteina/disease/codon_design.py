"""Deterministic host-aware reverse translation for proposed expression inserts.

The pinned profiles count coding triplets, not expression yields.  Codon usage
is one design signal; a laboratory or synthesis vendor must still review the
chosen host, vector, assembly junctions, and manufacturability.  No network
request is made when this module runs.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import asdict, dataclass
from hashlib import sha256
from itertools import product

METHOD = "codon_usage_beam_v2"
FALLBACK_METHOD = "codon_usage_feasibility_fallback_v2"
GENETIC_CODE = 1  # NCBI standard nuclear code
BEAM_WIDTH = 32
EXACT_STATE_LIMIT = 100_000
_CODONS = tuple("".join(bases) for bases in product("ACGT", repeat=3))
_STANDARD = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_TRANSLATION = dict(zip(("".join(bases) for bases in product("TCAG", repeat=3)), _STANDARD, strict=True))
_SYNONYMS = {
    residue: tuple(codon for codon in _CODONS if _TRANSLATION[codon] == residue)
    for residue in "ACDEFGHIKLMNPQRSTVWY*"
}
_CANONICAL = frozenset(_SYNONYMS) - {"*"}


@dataclass(frozen=True)
class CodonProfile:
    host: str
    organism: str
    cds_count: int
    codon_count: int
    source: str
    counts: tuple[int, ...]

    @property
    def frequencies(self) -> dict[str, int]:
        return dict(zip(_CODONS, self.counts, strict=True))

    @property
    def sha256(self) -> str:
        """Digest the 64 pinned counts in documented lexicographic codon order."""
        return sha256(",".join(map(str, self.counts)).encode("ascii")).hexdigest()


def _counts(values: str) -> tuple[int, ...]:
    counts = tuple(int(value) for value in values.split())
    if len(counts) != 64 or any(value <= 0 for value in counts):
        raise ValueError("A pinned codon profile is incomplete.")
    return counts


# Counts are in lexicographic DNA codon order (AAA, AAC, ... TTT).  The E. coli
# K12 table is Kazusa data reformatted by OpenWetWare; its 5,054 CDS make a
# better reference than the current Kazusa species=83333 page with only 14 CDS.
# Yeast and Chinese hamster are direct Kazusa tables.  The hamster species
# table is a proxy for CHO, not a measurement of any particular cell line.
PROFILES = {
    "ecoli": CodonProfile(
        "ecoli", "Escherichia coli K12", 5054, 1603901,
        "https://openwetware.org/wiki/Escherichia_coli/Codon_usage",
        _counts("""
        53920 34752 16370 28256 11267 37495 23056 14303 3291 25716 1949 13976 6866 40097 44539 48766
        24787 15595 46256 20686 13664 8861 37316 11291 5668 35311 8631 33711 6182 17715 84714 17707
        63484 30559 28529 51670 32529 40914 53984 24609 12696 47212 17628 39862 17443 24406 42097 29487
        3244 19675 365 26180 11438 13783 14305 13633 1448 10330 24553 8306 22279 26609 22000 35930
        """),
    ),
    "yeast": CodonProfile(
        "yeast", "Saccharomyces cerevisiae", 14411, 6534504,
        "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=4932",
        _counts("""
        273618 162199 201361 233124 116084 83207 52045 132522 139081 63726 60289 92466 116254 112176 136805 196893
        178251 50785 79121 89007 119641 44309 34597 88263 19562 16993 11351 41791 87619 35545 68494 80076
        297944 132048 125717 245641 105910 82357 40358 138358 71216 63903 39359 156109 76927 76947 70337 144243
        6913 96596 3312 122728 122028 92923 55951 153557 4447 31095 67789 52903 170884 120510 177573 170666
        """),
    ),
    "cho": CodonProfile(
        "cho", "Cricetulus griseus (CHO species proxy)", 331, 153527,
        "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=10029",
        _counts("""
        3782 3248 5895 2671 2418 3118 685 2172 1557 2521 1570 1756 1053 3808 3538 2673
        1587 1980 5122 1563 2388 2608 657 2563 1102 1429 1558 863 1174 2818 5955 2023
        4355 4310 6311 3781 2497 3973 765 3432 2425 3268 2063 1968 1202 2408 4628 1780
        93 2519 84 2017 1577 2529 529 2450 177 1589 2012 1397 978 3381 2169 3005
        """),
    ),
}
for _profile in PROFILES.values():
    if sum(_profile.counts) != _profile.codon_count:
        raise ValueError(f"Pinned {_profile.host} codon counts do not match the source total.")

_HOST_ALIASES = {
    "e. coli": "ecoli", "e coli": "ecoli", "e_coli": "ecoli", "escherichia coli": "ecoli",
    "s. cerevisiae": "yeast", "s cerevisiae": "yeast", "saccharomyces cerevisiae": "yeast",
    "chinese hamster ovary": "cho", "cricetulus griseus": "cho",
}


class DesignConstraintError(ValueError):
    """No synonymous coding sequence satisfies the requested constraints."""


class DesignSearchLimitError(ValueError):
    """Feasibility search reached its state budget without proving unsatisfiability."""


@dataclass(frozen=True)
class CodingDesign:
    protein: str
    dna: str
    host: str
    organism: str
    method: str
    genetic_code: int
    profile_source: str
    profile_cds: int
    profile_codons: int
    profile_sha256: str
    stop_codon: str
    gc_fraction: float
    warnings: tuple[str, ...]

    def as_record(self) -> dict[str, object]:
        result = asdict(self)
        result["warnings"] = list(self.warnings)
        return result


def translate_dna(dna: str) -> str:
    """Translate a complete standard-code CDS, preserving a terminal ``*``."""
    if not isinstance(dna, str) or not dna or len(dna) % 3 or set(dna.upper()) - set("ACGT"):
        raise ValueError("DNA must contain complete A/C/G/T triplets.")
    return "".join(_TRANSLATION[dna[index : index + 3].upper()] for index in range(0, len(dna), 3))


def _site_patterns(forbidden_sites: Mapping[str, str] | None) -> tuple[str, ...]:
    if forbidden_sites is None:
        return ()
    if not isinstance(forbidden_sites, Mapping):
        raise TypeError("Forbidden sites must be a mapping of names to literal DNA sequences.")
    sites = []
    for name, raw in forbidden_sites.items():
        if not isinstance(name, str) or not name.strip() or not isinstance(raw, str):
            raise ValueError("Forbidden sites need a name and a literal DNA sequence.")
        site = "".join(raw.split()).upper()
        if not site or set(site) - set("ACGT"):
            raise ValueError(f"Forbidden site {name!r} is not literal DNA.")
        sites.append(site)
        sites.append(site.translate(str.maketrans("ACGT", "TGCA"))[::-1])
    return tuple(sorted(set(sites)))


def _new_homopolymer(dna: str) -> int:
    """Longest run near the new codon, including runs ending inside it."""
    tail = dna[-11:]
    best = run = 0
    previous = ""
    for base in tail:
        run = run + 1 if base == previous else 1
        best = max(best, run)
        previous = base
    return best


def _extend(
    score: float,
    prefix: str,
    codon: str,
    residue: str,
    patterns: tuple[str, ...],
    longest_site: int,
    frequencies: dict[str, int],
    best: dict[str, int],
) -> tuple[float, str] | None:
    dna = prefix + codon
    if patterns and any(site in dna[-(longest_site + 2) :] for site in patterns):
        return None
    run = _new_homopolymer(dna)
    if run > 8:
        return None
    local = dna[-50:]
    gc = (local.count("G") + local.count("C")) / len(local)
    gc_penalty = 8.0 * max(0.30 - gc, 0.0, gc - 0.70) if len(local) == 50 else 0.0
    run_penalty = 0.3 * max(run - 5, 0)
    return score + math.log(frequencies[codon] / best[residue]) - gc_penalty - run_penalty, dna


def _exact_feasible(
    sequence: str,
    options: dict[str, list[str]],
    frequencies: dict[str, int],
    best: dict[str, int],
    patterns: tuple[str, ...],
    longest_site: int,
) -> str:
    """Find a feasible CDS by retaining every distinct constraint-relevant suffix.

    Sites and the base-run limit depend only on recent bases. Two prefixes with
    the same suffix can therefore share one state without losing feasibility.
    If the bounded state set grows too large, report an unproven search limit.
    """
    history = max(longest_site - 1, 8)
    states: dict[str, tuple[float, str]] = {"": (0.0, "")}
    for residue in sequence + "*":
        next_states: dict[str, tuple[float, str]] = {}
        for score, prefix in sorted(states.values(), key=lambda item: (-item[0], item[1])):
            for codon in options[residue]:
                candidate = _extend(score, prefix, codon, residue, patterns, longest_site, frequencies, best)
                if candidate is None:
                    continue
                suffix = candidate[1][-history:]
                current = next_states.get(suffix)
                if current is None or (-candidate[0], candidate[1]) < (-current[0], current[1]):
                    next_states[suffix] = candidate
                if len(next_states) > EXACT_STATE_LIMIT:
                    raise DesignSearchLimitError(
                        "Feasibility search reached its state limit; a valid coding sequence may still exist."
                    )
        if not next_states:
            raise DesignConstraintError("No coding sequence satisfies the forbidden sites and base-run limit.")
        states = next_states
    return min(states.values(), key=lambda item: (-item[0], item[1]))[1]


def optimize_coding_sequence(
    protein: str,
    host: str,
    *,
    forbidden_sites: Mapping[str, str] | None = None,
) -> CodingDesign:
    """Reverse translate a canonical protein with a host usage and sequence heuristic.

    The returned DNA includes one terminal stop and no cloning flanks.  A beam
    search balances synonymous codon frequency against local GC and long base
    runs; it excludes caller-named sites in either orientation.  This does not
    model mRNA structure, codon pairs, cell-line expression, or vector context.
    """
    if not isinstance(protein, str) or not isinstance(host, str):
        raise TypeError("Protein and host must be strings.")
    sequence = "".join(protein.split()).upper()
    if not sequence or set(sequence) - _CANONICAL:
        raise ValueError("A nonempty sequence of the 20 canonical amino acids is required.")
    key = _HOST_ALIASES.get(host.strip().lower(), host.strip().lower())
    if key not in PROFILES:
        raise ValueError(f"Unknown host {host!r}; choose ecoli, yeast, or cho.")
    patterns = _site_patterns(forbidden_sites)
    profile = PROFILES[key]
    frequencies = profile.frequencies
    best = {residue: max(frequencies[codon] for codon in codons) for residue, codons in _SYNONYMS.items()}
    options = {
        residue: sorted(codons, key=lambda codon: (-frequencies[codon], codon))
        for residue, codons in _SYNONYMS.items()
    }
    # Only the best few partial constructs survive each residue.  Alphabetical
    # ties make output identical across processes and Python hash seeds.
    beam: list[tuple[float, str]] = [(0.0, "")]
    longest_site = max(map(len, patterns), default=0)
    fallback = False
    for residue in sequence + "*":
        candidates = []
        for score, prefix in beam:
            for codon in options[residue]:
                candidate = _extend(score, prefix, codon, residue, patterns, longest_site, frequencies, best)
                if candidate is not None:
                    candidates.append(candidate)
        if not candidates:
            fallback = True
            break
        candidates.sort(key=lambda item: (-item[0], item[1]))
        beam = candidates[:BEAM_WIDTH]
    dna = _exact_feasible(sequence, options, frequencies, best, patterns, longest_site) if fallback else beam[0][1]
    if translate_dna(dna) != sequence + "*":
        raise AssertionError("Optimized DNA failed its translation round trip.")
    warnings = []
    if fallback:
        warnings.append("Beam pruning exhausted the search; a feasible sequence was found by suffix-state search.")
    if sequence[0] != "M":
        warnings.append(
            "Protein does not begin with methionine; an expression start must be supplied in vector context."
        )
    if key == "ecoli":
        warnings.append("The E. coli K12 profile may differ from the selected expression strain.")
    elif key == "yeast":
        warnings.append("The S. cerevisiae species profile may differ from the selected expression strain.")
    else:
        warnings.append(
            "The Chinese hamster species profile is a proxy, not a CHO cell-line-specific expression profile."
        )
    warnings.append("Codon usage is a heuristic and does not predict expression yield or vendor acceptance.")
    return CodingDesign(
        protein=sequence,
        dna=dna,
        host=key,
        organism=profile.organism,
        method=FALLBACK_METHOD if fallback else METHOD,
        genetic_code=GENETIC_CODE,
        profile_source=profile.source,
        profile_cds=profile.cds_count,
        profile_codons=profile.codon_count,
        profile_sha256=profile.sha256,
        stop_codon=dna[-3:],
        gc_fraction=round((dna.count("G") + dna.count("C")) / len(dna), 4),
        warnings=tuple(warnings),
    )
