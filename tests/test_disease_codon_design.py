"""Host-aware reverse translation preserves the exact proposed protein."""

from __future__ import annotations

import re

import pytest

import rfproteina.disease.codon_design as codon_design
from rfproteina.disease.codon_design import (
    PROFILES,
    DesignConstraintError,
    DesignSearchLimitError,
    optimize_coding_sequence,
    translate_dna,
)


@pytest.mark.parametrize("host", ["ecoli", "yeast", "cho"])
def test_host_profiles_round_trip_proposed_tagged_construct(host: str) -> None:
    protein = "MGSSHHHHHHSSGENLYFQGAC"
    design = optimize_coding_sequence(protein, host)
    assert design.protein == protein
    assert design.dna.startswith("ATG")
    assert len(design.dna) == 3 * (len(protein) + 1)
    assert translate_dna(design.dna) == protein + "*"
    assert design.dna[-3:] == design.stop_codon
    assert design.profile_source == PROFILES[host].source
    assert design.profile_codons == sum(PROFILES[host].counts)
    assert design.profile_sha256 == PROFILES[host].sha256
    assert re.fullmatch(r"[0-9a-f]{64}", design.profile_sha256)
    assert "profile" in " ".join(design.warnings).lower()
    assert optimize_coding_sequence(protein, host) == design


def test_host_usage_changes_synonymous_codons_without_changing_protein() -> None:
    bacterial = optimize_coding_sequence("MKKW", "e. coli")
    hamster = optimize_coding_sequence("MKKW", "cho")
    assert bacterial.dna[3:6] == "AAA"
    assert hamster.dna[3:6] == "AAG"
    assert bacterial.dna != hamster.dna
    assert translate_dna(bacterial.dna) == translate_dna(hamster.dna) == "MKKW*"
    assert "proxy" in " ".join(hamster.warnings).lower()


def test_forbidden_site_is_avoided_on_both_strands() -> None:
    design = optimize_coding_sequence("MKKK", "ecoli", forbidden_sites={"assembly": "AAA"})
    assert "AAA" not in design.dna
    assert "TTT" not in design.dna
    assert translate_dna(design.dna) == "MKKK*"
    with pytest.raises(DesignConstraintError):
        optimize_coding_sequence("M", "ecoli", forbidden_sites={"start": "CAT"})


def test_repeated_lysine_does_not_create_a_long_homopolymer() -> None:
    design = optimize_coding_sequence("M" + "K" * 20, "ecoli")
    assert "A" * 9 not in design.dna
    assert translate_dna(design.dna) == "M" + "K" * 20 + "*"


@pytest.mark.parametrize("sequence", ["", "MX", "M*", "MU", "M-N"])
def test_noncanonical_protein_is_rejected(sequence: str) -> None:
    with pytest.raises(ValueError, match="canonical"):
        optimize_coding_sequence(sequence, "ecoli")


def test_invalid_host_and_forbidden_site_are_rejected() -> None:
    with pytest.raises(ValueError, match="Unknown host"):
        optimize_coding_sequence("MA", "unrecorded")
    with pytest.raises(ValueError, match="not literal DNA"):
        optimize_coding_sequence("MA", "ecoli", forbidden_sites={"site": "GGNCC"})
    with pytest.raises(TypeError, match="mapping"):
        optimize_coding_sequence("MA", "ecoli", forbidden_sites=["GGCC"])  # type: ignore[arg-type]


def test_exact_fallback_finds_a_sequence_pruned_from_a_narrow_beam(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(codon_design, "BEAM_WIDTH", 1)
    sites = {f"stop_{index}": "AAA" + stop for index, stop in enumerate(("TAA", "TAG", "TGA"))}
    design = optimize_coding_sequence("MK", "ecoli", forbidden_sites=sites)
    assert design.dna[3:6] == "AAG"
    assert translate_dna(design.dna) == "MK*"
    assert design.method == codon_design.FALLBACK_METHOD
    assert "feasible sequence" in " ".join(design.warnings)


def test_search_budget_reports_uncertainty_not_unsatisfiability(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(codon_design, "BEAM_WIDTH", 1)
    monkeypatch.setattr(codon_design, "EXACT_STATE_LIMIT", 1)
    sites = {f"stop_{index}": "AAA" + stop for index, stop in enumerate(("TAA", "TAG", "TGA"))}
    with pytest.raises(DesignSearchLimitError, match="may still exist"):
        optimize_coding_sequence("MK", "ecoli", forbidden_sites=sites)


def test_nonmethionine_start_is_identified_for_vector_review() -> None:
    design = optimize_coding_sequence("AC", "yeast")
    assert translate_dna(design.dna) == "AC*"
    assert "methionine" in " ".join(design.warnings)
