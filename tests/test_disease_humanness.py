"""OASis still reports identity, while the retired AbLang-2 route is blocked."""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path

import pytest
import yaml

from rfproteina.disease import humanness
from rfproteina.disease.humanness import (
    ABLANG2_METHOD,
    OASIS_SUBJECT_THRESHOLD_PERCENT,
    HumannessUnavailableError,
    ablang2_naturalness,
    humanness_options,
    humanness_report,
    oasis_identity,
    peptide_windows,
)
from rfproteina.disease.screen_retirement import RETIRED_NO_SIGNAL


class _FakeDb:
    """Stands in for the packaged OASis peptide set."""

    def __init__(self, peptides: set[str]) -> None:
        self.peptides = peptides

    def contains(self, peptide: str) -> bool:
        return peptide in self.peptides


def test_windows_are_nine_long_and_drop_non_standard_residues() -> None:
    assert peptide_windows("ACDEFGHIK") == ["ACDEFGHIK"]
    assert peptide_windows("ACDEFGHI") == []
    assert peptide_windows("XCDEFGHIKL") == ["CDEFGHIKL"]


def test_the_identity_is_matched_over_scored_and_carries_its_threshold(monkeypatch) -> None:
    sequence = "ACDEFGHIKLM"  # three 9-mers
    windows = peptide_windows(sequence)
    monkeypatch.setattr(humanness, "_oasis_db", lambda: _FakeDb({windows[0], windows[2]}))
    record = oasis_identity({"H": sequence})
    chain = record["chains"][0]
    assert chain["peptides_scored"] == 3
    assert chain["peptides_matched"] == 2
    assert chain["identity"] == pytest.approx(2 / 3, abs=1e-5)
    assert record["subject_threshold_percent"] == OASIS_SUBJECT_THRESHOLD_PERCENT
    assert record["pass_cut"] is None


def test_a_domain_with_nothing_to_score_is_blocked_not_scored_zero(monkeypatch) -> None:
    monkeypatch.setattr(humanness, "_oasis_db", lambda: _FakeDb(set()))
    chain = oasis_identity({"H": "ACDEF"})["chains"][0]
    assert chain["identity"] is None
    assert chain["blocker"] == "no_scorable_peptides"


def test_an_identity_of_zero_is_reported_when_peptides_were_actually_looked_up(monkeypatch) -> None:
    monkeypatch.setattr(humanness, "_oasis_db", lambda: _FakeDb(set()))
    chain = oasis_identity({"H": "ACDEFGHIK"})["chains"][0]
    assert chain["identity"] == 0.0
    assert chain["peptides_scored"] == 1


@pytest.mark.parametrize("light", ["DIQ", ""])
def test_direct_ablang2_request_is_refused_without_probing_a_model(monkeypatch, light) -> None:
    def unexpected_probe(_name):
        pytest.fail("A retired model must not even be probed.")

    monkeypatch.setattr(humanness, "find_spec", unexpected_probe)
    assert humanness.ablang2_available() == (False, RETIRED_NO_SIGNAL)
    with pytest.raises(HumannessUnavailableError, match=RETIRED_NO_SIGNAL):
        ablang2_naturalness([("design", "EVQ", light)])


def test_paired_report_does_not_call_ablang2_and_still_reports_oasis(monkeypatch) -> None:
    def unexpected_scoring(*_args, **_kwargs):
        pytest.fail("A report must not invoke the retired screen.")

    monkeypatch.setattr(humanness, "ablang2_naturalness", unexpected_scoring)
    monkeypatch.setattr(humanness, "_oasis_db", lambda: _FakeDb({"ACDEFGHIK"}))
    report = humanness_report(
        {"H": "ACDEFGHIK"},
        pairs=[("design", "EVQ", "DIQ")],
    )
    assert report["humanness"]["chains"][0]["identity"] == 1.0
    assert report["humanness"]["pass_cut"] is None
    assert report["antibody_likeness"] == {"blocker": RETIRED_NO_SIGNAL, "method": ABLANG2_METHOD}


def test_no_pairs_is_an_error_rather_than_an_empty_record() -> None:
    with pytest.raises(ValueError, match="no_pairs"):
        ablang2_naturalness([])


def test_a_missing_backend_blocks_its_own_section_and_does_not_fall_back(monkeypatch) -> None:
    def _raise() -> None:
        raise HumannessUnavailableError("promb_import_failed:test")

    monkeypatch.setattr(humanness, "_oasis_db", _raise)
    record = humanness_report({"H": "ACDEFGHIK"})
    assert record["humanness"]["blocker"] == "promb_import_failed:test"
    assert record["antibody_likeness"]["blocker"] == "no_paired_chains_supplied"
    assert record["antibody_likeness"]["method"] == ABLANG2_METHOD


def test_every_option_states_a_licence_and_how_it_was_verified() -> None:
    options = humanness_options()
    assert options
    for option in options:
        assert option.licence.strip()
        assert option.licence_verified.strip()
    igfold = [option for option in options if option.name == "IgFold"]
    assert igfold and igfold[0].installed_here is False
    assert "academic" in igfold[0].licence
    assert "noncommercial use, including at commercial entities" in igfold[0].licence
    assert "noncommercial" in igfold[0].weights
    retired = next(option for option in options if option.name.startswith("AbLang-2"))
    assert retired.licence == "BSD-3-Clause"
    assert retired.installed_here is False
    assert "Retired" in retired.note


def test_igfold_licence_metadata_matches_the_review_config() -> None:
    option = next(option for option in humanness_options() if option.name == "IgFold")
    config_path = (
        Path(__file__).resolve().parents[1] / "configs/metrics/antibody_developability/antibody_developability.yaml"
    )
    options = yaml.safe_load(config_path.read_text(encoding="utf-8"))["humanness"]["options"]
    assert next(item for item in options if item["name"] == "IgFold") == asdict(option)
