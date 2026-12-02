"""The retired wrapper is blocked without affecting historical reads or RBFE planning."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from rfproteina.disease import rescoring
from rfproteina.disease.screen_retirement import RETIRED_NO_SIGNAL


@pytest.mark.parametrize("custom_energy", [False, True])
def test_single_structure_rescoring_is_refused_before_io_or_backend_probe(monkeypatch, custom_energy):
    class UnreadablePath:
        def __fspath__(self):
            pytest.fail("A retired wrapper must not attempt to read its input.")

    def unexpected_backend(*_args, **_kwargs):
        pytest.fail("A retired wrapper must not inspect or invoke a backend.")

    monkeypatch.setattr(rescoring, "openmm_available", unexpected_backend)
    with pytest.raises(rescoring.OpenMMRescoringRetiredError, match=RETIRED_NO_SIGNAL) as error:
        rescoring.rescore_complex(
            UnreadablePath(), ["A"], ["B"], energy_fn=unexpected_backend if custom_energy else None
        )
    assert isinstance(error.value, rescoring.OpenMMUnavailableError)
    assert error.value.blocker == RETIRED_NO_SIGNAL


def test_verdicts_dg_bind_bar():
    result = rescoring.MMGBSAResult(
        e_complex=-100,
        e_receptor=-60,
        e_ligand=-30,
        dg_bind=-10.0,
        units="kcal/mol",
        implicit_solvent="GBn2",
        forcefield="amber14-all.xml",
        minimized=True,
        notes=(),
    )
    v = rescoring.verdicts(result)
    # dg_bind -10 <= -5 favourable bar => clear (not a liability)
    assert v["dg_bind"]["state"] == "clear"
    assert "pending calibration" in v["dg_bind"]["threshold_source"]


def test_verdicts_dg_bind_weak_is_hit():
    result = rescoring.MMGBSAResult(
        e_complex=-100,
        e_receptor=-60,
        e_ligand=-40,
        dg_bind=0.0,
        units="kcal/mol",
        implicit_solvent="GBn2",
        forcefield="amber14-all.xml",
        minimized=True,
        notes=(),
    )
    # 0.0 is not <= -5 favourable bar => flagged as not favourable enough
    assert rescoring.verdicts(result)["dg_bind"]["state"] == "hit"


def test_plan_rbfe_is_scaffold_only(monkeypatch):
    checks = []

    def backend_importable(name):
        checks.append(name)
        return True

    monkeypatch.setattr(rescoring, "_fep_importable", backend_importable)
    plan = rescoring.plan_rbfe("ligA", "ligB", backend="openfe")
    assert plan["status"] == "scaffold_only"
    assert plan["backend"] == "openfe"
    assert plan["backend_importable"] is True
    assert checks == ["openfe"]
    assert plan["edge"] == {"ligand_a": "ligA", "ligand_b": "ligB"}


def test_plan_rbfe_rejects_unknown_backend():
    with pytest.raises(ValueError, match="unknown FEP backend"):
        rescoring.plan_rbfe("a", "b", backend="rosetta")


def test_fep_backends_available_reports_three(monkeypatch):
    modules = []

    def fake_import(name):
        modules.append(name)
        if name == "openfe":
            return SimpleNamespace(Transformation=lambda: None)
        if name == "alchemlyb.estimators":
            return SimpleNamespace(MBAR=lambda: None)
        raise ImportError(name)

    monkeypatch.setattr(rescoring, "import_module", fake_import)
    assert rescoring.fep_backends_available() == {"openfe": True, "pmx": False, "alchemlyb": True}
    assert modules == ["openfe", "pmx.model", "alchemlyb.estimators"]


@pytest.mark.parametrize(
    ("preparation", "notes"),
    [
        ("independent_subsystems", ()),
        (None, ("NOT REPRODUCIBLE: separate preparation",)),
    ],
)
def test_historical_independent_energies_keep_the_value_without_an_affinity_verdict(preparation, notes):
    result = rescoring.MMGBSAResult(
        e_complex=-100,
        e_receptor=-60,
        e_ligand=-30,
        dg_bind=-10.0,
        units="kcal/mol",
        implicit_solvent="GBn2",
        forcefield="amber14-all.xml",
        minimized=False,
        preparation=preparation,
        notes=notes,
    )

    saved = result.as_record()
    assert saved["dg_bind"] == pytest.approx(saved["e_complex"] - saved["e_receptor"] - saved["e_ligand"])
    assert rescoring.verdicts(result)["dg_bind"] == {
        "value": -10.0,
        "state": "untested",
        "min": None,
        "max": None,
        "threshold_source": None,
        "blocker": "independently_prepared_subsystems",
    }
