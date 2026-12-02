"""Historical potential-difference records and separate RBFE planning.

The single-structure OpenMM rescoring wrapper is retired. It reported potential
energy differences, not affinity. Its previous implementation is in
``Screening No Signal/openmm/``. Historical results can still be interpreted
without running OpenMM.

:func:`plan_rbfe` describes the inputs for a separate relative free-energy
calculation. Its return value records a plan and backend availability.
"""

from __future__ import annotations

import importlib.util
import math
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass
from importlib import import_module
from pathlib import Path

from rfproteina.disease.screen_retirement import RETIRED_NO_SIGNAL

METHOD = "mmgbsa_single_structure_v1"

#: Physical units of every energy this module reports.
ENERGY_UNITS = "kcal/mol"

#: Default implicit-solvent model name passed through to OpenMM. GBn2 (Nguyen et
#: al. 2013) is OpenMM's recommended Generalized Born model. Named here, not
#: silently chosen, so a reviewer can see and change it.
DEFAULT_IMPLICIT_SOLVENT = "GBn2"

#: Default protein force field passed through to OpenMM.
DEFAULT_FORCEFIELD = "amber14-all.xml"

#: Historical project cutoff for an externally supplied energy calculation.
#: The built-in independently prepared energies have no applicable cutoff.
FAVOURABLE_DG_BIND = -5.0

RESCORING_BARS: dict[str, dict[str, object]] = {
    "dg_bind": {
        "max": FAVOURABLE_DG_BIND,
        "source": (
            "suggested default pending calibration for an external energy calculation"
        ),
    },
}


class OpenMMUnavailableError(RuntimeError):
    """The requested OpenMM operation is unavailable."""


class OpenMMRescoringRetiredError(OpenMMUnavailableError):
    """The old single-structure wrapper cannot produce a new score."""

    blocker = RETIRED_NO_SIGNAL


@dataclass(frozen=True, slots=True)
class MMGBSAResult:
    """Three single-structure potential energies and their arithmetic difference."""

    e_complex: float
    e_receptor: float
    e_ligand: float
    dg_bind: float
    units: str
    implicit_solvent: str
    forcefield: str
    minimized: bool
    notes: tuple[str, ...]
    preparation: str | None = None

    def as_record(self) -> dict[str, object]:
        return asdict(self)


def openmm_available() -> bool:
    """Report backend availability independently of the retired wrapper."""
    return importlib.util.find_spec("openmm") is not None


_FEP_APIS = {
    "openfe": ("openfe", "Transformation"),
    "pmx": ("pmx.model", "Model"),
    "alchemlyb": ("alchemlyb.estimators", "MBAR"),
}


def _fep_importable(name: str) -> bool:
    module, symbol = _FEP_APIS[name]
    try:
        return callable(getattr(import_module(module), symbol, None))
    except (ImportError, OSError):
        return False


def fep_backends_available() -> dict[str, bool]:
    """Check the scientific Python API of each optional free-energy package."""
    return {name: _fep_importable(name) for name in _FEP_APIS}


# Energy function signature: (pdb_path, implicit_solvent, forcefield, minimize) -> energy in kcal/mol.
EnergyFn = Callable[[Path, str, str, bool], float]


def rescore_complex(
    structure: str | Path,
    receptor_chains: Sequence[str],
    ligand_chains: Sequence[str],
    *,
    minimize: bool = True,
    implicit_solvent: str = DEFAULT_IMPLICIT_SOLVENT,
    forcefield: str = DEFAULT_FORCEFIELD,
    energy_fn: EnergyFn | None = None,
) -> MMGBSAResult:
    """Refuse the retired wrapper before inspecting any input or backend.

    The signature is retained so callers receive a retirement error even when
    supplying a custom energy function. Historical results can still be read.
    """
    raise OpenMMRescoringRetiredError(
        f"{RETIRED_NO_SIGNAL}: the OpenMM single-structure potential-difference wrapper is retired."
    )


def plan_rbfe(
    ligand_a: str,
    ligand_b: str,
    *,
    backend: str = "openfe",
) -> dict[str, object]:
    """Describe a backend's role and report whether its scientific Python API imports."""
    known = {
        "openfe": ("OpenFreeEnergy relative hybrid topology", [
            "equilibrium free-energy estimates for the complex and solvent legs",
            "combine completed estimates and report repeat uncertainty",
        ]),
        "pmx": ("pmx nonequilibrium free-energy workflow", [
            "forward and reverse work distributions for each leg",
            "estimate both leg free energies from work and compare them",
        ]),
        "alchemlyb": ("alchemlyb analysis of previously collected samples", [
            "match the recorded data to the estimator",
            "analyse reduced potentials with MBAR or BAR, or energy derivatives with thermodynamic integration",
        ]),
    }
    if backend not in known:
        raise ValueError(f"unknown FEP backend {backend!r}; expected one of {sorted(known)}")
    if not ligand_a.strip() or not ligand_b.strip() or ligand_a == ligand_b:
        raise ValueError("two distinct ligand names are required")
    description, stages = known[backend]
    analysis_commands = {"openfe": "rbfe", "pmx": "pmx-bar", "alchemlyb": "ti"}
    return {
        "method": "rbfe_scaffold_v1",
        "status": "scaffold_only",
        "edge": {"ligand_a": ligand_a, "ligand_b": ligand_b},
        "backend": backend,
        "backend_plan": description,
        "backend_importable": _fep_importable(backend),
        "stages": stages,
        "completed_analysis_command": f"scripts/screen_pose_safety.py {analysis_commands[backend]}",
        "note": "This entry point describes the backend. Its analysis command reads completed simulation data.",
    }


def verdicts(result: MMGBSAResult) -> dict[str, dict[str, object]]:
    """Withhold a verdict for independently prepared subsystem energies."""
    record = result.as_record()
    out: dict[str, dict[str, object]] = {}
    for name, rule in RESCORING_BARS.items():
        value = record.get(name)
        minimum = rule.get("min")
        maximum = rule.get("max")
        independent = result.preparation == "independent_subsystems" or (
            result.preparation is None and any("NOT REPRODUCIBLE" in note for note in result.notes)
        )
        if value is None or not math.isfinite(value) or independent:
            state = "untested"
        else:
            low_ok = minimum is None or value >= minimum
            high_ok = maximum is None or value <= maximum
            state = "clear" if (low_ok and high_ok) else "hit"
        out[name] = {
            "value": value,
            "state": state,
            "min": minimum,
            "max": maximum,
            "threshold_source": rule["source"],
        }
        if independent:
            out[name].update(
                min=None, max=None, threshold_source=None, blocker="independently_prepared_subsystems"
            )
    return out
