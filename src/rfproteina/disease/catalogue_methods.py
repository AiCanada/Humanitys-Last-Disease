"""The catalogue additions supported by the post-generation screen picker."""

from collections.abc import Sequence

from rfproteina.disease import (
    catalogue_assays,
    catalogue_chemistry,
    catalogue_reference,
    local_screens,
    screen_retirement,
    tox21_interference,
)
from rfproteina.disease.cellgemma import SCREEN as _CELLGEMMA_SCREEN


class _Tox21Screen:
    """An installed reference queried by an existing ligand nomination."""

    key = tox21_interference.METHOD_ID
    label = "Tox21 measured assay interference"
    kinds = ("ligand",)
    picker_inputs = ("ligand_candidates.tsv",)
    operation = "native_result_reader"
    purpose = "Check measured firefly luciferase inhibition and fluorescence for this exact compound."
    requirement = "Install the local Tox21 interference reference and RDKit."
    missing_input = "Supply a named compound and its SMILES in ligand_candidates.tsv."
    inputs = staticmethod(tox21_interference.prepare)
    installed = staticmethod(tox21_interference.installed)
    run = staticmethod(tox21_interference.run)

_PROVIDERS = (
    *catalogue_assays.SCREENS,
    *catalogue_chemistry.SCREENS,
    *catalogue_reference.SCREENS,
    _Tox21Screen(),
    _CELLGEMMA_SCREEN,
    *local_screens.BY_KEY.values(),
)
# Old receipts still require the original labels and verification blocks.
HISTORY_BY_KEY = {screen.key: screen for screen in _PROVIDERS}
SCREENS = tuple(screen for screen in _PROVIDERS if screen.key not in screen_retirement.RETIRED_METHOD_IDS)
BY_KEY = {screen.key: screen for screen in SCREENS}

# Only these nominated catalogue receipts retain all fields needed to replay
# their candidate readings after public projection.
PROJECTED_NOMINATIONS = frozenset({
    "dssp4",
    "usalign", "tox21_interference", "msbuddy", "biogen_solubility", "tcplfit2", "pybmds", "copairs", "thunor", "pknca",
})


def validate_candidate_selection(candidate: str | None, mode: str | None, methods: Sequence[str]) -> None:
    """Only explicit catalogue methods and binder refolds accept a candidate selector."""
    from rfproteina.disease.binder_refold_summary import METHODS as REFOLD_METHODS

    if candidate is None:
        return
    if not isinstance(candidate, str) or not candidate.strip() or len(candidate) > 256:
        raise ValueError("Supply a nonempty candidate ID of at most 256 characters.")
    if mode not in (None, "explicit") or not methods or not set(methods) <= BY_KEY.keys() | set(REFOLD_METHODS):
        raise ValueError(
            "--screen-candidate requires explicit catalogue methods or binder refolds selected with --screen-method."
        )
