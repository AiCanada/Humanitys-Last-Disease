"""Directional ipSAE scoring.

RECOVERED SHIM -- THIS IS NOT THE ORIGINAL SOURCE.

The original `esmfold2_score.py` was lost from disk on or before 2026-12-11. It
was never tracked by git (`git log --all -- src/rfproteina/disease/esmfold2_score.py`
returns nothing), so no commit, branch or reconcile can restore it. What survived
was its compiled bytecode, whose magic number matches this environment's Python
3.12.10 exactly. That bytecode is the authority for every number this module
produces, and this file only re-exports it. Nothing here was retyped or inferred,
because a re-derived ipSAE would silently sit on a different scale than the one
the recorded verdicts were measured on.

WHY THE BYTECODE IS KEPT SOMEWHERE ELSE. Creating this .py made Python treat
`__pycache__/esmfold2_score.cpython-312.pyc` as a stale cache of *this* file and
overwrite it -- which would have destroyed the only surviving copy. So the
original was first copied to

    disease_runs/openai_esmfold2_560/_recovered_bytecode/esmfold2_score.cpython-312.pyc

and that copy, not the one in `__pycache__`, is what loads below. Do not delete
that directory. It is currently the only copy of this module in existence, and it
sits under an ignored path, so it is not backed up by anything.

TO RETIRE THIS SHIM: restore the real source over this file. Everything it must
define is listed in the re-exports at the bottom.
"""

from __future__ import annotations

import importlib.util
import pathlib

_PYC = (pathlib.Path(__file__).resolve().parents[3]
        / "disease_runs" / "openai_esmfold2_560" / "_recovered_bytecode"
        / "esmfold2_score.cpython-312.pyc")

if not _PYC.is_file():
    raise ImportError(
        f"the recovered esmfold2_score bytecode is missing at {_PYC}; "
        "without it this module cannot define directional_ipsae, and a leg "
        "scored without it would report ipSAE on an undefined scale"
    )

_spec = importlib.util.spec_from_file_location("_esmfold2_score_recovered", _PYC)
if _spec is None or _spec.loader is None:
    raise ImportError(f"cannot load recovered bytecode at {_PYC}")
_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_mod)

PAE_CUTOFF_ANGSTROM = _mod.PAE_CUTOFF_ANGSTROM
_d0 = _mod._d0
directional_ipsae = _mod.directional_ipsae
ordered_pair_scores = _mod.ordered_pair_scores
pooled_directions = _mod.pooled_directions

__all__ = [
    "PAE_CUTOFF_ANGSTROM",
    "directional_ipsae",
    "ordered_pair_scores",
    "pooled_directions",
]
