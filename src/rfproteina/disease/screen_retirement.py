"""Screens removed from new runs after the no-useful-signal review."""

from collections.abc import Iterable

RETIRED_NO_SIGNAL = "retired_no_signal"
RETIRED_METHOD_IDS = frozenset({
    "ablang2", "aggrescan", "aggrescan3d", "anarcii", "antibody_chemistry", "bindingdb_fingerprint",
    "bindingdb_forest", "boltz_affinity", "canagliflozin_pbpk", "cellprofiler", "deepsp", "deepviscosity",
    "flps", "gtopdb", "hpa", "instability", "ligand_dili", "metfrag", "ocular_toxicity_qsar", "openantigens",
    "openmm", "p2rank", "peptide_rbc_evidence", "pksim", "pmx", "prodigy_affinity", "prolif", "propka",
    "psea", "sequence_diversity", "string_network", "tnp_profile", "vina_pose",
})

# The original receipt location is part of the saved format. These IDs must
# remain readable without restoring them to any dispatch or installation map.
RETIRED_PREPARED = frozenset({
    "bindingdb_fingerprint", "bindingdb_forest", "canagliflozin_pbpk", "cellprofiler", "flps", "gtopdb",
    "ocular_toxicity_qsar", "openantigens", "p2rank", "pksim", "pmx", "propka",
})
RETIRED_STRUCTURAL = frozenset({"psea", "sequence_diversity"})


def require_active(methods: Iterable[str]) -> None:
    """Refuse a stale explicit request before probing or invoking a provider."""
    retired = RETIRED_METHOD_IDS.intersection(methods)
    if retired:
        names = ", ".join(sorted(retired))
        raise ValueError(f"Retired screening methods (no useful signal): {names}. See Screening No Signal.")
