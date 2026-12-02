"""Screens removed from new runs after the no-useful-signal review."""

from collections.abc import Iterable

RETIRED_NO_SIGNAL = "retired_no_signal"
RETIRED_METHOD_IDS = frozenset({
    "ablang2", "tnp_profile", "aggrescan", "instability", "metfrag", "boltz_affinity", "openmm",
})


def require_active(methods: Iterable[str]) -> None:
    """Refuse a stale explicit request before probing or invoking a provider."""
    retired = RETIRED_METHOD_IDS.intersection(methods)
    if retired:
        names = ", ".join(sorted(retired))
        raise ValueError(f"Retired screening methods (no useful signal): {names}. See Screening No Signal.")
