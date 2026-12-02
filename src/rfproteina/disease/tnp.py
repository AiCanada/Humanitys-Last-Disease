"""Compatibility metadata and abstention records for the retired TNP screen."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import NoReturn

from rfproteina.disease.corpus_provenance import declare
from rfproteina.disease.tnp_worker import RETIRED, ProfileError

METHOD_ID = "tnp_profile"
METHOD = "therapeutic_nanobody_profiler_0.1.0"
MANIFEST = "tnp_domains.json"


def provenance() -> dict:
    return {
        **declare(METHOD, against="clinical_vhh_descriptor_distribution"),
        "caveat": (
            "The 36 calibration domains also occurred in the 108-domain Fc-fusion assay panel. "
            "The flags describe computed VHH properties. The release and the published reference table "
            "gave different positive-charge flags on the archived caplacizumab VHH1 model."
        ),
    }


@dataclass(frozen=True)
class Domain:
    """Historical TNP nomination shape. New nominations are not parsed."""

    label_asym_id: str
    sequence_sha256: str

    @classmethod
    def parse(cls, entry: object) -> NoReturn:
        raise ProfileError(RETIRED)


def _extract(text: str, domain: Domain) -> NoReturn:
    raise ProfileError(RETIRED)


def _interpreter() -> NoReturn:
    raise ProfileError(RETIRED)


def _native(sequence: str) -> NoReturn:
    raise ProfileError(RETIRED)


def profile(text: str | None, settings: object) -> dict:
    """Decline without reading the structure or nomination."""

    return {"method": METHOD, "status": "untested", "blocker": RETIRED}


@dataclass
class RunProfiles:
    """Retain the historical batch record shape without executing any profiles."""

    settings: dict = field(default_factory=dict)
    manifest_sha256: str | None = None
    blocker: str = RETIRED
    results: list[dict] = field(default_factory=list)

    @classmethod
    def configured(cls, directory: Path) -> RunProfiles:
        return cls()

    def observe(self, example: str, text: str | None) -> None:
        self.results.append({"example_id": example, "method": METHOD, "status": "untested", "blocker": RETIRED})

    def as_record(self) -> dict:
        return {
            "method": METHOD,
            "manifest_sha256": self.manifest_sha256,
            "corpus_provenance": provenance(),
            "attempted": len(self.results),
            "profiled": 0,
            "partial": 0,
            "untested": len(self.results),
            "unmatched_manifest_ids": [],
            "blocker": RETIRED,
            "samples": self.results,
        }
