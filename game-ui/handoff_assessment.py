"""Candidate-specific computational evidence, separate from experimental records."""

from __future__ import annotations

import math
from collections import defaultdict
from typing import TYPE_CHECKING

from rfproteina.disease import bond_angle_calibration, bond_angle_screen, pdbcheck_screen, target_interface_attribution

if TYPE_CHECKING:
    from collections.abc import Sequence

    from wet_lab_handoff import Candidate, ReviewedRun

    from rfproteina.disease.handoff_evidence import Observation

ASSESSMENTS_FILE = "evidence/candidate_assessments.json"
REVIEW_METHOD = "saved_candidate_screen_review_v1"
# These fields come directly from the unique, digest-matched screen sample.
# A decision, seed, threshold or run aggregate does not constitute a measurement.
_SAMPLE_FIELDS = {
    "Interface": ("contact_ms", "clash_fraction"),
    "Sequence": ("gravy", "instability_index"),
    "Evaluation": ("sequence_identity", "ca_rmsd"),
}
# The sample's nested reports describe the saved model. Each producer owns its
# fields, even when several calculations are stored in the same JSON object.
_SAMPLE_REPORTS = {
    "modality_screen": (
        ("molecular_weight_source", "iupac_conventional", ("molecular_weight",)),
        ("extinction_source", "pace_1995", (
            "extinction_280_reduced", "extinction_280_cystine", "absorbance_280_reduced", "absorbance_280_cystine",
        )),
    ),
    "chemical_liability": (("pka_set", "bjellqvist_1994", ("isoelectric_point", "net_charge_ph74")),),
    "interface_quality": (("method", "biotite_sasa_kdtree_v3", (
        "dsasa_total_a2", "dsasa_binder_a2", "dsasa_target_a2", "interface_residues_binder",
        "interface_residues_target", "interface_polar_contacts", "interface_atom_contacts",
        "buried_unsatisfied_polar_atoms", "buried_unsatisfied_donors", "buried_unsatisfied_acceptors",
    )),),
}
_NON_MEASURES = {
    "args", "config", "cutoff", "decision", "generation", "id", "metadata", "pass",
    "replicate", "seed", "status", "threshold", "verdict",
}


def _numbers(record: dict, keys: tuple[str, ...]) -> dict:
    return {key: v for key in keys
            if type(v := record.get(key)) is int or (type(v) is float and math.isfinite(v))}


def _sample_report(candidate: Candidate, reading: Observation, sequence_blocked: bool) -> dict:
    """Only use a sample's own report when the design and the named chain agree."""
    record = reading.record.get("record")
    designed = candidate.identity.designed
    if (not isinstance(record, dict) or not candidate.identity.verified_roles or len(designed) != 1
            or any(v for k, v in record.items() if k == "blocker" or k.endswith("_blocker"))
            or record.get("status") not in (None, "reported") or record.get("state") not in (None, "reported")
            or any(record[k] != candidate.decoded_sha for k in ("design_text_sha256", "input_sha256") if k in record)):
        return {}
    chain = designed[0]
    if record.get("binder_chain", chain.chain) != chain.chain:
        return {}
    if reading.method == "interface_quality":
        return record if "binder_chain" in record else {}
    if sequence_blocked or not chain.sequence or chain.modality not in {"protein", "peptide"}:
        return {}
    if reading.method == "modality_screen" and (
        record.get("binder_kind") != chain.modality or type(record.get("length")) is not int
        or record["length"] != len(chain.sequence)
    ):
        return {}
    return record


def _measurements(values: dict) -> dict:
    """Keep finite observations in their source scale, excluding run settings and seeds."""
    result = {}
    for key, raw in values.items():
        if not isinstance(key, str) or "." not in key:
            continue
        parts = key.lower().split(".")
        if (not all(p and p == p.strip() for p in parts)
                or any(_NON_MEASURES.intersection(p.split("_")) for p in parts)):
            continue
        if not isinstance(raw, str) or not raw.strip():
            continue
        try:
            value = float(raw)
        except (ValueError, OverflowError):
            continue
        if math.isfinite(value):
            result[key] = raw
    return result


def assess_candidate(run: ReviewedRun, candidate: Candidate, verified: Sequence[Observation]) -> dict:
    """Summarize only matched observations. Never turn an external target into a candidate result."""
    methods = []

    def source(name: str) -> dict:
        file = run.files.get(run.folder / name)
        return {"path": name, "sha256": file.sha} if file else {}

    def add(method: str, verdict: str, values: dict, files: list[str], **metadata) -> None:
        sources = [item for name in sorted(set(files)) if (item := source(name))]
        if values and sources:
            methods.append({"method": method, "verdict": verdict, "values": values, "sources": sources, **metadata})

    if candidate.selectable:
        verified_sources = defaultdict(set)
        sequence_blocked = any(
            item.example == candidate.example and item.source == "screen.json" and not item.locator
            and item.method == "Sequence" and isinstance(item.record, dict) and item.record.get("sequence_blocker")
            for item in verified
        )
        for reading in verified:
            if reading.example != candidate.example or not isinstance(reading.record, dict):
                continue
            if reading.context.get("pdbcheck_measurement") or reading.context.get("derived_target_interface") or (
                reading.method == bond_angle_calibration.CALIBRATION_METHOD and reading.locator.endswith("/calibrated")
            ):
                verified_sources[reading.method].add(reading.source)
            elif reading.method == bond_angle_screen.METHOD_ID and reading.context.get("native_screen_receipt"):
                for sample in reading.record.get("samples", [reading.record]):
                    if (not isinstance(sample, dict) or sample.get("candidate_id") != candidate.example
                            or sample.get("status") not in {"reported", "partial"}
                            or sample.get("input_sha256") != reading.context.get("input_sha256")):
                        continue
                    values = bond_angle_screen.validate_measurement(sample)
                    if values and bond_angle_screen.measurement_status(values) == sample["status"]:
                        add(bond_angle_screen.METHOD, "descriptive", values, [reading.source],
                            reference_sha256=sample.get("reference_sha256", ""), coverage=sample["status"],
                            stage="screening")
            elif reading.source == "screen.json" and not reading.locator and candidate.screen_status == "verified":
                if any(v for k, v in reading.record.items() if k == "blocker" or k.endswith("_blocker")):
                    continue
                if reading.method in _SAMPLE_FIELDS:
                    fields = _numbers(reading.record, _SAMPLE_FIELDS[reading.method])
                    add(reading.method, "descriptive", fields, [reading.source], stage="screening")
                elif reading.method in _SAMPLE_REPORTS:
                    record = _sample_report(candidate, reading, sequence_blocked)
                    for label, method, keys in _SAMPLE_REPORTS[reading.method]:
                        if record.get(label) == method:
                            add(method, "descriptive", _numbers(record, keys), [reading.source], stage="screening",
                                screen_section=reading.method, method_field=label, input_basis="saved_design",
                                chain=candidate.identity.designed[0].chain)
        contacts = candidate.pdbcheck
        if contacts.get("status") == "reported":
            add(pdbcheck_screen.METHOD, candidate.pdbcheck_status,
                {k: contacts[k] for k in ("steric", "tight", "polar", "carbon") if k in contacts},
                list(verified_sources.get("pdbcheck", ())), unit="atom_pairs", criteria=pdbcheck_screen.PDBCHECK_BARS)
        angles = candidate.calibrated_angles
        if (angles.get("status") in {"reported", "partial"} and angles.get("measured_angle_count")
                and candidate.reference_matches):
            add(bond_angle_calibration.CALIBRATION_METHOD, candidate.calibrated_bond_angle_status,
                {k: angles[k] for k in ("measured_angle_count", "angle_count", "outlier_count",
                                        "unmeasurable_count", "rms_z", "max_absolute_z")},
                list(verified_sources.get(bond_angle_calibration.CALIBRATION_METHOD, ())),
                coverage=angles["status"], reference_sha256=angles["reference_sha256"],
                reference_version=angles["reference_version"], criteria=bond_angle_calibration.CALIBRATION_BARS)
        interface = candidate.target_interface
        if interface.get("status") == "reported":
            add(target_interface_attribution.METHOD, interface["qualification_status"], interface["heavy_atom_pairs"],
                list(verified_sources.get(target_interface_attribution.METHOD_ID, ())), unit="atom_pairs",
                distance_angstrom=target_interface_attribution.CONTACT_DISTANCE_ANGSTROM,
                intended_accession=interface["intended_accession"])
        for refold in candidate.refolds:
            if refold["verdict"] in {"pass", "fail"}:
                add(refold["method"], refold["verdict"], refold["metrics"], ["screen.json"],
                    stage="refolding", criteria=refold["criteria"])
        for table in candidate.metrics:
            if table["status"] != "verified" or table["blocker"]:
                continue
            groups = defaultdict(dict)
            for key, value in _measurements(table["values"]).items():
                groups[key.split(".", 1)[0]][key] = value
            for provider, values in sorted(groups.items()):
                add(provider, "descriptive", values, [table["source"]], stage=table["stage"])

    return {
        "candidate_id": candidate.id, "run_id": run.id, "example_id": candidate.example,
        "target": run.target, "entry_id": run.entry, "target_chain": run.chain,
        "decoded_design_sha256": candidate.decoded_sha,
        "review_method": REVIEW_METHOD, "scope": "computational",
        "review_status": "reviewed" if methods else "untested",
        "verdict": candidate.computational_verdict if methods else "untested",
        "measurements": methods, "blockers": candidate.computational_blockers,
        "public_target_reference": candidate.public_reference or None,
        "experimental_record_scope": candidate.experimental["scope"],
        "experimental_record_status": candidate.experimental["status"],
        "experimental_review_status": candidate.experiment_review.status,
        "scientific_qualification": candidate.scientific_qualification_status,
    }
