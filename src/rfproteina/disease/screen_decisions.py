"""Interpret one method's receipt at a time. Execution status and the run verdict are independent."""

from __future__ import annotations

import hashlib
import json
import math
import re
from collections import Counter
from collections.abc import Mapping

from rfproteina.disease import binder_refold_summary, local_screen_readings, local_screens

_NEEDS = "Needs criteria"
_DESCRIPTIVE_LOCAL = {
    "carcpnu": "No published decision threshold for the five-seed average",
}
_INCOMPLETE = "Incomplete or inconsistent measurement"
# Verified v2 deployment bundle, including the canonical checkpoint and tokenizer.
_AIKI_SOL_ASSETS = "f67fde5a676ee845cb74dd77de3bad8791906bf113e9c9766ca56d6124cef428"
_METAPREDICT_V3_ASSETS = "267d32f4768744c5f1833172de6d636c744e9397ac3080adfce8dd2052a58475"
_BOND_ENDPOINT = "overlong_bonds"
_DIMORPHITE_ENDPOINT = "dimorphite_state_availability"
_CLASH_TOTAL = "frac_atoms_clashing_1p5A"
_CLASH_CATEGORIES = (
    "frac_atoms_clashing_intra_residue_polymer_1p5A",
    "frac_atoms_clashing_intra_residue_ligand_1p5A",
    "frac_atoms_clashing_inter_residue_polymer_polymer_1p5A",
    "frac_atoms_clashing_inter_residue_polymer_ligand_1p5A",
    "frac_atoms_clashing_inter_residue_ligand_ligand_1p5A",
)
_FIELDS = {"candidate_id", "decision", "basis", "reason"}
_CHEMBL_3D = "molecule has 3D coordinates"
_CHEMBL_SERIOUS = {
    _CHEMBL_3D, "number of atoms less than 1", "molecule has six (or more) atoms with exactly the same coordinates",
    "all atoms have zero coordinates", "molecule has a radical that is not found in the known list",
    "polymer information in mol file", "InChI: Accepted unusual valence(s)", "InChI: Empty structure",
}


def _identifier(value: object) -> bool:
    return (isinstance(value, str) and 0 < len(value) <= 256 and value.strip() == value
            and value.isprintable() and "[" not in value and "/" not in value and "\\" not in value)


def validated(rows: object) -> list[dict]:
    """Check the shape of fresh decisions. For saved data also require replay()."""
    if not isinstance(rows, list):
        return []
    seen = set()
    for row in rows:
        if not isinstance(row, dict) or row.keys() not in (_FIELDS, _FIELDS | {"endpoint"}):
            return []
        if (not _identifier(row["candidate_id"]) or ("endpoint" in row and not _identifier(row["endpoint"]))
                or row["decision"] not in ("pass", "fail", "undecided")
                or row["basis"] not in ("native", "program", "published", "approved", "none")
                or (row["decision"] == "undecided") != (row["basis"] == "none")
                or not isinstance(row["reason"], str) or not 0 < len(row["reason"]) <= 256
                or not row["reason"].isprintable()):
            return []
        key = row["candidate_id"], row.get("endpoint")
        if key in seen:
            return []
        seen.add(key)
    return rows


def _decision(name: str, passed: bool | None, basis: str, reason: str, endpoint: str | None = None) -> dict:
    row = {"candidate_id": name, "decision": "undecided" if passed is None else "pass" if passed else "fail",
           "basis": basis, "reason": reason}
    if endpoint:
        row["endpoint"] = endpoint
    return row


def _unknown(name: str, reason: str = _NEEDS, endpoint: str | None = None) -> dict:
    return _decision(name, None, "none", reason, endpoint)


def _local_fingerprint(report: Mapping, name: str, row: Mapping) -> str:
    """Bind this candidate's complete profile to the model release and original input batch."""
    evidence = [report["revision"], report["assets_sha256"], report["manifest_sha256"],
                report.get("candidate_id"), name, row["values"]]
    digest = hashlib.sha256(json.dumps(evidence, sort_keys=True, allow_nan=False).encode()).hexdigest()
    return " ".join(digest[i:i + 16] for i in range(0, len(digest), 16))


def _aiki_marginal(report: Mapping, name: str, row: Mapping) -> dict:
    """Score only the dedicated marginal head for an unspecified protocol."""
    endpoint = "aiki_sol_marginal"
    if (report.get("assets_sha256") != _AIKI_SOL_ASSETS
            or report.get("operation") != local_screens.BY_KEY["aiki_sol"].operation):
        return _unknown(name, "Unverified Aiki-Sol assets or operation for the unknown-protocol flag", endpoint)
    score = row["values"]["marginal"]
    passed = None if score == 0.5 else score > 0.5
    relation = "equals" if passed is None else "above" if passed else "below"
    fingerprint = _local_fingerprint(report, name, row)
    reason = (f"Aiki-Sol marginal model flag only. Unknown-protocol probability {score} {relation} 0.5. "
              f"Input SHA-256 {fingerprint}")
    return _decision(name, passed, "none" if passed is None else "approved", reason, endpoint)


def _metapredict(report: Mapping, name: str, row: Mapping) -> dict:
    """Apply the approved strict flag to a complete, unrounded V3 disorder profile."""
    endpoint = "metapredict_disorder_flag"
    if (report.get("assets_sha256") != _METAPREDICT_V3_ASSETS
            or report.get("operation") != local_screens.BY_KEY["metapredict"].operation):
        return _unknown(name, "Unverified V3 profile for the whole-chain model flag", endpoint)
    profile = row["values"]["disorder"]
    flagged = sum(value >= 0.5 for value in profile)
    percent = 100 * flagged / len(profile)
    fingerprint = _local_fingerprint(report, name, row)
    reason = (f"metapredict V3 model flag only. {flagged} of {len(profile)} residue scores at or above 0.5 "
              f"({percent:.2f}%). Zero flagged residues required. Input SHA-256 {fingerprint}")
    return _decision(name, flagged == 0, "approved", reason, endpoint)


def _local(method: str, name: str, row: Mapping) -> list[dict]:
    values = row["values"]  # validated by local_screen_readings.valid_record
    if method == "picalculax":
        reason = (f"Measurement only. Predicted pI {values['isoelectric_point']} for the unmodified chain. "
                  "No isoelectric point range is applied.")
        return [_unknown(name, reason, "isoelectric_point")]
    if method == "lilly_medchem_rules":
        outcome = values["outcome"]
        return [_decision(name, outcome == "okmedchem", "native", f"Lilly output {outcome}")]
    if method == "liability_predictor":
        # Six named assays. A confidence percentage is not the probability of interference.
        results = []
        for endpoint in local_screens.INTERFERENCE:
            call = values[endpoint + "_call"]
            results.append(_decision(name, call in ("No Interference", "Non-aggregator"), "native", call, endpoint))
        return results
    if method == "amesformer":
        # The corrected Pro release reports this operating point in reports/retraining-results.md.
        if local_screens.BY_KEY[method].revision != "db0916b5dfb85dc3ea6aaa12b6aa5f40c45003e8":
            return [_unknown(name)]
        probability = values["ames_probability"]
        label = "negative" if probability < 0.5 else "positive"
        return [_decision(name, probability < 0.5, "published", f"Predicted Ames {label} at threshold 0.5")]
    if (method == "carcpnu" and "seed_scores" in values
            and local_screens.BY_KEY[method].revision == "5d20553772b56b368dc133b7ecd5f19e86405daf"):
        # The matched benchmark classifies each seed and organ before aggregating metrics.
        results = []
        for organ in local_screens.CARCPNU_ORGANS:
            for seed in local_screens.CARCPNU_SEEDS:
                score = values["seed_scores"][seed][organ + "_score"]
                flag = "negative" if score < 0.45 else "positive"
                reason = f"Benchmark prediction {flag} at {score} with threshold 0.45"
                results.append(_decision(name, score < 0.45, "published", reason, f"{organ} seed {seed}"))
        return results
    return [_unknown(name, _DESCRIPTIVE_LOCAL.get(method, _NEEDS))]


def _alerts(name: str, row: Mapping) -> list[dict]:
    """Use only documented, scale-matched bars. Never combine the individual alert checks."""
    from rfproteina.disease import ligand_alerts

    checks = row.get("verdicts")
    bars = row.get("property_bars")
    if (row.get("method") != ligand_alerts.METHOD or not isinstance(checks, Mapping)
            or not isinstance(bars, Mapping)):
        return [_unknown(name, _INCOMPLETE)]
    results = []
    for field in ("structure_alerts", "mol_weight", "h_bond_donors", "h_bond_acceptors"):
        check = checks.get(field)
        if field == "structure_alerts":
            alerts = row.get("alerts")
            if (not isinstance(alerts, list) or row.get("missing_catalogues") not in ([], ())
                    or any(not isinstance(item, Mapping) or not item.get("name") for item in alerts)
                    or type(row.get("alert_count")) is not int or row["alert_count"] != len(alerts)):
                results.append(_unknown(name, _INCOMPLETE, field))
                continue
            value, limit = len(alerts), 0
        else:
            value, limit = row.get(field), ligand_alerts.PROPERTY_BARS[field]["max"]
            if bars.get(field) != ligand_alerts.PROPERTY_BARS[field]:
                results.append(_unknown(name, _INCOMPLETE, field))
                continue
        if (not isinstance(check, Mapping) or type(value) not in (int, float) or not 0 <= value < math.inf
                or (field.startswith("h_bond_") and type(value) is not int)
                or type(check.get("value")) not in (int, float) or check["value"] != value
                or type(check.get("threshold")) not in (int, float) or check["threshold"] != limit
                or check.get("direction") != "max" or check.get("state") != ("clear" if value <= limit else "hit")):
            results.append(_unknown(name, _INCOMPLETE, field))
            continue
        rule = f"{value} catalogue matches (requires zero)" if field == "structure_alerts" else f"Maximum {limit:g}"
        results.append(_decision(name, value <= limit, "program", rule, field))
    return results


def _physical(method: str, name: str, row: Mapping) -> list[dict]:
    if method == "clashes":
        # The overall field counts each affected atom once. Categories can overlap.
        fraction = row.get(_CLASH_TOTAL)
        parts = [row[k] for k in _CLASH_CATEGORIES if k in row]
        if (type(fraction) not in (int, float) or not 0 <= fraction <= 1
                or row.get("method", method) != method or row.get("candidate_scope_unverified")
                or row.get("input_warning")
                or any(type(v) not in (int, float) or not 0 <= v <= fraction for v in parts)):
            return [_unknown(name, _INCOMPLETE)]
        if len(parts) == len(_CLASH_CATEGORIES):
            upper = math.fsum(parts)
            if fraction > upper and not math.isclose(fraction, upper, rel_tol=1e-14):
                return [_unknown(name, _INCOMPLETE)]
        return [_unknown(name)]
    if method == "bond_length":
        # Only the overall fraction covers every listed bond. A category can be
        # clear while a different category contains an overlong bond.
        fraction = row.get("bond_length.frac_unreasonable")
        if (type(fraction) not in (float, int) or not 0 <= fraction <= 1
                or row.get("method", method) != method or row.get("candidate_scope_unverified")
                or row.get("input_warning")):
            return [_unknown(name, _INCOMPLETE, _BOND_ENDPOINT)]
        clear = fraction == 0
        detail = "No listed bond exceeds its limit" if clear else "At least one listed bond exceeds its limit"
        return [_decision(name, clear, "approved", f"Overlong bond fraction {fraction}. {detail}.", _BOND_ENDPOINT)]
    if method != "ligand_alerts" and row.get("method", method) != method:
        return [_unknown(name, _INCOMPLETE)]
    if method == "ligand_composition":
        from rfproteina.disease import modality

        endpoint = "formula_weight_consistency"
        component = row.get("component_id")
        if (not _identifier(component) or modality.component_label(component) != component
                or row.get("candidate_scope_unverified")):
            return [_unknown(name, _INCOMPLETE, endpoint)]
        comparison = modality.component_weight_comparison(row)
        if comparison is None:
            return [_unknown(name, "Needs both a usable formula and a stated weight", endpoint)]
        agrees, midpoint = comparison
        if ((agrees and "input_warning" in row)
                or row.get("rounding_tie", False) is not (agrees and midpoint)
                or (not agrees and row.get("input_warning") != "formula_weights_disagree")):
            return [_unknown(name, _INCOMPLETE, endpoint)]
        listed = row["stated_formula_weight"]
        mass = row["calculated_formula_weight_Da"]
        exact = row.get("unrounded_formula_weight_Da", str(mass))
        detail = "Weights agree." if agrees else "Weights differ."
        if agrees and midpoint:
            detail = "Exact rounding tie. Either nearest value passes."
        reason = f"{component} listed {listed} Da, calculated {exact} Da. {detail}"
        if len(reason) > 174:
            reason = f"{component} at shared precision. {detail}"
        fields = [component, listed, mass, row["formula_weight_Da"], row.get("unrounded_formula_weight_Da")]
        reason += " Input SHA-256 " + hashlib.sha256(json.dumps(fields).encode()).hexdigest()
        return [_decision(name, agrees, "program", reason, endpoint)]
    if row.get("input_warning"):
        return [_unknown(name, "Input outside the validated scope")]
    if method == "gravy":
        from rfproteina.disease.screen import _GRAVY_MAX

        value = row.get("gravy")
        if type(value) not in (float, int) or not -math.inf < value < math.inf:
            return [_unknown(name, _INCOMPLETE)]
        return [_decision(name, value <= _GRAVY_MAX, "program", f"GRAVY <= {_GRAVY_MAX:g}")]
    if method == "posebusters":
        from rfproteina.disease.pose_validation import _failure_count
        from rfproteina.utils.pose_checks import POSEBUSTERS_DOCK_CHECKS, POSEBUSTERS_MOL_CHECKS

        mode, checks = row.get("mode"), row.get("checks")
        required = POSEBUSTERS_DOCK_CHECKS if mode == "dock" else POSEBUSTERS_MOL_CHECKS
        if mode in ("mol", "dock") and isinstance(checks, dict) and checks.keys() == set(required):
            count, reason = _failure_count(mode, checks, None)
            if not reason and count is not None:
                return [_decision(name, count == 0, "native", f"{count} failed checks in {mode} mode")]
        return [_unknown(name, "Pose checks incomplete or input not loaded")]
    if method == "ligand_alerts":
        return _alerts(name, row)
    return [_unknown(name)]


def _toxscan(method: str, report: Mapping, example: str | None) -> list[dict]:
    from rfproteina.disease import toxscan, toxscan_ames, toxscan_validation

    if method == toxscan_ames.METHOD_ID:
        result = toxscan_ames.report_view(report)
        if result["status"] != "complete":
            return []
        digest = result["candidate_id_sha256"]
        if example is not None and hashlib.sha256(example.encode("utf-8")).hexdigest() != digest:
            return []
        # Preserve the provider's privacy boundary even when the selector disclosed the name locally.
        name = f"sha256-{digest}"
        if result["fingerprint_seen_in_training"]:
            return [_unknown(name, "Training control")]
        return [_decision(name, result["class_call"] == "NO", "program", "Ames screen requires a score below 0.5")]
    result = toxscan.report_view(report)
    name = result.get("candidate_id")
    if (result["status"] != "complete" or not _identifier(name) or (example is not None and name != example)
            or result["identity_check_version"] != toxscan.IDENTITY_CHECK_VERSION):
        return []
    if result["applicability_domain"] != "in_domain" or toxscan_validation.domain_disagreement(
        result["applicability_domain"], result["similarity_score"]
    ):
        return [_unknown(name, "Applicability not established")]
    return [
        _decision(name, call == "NO", "native", f"Predicted {call}", field)
        for field, call in result["results"]["classifications"].items() if call is not None
    ] or [_unknown(name)]


def _qupkake(report: Mapping, example: str | None) -> list[dict]:
    """Score availability per submitted drawing, preserving partial site coverage."""
    from rfproteina.disease.qupkake_results import checked_inputs

    endpoint = "qupkake_prediction_availability"
    decisions = []
    for name, compound in checked_inputs(report, example):
        if not _identifier(name):
            continue
        if compound is None:
            decisions.append(_unknown(name, "Input could not be screened.", endpoint))
        elif compound["status"] == "untested":
            reason = ("3D conformer preparation failed. No site predictions were made."
                      if compound["blocker"] == "conformer_embedding_failed" else
                      "Calculation incomplete. See the compound blocker.")
            decisions.append(_unknown(name, reason, endpoint))
        elif compound["status"] == "no_sites":
            reason = "Both site models completed with no nominated sites."
            decisions.append(_decision(name, False, "approved", reason, endpoint))
        else:
            values = [str(s["micro_pka"]) for s in compound["sites"] if s["status"] == "predicted"]
            prefix = "Partial coverage. " if compound["status"] == "partial" else ""
            reason = f"{prefix}{len(values)} microscopic pKa prediction{'s' if len(values) != 1 else ''} returned."
            detail = ", ".join(values)
            if len(reason) + len(detail) <= 244:
                reason += f" pKa = {detail}."
            decisions.append(_decision(name, True, "approved", reason, endpoint))
    return validated(decisions)


def _sygma(report: Mapping, example: str | None) -> list[dict]:
    """Only a completed parent enumeration can establish prediction availability."""
    from rfproteina.disease.sygma_results import checked_inputs

    endpoint = "sygma_prediction_availability"
    decisions = []
    for name, parent in checked_inputs(report, example):
        if not _identifier(name):
            continue
        if parent is None:
            decisions.append(_unknown(name, "Input could not be screened.", endpoint))
        elif parent["status"] == "untested":
            decisions.append(_unknown(name, "Enumeration incomplete. See the parent blocker.", endpoint))
        else:
            scenario = report["scenario"]
            cycles = f"Phase I cycles {scenario['phase1_cycles']}, phase II cycles {scenario['phase2_cycles']}."
            count = len(parent["products"])
            reason = (f"{count} ranked product{'s' if count != 1 else ''} returned." if count else
                      "Completed search returned no eligible products.")
            decisions.append(_decision(name, parent["status"] == "ranked", "approved", f"{reason} {cycles}", endpoint))
    return validated(decisions)


def _dimorphite(measurement: Mapping, example: str | None) -> list[dict]:
    """Keep explicit site observations separate from input and execution errors."""
    from rfproteina.disease import dimorphite, ligand_inputs

    report = dimorphite.report_view(measurement)
    rows = report["molecules"]
    # Projection can normalize a parent, drop blocked states or repair a summary.
    # Never use a repaired or partially withheld receipt as decision evidence.
    if not rows or report != measurement or not ligand_inputs.valid_saved_smiles_scope(report["input_scope"], rows):
        return []
    names = Counter(row["candidate_id"] for row in rows)
    if example is not None and (report["input_scope"] != "candidate_table" or names != {example: 1}):
        return []
    endpoint = _DIMORPHITE_ENDPOINT
    window = f"pH {report['ph_min']} to {report['ph_max']}"
    outcomes = {}
    decisions = []
    for row in rows:
        name, parent, blocker = row["candidate_id"], row["input_smiles"], row.get("blocker")
        if not name or names[name] != 1:
            if blocker != ("duplicate_candidate_nomination" if name else "invalid_candidate_id"):
                return []
            continue
        if parent:
            # A single worker response supplies every alias of the same parent.
            outcome = blocker, row["states"]
            if outcomes.setdefault(parent, outcome) != outcome:
                return []
        elif blocker == "no_recognized_sites":
            return []
        if row["status"] == "complete":
            count = len(row["states"])
            charges = sorted({state["formal_charge"] for state in row["states"]})
            labels = ", ".join(str(charge) for charge in charges)
            reason = (f"{count} validated state{'s' if count != 1 else ''} at {window}. "
                      f"Formal charge{'s' if len(charges) != 1 else ''} {labels}.")
            decisions.append(_decision(name, True, "approved", reason, endpoint))
        elif blocker == "no_recognized_sites":
            reason = f"No recognized ionizable sites at {window}."
            decisions.append(_decision(name, False, "approved", reason, endpoint))
        else:
            reason = f"State set unavailable at {window} ({blocker})."
            decisions.append(_unknown(name, reason, endpoint))
    return validated(decisions)


def _jazzy(measurement: Mapping, example: str | None) -> list[dict]:
    """Check descriptor availability separately from execution and hydration energy."""
    from rfproteina.disease import jazzy, jazzy_worker

    report = jazzy.report_view(measurement)
    rows = report["candidates"]
    names = [row["candidate_id"] for row in rows]
    if (not rows or measurement.get("candidates") != rows or measurement.get("input_warning")
            or measurement.get("corpus_provenance") != report["corpus_provenance"]
            or ("blocker" in measurement and report["status"] != "untested")
            or (example is not None and (report["scope"] != "candidate_table" or names != [example]))
            or ("candidate_id" in measurement and names != [measurement["candidate_id"]])):
        return []
    endpoint = "jazzy_availability"
    decisions = []
    for row in rows:
        name = row["candidate_id"]
        if row["status"] == "predicted":
            reason = f"All seven Jazzy descriptors returned. Hydration free energy {row['hydration_kj_mol']} kJ/mol."
            decisions.append(_decision(name, True, "approved", reason, endpoint))
        elif row["blocker"] == jazzy_worker.GEOMETRY_UNAVAILABLE:
            decisions.append(_decision(
                name, False, "approved", "Geometry unavailable. No Jazzy descriptors returned for this candidate.",
                endpoint,
            ))
        else:
            reason = ("Jazzy calculation error" if row["blocker"] == jazzy_worker.CALCULATION_FAILED
                      else "Unsupported molecular form in the isolated worker"
                      if row["blocker"] == jazzy_worker.UNSUPPORTED_CANDIDATE else "Unsupported molecular form")
            decisions.append(_unknown(name, reason, endpoint))
    return validated(decisions)


def _badapple2(measurement: Mapping, example: str | None) -> list[dict]:
    """Check whether an attributed lookup supplied a score, independently of its value."""
    from rfproteina.disease import badapple2

    report = badapple2.report_view(measurement)
    molecules = report["molecules"]
    names = [r["candidate_id"] for r in molecules]
    if (not molecules or (example is not None and (
        report["input_scope"] != "candidate_table" or names != [example]
    )) or ("candidate_id" in measurement and names != [measurement["candidate_id"]])):
        return []
    if "lookup_sha256" not in report:
        # A descriptive or older receipt cannot identify a completed program lookup.
        if report["status"] == "untested":
            return []
        return _descriptive(report, example, "Scaffold pScore bands have no whole-molecule acceptance rule")
    endpoint = "pscore_availability"
    decisions = []
    counts = Counter(names)
    for molecule in molecules:
        name = molecule["candidate_id"]
        if not _identifier(name) or counts[name] != 1:
            continue
        scaffolds = molecule["scaffolds"]
        if not scaffolds:
            decisions.append(_unknown(name, molecule["blocker"], endpoint))
            continue
        states = Counter(row["status"] for row in scaffolds)
        scored = states["reported"]
        reason = f"{scored} of {len(scaffolds)} scaffolds returned a pScore."
        for state, label in (("not_in_corpus", "No match"), ("unscored", "Missing score"),
                             ("ambiguous", "Multiple matches")):
            if states[state]:
                reason += f" {label} for {states[state]}."
        decisions.append(_decision(name, scored > 0, "approved", reason, endpoint))
    return validated(decisions)


def _bbbscope(report: Mapping, example: str | None) -> list[dict]:
    """Check prediction availability without treating either permeability class as desirable."""
    from rfproteina.disease import corpus_provenance, ligand_admet

    method = "bbbscope"
    provider = local_screens.BY_KEY[method]
    if (report.get("model") != provider.model or report.get("revision") != provider.revision
            or report.get("operation") != provider.operation
            or report.get("corpus_provenance") != corpus_provenance.declare(method)
            or report.get("candidate_scope_unverified") or not local_screen_readings.valid_record(method, report)):
        return []
    samples = report["samples"]
    names = [sample["candidate_id"] for sample in samples]
    if (example is not None and names != [example]) or len(set(names)) != len(names):
        return []
    missing = len(samples) - report["reported"]
    if "blocker" in report and (
        not missing or report["blocker"] != f"{missing} of {len(samples)} candidates could not be evaluated."
    ):
        return []
    endpoint = "bbb_prediction"
    decisions = []
    for name, sample in zip(names, samples, strict=True):
        if (not _identifier(name) or not ligand_admet.valid_candidate_id(name)
                or sample.get("example_id", name) != name or "unsupported" in sample):
            return []
        if sample["status"] == "untested":
            # A parsed but unsupported drawing in a completed batch has no program prediction.
            # Its original model status remains untested. Do not infer a model abstention.
            if sample["blocker"] == "unsupported_ligand" and report["status"] == "partial":
                reason = "No prediction. The program excluded this drawing before BBBScope ran (unsupported_ligand)."
                decisions.append(_decision(name, False, "approved", reason, endpoint))
            elif sample["blocker"] == "The native tool could not evaluate this input.":
                decisions.append(_decision(name, False, "approved", "BBBScope returned no prediction", endpoint))
            else:
                decisions.append(_unknown(name, "No validated BBBScope attempt for this input", endpoint))
            continue
        values = sample["values"]
        reason = (f"Predicted {values['classification']}. P(BBB+) {values['probability']:.3f}. "
                  f"{values['scope']}. Nearest training similarity {values['similarity']:.3f} "
                  f"with label {values['nearest_label']}.")
        decisions.append(_decision(name, True, "approved", reason, endpoint))
    if report["status"] == "untested" and not any(row["decision"] == "fail" for row in decisions):
        return []
    return validated(decisions)


def _cypstrate(report: Mapping, example: str | None) -> list[dict]:
    """Did the pinned classifier give an answer for this compound and isoform?"""
    from rfproteina.disease import corpus_provenance, cypstrate, cypstrate_runtime, ligand_admet

    mode = report.get("prediction_mode")
    samples = report.get("samples")
    provider = {
        "version": cypstrate_runtime.VERSION, "image": cypstrate_runtime.IMAGE,
        "revision": cypstrate_runtime.REVISION, "device": "cpu",
    }
    if not isinstance(mode, str) or mode not in cypstrate.MODES or report.get("method") != cypstrate.MODES[mode]:
        return []
    provenance = corpus_provenance.declare(report["method"], against=cypstrate.ENDPOINT)
    if (report.get("provider") != provider or report.get("endpoint") != cypstrate.ENDPOINT
            or report.get("corpus_provenance") != provenance
            or report.get("species") != "human" or report.get("scope") not in ("candidate", "run")
            or report.get("candidate_scope_unverified") or "blocker" in report
            or not isinstance(samples, list) or not 1 <= len(samples) <= 256 * len(cypstrate.CYPSTRATE_ISOFORMS)
            or any(type(report.get(k)) is not int for k in ("attempted", "classified", "abstained"))
            or report["attempted"] != len(samples)):
        return []
    decisions = []
    identities = {}
    standardized = {}
    by_compound = {}
    classified = abstained = 0
    for row in samples:
        if not isinstance(row, Mapping):
            return []
        name, isoform, status = row.get("candidate_id"), row.get("isoform"), row.get("status")
        if (not _identifier(name) or not ligand_admet.valid_candidate_id(name)
                or row.get("example_id", name) != name or row.get("method") != report["method"]
                or isoform not in cypstrate.CYPSTRATE_ISOFORMS
                or row.get("endpoint") != isoform.lower() + "_substrate"):
            return []
        endpoint, submitted = row["endpoint"], row.get("compound_id")
        if submitted is not None and (not isinstance(submitted, str)
                                      or not re.fullmatch(r"smiles_sha256_[0-9a-f]{64}", submitted)):
            return []
        if identities.setdefault(name, submitted) != submitted:
            return []
        if status == "untested":
            if (not isinstance(row.get("blocker"), str) or not row["blocker"]
                    or row["blocker"] == "cypstrate_no_consensus" or "classification" in row):
                return []
            decisions.append(_unknown(name, "No usable CYPstrate prediction", endpoint))
            continue
        processed = row.get("preprocessed_compound_id")
        changed = row.get("upstream_smiles_changed")
        similarity = row.get("nearest_training_maccs_tanimoto")
        if (submitted is None or not isinstance(processed, str)
                or not re.fullmatch(r"smiles_sha256_[0-9a-f]{64}", processed)
                or changed is not (submitted != processed) or standardized.setdefault(submitted, processed) != processed
                or type(similarity) not in (int, float) or not 0 <= similarity <= 1):
            return []
        if (status == "classified" and "blocker" not in row
                and row.get("classification") in ("substrate", "non_substrate")):
            classified += 1
            finding = "Predicted " + row["classification"].replace("_", "-")
        elif (status == "abstained" and mode == "best_performance" and "classification" not in row
              and row.get("blocker") == "cypstrate_no_consensus"):
            abstained += 1
            finding = "Abstained because the models did not reach consensus"
        else:
            return []
        # Aliases of a single submitted form share one model response for this isoform.
        observation = (status, row.get("classification"), similarity)
        if by_compound.setdefault((submitted, isoform), observation) != observation:
            return []
        detail = f"{isoform}. {finding}. Nearest training example MACCS similarity {similarity}."
        if changed:
            detail += " Preprocessing changed the submitted representation."
        decisions.append(_decision(name, status == "classified", "approved", detail, endpoint))
    if (len(identities) > 256 or (report["scope"] == "candidate" and len(identities) != 1)
            or (example is not None and (report["scope"] != "candidate" or set(identities) != {example}))
            or ("candidate_id" in report and list(identities) != [report["candidate_id"]])
            or (classified, abstained) != (report["classified"], report["abstained"])
            or classified + abstained == 0):
        return []
    expected = "classified" if classified == len(samples) else "abstained" if abstained == len(samples) else "partial"
    return validated(decisions) if report.get("status") == expected else []


def _supplied_solubility(report: Mapping, example: str | None) -> list[dict]:
    """Apply the agreed comparison only to the named RDKit test archive."""
    from rfproteina.disease import rdkit_solubility as reference

    rows = report.get("scores")
    if not isinstance(rows, list):
        return []
    verified = reference.verified(report)
    decisions = []
    for row in rows:
        if not isinstance(row, Mapping) or row.get("method") != reference.METHOD:
            continue
        name = row.get("candidate_id")
        if not _identifier(name) or (example is not None and name != example):
            continue
        if name not in verified:
            decisions.append(_unknown(name, "Unverified RDKit test record or chemical identity", reference.ENDPOINT))
            continue
        key, score, label = verified[name]
        passed = reference.LABELS[label]
        reason = f"RDKit Huuskonen test record {key}. Native SOL {score}, class {label}."
        if passed is None:
            reason += " Medium has no verdict."
        decisions.append(_decision(name, passed, "none" if passed is None else "approved", reason, reference.ENDPOINT))
    return validated(decisions)


def _protein_sol_population(report: Mapping, example: str | None) -> list[dict]:
    """Compare a named native reading to its own reported population reference."""
    from rfproteina.disease import solubility

    endpoint = "protein_sol_population"
    samples = report.get("samples")
    if not isinstance(samples, list) or not all(isinstance(s, Mapping) for s in samples):
        return []
    names = [s.get("example_id") for s in samples]
    if not all(_identifier(name) for name in names) or len(set(names)) != len(names):
        return []
    attributed = (report.keys() == {"source", "samples"}
                  and report["source"] == solubility._PROTEIN_SOL_SOURCE)
    fields = {"example_id", "input_id", "sequence_sha256", "method", "unit", "score",
              "population_scaled_sol", "predicted_percent_sol", "predicted_pI"}
    decisions = []
    for name, row in zip(names, samples, strict=True):
        if example is not None and name != example:
            continue
        digest, identifier = row.get("sequence_sha256"), row.get("input_id")
        score, population = row.get("score"), row.get("population_scaled_sol")
        if (not attributed or row.keys() != fields or row["method"] != solubility.PROTEIN_SOL_METHOD
                or row["unit"] != "scaled-sol" or not isinstance(digest, str)
                or not re.fullmatch(r"[0-9a-f]{64}", digest)
                or not (identifier == f"sha256:{digest}" or (identifier == name and not name.startswith("sha256:")))
                or not solubility.valid_protein_sol_values(
                    score, population, row["predicted_percent_sol"], row["predicted_pI"],
                )):
            decisions.append(_unknown(name, _INCOMPLETE, endpoint))
            continue
        # Bind the original sequence identity and all four readings, including the two descriptive fields.
        evidence = json.dumps(dict(row), sort_keys=True, allow_nan=False).encode()
        fingerprint = hashlib.sha256(evidence).hexdigest()
        grouped = " ".join(fingerprint[i:i + 16] for i in range(0, 64, 16))
        passed = None if score == population else score > population
        relation = "equals" if passed is None else "is above" if passed else "is below"
        reason = (f"Protein-Sol scaled score {score} {relation} the reported population average {population}."
                  f" Input SHA-256 {grouped}")
        decisions.append(_decision(name, passed, "none" if passed is None else "approved", reason, endpoint))
    return validated(decisions)


def _httk_inputs(report: Mapping, example: str | None) -> list[dict]:
    from rfproteina.disease import httk_quality

    rows = []
    for name, outcome in httk_quality.assess(report, example).items():
        if outcome is None:
            rows.append(_unknown(name, "Incomplete or unverified EPA httk input evidence", httk_quality.ENDPOINT))
        else:
            passed, reason = outcome
            rows.append(_decision(name, passed, "approved", reason, httk_quality.ENDPOINT))
    return validated(rows)


def _alchemtest(report: Mapping, example: str | None) -> list[dict]:
    """An interval check for two archived benchmarks, separate from individual stage measurements."""
    from rfproteina.disease import alchemtest_review as review

    verified = review.readings(report, example)
    if not verified:
        return _descriptive(report, example, "Incomplete or unverified AlchemTest comparison")
    decisions = []
    for name, proof in sorted(verified.items()):
        ref = review.REFERENCES[name]
        lo, hi, left, right, passed = review.compare(proof["stages"], ref)
        relation = "touches" if passed is None else "overlaps" if passed else "misses"
        reason = (f"AlchemTest hydration benchmark only. Range [{lo:.5f}, {hi:.5f}] {relation} "
                  f"reference [{left:.2f}, {right:.2f}] kcal/mol. One standard error allowed per stage.")
        decisions.append(_decision(name, passed, "none" if passed is None else "approved", reason, review.ENDPOINT))
    return validated(decisions)


def _chemprop_bsep(report: Mapping, example: str | None) -> list[dict]:
    """Compare only the archived numerical references, independently of any prediction flag."""
    from rfproteina.disease import chemprop_review

    values = chemprop_review.readings(report, example)
    if not values:
        return _descriptive(report, example, "Incomplete or unverified Chemprop BSEP reference")
    return [
        _decision(name, value >= chemprop_review.LIMIT, "approved",
                  f"Archived Chemprop BSEP similarity only. Count Tanimoto {value} against the training set. "
                  f"At least {chemprop_review.LIMIT} passes. Accuracy and safety are untested.",
                  chemprop_review.ENDPOINT)
        for name, value in values.items()
    ]


def _bayesherg(report: Mapping, example: str | None) -> list[dict]:
    """Apply the approved model flag only to verified saved BayeshERG reference predictions."""
    from rfproteina.disease import bayesherg_review

    readings = bayesherg_review.readings(report, example)
    if not readings:
        return _descriptive(report, example, "Requires a verified BayeshERG reference prediction")
    digest = report["review_sha256"]
    fingerprint = " ".join(digest[i:i + 16] for i in range(0, len(digest), 16))
    decisions = []
    for name, row in readings.items():
        p = row["herg_prob"]
        passed = None if p == 0.5 else p < 0.5
        direction = "equals" if passed is None else "below" if passed else "above"
        reason = (f"BayeshERG model flag only. Blocker probability {p} {direction} 0.5. "
                  f"Variances, aleatoric {row['aleatoric']}, epistemic {row['epistemic']}. Input SHA-256 {fingerprint}")
        decisions.append(_decision(name, passed, "none" if passed is None else "approved", reason, "herg_model_flag"))
    return validated(decisions)


def _caco2(report: Mapping, example: str | None) -> list[dict]:
    """Report each attributable native score on its own scale, without an assay cutoff."""
    from rfproteina.disease import ligand_caco2, ligand_inputs
    from rfproteina.disease.mcp_api import _caco2_view

    inputs = report.get("inputs")
    if (report.get("status") not in ("predicted", "partial")
            or not ligand_inputs.valid_saved_smiles_scope(report.get("scope"), inputs)
            or any(type(report.get(k)) is not int
                   for k in ("attempted", "unique_compounds", "unique_predicted", "unique_complete"))
            or report != _caco2_view(report) or "corpus_provenance" not in report):
        return []
    provider = report.get("provider", {})
    # The projection verifies each supplied field. Missing fields cannot attest the model.
    if (provider.keys() != {"device", "chemprop", "torch", "rdkit", "release", "checkpoint_sha256"}
            or provider["chemprop"] != ligand_caco2._CHEMPROP_VERSION):
        return []
    if example is not None and (report["scope"] != "candidate_table" or len(inputs) != 1
                                or inputs[0]["candidate_id"] != example):
        return []

    compounds = {c["compound_id"]: c for c in report["compounds"]}
    # A worker-wide failure cannot coexist with valid scores in this batch.
    if any(head["status"] == "untested" and head.get("blocker") not in ligand_caco2._HEAD_BLOCKERS
           for compound in compounds.values() for head in compound["heads"].values()):
        return []
    if any(item.get("blocker") in ligand_caco2._PROVIDER_BLOCKERS for item in inputs):
        return []
    # Bind both heads and their nominations to replay, including partial results and aliases.
    digest = hashlib.sha256(json.dumps(report, sort_keys=True, allow_nan=False).encode()).hexdigest()
    fingerprint = " ".join(digest[i:i + 16] for i in range(0, len(digest), 16))
    readings = []
    for item in inputs:
        compound = compounds.get(item.get("compound_id"))
        if not compound or compound["status"] == "untested":
            continue
        for key, endpoint in ligand_caco2.HEADS:
            head = compound["heads"][key]
            if head["status"] == "predicted":
                detail = f"Measurement only. {endpoint} native model score {head['model_score']}."
            else:
                detail = f"{endpoint} score unavailable ({head['blocker']})."
            readings.append(_unknown(item["candidate_id"], f"{detail} Input SHA-256 {fingerprint}", endpoint))
    return validated(readings)


def _dili_receipt(report: Mapping, checked: Mapping) -> bool:
    """Only score availability for attributable results from a verified ADMET-AI ensemble."""
    # The public projection checks versions, hash syntax, endpoint identity, labels
    # and per-compound values. Do not rescue missing or contradictory raw evidence.
    provider = checked.get("provider", {})
    digests = provider.get("verified_sha256", {})
    return (
        checked.get("status") in ("predicted", "partial")
        and "corpus_provenance" in checked
        and provider.get("admet_ai", "").startswith("2.")
        and provider.get("device") == "cpu"
        and provider.get("ensemble_members") == 5
        and set(digests) == {"admet.csv", *(f"model_{i}.pt" for i in range(5))}
        and all(type(report.get(k)) is int and report[k] == checked.get(k)
                for k in ("attempted", "unique_compounds", "unique_predicted"))
        and all(report.get(k) == checked.get(k) for k in ("status", "inputs", "compounds"))
    )


def _admet_predictions(method: str, report: Mapping, example: str | None) -> list[dict]:
    """A nomination in a partial batch may have no usable compound prediction."""
    from rfproteina.disease import ligand_ames, ligand_dili, ligand_inputs, ligand_microsomal_clearance
    from rfproteina.disease.mcp_api import _admet_view, _dili_view

    spec = {ligand_ames.METHOD_ID: ligand_ames.SPEC,
            ligand_dili.METHOD_ID: ligand_dili.SPEC,
            ligand_microsomal_clearance.METHOD_ID: ligand_microsomal_clearance.SPEC}[method]
    if (report.get("candidate_scope_unverified") or "blocker" in report
            or report.get("status") not in ("partial", "predicted")
            or any(report.get(k) != v for k, v in spec.identity.items())):
        return []
    if method == ligand_dili.METHOD_ID:
        if not ligand_inputs.valid_saved_smiles_scope(report.get("scope"), report.get("inputs")):
            return []
        checked = _dili_view(report)
        availability = _dili_receipt(report, checked)
    else:
        checked = _admet_view(report, spec)
    inputs = checked.get("inputs", [])
    if example is not None and (checked.get("scope") != "candidate_table" or len(inputs) != 1
                                or inputs[0].get("candidate_id") != example):
        return []
    scores = {row["compound_id"]: row[spec.value_field] for row in checked.get("compounds", [])
              if row["status"] == "predicted"}
    decisions = {}
    for item in inputs:
        name = item["candidate_id"]
        if not _identifier(name):
            continue
        score = scores.get(item.get("compound_id"))
        if method == ligand_ames.METHOD_ID:
            reason = ("No attributable Ames prediction" if score is None else
                      f"Predicted Ames probability {score}. ADMET-AI v2 specifies no pass/fail cutoff")
        elif method == ligand_dili.METHOD_ID:
            if availability:
                endpoint = "dili_prediction"
                if score is not None:
                    reason = f"ADMET-AI returned DILI positive-class score {score}. Prediction available."
                    decisions[name] = _decision(name, True, "approved", reason, endpoint)
                else:
                    # v2.0.1 has no explicit abstention. Missing rows and invalid results
                    # can also be errors, so neither establishes a no-prediction failure.
                    decisions[name] = _unknown(name, "No attributable DILI prediction", endpoint)
                continue
            reason = ("No attributable DILI prediction" if score is None else
                      f"ADMET-AI DILI positive-class score {score}. No pass/fail cutoff specified")
        else:
            reason = ("No attributable microsomal clearance prediction" if score is None else
                      f"Predicted human microsomal clearance {score} {spec.unit}. No acceptance limit specified")
        decisions[name] = _unknown(name, reason)
    return validated(list(decisions.values()))


def _tox21(report: Mapping, example: str | None) -> list[dict]:
    """Keep deposited interference calls separate for each PubChem assay and substance."""
    from rfproteina.disease import tox21_interference

    if not tox21_interference.valid_record(report):
        return []
    name = report["candidate_id"]
    if example is not None and example != name:
        return []
    if "identity_note" in report:
        return [_unknown(name, "The matched form has unspecified stereochemistry")]
    decisions = []
    for condition in report["conditions"]:
        calls = {row["sid"]: row["outcome"] for row in condition["observations"]}
        for sid in report["matched_sample_ids"]:
            endpoint = f"AID {condition['aid']} SID {sid}"
            outcome = calls.get(sid)
            reason = f"{condition['label']} — {outcome or 'No deposited observation'}"
            if outcome in ("Inactive", "Active"):
                decisions.append(_decision(name, outcome == "Inactive", "native", reason, endpoint))
            else:
                decisions.append(_unknown(name, reason, endpoint))
    return validated(decisions)


def _chembl_molfile(report: Mapping, example: str | None) -> list[dict]:
    """Check only the V2000 filing criterion in doi:10.1021/acs.jmedchem.5c00920."""
    name = report.get("candidate_id")
    if (report.get("method") != "chembl_structure_check" or report.get("operation") != "compute"
            or report.get("status") != "reported" or report.get("blocker") or report.get("candidate_scope_unverified")
            or not _identifier(name) or (example is not None and example != name)):
        return []
    endpoint = "molfile_curation"
    if report.get("molfile_format") != "V2000" or report.get("package_version") != "1.2.4":
        return [_unknown(name, "Requires a V2000 drawing checked with ChEMBL 1.2.4", endpoint)]
    inputs = report.get("input_sha256")
    issues = report.get("issues")
    maximum = report.get("highest_penalty")
    if (not isinstance(inputs, Mapping) or inputs.keys() != {"mol_file", "ligand_candidates.tsv"}
            or report.get("molfile_sha256") != inputs["mol_file"]
            or any(not isinstance(v, str) or not re.fullmatch("[0-9a-f]{64}", v)
                   for v in (report.get("manifest_sha256"), *inputs.values()))
            or not isinstance(issues, list) or type(report.get("issue_count")) is not int
            or report["issue_count"] != len(issues) or type(maximum) is not int
            or any(not isinstance(i, Mapping) or type(i.get("penalty")) is not int
                   or i["penalty"] not in (2, 5, 6, 7) or not isinstance(i.get("finding"), str)
                   or not i["finding"].strip() or i["finding"] == "V3000 mol file"
                   or (i["finding"] in _CHEMBL_SERIOUS and i["penalty"] != 6)
                   or (i["finding"] == "Illegal input" and i["penalty"] != 7) for i in issues)
            or maximum != max((i["penalty"] for i in issues), default=0)):
        return [_unknown(name, _INCOMPLETE, endpoint)]
    reason = f"V2000 drawing penalty {maximum} (maximum 5)"
    if any(i["finding"] == _CHEMBL_3D for i in issues):
        reason += ". 3D coordinates trigger a drawing penalty of 6."
    return [_decision(name, maximum <= 5, "published", reason, endpoint)]


def _matched_table(
    report: Mapping, example: str | None, method: str, key: str, digest_field: str, *, operation: str = "compute",
) -> bool:
    """Check scope and both file identities before interpreting a one-table calculation."""
    name, inputs = report.get("candidate_id"), report.get("input_sha256")
    return (report.get("method") == method and report.get("operation") == operation
            and "blocker" not in report and not report.get("candidate_scope_unverified")
            and _identifier(name) and report.get("example_id", name) == name
            and (example is None or name == example)
            and isinstance(inputs, Mapping) and inputs.keys() == {key} and inputs[key] == report.get(digest_field)
            and all(isinstance(h, str) and re.fullmatch("[0-9a-f]{64}", h)
                    for h in (report.get("manifest_sha256"), inputs[key])))


def _pknca(report: Mapping, example: str | None, *, projected: bool = False) -> list[dict]:
    """Check whether all reported peaks have measurable observations on both sides."""
    from rfproteina.disease.mcp_screen_history import _PK_ROWS, _exposure

    status = report.get("status")
    if (not _matched_table(report, example, "pknca", "results", "results_sha256", operation="native_result_reader")
            or status not in ("reported", "partial") or report.get("reported_provider_version") != "0.12.1"):
        return []
    # The local receipt still has every subject. Only the bounded public history
    # carries a precomputed, anonymous count and the digest of the full record.
    if "record_count" in report:
        if not projected or "analyte" in report or "corpus_provenance" in report:
            return []
        view = report
    else:
        view = _exposure(report, status)
    counts, digest = view.get("peak_sampling"), view.get("timing_sha256")
    size, rows, unit = view.get("record_count"), view.get("records"), view.get("interval_time_unit")
    excluded = report.get("excluded_count")
    if (not isinstance(counts, Mapping) or counts.keys() != {"interior", "boundary", "unresolved"}
            or any(type(n) is not int or n < 0 for n in counts.values())
            or not isinstance(digest, str) or not re.fullmatch("[a-f0-9]{64}", digest)
            or not isinstance(unit, str) or not unit.strip() or unit != report.get("interval_time_unit")
            or type(size) is not int or not 0 < sum(counts.values()) <= size <= 5 * sum(counts.values())
            or 3 * (counts["interior"] + counts["boundary"]) + counts["unresolved"] > size
            or type(excluded) is not int or not 0 <= excluded < size or bool(excluded) != (status == "partial")
            or not isinstance(rows, list) or len(rows) != min(size, _PK_ROWS)
            or any(not isinstance(r, dict) or "subject" in r for r in rows)):
        return []
    name = report["candidate_id"]
    fields = [name, report["manifest_sha256"], report["results_sha256"], digest, counts, size, excluded, unit, rows]
    try:
        fingerprint = hashlib.sha256(json.dumps(fields, sort_keys=True, allow_nan=False).encode()).hexdigest()
    except (TypeError, ValueError, RecursionError):
        return []
    suffix = " Input SHA-256 " + fingerprint
    endpoint = "peak_sampling_coverage"
    reason = (f"Sampling coverage across subject intervals. Interior peaks {counts['interior']}, "
              f"boundary peaks {counts['boundary']}, unresolved {counts['unresolved']}.")
    if counts["unresolved"] or status == "partial":
        return [_unknown(name, reason + " Missing, excluded or inconsistent measurements." + suffix, endpoint)]
    passed = counts["boundary"] == 0
    detail = (" Every peak has measurable samples before and after it." if passed
              else " A peak occurs at the first or last measurable sample.")
    return [_decision(name, passed, "approved", reason + detail + suffix, endpoint)]


def _thunor(report: Mapping, example: str | None) -> list[dict]:
    """Compare matched, complete medians within the recorded condition only."""
    from rfproteina.disease.catalogue_assays import thunor_values

    if (not _matched_table(report, example, "thunor", "counts_file", "counts_sha256")
            or not (values := thunor_values(report))):
        return []
    name = report["candidate_id"]
    fields = [name, report["manifest_sha256"], report["counts_sha256"], values]
    digest = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    treated = values["treated_median_doublings_per_hour"]
    control = values["control_median_doublings_per_hour"]
    endpoint = "slower_than_matched_control"
    reason = f"Median rates in doublings per hour. Treated {treated}, matched control {control}."
    suffix = " Input SHA-256 " + digest
    if report["status"] == "partial":
        return [_unknown(name, reason + " Incomplete well fits." + suffix, endpoint)]
    if treated == control:
        return [_unknown(name, reason + " Equal medians." + suffix, endpoint)]
    detail = " Lower treated rate." if treated < control else " Higher treated rate."
    return [_decision(name, treated < control, "approved", reason + detail + suffix, endpoint)]


def _copairs(report: Mapping, example: str | None) -> list[dict]:
    """Judge only whether the measured profiles retrieve all repeats ahead of other treatments."""
    from rfproteina.disease.catalogue_assays import copairs_values

    if (not _matched_table(report, example, "copairs", "profiles_file", "profiles_sha256")
            or not (values := copairs_values(report))):
        return []
    name = report["candidate_id"]
    fields = [name, report["manifest_sha256"], report["profiles_sha256"], values]
    digest = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    total = values["candidate_profiles"]
    score = values["mean_average_precision"]
    count = values["perfect_profiles"]
    endpoint = "perfect_replicate_retrieval"
    reason = f"Cross-plate retrieval only. {count} of {total} profiles ranked every repeat first. mAP = {score}."
    suffix = " Input SHA-256 " + digest
    if report["status"] == "partial":
        return [_unknown(name, reason + " Incomplete coverage." + suffix, endpoint)]
    if values["tied_profiles"]:
        return [_unknown(name, reason + " A repeat tied with another treatment." + suffix, endpoint)]
    return [_decision(name, count == total and score == 1, "approved", reason + suffix, endpoint)]


def _pybmds(report: Mapping, example: str | None) -> list[dict]:
    """Score only the EPA logistic goodness-of-fit diagnostic for this recorded endpoint."""
    from rfproteina.disease.catalogue_reference import pybmds_values

    if (not _matched_table(report, example, "pybmds", "dataset", "dataset_sha256")
            or report.get("status") != "reported" or not (values := pybmds_values(report))):
        return []
    name = report["candidate_id"]
    fields = [name, report["manifest_sha256"], report["dataset_sha256"], report["provider_version"], values]
    digest = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    p = values["goodness_of_fit_p_value"]
    detail = f"Logistic fit only. Goodness-of-fit p = {p} ({'at least' if p >= 0.1 else 'below'} 0.10)."
    return [_decision(name, p >= 0.1, "approved", f"{detail} Input SHA-256 {digest}", "logistic_goodness_of_fit")]


def _tcplfit2(report: Mapping, example: str | None) -> list[dict]:
    """Interpret a supplied binary call only for the assay with an approved direction."""
    from rfproteina.disease.catalogue_assays import tcplfit2_values

    name, inputs = report.get("candidate_id"), report.get("input_sha256")
    if (report.get("method") != "tcplfit2" or report.get("operation") != "native_result_reader"
            or report.get("status") != "reported" or "blocker" in report or report.get("candidate_scope_unverified")
            or not _identifier(name) or report.get("example_id", name) != name
            or (example is not None and name != example)
            or not isinstance(inputs, Mapping) or inputs.keys() != {"result_file"}
            or any(not isinstance(h, str) or not re.fullmatch("[0-9a-f]{64}", h)
                   for h in (report.get("manifest_sha256"), inputs["result_file"]))
            or not (values := tcplfit2_values(report))):
        return []
    call = values["source_activity_call"]
    passed = None
    if values["assay_id"] != "TOX21_ERa_BLA_Agonist_ratio":
        reason = "No pass or fail rule for this assay."
    elif call == "unknown":
        reason = "No binary activity call (hitb) was supplied."
    else:
        passed = call == "inactive"
        reason = "TOX21_ERa_BLA_Agonist_ratio only. Inactive passes and active fails."
    fields = [name, report["manifest_sha256"], inputs["result_file"], values]
    digest = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    reason += f" Source call {call}, hitcall {values['hitcall']}. Input SHA-256 {digest}"
    return [_decision(name, passed, "none" if passed is None else "approved", reason, "source_activity")]


def _biogen_solubility(report: Mapping, example: str | None) -> list[dict]:
    """Retain an exact pH 6.8 lookup as a measurement, including zero and qualified bounds."""
    from rfproteina.disease import catalogue_chemistry

    name, compound = report.get("candidate_id"), report.get("internal_id")
    inputs = report.get("input_sha256")
    value, relation = report.get("log10_solubility"), report.get("relation")
    numeric = (type(value) is int and value.bit_length() <= 63) or (type(value) is float and math.isfinite(value))
    if (report.get("method") != "biogen_solubility" or report.get("operation") != "native_result_reader"
            or report.get("status") != "reported" or "blocker" in report or report.get("candidate_scope_unverified")
            or not _identifier(name) or report.get("example_id", name) != name
            or (example is not None and name != example)
            or not isinstance(compound, str) or not re.fullmatch("Mol[1-9][0-9]{0,3}", compound)
            or int(compound[3:]) > 3521
            or not isinstance(inputs, Mapping) or inputs.keys() != {"dataset_file", "ligand_candidates.tsv"}
            or inputs["dataset_file"] != catalogue_chemistry._BIOGEN_SHA256
            or report.get("reference_sha256") != inputs["dataset_file"]
            or any(not isinstance(h, str) or not re.fullmatch("[0-9a-f]{64}", h)
                   for h in (report.get("manifest_sha256"), *inputs.values()))
            or report.get("solubility_ph") != 6.8 or report.get("unit") != "log10(ug/mL)"
            or relation not in ("=", "<", "<=", ">", ">=") or not numeric):
        return []
    fields = [name, compound, report["manifest_sha256"], dict(inputs)]
    digest = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    reason = f"Measurement only. Biogen {compound} solubility {relation} {value} log10(ug/mL) at pH 6.8."
    reason += f" Input SHA-256 {digest}"
    return [_unknown(name, reason, "solubility_ph68")]


def _msbuddy(report: Mapping, example: str | None) -> list[dict]:
    """Use the v1.4 individual 5% rule for the first formula only, independent of nomination rank."""
    from rfproteina.disease.catalogue_chemistry import msbuddy_values

    name = report.get("candidate_id")
    if (not _identifier(name) or (example is not None and name != example)
            or report.get("example_id", name) != name or not (values := msbuddy_values(report))):
        return []
    endpoint = "top_formula_confidence"
    version = report["producer_version_supplied"]
    if version not in ("1.4.0", "1.4.1"):
        return [_unknown(name, "The individual 5% check requires msbuddy 1.4.0 or 1.4.1", endpoint)]
    error = values.get("top_formula_estimated_fdr")
    if error is None:
        return [_unknown(name, "The first formula has no estimated error", endpoint)]
    # Bind the verdict to this spectrum, its full ranking and the original nomination on replay.
    fields = [name, version, report["manifest_sha256"], dict(report["input_sha256"]), values]
    digest = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    reason = f"Top formula {values['ranked_formulas'][0]}, estimated error {error} (maximum 0.05)."
    reason += f" Input SHA-256 {digest}"
    return [_decision(name, error <= 0.05, "published", reason, endpoint)]


def _dssp4(report: Mapping, example: str | None) -> list[dict]:
    """Score only coverage of observed positions in a completed DSSP table."""
    from rfproteina.disease import dssp_coverage

    if not _matched_table(report, example, "dssp4", "structure", "structure_sha256"):
        return []
    if not dssp_coverage.values(report):
        return _descriptive(report, example, "DSSP position coverage could not be verified")
    total, found = report["observed_count"], report["residue_count"]
    unassigned = report["assignment_counts"].get("unassigned", 0)
    digest = hashlib.sha256((report["manifest_sha256"] + report["coverage_sha256"]).encode()).hexdigest()
    proof = " ".join(digest[i:i + 16] for i in range(0, 64, 16))
    reason = (f"DSSP file coverage only. Reported {found}/{total} observed positions, including "
              f"{unassigned} unassigned. All positions required. Input SHA-256 {proof}")
    return [_decision(report["candidate_id"], found == total, "approved", reason, "dssp4_position_coverage")]


def _usalign(report: Mapping, example: str | None) -> list[dict]:
    """US-align protocol Box 1. Use the nominated reference length for the protein topology check."""
    name = report.get("candidate_id")
    reference = report.get("reference_id")
    inputs = report.get("input_sha256")
    if (report.get("method") != "usalign" or report.get("operation") != "compute"
            or report.get("status") != "reported" or "blocker" in report or report.get("candidate_scope_unverified")
            or not _identifier(name) or report.get("example_id", name) != name
            or (example is not None and example != name)
            or not _identifier(reference) or len(reference) > 160
            or not isinstance(inputs, Mapping) or inputs.keys() != {"structure", "reference"}
            or report.get("query_sha256") != inputs["structure"]
            or report.get("reference_sha256") != inputs["reference"]
            or any(not isinstance(value, str) or not re.fullmatch("[0-9a-f]{64}", value)
                   for value in (report.get("manifest_sha256"), *inputs.values()))):
        return []
    aligned, rmsd = report.get("aligned_length"), report.get("rmsd_angstrom")
    if (type(aligned) is not int or aligned <= 0 or type(rmsd) not in (int, float)
            or not 0 <= rmsd < math.inf):
        return []
    for side in ("query", "reference"):
        chain = report.get(side + "_chain")
        length = report.get(side + "_length")
        coverage = report.get(side + "_coverage")
        score = report.get(side + "_tm_score")
        if (not isinstance(chain, str) or not re.fullmatch("[A-Za-z0-9_]{1,16}", chain)
                or type(length) is not int or not max(aligned, 3) <= length < 2**63
                or type(coverage) not in (int, float) or coverage != aligned / length
                or type(score) not in (int, float) or not 0 <= score <= 1):
            return []
        # Each aligned position contributes at most one. Compact native output rounds to four decimals.
        if score > coverage + 0.00005:
            return []
    endpoint = "reference_tm_score"
    if inputs["structure"] == inputs["reference"] and report["query_chain"] == report["reference_chain"]:
        return [_unknown(name, "The same chain was supplied twice", endpoint)]
    # The two scores describe a single alignment. Do not average them or take the higher score.
    value = report[endpoint]
    reason = (f"Reference TM-score {value} (goal >= 0.5), {aligned}/{report['reference_length']} aligned. "
              f"Query TM-score {report['query_tm_score']}, {aligned}/{report['query_length']} aligned.")
    return [_decision(name, value >= 0.5, "published", reason, endpoint)]


def _molprobity(report: Mapping, example: str | None) -> list[dict]:
    """Use CCTBX 2025.11's own summary goals, never rounded percentages or an aggregate vote."""
    from rfproteina.disease import molprobity_geometry as mp

    samples = report.get("samples")
    if (report.get("method") != mp.METHOD or report.get("model_scope") != mp.MODEL_SCOPE
            or report.get("provider") != mp.PROVIDER or mp.CCTBX_VERSION != "2025.11"
            or report.get("scope") != ("candidate" if example is not None else "run")
            or report.get("candidate_scope_unverified") or "blocker" in report
            or report.get("candidate_id", example) != example or report.get("example_id", example) != example
            or not isinstance(samples, list) or not 1 <= len(samples) <= mp.MAX_MODELS
            or any(type(report.get(key)) is not int for key in ("attempted", "reported", "complete"))
            or report["attempted"] != len(samples) or (example is not None and len(samples) != 1)):
        return []
    decisions = []
    seen = set()
    reported = complete = 0
    for row in samples:
        if not isinstance(row, Mapping):
            return []
        name = row.get("candidate_id")
        if (not mp.molprobity_inputs.valid_candidate_id(name) or name in seen or row.get("example_id", name) != name
                or (example is not None and name != example)):
            return []
        seen.add(name)
        digest = row.get("input_sha256")
        if "input_sha256" in row and (not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{64}", digest)):
            return []
        metrics = row.get("metrics")
        if "metrics" in row:
            if not digest or not isinstance(metrics, Mapping) or metrics.keys() != set(mp.METRICS):
                return []
            for key, item in metrics.items():
                checked = mp.validate_metric(key, item)
                rate = "clashes_per_1000_atoms" if key == "clashscore" else "outlier_percent"
                if checked != item or (rate in checked and type(item[rate]) not in (int, float)):
                    return []
        if row.get("status") == "untested":
            if not isinstance(row.get("blocker"), str) or row["blocker"] not in mp.BLOCKERS:
                return []
            if (metrics is not None) != (row["blocker"] == "molprobity_no_measurements"):
                return []
            if metrics and any(item["status"] != "untested" for item in metrics.values()):
                return []
            decisions.append(_unknown(name, row["blocker"]))
            continue
        if "blocker" in row or not metrics:
            return []
        count = sum(item["status"] == "reported" for item in metrics.values())
        if not count or row.get("status") != ("reported" if count == len(mp.METRICS) else "partial"):
            return []
        reported += 1
        complete += count == len(mp.METRICS)
        for key, limit in (("ramachandran", 2), ("rotamers", 3)):
            item = metrics[key]
            if item["status"] != "reported":
                decisions.append(_unknown(name, item["blocker"], key))
                continue
            total, favored, outliers = item["evaluated"], item["favored"], item["outliers"]
            # These are strict inequalities in ramalyze and rotalyze. Keep each native denominator.
            decisions.append(_decision(name, favored * 100 > 98 * total, "native",
                                       f"{favored}/{total} favored (goal > 98%)", key + "_favored"))
            decisions.append(_decision(name, outliers * 1000 < limit * total, "native",
                                       f"{outliers}/{total} outliers (goal < 0.{limit}%)", key + "_outliers"))
        clash = metrics["clashscore"]
        decisions.append(_unknown(name, clash.get("blocker", "No percentile reference for the raw clashscore"),
                                  "clashscore"))
    if (not reported or reported != report["reported"] or complete != report["complete"]
            or report.get("status") != ("reported" if complete == len(samples) else "partial")):
        return []
    return validated(decisions)


def _pdbcheck(report: Mapping, example: str | None) -> list[dict]:
    """Evaluate attributed native contact categories separately on a complete model."""
    from rfproteina.disease.mcp_api import _pdbcheck_view
    from rfproteina.disease.pdbcheck_screen import PDBCHECK_BARS

    view = _pdbcheck_view(report)
    if view.get("scope") != ("candidate" if example is not None else "run"):
        return []
    samples = view.get("samples", [])
    if example is not None and [row["candidate_id"] for row in samples] != [example]:
        return []
    decisions = []
    for row in samples:
        name = row["candidate_id"]
        if not name:
            continue
        if row["status"] == "untested":
            decisions.append(_unknown(name, row["blocker"]))
            continue
        steric, tight = row["steric"], row["tight"]
        decisions.append(_decision(name, steric <= PDBCHECK_BARS["steric_max"], "program",
                                   f"Steric contact count {steric}. Zero required for this check.", "steric_contacts"))
        reason = f"Tight contact count {tight}. Review close contacts." if tight else "No tight contacts detected."
        decisions.append(_decision(name, True if tight <= PDBCHECK_BARS["tight_max"] else None,
                                   "none" if tight else "program", reason, "tight_contacts"))
        decisions.append(_unknown(name, f"Polar contact count {row['polar']}. No acceptance threshold.",
                                  "polar_contacts"))
        decisions.append(_unknown(name, f"Carbon contact count {row['carbon']}. No acceptance threshold.",
                                  "carbon_contacts"))
    return validated(decisions)


def _bond_angle(report: Mapping, example: str | None) -> list[dict]:
    """Evaluate the calibrated restraint criterion separately from CCD deviations."""
    from rfproteina.disease.bond_angle_screen import CALIBRATION_BARS, CALIBRATION_METHOD
    from rfproteina.disease.mcp_api import _bond_angle_view

    view = _bond_angle_view(report)
    if view.get("scope") != ("candidate" if example is not None else "run"):
        return []
    samples = view.get("samples", [])
    if example is not None and [row["candidate_id"] for row in samples] != [example]:
        return []
    decisions = []
    for row in samples:
        name = row["candidate_id"]
        if not name:
            continue
        if row["status"] == "untested":
            decisions.append(_unknown(name, row["blocker"], "bond_angle_deviation"))
        else:
            mean = row["mean_absolute_deviation_deg"]
            measured, total = row["measured_angle_count"], row["angle_count"]
            reason = (f"Mean absolute deviation {mean:.6g} degrees across {measured} of {total} angles. "
                      "No acceptance threshold.")
            decisions.append(_unknown(name, reason, "bond_angle_deviation"))
        calibrated = row.get("calibrated")
        if not isinstance(calibrated, Mapping):
            continue
        if calibrated["status"] == "reported":
            outliers = calibrated["outlier_count"]
            total = calibrated["measured_angle_count"]
            limit = CALIBRATION_BARS["outlier_abs_z_max"]
            reason = (f"CCTBX geostd recorded {outliers} of {total} measured angles with |Z| > {limit:g}. "
                      "Zero outliers required for the local geometry criterion.")
            decisions.append(_decision(name, outliers <= CALIBRATION_BARS["outlier_count_max"],
                                       "program", reason, CALIBRATION_METHOD))
        elif calibrated["status"] == "partial":
            reason = (f"CCTBX geostd measured {calibrated['measured_angle_count']} of {calibrated['angle_count']} "
                      "angles measured. Complete reference coverage is required for a verdict.")
            decisions.append(_unknown(name, reason, CALIBRATION_METHOD))
        else:
            decisions.append(_unknown(name, calibrated["blocker"], CALIBRATION_METHOD))
    return validated(decisions)


def _stereochemistry(report: Mapping, example: str | None) -> list[dict]:
    """Report agreement with a reference separately for each measured feature category."""
    from rfproteina.disease.screen_inventory import stereochemistry_observations

    checks = stereochemistry_observations(report)
    if example is not None and {name for name, _ in checks} != {example}:
        return []
    decisions = []
    for (name, endpoint), (value, maximum) in checks.items():
        if value == maximum:
            decisions.append(_decision(name, True, "program", "All assessed features match the reference", endpoint))
        elif value == 0:
            decisions.append(_decision(name, False, "program", "No assessed features match the reference", endpoint))
        else:
            decisions.append(_unknown(name, "Partial agreement has no acceptance rule", endpoint))
    return validated(decisions)


def _exact_lookup(method: str, name: str, sample: Mapping) -> list[dict]:
    from rfproteina.disease import combinations, ligand_safety, octant

    results = []
    read = octant.octant_readings if method == "octant" else ligand_safety.bindingdb_readings
    for axis, opinion in read(sample):
        value = opinion["value_nm"]
        state = combinations.ligand_states({axis: value})[axis]
        if method == "octant":
            endpoint = f"{axis} IC50 · OpenADMET Octant"
        else:
            study = opinion["study"] + "\0" + opinion["curation"]
            group = hashlib.sha256(study.encode("utf-8")).hexdigest()[:12]
            endpoint = f"{axis} {opinion['standard_type']} · BindingDB · {group}"
        count = opinion["n_values"]
        reason = (f"Study median {value:g} nM from {count} exact reading{'s' if count != 1 else ''}. "
                  f"Panel {state} at the program threshold of {combinations.panel_cut(axis):g} nM")
        results.append(_decision(name, state == combinations.CLEAR, "program", reason, endpoint))
    return results or [_unknown(name, "Unverified exact measurement or study attribution")]


def _chembl_panel(report: Mapping, example: str | None) -> list[dict]:
    from rfproteina.disease import chembl_panel, combinations

    decisions = []
    for row in chembl_panel.readings(report, example):
        name, endpoint = row["candidate_id"], row["endpoint"]
        if any(r["flags"] for r in row["readings"]):
            decisions.append(_unknown(name, "ChEMBL marked a possible duplicate or validity concern", endpoint))
            continue
        axis = chembl_panel.AXES[row["target_chembl_id"]]
        value = row["value"]
        state = combinations.ligand_states({axis: value})[axis]
        reason = (f"ChEMBL assay median {value} nM from {len(row['readings'])} exact "
                  f"reading{'s' if len(row['readings']) != 1 else ''}. "
                  f"Panel {state} at the program threshold of {combinations.panel_cut(axis):g} nM")
        decisions.append(_decision(name, state == combinations.CLEAR, "program", reason, endpoint))
    return validated(decisions)


def _scscore(report: Mapping, example: str | None) -> list[dict]:
    """Keep the full score and any comparison rank as measurements, including ties."""
    from rfproteina.disease import scscore

    samples = scscore.checked_samples(report, example)
    if not samples:
        return []
    # The same score and rank can occur in a different comparison. Bind every
    # saved result to all the named members, including incomplete observations.
    fields = ("candidate_id", "compound_id", "status", "scscore", "comparison_rank")
    members = [[row.get(key) for key in fields] for row in samples]
    size = report["comparison_size"]
    digest = hashlib.sha256(json.dumps([report["scope"], size, members]).encode()).hexdigest()
    rows = []
    for sample in samples:
        detail = "No SCScore available for this member."
        if sample["status"] == "scored":
            detail = f"Measurement only. SCScore {sample['scscore']} on a scale of 1 to 5."
            if "comparison_rank" in sample:
                detail += f" Comparison rank {sample['comparison_rank']} of {size}."
        rows.append(_unknown(sample["candidate_id"], f"{detail} Input SHA-256 {digest}", scscore.ENDPOINT))
    return validated(rows)


def _fastsolv(report: Mapping, example: str | None) -> list[dict]:
    """Keep the log solubility and member spread separate for every nominated condition."""
    from rfproteina.disease import fastsolv

    if (type(report.get("ensemble_members")) is not int or report != fastsolv.report_view(report)
            or not report.get("candidates")):
        return []
    candidates = report["candidates"]
    if example is not None and (report["scope"] != "candidate_table" or len(candidates) != 1
                                or candidates[0]["candidate_id"] != example):
        return []
    readings = []
    by_graph = {}
    for row in candidates:
        name = row["candidate_id"]
        if row["status"] == "untested":
            readings.append(_unknown(name, "Outside the supported fastsolv input scope."))
            continue
        digest, predictions = row["candidate_sha256"], row["predictions"]
        if by_graph.setdefault(digest, predictions) != predictions:
            return []
        # Preserve every hash digit on replay. Short groups avoid accidental sequence redaction.
        input_id = " ".join(digest[i:i + 16] for i in range(0, len(digest), 16))
        for prediction in predictions:
            # Rounding here would merge distinct requested temperatures on replay.
            endpoint = f"{prediction['solvent']} at {float(prediction['temperature_k'])} K"
            reason = (
                f"Measurement only. Predicted log S {prediction['log_s']}, four-model SD "
                f"{prediction['ensemble_sd']} in log10(mol/L). Input SHA-256 {input_id}."
            )
            readings.append(_unknown(name, reason, endpoint))
    return validated(readings)


def _crest(report: Mapping, example: str | None) -> list[dict]:
    """Keep the reported count and energy range specific to this nominated ensemble."""
    from rfproteina.disease import crest

    view = crest.decision_view(report)
    if not view or (example is not None and view["candidate_id"] != example):
        return []
    rows = view["conformers"]
    # Bind even intermediate energies to replay without exporting any coordinates.
    digest = hashlib.sha256(json.dumps(view, sort_keys=True, allow_nan=False).encode()).hexdigest()
    fingerprint = " ".join(digest[i:i + 16] for i in range(0, len(digest), 16))
    reason = (
        f"Measurement only. Entries retained {len(rows)}, rejected {view['rejected_conformers']}, "
        f"omitted {view['omitted_conformers']}. Minimum {rows[0]['energy_hartree']} Hartree. "
        f"Energy span {rows[-1]['relative_energy_kcal_mol']} kcal/mol. Input SHA-256 {fingerprint}"
    )
    return validated([_unknown(view["candidate_id"], reason, crest.ENDPOINT)])


def _openfe(report: Mapping, example: str | None) -> list[dict]:
    """Judge repeat direction only, never the desirability of either ligand."""
    from rfproteina.disease import openfe_results

    name, result = report.get("candidate_id"), report.get("result")
    if (report.keys() != {"method", "candidate_id", "status", "result"}
            or report["method"] != "openfe" or report["status"] != "reported"
            or not _identifier(name) or (example is not None and example != name) or not isinstance(result, dict)):
        return []
    counts = openfe_results.repeat_counts(result)
    if counts is None or not all(_identifier(value) for value in result["edge"].values()):
        return []
    endpoint = "openfe_repeat_direction"
    if name not in result["edge"].values():
        return [_unknown(name, "Candidate ID does not identify either ligand in this comparison", endpoint)]
    negative, positive, ties = counts
    passed = None
    if result["uncertainty"] is None:
        detail = "Insufficient repeats in one or both phases."
    elif ties:
        detail = "An exact tie leaves direction undecided."
    else:
        passed = not (negative and positive)
        detail = "All signs agree." if passed else "Both signs occur."
    digest = hashlib.sha256(json.dumps(report, sort_keys=True, allow_nan=False).encode()).hexdigest()
    fingerprint = " ".join(digest[i:i + 16] for i in range(0, len(digest), 16))
    spread = "unknown" if result["uncertainty"] is None else format(result["uncertainty"], ".8g")
    reason = (f"OpenFE repeat direction. {negative} negative, {positive} positive, {ties} tied. {detail} "
              f"DDG (B minus A) {result['ddg_b_minus_a']:.8g} kcal/mol, uncertainty {spread}. "
              f"Input SHA-256 {fingerprint}")
    return validated([_decision(name, passed, "approved" if passed is not None else "none", reason, endpoint)])


def _espsim(report: Mapping, example: str | None) -> list[dict]:
    """Check the sign of the raw Carbo overlap for this ordered pair of prealigned files."""
    from rfproteina.disease import espsim

    name, reference = report.get("candidate_id"), report.get("reference_id")
    if (not _identifier(name) or not _identifier(reference) or (example is not None and name != example)
            or report != espsim.report_view(report)
            or report.get("candidate_sha256") == report.get("reference_sha256")):
        return []
    # Keep the two input hashes bound to the saved decision, even if a name is reused.
    pair = hashlib.sha256(bytes.fromhex(report["candidate_sha256"] + report["reference_sha256"])).hexdigest()[:16]
    endpoint = "electrostatic_agreement"
    context = f"Reference {reference} (pair {pair})."
    if "shape_tanimoto" in report:
        context += f" Shape {report['shape_tanimoto']}."
    score = report.get("electrostatic_carbo")
    if score is None:
        return [_unknown(name, f"Carbo unavailable. {context}", endpoint)]
    if score == 0:
        return [_unknown(name, f"Carbo {score} has no sign. {context}", endpoint)]
    sign = "positive" if score > 0 else "negative"
    reason = f"Carbo {score} ({sign}). {context}"
    return [_decision(name, score > 0, "approved", reason, endpoint)]


def _spyrmsd(report: Mapping, example: str | None) -> list[dict]:
    """TEMPL, Pose Assessment (doi:10.1021/acs.jcim.5c01985). Only the pose recovery comparison."""
    from rfproteina.disease import spyrmsd_pose

    results = []
    for row in spyrmsd_pose.reported_controls(report, example):
        name = row["candidate_id"]
        if row["pose_sha256"] == row["reference_sha256"]:
            results.append(_unknown(name, "Pose and reference have identical file content", spyrmsd_pose.ENDPOINT))
            continue
        rmsd = row["rmsd_angstrom"]
        reason = f"Symmetry-corrected heavy-atom RMSD {rmsd} angstrom. Pose recovery requires at most 2 angstrom"
        results.append(_decision(name, rmsd <= 2.0, "published", reason, spyrmsd_pose.ENDPOINT))
    return validated(results)


def _supplied_panel(report: Mapping) -> list[dict]:
    """Present the reader's existing, qualified judgments without adding a combined panel vote."""
    from rfproteina.disease.toxicology import attributed_readings

    decisions = []
    for axis, row in attributed_readings(report):
        identity = (row["method"], row["assay_source"], row["endpoint"], row.get("assay_id", ""))
        group = hashlib.sha256("\0".join(identity).encode("utf-8")).hexdigest()[:12]
        endpoint = f"{axis} {row['endpoint']} · {row['method']} · {group}"
        reading = f"{row.get('qualifier', '')}{row['measurement']:g} nM"
        reason = f"Panel {row['state']} at {reading} against the program threshold of {row['threshold']:g} nM"
        decisions.append(_decision(report["candidate_id"], row["state"] == "clear", "program", reason, endpoint))
    return validated(decisions)


def _ccd_geometry(report: Mapping, example: str | None) -> list[dict]:
    """Bond coverage determines whether a mean is interpretable, never whether it passes."""
    from rfproteina.disease.screen_inventory import ccd_observations

    groups = ccd_observations(report)
    if example is not None and {name for name, _ in groups} != {example}:
        return []
    decisions = []
    for (name, group), (mean, measured, total) in groups.items():
        reading = f"CCD mean relative error {mean:.6g}" if mean is not None else "No CCD mean relative error"
        reason = "Incomplete coverage" if measured < total else "No applicable acceptance rule"
        detail = f"{reading} over {measured}/{total} bonds. {reason}"
        decisions.append(_unknown(name, detail, group + "_mean_rel_error"))
    return validated(decisions)


_DELPHI_PSR_MINIMUM = 0.85


def _delphi_classes(report: Mapping, example: str | None) -> list[dict]:
    """Apply the approved project cutoff to the raw v4 score, leaving the run verdict alone."""
    from rfproteina.disease import delphi_inputs, delphi_psr
    from rfproteina.disease.mcp_api import _delphi_view

    pairs = report.get("pairs")
    if (not isinstance(pairs, list) or not 1 <= len(pairs) <= delphi_inputs.MAX_ROWS
            or report.get("scope") != ("candidate" if example is not None else "run")
            or not all(isinstance(p, dict) and delphi_inputs.valid_candidate_id(p.get("candidate_id")) for p in pairs)):
        return []
    names = [p["candidate_id"] for p in pairs]
    if len(set(names)) != len(names) or (example is not None and names != [example]):
        return []

    # Projection intentionally repairs inconsistent counts for advisory display.
    # A class needs the original receipt to agree with that projection exactly.
    endpoint = delphi_psr.ENDPOINT
    if (type(report.get("attempted")) is not int or type(report.get("predicted")) is not int
            or report.get("status") not in ("predicted", "partial") or "blocker" in report
            or not {"input_sha256", "corpus_provenance", "provider"} <= report.keys()
            or report != _delphi_view(report)):
        return [_unknown(name, _INCOMPLETE, endpoint) for name in names]
    evidence = json.dumps(dict(report), sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    digest = hashlib.sha256(evidence).hexdigest()
    stamp = " ".join(digest[i:i + 16] for i in range(0, 64, 16))
    results = []
    for pair in pairs:
        name = pair["candidate_id"]
        if pair["status"] != "predicted":
            results.append(_unknown(name, _INCOMPLETE, endpoint))
            continue
        score = float(pair[delphi_psr.VALUE_FIELD])
        reason = (f"DELPHI v4 model flag only. PSR pass-class score {score!r}. "
                  f"The project requires a score of at least {_DELPHI_PSR_MINIMUM}. "
                  f"No measured assay result. Input SHA-256 {stamp}")
        results.append(_decision(name, score >= _DELPHI_PSR_MINIMUM, "approved", reason, endpoint))
    return validated(results)


def _descriptive(report: Mapping, example: str | None, reason: str = _NEEDS) -> list[dict]:
    """Name only candidates actually present in the receipt. A cohort summary has no individual result."""
    if report.get("candidate_scope_unverified"):
        return []
    for key in ("samples", "observations", "inputs", "candidates", "molecules", "comparisons"):
        if isinstance(report.get(key), list):
            rows = report[key]
            break
    else:
        rows = [report]
    results = {}
    for row in rows:
        if not isinstance(row, Mapping):
            continue
        name = row.get("candidate_id", row.get("example_id"))
        if not _identifier(name) or (example is not None and name != example):
            continue
        if row.get("blocker") or row.get("status") in ("untested", "failed", "invalid"):
            results[name] = _unknown(name, _INCOMPLETE)
        else:
            results.setdefault(name, _unknown(name, reason))
    return list(results.values())


def refold_rows(method: str, summary: Mapping | None, example: str | None = None) -> list[dict]:
    """Read the existing per-predictor votes, including identity conflicts in the same execution."""
    results = []
    for row in summary["samples"] if summary else ():
        name, vote = row["example_id"], row["votes"][method]
        if not _identifier(name) or (example is not None and example != name):
            continue
        if vote == "untested":
            conflict = row.get("blocker") == "conflicting_design_identity"
            reason = "Conflicting design identity" if conflict else _INCOMPLETE
            results.append(_unknown(name, reason))
        else:
            results.append(_decision(name, vote == "pass", "program", "Campaign refold thresholds"))
    return results


def evaluate(method: str, measurement: Mapping, *, example: str | None = None) -> list[dict]:
    """Return candidate or endpoint checks without upgrading a missing, aggregate or ambiguous reading."""
    if not isinstance(measurement, Mapping) or (example is not None and not _identifier(example)):
        return []
    if method == "p2rank":
        # The whole run shares one receptor map, even if a saved record adds a candidate ID.
        return []
    if method == "bbbscope":
        return _bbbscope(measurement, example)
    if method == "delphi_psr":
        return _delphi_classes(measurement, example)
    if method == "epa_httk":
        return _httk_inputs(measurement, example)
    if method == "protein_sol":
        return _protein_sol_population(measurement, example)
    if method == "solubility":
        return _supplied_solubility(measurement, example)
    if method == "alchemlyb" and ("alchemtest" in measurement or "export_blocker" in measurement):
        return _alchemtest(measurement, example)
    if method == "bindingdb_chemprop" and ("chemprop_bsep" in measurement or "export_blocker" in measurement):
        return _chemprop_bsep(measurement, example)
    if method == "cath_s95" and ("cath_s95_reference" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import cath_s95_review

        scores = cath_s95_review.readings(measurement, example)
        if not scores:
            return _descriptive(measurement, example, "Incomplete or inconsistent CATH reference labels")
        return [
            _decision(name, passed, "none" if passed is None else "program", reason, cath_s95_review.ENDPOINT)
            for name, (passed, reason) in scores.items()
        ]
    if method == "gearnet" and ("gearnet_reference" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import gearnet_review

        labels = gearnet_review.readings(measurement, example)
        if not labels:
            return _descriptive(measurement, example, "Incomplete or inconsistent GearNet reference labels")
        return [_decision(name, passed, "approved", reason, gearnet_review.ENDPOINT)
                for name, (passed, reason) in labels.items()]
    if method == "contact_surface" and ("contact_surface_reference" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import contact_surface_review

        results = contact_surface_review.readings(measurement, example)
        if not results:
            return _descriptive(measurement, example, "Incomplete or inconsistent contact surface evidence")
        return [_unknown(name, reason, contact_surface_review.ENDPOINT) for name, (_, reason) in results.items()]
    if method == "mmseqs" and ("mmseqs_reference" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import mmseqs_review

        results = mmseqs_review.readings(measurement, example)
        if not results:
            return _descriptive(measurement, example, "Incomplete or inconsistent MMseqs2 reference evidence")
        return [_decision(name, passed, "program", reason, mmseqs_review.ENDPOINT)
                for name, (passed, reason) in results.items()]
    if method == "ensembl_paralog" and ("ensembl_reference" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import ensembl_review

        comparisons = ensembl_review.readings(measurement, example)
        if not comparisons:
            return _descriptive(measurement, example, "Incomplete or unverified Ensembl records")
        return [_unknown(name, reason, ensembl_review.ENDPOINT) for name, reason in comparisons.items()]
    if method == "uniref" and ("uniref_reference" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import uniref_review

        members = uniref_review.readings(measurement, example)
        if not members:
            return _descriptive(measurement, example, "Incomplete or unverified UniRef50 records")
        return [_unknown(name, reason, uniref_review.ENDPOINT) for name, reason in members.items()]
    if method == "plasma_fold" and ("hpa_comparison" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import plasma_fold_review

        compared = plasma_fold_review.readings(measurement, example)
        if not compared:
            return _descriptive(measurement, example, "Incomplete or unverified HPA comparison")
        return [_unknown(name, reason, plasma_fold_review.ENDPOINT) for name, (_, reason) in compared.items()]
    if method in ("dockq", "fnat") and (f"{method}_reference" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import dockq_review, fnat_review

        reviewer, label = (dockq_review, "DockQ") if method == "dockq" else (fnat_review, "Fnat")
        results = reviewer.readings(measurement, example)
        if not results:
            return _descriptive(measurement, example, f"Incomplete or inconsistent {label} reference evidence")
        return [_decision(name, passed, "approved", reason, reviewer.ENDPOINT)
                for name, (passed, reason) in results.items()]
    if method == "foldseek_search" and ("foldseek_tm" in measurement or "export_blocker" in measurement):
        from rfproteina.disease import foldseek_tm_review

        checked = foldseek_tm_review.readings(measurement, example)
        if not checked:
            return _descriptive(measurement, example, "Incomplete or unverified Foldseek TM-score panel")
        return [
            _decision(name, passed, "none" if passed is None else "approved", reason, foldseek_tm_review.ENDPOINT)
            for name, (passed, reason) in checked.items()
        ]
    if method == "bayesherg" and measurement.get("status") == "recorded":
        return _bayesherg(measurement, example)
    if method == "badapple2":
        return _badapple2(measurement, example)
    if method == "scscore":
        return _scscore(measurement, example)
    if method == "fastsolv":
        return _fastsolv(measurement, example)
    if method == "crest":
        return _crest(measurement, example)
    if method == "openfe" and measurement.get("status") != "recorded":
        return _openfe(measurement, example)
    if method == "espsim":
        return _espsim(measurement, example)
    if method == "qupkake":
        return _qupkake(measurement, example)
    if method == "sygma":
        return _sygma(measurement, example)
    if method == "dimorphite_dl":
        # A completed search with no recognized sites retains native status untested.
        return _dimorphite(measurement, example)
    if method == "jazzy":
        # Even an entirely untested batch may contain individual geometry responses.
        return _jazzy(measurement, example)
    if method == "pdbcheck":
        return _pdbcheck(measurement, example)
    if method == "bond_angle":
        return _bond_angle(measurement, example)
    if measurement.get("status") in ("untested", "failed", "inapplicable", "invalid"):
        return []
    if method in ("toxscan", "toxscan_fingerprint_ames"):
        return _toxscan(method, measurement, example)
    if method == "cypstrate":
        return _cypstrate(measurement, example)
    if method == "ligand_caco2":
        return _caco2(measurement, example)
    if method in ("ligand_ames", "ligand_dili", "ligand_microsomal_clearance"):
        return _admet_predictions(method, measurement, example)
    if method == "toxicology_table" and measurement.get("status") != "recorded":
        return _supplied_panel(measurement) if example is None else []
    if method == "chembl_panel" and "activity_export" in measurement:
        return _chembl_panel(measurement, example)
    if method == "spyrmsd":
        return _spyrmsd(measurement, example)
    if method == "stereochemistry":
        return _stereochemistry(measurement, example)
    if method == "ccd_geometry" and measurement.get("metric_cells"):
        return _ccd_geometry(measurement, example)
    if method == "tox21_interference":
        return _tox21(measurement, example)
    if method == "chembl_structure_check":
        return _chembl_molfile(measurement, example)
    if method == "biogen_solubility":
        return _biogen_solubility(measurement, example)
    if method == "tcplfit2":
        return _tcplfit2(measurement, example)
    if method == "copairs":
        return _copairs(measurement, example)
    if method == "thunor":
        return _thunor(measurement, example)
    if method == "pknca":
        return _pknca(measurement, example)
    if method == "pybmds":
        return _pybmds(measurement, example)
    if method == "msbuddy":
        return _msbuddy(measurement, example)
    if method == "dssp4" and ("residue_index" in measurement or "observed_count" in measurement):
        return _dssp4(measurement, example)
    if method == "usalign":
        return _usalign(measurement, example)
    if method == "molprobity_geometry":
        return _molprobity(measurement, example)
    if method == "sequence_diversity":
        return []
    if method in ("clashes", "bond_length", "ligand_composition") and measurement.get("candidate_scope_unverified"):
        return []
    if method in ("clashes", "bond_length", "ligand_composition") and (
        "blocker" in measurement or measurement.get("input_warning")
    ):
        return []
    if method == "clashes" and measurement.get("status") not in ("reported", "partial"):
        return []
    if method == "ligand_alerts" and "samples" not in measurement:
        from rfproteina.disease import ligand_alerts

        if (example is None and measurement.get("method") == ligand_alerts.METHOD
                and not measurement.get("blocker") and "candidate_id" not in measurement):
            return _alerts("run_ligand", measurement)
        return []
    if method in binder_refold_summary.METHODS:
        if measurement.get("status") not in ("reported", "partial"):
            return []
        return refold_rows(method, binder_refold_summary.summarize({method: measurement}), example)
    local = local_screens.BY_KEY.get(method)
    from rfproteina.disease import screen_assays

    physical_examples = ("gravy", "ligand_composition", "bond_length", "clashes")
    sample_methods = (*physical_examples, "posebusters", "ligand_alerts", *screen_assays.EXACT_LOOKUPS)
    if local is None and (method not in sample_methods or measurement.get("status") == "recorded"):
        return _descriptive(measurement, example)

    samples = measurement.get("samples")
    if (measurement.get("method") != method or measurement.get("status") not in ("reported", "partial")
            or not isinstance(samples, list) or not samples or not all(isinstance(row, Mapping) for row in samples)
            or type(measurement.get("attempted")) is not int or measurement["attempted"] != len(samples)
            or (measurement.get("blocker") and measurement["status"] == "reported")):
        return []
    if local:
        if (measurement.get("revision") != local.revision or measurement.get("model") != local.model
                or not local_screen_readings.valid_record(method, measurement)):
            return []
    else:
        count = sum("blocker" not in row for row in samples)
        partial = count < len(samples) or any(row.get("missing_catalogues") for row in samples)
        if (type(measurement.get("measured")) is not int or measurement["measured"] != count
                or (measurement["status"] == "partial") != partial):
            return []
    id_field = "example_id" if method in physical_examples else "candidate_id"
    names = [row.get(id_field) for row in samples]
    if (not all(_identifier(name) for name in names) or (example is not None and names != [example])
            or any(row.get("example_id", name) != name or row.get("candidate_id", name) != name
                   for row, name in zip(samples, names, strict=True))
            or (measurement.get("candidate_id") is not None and names != [measurement["candidate_id"]])):
        return []
    if method in screen_assays.EXACT_LOOKUPS:
        from rfproteina.disease import ligand_admet, ligand_inputs

        scope = measurement.get("scope")
        if (measurement.get("candidate_scope_unverified") or "blocker" in measurement
                or not ligand_inputs.valid_saved_smiles_scope(scope, samples)
                or (example is not None and scope != "candidate_table")
                or not all(ligand_admet.valid_candidate_id(name) for name in names)):
            return []
        try:
            if measurement.get("lookup_sha256") != screen_assays.lookup_digest(method, scope, samples):
                return []
        except (TypeError, ValueError, OverflowError, RecursionError):
            return []
    decisions = []
    counts = Counter(names)
    seen = set()
    for name, row in zip(names, samples, strict=True):
        if name in seen:
            continue
        seen.add(name)
        if counts[name] != 1 or "blocker" in row or row.get("status", "reported") != "reported":
            decisions.append(_unknown(name, _INCOMPLETE, _BOND_ENDPOINT if method == "bond_length" else None))
        elif method == "aiki_sol":
            decisions.append(_aiki_marginal(measurement, name, row))
        elif method == "metapredict":
            decisions.append(_metapredict(measurement, name, row))
        elif local:
            decisions.extend(_local(method, name, row))
        elif method in screen_assays.EXACT_LOOKUPS:
            decisions.extend(_exact_lookup(method, name, row))
        else:
            decisions.extend(_physical(method, name, row))
    return validated(decisions)


def replay(method: str, measurement: Mapping, saved_decisions: object, *, example: str | None = None) -> list[dict]:
    """Never display an arbitrary saved label, a stale decision or a new rule on an older receipt."""
    rows = validated(saved_decisions)
    if not rows:
        return []
    # An anonymous count may confirm a saved decision, never create a new one.
    if method == "pknca" and isinstance(measurement, Mapping) and "record_count" in measurement:
        fresh = _pknca(measurement, example, projected=True)
    else:
        fresh = evaluate(method, measurement, example=example)
    return fresh if fresh == rows else []


def cli_measurement(screen: Mapping, method: str) -> dict:
    """Locate the selected receipt. Saved observations must never override a fresh calculation."""
    from rfproteina.disease import catalogue_methods, screen_assays, screen_inventory, screen_physical
    from rfproteina.disease.screen_retirement import RETIRED_PREPARED, RETIRED_STRUCTURAL

    selection = screen.get("method_selection")
    if not isinstance(selection, Mapping):
        return {}
    matches = {}
    for key in ("structure_measurements", "prepared_measurements", "recorded_evidence"):
        reports = selection.get(key)
        if isinstance(reports, Mapping) and method in reports:
            matches[key] = reports[method]
    if len(matches) > 1:
        return {}
    if (method in ("chembl_panel", "alchemlyb", "contact_surface", "dockq", "fnat", "mmseqs",
                   "uniref", "ensembl_paralog")
            and "recorded_evidence" not in matches):
        return {}
    if method in screen_physical.METHODS or method in RETIRED_STRUCTURAL or method in binder_refold_summary.METHODS:
        report = matches.get("structure_measurements")
    elif "recorded_evidence" in matches and method in screen_inventory.BY_KEY:
        report = matches["recorded_evidence"]
        if not isinstance(report, dict) or report.get("status") != "recorded":
            return {}
    elif method in screen_assays.FILES or method in catalogue_methods.BY_KEY or method in RETIRED_PREPARED:
        report = matches.get("prepared_measurements")
        if (method in ("bayesherg", "bindingdb_chemprop") and isinstance(report, Mapping)
                and report.get("status") == "recorded"):
            return {}
    else:
        report = None if matches else screen.get(method)
    return report if isinstance(report, dict) else {}


def from_screen(screen: Mapping, *, saved: bool = False) -> dict[str, list[dict]]:
    from rfproteina.disease.screen_retirement import RETIRED_METHOD_IDS
    from rfproteina.disease.screen_selection import METHOD_IDS

    if not isinstance(screen, Mapping):
        return {}
    selection = screen.get("method_selection")
    if not isinstance(selection, Mapping):
        return {}
    selected, attempted = selection.get("selected"), selection.get("attempted")
    decisions = selection.get("candidate_decisions", {})
    skipped = selection.get("skipped", {})
    if (not isinstance(selected, list) or not isinstance(attempted, list)
            or not isinstance(decisions, Mapping) or not isinstance(skipped, Mapping)):
        return {}
    example = selection.get("candidate_id")
    if example is not None and not _identifier(example):
        return {}
    has_refolds = any(m in attempted for m in binder_refold_summary.METHODS)
    refolds = binder_refold_summary.from_screen(screen) if has_refolds else None
    result = {}
    for method in attempted:
        # Revalidate an existing historical decision only against its own receipt.
        # Never produce new decisions for a retired method.
        if not isinstance(method, str) or (method not in METHOD_IDS and not (saved and method in RETIRED_METHOD_IDS)):
            continue
        if (method in skipped or selected.count(method) != 1
                or attempted.count(method) != 1 or (saved and method not in decisions)):
            continue
        report = cli_measurement(screen, method)
        if method in binder_refold_summary.METHODS:
            if report.get("status") not in ("reported", "partial"):
                continue
            rows = refold_rows(method, refolds, example)
        elif saved:
            rows = replay(method, report, decisions[method], example=example)
        else:
            rows = evaluate(method, report, example=example)
        if saved and validated(decisions[method]) != rows:
            continue
        if rows:
            result[method] = rows
    return result


def recorded(screen: Mapping) -> dict[str, list[dict]]:
    return from_screen(screen, saved=True)


def clash_fractions(report: Mapping) -> dict[str, float]:
    """Read unrounded overall fractions only for verified, individually attributable observations."""
    rows = evaluate("clashes", report)
    measured = {r["candidate_id"] for r in rows if r["reason"] == _NEEDS}
    if not measured:
        return {}
    return {r["example_id"]: r[_CLASH_TOTAL] for r in report["samples"] if r["example_id"] in measured}


def display_reason(method: str, row: Mapping, *, clash_fraction: float | None = None) -> str:
    """Explain a validated decision without changing the text required for exact replay."""
    if (method == "dynamics" and row["decision"] == "undecided" and row["basis"] == "none"
            and row["reason"] == _NEEDS and "endpoint" not in row):
        return (
            "Measurement only. Read each fluctuation with its atom selection and frame range. "
            "A backward timestamp can mark a break between recordings. Neither reading sets a pass or fail."
        )
    if (method == "protein_composition" and row["decision"] == "undecided" and row["basis"] == "none"
            and row["reason"] == _NEEDS and "endpoint" not in row):
        return (
            "Measurement only. Counts and calculated mass describe the declared sequence as an unmodified "
            "linear chain. Residues can be counted even when their coordinates are missing."
        )
    if (method == "interface_geometry" and row["decision"] == "undecided" and row["basis"] == "none"
            and row["reason"] == _NEEDS and "endpoint" not in row):
        return (
            "Measurement only. Contact counts and buried area describe the selected chains. "
            "A recorded zero is a measurement. Neither reading determines a pass or fail."
        )
    if (method == "lddt" and row["decision"] == "undecided" and row["basis"] == "none"
            and row["reason"] == _NEEDS and "endpoint" not in row):
        return (
            "Measurement only. Higher lDDT means closer agreement with the reference for the atoms compared. "
            "The program applies no pass/fail cutoff."
        )
    if (method == "foldseek_clustering" and row["decision"] == "undecided" and row["basis"] == "none"
            and row["reason"] == _NEEDS and "endpoint" not in row):
        return (
            "Measurement only. Group size refers to the original batch and clustering settings. "
            "Neither a singleton nor a repeated group determines a pass or fail."
        )
    if method in ("fastsolv", "msbuddy", "biogen_solubility", "tcplfit2", "ligand_composition", "scscore",
                  "pybmds", "copairs", "thunor", "pknca", "crest", "ligand_caco2", "bayesherg", "openfe",
                  "aiki_sol", "metapredict", "protein_sol", "dssp4", "delphi_psr"):
        return row["reason"].partition(" Input SHA-256 ")[0]
    if (method == "clashes" and row["decision"] == "undecided" and row["basis"] == "none"
            and row["reason"] == _NEEDS and "endpoint" not in row):
        reading = "Needs criteria." if clash_fraction is None else f"Fraction of atoms involved {clash_fraction}."
        return (
            f"Measurement only. {reading} The 1.5 Å cutoff identifies close contacts. "
            "The program has no pass/fail limit for the overall fraction of atoms involved."
        )
    return row["reason"]


def prediction_coverage(method: str, rows: list[dict]) -> dict[str, str]:
    """Keep answer rates separate by method and endpoint. A single result has no batch rate."""
    if method == "bbbscope":
        endpoints = ("bbb_prediction",)
    elif method == "ligand_dili":
        endpoints = ("dili_prediction",)
    elif method == "jazzy":
        endpoints = ("jazzy_availability",)
    elif method == "dimorphite_dl":
        endpoints = (_DIMORPHITE_ENDPOINT,)
    elif method == "cypstrate":
        from rfproteina.disease.corpus_provenance import CYPSTRATE_ISOFORMS

        endpoints = tuple(isoform.lower() + "_substrate" for isoform in CYPSTRATE_ISOFORMS)
    else:
        return {}

    rates = {}
    for endpoint in endpoints:
        group = [r for r in rows if r.get("endpoint") == endpoint]
        if len(group) > 1:
            answered = sum(r["decision"] == "pass" for r in group)
            rates[endpoint] = f"{answered}/{len(group)}, {answered / len(group):.1%}"
    return rates


def cypstrate_coverage(rows: list[dict]) -> dict[str, str]:
    return prediction_coverage("cypstrate", rows)


def format_lines(screen: Mapping) -> list[str]:
    """Summarize each endpoint separately. The terminal already shows individual refold votes."""
    lines = []
    for method, rows in recorded(screen).items():
        if method in binder_refold_summary.METHODS:
            continue
        if method == "scscore":
            lines.extend(f"  scscore / {row['candidate_id']} | {display_reason(method, row)}" for row in rows)
            continue
        coverage = prediction_coverage(method, rows)
        fractions = clash_fractions(cli_measurement(screen, method)) if method == "clashes" else {}
        groups = {}
        for row in rows:
            groups.setdefault(row.get("endpoint"), []).append(row)
        for endpoint, group in groups.items():
            label = f"{method} / {endpoint}" if endpoint else method
            if len(group) == 1:
                first = group[0]
                reason = display_reason(method, first, clash_fraction=fractions.get(first["candidate_id"]))
                summary = f"{first['decision']} ({reason})"
            else:
                counts = Counter(row["decision"] for row in group)
                summary = ", ".join(f"{counts[k]} {k}" for k in ("pass", "fail", "undecided") if counts[k])
                if endpoint in coverage:
                    label_kind = "state availability" if method == "dimorphite_dl" else "prediction coverage"
                    summary += f" ({label_kind} {coverage[endpoint]})"
                if fractions:
                    zeros = sum(v == 0 for v in fractions.values())
                    summary += (f" (Measurement only. {zeros} zero and {len(fractions) - zeros} positive. "
                                "There is no pass/fail limit for the overall fraction.)")
                elif all(row["reason"] == _NEEDS for row in group):
                    summary += f" ({display_reason(method, group[0])})"
            lines.append(f"  {label} | {summary}")
    return lines
