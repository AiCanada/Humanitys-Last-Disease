"""Optional measurement screens for concentration response, profile retrieval and cell growth."""

from __future__ import annotations

import csv
import io
import math
import re
import statistics
from collections.abc import Iterator, Mapping, Sequence
from importlib.metadata import version
from importlib.util import find_spec
from pathlib import Path

from .catalogue_screen import CatalogueScreen, InputError, local_file


def _table(directory: Path, manifest: dict, field: str, required: Sequence[str]) -> Iterator[dict[str, str]]:
    path = local_file(directory, manifest[field])
    delimiter = {".csv": ",", ".tsv": "\t", ".txt": "\t"}.get(path.suffix.lower())
    if delimiter is None:
        raise InputError("Supply a CSV or tab-delimited TSV/TXT table.")
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter=delimiter, strict=True)
        names = reader.fieldnames or []
        if len(names) != len(set(names)) or not set(required).issubset(names):
            raise InputError("The table is missing required columns or has duplicate column names.")
        for row in reader:
            if None in row or None in row.values():
                raise InputError("A table row has the wrong number of fields.")
            yield row


def _number(value: object) -> float:
    if isinstance(value, bool):
        raise InputError("A finite numeric value is required.")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise InputError("A finite numeric value is required.") from None
    if not math.isfinite(number):
        raise InputError("A finite numeric value is required.")
    return number


def _setting(manifest: dict, name: str) -> str:
    value = manifest.get(name)
    if not isinstance(value, str) or not value.strip() or len(value) > 256:
        raise InputError(f"Supply a nonempty {name} identifier of at most 256 characters.")
    return value


_TCPL_UNITS = ("M", "mM", "uM", "µM", "μM", "nM", "pM")
_TCPL_FITS = ("cnst", "poly1", "poly2", "pow", "hill", "gnls", "exp2", "exp3", "exp4", "exp5")


def _ac50_context(
    method: str, activity: str, hitcall: float, ac50: float | None,
    concentrations: Sequence[float], responses: Sequence[float],
) -> str:
    if method == "cnst" or min(responses) == max(responses):
        ac50_context = "Flat curve. A half-maximal concentration cannot be established."
    elif hitcall == 0:
        ac50_context = "The native continuous hitcall is zero."
    elif ac50 is None:
        ac50_context = "The source supplied no AC50."
    elif not min(concentrations) <= ac50 <= max(concentrations):
        ac50_context = "The fitted AC50 is outside the measured concentration range."
    else:
        ac50_context = "The fitted half-maximal concentration is within the measured range."
    if activity == "inactive" and ac50 is not None:
        ac50_context = (
            "The source classified this series as inactive. This AC50 is a curve parameter only. " + ac50_context
        )
    elif activity == "unknown" and ac50 is not None:
        ac50_context += " The source supplied no binary activity call."
    return ac50_context


def tcplfit2_values(report: Mapping) -> dict:
    """Check a saved fit before projecting its fields or using its supplied activity call."""
    def numeric(value: object) -> bool:
        return (type(value) is int and value.bit_length() <= 63) or (type(value) is float and math.isfinite(value))

    def limits(pair: object) -> bool:
        return isinstance(pair, list) and len(pair) == 2 and all(map(numeric, pair))

    assay, activity = report.get("assay_id"), report.get("source_activity_call")
    fit, score, ac50 = report.get("fit_method"), report.get("hitcall"), report.get("ac50")
    conc, resp = report.get("concentration_range"), report.get("response_range")
    n, distinct = report.get("observations"), report.get("distinct_concentrations")
    above = report.get("observations_over_cutoff")
    if (not isinstance(assay, str) or not 0 < len(assay) <= 256 or not assay.isprintable() or assay.strip() != assay
            or fit not in _TCPL_FITS or activity not in ("active", "inactive", "unknown")
            or not numeric(score) or not 0 <= score <= 1 or not numeric(report.get("response_cutoff"))
            or not all(type(k) is int for k in (n, distinct, above)) or not 2 <= distinct <= n < 2**63
            or not 0 <= above <= n or report.get("concentration_unit") not in _TCPL_UNITS
            or not limits(conc) or not 0 <= conc[0] < conc[1] or not limits(resp) or resp[0] > resp[1]
            or "ac50" not in report or (ac50 is not None and (not numeric(ac50) or ac50 < 0))
            or report.get("ac50_context") != _ac50_context(fit, activity, score, ac50, conc, resp)):
        return {}
    return {k: report[k] for k in (
        "assay_id", "source_activity_call", "fit_method", "hitcall", "observations", "distinct_concentrations",
        "observations_over_cutoff", "response_cutoff", "response_range", "concentration_range", "concentration_unit",
        "ac50", "ac50_context",
    )}


def _tcpl_settings(directory: Path, manifest: dict) -> None:
    _setting(manifest, "assay_id")
    if _setting(manifest, "concentration_unit") not in _TCPL_UNITS:
        raise InputError("Supply the concentration unit used for this curve.")


def _source_activity_call(row: dict[str, str]) -> str:
    """EPA's optional hitb reflects the classification rule chosen by the source analysis."""
    value = row.get("hitb", "").strip()
    if value in {"", "NA", "NaN"}:
        return "unknown"
    # R and numeric CSV serializers can write the same binary value as 0 or 0.0.
    if not re.fullmatch(r"[01](?:\.0+)?", value):
        raise InputError("The source hitb activity call must be 0, 1 or missing.")
    return "active" if value.startswith("1") else "inactive"


def tcplfit2(directory: Path, manifest: dict) -> dict:
    """Read a named, assay-matched row from a native tcplfit2 concRespCore result."""
    _tcpl_settings(directory, manifest)
    assay = manifest["assay_id"]
    required = (
        "name", "assay", "fit_method", "cutoff", "n_gt_cutoff", "hitcall", "ac50",
        "conc", "resp", "rmse", "top_over_cutoff", "errfun",
    )
    rows = [
        r for r in _table(directory, manifest, "result_file", required)
        if r["name"] == manifest["candidate_id"] and r["assay"] == assay
    ]
    if len(rows) != 1:
        raise InputError("Expected one tcplfit2 row matching the candidate name and assay ID.")
    row = rows[0]
    concentrations = [_number(c) for c in row["conc"].split("|")]
    responses = [_number(r) for r in row["resp"].split("|")]
    if (len(concentrations) != len(responses) or min(concentrations) < 0
            or len(set(concentrations)) < 2):
        raise InputError("Expected paired measured responses spanning multiple concentrations.")
    hitcall = _number(row["hitcall"])
    above = _number(row["n_gt_cutoff"])
    if not 0 <= hitcall <= 1 or not above.is_integer() or not 0 <= above <= len(responses):
        raise InputError("The native hitcall or count outside the cutoff is out of range.")
    activity = _source_activity_call(row)
    method = row["fit_method"]
    if method == "none":
        return {"status": "untested", "blocker": "tcplfit2 could not select a fitted model.", "assay_id": assay,
                "source_activity_call": activity,
                "observations": len(responses), "distinct_concentrations": len(set(concentrations))}
    if method not in _TCPL_FITS:
        raise InputError("Unsupported or missing tcplfit2 fit method.")
    ac50 = None if row["ac50"].strip() in {"", "NA", "NaN"} else _number(row["ac50"])
    if ac50 is not None and ac50 < 0:
        raise InputError("The native AC50 concentration must be nonnegative.")
    ac50_context = _ac50_context(method, activity, hitcall, ac50, concentrations, responses)
    return {
        "status": "reported", "assay_id": assay, "fit_method": method, "hitcall": hitcall,
        "source_activity_call": activity,
        "observations": len(responses), "distinct_concentrations": len(set(concentrations)),
        "response_range": [min(responses), max(responses)], "response_cutoff": _number(row["cutoff"]),
        "observations_over_cutoff": int(above), "concentration_range": [min(concentrations), max(concentrations)],
        "concentration_unit": manifest["concentration_unit"], "ac50": ac50, "ac50_context": ac50_context,
    }


_PROFILE_IDS = ("candidate_id", "condition_id", "plate_id", "well_id")


def _copairs_settings(directory: Path, manifest: dict) -> None:
    _setting(manifest, "condition_id")
    features = manifest.get("feature_columns")
    if (not isinstance(features, list) or not 1 <= len(features) <= 512
            or not all(isinstance(x, str) and x.strip() for x in features)
            or len(features) != len(set(features)) or set(features).intersection(_PROFILE_IDS)):
        raise InputError("Supply 1 to 512 distinct numeric feature column names separate from profile identifiers.")


def _copairs_inputs(directory: Path, manifest: dict) -> tuple[list[dict], list[list[float]]]:
    """Validate the selected table without loading the scoring backend."""
    _copairs_settings(directory, manifest)
    features, condition = manifest["feature_columns"], manifest["condition_id"]
    metadata, vectors = [], []
    wells = set()
    for row in _table(directory, manifest, "profiles_file", (*_PROFILE_IDS, *features)):
        if row["condition_id"] != condition:
            continue
        well = (row["plate_id"], row["well_id"])
        if well in wells or not all(row[k].strip() for k in _PROFILE_IDS):
            raise InputError("Each selected profile must identify a distinct plate and well and a treatment.")
        wells.add(well)
        if len(wells) > 1024:
            raise InputError("Use at most 1024 profiles per condition for this pairwise calculation.")
        vector = [_number(row[f]) for f in features]
        norm = math.hypot(*vector)
        if not norm or not math.isfinite(norm):
            raise InputError("Cosine retrieval requires finite, nonzero profile vectors.")
        vectors.append([v / norm for v in vector])
        metadata.append({key: row[key] for key in _PROFILE_IDS})
    plates = {row["plate_id"] for row in metadata if row["candidate_id"] == manifest["candidate_id"]}
    if len(plates) < 2 or len({row["candidate_id"] for row in metadata}) < 2:
        raise InputError("Need candidate replicates on distinct plates and a comparison treatment.")
    if all(vector == vectors[0] for vector in vectors):
        raise InputError("All selected profiles have the same direction; cosine similarity cannot rank them.")
    return metadata, vectors


def copairs(directory: Path, manifest: dict) -> dict:
    """Calculate cross-plate replicate retrieval at one specified assay condition."""
    import numpy as np
    import pandas as pd
    from copairs import map as profile_map
    from copairs.matching import UnpairedException

    metadata, vectors = _copairs_inputs(directory, manifest)
    features, condition = manifest["feature_columns"], manifest["condition_id"]
    meta = pd.DataFrame(metadata, columns=_PROFILE_IDS)
    target = meta[meta["candidate_id"] == manifest["candidate_id"]]
    matrix = np.asarray(vectors)
    try:
        scored = profile_map.average_precision(
            meta, matrix, pos_sameby=["candidate_id"], pos_diffby=["plate_id"],
            neg_sameby=[], neg_diffby=["candidate_id", "plate_id"], distance="cosine", progress_bar=False,
        )
    except UnpairedException:
        raise InputError("The selected condition has no usable cross-plate comparison pairs.") from None
    selected = scored[scored["candidate_id"] == manifest["candidate_id"]]
    paired = selected[(selected["n_pos_pairs"] > 0) & (selected["n_total_pairs"] > selected["n_pos_pairs"])]
    values = [_number(v) for v in paired["average_precision"]]
    if not values or any(not 0 <= v <= 1 for v in values):
        raise InputError("No valid candidate retrieval score with both replicate and comparison pairs.")
    return {
        "status": "reported" if len(values) == len(target) else "partial", "condition_id": condition,
        "candidate_profiles": len(target), "scored_candidate_profiles": len(values),
        "comparison_profiles": len(meta) - len(target), "feature_count": len(features),
        "mean_average_precision": statistics.mean(values), "distance": "cosine", "tool_version": version("copairs"),
    }


_COUNTS_COLUMNS = ("upid", "well", "cell.line", "drug1", "drug1.conc", "drug1.units", "time", "cell.count")


def _thunor_settings(directory: Path, manifest: dict) -> None:
    _setting(manifest, "plate_id")
    _setting(manifest, "cell_line")
    if _number(manifest.get("concentration_molar")) <= 0:
        raise InputError("Supply a positive concentration_molar for treated wells.")
    if "control_label" in manifest and not isinstance(manifest["control_label"], str):
        raise InputError("Supply the exact drug1 label of the zero-dose controls.")


def _thunor_inputs(directory: Path, manifest: dict) -> tuple[io.StringIO, dict[str, int], list[int]]:
    """Validate the selected wells and controls without fitting growth rates."""
    _thunor_settings(directory, manifest)
    plate, line = manifest["plate_id"], manifest["cell_line"]
    dose = float(manifest["concentration_molar"])
    raw = io.StringIO()
    writer = csv.DictWriter(raw, fieldnames=_COUNTS_COLUMNS, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    identities, timepoints = {}, {}
    control_labels = set()
    counts = {"treated": 0, "control": 0}
    for row in _table(directory, manifest, "counts_file", _COUNTS_COLUMNS):
        if row["upid"] != plate:
            continue
        match = re.fullmatch(r"([A-Za-z]{1,2})0*([1-9][0-9]{0,2})", row["well"])
        if not match:
            raise InputError("Use a Vanderbilt HTS alphanumeric well position.")
        well = row["well"] = match[1].upper() + match[2]
        concentration = _number(row["drug1.conc"])
        identity = (row["cell.line"], row["drug1"], concentration, row["drug1.units"])
        if identities.setdefault(well, identity) != identity:
            raise InputError("A well changes cell line, treatment, dose or units between measurements.")
        if row["cell.line"] != line:
            continue
        if concentration == 0:
            if "control_label" in manifest:
                if row["drug1"] != manifest["control_label"]:
                    continue
            elif row["drug1"].lower() not in {"", "control"} and row["drug1"] != manifest["candidate_id"]:
                continue
            control_labels.add(row["drug1"])
            if len(control_labels) > 1:
                raise InputError("Select one zero-dose control group with control_label.")
        elif row["drug1"] != manifest["candidate_id"] or concentration != dose:
            continue
        if row["drug1.units"] != "M":
            raise InputError("Use Vanderbilt HTS molar (M) units for selected wells.")
        if any(value and key.startswith("drug") and key.endswith(".conc") and key != "drug1.conc"
               and _number(value) != 0 for key, value in row.items()):
            raise InputError("Select single-agent treated wells and zero-dose controls.")
        time = _number(row["time"])
        if time < 0 or _number(row["cell.count"]) <= 0:
            raise InputError("DIP rates need positive cell counts at nonnegative times in hours.")
        times = timepoints.setdefault(well, set())
        if time in times:
            raise InputError("Duplicate measurement for the same plate, well and time.")
        times.add(time)
        if len(times) > 512 or len(timepoints) > 384:
            raise InputError("Supply up to 384 selected wells with at most 512 time points per well.")
        if len(times) == 1:
            counts["control" if concentration == 0 else "treated"] += 1
        writer.writerow(row)
    if not all(counts.values()) or any(len(t) < 2 for t in timepoints.values()):
        raise InputError("Need a treated well and a matched zero-dose control with repeated counts for each.")
    raw.seek(0)
    return raw, counts, [len(times) for times in timepoints.values()]


def thunor(directory: Path, manifest: dict) -> dict:
    """Calculate per-well DIP rates from matched single-agent Vanderbilt HTS measurements."""
    from thunor.dip import dip_rates
    from thunor.io import PlateFileParseException, read_vanderbilt_hts

    raw, counts, lengths = _thunor_inputs(directory, manifest)
    plate, line = manifest["plate_id"], manifest["cell_line"]
    dose = float(manifest["concentration_molar"])
    try:
        controls, treated = dip_rates(read_vanderbilt_hts(raw, sep="\t"))
    except (PlateFileParseException, ValueError, KeyError, IndexError, ArithmeticError):
        raise InputError("Thunor could not fit these Vanderbilt HTS measurements.") from None
    output = {
        "status": "reported", "cell_line": line, "plate_id": plate, "concentration_molar": dose,
        "timepoints_per_well_range": [min(lengths), max(lengths)], "two_timepoint_wells": lengths.count(2),
        "tool_version": version("thunor"),
    }
    for group, frame in (("treated", treated), ("control", controls)):
        rates = [] if frame is None else [float(v) for v in frame["dip_rate"].dropna() if math.isfinite(v)]
        if not rates or len(rates) > counts[group]:
            raise InputError(f"Thunor did not return valid {group} well rates.")
        if len(rates) != counts[group]:
            output["status"] = "partial"
        output[f"{group}_wells"] = counts[group]
        output[f"{group}_fitted_wells"] = len(rates)
        output[f"{group}_median_doublings_per_hour"] = statistics.median(rates)
    return output


SCREENS = (
    CatalogueScreen(
        key="tcplfit2", label="EPA tcplfit2 concentration-response result", kinds=("ligand",),
        purpose="Read the fitted activity score for one measured concentration series and assay.",
        operation="native_result_reader", files=("result_file",), installed=lambda: True, measure=tcplfit2,
        requirement="Supply a tcplfit2 concRespCore result with candidate and assay identifiers.",
        validate=_tcpl_settings,
    ),
    CatalogueScreen(
        key="copairs", label="copairs replicate profile retrieval", kinds=("ligand",),
        purpose="Check whether measured profiles from replicate wells resemble each other across plates.",
        operation="compute", files=("profiles_file",), installed=lambda: find_spec("copairs") is not None,
        measure=copairs, requirement="Install copairs and supply matched, numeric well profiles from multiple plates.",
        validate=_copairs_settings,
    ),
    CatalogueScreen(
        key="thunor", label="Thunor Core cell proliferation rate", kinds=("ligand",),
        purpose="Compare measured cell growth in treated wells and zero-dose controls over time.",
        operation="compute", files=("counts_file",), installed=lambda: find_spec("thunor") is not None,
        measure=thunor, requirement="Install Thunor and supply a Vanderbilt HTS single-agent cell count time series.",
        validate=_thunor_settings,
    ),
)
