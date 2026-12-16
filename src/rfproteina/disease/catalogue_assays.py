"""Optional measurement screens for concentration response, profile retrieval and cell growth."""

from __future__ import annotations

import csv
import hashlib
import io
import math
import re
import statistics
from collections.abc import Callable, Iterator, Mapping, Sequence
from datetime import timedelta
from importlib.metadata import version
from importlib.util import find_spec
from pathlib import Path
from typing import TYPE_CHECKING

from .catalogue_screen import CatalogueScreen, InputError, local_file

if TYPE_CHECKING:
    from numpy import ndarray
    from pandas import DataFrame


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


def _retrieval_counts(
    paired: DataFrame, meta: DataFrame, similarity: Callable[[ndarray], ndarray],
) -> tuple[int, int]:
    """Use the same cosine ranking keys as copairs 0.6.0, before its positive-first tie break."""
    import numpy as np

    plates = meta["plate_id"].to_numpy()
    labels = meta["candidate_id"].to_numpy()
    perfect = tied = 0
    for row in paired.itertuples():
        i = row.Index
        others = np.flatnonzero(plates != plates[i])
        same = labels[others] == labels[i]
        if len(others) != row.n_total_pairs or same.sum() != row.n_pos_pairs:
            raise InputError("The ranked profiles do not match the cross-plate comparisons.")
        # The package ranks float32 (1 - similarity), not unrounded dot products.
        keys = np.float32(1) - similarity(np.column_stack((np.full_like(others, i), others)))
        if not np.isfinite(keys).all():
            raise InputError("A cross-plate similarity was not finite.")
        repeats, comparisons = keys[same], keys[~same]
        if repeats.max() < comparisons.min():
            perfect += 1
        elif np.intersect1d(repeats, comparisons).size:
            tied += 1
    return perfect, tied


def copairs_values(report: Mapping) -> dict:
    """Validate the original, unrounded retrieval measurements before a decision or history projection."""
    condition = report.get("condition_id")
    if (report.get("distance") != "cosine" or report.get("tool_version") != "0.6.0"
            or not isinstance(condition, str) or not condition.strip() or len(condition) > 256):
        return {}
    counts = ("candidate_profiles", "scored_candidate_profiles", "comparison_profiles", "feature_count",
              "perfect_profiles", "tied_profiles")
    if any(type(report.get(k)) is not int for k in counts):
        return {}
    total, scored, other, features, perfect, tied = (report[k] for k in counts)
    if not (1 <= scored <= total and total >= 2 and other > 0 and total + other <= 1024
            and 1 <= features <= 512 and 0 <= tied <= scored and 0 <= perfect <= scored - tied):
        return {}
    values = report.get("profile_average_precisions")
    mean = report.get("mean_average_precision")
    if (not isinstance(values, list) or len(values) != scored
            or any(type(x) not in (float, int) or not 0 < x <= 1 for x in values)
            or type(mean) not in (float, int) or mean != statistics.mean(values)
            or not perfect <= values.count(1) <= perfect + tied
            or report.get("status") != ("reported" if scored == total else "partial")):
        return {}
    return {k: report[k] for k in (
        *counts, "condition_id", "distance", "tool_version", "profile_average_precisions", "mean_average_precision",
    )}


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
        scored, pairs = profile_map.average_precision(
            meta, matrix, pos_sameby=["candidate_id"], pos_diffby=["plate_id"],
            neg_sameby=[], neg_diffby=["candidate_id", "plate_id"], distance="cosine", progress_bar=False,
            return_pairs=True,
        )
    except UnpairedException:
        raise InputError("The selected condition has no usable cross-plate comparison pairs.") from None
    selected = scored[scored["candidate_id"] == manifest["candidate_id"]]
    paired = selected[(selected["n_pos_pairs"] > 0) & (selected["n_total_pairs"] > selected["n_pos_pairs"])]
    values = [_number(v) for v in paired["average_precision"]]
    if not values or any(not 0 <= v <= 1 for v in values):
        raise InputError("No valid candidate retrieval score with both replicate and comparison pairs.")
    perfect, tied = _retrieval_counts(paired, meta, pairs["similarity"])
    return {
        "status": "reported" if len(values) == len(target) else "partial", "condition_id": condition,
        "candidate_profiles": len(target), "scored_candidate_profiles": len(values),
        "comparison_profiles": len(meta) - len(target), "feature_count": len(features),
        "profile_average_precisions": values, "perfect_profiles": perfect, "tied_profiles": tied,
        "profiles_sha256": hashlib.sha256(local_file(directory, manifest["profiles_file"]).read_bytes()).hexdigest(),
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


def _thunor_inputs(directory: Path, manifest: dict) -> tuple[io.StringIO, dict[str, dict[str, int]], str]:
    """Validate the selected wells and controls without fitting growth rates."""
    _thunor_settings(directory, manifest)
    plate, line = manifest["plate_id"], manifest["cell_line"]
    dose = float(manifest["concentration_molar"])
    raw = io.StringIO()
    writer = csv.DictWriter(raw, fieldnames=_COUNTS_COLUMNS, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    identities, timepoints = {}, {}
    control_labels = set()
    wells: dict[str, dict[str, int]] = {"treated": {}, "control": {}}
    for row in _table(directory, manifest, "counts_file", _COUNTS_COLUMNS):
        if row["upid"] != plate:
            continue
        match = re.fullmatch(r"([A-Pa-p])0*([1-9]|1[0-9]|2[0-4])", row["well"])
        if not match:
            raise InputError("Use a Vanderbilt HTS well position within the 16 by 24 plate.")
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
        for key, value in row.items():
            if key in {"time.units", "time.unit", "time_units", "time_unit"} and value.strip().lower() not in {
                "", "h", "hr", "hrs", "hour", "hours",
            }:
                raise InputError("Thunor time values must be in hours.")
            if (key.startswith("drug") and key.endswith(".conc") and key != "drug1.conc"
                    and value and _number(value) != 0):
                raise InputError("Select single-agent treated wells and zero-dose controls.")
            if key != "drug1" and re.fullmatch(r"drug[0-9]+", key) and value.strip() and not row.get(key + ".conc"):
                raise InputError("A second named treatment is missing its concentration.")
        time = _number(row["time"])
        if time < 0 or _number(row["cell.count"]) <= 0:
            raise InputError("DIP rates need positive cell counts at nonnegative times in hours.")
        # Match Thunor's microsecond precision before checking for duplicates.
        try:
            instant = timedelta(hours=time)
        except OverflowError:
            raise InputError("Time exceeds the supported measurement range.") from None
        times = timepoints.setdefault(well, {})
        if instant in times:
            raise InputError("Duplicate measurement for the same plate, well and time.")
        times[instant] = {key: row[key] for key in _COUNTS_COLUMNS}
        if len(times) > 512 or len(timepoints) > 384:
            raise InputError("Supply up to 384 selected wells with at most 512 time points per well.")
        wells["control" if concentration == 0 else "treated"][well] = len(times)
    if not all(wells.values()) or any(len(t) < 2 for t in timepoints.values()):
        raise InputError("Need a treated well and a matched zero-dose control with repeated counts for each.")
    # The treated fit can discard an initial segment. Always supply chronological readings.
    for well in sorted(timepoints):
        writer.writerows(timepoints[well][t] for t in sorted(timepoints[well]))
    raw.seek(0)
    return raw, wells, control_labels.pop()


def _thunor_rates(frame: DataFrame | None, group: str, manifest: dict, wells: dict[str, int]) -> dict[str, float]:
    """A rate belongs to one selected well. A matching number of returned rows alone is insufficient."""
    from thunor.io import PlateMap

    plate = manifest["plate_id"]
    layout = PlateMap(width=24, height=16)
    wanted = {f"{plate}__{layout.well_name_to_id(w)}": w for w in wells}
    rates = {}
    for row in (() if frame is None else frame.reset_index().to_dict("records")):
        well = wanted.pop(row.get("well_id"), None)
        if (well is None or row.get("plate") != plate or row.get("cell_line") != manifest["cell_line"]):
            raise InputError("A fitted well does not match the selected plate, group and cell line.")
        if group == "treated":
            dose = row.get("dose")
            if (row.get("drug") != (manifest["candidate_id"],) or row.get("well_num") != layout.well_name_to_id(well)
                    or not isinstance(dose, tuple) or len(dose) != 1
                    or not math.isclose(_number(dose[0]), float(manifest["concentration_molar"]), rel_tol=1e-14)):
                raise InputError("The fitted treatment or concentration does not match the selected well.")
        rate = row.get("dip_rate")
        if type(rate) in (float, int) and math.isfinite(rate):
            rates[well] = rate
    if not rates:
        raise InputError(f"Thunor did not return valid {group} well rates.")
    return rates


def thunor_values(report: Mapping) -> dict:
    """Reconstruct the two matched medians from the saved per-well observations."""
    if report.get("tool_version") != "0.3.3":
        return {}
    for key in ("plate_id", "cell_line", "control_label"):
        text = report.get(key)
        if (not isinstance(text, str) or len(text) > 256 or not text.isprintable()
                or (key != "control_label" and not text.strip())):
            return {}
    dose = report.get("concentration_molar")
    if type(dose) not in (float, int) or not 0 < dose < math.inf:
        return {}
    fields = ["plate_id", "cell_line", "control_label", "concentration_molar", "tool_version",
              "timepoints_per_well_range", "two_timepoint_wells"]
    lengths = {}
    complete = True
    for group in ("treated", "control"):
        names = [f"{group}_{k}" for k in (
            "wells", "fitted_wells", "timepoints", "well_rates", "median_doublings_per_hour",
        )]
        total, fitted, times, rates, median = (report.get(k) for k in names)
        if (type(total) is not int or type(fitted) is not int or not 1 <= fitted <= total <= 384
                or not isinstance(times, dict) or len(times) != total or lengths.keys() & times.keys()
                or any(not isinstance(w, str) or not re.fullmatch(r"[A-P](?:[1-9]|1[0-9]|2[0-4])", w)
                       or type(t) is not int or not 2 <= t <= 512 for w, t in times.items())
                or not isinstance(rates, dict) or len(rates) != fitted or not rates.keys() <= times.keys()
                or any(type(r) not in (float, int) or not -math.inf < r < math.inf for r in rates.values())
                or type(median) not in (float, int) or not -math.inf < median < math.inf
                or median != statistics.median(rates.values())):
            return {}
        fields.extend(names)
        lengths.update(times)
        complete &= fitted == total
    span = report.get("timepoints_per_well_range")
    if (span != [min(lengths.values()), max(lengths.values())] or any(type(v) is not int for v in span)
            or type(report.get("two_timepoint_wells")) is not int
            or report["two_timepoint_wells"] != sum(t == 2 for t in lengths.values())
            or report.get("status") != ("reported" if complete else "partial")):
        return {}
    return {k: report[k] for k in fields}


def thunor(directory: Path, manifest: dict) -> dict:
    """Calculate per-well DIP rates from matched single-agent Vanderbilt HTS measurements."""
    from thunor.dip import dip_rates
    from thunor.io import PlateFileParseException, read_vanderbilt_hts

    raw, wells, label = _thunor_inputs(directory, manifest)
    lengths = [t for group in wells.values() for t in group.values()]
    plate, line = manifest["plate_id"], manifest["cell_line"]
    dose = float(manifest["concentration_molar"])
    try:
        controls, treated = dip_rates(read_vanderbilt_hts(raw, sep="\t"))
    except (PlateFileParseException, ValueError, KeyError, IndexError, ArithmeticError):
        raise InputError("Thunor could not fit these Vanderbilt HTS measurements.") from None
    output = {
        "status": "reported", "cell_line": line, "plate_id": plate, "concentration_molar": dose,
        "timepoints_per_well_range": [min(lengths), max(lengths)], "two_timepoint_wells": lengths.count(2),
        "tool_version": version("thunor"), "control_label": label,
        "counts_sha256": hashlib.sha256(local_file(directory, manifest["counts_file"]).read_bytes()).hexdigest(),
    }
    for group, frame in (("treated", treated), ("control", controls)):
        rates = _thunor_rates(frame, group, manifest, wells[group])
        if len(rates) != len(wells[group]):
            output["status"] = "partial"
        output[f"{group}_wells"] = len(wells[group])
        output[f"{group}_fitted_wells"] = len(rates)
        output[f"{group}_timepoints"] = wells[group]
        output[f"{group}_well_rates"] = rates
        output[f"{group}_median_doublings_per_hour"] = statistics.median(rates.values())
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
