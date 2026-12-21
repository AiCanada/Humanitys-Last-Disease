"""Descriptive bond-angle deviations from independent wwPDB CCD ideal coordinates."""

from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from importlib.util import find_spec
from io import StringIO
from itertools import combinations
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import molprobity_inputs
from rfproteina.disease.bond_angle_calibration import (
    CALIBRATION_BARS as CALIBRATION_BARS,
)
from rfproteina.disease.bond_angle_calibration import (
    CALIBRATION_BLOCKERS as CALIBRATION_BLOCKERS,
)
from rfproteina.disease.bond_angle_calibration import (
    CALIBRATION_COUNT_FIELDS as CALIBRATION_COUNT_FIELDS,
)
from rfproteina.disease.bond_angle_calibration import (
    CALIBRATION_METHOD as CALIBRATION_METHOD,
)
from rfproteina.disease.bond_angle_calibration import (
    CALIBRATION_REFERENCE_VERSION as CALIBRATION_REFERENCE_VERSION,
)
from rfproteina.disease.bond_angle_calibration import (
    CALIBRATION_SCOPE as CALIBRATION_SCOPE,
)
from rfproteina.disease.bond_angle_calibration import (
    CALIBRATION_Z_FIELDS as CALIBRATION_Z_FIELDS,
)
from rfproteina.disease.bond_angle_calibration import (
    MAX_OUTLIER_DETAILS as MAX_OUTLIER_DETAILS,
)
from rfproteina.disease.bond_angle_calibration import (
    measure_calibration,
)
from rfproteina.disease.bond_angle_calibration import (
    validate_calibration as validate_calibration,
)
from rfproteina.disease.corpus_provenance import declare

if TYPE_CHECKING:
    from gemmi.cif import Block

METHOD_ID = "bond_angle"
METHOD = "wwpdb_ccd_ideal_bond_angle_v1"
MODEL_SCOPE = "whole_model_intracomponent"
MAX_MODELS = molprobity_inputs.MAX_MODELS
MAX_ATOMS = 100_000
MAX_ANGLES = 2_000_000
PROVIDER = {"reference": "wwpdb_ccd_ideal_coordinates", "geometry": "intra_component_heavy_atom_angles",
            "coordinates": "ideal_pdbx", "connectivity": "saved_cif_bond_graph"}
COUNT_FIELDS = ("angle_count", "measured_angle_count", "missing_reference_count", "missing_connectivity_count",
                "unmeasurable_count", "intercomponent_angle_count", "components_without_reference")
DEGREE_FIELDS = ("mean_absolute_deviation_deg", "rms_deviation_deg", "max_absolute_deviation_deg")
BLOCKERS = frozenset({
    *(name.replace("molprobity_", "bond_angle_") for name in molprobity_inputs.BLOCKERS),
    "bond_angle_runtime_unavailable", "bond_angle_provider_failure", "bond_angle_unsupported_model",
    "bond_angle_no_measurements", "bond_angle_angle_limit", "bond_angle_no_eligible_angles",
    "bond_angle_reference_unavailable",
})


class InputError(ValueError):
    """An exact model or its topology was unavailable for angle assessment."""


ComponentKey = tuple[str, str, str, str]
Coordinate = tuple[float, float, float]


@dataclass(frozen=True)
class Site:
    component: ComponentKey
    name: str
    element: str
    coords: Coordinate | None


@dataclass(frozen=True)
class Reference:
    atoms: dict[str, tuple[str, tuple[float, float, float] | None]]
    bonds: dict[tuple[str, str], str]
    angles: dict[tuple[str, str, str], float | None]


def asset_available() -> bool:
    try:
        return all(find_spec(name) is not None for name in ("atomworks", "biotite", "gemmi"))
    except (ImportError, ValueError):
        return False


def _records(block: Block, category: str) -> list[dict]:
    values = block.get_mmcif_category(category)
    fields = tuple(name.casefold() for name in values)
    return [dict(zip(fields, row, strict=True)) for row in zip(*values.values(), strict=True)] if values else []


def _value(row: dict, name: str) -> str:
    value = row.get(name.casefold())
    return value if isinstance(value, str) and value not in {".", "?"} else ""


def _coords(values: Iterable[str | float]) -> Coordinate | None:
    try:
        coord = tuple(float(value) for value in values)
    except (ValueError, TypeError):
        return None
    return coord if len(coord) == 3 and all(map(math.isfinite, coord)) else None


def _angle(a: Coordinate | None, b: Coordinate | None, c: Coordinate | None) -> float | None:
    """Calculate an unsigned angle in degrees, retaining degenerate coordinates as missing."""
    if any(point is None for point in (a, b, c)):
        return None
    u = tuple(x - y for x, y in zip(a, b, strict=True))
    v = tuple(x - y for x, y in zip(c, b, strict=True))
    nu, nv = math.hypot(*u), math.hypot(*v)
    if not (math.isfinite(nu) and math.isfinite(nv) and nu > 0 and nv > 0):
        return None
    cosine = sum((x / nu) * (y / nv) for x, y in zip(u, v, strict=True))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _bond_kind(order: str, aromatic: str) -> str:
    # Aromatic resonance assignments can alternate single/double in the same graph.
    return "AROM" if aromatic == "Y" or order == "AROM" else order


def _triples(bonds: dict, names: set[str]) -> set[tuple[str, str, str]]:
    adjacent = defaultdict(set)
    for a, b in bonds:
        if a in names and b in names:
            adjacent[a].add(b)
            adjacent[b].add(a)
    count = sum(len(neighbors) * (len(neighbors) - 1) // 2 for neighbors in adjacent.values())
    if count > MAX_ANGLES:
        raise InputError("bond_angle_angle_limit")
    return {(a, center, c) for center, neighbors in adjacent.items() for a, c in combinations(sorted(neighbors), 2)}


def _reference(component: str) -> Reference | None:
    """Use the bundled/mirrored CCD only, bypassing mutable custom CCD registry entries."""
    from atomworks.io.utils.ccd import atom_array_from_bundled_ccd_code
    from biotite import DeserializationError, InvalidFileError
    from biotite.structure import BondType

    try:
        array = atom_array_from_bundled_ccd_code(component, coords="ideal_pdbx")
    except (KeyError, ValueError, OSError, RuntimeError, DeserializationError, InvalidFileError):
        return None
    if array is None:
        return None
    atoms = {
        str(name): (str(element).upper(), _coords(coord))
        for name, element, coord in zip(array.atom_name, array.element, array.coord, strict=True)
        if str(element).upper() not in {"H", "D", "T"}
    }
    if not atoms:
        return None
    kinds = {BondType.SINGLE: "SING", BondType.DOUBLE: "DOUB", BondType.TRIPLE: "TRIP", BondType.QUADRUPLE: "QUAD",
             BondType.AROMATIC_SINGLE: "AROM", BondType.AROMATIC_DOUBLE: "AROM", BondType.AROMATIC_TRIPLE: "AROM",
             BondType.AROMATIC: "AROM"}
    bonds = {}
    if array.bonds is None:
        return None
    for i, j, kind in array.bonds.as_array():
        a, b = str(array.atom_name[i]), str(array.atom_name[j])
        if a in atoms and b in atoms:
            bonds[tuple(sorted((a, b)))] = kinds.get(kind, "")
    triples = _triples(bonds, set(atoms))
    return Reference(atoms, bonds, {triple: _angle(*(atoms[name][1] for name in triple)) for triple in triples})


def _reference_digest(references: dict) -> str:
    records = {
        comp: None if ref is None else {
            "atoms": ref.atoms,
            "bonds": [(a, b, order) for (a, b), order in sorted(ref.bonds.items())],
        }
        for comp, ref in references.items()
    }
    payload = json.dumps(records, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(payload).hexdigest()


def _source(raw: bytes) -> tuple[
    dict[int, Site], dict[ComponentKey, dict[str, int]], dict[str, dict[tuple[str, str], str]],
    set[tuple[int, int]], set[ComponentKey],
]:
    """Read exact atom identities, present coordinates, and explicitly saved component topology."""
    import gemmi
    from biotite.structure.io import pdbx

    text = raw.decode("utf-8")
    block = gemmi.cif.read_string(text).sole_block()
    source = _records(block, "_atom_site.")
    if not source:
        raise InputError("bond_angle_structure_invalid")
    if len(source) > MAX_ATOMS:
        raise InputError("bond_angle_input_over_limit")
    if len({_value(row, "pdbx_PDB_model_num") or "1" for row in source}) != 1 or any(
        _value(row, "label_alt_id") for row in source
    ):
        raise InputError("bond_angle_unsupported_model")

    sites = {}
    components = defaultdict(dict)
    component_entities = defaultdict(set)
    entity_types = defaultdict(set)
    for row in _records(block, "_entity_poly."):
        entity_types[_value(row, "entity_id")].add(_value(row, "type").casefold())
    for index, row in enumerate(source):
        chain, comp, name = (_value(row, f"label_{field}") for field in ("asym_id", "comp_id", "atom_id"))
        seq = _value(row, "label_seq_id") or _value(row, "auth_seq_id")
        ins = _value(row, "pdbx_PDB_ins_code")
        element = _value(row, "type_symbol").upper()
        if not all((chain, comp, name, element)):
            raise InputError("bond_angle_structure_invalid")
        if element in {"H", "D", "T"}:
            continue
        occupancy = float(_value(row, "occupancy") or "1")
        if not math.isfinite(occupancy) or not 0 <= occupancy <= 1:
            raise InputError("bond_angle_structure_invalid")
        key = chain, seq, ins, comp
        if name in components[key]:
            raise InputError("bond_angle_unsupported_model")
        coords = _coords(_value(row, f"Cartn_{axis}") for axis in "xyz") if occupancy > 0 else None
        sites[index] = Site(key, name, element, coords)
        components[key][name] = index
        component_entities[key].add(_value(row, "label_entity_id"))

    definitions = defaultdict(dict)
    for row in _records(block, "_chem_comp_bond."):
        code, a, b, order = (_value(row, name) for name in ("comp_id", "atom_id_1", "atom_id_2", "value_order"))
        if not all((code, a, b, order)) or a == b:
            raise InputError("bond_angle_structure_invalid")
        key = tuple(sorted((a, b)))
        kind = _bond_kind(order.upper(), _value(row, "pdbx_aromatic_flag").upper())
        if definitions[code].setdefault(key, kind) != kind:
            raise InputError("bond_angle_unsupported_model")

    # The repository's supported CIF parser supplies polymer and explicitly
    # declared links. Use only its cross-component edges. Intra-component edges
    # must come from the original chem_comp_bond table to count as measured.
    parsed = pdbx.get_structure(pdbx.CIFFile.read(StringIO(text)), model=1, altloc="first",
                                extra_fields=["atom_id"], use_author_fields=False, include_bonds=True)
    if len(parsed) != len(source) or parsed.bonds is None:
        raise InputError("bond_angle_unsupported_model")
    ids = [_value(row, "id") for row in source]
    if len(set(ids)) != len(ids) or any(not name for name in ids) or [str(i) for i in parsed.atom_id] != ids:
        raise InputError("bond_angle_unsupported_model")
    if any(str(parsed.atom_name[index]) != site.name or str(parsed.res_name[index]) != site.component[-1]
           or str(parsed.chain_id[index]) != site.component[0] for index, site in sites.items()):
        raise InputError("bond_angle_unsupported_model")
    cross = set()
    parsed_intra = defaultdict(set)
    for i, j, _ in parsed.bonds.as_array():
        if i not in sites or j not in sites:
            continue
        if sites[i].component != sites[j].component:
            cross.add(tuple(sorted((int(i), int(j)))))
        else:
            parsed_intra[sites[i].component].add(tuple(sorted((sites[i].name, sites[j].name))))
    for component, present in components.items():
        comp = component[-1]
        if comp in definitions:
            expected = {(a, b) for a, b in definitions[comp] if a in present and b in present}
            if parsed_intra[component] != expected:
                # A same-component struct_conn addition or parser omission is
                # outside the exact component graph represented by this method.
                raise InputError("bond_angle_unsupported_model")
    l_protein_components = {
        key for key, identifiers in component_entities.items()
        if len(identifiers) == 1 and "" not in identifiers
        and entity_types[next(iter(identifiers))] == {"polypeptide(l)"}
    }
    return sites, components, definitions, cross, l_protein_components


def _matching_reference(
    triple: tuple[str, str, str], ref: Reference | None, source_bonds: dict, present: dict, sites: dict,
) -> float | None:
    if ref is None or any(
        name not in ref.atoms or ref.atoms[name][0] != sites[present[name]].element for name in triple
    ):
        return None
    a, b, c = triple
    pairs = (tuple(sorted((a, b))), tuple(sorted((b, c))))
    if any(not ref.bonds.get(pair) or ref.bonds[pair] != source_bonds.get(pair) for pair in pairs):
        return None
    return ref.angles.get(triple)


def measure(raw: bytes) -> dict:
    """Compare every eligible original intra-component angle with its CCD ideal reference."""
    from biotite import DeserializationError, InvalidFileError

    try:
        sites, components, definitions, cross, l_protein_components = _source(raw)
    except InputError:
        raise
    except (ValueError, RuntimeError, TypeError, UnicodeError, IndexError, KeyError, OverflowError,
            DeserializationError, InvalidFileError) as exc:
        raise InputError("bond_angle_structure_invalid") from exc
    references = {}
    counts = dict.fromkeys(COUNT_FIELDS, 0)
    deviations = []
    adjacency = defaultdict(set)
    for key, present in components.items():
        comp = key[-1]
        if comp not in references:
            references[comp] = _reference(comp)
        ref = references[comp]
        if ref is None:
            counts["components_without_reference"] += 1
        source_bonds = definitions.get(comp, {})
        observed = _triples(source_bonds, set(present))
        expected = set() if ref is None else {
            triple for triple in _triples(ref.bonds, set(present))
            if all(ref.atoms[name][0] == sites[present[name]].element for name in triple)
        }
        counts["angle_count"] += len(observed | expected)
        if counts["angle_count"] > MAX_ANGLES:
            raise InputError("bond_angle_angle_limit")
        counts["missing_connectivity_count"] += len(expected - observed)
        for triple in observed:
            ideal = _matching_reference(triple, ref, source_bonds, present, sites)
            if ideal is None:
                counts["missing_reference_count"] += 1
                continue
            value = _angle(*(sites[present[name]].coords for name in triple))
            if value is None:
                counts["unmeasurable_count"] += 1
                continue
            deviations.append(abs(value - ideal))
        for a, b in source_bonds:
            if a in present and b in present:
                i, j = present[a], present[b]
                adjacency[i].add(j)
                adjacency[j].add(i)

    intra = {index: len(neighbors) for index, neighbors in adjacency.items()}
    for i, j in cross:
        adjacency[i].add(j)
        adjacency[j].add(i)
    counts["intercomponent_angle_count"] = sum(
        len(neighbors) * (len(neighbors) - 1) // 2 - intra.get(index, 0) * (intra.get(index, 0) - 1) // 2
        for index, neighbors in adjacency.items()
    )
    if counts["intercomponent_angle_count"] > MAX_ANGLES:
        raise InputError("bond_angle_angle_limit")
    counts["measured_angle_count"] = len(deviations)
    result = {**counts, "reference_sha256": _reference_digest(references)}
    if deviations:
        result.update(mean_absolute_deviation_deg=math.fsum(deviations) / len(deviations),
                      rms_deviation_deg=math.sqrt(math.fsum(x * x for x in deviations) / len(deviations)),
                      max_absolute_deviation_deg=max(deviations))
    result["calibrated"] = measure_calibration(sites, components, definitions, l_protein_components, references)
    return result


def validate_measurement(raw: object) -> dict:
    if not isinstance(raw, dict):
        return {}
    result = {field: raw.get(field) for field in COUNT_FIELDS}
    if any(type(value) is not int or not 0 <= value <= MAX_ANGLES for value in result.values()):
        return {}
    count = result["measured_angle_count"]
    if result["angle_count"] != sum(result[field] for field in (
        "measured_angle_count", "missing_reference_count", "missing_connectivity_count", "unmeasurable_count"
    )) or result["components_without_reference"] > MAX_ATOMS:
        return {}
    if not count:
        return {} if any(field in raw for field in DEGREE_FIELDS) else result
    degrees = {field: raw.get(field) for field in DEGREE_FIELDS}
    if any(type(value) not in {int, float} or not 0 <= value <= 180
           for value in degrees.values()):
        return {}
    mean, rms, maximum = (degrees[field] for field in DEGREE_FIELDS)
    tolerance = 1e-9
    if not (mean <= rms + tolerance and rms <= maximum + tolerance and maximum <= mean * count + tolerance):
        return {}
    if count == 1:
        if not (math.isclose(mean, rms, abs_tol=tolerance) and math.isclose(rms, maximum, abs_tol=tolerance)):
            return {}
    else:
        total, squared = mean * count, rms * rms * count
        # A maximum is itself one observation. The others have a minimum sum
        # of squares when equal, and all are bounded above by the maximum.
        minimum = maximum**2 + (total - maximum)**2 / (count - 1)
        upper = total * maximum
        slack = tolerance * max(1.0, squared, minimum, upper)
        if not minimum - slack <= squared <= upper + slack:
            return {}
    return {**result, **degrees}


def measurement_status(values: dict) -> str:
    if not values.get("measured_angle_count"):
        return "untested"
    if any(values[key] for key in ("missing_reference_count", "missing_connectivity_count", "unmeasurable_count",
                                  "components_without_reference")):
        return "partial"
    return "reported"


def screen_run(directory: Path, *, candidate: str | None = None, candidate_key: str | None = None) -> dict:
    run = {"method": METHOD, "model_scope": MODEL_SCOPE, "scope": "run" if candidate is None else "candidate",
           "status": "untested", "attempted": 0, "reported": 0, "complete": 0, "samples": [],
           "corpus_provenance": declare(METHOD)}
    inputs, blocker = molprobity_inputs.resolve_inputs(directory, candidate, candidate_key=candidate_key)
    if blocker:
        return {**run, "blocker": blocker.replace("molprobity_", "bond_angle_")}
    if candidate is not None and any(not model.candidate_id for model in inputs):
        return {**run, "blocker": "bond_angle_candidate_ambiguous"}
    available = asset_available()
    samples = run["samples"]
    reported = complete = 0
    for model in inputs:
        row = {"candidate_id": model.candidate_id, "status": "untested"}
        samples.append(row)
        if model.blocker or model.path is None:
            row["blocker"] = (model.blocker or "molprobity_structure_unreadable").replace("molprobity_", "bond_angle_")
            continue
        if not available:
            row["blocker"] = "bond_angle_runtime_unavailable"
            continue
        try:
            raw = molprobity_inputs.read_structure(model.path)
            row["input_sha256"] = hashlib.sha256(raw).hexdigest()
            observed = measure(raw)
            values = validate_measurement(observed)
            if not values:
                raise InputError("bond_angle_provider_failure")
            calibrated = validate_calibration(observed.get("calibrated"))
        except molprobity_inputs.MolProbityInputError as exc:
            row["blocker"] = str(exc).replace("molprobity_", "bond_angle_")
        except InputError as exc:
            row["blocker"] = str(exc)
        except (ImportError, OSError, ValueError, RuntimeError, TypeError, IndexError, OverflowError):
            row["blocker"] = "bond_angle_provider_failure"
        else:
            status = measurement_status(values)
            row.update(status=status, reference_sha256=observed["reference_sha256"], **values)
            if calibrated:
                row["calibrated"] = calibrated
            if status == "untested":
                if values["missing_reference_count"] or values["components_without_reference"]:
                    row["blocker"] = "bond_angle_reference_unavailable"
                elif not values["angle_count"]:
                    row["blocker"] = "bond_angle_no_eligible_angles"
                else:
                    row["blocker"] = "bond_angle_no_measurements"
            else:
                reported += 1
                complete += status == "reported"
    run.update(attempted=len(samples), reported=reported, complete=complete)
    if reported:
        run.update(status="reported" if complete == len(samples) else "partial", provider=PROVIDER.copy())
    else:
        run["blocker"] = "bond_angle_no_measurements"
        if any("reference_sha256" in row for row in samples):
            run["provider"] = PROVIDER.copy()
    return run
