"""Reference-standardized, canonical protein intracomponent bond-angle measurements."""

from __future__ import annotations

import hashlib
import heapq
import json
import math
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import molprobity_geometry, threshold_provenance
from rfproteina.disease.corpus_provenance import declare

if TYPE_CHECKING:
    from rfproteina.disease.bond_angle_screen import ComponentKey, Reference, Site

CALIBRATION_METHOD = "cctbx_geostd_intracomponent_bond_angle_v1"
CALIBRATION_SCOPE = "canonical_l_protein_intracomponent_heavy_atom"
CALIBRATION_REFERENCE_VERSION = "cctbx_base_2025.11_geostd"
CALIBRATION_BARS = {"outlier_abs_z_max": 4.0, "outlier_count_max": 0}
CALIBRATION_COUNT_FIELDS = (
    "angle_count", "measured_angle_count", "missing_reference_count", "missing_connectivity_count",
    "unmeasurable_count", "components_without_reference", "outlier_count",
)
CALIBRATION_Z_FIELDS = ("rms_z", "max_absolute_z")
MAX_OUTLIER_DETAILS = 64
CALIBRATION_BLOCKERS = frozenset({
    "bond_angle_runtime_unavailable", "bond_angle_reference_unavailable",
    "bond_angle_calibration_reference_unavailable",
    "bond_angle_no_eligible_angles", "bond_angle_no_measurements",
})
# info/paths.json from the SHA-256-pinned chem_data-2025.11-pyhe0d8492_0
# archive used by scripts/install_molprobity_data.py. Check the actual table
# before parsing it, even if the installer's release marker is still present.
_REFERENCE_SHA256 = {
    "ALA": "ab9df11569800dc344171d5abc52d0f0bc4c362f8e2f3ea40a8c616dc9ede825",
    "ARG": "ec3c29547bbf6dbb1cd180d5c136e65c98f1fc6b3fd0ea5afb888e0a20ae3061",
    "ASN": "04ba6499c4fa124ec2fbbded1d81a441d686fe5a41b2cffeac3a843f23f9b708",
    "ASP": "2657292d7d3442870c41446868500f1a3fce2b95f325d9bddfa9010105c4f523",
    "CYS": "4eb107ec4dd22ce923832d2401e144125f92e444d25a9eb279123ed656d8e007",
    "GLN": "285947cc0260fbef7e063a1f37d4b09dd806066ec8cabe9fde0c90629ddc9aed",
    "GLU": "298f2e8d9f921748c2acc8dee999ba03709c790da92265262d2e7195f9310438",
    "GLY": "6a694bc1883dcc0dd864931bcb3e2b360418c16144e6533010f1651e3257c114",
    "HIS": "f9b7403c87f68555e31c2aead341ced77842ea3392824f0045a199b7674c4901",
    "ILE": "c7ed87a543f3dbbae8b6db4592f495c861d9126cfb7b8a877465cec34097b0a3",
    "LEU": "90d64a7299ec81b565539e4cd2288f1880ea8fbb2a8baadc60c2918b8224afeb",
    "LYS": "01d732d607a878a6a7c7e59edde66821fb1ac5139e9ba5f1b3aec0476c978617",
    "MET": "c4d50874e947dd3bccb72a8725b180a3ca5d48613eac0a396737d127abdab4cf",
    "PHE": "95ab6340a2bbe5ab1d8ff10bf3c0ca24ff49e14bf9acca232942dc57ff8bb913",
    "PRO": "94eafcb83704828fad07a89e40c692644e8a3c2331744c130ed33003dadcb537",
    "SER": "bd2c436d124c8c111d90f4df3940c42f791a60e7ba1f1ee4a1517d967b2c0f76",
    "THR": "444c0a967214c2c57ae86b1d8e636c831f2542aa08bb03e9da47c27fed7b9efa",
    "TRP": "0a9638e50e18875c0d3b55878cce4daec0acb6c11bc8804c54da8977123c73f6",
    "TYR": "997a4efd886bbe2785fd5bb3a1ae31e640fe7397822d36815e7f8bf85c9bc0a4",
    "VAL": "2fd819b0e2355c03a85204c245730b7e46abbbbf0c4fe0a8e65e47ba77697d32",
}
_STANDARD = frozenset(_REFERENCE_SHA256)
_MARKER = "protein-reference-v1 b157567eeb89a7228c2aa9f9c6a4e6fa4a04250ff063d733950fa6b0d1b5e8f9"
_ID = re.compile(r"[A-Za-z0-9_.+\-]{1,128}")


@dataclass(frozen=True)
class Restraints:
    elements: dict[str, str]
    bonds: set[tuple[str, str]]
    angles: dict[tuple[str, str, str], tuple[float, float]]
    sha256: str


def _reference_digest(digests: dict[str, str | None]) -> str:
    return hashlib.sha256(json.dumps(digests, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def pinned_reference_digest(components: set[str], *, partial: bool = False) -> str:
    """Reconstruct the expected receipt digest for the modeled canonical components."""
    # Partial reports can include explicitly excluded noncanonical components.
    # They never establish a pass or failure, even if all present tables match.
    if partial:
        components = components & _STANDARD
    if not components or not components.issubset(_STANDARD):
        return ""
    return _reference_digest({name: _REFERENCE_SHA256[name] for name in components})


def _reference_folder() -> Path | None:
    """Locate the verified installer data via the configured pinned interpreter."""
    python = molprobity_geometry.runtime_path()
    if python is None:
        return None
    query = ("import json,sysconfig; from importlib.metadata import version; "
             "print(json.dumps([version('cctbx-base'),sysconfig.get_path('purelib')]))")
    try:
        response = subprocess.run([str(python), "-I", "-c", query], capture_output=True, text=True,
                                  check=True, timeout=10)
        version, site = json.loads(response.stdout)
        if version != molprobity_geometry.CCTBX_VERSION or not isinstance(site, str):
            return None
        folder = Path(site) / "chem_data"
        if (folder / ".rfd4-molprobity-data").read_text(encoding="utf-8").strip() == _MARKER:
            return folder / "geostd"
    except (OSError, ValueError, TypeError, subprocess.SubprocessError):
        return None
    return None


def _read_reference(folder: Path, comp: str) -> Restraints | None:
    """Load actual means and ESDs from the installed geostd canonical monomer table."""
    import gemmi

    from rfproteina.disease.bond_angle_screen import _records, _value

    if comp not in _STANDARD:
        return None
    path = folder / comp[0].lower() / f"data_{comp}.cif"
    try:
        if not path.is_file() or path.stat().st_size > 2 * 1024 * 1024:
            return None
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if digest != _REFERENCE_SHA256[comp]:
            return None
        doc = gemmi.cif.read_string(raw.decode("utf-8"))
        block = doc.find_block(f"comp_{comp}")
        if block is None:
            return None
        elements = {}
        for row in _records(block, "_chem_comp_atom."):
            name, element = _value(row, "atom_id"), _value(row, "type_symbol").upper()
            if _value(row, "comp_id") != comp or not name or not element or name in elements:
                return None
            elements[name] = element
        heavy = {name: element for name, element in elements.items() if element not in {"H", "D", "T"}}
        bonds = set()
        for row in _records(block, "_chem_comp_bond."):
            a, b = _value(row, "atom_id_1"), _value(row, "atom_id_2")
            if _value(row, "comp_id") != comp or a not in elements or b not in elements or a == b:
                return None
            if a in heavy and b in heavy:
                bonds.add(tuple(sorted((a, b))))
        angles = {}
        for row in _records(block, "_chem_comp_angle."):
            a, b, c = (_value(row, f"atom_id_{i}") for i in (1, 2, 3))
            if _value(row, "comp_id") != comp or not all(name in elements for name in (a, b, c)):
                return None
            if not all(name in heavy for name in (a, b, c)):
                continue
            key = (min(a, c), b, max(a, c))
            mean, sigma = (float(_value(row, name)) for name in ("value_angle", "value_angle_esd"))
            if (not 0 < mean <= 180 or not math.isfinite(sigma) or sigma <= 0 or key in angles
                    or tuple(sorted((a, b))) not in bonds or tuple(sorted((b, c))) not in bonds):
                return None
            angles[key] = (mean, sigma)
        return Restraints(heavy, bonds, angles, digest) if heavy and angles else None
    except (OSError, ValueError, RuntimeError):
        return None


def _identity() -> dict:
    provenance = {
        name: threshold_provenance.provenance_of(f"bond_angle_calibration.{name}").as_record()
        for name in CALIBRATION_BARS
    }
    return {
        "method": CALIBRATION_METHOD, "model_scope": CALIBRATION_SCOPE,
        "reference_version": CALIBRATION_REFERENCE_VERSION,
        "threshold_sigma": CALIBRATION_BARS["outlier_abs_z_max"], "threshold_operator": ">",
        "threshold_provenance": provenance, "corpus_provenance": declare(CALIBRATION_METHOD),
    }


def _outlier_detail(
    key: ComponentKey, triple: tuple[str, str, str], angle: float, mean: float, sigma: float, z: float,
) -> dict | None:
    chain, residue, insertion_code, comp = key
    if (not all(_ID.fullmatch(value) for value in (chain, residue, *triple))
            or (insertion_code and not _ID.fullmatch(insertion_code))):
        return None
    return {"chain": chain, "residue": residue, "insertion_code": insertion_code, "comp_id": comp,
            "atoms": list(triple), "observed_deg": angle, "reference_deg": mean, "esd_deg": sigma, "z": z}


def _detail_key(row: dict) -> tuple:
    return (abs(row["z"]), row["chain"], row["residue"], row["insertion_code"], row["comp_id"], tuple(row["atoms"]))


def _detail_identity(row: dict) -> tuple:
    return _detail_key(row)[1:]


def _finite_number(value: object) -> bool:
    return type(value) in {int, float} and abs(value) <= sys.float_info.max


def measure_calibration(
    sites: dict[int, Site], components: dict[ComponentKey, dict[str, int]],
    definitions: dict[str, dict[tuple[str, str], str]], l_protein_components: set[ComponentKey],
    ccd_references: dict[str, Reference | None],
) -> dict:
    """Evaluate only exact source-bound triplets, with all reference failures visible."""
    from rfproteina.disease.bond_angle_screen import MAX_ANGLES, _angle, _triples

    result = _identity()
    if not l_protein_components:
        return {**result, "status": "untested", "blocker": "bond_angle_no_eligible_angles"}
    folder = _reference_folder()
    if folder is None:
        return {**result, "status": "untested", "blocker": "bond_angle_calibration_reference_unavailable"}
    references = {}
    counts = dict.fromkeys(CALIBRATION_COUNT_FIELDS, 0)
    z_scores = []
    outlier_details = []
    for key, present in components.items():
        comp = key[-1]
        if key not in l_protein_components or comp not in _STANDARD:
            counts["components_without_reference"] += 1
            continue
        if comp not in references:
            references[comp] = _read_reference(folder, comp)
        reference = references[comp]
        source_bonds = definitions.get(comp, {})
        observed = _triples(source_bonds, set(present))
        if reference is None:
            counts["components_without_reference"] += 1
            counts["angle_count"] += len(observed)
            counts["missing_reference_count"] += len(observed)
            if counts["angle_count"] > MAX_ANGLES:
                return {**result, "status": "untested", "blocker": "bond_angle_no_measurements"}
            continue
        # Missing atoms must remain visible in the calibrated denominator.
        expected = _triples(reference.bonds, set(reference.elements))
        total = observed | expected
        counts["angle_count"] += len(total)
        if counts["angle_count"] > MAX_ANGLES:
            return {**result, "status": "untested", "blocker": "bond_angle_no_measurements"}
        for triple in total:
            if triple not in reference.angles:
                counts["missing_reference_count"] += 1
                continue
            if any(name not in present for name in triple):
                counts["unmeasurable_count"] += 1
                continue
            if triple not in observed:
                counts["missing_connectivity_count"] += 1
                continue
            if any(reference.elements.get(name) != sites[present[name]].element for name in triple):
                counts["missing_reference_count"] += 1
                continue
            # Some geostd entries declare a generic covalent bond without order.
            # Confirm standard chemical identity using the CCD topology only.
            a, b, c = triple
            ccd = ccd_references.get(comp)
            pairs = (tuple(sorted((a, b))), tuple(sorted((b, c))))
            if ccd is None or any(
                not ccd.bonds.get(pair) or ccd.bonds[pair] != source_bonds.get(pair) for pair in pairs
            ):
                counts["missing_reference_count"] += 1
                continue
            angle = _angle(*(sites[present[name]].coords for name in triple))
            if angle is None:
                counts["unmeasurable_count"] += 1
                continue
            mean, sigma = reference.angles[triple]
            z = (angle - mean) / sigma
            if not math.isfinite(z):
                counts["unmeasurable_count"] += 1
                continue
            z_scores.append(abs(z))
            if abs(z) > CALIBRATION_BARS["outlier_abs_z_max"]:
                counts["outlier_count"] += 1
                detail = _outlier_detail(key, triple, angle, mean, sigma, z)
                if detail is not None:
                    ranked = (_detail_key(detail), detail)
                    if len(outlier_details) < MAX_OUTLIER_DETAILS:
                        heapq.heappush(outlier_details, ranked)
                    else:
                        heapq.heappushpop(outlier_details, ranked)
    counts["measured_angle_count"] = len(z_scores)
    reference_digests = {comp: (ref.sha256 if ref is not None else None) for comp, ref in references.items()}
    result.update(counts, reference_sha256=_reference_digest(reference_digests))
    if not z_scores:
        if references and not any(references.values()):
            return {**result, "status": "untested", "blocker": "bond_angle_calibration_reference_unavailable"}
        return {**result, "status": "untested", "blocker": "bond_angle_no_measurements"}
    details = [row for _, row in sorted(outlier_details, reverse=True)]
    result.update(outlier_details=details, outlier_details_omitted=counts["outlier_count"] - len(details),
                  rms_z=math.sqrt(math.fsum(z*z for z in z_scores) / len(z_scores)), max_absolute_z=max(z_scores),
                  status="partial" if any(counts[k] for k in CALIBRATION_COUNT_FIELDS[2:-1]) else "reported")
    return result


def _validate_details(raw: dict, maximum: float, squared: float, n: int, outliers: int) -> dict | None:
    """Reconcile bounded actual outliers with the aggregate and native-angle scale."""
    if "outlier_details" not in raw and "outlier_details_omitted" not in raw:
        return {}
    rows, omitted = raw.get("outlier_details"), raw.get("outlier_details_omitted")
    if (not isinstance(rows, list) or len(rows) > MAX_OUTLIER_DETAILS or type(omitted) is not int
            or omitted < 0 or len(rows) + omitted != outliers):
        return None
    cutoff = CALIBRATION_BARS["outlier_abs_z_max"]
    validated = []
    seen = set()
    for row in rows:
        if not isinstance(row, dict):
            return None
        chain, residue, insertion, comp = (row.get(k) for k in ("chain", "residue", "insertion_code", "comp_id"))
        triple = row.get("atoms")
        if (not isinstance(triple, list) or len(triple) != 3
                or not all(isinstance(v, str) and _ID.fullmatch(v) for v in (chain, residue, *triple))
                or len(set(triple)) != 3 or triple[0] >= triple[2]
                or not isinstance(insertion, str) or (insertion and not _ID.fullmatch(insertion))
                or not isinstance(comp, str) or comp not in _STANDARD):
            return None
        values = [row.get(k) for k in ("observed_deg", "reference_deg", "esd_deg", "z")]
        if not all(_finite_number(v) for v in values):
            return None
        angle, mean, sigma, z = values
        if (not 0 <= angle <= 180 or not 0 < mean <= 180 or sigma <= 0 or abs(z) <= cutoff
                or abs(z) > maximum + 1e-9
                or not math.isclose(z, (angle-mean)/sigma, rel_tol=1e-10, abs_tol=1e-10)):
            return None
        item = _outlier_detail((chain, residue, insertion, comp), tuple(triple), angle, mean, sigma, z)
        identity = _detail_identity(item)
        if identity in seen:
            return None
        seen.add(identity)
        validated.append(item)
    if validated != sorted(validated, key=_detail_key, reverse=True):
        return None
    if validated and not omitted and not math.isclose(abs(validated[0]["z"]), maximum, rel_tol=1e-10, abs_tol=1e-10):
        return None
    details_squared = math.fsum(row["z"] * row["z"] for row in validated)
    lower = details_squared + omitted * cutoff**2
    upper = details_squared + omitted * (maximum * maximum) + (n - outliers) * cutoff**2
    tolerance = 1e-9 * max(1.0, squared, lower, upper)
    if not lower - tolerance <= squared <= upper + tolerance:
        return None
    return {"outlier_details": validated, "outlier_details_omitted": omitted}


def validate_calibration(raw: object) -> dict:
    """Validate the separate scale without changing or inferring historical evidence."""
    from rfproteina.disease.bond_angle_screen import MAX_ANGLES

    identity = _identity()
    if not isinstance(raw, dict) or any(raw.get(key) != value for key, value in identity.items()):
        return {}
    status = raw.get("status")
    if not isinstance(status, str) or status not in {"reported", "partial", "untested"}:
        return {}
    result = {**identity, "status": status}
    if status == "untested":
        blocker = raw.get("blocker")
        if not isinstance(blocker, str) or blocker not in CALIBRATION_BLOCKERS:
            return {}
        result["blocker"] = blocker
    elif "blocker" in raw:
        return {}
    if not any(k in raw for k in CALIBRATION_COUNT_FIELDS):
        if status == "untested" and not any(k in raw for k in (
            *CALIBRATION_Z_FIELDS, "reference_sha256", "outlier_details", "outlier_details_omitted",
        )):
            return result
        return {}
    counts = {field: raw.get(field) for field in CALIBRATION_COUNT_FIELDS}
    if any(type(value) is not int or not 0 <= value <= MAX_ANGLES for value in counts.values()):
        return {}
    n = counts["measured_angle_count"]
    missing = sum(counts[k] for k in CALIBRATION_COUNT_FIELDS[2:5])
    outliers = counts["outlier_count"]
    if counts["angle_count"] != n + missing or not 0 <= outliers <= n:
        return {}
    digest = raw.get("reference_sha256")
    if not isinstance(digest, str) or re.fullmatch(r"[0-9a-f]{64}", digest) is None:
        return {}
    expected_status = "partial" if missing or counts["components_without_reference"] else "reported"
    if not n:
        expected_status = "untested"
    if status != expected_status:
        return {}
    result.update(counts, reference_sha256=digest)
    if not n:
        if any(k in raw for k in (*CALIBRATION_Z_FIELDS, "outlier_details", "outlier_details_omitted")):
            return {}
        return result
    rms, maximum = (raw.get(k) for k in CALIBRATION_Z_FIELDS)
    if any(not _finite_number(v) or v < 0 or v > math.sqrt(sys.float_info.max / n) for v in (rms, maximum)):
        return {}
    cutoff = CALIBRATION_BARS["outlier_abs_z_max"]
    squared = rms * rms * n
    max_squared = maximum * maximum
    lower = max_squared + max(0, outliers - 1) * cutoff**2
    upper = outliers * max_squared + (n - outliers) * min(maximum, cutoff)**2
    if not all(math.isfinite(v) for v in (squared, lower, upper)):
        return {}
    tolerance = 1e-9 * max(1.0, squared, lower, upper)
    if ((outliers == 0) != (maximum <= cutoff) or rms > maximum + 1e-9
            or not lower - tolerance <= squared <= upper + tolerance):
        return {}
    details = _validate_details(raw, maximum, squared, n, outliers)
    return {**result, "rms_z": rms, "max_absolute_z": maximum, **details} if details is not None else {}
