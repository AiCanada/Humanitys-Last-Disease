"""Native structure comparisons and analyses of measured exposure or dose response."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from collections.abc import Iterator
from contextlib import contextmanager
from importlib import metadata, util
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

from .catalogue_screen import CatalogueScreen, InputError, local_file

if TYPE_CHECKING:
    from biotite.structure import AtomArray


def _label(value: object, name: str) -> str:
    if not isinstance(value, str) or not value.strip() or len(value) > 160 or not value.isprintable():
        raise InputError(f"Supply a short, nonempty {name}.")
    return value.strip()


def _number(value: object, name: str) -> float:
    try:
        if isinstance(value, bool):
            raise ValueError
        result = float(value)
        if not math.isfinite(result):
            raise ValueError
    except (TypeError, ValueError, OverflowError) as exc:
        raise InputError(f"Expected a finite {name}.") from exc
    return result


def _structure(directory: Path, manifest: dict, key: str) -> Path:
    path = local_file(directory, manifest[key])
    if not path.name.endswith((".pdb", ".cif", ".mmcif", ".cif.gz", ".mmcif.gz", ".cif.zst", ".mmcif.zst")):
        raise InputError(f"Supply a PDB or mmCIF structure for {key}.")
    return path.resolve()


def _query(directory: Path, manifest: dict) -> Path:
    from .validation_checks import _candidates, _inventory

    path = _structure(directory, manifest, "structure")
    candidates = _candidates(_inventory(directory))
    candidate_id = manifest["candidate_id"]
    if candidates:
        if not any(c.example_id == candidate_id and path in c.files for c in candidates):
            raise InputError("The query structure must belong to the nominated generated candidate.")
    else:
        basename = path.with_suffix("") if path.suffix in {".gz", ".zst"} else path
        if basename.stem != candidate_id:
            raise InputError("Name the standalone query structure for the nominated candidate.")
    return path


@contextmanager
def _native_structure(path: Path) -> Iterator[Path]:
    if path.suffix not in {".gz", ".zst"}:
        yield path
        return
    from .screen import DesignTextBudgetError, _design_text

    try:
        text = _design_text(path, max_bytes=16 * 1024 * 1024)
    except DesignTextBudgetError as exc:
        raise InputError("The decompressed structure exceeds 16 MiB.") from exc
    if not text:
        raise InputError("The compressed structure could not be read.")
    with TemporaryDirectory() as temporary:
        expanded = Path(temporary) / "structure.cif"
        expanded.write_text(text, encoding="utf-8")
        yield expanded


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _executable(binary: str) -> str | None:
    return shutil.which(binary, path=str(Path(sys.executable).parent)) or shutil.which(binary)


def _command(binary: str, *arguments: str) -> str:
    executable = _executable(binary)
    if executable is None:
        raise InputError(f"Install {binary} on PATH.")
    try:
        process = subprocess.run(
            [executable, *arguments],
            stdin=subprocess.DEVNULL,
            capture_output=True,
            check=True,
            timeout=5 if arguments == ("--version",) else 120,
            encoding="utf-8",
            errors="replace",
        )
    except (OSError, subprocess.SubprocessError) as exc:
        raise InputError(f"{binary} did not finish successfully on the nominated input.") from exc
    return process.stdout


def _dssp_inputs(directory: Path, manifest: dict) -> None:
    _query(directory, manifest)


def _dssp_version() -> str:
    version = re.search(r"\b(4\.\d+(?:\.\d+)?)\b", _command("mkdssp", "--version"))
    if not version:
        raise InputError("This screen requires mkdssp version 4.")
    return version[1]


def _dssp_installed() -> bool:
    try:
        _dssp_version()
    except InputError:
        return False
    return True


def _dssp_counts(output: str) -> dict:
    """Read the fixed residue and secondary-structure fields in mkdssp's DSSP output."""
    lines = iter(output.splitlines())
    for line in lines:
        if line.split()[:4] == ["#", "RESIDUE", "AA", "STRUCTURE"]:
            break
    else:
        raise InputError("mkdssp did not return a DSSP residue table.")
    chains: dict[str, Counter] = defaultdict(Counter)
    seen = set()
    for line in lines:
        if not line.strip() or (len(line) > 13 and line[13] == "!"):
            continue
        if len(line) < 17 or not line[0:5].strip().isdigit():
            raise InputError("The DSSP residue table is incomplete.")
        chain = line[11].strip()
        code = line[16]
        residue = (chain, line[5:11])
        if code not in " HBEGITSP" or residue in seen:
            raise InputError("The DSSP residue table has an unknown assignment or duplicate residue.")
        if not line[5:10].strip().lstrip("-").isdigit() or not line[13].isalpha():
            raise InputError("The DSSP residue identity could not be read.")
        seen.add(residue)
        chains[chain][code.strip() or "unassigned"] += 1
    if not seen:
        raise InputError("mkdssp returned no assigned protein residues.")
    combined: Counter = Counter()
    for counts in chains.values():
        combined.update(counts)
    return {
        "residue_count": len(seen),
        "assignment_counts": dict(combined),
        "chain_assignment_counts": {key: dict(value) for key, value in chains.items()},
    }


def _dssp(directory: Path, manifest: dict) -> dict:
    path = _query(directory, manifest)
    version = _dssp_version()
    with _native_structure(path) as native:
        counts = _dssp_counts(_command("mkdssp", "--output-format=dssp", str(native)))
    return {
        "status": "reported",
        "provider_version": version,
        "structure_sha256": _digest(path),
        "scope": "First model, all chains represented in the native DSSP residue table.",
        **counts,
    }


def _usalign_inputs(directory: Path, manifest: dict) -> None:
    _query(directory, manifest)
    _structure(directory, manifest, "reference")
    for key in ("query_chain", "reference_chain"):
        if not re.fullmatch(r"[A-Za-z0-9_]{1,16}", _label(manifest.get(key), key)):
            raise InputError(f"Supply one chain identifier for {key}.")
    _label(manifest.get("reference_id"), "reference identifier")


def _alignment(output: str, query_chain: str, reference_chain: str) -> dict:
    header = ["#PDBchain1", "PDBchain2", "TM1", "TM2", "RMSD", "ID1", "ID2", "IDali", "L1", "L2", "Lali"]
    lines = [line for line in output.splitlines() if line.strip()]
    if len(lines) != 2 or lines[0].split("\t") != header:
        raise InputError("US-align did not return one native single-chain alignment.")
    fields = lines[1].split("\t")
    if len(fields) != len(header):
        raise InputError("US-align returned an incomplete alignment.")
    chain_pairs = zip(fields[:2], (query_chain, reference_chain), strict=True)
    if not all(tag.endswith(f":{chain}") for tag, chain in chain_pairs):
        raise InputError("The native alignment did not identify the nominated chain pair.")
    tm1, tm2, rmsd = (_number(value, "alignment metric") for value in fields[2:5])
    if not (0 <= tm1 <= 1 and 0 <= tm2 <= 1 and rmsd >= 0):
        raise InputError("US-align returned an out-of-range structural metric.")
    if not all(item.isdigit() for item in fields[8:]):
        raise InputError("Expected integer alignment lengths.")
    query_len, ref_len, aligned = map(int, fields[8:])
    if not 0 < aligned <= min(query_len, ref_len):
        raise InputError("US-align returned inconsistent matched residue counts.")
    return {
        "query_tm_score": tm1,
        "reference_tm_score": tm2,
        "rmsd_angstrom": rmsd,
        "query_length": query_len,
        "reference_length": ref_len,
        "aligned_length": aligned,
        "query_coverage": aligned / query_len,
        "reference_coverage": aligned / ref_len,
    }


def _structure_atoms(path: Path, text: str | None = None) -> AtomArray:
    """Share the first-model parser with bounded, in-memory picker previews."""
    from biotite import InvalidFileError
    from biotite.structure import BadStructureError
    from biotite.structure.io import pdb, pdbx

    try:
        source = path if text is None else io.StringIO(text)
        if path.suffix == ".pdb":
            return pdb.PDBFile.read(source).get_structure(model=1)
        return pdbx.get_structure(pdbx.CIFFile.read(source), model=1, use_author_fields=True)
    except (BadStructureError, InvalidFileError, IndexError, KeyError, TypeError, ValueError) as exc:
        raise InputError("The nominated structure could not be read for a coordinate check.") from exc


def _check_alignment_coordinates(path: Path, chain: str, *, text: str | None = None) -> None:
    """US-align can fail to terminate when a selected alpha carbon has NaN coordinates."""
    import numpy as np

    atoms = _structure_atoms(path, text)
    chain_id = "" if chain == "_" else chain
    selected = (atoms.chain_id == chain_id) & (atoms.atom_name == "CA") & ~atoms.hetero
    coordinates = atoms.coord[selected]
    if len(coordinates) < 3 or not np.isfinite(coordinates).all():
        raise InputError("Each nominated chain needs at least three alpha carbons and finite alpha-carbon coordinates.")


def _usalign(directory: Path, manifest: dict) -> dict:
    _usalign_inputs(directory, manifest)
    query = _structure(directory, manifest, "structure")
    reference = _structure(directory, manifest, "reference")
    with _native_structure(query) as qpath, _native_structure(reference) as rpath:
        query_chain, reference_chain = manifest["query_chain"], manifest["reference_chain"]
        _check_alignment_coordinates(qpath, query_chain)
        _check_alignment_coordinates(rpath, reference_chain)
        output = _command(
            "USalign",
            str(qpath),
            str(rpath),
            "-chain1",
            query_chain,
            "-chain2",
            reference_chain,
            "-ter",
            "1",
            "-split",
            "2",
            "-mol",
            "prot",
            "-outfmt",
            "2",
        )
    alignment = _alignment(output, query_chain, reference_chain)
    return {
        "status": "reported",
        "query_chain": manifest["query_chain"],
        "reference_chain": manifest["reference_chain"],
        "reference_id": manifest["reference_id"],
        "query_sha256": _digest(query),
        "reference_sha256": _digest(reference),
        **alignment,
    }


def _pknca_inputs(directory: Path, manifest: dict) -> None:
    for key in ("analyte", "time_unit", "pknca_version"):
        _label(manifest.get(key), key)


def _pknca(directory: Path, manifest: dict) -> dict:
    _pknca_inputs(directory, manifest)
    raw = local_file(directory, manifest["results"]).read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""))
    required = {"Analyte", "Subject", "start", "end", "PPTESTCD", "PPORRES", "PPORRESU"}
    if not required.issubset(reader.fieldnames or ()) or len(set(reader.fieldnames)) != len(reader.fieldnames):
        raise InputError("Supply a PKNCA CSV with Analyte, Subject, interval, parameter, value and original units.")
    rows = []
    seen = set()
    exclusions = 0
    parameters = {"auclast", "cmax", "tmax"}
    for record in reader:
        if None in record or any(record.get(key) is None for key in required):
            raise InputError("A PKNCA record does not match its CSV header.")
        if record["Analyte"] != manifest["analyte"] or record["PPTESTCD"] not in parameters:
            continue
        if record.get("candidate_id", record["Analyte"]) != manifest["candidate_id"]:
            continue
        subject = _label(record["Subject"], "subject identifier")
        start = _number(record["start"], "interval start")
        end = "Inf" if record["end"] in {"Inf", "+Inf"} else _number(record["end"], "interval end")
        if end != "Inf" and end <= start:
            raise InputError("A PKNCA interval ends before or at its start.")
        parameter = record["PPTESTCD"]
        identity = (subject, start, end, parameter)
        if identity in seen:
            raise InputError("Ambiguous PKNCA records. Export one treatment and occasion per subject and interval.")
        seen.add(identity)
        item = {"subject": subject, "start": start, "end": end, "parameter": parameter}
        exclusion = (record.get("exclude") or "").strip()
        if exclusion not in {"", "NA"} or record["PPORRES"] in {"", "NA", "NaN"}:
            exclusions += 1
            item["exclusion"] = exclusion if exclusion not in {"", "NA"} else "missing native estimate"
        else:
            unit = _label(record["PPORRESU"], "PKNCA original unit")
            if unit in {"NA", "NaN"}:
                raise InputError("A reported PKNCA parameter is missing its original unit.")
            value = _number(record["PPORRES"], "PKNCA parameter value")
            if parameter != "tmax" and value < 0:
                raise InputError("PKNCA exposure and peak concentration must be nonnegative.")
            item.update(value=value, unit=unit)
        rows.append(item)
    if not rows:
        raise InputError("No auclast, cmax or tmax records matched both the candidate and analyte.")
    completeness = {"status": "partial" if exclusions else "reported"}
    if exclusions == len(rows):
        completeness = {"status": "untested", "blocker": "Every matched native estimate was excluded or missing."}
    return {
        **completeness,
        "analyte": manifest["analyte"],
        "reported_provider_version": manifest["pknca_version"],
        "interval_time_unit": manifest["time_unit"],
        "records": rows,
        "excluded_count": exclusions,
        "results_sha256": hashlib.sha256(raw).hexdigest(),
    }


def _bmds_dataset(directory: Path, manifest: dict) -> dict:
    raw = local_file(directory, manifest["dataset"], limit=1024 * 1024).read_bytes()
    data = json.loads(raw)
    if not isinstance(data, dict) or data.get("candidate_id") != manifest["candidate_id"]:
        raise InputError("The measured dose-response dataset must identify the nominated candidate.")
    _label(data.get("name"), "measured endpoint name")
    _label(data.get("dose_units"), "dose unit")
    groups = [data.get(key) for key in ("doses", "ns", "incidences")]
    if not all(isinstance(group, list) for group in groups) or not 3 <= len(groups[0]) <= 256:
        raise InputError("Supply 3 to 256 measured dose groups including the zero-dose control.")
    if len({len(group) for group in groups}) != 1:
        raise InputError("Every dose group needs a sample count and an incidence count.")
    doses = [_number(value, "dose") for value in groups[0]]
    if doses[0] != 0 or any(left >= right for left, right in pairwise(doses)):
        raise InputError("Dose groups must increase strictly from a zero-dose control.")
    for count, events in zip(groups[1], groups[2], strict=True):
        if type(count) is not int or type(events) is not int or not (0 <= events <= count and count > 0):
            raise InputError("Each incidence must be a whole count between zero and the number observed.")
    counts = zip(groups[1], groups[2], strict=True)
    if not any(events * groups[1][0] > groups[2][0] * count for count, events in counts):
        raise InputError("No measured dose group had greater incidence than the control.")
    return {
        "name": data["name"],
        "dose_units": data["dose_units"],
        "doses": doses,
        "ns": groups[1],
        "incidences": groups[2],
        "dataset_sha256": hashlib.sha256(raw).hexdigest(),
    }


def _bmds_inputs(directory: Path, manifest: dict) -> None:
    _bmds_dataset(directory, manifest)


def _pybmds(directory: Path, manifest: dict) -> dict:
    data = _bmds_dataset(directory, manifest)
    import pybmds
    from pybmds.models import dichotomous

    digest = data.pop("dataset_sha256")
    dataset = pybmds.DichotomousDataset(**data)
    model = dichotomous.Logistic(
        dataset,
        settings={"bmr": 0.1, "alpha": 0.05, "bmr_type": pybmds.DichotomousRiskType.ExtraRisk},
    )
    model.execute()
    results = model.results
    if results is None or not results.has_completed:
        raise InputError("The native logistic model did not complete a dose-response fit.")
    lower, estimate, upper = (_number(v, "benchmark dose") for v in (results.bmdl, results.bmd, results.bmdu))
    if not 0 < lower <= estimate <= upper:
        raise InputError("The native fit did not produce ordered, positive benchmark-dose limits.")
    goodness = _number(results.gof.p_value, "goodness-of-fit p-value")
    if not 0 <= goodness <= 1:
        raise InputError("The native fit did not produce a valid goodness-of-fit diagnostic.")
    return {
        "status": "reported",
        "provider_version": metadata.version("pybmds"),
        "model": "dichotomous logistic",
        "endpoint": data["name"],
        "dose_unit": data["dose_units"],
        "benchmark_extra_risk": 0.1,
        "one_sided_confidence": 0.95,
        "bmdl": lower,
        "bmd": estimate,
        "bmdu": upper,
        "goodness_of_fit_p_value": goodness,
        "observed_doses": data["doses"],
        "sample_counts": data["ns"],
        "observed_incidences": data["incidences"],
        "dataset_sha256": digest,
    }


SCREENS = (
    CatalogueScreen(
        "dssp4",
        "DSSP 4 secondary structure",
        ("protein", "peptide"),
        "Count native hydrogen-bond-based assignments by chain for the nominated structure.",
        "compute",
        ("structure",),
        _dssp_installed,
        _dssp,
        "Requires mkdssp version 4 on PATH.",
        _dssp_inputs,
    ),
    CatalogueScreen(
        "usalign",
        "US-align reference alignment",
        ("protein", "peptide"),
        "Compare the nominated chain to a named reference, retaining both length normalizations.",
        "compute",
        ("structure", "reference"),
        lambda: _executable("USalign") is not None,
        _usalign,
        "Requires USalign on PATH with single-chain selection support.",
        _usalign_inputs,
    ),
    CatalogueScreen(
        "pknca",
        "PKNCA measured exposure",
        (),
        "Read per-subject exposure and peak estimates from an exported PKNCA analysis.",
        "native_result_reader",
        ("results",),
        lambda: True,
        _pknca,
        "Reads a native PKNCA results CSV with original units.",
        _pknca_inputs,
    ),
    CatalogueScreen(
        "pybmds",
        "EPA pybmds benchmark dose",
        (),
        "Fit a logistic curve to measured dichotomous responses and report its benchmark dose and limits.",
        "compute",
        ("dataset",),
        lambda: util.find_spec("pybmds") is not None,
        _pybmds,
        "Requires the EPA pybmds Python package.",
        _bmds_inputs,
    ),
)
