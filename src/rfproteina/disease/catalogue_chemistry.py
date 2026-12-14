"""Candidate-scoped chemical structure QC, formula evidence and measured solubility."""

from __future__ import annotations

import csv
import hashlib
import math
import re
from collections.abc import Iterable, Iterator, Mapping
from importlib import metadata
from importlib.util import find_spec
from io import StringIO
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import ligand_inputs
from rfproteina.disease.catalogue_screen import CatalogueScreen, InputError, local_file

if TYPE_CHECKING:
    from rdkit import Chem

_BIOGEN_SHA256 = "2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b"
_BIOGEN_FIELD = "LOG SOLUBILITY PH 6.8 (ug/mL)"
_RANKS = tuple(f"formula_rank_{n}" for n in range(1, 6))
_SUMMARY_COLUMNS = {"identifier", "mz", "rt", "adduct", "estimated_fdr", *_RANKS}
_ELEMENTS = re.compile(r"(Br|Cl|Na|[CHFINKOPS])([1-9][0-9]{0,3})?")
_MSBUDDY_VERSION = re.compile(r"\d{1,3}\.\d{1,3}(?:\.\d{1,3})?")
_ADDUCT = re.compile(r"\[[0-9]*M[0-9A-Za-z+\-]*\][0-9]*[+-]")


def _rdkit_installed() -> bool:
    return find_spec("rdkit") is not None


def _checker_installed() -> bool:
    return _rdkit_installed() and find_spec("chembl_structure_pipeline") is not None


def _candidate_smiles(directory: Path, manifest: dict) -> str:
    smiles = ligand_inputs.named_nominations(directory).get(manifest["candidate_id"])
    if not smiles or len(smiles) > 4096:
        raise InputError("Supply one named SMILES for this candidate in ligand_candidates.tsv.")
    return smiles


def _validate_nomination(directory: Path, manifest: dict) -> None:
    _candidate_smiles(directory, manifest)


def _candidate_molecule(directory: Path, manifest: dict) -> Chem.Mol:
    from rdkit import Chem

    molecule = ligand_inputs.parse_nominated_smiles(_candidate_smiles(directory, manifest), Chem, remove_hs=True)
    if molecule is None or not 0 < molecule.GetNumAtoms() <= 512:
        raise InputError("The nominated SMILES must identify a supported molecule of up to 512 atoms.")
    return molecule


def _snapshot(directory: Path, manifest: dict, field: str, limit: int) -> bytes:
    path = local_file(directory, manifest[field], limit=limit)
    return ligand_inputs.read_regular(path, limit, field, InputError)


def _matched_mol_block(directory: Path, manifest: dict) -> tuple[bytes, str]:
    """Verify the submitted drawing against the nomination before invoking the checker."""
    from rdkit import Chem

    nominated = _candidate_molecule(directory, manifest)
    raw = _snapshot(directory, manifest, "mol_file", 128 * 1024)
    try:
        block = raw.decode("utf-8-sig")
    except UnicodeError as error:
        raise InputError("The supplied MOL file is not valid UTF-8.") from error
    lines = block.splitlines()
    ends = [i for i, line in enumerate(lines) if line.rstrip() == "M  END"]
    if len(ends) != 1 or any(line.strip() for line in lines[ends[0] + 1:]):
        raise InputError("Supply one original MOL block ending at M  END.")
    supplied = Chem.MolFromMolBlock(block)
    if supplied is None or supplied.GetStereoGroups() or Chem.MolToSmiles(supplied) != Chem.MolToSmiles(nominated):
        raise InputError("The MOL file could not be matched to the nominated molecular structure and stereochemistry.")
    return raw, block


def _chembl_check(directory: Path, manifest: dict) -> dict:
    from chembl_structure_pipeline import checker

    raw, block = _matched_mol_block(directory, manifest)
    findings = [{"penalty": int(penalty), "finding": message} for penalty, message in checker.check_molblock(block)]
    counts = block.splitlines()[3].split()
    file_format = counts[-1] if counts and counts[-1] in ("V2000", "V3000") else "unknown"
    return {
        "status": "reported", "package_version": metadata.version("chembl_structure_pipeline"),
        "molfile_format": file_format,
        "molfile_sha256": hashlib.sha256(raw).hexdigest(), "issue_count": len(findings),
        "highest_penalty": max((issue["penalty"] for issue in findings), default=0), "issues": findings,
    }


def _rows(data: bytes, delimiter: str, required: set[str]) -> Iterator[dict[str, str]]:
    try:
        reader = csv.DictReader(StringIO(data.decode("utf-8-sig"), newline=""), delimiter=delimiter, strict=True)
        header = reader.fieldnames or []
        if len(header) != len(set(header)) or not required.issubset(header):
            raise InputError("The file does not contain the expected unique upstream column names.")
        for row in reader:
            if None in row or None in row.values():
                raise InputError("An input row does not match the upstream column count.")
            yield row
    except (csv.Error, UnicodeError) as error:
        raise InputError("The upstream table could not be read.") from error


def _only_matching_row(rows: Iterable[dict[str, str]], column: str, identifier: str) -> dict[str, str]:
    match = None
    for row in rows:
        if row[column] == identifier:
            if match is not None:
                raise InputError("The selected identifier occurs more than once in the supplied file.")
            match = row
    if match is None:
        raise InputError("The selected identifier is absent from the supplied file.")
    return match


def _number(value: str) -> float:
    try:
        result = float(value)
    except ValueError as error:
        raise InputError("An expected numeric field is missing or invalid.") from error
    if not math.isfinite(result):
        raise InputError("An expected numeric field is not finite.")
    return result


def _validate_biogen(directory: Path, manifest: dict) -> None:
    _validate_nomination(directory, manifest)
    identifier = manifest.get("compound_id")
    if not isinstance(identifier, str) or not re.fullmatch(r"Mol[1-9][0-9]{0,3}", identifier):
        raise InputError("Supply the original Biogen Internal ID, such as Mol1.")


def _biogen_solubility(directory: Path, manifest: dict) -> dict:
    from rdkit import Chem

    _validate_biogen(directory, manifest)
    nominated = _candidate_molecule(directory, manifest)
    data = _snapshot(directory, manifest, "dataset_file", 2 * 1024 * 1024)
    if hashlib.sha256(data).hexdigest() != _BIOGEN_SHA256:
        raise InputError("Supply the unmodified upstream Biogen ADME_public_set_3521.csv release.")
    rows = _rows(data, ",", {"Internal ID", "SMILES", _BIOGEN_FIELD})
    row = _only_matching_row(rows, "Internal ID", manifest["compound_id"])
    reference = ligand_inputs.parse_nominated_smiles(row["SMILES"], Chem, remove_hs=True)
    if reference is None or Chem.MolToSmiles(reference) != Chem.MolToSmiles(nominated):
        raise InputError("The original Biogen structure differs from the nominated chemical form or stereochemistry.")
    field = row[_BIOGEN_FIELD].strip()
    if not field:
        raise InputError("Biogen did not report solubility for this compound.")
    relation = next((prefix for prefix in ("<=", ">=", "<", ">") if field.startswith(prefix)), "=")
    return {
        "status": "reported", "internal_id": row["Internal ID"], "reference_sha256": _BIOGEN_SHA256,
        "solubility_ph": 6.8, "unit": "log10(ug/mL)", "relation": relation,
        "log10_solubility": _number(field if relation == "=" else field[len(relation):]),
    }


def _validate_msbuddy(directory: Path, manifest: dict) -> None:
    _validate_nomination(directory, manifest)
    version = manifest.get("msbuddy_version")
    if not isinstance(version, str) or not _MSBUDDY_VERSION.fullmatch(version):
        raise InputError("Record the numeric msbuddy release that produced the summary.")


def _formula(value: str) -> tuple:
    if not isinstance(value, str) or not 0 < len(value) <= 100:
        raise InputError("Expected one molecular formula of up to 100 characters.")
    parts = _ELEMENTS.findall(value)
    if not parts or "".join(symbol + count for symbol, count in parts) != value:
        raise InputError("The formula contains unsupported elements, isotopes, charges or syntax.")
    if len({symbol for symbol, _ in parts}) != len(parts):
        raise InputError("The formula repeats an element.")
    return tuple(sorted((symbol, int(count or 1)) for symbol, count in parts))


def _msbuddy_summary(directory: Path, manifest: dict) -> dict:
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    _validate_msbuddy(directory, manifest)
    nominated = _candidate_molecule(directory, manifest)
    if (
        len(Chem.GetMolFrags(nominated)) != 1 or Chem.GetFormalCharge(nominated)
        or any(atom.GetIsotope() for atom in nominated.GetAtoms())
    ):
        raise InputError("Formula comparison requires one neutral molecular component without isotope labels.")
    candidate_formula = rdMolDescriptors.CalcMolFormula(nominated)
    target = _formula(candidate_formula)
    data = _snapshot(directory, manifest, "summary_file", 8 * 1024 * 1024)
    row = _only_matching_row(_rows(data, "\t", _SUMMARY_COLUMNS), "identifier", manifest["candidate_id"])
    mz = _number(row["mz"])
    if mz <= 0 or not _ADDUCT.fullmatch(row["adduct"]):
        raise InputError("The feature lacks a positive precursor m/z or a recognizable ion adduct.")
    ranked: list[str] = []
    compositions = []
    for rank, key in enumerate(_RANKS, start=1):
        formula = row[key]
        if formula in ("", "NA"):
            continue
        composition = _formula(formula)
        if len(ranked) + 1 != rank or composition in compositions:
            raise InputError("Formula ranks must be consecutive and describe distinct elemental compositions.")
        ranked.append(formula)
        compositions.append(composition)
    if not ranked:
        raise InputError("msbuddy did not assign a formula to the selected feature.")
    result = {
        "status": "reported", "producer_version_supplied": manifest["msbuddy_version"],
        "summary_sha256": hashlib.sha256(data).hexdigest(), "precursor_mz": mz,
        "adduct": row["adduct"], "ranked_formulas": ranked, "nominated_formula": candidate_formula,
        "nominated_formula_rank": compositions.index(target) + 1 if target in compositions else None,
    }
    if row["estimated_fdr"] not in ("", "NA"):
        fdr = _number(row["estimated_fdr"])
        if not 0 <= fdr <= 1:
            raise InputError("The native estimated false discovery rate must be between zero and one.")
        result["top_formula_estimated_fdr"] = fdr
    return result


def msbuddy_values(report: Mapping) -> dict:
    """Recover only coherent native summary values, checking the nominated rank independently."""
    version, adduct = report.get("producer_version_supplied"), report.get("adduct")
    mz, inputs = report.get("precursor_mz"), report.get("input_sha256")
    ranked, rank = report.get("ranked_formulas"), report.get("nominated_formula_rank")
    if (report.get("method") != "msbuddy" or report.get("operation") != "native_result_reader"
            or report.get("status") != "reported" or "blocker" in report or report.get("candidate_scope_unverified")
            or not isinstance(inputs, Mapping) or inputs.keys() != {"summary_file", "ligand_candidates.tsv"}
            or inputs["summary_file"] != report.get("summary_sha256")
            or any(not isinstance(h, str) or not re.fullmatch("[0-9a-f]{64}", h)
                   for h in (report.get("manifest_sha256"), *inputs.values()))
            or not isinstance(version, str) or not _MSBUDDY_VERSION.fullmatch(version)
            or type(mz) not in (float, int) or not 0 < mz < math.inf
            or not isinstance(adduct, str) or len(adduct) > 100 or not _ADDUCT.fullmatch(adduct)
            or not isinstance(ranked, list) or not 1 <= len(ranked) <= len(_RANKS)
            or "nominated_formula_rank" not in report or (rank is not None and type(rank) is not int)):
        return {}
    try:
        target = _formula(report.get("nominated_formula"))
        formulas = [_formula(value) for value in ranked]
    except InputError:
        return {}
    expected = formulas.index(target) + 1 if target in formulas else None
    if len(set(formulas)) != len(formulas) or rank != expected:
        return {}
    values = {
        "precursor_mz": mz, "adduct": adduct, "nominated_formula": report["nominated_formula"],
        "nominated_formula_rank": rank, "ranked_formulas": ranked,
    }
    if "top_formula_estimated_fdr" in report:
        error = report["top_formula_estimated_fdr"]
        if type(error) not in (float, int) or not 0 <= error <= 1:
            return {}
        values["top_formula_estimated_fdr"] = error
    return values


SCREENS = (
    CatalogueScreen(
        key="chembl_structure_check", label="ChEMBL structure checker", kinds=("ligand",),
        purpose="Find representation problems in the original MOL file for the nominated compound.",
        operation="compute", files=("mol_file",), installed=_checker_installed, measure=_chembl_check,
        requirement="Install chembl_structure_pipeline and RDKit.", validate=_validate_nomination,
        fixed_files=("ligand_candidates.tsv",),
    ),
    CatalogueScreen(
        key="msbuddy", label="msbuddy molecular formula", kinds=("ligand",),
        purpose="Compare the nominated formula with formulas ranked for its mass spectrometry feature.",
        operation="native_result_reader", files=("summary_file",), installed=_rdkit_installed, measure=_msbuddy_summary,
        requirement="Supply the native msbuddy summary TSV and install RDKit.", validate=_validate_msbuddy,
        fixed_files=("ligand_candidates.tsv",),
    ),
    CatalogueScreen(
        key="biogen_solubility", label="Biogen measured solubility", kinds=("ligand",),
        purpose="Look up solubility at pH 6.8 for an exact chemical structure in the original Biogen study.",
        operation="native_result_reader", files=("dataset_file",),
        installed=_rdkit_installed, measure=_biogen_solubility,
        requirement="Supply the original Biogen ADME_public_set_3521.csv and install RDKit.", validate=_validate_biogen,
        fixed_files=("ligand_candidates.tsv",),
    ),
)
