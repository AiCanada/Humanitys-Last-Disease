"""Other post-generation producers and the evidence they publish for experimental review."""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import stat
import subprocess
from collections.abc import Mapping
from dataclasses import dataclass
from functools import cached_property
from importlib import metadata, util
from pathlib import Path

from rfproteina.disease.screen_retirement import RETIRED_METHOD_IDS


@dataclass(frozen=True)
class Source:
    key: str
    label: str
    provider: str
    kind: str = ""
    metric: str = ""
    field: str = ""
    priority: bool = False


# A field names a numerical observation in a saved verdict. A metric names the exact
# producer prefix in the published table. Standalone results can be attached by method ID.
SOURCES = (
    Source(
        "posebusters",
        "PoseBusters docking and ligand checks",
        "posebusters",
        "ligand",
        "posebusters_metrics",
        priority=True,
    ),
    Source("dockq", "DockQ", "dockq", "polymer"),
    Source("prolif", "ProLIF typed interactions", "prolif", "ligand"),
    Source("geometric_fingerprint", "Geometric interaction fingerprint", "biotite", "ligand"),
    Source("fnat", "Fraction of native interface contacts", "biotite", "polymer"),
    Source("interface_geometry", "Biotite interface geometry", "biotite", "polymer"),
    Source(
        "aggrescan", "AGGRESCAN sequence score", "builtin", "polymer", field="modality_screen.aggrescan.na4vss",
        priority=True,
    ),
    Source("aggrescan3d", "Aggrescan3D static structure score", "aggrescan3d", "polymer"),
    Source("octant", "Octant exact measurement lookup", "octant", "ligand"),
    Source("chembl_panel", "ChEMBL measured safety panel", "web_client", "ligand"),
    Source("bindingdb_exact", "BindingDB exact measurement lookup", "bindingdb", "ligand"),
    Source("bindingdb_fingerprint", "BindingDB fingerprint lookup", "bindingdb_fingerprint", "ligand"),
    Source("gtopdb", "GtoPdb secondary pharmacology", "gtopdb", "ligand"),
    Source("bayesherg", "BayeshERG", "bayesherg", "ligand"),
    Source("boltz_affinity", "Boltz-2 supplied affinity result reader", "builtin", "ligand"),
    Source("foldseek_search", "Foldseek structural search", "foldseek_search", "polymer"),
    Source("foldseek_clustering", "Foldseek structural clustering", "foldseek", "polymer"),
    Source("mmseqs", "MMseqs2 human proteome search", "mmseqs", "polymer"),
    Source("gravy", "GRAVY mean hydropathy", "builtin", "polymer", field="gravy", priority=True),
    Source("instability", "Instability index", "builtin", "polymer", field="instability_index"),
    Source(
        "protein_composition",
        "Protein composition and mass",
        "builtin",
        "polymer",
        field="modality_screen.molecular_weight",
        priority=True,
    ),
    Source(
        "protein_charge",
        "Protein charge and isoelectric point",
        "builtin",
        "polymer",
        field="chemical_liability.isoelectric_point",
        priority=True,
    ),
    Source("sequence_diversity", "Sequence diversity", "builtin", "polymer", priority=True),
    Source("anarcii", "ANARCII numbering", "anarcii", "polymer"),
    Source("antibody_chemistry", "Antibody chemical liability motifs", "anarcii", "polymer"),
    Source("deepsp", "DeepSP formulation descriptors", "deepsp", "polymer"),
    Source("deepviscosity", "DeepViscosity", "deepviscosity", "polymer"),
    Source("bindingdb_chemprop", "BindingDB Chemprop D-MPNN", "chemprop", "ligand"),
    Source("bindingdb_forest", "BindingDB ExtraTrees regressor", "forest", "ligand"),
    Source(
        "ligand_composition",
        "Ligand component composition",
        "builtin",
        "ligand",
        field="modality_screen.formula_weight",
        priority=True,
    ),
    Source("openmm", "OpenMM single-structure potential difference", "openmm", "polymer"),
    Source("openfe", "OpenFE completed free-energy result reader", "builtin", "ligand"),
    Source("alchemlyb", "alchemlyb thermodynamic integration", "alchemlyb", "ligand"),
    Source("pmx", "pmx completed work and BAR result reader", "pymbar", "ligand"),
    Source("dynamics", "Trajectory dynamics", "dynamics"),
    Source("hpa", "Human Protein Atlas plasma abundance", "web_client"),
    Source("string_network", "STRING physical network lookup", "web_client"),
    Source("uniref", "UniRef50 human cluster members", "web_client"),
    Source("ensembl_paralog", "Ensembl Compara paralog lookup", "web_client"),
    Source("plasma_fold", "Supplied plasma fold change", "builtin"),
    Source("psea", "P-SEA secondary structure", "structure_metrics", "polymer", "sse_distribution", priority=True),
    Source("lddt", "Local distance difference test", "structure_metrics", metric="structure_prediction_lddt"),
    Source("ca_rmsd", "C-alpha RMSD to input", "structure_metrics", "polymer", "ca_rmsd_to_input", "ca_rmsd"),
    Source("cath_s95", "CATH S95 domain classification", "cath", "polymer"),
    Source("gearnet", "GearNet CATH classifier", "gearnet", "polymer"),
    Source("stereochemistry", "Stereochemistry", "structure_metrics", metric="chiral_accuracy", priority=True),
    Source("ccd_geometry", "CCD internal bond geometry", "structure_metrics", metric="internal_residue_bond"),
    Source(
        "clashes",
        "Steric clash fraction",
        "structure_metrics",
        metric="clash_metrics",
        field="clash_fraction",
        priority=True,
    ),
    Source("bond_length", "Element-dependent bond lengths", "structure_metrics", metric="bond_length_metrics",
           priority=True),
    Source(
        "contact_surface",
        "Contact molecular surface",
        "structure_metrics",
        metric="contact_molecular_surface",
        field="contact_ms",
    ),
    Source("toxicology_table", "Supplied toxicology concentration reader", "builtin", "ligand"),
)
BY_KEY = {source.key: source for source in SOURCES}
ATTACHMENT = "screening_observations.json"
_MAX_RECORD = 16 * 1024 * 1024


def stereochemistry_observations(record: Mapping) -> dict[tuple[str, str], tuple[float, int]]:
    """Validate candidate, category and source scale before interpreting a recorded comparison."""
    endpoints = {
        "tetrahedral_percent_correct_chirality", "non_tetrahedral_percent_correct_chirality",
        "double_bond_percent_correct_stereochemistry",
    }
    rows = record.get("observations")
    counters = ("metric_cells", "attached_observations", "sample_observations", "omitted_observations")
    if (record.get("method") != "stereochemistry" or record.get("status") != "recorded"
            or record.get("candidate_scope_unverified") or record.get("unmatched_observations")
            or "blocker" in record or not isinstance(rows, list) or not 0 < len(rows) <= 512
            or any(type(record.get(k)) is not int for k in counters)
            or record["sample_observations"] or record["omitted_observations"]):
        return {}
    checks = {}
    native_count = 0
    for row in rows:
        if not isinstance(row, Mapping) or "blocker" in row:
            return {}
        name, field, value = row.get("candidate_id"), row.get("endpoint"), row.get("value")
        if not isinstance(name, str) or not name.strip() or not isinstance(field, str):
            return {}
        endpoint = field.removeprefix("chiral_accuracy.")
        if endpoint not in endpoints or (name, endpoint) in checks:
            return {}
        if row.get("source") == "published_metrics":
            # The native percent-named metrics are fractions.
            if field == endpoint or "unit" in row:
                return {}
            maximum = 1
            native_count += 1
        elif row.get("source") == ATTACHMENT and isinstance(row.get("unit"), str):
            maximum = {"fraction": 1, "%": 100, "percent": 100}.get(row["unit"].strip().casefold())
        else:
            return {}
        if maximum is None or type(value) not in (float, int) or not 0 <= value <= maximum:
            return {}
        checks[name, endpoint] = (value, maximum)
    if native_count != record["metric_cells"] or len(rows) - native_count != record["attached_observations"]:
        return {}
    return checks


def ccd_observations(record: Mapping) -> dict[tuple[str, str], tuple[float | None, int, int]]:
    """Read native means with their own measured and total counts, preserving bond classes."""
    rows = record.get("observations")
    counters = ("metric_cells", "attached_observations", "sample_observations", "omitted_observations")
    if (record.get("method") != "ccd_geometry" or record.get("status") != "recorded"
            or record.get("candidate_scope_unverified") or record.get("unmatched_observations")
            or record.get("invalid_bond_metrics")
            or "blocker" in record or not isinstance(rows, list) or not 0 < len(rows) <= 512
            or any(type(record.get(k)) is not int for k in counters)
            or record["metric_cells"] != len(rows) or record["attached_observations"]
            or record["sample_observations"] or record["omitted_observations"]):
        return {}
    fields = {
        f"internal_residue_bond.{group}_{field}": (group, field)
        for group in ("organic_organic", "metal_organic", "metal_metal")
        for field in ("mean_rel_error", "measured_bonds", "total_bonds")
    }
    groups = {}
    for row in rows:
        if (not isinstance(row, Mapping) or row.get("source") != "published_metrics"
                or "unit" in row or "blocker" in row):
            return {}
        name, field, value = row.get("candidate_id"), row.get("endpoint"), row.get("value")
        if (not isinstance(name, str) or not name.strip() or not isinstance(field, str) or field not in fields
                or type(value) not in (int, float) or not _numeric(value) or value < 0):
            return {}
        group, key = fields[field]
        readings = groups.setdefault((name, group), {})
        if key in readings or (key != "mean_rel_error" and (value > 2**53 - 1 or int(value) != value)):
            return {}
        readings[key] = value
    result = {}
    for identity, values in groups.items():
        mean = values.get("mean_rel_error")
        measured, total = values.get("measured_bonds"), values.get("total_bonds")
        if measured is None or total is None or measured > total or (mean is None) != (measured == 0):
            return {}
        if total:
            result[identity] = mean, int(measured), int(total)
    return result


def _file(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _modules(*names: str) -> bool:
    return all(util.find_spec(name) is not None for name in names)


def _table_available(path: Path, fields: tuple[str, ...], *, forbidden: tuple[str, ...] = ()) -> bool:
    """Probe one record using the reader's schema without scanning the corpus or building a fingerprint index."""
    if not path.is_file():
        return False
    with path.open("rb") as handle:
        header = handle.readline(65537)
        first_record = handle.readline(65537)
        if not first_record.strip() or max(len(header), len(first_record)) > 65536:
            return False
    reader = csv.reader([header.decode("utf-8-sig"), first_record.decode("utf-8")], delimiter="\t", strict=True)
    columns, row = reader
    found = set(columns)
    return len(row) == len(columns) == len(found) and set(fields) <= found and found.isdisjoint(forbidden)


def _configured_file(variable: str, suffix: str = "") -> bool:
    path = os.environ.get(variable)
    return bool(path and _file(Path(path + suffix)))


def _regressor(backend: str) -> bool:
    from rfproteina.disease.ligand_regressor import RegressorUnavailableError, default_model_dir, regressor_manifest

    try:
        _, _, actual = regressor_manifest(default_model_dir(backend))
    except (OSError, RuntimeError, ValueError, RegressorUnavailableError):
        return False
    return actual == backend and _modules("rdkit", "chemprop" if backend == "chemprop" else "sklearn")


def _provider(name: str) -> bool:
    from rfproteina.disease import (
        deepsp,
        deepviscosity,
        interactions,
        ligand_regressor,
        ligand_safety,
        novelty,
        octant,
        offtarget,
        tables,
    )

    if name in {"builtin", "web_client"}:
        return True
    if name == "posebusters":
        from rfproteina.utils.pose_checks import molecule_checks_available

        return molecule_checks_available()
    if name in {"biotite", "openmm", "alchemlyb", "prolif"}:
        return _modules(name)
    if name == "pymbar":
        return _modules("pymbar", "numpy", "scipy")
    if name == "structure_metrics":
        return _modules("atomworks", "biotite", "torch")
    if name == "dynamics":
        return _modules("numpy", "biotite")
    if name == "dockq":
        return interactions.dockq_available()[0]
    if name in {"foldseek", "foldseek_search"}:
        binary = novelty.foldseek_available()
        if name == "foldseek" or not binary:
            return binary
        if os.environ.get("FOLDSEEK_DB"):
            return _configured_file("FOLDSEEK_DB", ".dbtype") and _configured_file("FOLDSEEK_DB")
        data = os.environ.get("DATA_PATH")
        banks = Path(data) / "foldseek" / "databases" if data else None
        return bool(
            banks
            and any(
                _file(prefix) and _file(Path(str(prefix) + ".dbtype"))
                for folder in banks.glob("*")
                if folder.is_dir()
                for prefix in (folder / folder.name,)
            )
        )
    if name == "mmseqs":
        return offtarget.mmseqs_available() and (
            _configured_file("HUMAN_PROTEOME") or tables.downloaded_proteome() is not None
        )
    if name == "bindingdb":
        try:
            subset = ligand_regressor.default_subset()
        except ligand_regressor.RegressorCorpusError:
            return False
        return _modules("rdkit") and _table_available(subset, ligand_safety._BINDINGDB_NEEDED)
    if name == "gtopdb":
        data = os.environ.get("DATA_PATH")
        return bool(data and _modules("rdkit") and _table_available(
            Path(data) / "gtopdb" / "gtopdb_offtarget_subset.tsv", ligand_safety._OFFTARGET_NEEDED
        ))
    if name == "octant":
        subset = octant.installed_subset()
        return bool(subset and _modules("rdkit") and _table_available(
            subset, octant.SUBSET_REQUIRED_COLUMNS, forbidden=(octant._PIC50,)
        ))
    if name in {"chemprop", "forest"}:
        return _regressor(name)
    if name == "gearnet":
        return _modules("torch") and all(
            _configured_file(env) for env in ("GEARNET_CATH_CKPT_PATH", "GEARNET_CATH_LABEL_MAPPING_PATH")
        )
    if name == "cath":
        executable = os.environ.get("FOLDSEEK_EXEC")
        return bool(executable and shutil.which(executable)) and (
            _configured_file("CATH_FOLDSEEK_DB") and _configured_file("CATH_FOLDSEEK_DB", ".dbtype")
            and _configured_file("CATH_DOMAIN_LIST")
        )
    if name == "bayesherg":
        return ligand_safety.bayesherg_installed()
    if name in {"deepsp", "deepviscosity"}:
        root = deepsp.default_models_dir()
        if not root or not _modules("torch", "h5py", "anarcii"):
            return False
        if not all(_file(root / f) for files in deepsp.DEEPSP_WEIGHTS.values() for f in files):
            return False
        if name == "deepsp":
            return True
        root = deepviscosity.default_models_dir()
        return bool(root and all(_file(root / f) for f in (*deepviscosity.model_names(), deepviscosity.SCALER_NAME)))
    if name == "anarcii":
        dist = metadata.distribution("anarcii")
        return _modules("anarcii", "torch") and any(
            p.suffix in (".pt", ".pth") and _file(Path(dist.locate_file(p))) for p in dist.files or ()
        )
    if name == "aggrescan3d":
        return bool(shutil.which("aggrescan") or shutil.which("a3d"))
    raise KeyError(name)


def installations(keys: set[str] | None = None) -> dict[str, bool]:
    sources = [s for s in SOURCES if keys is None or s.key in keys]
    states = {}
    for provider in dict.fromkeys(s.provider for s in sources if s.key not in RETIRED_METHOD_IDS):
        try:
            states[provider] = _provider(provider)
        except (OSError, ValueError, ImportError, RuntimeError, csv.Error, subprocess.SubprocessError):
            states[provider] = False
    return {s.key: s.key not in RETIRED_METHOD_IDS and states[s.provider] for s in sources}


def _json(path: Path) -> dict:
    try:
        info = path.lstat()
        if not stat.S_ISREG(info.st_mode) or info.st_size > _MAX_RECORD:
            return {}
        with path.open("rb") as stream:
            raw = stream.read(_MAX_RECORD + 1)
        value = json.loads(raw) if len(raw) <= _MAX_RECORD else None
    except (OSError, ValueError, RecursionError):
        return {}
    return value if isinstance(value, dict) else {}


def _numeric(value: object) -> bool:
    try:
        return not isinstance(value, bool) and math.isfinite(float(value))
    except (TypeError, ValueError, OverflowError):
        return False


class Evidence:
    """Read each published source once. Return coverage without pooling scales or exposing candidate sequences."""

    def __init__(self, directory: Path, example: str | None, record: Mapping | None = None, *, kind: str | None = None):
        from rfproteina.disease.screen import _metrics_path, _metrics_table

        self.directory = directory
        self.kind = kind
        rows = (record if record is not None else _json(directory / "screen.json")).get("samples")
        self.samples = (
            [row for row in rows if isinstance(row, dict) and (example is None or row.get("example_id") == example)]
            if isinstance(rows, list)
            else []
        )
        path = _metrics_path(directory)
        self.metrics = []
        if path is not None and self.safe_table(path):
            metrics, blocker = _metrics_table(directory, path)
            if not blocker:
                self.metrics = [row for row in metrics if example is None or row.get("example_id") == example]
        self.attached = _json(directory / ATTACHMENT)
        self.example = example

    @cached_property
    def candidate_ids(self) -> set[str] | None:
        from rfproteina.disease.ligand_inputs import named_nominations
        from rfproteina.disease.validation_checks import _candidates, _inventory

        candidates = _candidates(_inventory(self.directory))
        ids = {c.example_id for c in candidates if c.example_id}
        if self.kind == "ligand":
            ids.update(named_nominations(self.directory))
        return ids if candidates or ids else None

    @staticmethod
    def safe_table(path: Path) -> bool:
        try:
            info = path.lstat()
            return stat.S_ISREG(info.st_mode) and info.st_size <= _MAX_RECORD and path.resolve() == path.absolute()
        except (OSError, RuntimeError):
            return False

    @cached_property
    def _chembl_review(self) -> dict | None:
        from rfproteina.disease import chembl_panel

        path = self.directory / chembl_panel.EXPORT
        if not (path.exists() or path.is_symlink()):
            return None
        if chembl_panel.METHOD in self.attached:
            return {"export_blocker": "Review the ChEMBL export and generic attachments separately."}
        try:
            return chembl_panel.review(self.directory, self.example)
        except (ValueError, OSError, ImportError, RuntimeError, OverflowError, RecursionError):
            return {"export_blocker": "Check the ChEMBL activity page, assay metadata and named ligand table."}

    def coverage(self, source: Source, *, include_values: bool = False) -> dict:
        observations = []
        unmatched = 0

        def add(candidate: object, endpoint: str, value: object, origin: str, unit: str | None = None) -> int:
            nonlocal unmatched
            if not isinstance(candidate, str) or not candidate.strip() or (
                self.candidate_ids is not None and candidate not in self.candidate_ids
            ):
                unmatched += 1
                return 0
            if include_values and len(observations) < 512:
                row = {"candidate_id": candidate, "endpoint": endpoint, "value": float(value), "source": origin}
                if unit is not None:
                    row["unit"] = unit
                observations.append(row)
            return 1

        fields = 0
        if source.field:
            for sample in self.samples:
                value = sample
                for part in source.field.split("."):
                    value = value.get(part) if isinstance(value, dict) else None
                if _numeric(value):
                    fields += add(sample.get("example_id"), source.field, value, "screen.json")
        cells = 0
        invalid_bonds = False
        bond_candidates = set()
        if source.metric:
            for row in self.metrics:
                for key, value in row.items():
                    if not key.startswith(source.metric + "."):
                        continue
                    if _numeric(value):
                        cells += add(row.get("example_id"), key, value, "published_metrics")
                    elif source.key == "ccd_geometry" and not (
                        key.endswith("_mean_rel_error") and value.strip().lower() in ("", "nan")
                    ):
                        invalid_bonds = True
                if source.key == "ccd_geometry" and any(k.startswith(source.metric + ".") for k in row):
                    # Never join complementary fragments from different rows into one complete measurement.
                    name = row.get("example_id")
                    if name in bond_candidates:
                        invalid_bonds = True
                    bond_candidates.add(name)
        raw = self.attached.get(source.key)
        count = 0
        if isinstance(raw, list):
            for row in raw:
                if not isinstance(row, dict) or not all(
                    isinstance(row.get(k), str) and 0 < len(row[k].strip()) <= 256
                    for k in ("candidate_id", "endpoint", "unit")
                ):
                    continue
                if (self.example is None or row["candidate_id"] == self.example) and _numeric(row.get("value")):
                    count += add(row["candidate_id"], row["endpoint"], row["value"], ATTACHMENT, row["unit"])
        total = count + cells + fields
        result = {
            "method": source.key,
            "status": "recorded" if total else "untested",
            "sample_observations": fields,
            "metric_cells": cells,
            "attached_observations": count,
        }
        if unmatched:
            result["unmatched_observations"] = unmatched
        if invalid_bonds:
            result["invalid_bond_metrics"] = True
        if total and self.candidate_ids is None:
            result["candidate_scope_unverified"] = True
        if include_values:
            result.update(observations=observations, omitted_observations=total - len(observations))
        if (include_values and count
                and source.key in ("contact_surface", "dockq", "fnat", "mmseqs", "uniref", "ensembl_paralog")):
            from rfproteina.disease import (
                contact_surface_review,
                dockq_review,
                ensembl_review,
                fnat_review,
                mmseqs_review,
                uniref_review,
            )

            reviewer = {
                "dockq": dockq_review, "fnat": fnat_review, "uniref": uniref_review, "ensembl_paralog": ensembl_review,
                "mmseqs": mmseqs_review, "contact_surface": contact_surface_review,
            }[source.key]
            archive = self.directory / reviewer.ARCHIVE
            if archive.exists() or archive.is_symlink():
                result.update(reviewer.review(self.directory, result, self.example))
        if source.key == "alchemlyb" and include_values and count:
            from rfproteina.disease import alchemtest_review

            archive = self.directory / alchemtest_review.ARCHIVE
            if archive.exists() or archive.is_symlink():
                result.update(alchemtest_review.review(self.directory, result, self.example))
        if source.key == "cath_s95" and include_values and count:
            from rfproteina.disease import cath_s95_review

            archive = self.directory / cath_s95_review.ARCHIVE
            if archive.exists() or archive.is_symlink():
                result.update(cath_s95_review.review(self.directory, result, self.example))
        if source.key == "gearnet" and include_values and count:
            from rfproteina.disease import gearnet_review

            archive = self.directory / gearnet_review.ARCHIVE
            if archive.exists() or archive.is_symlink():
                result.update(gearnet_review.review(self.directory, result, self.example))
        if source.key == "plasma_fold" and include_values and count:
            from rfproteina.disease import plasma_fold_review

            archive = self.directory / plasma_fold_review.ARCHIVE
            if archive.exists() or archive.is_symlink():
                result.update(plasma_fold_review.review(self.directory, result, self.example))
        if source.key == "foldseek_search" and include_values and count:
            from rfproteina.disease import foldseek_tm_review

            archive = self.directory / foldseek_tm_review.ARCHIVE
            if archive.exists() or archive.is_symlink():
                result.update(foldseek_tm_review.review(self.directory, result, self.example))
        if source.key == "bindingdb_chemprop" and include_values and count:
            from rfproteina.disease import chemprop_review

            archive = self.directory / chemprop_review.ARCHIVE
            if archive.exists() or archive.is_symlink():
                result.update(chemprop_review.review(self.directory, result, self.example))
        if source.key == "bayesherg" and include_values and count:
            from rfproteina.disease import bayesherg_review

            archive = self.directory / bayesherg_review.ARCHIVE
            if archive.exists() or archive.is_symlink() or any(
                isinstance(row, dict) and ("source_sha256" in row or "structure_sha256" in row) for row in raw
            ):
                result.update(bayesherg_review.review(self.directory, result, self.example))
        if source.key == "chembl_panel" and (review := self._chembl_review) is not None:
            if "export_blocker" in review:
                result.update(review)
            elif include_values:
                return dict(review)
            else:
                return {k: v for k, v in review.items() if k not in ("observations", "nominees", "review_sha256")}
        return result

    def has_chain(self) -> bool:
        return any(
            isinstance(row.get("chain_of_interest"), str)
            and row["chain_of_interest"].strip().lower() not in {"", ".", "?", "nan", "none", "null"}
            for row in self.metrics
        )
