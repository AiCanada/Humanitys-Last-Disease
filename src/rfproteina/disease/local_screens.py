"""Optional native screens. Only a locally reproduced installation is eligible."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import tempfile
from contextlib import suppress
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from rfproteina.disease.catalogue_screen import InputError, _unique_keys
from rfproteina.disease.screen_retirement import RETIRED_METHOD_IDS

LIGANDS = ("ligand_candidates.tsv", "ligand_smiles.txt")
INTERFERENCE = ("firefly", "nano", "redox", "thiol", "ampc", "cruzain")
CARCPNU_ORGANS = ("liver", "lung", "stomach", "breast")
CARCPNU_SEEDS = tuple(str(i) for i in range(42, 47))
MAX_RESULTS_BYTES = 8 * 1024 * 1024
FLPS_NATIVE_CASES = 8
FLPS_LINES = {
    "YEAST.9130": 64157, "YEAST.9406": 375, "YEAST.9298": 308993,
    "YEAST.9490": 56649, "human.promoters.9455": 126201,
}
# The installed executable lives outside the source checkout. Pin it and both
# reference distributions to the exact files checked for this release.
FLPS_ASSET_SHA256 = {
    "fLPS2programs/bin/linux/fLPS2": "cb4d4f85556f1a84b35520dfe1a5b68cfb39dbefeaac8f599213600341e808b5",
    "source/fLPS2programs.tar.gz": "75750a82094d9c40ba26cf483b2315b3a91da5031b0bc6315c296da6cc0388b8",
    "source/fLPS2examples.zip": "3b66c044b0811f415933c115daf8e2c05eb97119ec5d9ea68db2b80b92a82fa4",
    "fLPS2examples.tar.gz": "75690eed3ff5c6692ea1ac747aca34d460bb9e5c84bc7d1b7504823a63195438",
}
FLPS_REFERENCE_SHA256 = {
    "YEAST.9130": "4e536e9d2c95d8cf33ccb2ac98654b2ed4a9e52c918cf9f485138a56a87620bf",
    "YEAST.9406": "bf229d6a5cf0c1cc322c57076462e94aef7710cb64611d11c3015b50eadcaa4f",
    "YEAST.9298": "0a1803f889045ffe176c9784635ce9efe4ed68787bf6c34be0c934fbfb6819b4",
    "YEAST.9490": "c02bea42c979ddf8bb4ca1b34cde8a78c4a77ec6bb2cff90bdb70d6aa8754a23",
    "human.promoters.9455": "4eeac82e52553797b90e61b7eb8adfa789081ab8ea74ec36ce9d811d3c64c022",
}


def matches_flps_release(files: object) -> bool:
    """Require all five ordered comparisons. Equal lengths alone cannot override a first difference."""
    return (
        isinstance(files, dict)
        and files == {name: {"expected": lines, "observed": lines} for name, lines in FLPS_LINES.items()}
        and all(type(count) is int for check in files.values() for count in check.values())
    )


def matches_flps_record(record: dict) -> bool:
    """Require agreement between ordered comparisons, raw file identities and line diagnostics."""
    diagnostics = record.get("reference_diagnostics")
    if (not matches_flps_release(record.get("reference_files")) or not isinstance(diagnostics, dict)
            or diagnostics.keys() != FLPS_REFERENCE_SHA256.keys()):
        return False
    for name, digest in FLPS_REFERENCE_SHA256.items():
        entry = diagnostics[name]
        if not isinstance(entry, dict) or entry.get("reference_sha256") != digest:
            return False
        output = entry.get("output_sha256")
        if not isinstance(output, str) or not re.fullmatch(r"[0-9a-f]{64}", output):
            return False
        counts = {"missing_lines", "extra_lines"}
        if name == "YEAST.9490":
            counts.update(("changed_header_lines", "other_changed_lines"))
        fields = counts | {"reference_sha256", "output_sha256", "reordered_only"}
        if output != digest:
            # Only the worker's direct comparison of the two complete line lists
            # can attest to an otherwise identical file with different line endings.
            if entry.get("line_endings_only") is not True:
                return False
            fields.add("line_endings_only")
        if (entry.keys() != fields or entry["reordered_only"] is not False
                or any(type(entry[k]) is not int or entry[k] != 0 for k in counts)):
            return False
    return True


@dataclass(frozen=True)
class Nomination:
    name: str
    value: str
    kind: str
    blocker: str = ""

    def request(self, index: int) -> dict:
        return {"index": index, "kind": self.kind, "value": self.value}


def _ligands(directory: Path, candidate: str | None) -> list[Nomination]:
    from rfproteina.disease import ligand_admet, ligand_inputs

    scope, rows, error = ligand_inputs.bounded_smiles_candidates(
        directory, max_bytes=ligand_admet.MAX_INPUT_BYTES, max_rows=ligand_admet.MAX_CANDIDATES,
    )
    if error or (candidate is not None and scope == "run_ligand"):
        raise InputError("Supply a readable ligand table with named candidates for individual selection.")
    rows = list(ligand_inputs.nominated_rows(rows, candidate))
    report = {"inputs": []}
    ligand_admet.prepare_nominations(
        rows, report, limit_blocker="too_many_ligands",
        identify=lambda value, chem: ligand_admet.molecular_graph(value, chem, unsupported="unsupported_ligand"),
    )
    return [
        Nomination(item["candidate_id"], row[1] if len(row) == 2 else "", "ligand", item.get("blocker", ""))
        for item, row in zip(report["inputs"], rows, strict=True)
    ]


def data_root() -> Path:
    base = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local/share")
    return Path(os.environ.get("HUMAN_SCREENING_ROOT") or base / "human-screening").absolute()


def _chains(directory: Path, candidate: str | None, *, dna: bool) -> list[Nomination]:
    from rfproteina.disease import screen, screen_physical

    structures = screen_physical.Structures(directory)
    rows = []
    remaining = screen_physical.CHAIN_PLANNING_LIMIT
    for name, chain in structures.chain_ids.items():
        if candidate is not None and name != candidate:
            continue
        text = screen._design_text(structures.paths[name], max_bytes=remaining) if chain and remaining > 0 else None
        if text:
            remaining -= len(text.encode())
            records = screen._nonloop_category(text, "_entity_poly.")
            ragged = []
            for _, group in screen._cif_loops(text, ragged=ragged, prefixes=("_entity_poly.",)):
                records.extend(group)
            if any(screen._STRAND in columns for columns in ragged):
                rows.append(Nomination(name, "", "", "The chain records are incomplete."))
                continue
            strands = [(r, screen._strands(r.get(screen._STRAND, ""))) for r in records]
            strand = chain if any(chain in names for _, names in strands) else chain.split("_", 1)[0]
            matches = [r for r, names in strands if strand in names]
            if any(r.get("_entity_poly.nstd_monomer", "").lower() in {"yes", "y"} for r in matches):
                rows.append(Nomination(name, "", "", "Nonstandard monomers are unsupported."))
                continue
            if any(r.get("_entity_poly.type", "").lower() == "polypeptide(d)" for r in matches):
                rows.append(Nomination(name, "", "", "D-polypeptide chemistry is unsupported."))
                continue
            protein = screen_physical._polypeptide_input(text, chain)
            if protein and not protein.modified and all(
                r.get("_entity_poly.type", "").lower() == "polypeptide(l)" for r in matches
            ):
                rows.append(Nomination(name, protein.sequence, "protein"))
                continue
            if (dna and not protein and len(matches) == 1
                    and matches[0].get("_entity_poly.type", "").lower() == "polydeoxyribonucleotide"):
                sequence = "".join(matches[0].get(screen._CANONICAL, "").split()).upper()
                raw = "".join(matches[0].get(screen._ONE_LETTER, sequence).split()).upper()
                if sequence and raw == sequence and set(sequence) <= set("ACGT"):
                    rows.append(Nomination(name, sequence, "dna"))
                    continue
        rows.append(Nomination(name, "", "", "The designed chain is ambiguous, modified or unsupported."))
    if len(rows) > 256:
        raise InputError("Select a smaller batch of up to 256 chains.")
    return rows


@lru_cache(maxsize=4096)
def _sha256(path: Path, signature: tuple) -> str:
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def file_hash(path: Path) -> str:
    info = path.stat()
    if path.is_dir():
        files = {p.relative_to(path).as_posix(): file_hash(p) for p in path.rglob("*")
                 if p.is_file() and "__pycache__" not in p.parts}
        return hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()
    return _sha256(path, (info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns))


@dataclass(frozen=True)
class LocalScreen:
    key: str
    label: str
    kinds: tuple[str, ...]
    purpose: str
    model: str
    revision: str
    assets: tuple[str, ...]
    fields: tuple[str, ...]
    limitation: str
    source: str
    timeout: int = 120
    blocked: str = ""
    operation = "compute"
    default = True

    @property
    def picker_inputs(self) -> tuple[str, ...]:
        return LIGANDS if self.kinds == ("ligand",) else ("inference_samples", "inference_metrics")

    @property
    def missing_input(self) -> str:
        if self.kinds == ("ligand",):
            return "Supply ligand_candidates.tsv or one run-level ligand_smiles.txt."
        return "Identify the designed chain for each generated structure."

    @property
    def requirement(self) -> str:
        if self.key == "flps":
            return "Untested — distributed fLPS annotations have not been reproduced on this installation."
        return self.blocked or f"Install and locally verify {self.label} with its pinned assets."

    @property
    def root(self) -> Path:
        return data_root() / self.key

    @property
    def worker(self) -> Path:
        return Path(__file__).with_name("local_workers") / f"{self.key}.py"

    @property
    def environment(self) -> Path:
        # The 1.6.2 XGBoost wheel carries CPython 3.9 platform tags.
        return self.root / ("env39" if self.key == "liability_predictor" else "env")

    @property
    def python(self) -> Path:
        return self.environment / ("Scripts/python.exe" if os.name == "nt" else "bin/python")

    def identity(self) -> dict:
        if self.blocked or not self.revision or not os.access(self.python, os.X_OK):
            raise InputError(self.requirement)
        files = {name: file_hash(self.root / name) for name in (*self.assets, "environment.lock")}
        if self.key == "flps" and any(files.get(name) != sha for name, sha in FLPS_ASSET_SHA256.items()):
            raise InputError("The installed fLPS program or reference files differ from the pinned release.")
        files["worker"] = file_hash(self.worker)
        files["python"] = file_hash(self.python)
        files["adapter"] = file_hash(Path(__file__))
        package = {"metapredict": "metapredict", "aiki_sol": "aikisol", "amesformer": "graphormer"}.get(self.key)
        if package:
            sites = list(self.environment.glob(f"lib/python*/site-packages/{package}"))
            if len(sites) != 1:
                raise InputError(self.requirement)
            files["package"] = file_hash(sites[0])
        # Package additions, removals and version changes invalidate a previous check.
        distributions = sorted(p.name for p in self.environment.glob("lib/python*/site-packages/*.dist-info"))
        digest = hashlib.sha256(json.dumps([files, distributions], sort_keys=True).encode()).hexdigest()
        return {"method": self.key, "model": self.model, "revision": self.revision, "assets_sha256": digest}

    def installed(self) -> bool:
        from rfproteina.disease.ligand_inputs import read_regular

        if self.blocked:
            return False
        try:
            raw = read_regular(self.root / "verified.json", 65536, "verification", ValueError)
            record = json.loads(raw, object_pairs_hook=_unique_keys)
            if self.key == "flps" and not (
                isinstance(record, dict) and "blocker" not in record and "native_cases_matched" not in record
                and record.get("comparisons") == FLPS_NATIVE_CASES
                and record.get("history_replay") is True
                and matches_flps_record(record)
            ):
                return False
            return (isinstance(record, dict) and record.get("status") == "verified"
                    and type(record.get("comparisons")) is int and record["comparisons"] > 0
                    and record.get("identity") == self.identity())
        except (ValueError, OSError, RecursionError):
            return False

    def inputs(self, directory: Path, candidate: str | None) -> list[Nomination]:
        if self.blocked:
            raise InputError(self.blocked)
        if self.kinds == ("ligand",):
            rows = _ligands(directory, candidate)
        else:
            rows = _chains(directory, candidate, dna="nucleic" in self.kinds)
            if self.key == "flps":
                rows = [r if r.blocker or 15 <= len(r.value) <= 100000 else
                        Nomination(r.name, "", r.kind, "fLPS requires 15 to 100,000 residues for these windows.")
                        for r in rows]
            if self.key == "aiki_sol":
                # Leave two tokenizer positions for the start and end tokens.
                rows = [r if r.blocker or len(r.value) <= 1020 else
                        Nomination(r.name, "", r.kind, "Aiki-Sol would truncate this chain.") for r in rows]
        if not any(not row.blocker for row in rows):
            raise InputError(rows[0].blocker if rows else self.missing_input)
        return rows

    def invoke(self, request: list[dict], *, reference: bool = False) -> list:
        """Use a fixed program, never a run-provided command, module or checkpoint path."""
        command = [str(self.python), "-I", str(self.worker)]
        if reference:
            command.append("--reference")
        keep = ("HOME", "PATH", "LANG", "LC_ALL", "TMPDIR", "SystemRoot", "TEMP", "TMP")
        environment = {k: os.environ[k] for k in keep if k in os.environ}
        environment.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                           CUDA_VISIBLE_DEVICES="", HF_HUB_OFFLINE="1", STREAMLIT_BROWSER_GATHER_USAGE_STATS="false")
        timeout = self.timeout if not reference else (3000 if self.key == "flps" else 600)
        with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err, subprocess.Popen(
            command, cwd=self.root, env=environment, stdin=subprocess.PIPE, stdout=out, stderr=err,
            start_new_session=os.name == "posix",
        ) as proc:
            try:
                proc.communicate(json.dumps(request).encode(), timeout=timeout)
            except subprocess.TimeoutExpired:
                if os.name == "posix":
                    with suppress(ProcessLookupError):
                        os.killpg(proc.pid, signal.SIGKILL)
                else:
                    proc.kill()
                raise
            if proc.returncode:
                err.seek(max(0, err.tell() - 4096))
                raise subprocess.CalledProcessError(proc.returncode, command, stderr=err.read())
            out.seek(0)
            raw = out.read(MAX_RESULTS_BYTES + 1)
        if len(raw) > MAX_RESULTS_BYTES:
            raise InputError("The provider response exceeded the result limit.")
        output = json.loads(raw)
        if not isinstance(output, list):
            raise InputError("The provider returned an invalid result.")
        return output

    def evaluate(self, rows: list[Nomination]) -> dict:
        request = [row.request(i) for i, row in enumerate(rows) if not row.blocker]
        if not request or self.blocked:
            raise InputError(self.blocked or self.missing_input)
        response = self.invoke(request)
        if len(request) != len(response):
            raise InputError("The provider returned an incomplete batch.")
        readings = []
        replies = iter(response)
        for i, row in enumerate(rows):
            item = {"method": self.key, "candidate_id": row.name, "status": "untested"}
            if row.blocker:
                item["blocker"] = row.blocker
            else:
                answer = next(replies)
                if (not isinstance(answer, dict) or type(answer.get("index")) is not int or answer["index"] != i):
                    raise InputError("The provider returned a mismatched candidate.")
                values = answer.get("values")
                if values is None and answer.get("unsupported") is True:
                    item["blocker"] = "The native tool could not evaluate this input."
                elif not self.valid_values(values) or values.get("length", len(row.value)) != len(row.value):
                    raise InputError("The provider returned invalid measurement fields.")
                else:
                    item.update(values=values, status="reported")
            readings.append(item)
        count = sum(row["status"] == "reported" for row in readings)
        result = {"samples": readings, "attempted": len(rows), "reported": count,
                  "status": "reported" if count == len(rows) else "partial" if count else "untested"}
        if count < len(rows):
            result["blocker"] = f"{len(rows) - count} of {len(rows)} candidates could not be evaluated."
        return result

    def valid_values(self, values: object) -> bool:
        if self.key == "carcpnu" and isinstance(values, dict) and "seed_scores" in values:
            return set(values) == set(self.fields) | {"seed_scores"} and _valid_carcpnu_runs(values)
        if not isinstance(values, dict) or set(values) != set(self.fields):
            return False
        if self.key == "flps":
            return valid_annotations(values)
        if self.key == "liability_predictor":
            return all(values[name + "_call"] in (("Putative aggregator", "Non-aggregator")
                       if name in ("ampc", "cruzain") else ("Possible Interference", "No Interference"))
                       and type(values[name + "_confidence_percent"]) in (int, float)
                       and 50 <= values[name + "_confidence_percent"] <= 100 for name in INTERFERENCE)
        if self.key == "metapredict":
            return (type(values["length"]) is int and isinstance(values["disorder"], list)
                    and 0 < len(values["disorder"]) == values["length"]
                    and all(probability(score) for score in values["disorder"]))
        if self.key == "amesformer":
            return probability(values["ames_probability"])
        if self.key in ("aiki_sol", "carcpnu"):
            return all(probability(score) for score in values.values())
        if self.key == "lilly_medchem_rules":
            return (values["outcome"] in ("okmedchem", "bad0", "bad1", "bad2", "bad3")
                    and (values["demerits"] is None or (type(values["demerits"]) is int
                         and 0 <= values["demerits"] < 10**9))
                    and isinstance(values["alerts"], str) and len(values["alerts"]) <= 4096
                    and not any(ord(c) < 32 for c in values["alerts"]))
        if self.key == "picalculax":
            value = values["isoelectric_point"]
            return type(value) in (float, int) and 0 <= value <= 14
        if self.key == "bbbscope":
            return (values["classification"] in ("BBB+", "BBB\u2212")
                    and values["scope"] in ("In scope", "Edge of scope", "Out of scope")
                    and values["nearest_label"] in ("BBB+", "BBB\u2212")
                    and all(probability(values[key]) for key in ("probability", "similarity")))
        return False

    def run(self, directory: Path, candidate: str | None) -> dict:
        from rfproteina.disease import corpus_provenance, screen_retirement

        receipt = {"method": self.key, "operation": self.operation, "model": self.model,
                   "limitation": self.limitation, "corpus_provenance": corpus_provenance.declare(self.key)}
        if candidate is not None:
            receipt["candidate_id"] = candidate
        if self.key in screen_retirement.RETIRED_METHOD_IDS:
            return {**receipt, "status": "untested", "blocker": self.blocked or screen_retirement.RETIRED_NO_SIGNAL}
        try:
            rows = self.inputs(directory, candidate)
            if not self.installed():
                raise InputError(self.requirement)
            receipt.update(self.identity())
            snapshot = json.dumps([(r.name, r.value, r.kind, r.blocker) for r in rows])
            receipt["manifest_sha256"] = hashlib.sha256(snapshot.encode()).hexdigest()
            result = self.evaluate(rows)
            if self.inputs(directory, candidate) != rows or not self.installed():
                raise InputError("The input or installation changed during the calculation.")
            return {**receipt, **result}
        except InputError as exc:
            reason = str(exc)
        except subprocess.TimeoutExpired:
            reason = f"{self.label} timed out after {self.timeout} seconds."
        except (ImportError, OSError, RuntimeError, ValueError, OverflowError, csv.Error, subprocess.SubprocessError):
            reason = f"{self.label} could not process this selection."
        return {**receipt, "status": "untested", "blocker": reason}


def probability(value: object) -> bool:
    return type(value) in (float, int) and 0 <= value <= 1 and math.isfinite(value)


def _valid_carcpnu_runs(values: dict) -> bool:
    """A legacy average cannot supply or repair an individual graph run."""
    seeds = values["seed_scores"]
    if not isinstance(seeds, dict) or set(seeds) != set(CARCPNU_SEEDS):
        return False
    keys = {f"{organ}_{part}" for organ in CARCPNU_ORGANS for part in ("graph", "score")}
    if any(not isinstance(run, dict) or set(run) != keys or not all(map(probability, run.values()))
           for run in seeds.values()):
        return False
    for organ in CARCPNU_ORGANS:
        graph, score = f"{organ}_graph", f"{organ}_score"
        fp = values[f"{organ}_fingerprint"]
        if not all(map(probability, (values[graph], fp, values[score]))):
            return False
        if any(run[score] != .25 * run[graph] + .75 * fp for run in seeds.values()):
            return False
        # The native ensemble takes the mean of five float32 graph scores before fusion.
        mean = math.fsum(run[graph] for run in seeds.values()) / len(seeds)
        if not math.isclose(mean, values[graph], rel_tol=3e-7) or values[score] != .25 * values[graph] + .75 * fp:
            return False
    return True


def valid_annotations(values: dict) -> bool:
    regions = values["annotations"]
    return (type(values["length"]) is int and 15 <= values["length"] <= 100000
            and type(values["regions"]) is int and isinstance(regions, list) and len(regions) == values["regions"]
            and all(isinstance(r, dict) and set(r) == {"type", "start", "end", "count", "p", "signature"}
                    and r["type"] in ("SINGLE", "MULTIPLE", "WHOLE")
                    and all(type(r[k]) is int for k in ("start", "end", "count"))
                    and 1 <= r["start"] <= r["end"] <= values["length"] and 0 <= r["count"] <= values["length"]
                    and probability(r["p"]) and isinstance(r["signature"], str)
                    and re.fullmatch(r"\{[A-Z,]+\}", r["signature"]) for r in regions))


_PROVIDERS = (
    LocalScreen(
        "bbbscope", "BBBScope", ("ligand",),
        "Estimate blood-brain barrier permeability and check similarity to the training molecules.",
        "B3DB MACCS random forest", "6a2a9d126516a5e6f658b7167d725182595aca19",
        ("source/BBBScope.py", "source/models/rf_maccs.pkl.gz", "source/models/columns_maccs.npy",
         "source/models/ad_train_morgan.npy", "source/models/ad_train_molecules.csv"),
        ("classification", "probability", "scope", "similarity", "nearest_label"),
        "Distance from training examples limits reliability. The labels combine passage and active transport.",
        "https://github.com/yboulaamane/BBBScope",
    ),
    LocalScreen(
        "flps", "fLPS 2.0", ("protein", "peptide", "nucleic"),
        "Locate compositionally biased intervals in a protein or DNA chain.",
        "fLPS 2.0 default windows", "158f85624ffd3df856f5b953c9bc860bbc52b9a6",
        tuple(FLPS_ASSET_SHA256),
        ("length", "regions", "annotations"),
        "An enriched region describes sequence composition. Its effect on function requires separate evidence.",
        "https://github.com/pmharrison/flps2",
    ),
    LocalScreen(
        "liability_predictor", "LiabilityPredictor", ("ligand",),
        "Check six individual causes of misleading assay readings.",
        "Six released XGBoost interference classifiers", "79e666028b11fad7f50898aabd278d6e33d49f7c",
        ("source/LiabilityPredictor/assay_liability_calculator.py",
         *(f"source/LiabilityPredictor/models/assay_inter/{name}.pkl" for name in (
             "Firefly_Luciferase_counter_assay_training_set_curated_model",
             "Nano_Luciferase_counter_assay_training_set_curated_model", "Redox_training_set_curated_model",
             "Thiol_training_set_curated_model", "agg_betalac_model", "agg_cruzain_model"))),
        tuple(f"{name}_{field}" for name in INTERFERENCE for field in ("call", "confidence_percent")),
        "The authors supply no applicability distances. Each percentage is confidence in the named call.",
        "https://github.com/jimmyjbling/LiabilityPredictor",
    ),
    LocalScreen(
        "metapredict", "metapredict", ("protein", "peptide"),
        "Report the predicted intrinsic disorder score at each residue.",
        "metapredict V3 CPU", "686f2ecdc7d59a6d783056de358d4e449fae1836",
        ("source/metapredict/backend/networks/epoch099_val_loss1107.08.ckpt",
         "source/metapredict/backend/network_parameters.py"),
        ("length", "disorder"),
        "Scores describe predicted disorder for the unmodified chain. Complex formation may change it.",
        "https://github.com/idptools/metapredict",
    ),
    LocalScreen(
        "amesformer", "AmesFormer-Pro", ("ligand",),
        "Estimate the probability of a positive Ames mutagenicity label.",
        "Corrected AmesFormer-Pro", "db0916b5dfb85dc3ea6aaa12b6aa5f40c45003e8",
        ("source/pretrained_models/AmesFormer-Pro.pt", "source/graphormer/predict.py", "source/uv.lock"),
        ("ames_probability",),
        "A positive prediction needs experimental confirmation. Training records may overlap other Ames models.",
        "https://github.com/luke-a-thompson/AmesFormer",
    ),
    LocalScreen(
        "ocular_toxicity_qsar", "OcularToxicityQSAR", ("ligand",),
        "Review published eye irritation and corrosion predictions only after full reproduction.",
        "NIEHS OCUTOXDB ensemble", "4e047e02320e01849932fe8cbbbc230d1e3c8d53",
        (),
        (),
        "The licensed ADMET Predictor 9.5 pH calculation and full reproduction from ligand inputs remain unverified.",
        "https://github.com/NIEHS/OcularToxicityQSAR",
        blocked="Untested — published reproduction incomplete",
    ),
    LocalScreen(
        "aiki_sol", "Aiki-Sol v2", ("protein", "peptide"),
        "Estimate solubility for five centrifugation protocols and a separate unknown-protocol prediction.",
        "Aiki-Sol v2 canonical 147k", "d8fcbf86d2d1cffdbcfa45c4966626af42193f78",
        ("aikisol_v2_canonical_147k_full.pt", "source/aikisol/inference.py", "tokenizer/config.json",
         "tokenizer/special_tokens_map.json", "tokenizer/tokenizer_config.json", "tokenizer/vocab.txt"),
        ("3000g_10min", "6000g", "32000g", "eSol_21600g_30min", "100000g", "marginal"),
        "Experimental conditions affect solubility. The marginal output comes from its own model head.",
        "https://github.com/aikium-public/aiki-sol",
        timeout=600,
    ),
    LocalScreen(
        "carcpnu", "CarcPNU", ("ligand",),
        "Review organ-specific carcinogenicity scores for liver, lung, stomach and breast.",
        "CarcPNU v1.0.0 graph ensemble and PNU fingerprints", "5d20553772b56b368dc133b7ecd5f19e86405daf",
        ("source/scripts/model_io.py", "CarcPNU-reproducibility-v1.0.0.zip", "upstream/data/multi_task/npy_data",
         "upstream/model/multi_task/utils.py", "upstream/model/multi_task/multi_task_molecular_feature_vector.ipynb",
         "CarcPNU-reproducibility-v1.0.0/models/fingerprint/features.pt",
         "CarcPNU-reproducibility-v1.0.0/models/fingerprint/coefficients.npz",
         *(f"CarcPNU-reproducibility-v1.0.0/models/graph/seed_{seed}/baseline.pth" for seed in range(42, 47))),
        tuple(f"{organ}_{part}" for organ in CARCPNU_ORGANS
              for part in ("graph", "fingerprint", "score")),
        "These are continuous model scores. No clinical threshold or individual cancer risk is established.",
        "https://github.com/gityuling/CarcPNU",
        timeout=300,
    ),
    LocalScreen(
        "lilly_medchem_rules", "Lilly Medchem Rules", ("ligand",),
        "Report medicinal chemistry alerts and native demerits for each nominated compound.",
        "Lilly Medchem Rules default pipeline", "00b459791c79b28a9114039aeebb8d86334b0e74",
        ("source/Lilly_Medchem_Rules.py", "source/bin/mc_first_pass", "source/bin/tsubstructure",
         "source/bin/iwdemerit", "source/bin/mc_summarise", "source/queries", "source/charge_assigner"),
        ("outcome", "demerits", "alerts"),
        "Rule alerts are structural flags. A passing result gives no guarantee of safety or assay quality.",
        "https://github.com/IanAWatson/Lilly-Medchem-Rules",
        timeout=180,
    ),
    LocalScreen(
        "picalculax", "pICalculax", ("peptide", "protein"),
        "Estimate the isoelectric point of a peptide from its supported molecular representation.",
        "pICalculax rule tables and charge model", "1a6d11f9f26f5d766bce2a7b149b67f4b126ba5f",
        ("source/pICalculax.py", "source/Rules.py"),
        ("isoelectric_point",),
        "Only unmodified standard chains are supported. Condensed modified peptides need separate software.",
        "https://github.com/EBjerrum/pICalculax",
    ),
)
# BY_KEY includes archival providers used to validate previously saved receipts.
BY_KEY = {screen.key: screen for screen in _PROVIDERS}
SCREENS = tuple(screen for screen in _PROVIDERS if screen.key not in RETIRED_METHOD_IDS)
