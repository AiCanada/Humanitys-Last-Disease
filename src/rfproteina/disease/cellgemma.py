"""Post-generation CellGemma screen.

CellGemma predicts the residual genes a perturbation moves, relative to a
dataset's mean shift, and a bundled decoder turns that list into expression
and log-fold change. The weights, every dataset decoder, the bundled control
cells and the gene knowledge-graph sentences are read from a local snapshot of
``google/cellgemma-e4b``. Nothing in this module downloads or invents a gene.

The perturbation text follows the model card's formats and no others:

* small molecule: ``Drug name``, ``Drug SMILES`` and ``Concentration``
* gene knockdown: ``Gene knockdown:`` plus that gene's knowledge-graph sentence
* cytokine: the gene symbol followed by its knowledge-graph sentence
* clinical: the treatment name as plain text
* combinatorial: those entries, in order, one after another

Every decoder shipped in the snapshot can be selected. The result names the
decoder's assay family. A decoder is not a pass mark, and a sampled gene list
is one draw at the published sampling settings.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import stat
import subprocess
import sys
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path

from rfproteina.disease.catalogue_screen import CatalogueScreen, InputError, local_file
from rfproteina.disease.cellgemma_infer import FEATURE_WIDTH, expression_scope_issues
from rfproteina.disease.cellgemma_infer import parse_genes as parse_genes
from rfproteina.disease.cellgemma_infer import ranked_mentions as _expected_rows
from rfproteina.disease.cellgemma_infer import turn_wrap as turn_wrap
from rfproteina.disease.ligand_inputs import read_regular
from rfproteina.disease.screening_tools import checkout_root, data_root

METHOD_ID = "cellgemma"
REPO_ID = "google/cellgemma-e4b"
REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)
TEMPERATURE = 0.7
MAX_NEW_TOKENS = 8192
TOP_K = 64
TOP_P = 0.95
SOURCE_GENES = 1000
MAX_PERTURBATIONS = 8
TIMEOUT_S = 6 * 60 * 60

#: Decoder name to the assay family named on the model card.
DECODERS = {
    "tahoe": "small_molecule",
    "l1000": "small_molecule",
    "emeraldbay": "small_molecule",
    "sciplex": "small_molecule",
    "hepg2": "genetic",
    "jurkat": "genetic",
    "k562": "genetic",
    "rpe1": "genetic",
    "vcc": "genetic",
    "norman": "genetic_activation",
    "parse": "cytokine",
    "dong": "cytokine",
    "tisch": "clinical",
}
_FAMILY_OF_KIND = {
    "small_molecule": "small_molecule",
    "gene_knockdown": "genetic",
    "cytokine": "cytokine",
    "clinical": "clinical",
}
_FAMILY_LABEL = {
    "small_molecule": "small-molecule",
    "genetic": "genetic-perturbation",
    "genetic_activation": "gene-activation",
    "cytokine": "cytokine",
    "clinical": "clinical",
}
_CONCENTRATION = re.compile(r"((?:0|[1-9][0-9]*)(?:\.[0-9]+)?) (pM|nM|uM|µM|μM|mM|M)")
_MICROMOLAR_EXPONENT = {"pM": -6, "nM": -3, "uM": 0, "µM": 0, "μM": 0, "mM": 3, "M": 6}
# A few historical panels contain dotted symbols (notably VCC).
_GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9.-]{0,31}")
_SECTION = re.compile(
    r"\b(?:Source|Mean Global prediction|Target|Drug name|Drug SMILES|Concentration|"
    r"Gene knockdown|system|user|model)\s*:",
    re.IGNORECASE,
)
_MANIFEST_KEYS = {
    "candidate_id", "dataset", "cell_index", "perturbations", "seed", "control_file", "control_source_file",
    "max_tokens", "max_new_tokens",
}
_PROFILE_FIELDS = ("genes", "predicted_expression", "predicted_lfc", "decoded_indices")
_KIND_KEYS = {
    "small_molecule": {"kind", "drug_name", "concentration", "smiles"},
    "gene_knockdown": {"kind", "gene"},
    "cytokine": {"kind", "gene"},
    "clinical": {"kind", "treatment"},
}


def model_dir() -> Path | None:
    """The local snapshot, or ``None`` when no location is configured."""
    named = os.environ.get("CELLGEMMA_MODEL", "").strip()
    if named:
        return Path(named)
    root = data_root()
    if root is None:
        return None
    return root / "cellgemma" / "cellgemma-e4b"


def _snapshot(path: Path | None) -> Path:
    if path is None or not path.is_dir():
        raise InputError("CellGemma is not installed. Run scripts/install_cellgemma.py.")
    return path


def feature_files(path: Path) -> tuple[str, ...]:
    """Every file the screen reads. The installer downloads the rest of the repo too."""
    names = [
        "config.json",
        "generation_config.json",
        "tokenizer.json",
        "tokenizer_config.json",
        "model.safetensors.index.json",
        "controls_sample.json",
        "kg_sentences.json",
    ]
    for dataset in DECODERS:
        names.extend(
            [
                f"decoders/{dataset}/config.json",
                f"decoders/{dataset}/model.safetensors",
                f"decoders/{dataset}/mean_delta_global.json",
            ]
        )
    return tuple(names)


def _shards(path: Path) -> tuple[str, ...]:
    try:
        payload = _read_json(path / "model.safetensors.index.json")
    except InputError:
        return ()
    weight_map = payload.get("weight_map") if isinstance(payload, dict) else None
    if not isinstance(weight_map, dict) or not weight_map:
        return ()
    if any(not isinstance(name, str) or not re.fullmatch(r"[\w.-]+\.safetensors", name)
           for name in weight_map.values()):
        return ()
    return tuple(sorted(set(weight_map.values())))


def weights_present(path: Path | None = None) -> bool:
    """True when the snapshot contains every decoder and every weight shard."""
    root = path if path is not None else model_dir()
    if root is None or not root.is_dir():
        return False
    shards = _shards(root)
    if not shards:
        return False
    try:
        files = (root / name for name in feature_files(root) + shards)
        return all(file.is_file() and file.stat().st_size > 0 for file in files)
    except OSError:
        return False


def _snapshot_files(root: Path, dataset: str) -> dict[str, os.stat_result]:
    """Cheap identities for the selected decoder, shared configuration and actual model shards."""
    shards = _shards(root)
    if not shards:
        raise InputError("The local model weight index does not identify its shards.")
    return {
        name: (root / name).stat() for name in feature_files(root) + shards
        if not name.startswith("decoders/") or name.startswith(f"decoders/{dataset}/")
    }


def _decoder_digest(weights: Path, size: int) -> str:
    # Hub cache snapshots may link to a shared blob. Read the resolved regular file.
    raw = read_regular(weights.resolve(strict=True), size, "decoder weights", InputError)
    return hashlib.sha256(raw).hexdigest()


def _download_revision(root: Path, files: Mapping[str, os.stat_result]) -> str | None:
    """The common commit recorded by the Hub local-dir downloader for these files."""
    commits = set()
    for name, info in files.items():
        try:
            metadata = f".cache/huggingface/download/{name}.metadata"
            lines = read_regular(local_file(root, metadata, limit=4096), 4096, "download record", InputError)
            commit, etag, stamp = lines.decode("ascii").splitlines()
            downloaded = float(stamp)
            if (not re.fullmatch(r"[a-f0-9]{40}", commit) or not re.fullmatch(r"[a-f0-9]{40}|[a-f0-9]{64}", etag)
                    or not math.isfinite(downloaded) or info.st_mtime > downloaded):
                return None
            commits.add(commit)
        except (OSError, ValueError):
            return None
    return commits.pop() if len(commits) == 1 else None


def inference_python(root: Path | None = None) -> Path | None:
    """Find this platform's dedicated interpreter under the CellGemma installation root."""
    if root is None:
        data = data_root()
        if data is None:
            return None
        root = data / "cellgemma"
    executable = "Scripts/python.exe" if sys.platform == "win32" else "bin/python"
    python = root / "venv" / executable
    return python if python.is_file() and os.access(python, os.X_OK) else None


def worker_path() -> Path | None:
    root = checkout_root()
    if root is None:
        return None
    path = root / "scripts" / "cellgemma_worker.py"
    return path if path.is_file() else None


def installed() -> bool:
    return weights_present() and inference_python() is not None and worker_path() is not None


def top_genes(values: Sequence[float], genes: Sequence[str], k: int = SOURCE_GENES) -> str:
    """The model card's ranking: ``argsort`` descending, then drop non-positive values."""
    import numpy as np

    with np.errstate(over="ignore", invalid="ignore"):
        array = np.asarray(values, dtype=np.float32)
    if array.shape != (len(genes),) or not np.isfinite(array).all():
        raise InputError("The ranking needs one finite expression value for each gene.")
    order = np.argsort(array)[::-1]
    return " ".join(genes[index] for index in order[array[order] > 0][:k])


def build_prompt(
    perturbation_text: str, genes: Sequence[str], control: Sequence[float], baseline: Sequence[float]
) -> str:
    """The model card's prompt, including the fixed preamble and section labels."""
    if "<" in perturbation_text or ">" in perturbation_text:
        raise InputError("Perturbation metadata cannot contain model turn or control tokens.")
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(control, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def _finite(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise InputError(f"A {label} value is not a finite number.")
    try:
        number = float(value)
    except OverflowError as exc:
        raise InputError(f"A {label} value is not a finite number.") from exc
    if not math.isfinite(number):
        raise InputError(f"A {label} value is not a finite number.")
    return number


def _text(value: object, label: str, limit: int) -> str:
    if not isinstance(value, str):
        raise InputError(f"Supply {label} as text.")
    text = value.strip()
    if not text or len(text) > limit or not value.isprintable():
        raise InputError(f"{label} must be one printable line of at most {limit} characters.")
    if "<" in text or ">" in text or _SECTION.search(text):
        raise InputError(f"{label} cannot contain model tokens or prompt labels.")
    return text


def _concentration(value: object) -> str:
    """Preserve the supplied dose exactly when formatting the prompt in uM."""
    match = _CONCENTRATION.fullmatch(_text(value, "The concentration", 32))
    if match is None:
        raise InputError("Write the concentration as a number, a space and a unit, such as 0.5 uM.")
    amount, unit = match.groups()
    shift = _MICROMOLAR_EXPONENT[unit]
    if shift:
        with localcontext() as context:
            context.prec = len(amount) + abs(shift)
            amount = format(Decimal(amount).scaleb(shift).normalize(), "f")
    return f"{amount} uM"


@lru_cache(maxsize=8)
def _cached_json(path: Path, inode: int, ctime_ns: int, mtime_ns: int, size: int) -> object:
    del inode, ctime_ns, mtime_ns, size
    return _control_json(path.read_bytes(), path.name)


def _read_json(path: Path) -> object:
    try:
        info = path.stat()
        if not stat.S_ISREG(info.st_mode) or info.st_size <= 0:
            raise InputError("The CellGemma snapshot is incomplete. Run scripts/install_cellgemma.py.")
        return _cached_json(path, info.st_ino, info.st_ctime_ns, info.st_mtime_ns, info.st_size)
    except OSError as exc:
        raise InputError(f"The CellGemma snapshot file {path.name} is missing or unreadable.") from exc


def _object(payload: object, label: str) -> dict:
    if not isinstance(payload, dict):
        raise InputError(f"{label} is not a JSON object.")
    return payload


def _bundled_datasets(root: Path) -> set[str]:
    payload = _read_json(root / "controls_sample.json")
    if not isinstance(payload, dict):
        raise InputError("controls_sample.json is not a JSON object.")
    return set(payload)


@dataclass(frozen=True)
class DecoderMean:
    deltas: dict[str, float]
    sha256: str


def read_decoder_mean(dataset: str, *, root: Path | None = None) -> DecoderMean:
    """Parse and fingerprint the same bytes, including on a reopened run."""
    if dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    root = _snapshot(root if root is not None else model_dir())
    path = root / "decoders" / dataset / "mean_delta_global.json"
    try:
        # A Hugging Face snapshot may use a link to its cached blob.
        path = path.resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        raise InputError(f"The {dataset} decoder is missing its mean_delta_global.json.") from exc
    raw = read_regular(path, 8 * 1024 * 1024, "mean_delta_global.json", InputError)
    values = _object(_control_json(raw, "mean_delta_global.json"), "mean_delta_global.json")
    genes = _gene_list(list(values), dataset, role="mean shift")
    deltas = {gene: _finite(value, "mean-shift") for gene, value in zip(genes, values.values(), strict=True)}
    return DecoderMean(deltas, hashlib.sha256(raw).hexdigest())


def _expression_lookup(expression_by_gene: Mapping[str, float]) -> dict[str, float]:
    lookup: dict[str, float] = {}
    for key, value in expression_by_gene.items():
        gene = _gene_symbol(key, "supplied expression source")
        number = _finite(value, "control expression")
        if gene in lookup and lookup[gene] != number:
            raise InputError(f"The expression source has two values for {gene}.")
        lookup[gene] = number
    return lookup


def build_control_document(dataset: str, expression_by_gene: Mapping[str, float]) -> dict[str, list]:
    """A control file whose genes are that decoder's mean-shift keys, in file order.

    Expression is copied from the supplied measurement. A mean-shift gene with
    no value is refused. Extra genes in the measurement are left out.
    """
    root = _snapshot(model_dir())
    if dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    genes = list(read_decoder_mean(dataset, root=root).deltas)
    lookup = _expression_lookup(expression_by_gene)
    missing = [gene for gene in genes if gene not in lookup]
    if missing:
        raise InputError(
            f"The {dataset} control gene set does not match that decoder's mean shift. "
            f"The control has no expression for {missing[0]}."
        )
    return {"genes": genes, "expression": [lookup[gene] for gene in genes]}


def prefer_gene_id(
    token: str,
    approved: Mapping[str, Sequence[str]],
    previous: Mapping[str, Sequence[str]],
    alias: Mapping[str, Sequence[str]],
) -> str | None:
    """The one HGNC id ``token`` names.

    A current approved symbol is that gene even when another gene still lists
    the same text as an alias. A previous symbol or an alias is used only when
    it belongs to one gene.
    """
    for table in (approved, previous, alias):
        found = set(table.get(token, ()))
        if len(found) == 1:
            return next(iter(found))
        if found:
            return None
    return None


def library_log1p(count: float, total: float, target: float) -> float:
    """One gene's log1p value after its library is scaled to ``target``.

    ``count`` is a raw or expected count. ``total`` is the sum of the library
    those counts came from. The result is ``log1p(count / total * target)``,
    the library-size normalization named on the CellGemma model card.
    """
    if not math.isfinite(total) or total <= 0 or not math.isfinite(target) or target <= 0:
        raise InputError("The expression library size is not a positive finite total.")
    if not math.isfinite(count) or count < 0:
        raise InputError("An expected count is not a finite non-negative number.")
    return math.log1p(count / total * target)


def control_from_bundled_cell(
    dataset: str, source: str, cell_index: int = 0
) -> tuple[dict[str, list], dict[str, object]]:
    """Copy one bundled cell onto ``dataset``'s mean-shift gene order.

    The copy is that cell's expression. It is not a new measurement for ``dataset``.
    """
    root = _snapshot(model_dir())
    if source not in _bundled_datasets(root):
        raise InputError(f"The snapshot has no bundled {source} control cell.")
    genes, values, cell_id = _genes_and_cell(root, source, cell_index)
    document = build_control_document(dataset, dict(zip(genes, values, strict=True)))
    return document, {
        "dataset": dataset,
        "gene_count": len(document["genes"]),
        "expression_source": "bundled cell",
        "source_dataset": source,
        "source_cell_index": cell_index,
        "source_cell_id": cell_id,
    }


def bundled_dataset_names() -> set[str]:
    """Datasets that ship a control cell in this snapshot."""
    root = _snapshot(model_dir())
    return set(_bundled_datasets(root))


def mean_shift_genes(dataset: str) -> list[str]:
    """Gene symbols of one decoder's mean shift, in file order."""
    return list(read_decoder_mean(dataset).deltas)


def bundled_cell(source: str, cell_index: int = 0) -> tuple[list[str], list[float], str | None]:
    """Genes, expression, and cell id of one bundled control cell."""
    root = _snapshot(model_dir())
    return _genes_and_cell(root, source, cell_index)


def bundled_cover(dataset: str, cell_index: int = 0) -> str | None:
    """The bundled dataset whose cell contains every mean-shift gene, tightest panel first."""
    root = _snapshot(model_dir())
    if dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    needed = set(read_decoder_mean(dataset, root=root).deltas)
    ranked: list[tuple[int, str]] = []
    for source in _bundled_datasets(root):
        genes, _values, _cell_id = _genes_and_cell(root, source, cell_index)
        if needed <= set(genes):
            ranked.append((len(genes) - len(needed), source))
    if not ranked:
        return None
    return min(ranked)[1]


def first_uncovered_gene(dataset: str, cell_index: int = 0) -> str:
    """The first mean-shift gene that no bundled cell measures."""
    root = _snapshot(model_dir())
    covered: set[str] = set()
    for source in _bundled_datasets(root):
        genes, _values, _cell_id = _genes_and_cell(root, source, cell_index)
        covered.update(genes)
    for gene in read_decoder_mean(dataset, root=root).deltas:
        if gene not in covered:
            return gene
    return ""


def _align(
    dataset: str, genes: list[str], control: list[float], deltas: Mapping[str, float],
) -> tuple[list[float], list[float]]:
    """Use the reference's float32 arithmetic before ordering ties or clipping the shift."""
    import numpy as np

    missing = [gene for gene in genes if gene not in deltas]
    if missing:
        raise InputError(
            f"The {dataset} control gene set does not match that decoder's mean shift. "
            f"The mean shift has no value for {missing[0]}."
        )
    measured = set(genes)
    extra = [gene for gene in deltas if gene not in measured]
    if extra:
        raise InputError(
            f"The {dataset} control gene set does not match that decoder's mean shift. "
            f"The control has no expression for {extra[0]}."
        )
    with np.errstate(over="ignore", invalid="ignore"):
        values = np.asarray(control, dtype=np.float32)
        shift = np.asarray([deltas[gene] for gene in genes], dtype=np.float32)
        shifted = values + shift
    if not np.isfinite(shifted).all():
        raise InputError("The baseline exceeds the model's finite expression range.")
    return values.tolist(), np.maximum(0.0, shifted).tolist()


def _gene_symbol(gene: object, label: str) -> str:
    if not isinstance(gene, str) or _GENE.fullmatch(gene) is None:
        raise InputError(f"Each gene name in the {label} must be one HGNC-style ASCII symbol.")
    return gene.upper()


def _gene_list(raw_genes: object, dataset: str, *, role: str = "control") -> list[str]:
    if not isinstance(raw_genes, list) or not raw_genes:
        raise InputError(f"The {dataset} {role} has no genes.")
    genes = [_gene_symbol(gene, f"{dataset} {role}") for gene in raw_genes]
    if len(genes) != len(set(genes)):
        raise InputError(f"The {dataset} {role} repeats a gene symbol.")
    return genes


def _genes_and_cell(root: Path, dataset: str, cell_index: int) -> tuple[list[str], list[float], str | None]:
    controls = _object(_read_json(root / "controls_sample.json"), "controls_sample.json")
    block = _object(controls.get(dataset), f"The bundled controls have no {dataset} entry.")
    cells = block.get("cells")
    if not isinstance(cells, list) or not cells:
        raise InputError(f"The bundled {dataset} controls have no cells.")
    genes = _gene_list(block.get("genes"), dataset)
    if cell_index >= len(cells):
        raise InputError(f"The bundled {dataset} controls have {len(cells)} cells.")
    cell = _object(cells[cell_index], f"The bundled {dataset} cell is not an object.")
    expression = cell.get("expression")
    if not isinstance(expression, list) or len(expression) != len(genes):
        raise InputError(f"The bundled {dataset} cell expression does not match its gene list.")
    cell_id = cell.get("cell_id")
    values = [_finite(value, "control expression") for value in expression]
    return genes, values, cell_id if isinstance(cell_id, str) else None


@dataclass(frozen=True)
class ControlPair:
    """Validated bytes and the values decoded from that exact control pair."""

    genes: list[str]
    expression: list[float]
    control_bytes: bytes
    source_bytes: bytes
    control_sha256: str
    source_sha256: str
    assay_matched: bool | None
    source_dataset: str | None
    measured_only: bool = False


def _control_json(raw: bytes, label: str) -> object:
    def unique(pairs: list[tuple[str, object]]) -> dict:
        result = dict(pairs)
        if len(result) != len(pairs):
            raise InputError(f"The {label} contains a duplicate JSON key.")
        return result

    def nonfinite(_token: str) -> None:
        raise InputError(f"The {label} contains a value that is not a finite number.")

    try:
        return json.loads(raw.decode("utf-8-sig"), object_pairs_hook=unique, parse_constant=nonfinite)
    except InputError:
        raise
    except (ValueError, RecursionError) as exc:
        raise InputError(f"The {label} must contain valid UTF-8 JSON.") from exc


def _control_values(raw: bytes, dataset: str) -> tuple[list[str], list[float]]:
    body = _object(_control_json(raw, "control_file"), "control_file")
    if set(body) != {"genes", "expression"}:
        raise InputError("control_file must contain genes and expression, and nothing else.")
    genes = _gene_list(body.get("genes"), dataset)
    expression = body.get("expression")
    if not isinstance(expression, list) or len(expression) != len(genes):
        raise InputError("The supplied control expression does not match its gene list.")
    return genes, [_finite(value, "control expression") for value in expression]


def _control_bytes(directory: Path, name: object, role: str, limit: int) -> bytes:
    path = local_file(directory, name, limit=limit)
    return read_regular(path, limit, role, InputError)


def _genes_from_file(directory: Path, dataset: str, name: object) -> tuple[list[str], list[float], str]:
    if not isinstance(name, str):
        raise InputError("control_file must name a run-relative profile.")
    raw = _control_bytes(directory, name, "control_file", 8 * 1024 * 1024)
    genes, expression = _control_values(raw, dataset)
    return genes, expression, hashlib.sha256(raw).hexdigest()


def _assay_match(metadata: dict, dataset: str) -> bool | None:
    """Use explicit source declarations, including the original bundled-cell receipts."""
    evidence = set()
    for key in ("assay_matched", "same_source_assay"):
        if key in metadata:
            if type(metadata[key]) is not bool:
                raise InputError(f"The source record {key} must be a boolean.")
            evidence.add(metadata[key])
    if metadata.get("profile_type") == "cross_study_reference":
        evidence.add(False)
    elif metadata.get("profile_type") == "same_assay_reference":
        evidence.add(True)
    source = metadata.get("source_dataset")
    if metadata.get("expression_source") == "bundled cell" and isinstance(source, str) and source and source != dataset:
        evidence.add(False)
    if len(evidence) > 1:
        raise InputError("The source record gives conflicting assay match information.")
    return next(iter(evidence), None)


def h5ad_control_names(dataset: str, *, measured_only: bool = False) -> tuple[str, str]:
    """The two run-local filenames identify the selected H5AD import mode."""
    stem = f"{dataset}.measured" if measured_only else f"{dataset}.custom"
    return f"{stem}.json", f"{stem}.source.json"


def _h5ad_names(dataset: str, control_name: object) -> tuple[str, str] | None:
    if isinstance(control_name, str):
        basename = Path(control_name).name.lower()
        for measured_only in (False, True):
            names = h5ad_control_names(dataset, measured_only=measured_only)
            if basename == names[0]:
                return names
    return None


def read_control_pair(
    directory: Path, dataset: str, control_name: str, source_name: str, expected_genes: Sequence[str],
    *, mean_sha256: str | None = None,
) -> ControlPair:
    """Read a profile and its provenance once and validate them against this decoder."""
    try:
        info = directory.lstat()
    except OSError as exc:
        raise InputError("The control pair directory is missing or unreadable.") from exc
    if not stat.S_ISDIR(info.st_mode) or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
        raise InputError("The control pair must be in a directory without a symbolic link.")
    control = _control_bytes(directory, control_name, "control_file", 8 * 1024 * 1024)
    genes, expression = _control_values(control, dataset)
    imported = _h5ad_names(dataset, control_name)
    measured_only = imported == h5ad_control_names(dataset, measured_only=True)
    if imported and (control_name, source_name) != imported:
        raise InputError("Keep the original H5AD pair together, including for a measured-only preview.")
    if measured_only:
        measured = set(genes)
        if genes != [g for g in expected_genes if g in measured]:
            raise InputError("Use the original measured-only pair in decoder order.")
    elif genes != list(expected_genes):
        raise InputError("The control genes differ from the decoder panel or its order.")
    source = _control_bytes(directory, source_name, "source record", 16 * 1024 * 1024)
    metadata = _control_json(source, "source record")
    if not isinstance(metadata, dict) or metadata.get("dataset") != dataset:
        raise InputError("The source record must identify the matching dataset.")
    if type(metadata.get("gene_count")) is not int or metadata["gene_count"] != len(genes):
        raise InputError("The source record gene_count does not match the control.")
    if metadata.get("measured_only", False) is not measured_only:
        raise InputError("The source record and control disagree on measured-only preview mode.")
    if measured_only and metadata.get("assay_matched") is not False:
        raise InputError("A measured-only preview must remain unmatched.")
    if imported and (
        type(metadata.get("assay_matched")) is not bool or metadata.get("source_dataset") != "custom H5AD control"
        or dataset == "l1000" or min(expression) < 0 or not any(expression)
        or type(metadata.get("decoder_gene_count")) is not int or metadata["decoder_gene_count"] != len(expected_genes)
        or not all(isinstance(metadata.get(key), str) and re.fullmatch(r"[0-9a-f]{64}", metadata[key])
                   for key in ("control_sha256", "mean_delta_global_sha256", "h5ad_sha256"))
    ):
        scope = "measured-only preview" if measured_only else "custom control"
        raise InputError(f"The H5AD {scope} requires valid expression, its source record and file digests.")
    digest = hashlib.sha256(control).hexdigest()
    if "control_sha256" in metadata and metadata["control_sha256"] != digest:
        raise InputError("The source record control_sha256 does not match the control bytes.")
    for key in ("mean_delta_global_sha256", "mean_delta_sha256"):
        if key in metadata:
            if mean_sha256 is None:
                mean_sha256 = read_decoder_mean(dataset).sha256
            if metadata[key] != mean_sha256:
                raise InputError(f"The source record {key} does not match the decoder's mean_delta_global.json.")
    origin = metadata.get("source_dataset")
    source_dataset = origin.strip() if isinstance(origin, str) else ""
    if measured_only:
        source_dataset = f"a measured-only H5AD preview ({len(genes)} of {len(expected_genes)} decoder genes)"
    return ControlPair(
        genes=genes,
        expression=expression,
        control_bytes=control,
        source_bytes=source,
        control_sha256=digest,
        source_sha256=hashlib.sha256(source).hexdigest(),
        assay_matched=_assay_match(metadata, dataset),
        source_dataset=source_dataset if source_dataset.isprintable() and 0 < len(source_dataset) <= 200 else None,
        measured_only=measured_only,
    )


def _kg(root: Path) -> dict[str, str]:
    raw = _object(_read_json(root / "kg_sentences.json"), "kg_sentences.json")
    sentences: dict[str, str] = {}
    for key, value in raw.items():
        if not isinstance(key, str) or not isinstance(value, str) or not value.strip():
            raise InputError("A knowledge-graph sentence is missing.")
        gene = key.upper()
        if gene in sentences and sentences[gene] != value.strip():
            raise InputError(f"The knowledge graph has two sentences for {gene}.")
        sentences[gene] = value.strip()
    return sentences


def _sampling(root: Path, settings: Mapping) -> dict[str, object]:
    """Evaluation temperature and length, plus the snapshot's nucleus settings."""
    if "max_tokens" in settings and "max_new_tokens" in settings:
        raise InputError("Specify only one output budget, max_tokens or max_new_tokens.")
    budget = settings.get("max_tokens", settings.get("max_new_tokens", MAX_NEW_TOKENS))
    if type(budget) is not int or not 1 <= budget <= MAX_NEW_TOKENS:
        raise InputError(f"max_tokens must be an integer from 1 through {MAX_NEW_TOKENS}.")
    config = _object(_read_json(root / "generation_config.json"), "generation_config.json")
    top_k = config.get("top_k", TOP_K)
    top_p = config.get("top_p", TOP_P)
    top_p = _finite(top_p, "top_p")
    if type(top_k) is not int or top_k != TOP_K or top_p != TOP_P:
        raise InputError(f"CellGemma requires top_k={TOP_K} and top_p={TOP_P} in generation_config.json.")
    return {
        "do_sample": True,
        "temperature": TEMPERATURE,
        "max_new_tokens": budget,
        "top_k": top_k,
        "top_p": top_p,
    }


def _decoder_ready(root: Path, dataset: str) -> None:
    config = _object(_read_json(root / "decoders" / dataset / "config.json"), f"The {dataset} decoder config")
    if config.get("input_dim") != FEATURE_WIDTH:
        raise InputError(f"The {dataset} decoder does not take {FEATURE_WIDTH} features.")
    hidden = config.get("hidden_dims")
    if not isinstance(hidden, list) or not hidden or any(
        isinstance(item, bool) or not isinstance(item, int) or item < 1 for item in hidden
    ):
        raise InputError(f"The {dataset} decoder config has no hidden widths.")
    weights = root / "decoders" / dataset / "model.safetensors"
    if not weights.is_file() or weights.stat().st_size <= 0:
        raise InputError(f"The {dataset} decoder weights are not installed.")


def _render(item: Mapping, sentences: Mapping[str, str], nominated: str | None) -> str:
    kind = item.get("kind")
    if kind == "small_molecule":
        name = _text(item.get("drug_name"), "The drug name", 200)
        concentration = _concentration(item.get("concentration"))
        smiles = _smiles(nominated, item.get("smiles"))
        return f"Drug name: {name}\nDrug SMILES: {smiles}\nConcentration: {concentration}"
    if kind in {"gene_knockdown", "cytokine"}:
        gene = _text(item.get("gene"), "The gene symbol", 32)
        if _GENE.fullmatch(gene) is None:
            raise InputError("The gene symbol is not a single HGNC-style token.")
        sentence = sentences.get(gene.upper())
        if sentence is None or sentence.upper() == gene.upper():
            raise InputError(f"The knowledge graph has no sentence for {gene.upper()}.")
        # Real entries are blocks of interaction lines. Keep their newlines verbatim.
        if (not sentence.replace("\n", "").isprintable() or "\n\n" in sentence
                or _SECTION.search(sentence) or "<" in sentence or ">" in sentence):
            raise InputError(f"The knowledge-graph text for {gene.upper()} contains invalid prompt formatting.")
        if kind == "gene_knockdown":
            return f"Gene knockdown: {sentence}"
        return f"{gene.upper()} {sentence}"
    if kind == "clinical":
        return _text(item.get("treatment"), "The treatment name", 300)
    raise InputError("A perturbation kind must be small_molecule, gene_knockdown, cytokine or clinical.")


def _ligand_nomination(directory: Path, candidate: str) -> tuple[str | None, str | None]:
    from rfproteina.disease.ligand_admet import MAX_CANDIDATES, MAX_INPUT_BYTES, valid_candidate_id
    from rfproteina.disease.ligand_inputs import named_rows_from_bytes, unique_named_smiles

    name = "ligand_candidates.tsv"
    try:
        (directory / name).lstat()
    except FileNotFoundError:
        return None, None
    except OSError as exc:
        raise InputError("The ligand_candidates.tsv nomination table could not be inspected.") from exc
    try:
        raw = read_regular(local_file(directory, name, limit=MAX_INPUT_BYTES), MAX_INPUT_BYTES, name, InputError)
    except InputError as exc:
        raise InputError(f"Could not read ligand_candidates.tsv. {exc}") from exc
    try:
        rows = named_rows_from_bytes(raw, max_rows=MAX_CANDIDATES)
    except (csv.Error, ValueError) as exc:
        raise InputError("Check the header and rows of the ligand_candidates.tsv nomination table.") from exc
    try:
        nominated = unique_named_smiles(rows, candidate)
    except ValueError as exc:
        raise InputError("ligand_candidates.tsv must have one complete row for the nominated candidate.") from exc
    if nominated is not None and not valid_candidate_id(candidate):
        raise InputError("Use a valid named ligand candidate ID for the matching ligand_candidates.tsv row.")
    return nominated, hashlib.sha256(raw).hexdigest()


def _smiles(nominated: str | None, supplied: object) -> str:
    if nominated is not None and supplied is not None and supplied != nominated:
        raise InputError("The perturbation SMILES does not match ligand_candidates.tsv.")
    smiles = nominated if nominated is not None else supplied
    if not isinstance(smiles, str):
        raise InputError(
            "Supply the compound SMILES on the small_molecule perturbation, or name it in ligand_candidates.tsv."
        )
    if not (0 < len(smiles) <= 4096 and smiles.isascii() and smiles.isprintable()) or " " in smiles or "|" in smiles:
        raise InputError("The SMILES must be one printable ASCII token of at most 4096 characters.")
    return smiles


def _perturbations(settings: Mapping) -> list[dict]:
    raw = settings.get("perturbations")
    if not isinstance(raw, list) or not 1 <= len(raw) <= MAX_PERTURBATIONS:
        raise InputError(f"Supply 1 to {MAX_PERTURBATIONS} perturbations.")
    items = []
    for item in raw:
        if not isinstance(item, dict):
            raise InputError("Each perturbation must be an object.")
        kind = item.get("kind")
        allowed = _KIND_KEYS.get(kind) if isinstance(kind, str) else None
        if allowed is None or not set(item) <= allowed or any(key not in item for key in allowed - {"smiles"}):
            raise InputError("A perturbation is missing a field or contains an unknown field.")
        items.append(item)
    return items


def _seed(settings: Mapping) -> int:
    if "seed" not in settings:
        return 0
    seed = settings["seed"]
    if isinstance(seed, bool) or not isinstance(seed, int) or not 0 <= seed <= 2**31 - 1:
        raise InputError("The seed must be an integer from 0 through 2147483647.")
    return seed


def _installed_reference(root: Path, dataset: str, mean: DecoderMean) -> ControlPair:
    try:
        return read_control_pair(
            root.parent / "controls", dataset, f"{dataset}.json", f"{dataset}.source.json",
            list(mean.deltas), mean_sha256=mean.sha256,
        )
    except InputError as exc:
        raise InputError(
            f"The installed {dataset} reference could not be used. {exc} "
            f"Verify {dataset}.json and {dataset}.source.json with scripts/build_cellgemma_controls.py --check "
            "or set control_file to your run-local profile."
        ) from exc


def _pending_control_files(directory: Path, dataset: str, pair: ControlPair) -> dict[str, bytes]:
    pending = {}
    for name, raw in ((f"{dataset}.json", pair.control_bytes), (f"{dataset}.source.json", pair.source_bytes)):
        if os.path.lexists(directory / name):
            if _control_bytes(directory, name, name, 16 * 1024 * 1024) != raw:
                raise InputError(f"The run already contains a different {name}. Set control_file to choose a profile.")
        else:
            pending[name] = raw
    return pending


def prepare_job(directory: Path, settings: Mapping, *, snapshot: Path | None = None) -> dict:
    """Resolve one manifest against the local snapshot. This does not load the model."""
    root = _snapshot(model_dir() if snapshot is None else snapshot)
    if not set(settings) <= _MANIFEST_KEYS:
        raise InputError("The manifest contains an unknown setting.")
    sampling = _sampling(root, settings)
    dataset = settings.get("dataset")
    if not isinstance(dataset, str) or dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    cell_index = settings.get("cell_index")
    if "cell_index" in settings and (isinstance(cell_index, bool) or not isinstance(cell_index, int) or cell_index < 0):
        raise InputError("cell_index must be a non-negative integer.")
    items = _perturbations(settings)
    sentences = _kg(root) if any(item["kind"] in {"gene_knockdown", "cytokine"} for item in items) else {}
    nominated = None
    ligand_provenance = {}
    chemicals = [item for item in items if item["kind"] == "small_molecule"]
    if chemicals:
        nominated, table_sha = _ligand_nomination(directory, settings["candidate_id"])
        source = "ligand_candidates.tsv" if nominated is not None else "manifest"
        if len(chemicals) > 1:
            if any(not item.get("smiles") for item in chemicals):
                raise InputError("Supply an explicit SMILES for each small molecule in a multi-drug description.")
            if nominated is not None:
                if not any(item["smiles"] == nominated for item in chemicals):
                    raise InputError("No drug in the manifest matches the nominated SMILES in ligand_candidates.tsv.")
                source = "manifest with nomination verified in ligand_candidates.tsv"
            # Each drug has its own structure. The single candidate row cannot name its co-treatments.
            nominated = None
        ligand_provenance = {
            "ligand_structure_source": source,
            "ligand_candidates_sha256": table_sha,
        }
    rendered = [_render(item, sentences, nominated) for item in items]
    _decoder_ready(root, dataset)
    mean = read_decoder_mean(dataset, root=root)
    bundled = _bundled_datasets(root)
    control_sha = None
    pair = None
    if "control_source_file" in settings and "control_file" not in settings:
        raise InputError("Set control_file when specifying control_source_file.")
    supplied = settings.get("control_file")
    if _h5ad_names(dataset, supplied) and "control_source_file" not in settings:
        raise InputError("Keep control_source_file with the imported H5AD control to verify the assay and scale.")
    if "cell_index" in settings and "control_file" in settings:
        raise InputError("Choose either a bundled cell_index or a custom control_file, never both.")
    if dataset in bundled and "control_file" not in settings:
        if isinstance(cell_index, bool) or not isinstance(cell_index, int):
            raise InputError("Set cell_index for a bundled control cell.")
        genes, control, cell_id = _genes_and_cell(root, dataset, cell_index)
        control_source = f"bundled cell {cell_index}"
    else:
        if "cell_index" in settings:
            raise InputError(
                f"The snapshot has no bundled {dataset} control cell. "
                "Omit cell_index to use its installed reference or specify your own control_file."
            )
        cell_id = None
        if "control_file" not in settings:
            pair = _installed_reference(root, dataset, mean)
            _pending_control_files(directory, dataset, pair)
        elif "control_source_file" in settings:
            pair = read_control_pair(
                directory, dataset, settings["control_file"], settings["control_source_file"],
                list(mean.deltas), mean_sha256=mean.sha256,
            )
        if pair is None:
            genes, control, control_sha = _genes_from_file(directory, dataset, settings["control_file"])
            control_source = "supplied control file"
        else:
            genes, control, control_sha = pair.genes, pair.expression, pair.control_sha256
            control_source = "a documented reference profile"
    # Only the explicitly requested, checked H5AD preview can have a partial
    # panel. Never invent control values or mean shifts for unmeasured genes.
    deltas = {g: mean.deltas[g] for g in genes} if pair and pair.measured_only else mean.deltas
    control, baseline = _align(dataset, genes, control, deltas)
    prompt = build_prompt("\n".join(rendered), genes, control, baseline)
    kinds = [item["kind"] for item in items]
    family = DECODERS[dataset]
    return {
        "dataset": dataset,
        "cell_id": cell_id,
        "control_source": control_source,
        "control_sha256": control_sha,
        "mean_delta_global_sha256": mean.sha256,
        "control_source_sha256": pair.source_sha256 if pair else None,
        "control_source_dataset": pair.source_dataset if pair else None,
        "control_assay_matched": pair.assay_matched if pair else None,
        "decoder_family": family,
        "decoder_family_label": _FAMILY_LABEL[family],
        "decoder_matches_perturbations": all(_FAMILY_OF_KIND[kind] == family for kind in kinds),
        "cell_index": cell_index,
        "seed": _seed(settings),
        "perturbation_count": len(items),
        "ligand_provenance": ligand_provenance,
        "perturbation_kinds": ", ".join(kinds),
        "combinatorial": len(items) > 1,
        "prompt": prompt,
        "prompt_sha256": hashlib.sha256(prompt.encode("utf-8")).hexdigest(),
        "genes": genes,
        "control_expression": control,
        "baseline": baseline,
        **sampling,
    }


def validate_manifest(directory: Path, settings: dict) -> None:
    prepare_job(directory, settings)


def _check_worker_payload(job: Mapping, payload: Mapping) -> dict:
    for key in ("prompt_sha256", "do_sample", "temperature", "max_new_tokens", "top_k", "top_p"):
        actual = payload.get(key)
        if type(actual) is not type(job[key]) or actual != job[key]:
            raise InputError("The runner did not use the requested prompt and sampling settings.")
    text = payload.get("text")
    if not isinstance(text, str):
        raise InputError("The runner returned no generated text.")
    rows = payload.get("genes")
    if not isinstance(rows, list):
        raise InputError("The runner returned no gene table.")
    control_by_gene = dict(zip(job["genes"], job["control_expression"], strict=True))
    expected, discarded = _expected_rows(text, set(control_by_gene))
    if len(rows) != len(expected):
        raise InputError("The gene table does not match the generated text.")
    reported = payload.get("discarded_token_count")
    if isinstance(reported, bool) or not isinstance(reported, int) or reported != discarded:
        raise InputError("The runner's discarded-token count does not match the generated text.")
    prompt_tokens = payload.get("prompt_token_count")
    generated = payload.get("generated_token_count")
    ended = payload.get("ended_with_stop_token")
    if (type(prompt_tokens) is not int or prompt_tokens <= 0 or type(generated) is not int
            or not 0 <= generated <= job["max_new_tokens"] or type(ended) is not bool
            or (generated == 0 and (ended or text.strip()))
            or (generated == 1 and ended and expected)):
        raise InputError("The runner returned inconsistent generation counts or an unknown stopping condition.")
    up = Counter(symbol for direction, symbol, _ in expected if direction == "up")
    down = Counter(symbol for direction, symbol, _ in expected if direction == "down")
    mentions = up + down
    repeated = {gene for gene, count in mentions.items() if count > 1}
    issues = []
    if not expected:
        issues.append("The sampled output contained no signed gene recognized in this dataset. "
                      "The cell's response remains unknown.")
    if not ended:
        issues.append("The sample reached the output limit before an end token." if generated == job["max_new_tokens"]
                      else "The sample stopped without an end token.")
    scope_issues = expression_scope_issues(job)
    issues.extend(scope_issues)
    allow_estimates = ended and job["decoder_matches_perturbations"] and not scope_issues
    if expected and not allow_estimates:
        issues.append("Expression estimates were withheld for this sample.")
    if repeated:
        issues.append("Repeated genes have no single expression estimate in this sample.")
    checked = []
    for row, (direction, symbol, rank) in zip(rows, expected, strict=True):
        if not isinstance(row, dict) or row.get("symbol") != symbol or row.get("direction") != direction:
            raise InputError("The gene table does not match the generated text.")
        if type(row.get("model_rank")) is not int or row["model_rank"] != rank:
            raise InputError("The runner reordered a residual-gene list.")
        reading = {"symbol": symbol, "direction": direction, "model_rank": rank}
        if allow_estimates and symbol not in repeated:
            expression = _finite(row.get("predicted_expression"), "predicted expression")
            if expression < 0:
                raise InputError("The runner returned negative predicted expression.")
            change = _finite(row.get("predicted_lfc"), "log-fold change")
            # The worker computes both values in Python float and JSON preserves those floats exactly.
            if change != expression - control_by_gene[symbol]:
                raise InputError("The reported change disagrees with the predicted expression minus the "
                                 "control expression for that gene.")
            reading.update(predicted_expression=expression, predicted_lfc=change)
        checked.append(reading)
    status = "partial" if issues else "reported"
    return {
        "status": status if checked else "untested",
        **({"blocker": " ".join(issues)} if issues else {}),
        "text": text,
        "genes": checked,
        "discarded_token_count": discarded,
        "prompt_token_count": prompt_tokens,
        "generated_token_count": generated,
        "ended_with_stop_token": ended,
        "up_count": up.total(),
        "down_count": down.total(),
        "distinct_gene_count": len(mentions),
        "repeated_gene_count": len(repeated),
        "conflicting_gene_count": len(up.keys() & down.keys()),
    }


def _expression_profile(job: Mapping, checked: Mapping) -> dict:
    """Scatter validated estimates onto the mean prediction in control-panel order.

    Only complete, unambiguous samples support a dense profile. A gene omitted
    from the residual list retains its baseline, which may differ from control.
    """
    if checked["status"] != "reported":
        return {}
    genes = job["genes"]
    positions = {gene: index for index, gene in enumerate(genes)}
    expression = list(job["baseline"])
    decoded = []
    for row in checked["genes"]:
        index = positions[row["symbol"]]
        expression[index] = row["predicted_expression"]
        decoded.append(index)
    changes = [
        _finite(value - control, "log-fold change")
        for value, control in zip(expression, job["control_expression"], strict=True)
    ]
    profile = {
        "genes": genes, "predicted_expression": expression, "predicted_lfc": changes, "decoded_indices": decoded,
    }
    return {"expression_profile": profile, "expression_profile_sha256": _profile_digest(profile)}


def _profile_digest(profile: Mapping) -> str:
    raw = json.dumps(profile, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    return hashlib.sha256(raw).hexdigest()


def _profile_context_digest(record: Mapping) -> str:
    """Bind a new local profile to the run inputs, sampling settings and ordered signed rows.

    This consistency check survives the omission of free text from local history.
    The separately checked profile digest includes the values and ordered indices.
    """
    fields = (
        "expression_profile_sha256", "manifest_sha256", "input_sha256", "prompt_sha256",
        "control_sha256", "control_source_sha256", "mean_delta_global_sha256", "decoder_weights_sha256",
        "ligand_candidates_sha256", "dataset", "cell_index", "control_assay_matched", "perturbation_kinds",
        "revision", "expected_revision", "seed", "temperature", "top_k", "top_p", "do_sample",
        "prompt_token_count", "generated_token_count", "max_new_tokens", "ended_with_stop_token",
    )
    return _profile_digest({
        "version": 1, "context": {field: record[field] for field in fields if field in record},
        "directions": [row["direction"] for row in record["genes"]],
    })


def _profile_scope_valid(record: Mapping) -> bool:
    dataset = record.get("dataset")
    matched = record.get("control_assay_matched")
    if (not isinstance(dataset, str) or dataset not in DECODERS
            or record.get("decoder_family", DECODERS[dataset]) != DECODERS[dataset]
            or (matched is not None and matched is not True) or expression_scope_issues(record)):
        return False
    if "perturbation_kinds" in record:
        kinds = record["perturbation_kinds"]
        if not isinstance(kinds, str) or len(kinds) > 160:
            return False
        parts = kinds.split(", ")
        if len(parts) > MAX_PERTURBATIONS or any(_FAMILY_OF_KIND.get(part) != DECODERS[dataset] for part in parts):
            return False
    limit = record.get("max_new_tokens", MAX_NEW_TOKENS)
    tokens = record.get("generated_token_count", limit)
    return type(limit) is int and type(tokens) is int and 1 < tokens <= limit <= MAX_NEW_TOKENS


def _profile_rows_match(record: Mapping, profile: Mapping) -> bool:
    counts = {"up": 0, "down": 0}
    rows = record["genes"]
    for index, row in zip(profile["decoded_indices"], rows, strict=True):
        if not isinstance(row, Mapping) or row.get("symbol") != profile["genes"][index]:
            return False
        direction = row.get("direction")
        rank = row.get("model_rank")
        if direction not in ("up", "down") or type(rank) is not int or rank != counts[direction]:
            return False
        counts[direction] += 1
        for key in ("predicted_expression", "predicted_lfc"):
            if type(row.get(key)) not in (int, float) or row[key] != profile[key][index]:
                return False
    for field, expected in (
        ("up_count", counts["up"]), ("down_count", counts["down"]), ("distinct_gene_count", len(rows)),
        ("repeated_gene_count", 0), ("conflicting_gene_count", 0),
    ):
        if field in record and (type(record[field]) is not int or record[field] != expected):
            return False
    first = rows[0]
    return (
        record.get("first_gene", first["symbol"]) == first["symbol"]
        and record.get("first_direction", first["direction"] + "regulated") == first["direction"] + "regulated"
        and ("first_lfc" not in record or (
            type(record["first_lfc"]) in (int, float) and record["first_lfc"] == first["predicted_lfc"]
        ))
    )


def _control_hashes_agree(record: Mapping) -> bool:
    """Compare the bytes consumed by the reader with the catalogue's before/after snapshots."""
    if "input_sha256" not in record:
        return True  # Older measurements may have only the reader's file digests.
    snapshots = record["input_sha256"]
    if not isinstance(snapshots, Mapping):
        return False
    for name, field in (("control_file", "control_sha256"), ("control_source_file", "control_source_sha256")):
        digest = snapshots.get(name)
        if name in snapshots and (not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{64}", digest)):
            return False
        if field in record and record[field] != digest:
            return False
    return True


def inputs_match(directory: Path, record: Mapping) -> bool | None:
    """Compare the recorded run files without consulting model assets or rewriting a manifest.

    False means changed or unavailable. None means the receipt lacks the
    fingerprints needed to verify its inputs.
    """
    if not _control_hashes_agree(record):
        return False
    manifest = record.get("manifest_sha256")
    fingerprints = record.get("input_sha256")
    if (not isinstance(manifest, str) or not re.fullmatch("[0-9a-f]{64}", manifest)
            or not isinstance(fingerprints, dict)):
        return None
    try:
        raw = _control_bytes(directory, SCREEN.manifest_name, "manifest", 64 * 1024)
        if hashlib.sha256(raw).hexdigest() != manifest:
            return False
        settings = _control_json(raw, "manifest")
        if not isinstance(settings, dict):
            return False
        for field in ("dataset", "cell_index", "seed"):
            value = settings.get(field, 0 if field == "seed" else None)
            if field in record and (type(record[field]) is not type(value) or record[field] != value):
                return False
        if "candidate_id" in record and record["candidate_id"] != settings.get("candidate_id"):
            # Local history may have removed a private path or sequence from the label.
            from rfproteina.disease.mcp_api import _redact

            if record["candidate_id"] != _redact(settings["candidate_id"]):
                return False
        files = SCREEN.tracked_files(settings)
        if set(fingerprints) != set(files):
            return None
        for key, name in files.items():
            data = _control_bytes(directory, name, key, 16 * 1024 * 1024)
            if hashlib.sha256(data).hexdigest() != fingerprints[key]:
                return False
        if any(item["kind"] == "small_molecule" for item in _perturbations(settings)):
            if "ligand_candidates_sha256" not in record:
                return None
            _, digest = _ligand_nomination(directory, settings["candidate_id"])
            if digest != record["ligand_candidates_sha256"]:
                return False
    except (KeyError, OSError, TypeError, ValueError, RecursionError):
        return False
    return True


def profile_csv(record: Mapping) -> bytes | None:
    """Validate the local dense result independently of the public signed-mention preview."""
    profile = record.get("expression_profile")
    if (record.get("method", METHOD_ID) != METHOD_ID or record.get("status") != "reported"
            or record.get("ended_with_stop_token") is not True
            or record.get("decoder_matches_perturbations") is not True or not _profile_scope_valid(record)
            or not _control_hashes_agree(record)
            or not isinstance(profile, dict) or set(profile) != set(_PROFILE_FIELDS)):
        return None
    genes, expression, changes, decoded = (profile[key] for key in _PROFILE_FIELDS)
    rows = record.get("genes")
    if not all(isinstance(items, list) for items in (genes, expression, changes, decoded, rows)):
        return None
    size = len(genes)
    if (not 0 < size == len(expression) == len(changes) <= 65_536
            or not 0 < len(decoded) == len(rows) <= min(size, MAX_NEW_TOKENS)
            or any(type(i) is not int or not 0 <= i < size for i in decoded)
            or any(not isinstance(g, str) or g != g.upper() or not _GENE.fullmatch(g) for g in genes)):
        return None
    positions = set(decoded)
    if len(positions) != len(decoded) or len(set(genes)) != size:
        return None
    if not _profile_rows_match(record, profile):
        return None
    # Older local profiles have only the vector digest. Never replace it on replay.
    if "expression_context_sha256" in record:
        try:
            if record["expression_context_sha256"] != _profile_context_digest(record):
                return None
        except (TypeError, ValueError, RecursionError):
            return None
    # Gene tokens start with an ASCII letter or digit. Numbers are serialized only
    # after type and finiteness checks, so no field can contain spreadsheet formulas.
    lines = ["gene,predicted_expression,predicted_lfc,residual_source"]
    for i, symbol in enumerate(genes):
        try:
            if _finite(expression[i], "expression") < 0:
                return None
            _finite(changes[i], "change")
        except InputError:
            return None
        source = "decoder" if i in positions else "mean_baseline"
        lines.append(f"{symbol},{expression[i]},{changes[i]},{source}")
    if record.get("expression_profile_sha256") != _profile_digest(profile):
        return None
    return ("\r\n".join(lines) + "\r\n").encode("ascii")


def measure(directory: Path, settings: dict) -> dict:
    """Run the local model on one manifest and return its residual genes."""
    snapshot = _snapshot(model_dir())
    dataset = settings.get("dataset")
    if not isinstance(dataset, str) or dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    files = _snapshot_files(snapshot, dataset)
    weights_name = f"decoders/{dataset}/model.safetensors"
    weights = snapshot / weights_name
    weights_size = files[weights_name].st_size
    weights_sha256 = _decoder_digest(weights, weights_size)
    job = prepare_job(directory, settings, snapshot=snapshot)
    job["decoder_weights_sha256"] = weights_sha256
    job["decoder_weights_size"] = weights_size
    python = inference_python()
    worker = worker_path()
    root = checkout_root()
    if python is None or worker is None or root is None:
        raise InputError("The CellGemma environment is not installed. Run scripts/install_cellgemma.py.")
    with tempfile.TemporaryDirectory(prefix="cellgemma-") as tmp:
        folder = Path(tmp)
        job_path = folder / "job.json"
        out_path = folder / "out.json"
        job_path.write_text(json.dumps(job), encoding="utf-8")
        env = os.environ.copy()
        env["PYTHONPATH"] = str(root / "src") + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        env["HF_HUB_OFFLINE"] = "1"
        env["TRANSFORMERS_OFFLINE"] = "1"
        env["TOKENIZERS_PARALLELISM"] = "false"
        try:
            finished = subprocess.run(
                [str(python), "-I", str(worker), "--model-dir", str(snapshot),
                 "--job", str(job_path), "--out", str(out_path)],
                cwd=root,
                env=env,
                capture_output=True,
                text=True,
                timeout=TIMEOUT_S,
                check=False,
            )
        except subprocess.TimeoutExpired as exc:
            raise InputError("CellGemma did not finish within 6 hours.") from exc
        if finished.returncode != 0 or not out_path.is_file():
            tail = (finished.stderr or finished.stdout or "").strip().splitlines()
            detail = tail[-1][:300] if tail else "The CellGemma runner failed."
            raise InputError(detail)
        raw = _control_bytes(folder, out_path.name, "CellGemma worker output", 16 * 1024 * 1024)
        payload = _control_json(raw, "CellGemma worker output")
    if not isinstance(payload, dict):
        raise InputError("The CellGemma runner did not write a result.")
    current = _snapshot_files(snapshot, dataset)
    if files.keys() != current.keys() or any(
        not os.path.samestat(before, current[name]) or before.st_size != current[name].st_size
        or before.st_mtime_ns != current[name].st_mtime_ns or before.st_ctime_ns != current[name].st_ctime_ns
        for name, before in files.items()
    ) or _decoder_digest(weights, weights_size) != weights_sha256:
        raise InputError("A CellGemma model file changed during screening. Run this screen again.")
    revision = _download_revision(snapshot, files)
    checked = _check_worker_payload(job, payload)
    first = checked["genes"][0] if checked["genes"] else None
    ligand_provenance = job["ligand_provenance"]
    if ligand_provenance:
        _, current_sha = _ligand_nomination(directory, settings["candidate_id"])
        if current_sha != ligand_provenance["ligand_candidates_sha256"]:
            raise InputError("ligand_candidates.tsv changed during CellGemma screening. Run this screen again.")
    return {
        **checked,
        **_expression_profile(job, checked),
        **ligand_provenance,
        "repo_id": REPO_ID,
        "revision": revision,
        "revision_source": "local Hugging Face download records" if revision else "unverified",
        "expected_revision": REVISION,
        "dataset": job["dataset"],
        "control_source": job["control_source"],
        "control_cell_id": job["cell_id"],
        "control_sha256": job["control_sha256"],
        "mean_delta_global_sha256": job["mean_delta_global_sha256"],
        "decoder_weights_sha256": weights_sha256,
        "control_source_sha256": job["control_source_sha256"],
        "control_source_dataset": job["control_source_dataset"],
        "control_assay_matched": job["control_assay_matched"],
        "decoder_family": job["decoder_family"],
        "decoder_family_label": job["decoder_family_label"],
        "decoder_matches_perturbations": job["decoder_matches_perturbations"],
        "cell_index": job["cell_index"],
        "seed": job["seed"],
        "combinatorial": job["combinatorial"],
        "perturbation_count": job["perturbation_count"],
        "perturbation_kinds": job["perturbation_kinds"],
        "temperature": job["temperature"],
        "top_k": job["top_k"],
        "top_p": job["top_p"],
        "max_new_tokens": job["max_new_tokens"],
        "do_sample": True,
        "prompt_sha256": job["prompt_sha256"],
        "first_gene": None if first is None else first["symbol"],
        "first_direction": ("upregulated" if first["direction"] == "up" else "downregulated") if first else None,
        "first_lfc": first.get("predicted_lfc") if first else None,
    }


class CellGemmaScreen(CatalogueScreen):
    """Check reference availability in the picker and pin the chosen pair at execution."""

    workload = "Local model inference on CPU or GPU"

    def run(self, directory: Path, candidate: str | None) -> dict:
        record = super().run(directory, candidate)
        if record.get("status") not in ("reported", "partial"):
            return record
        # The generic runner verifies tracked control files. The manifest can
        # also change while the model is running, including after auto-pinning.
        try:
            raw = _control_bytes(directory, self.manifest_name, "manifest", 64 * 1024)
            unchanged = hashlib.sha256(raw).hexdigest() == record["manifest_sha256"]
        except (OSError, InputError):
            unchanged = False
        if not unchanged or not _control_hashes_agree(record):
            keep = ("method", "operation", "corpus_provenance", "candidate_id", "manifest_sha256")
            subject = "manifest" if not unchanged else "control or source record"
            return {
                **{key: record[key] for key in keep}, "status": "untested",
                "blocker": f"The CellGemma {subject} changed or became unavailable. Run this screen again.",
            }
        if "expression_profile" in record:
            record["expression_context_sha256"] = _profile_context_digest(record)
        return record

    def measurement_inputs(self, directory: Path, candidate: str | None) -> tuple[dict, str]:
        from rfproteina.disease.screen_input_files import input_writer_lock, publish_new_files

        settings, digest = self.inputs(directory, candidate)
        if "control_file" in settings or "cell_index" in settings:
            return settings, digest

        dataset = settings["dataset"]
        pinned = {**settings, "control_file": f"{dataset}.json", "control_source_file": f"{dataset}.source.json"}
        limit = 64 * 1024
        manifest = directory / self.manifest_name

        def manifest_hash() -> str:
            return hashlib.sha256(_control_bytes(directory, self.manifest_name, "manifest", limit)).hexdigest()

        try:
            with input_writer_lock(directory / ".cellgemma-controls.lock"):
                if manifest_hash() != digest:
                    # A second worker may have finished pinning this exact selection.
                    current, current_digest = self.inputs(directory, candidate)
                    if current == pinned:
                        return current, current_digest
                    raise InputError("The CellGemma manifest changed during control selection. Run this screen again.")
                root = _snapshot(model_dir())
                pair = _installed_reference(root, dataset, read_decoder_mean(dataset, root=root))
                pending = _pending_control_files(directory, dataset, pair)
                raw = (json.dumps(pinned, indent=2) + "\n").encode("utf-8")
                if len(raw) > limit:
                    raw = json.dumps(pinned, separators=(",", ":")).encode("utf-8")
                if len(raw) > limit:
                    raise InputError("Adding the control filenames would exceed the 64 KiB CellGemma manifest limit.")
                with tempfile.TemporaryDirectory(dir=directory, prefix=".cellgemma-manifest-") as staging:
                    staged = Path(staging) / self.manifest_name
                    with staged.open("xb") as stream:
                        staged.chmod(stat.S_IMODE(manifest.stat().st_mode))
                        stream.write(raw)
                        stream.flush()
                        os.fsync(stream.fileno())
                    with publish_new_files(directory, pending, prefix=".cellgemma-controls-"):
                        if _pending_control_files(directory, dataset, pair) or manifest_hash() != digest:
                            raise InputError("A CellGemma input changed while attaching controls. Retry the screen.")
                        os.replace(staged, manifest)
        except OSError as exc:
            raise InputError(
                f"Could not save the {dataset} control pair in this run. Check write access and conflicting filenames."
            ) from exc
        return pinned, hashlib.sha256(raw).hexdigest()

    def tracked_files(self, settings: dict) -> dict[str, str]:
        names = super().tracked_files(settings)
        for field in ("control_file", "control_source_file"):
            if field in settings:
                names[field] = settings[field]
        return names

    @property
    def missing_input(self) -> str:
        return (
            "Supply cellgemma.json with candidate_id, dataset and perturbations. "
            "Each perturbation kind is small_molecule, gene_knockdown, cytokine or clinical. "
            "More than one entry is a combinatorial perturbation. "
            "dataset names a bundled decoder: "
            + ", ".join(DECODERS)
            + ". Select a bundled tahoe or k562 cell with cell_index. Other datasets use the installed reference. "
            "For a custom profile, replace cell_index with control_file and control_source_file. "
            "Use max_tokens for a shorter sample (1024 or 2048). The default is 8192."
        )


SCREEN = CellGemmaScreen(
    key=METHOD_ID,
    label="CellGemma residual gene response",
    kinds=("protein", "peptide", "ligand", "nucleic"),
    purpose=(
        "Show which genes the model expects to respond differently from the dataset average. "
        "When the sample supports an estimate, compare predicted expression with the chosen control profile."
    ),
    operation="compute",
    files=(),
    installed=installed,
    measure=measure,
    requirement="Install the full google/cellgemma-e4b snapshot with scripts/install_cellgemma.py.",
    validate=validate_manifest,
)
