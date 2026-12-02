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

import hashlib
import json
import math
import os
import re
import subprocess
from collections.abc import Mapping, Sequence
from functools import lru_cache
from pathlib import Path

from rfproteina.disease.catalogue_screen import CatalogueScreen, InputError
from rfproteina.disease.cellgemma_infer import FEATURE_WIDTH, parse_genes, turn_wrap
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
    "norman": "genetic",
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
    "cytokine": "cytokine",
    "clinical": "clinical",
}
_CONCENTRATION = re.compile(r"^(?:0|[1-9][0-9]*)(?:\.[0-9]+)? (?:pM|nM|uM|µM|mM|M)$")
_GENE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9-]{0,31}$")
_MANIFEST_KEYS = {"candidate_id", "dataset", "cell_index", "perturbations", "seed", "control_file"}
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
    index = path / "model.safetensors.index.json"
    if not index.is_file():
        return ()
    try:
        payload = json.loads(index.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return ()
    weight_map = payload.get("weight_map") if isinstance(payload, dict) else None
    if not isinstance(weight_map, dict):
        return ()
    return tuple(sorted({name for name in weight_map.values() if isinstance(name, str) and name}))


def weights_present(path: Path | None = None) -> bool:
    """True when the snapshot contains every decoder and every weight shard."""
    root = path if path is not None else model_dir()
    if root is None or not root.is_dir():
        return False
    names = feature_files(root) + _shards(root)
    if not names or not _shards(root):
        return False
    return all((root / name).is_file() and (root / name).stat().st_size > 0 for name in names)


def inference_python() -> Path | None:
    """The interpreter that has the CellGemma stack, never this project's."""
    root = data_root()
    if root is None:
        return None
    for parts in (("cellgemma", "venv", "bin", "python"), ("cellgemma", "venv", "Scripts", "python.exe")):
        path = root.joinpath(*parts)
        if path.is_file() and os.access(path, os.X_OK):
            return path
    return None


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

    array = np.asarray(values, dtype=np.float64)
    order = np.argsort(array)[::-1]
    ranked = [genes[int(index)] for index in order if array[int(index)] > 0]
    return " ".join(ranked[:k])


def build_prompt(perturbation_text: str, genes: Sequence[str], control: Sequence[float], baseline: Sequence[float]) -> str:
    """The model card's prompt, including the fixed preamble and section labels."""
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(control, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def _finite(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise InputError(f"A {label} value is not a finite number.")
    number = float(value)
    if not math.isfinite(number):
        raise InputError(f"A {label} value is not a finite number.")
    return number


def _text(value: object, label: str, limit: int) -> str:
    if not isinstance(value, str):
        raise InputError(f"Supply {label} as text.")
    text = value.strip()
    if not text or len(text) > limit or any(character in text for character in "\n\r\t") or not text.isprintable():
        raise InputError(f"{label} must be one printable line of at most {limit} characters.")
    return text


@lru_cache(maxsize=8)
def _cached_json(path: str, mtime_ns: int, size: int) -> object:
    del mtime_ns, size
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def _read_json(path: Path) -> object:
    if not path.is_file() or path.stat().st_size <= 0:
        raise InputError("The CellGemma snapshot is incomplete. Run scripts/install_cellgemma.py.")
    try:
        info = path.stat()
        return _cached_json(str(path), info.st_mtime_ns, info.st_size)
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise InputError("A CellGemma data file could not be read.") from exc


def _object(payload: object, label: str) -> dict:
    if not isinstance(payload, dict):
        raise InputError(f"{label} is not a JSON object.")
    return payload


def _bundled_datasets(root: Path) -> set[str]:
    payload = _read_json(root / "controls_sample.json")
    if not isinstance(payload, dict):
        raise InputError("controls_sample.json is not a JSON object.")
    return set(payload)


def _mean_deltas(root: Path, dataset: str) -> dict[str, float]:
    raw = _object(_read_json(root / "decoders" / dataset / "mean_delta_global.json"), "mean_delta_global.json")
    return {str(key).upper(): _finite(value, "mean-shift") for key, value in raw.items()}


def _expression_lookup(expression_by_gene: Mapping[str, float]) -> dict[str, float]:
    lookup: dict[str, float] = {}
    for key, value in expression_by_gene.items():
        if not isinstance(key, str) or not key.strip():
            raise InputError("An expression entry has a blank gene name.")
        gene = key.upper()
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
    genes = list(_mean_deltas(root, dataset))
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


def control_from_bundled_cell(dataset: str, source: str, cell_index: int = 0) -> tuple[dict[str, list], dict[str, object]]:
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
    root = _snapshot(model_dir())
    if dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    return list(_mean_deltas(root, dataset))


def bundled_cell(source: str, cell_index: int = 0) -> tuple[list[str], list[float], str | None]:
    """Genes, expression, and cell id of one bundled control cell."""
    root = _snapshot(model_dir())
    return _genes_and_cell(root, source, cell_index)


def bundled_cover(dataset: str, cell_index: int = 0) -> str | None:
    """The bundled dataset whose cell contains every mean-shift gene, tightest panel first."""
    root = _snapshot(model_dir())
    if dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    needed = set(_mean_deltas(root, dataset))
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
    for gene in _mean_deltas(root, dataset):
        if gene not in covered:
            return gene
    return ""


def _align(dataset: str, genes: list[str], control: list[float], deltas: Mapping[str, float]) -> list[float]:
    missing = [gene for gene in genes if gene not in deltas]
    if missing:
        raise InputError(
            f"The {dataset} control gene set does not match that decoder's mean shift. "
            f"The mean shift has no value for {missing[0]}."
        )
    extra = [gene for gene in deltas if gene not in set(genes)]
    if extra:
        raise InputError(
            f"The {dataset} control gene set does not match that decoder's mean shift. "
            f"The control has no expression for {extra[0]}."
        )
    return [max(0.0, control[index] + deltas[gene]) for index, gene in enumerate(genes)]


def _gene_list(raw_genes: object, dataset: str) -> list[str]:
    if not isinstance(raw_genes, list) or not raw_genes:
        raise InputError(f"The {dataset} control has no genes.")
    genes = []
    for gene in raw_genes:
        if not isinstance(gene, str) or not gene.strip():
            raise InputError(f"The {dataset} control contains a blank gene name.")
        genes.append(gene.upper())
    if len(genes) != len(set(genes)):
        raise InputError(f"The {dataset} control repeats a gene symbol.")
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
    return genes, [_finite(value, "control expression") for value in expression], cell_id if isinstance(cell_id, str) else None


def _genes_from_file(directory: Path, dataset: str, name: object) -> tuple[list[str], list[float], str]:
    from rfproteina.disease.catalogue_screen import local_file
    from rfproteina.disease.ligand_inputs import read_regular

    if not isinstance(name, str):
        raise InputError(
            f"The snapshot has no bundled {dataset} control cell. "
            "A real control_file whose genes match that decoder's mean shift is what this screen needs."
        )
    path = local_file(directory, name, limit=8 * 1024 * 1024)
    raw = read_regular(path, 8 * 1024 * 1024, "control_file", InputError)
    try:
        payload = json.loads(raw.decode("utf-8-sig"))
    except (UnicodeError, json.JSONDecodeError) as exc:
        raise InputError("control_file must be a UTF-8 JSON object.") from exc
    body = _object(payload, "control_file")
    if set(body) != {"genes", "expression"}:
        raise InputError("control_file must contain genes and expression, and nothing else.")
    genes = _gene_list(body.get("genes"), dataset)
    expression = body.get("expression")
    if not isinstance(expression, list) or len(expression) != len(genes):
        raise InputError("The supplied control expression does not match its gene list.")
    return genes, [_finite(value, "control expression") for value in expression], hashlib.sha256(raw).hexdigest()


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


def _sampling(root: Path) -> dict[str, object]:
    """Evaluation temperature and length, plus the snapshot's nucleus settings."""
    config = _object(_read_json(root / "generation_config.json"), "generation_config.json")
    top_k = config.get("top_k", TOP_K)
    top_p = config.get("top_p", TOP_P)
    if isinstance(top_k, bool) or not isinstance(top_k, int) or top_k < 1:
        raise InputError("generation_config.json has no usable top_k.")
    top_p = _finite(top_p, "top_p")
    if not 0 < top_p <= 1:
        raise InputError("generation_config.json has no usable top_p.")
    return {
        "do_sample": True,
        "temperature": TEMPERATURE,
        "max_new_tokens": MAX_NEW_TOKENS,
        "top_k": top_k,
        "top_p": top_p,
    }


def _decoder_ready(root: Path, dataset: str) -> None:
    config = _object(_read_json(root / "decoders" / dataset / "config.json"), f"The {dataset} decoder config")
    if config.get("input_dim") != FEATURE_WIDTH:
        raise InputError(f"The {dataset} decoder does not take {FEATURE_WIDTH} features.")
    hidden = config.get("hidden_dims")
    if not isinstance(hidden, list) or not hidden or any(isinstance(item, bool) or not isinstance(item, int) or item < 1 for item in hidden):
        raise InputError(f"The {dataset} decoder config has no hidden widths.")
    weights = root / "decoders" / dataset / "model.safetensors"
    if not weights.is_file() or weights.stat().st_size <= 0:
        raise InputError(f"The {dataset} decoder weights are not installed.")


def _render(directory: Path, candidate: str, item: Mapping, sentences: Mapping[str, str]) -> str:
    kind = item.get("kind")
    if kind == "small_molecule":
        name = _text(item.get("drug_name"), "The drug name", 200)
        concentration = _text(item.get("concentration"), "The concentration", 32)
        if _CONCENTRATION.fullmatch(concentration) is None:
            raise InputError("Write the concentration as a number, a space and a unit, such as 0.5 uM.")
        smiles = _smiles(directory, candidate, item.get("smiles"))
        return f"Drug name: {name}\nDrug SMILES: {smiles}\nConcentration: {concentration}"
    if kind in {"gene_knockdown", "cytokine"}:
        gene = _text(item.get("gene"), "The gene symbol", 32)
        if _GENE.fullmatch(gene) is None:
            raise InputError("The gene symbol is not a single HGNC-style token.")
        sentence = sentences.get(gene.upper())
        if sentence is None:
            raise InputError(f"The knowledge graph has no sentence for {gene.upper()}.")
        if kind == "gene_knockdown":
            return f"Gene knockdown: {sentence}"
        return f"{gene.upper()} {sentence}"
    if kind == "clinical":
        return _text(item.get("treatment"), "The treatment name", 300)
    raise InputError("A perturbation kind must be small_molecule, gene_knockdown, cytokine or clinical.")


def _smiles(directory: Path, candidate: str, supplied: object) -> str:
    from rfproteina.disease.ligand_inputs import named_nominations

    table = directory / "ligand_candidates.tsv"
    if table.is_file():
        names = named_nominations(directory)
        nominated = names.get(candidate)
        if nominated is not None:
            if supplied is not None and supplied != nominated:
                raise InputError("The perturbation SMILES does not match ligand_candidates.tsv.")
            return nominated
    if not isinstance(supplied, str) or not supplied.isascii() or not supplied.isprintable():
        raise InputError("Supply the compound SMILES on the small_molecule perturbation, or name it in ligand_candidates.tsv.")
    if not supplied or len(supplied) > 4096 or any(character in supplied for character in " \n\r\t|"):
        raise InputError("The SMILES must be one token of at most 4096 characters.")
    return supplied


def _perturbations(settings: Mapping) -> list[dict]:
    raw = settings.get("perturbations")
    if not isinstance(raw, list) or not 1 <= len(raw) <= MAX_PERTURBATIONS:
        raise InputError(f"Supply 1 to {MAX_PERTURBATIONS} perturbations.")
    items = []
    for item in raw:
        if not isinstance(item, dict):
            raise InputError("Each perturbation must be an object.")
        kind = item.get("kind")
        allowed = _KIND_KEYS.get(kind)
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


def prepare_job(directory: Path, settings: Mapping) -> dict:
    """Resolve one manifest against the local snapshot. This does not load the model."""
    root = _snapshot(model_dir())
    if not set(settings) <= _MANIFEST_KEYS:
        raise InputError("The manifest contains an unknown setting.")
    dataset = settings.get("dataset")
    if dataset not in DECODERS:
        raise InputError("The dataset must name one bundled CellGemma decoder.")
    cell_index = settings.get("cell_index")
    if "cell_index" in settings and (isinstance(cell_index, bool) or not isinstance(cell_index, int) or cell_index < 0):
        raise InputError("cell_index must be a non-negative integer.")
    items = _perturbations(settings)
    sentences = _kg(root) if any(item["kind"] in {"gene_knockdown", "cytokine"} for item in items) else {}
    rendered = [_render(directory, str(settings["candidate_id"]), item, sentences) for item in items]
    _decoder_ready(root, dataset)
    deltas = _mean_deltas(root, dataset)
    bundled = _bundled_datasets(root)
    control_sha = None
    if dataset in bundled:
        if "control_file" in settings:
            raise InputError(f"{dataset} has bundled control cells. Remove control_file and set cell_index.")
        if isinstance(cell_index, bool) or not isinstance(cell_index, int):
            raise InputError("Set cell_index for a bundled control cell.")
        genes, control, cell_id = _genes_and_cell(root, dataset, cell_index)
        control_source = f"bundled cell {cell_index}"
    else:
        if "cell_index" in settings:
            raise InputError(
                f"The snapshot has no bundled {dataset} control cell. "
                "Supply a real control_file whose genes match that decoder's mean shift, and omit cell_index."
            )
        genes, control, control_sha = _genes_from_file(directory, dataset, settings.get("control_file"))
        cell_id = None
        cell_index = None
        control_source = "supplied control file"
    baseline = _align(dataset, genes, control, deltas)
    prompt = build_prompt("\n".join(rendered), genes, control, baseline)
    kinds = [item["kind"] for item in items]
    family = DECODERS[dataset]
    return {
        "dataset": dataset,
        "cell_id": cell_id,
        "control_source": control_source,
        "control_sha256": control_sha,
        "decoder_family": family,
        "decoder_family_label": _FAMILY_LABEL[family],
        "decoder_matches_perturbations": all(_FAMILY_OF_KIND[kind] == family for kind in kinds),
        "cell_index": cell_index,
        "seed": _seed(settings),
        "perturbation_count": len(items),
        "perturbation_kinds": ", ".join(kinds),
        "combinatorial": len(items) > 1,
        "prompt": prompt,
        "prompt_sha256": hashlib.sha256(prompt.encode("utf-8")).hexdigest(),
        "genes": genes,
        "control_expression": control,
        "baseline": baseline,
        **_sampling(root),
    }


def validate_manifest(directory: Path, settings: dict) -> None:
    prepare_job(directory, settings)


def _expected_rows(text: str, allowed: set[str]) -> tuple[list[tuple[str, str, int]], int]:
    """Generation order, with each direction ranked from zero as the card does."""
    _up, _down, discarded = parse_genes(text, allowed)
    seen = {"up": 0, "down": 0}
    rows = []
    for direction, gene in _mentions(text, allowed):
        rows.append((direction, gene, seen[direction]))
        seen[direction] += 1
    return rows, discarded


def _check_worker_payload(job: Mapping, payload: Mapping, allowed: set[str]) -> dict:
    for key in ("prompt_sha256", "do_sample", "temperature", "max_new_tokens", "top_k", "top_p"):
        if payload.get(key) != job[key]:
            raise InputError("The runner did not use the published sampling settings.")
    text = payload.get("text")
    if not isinstance(text, str):
        raise InputError("The runner returned no generated text.")
    rows = payload.get("genes")
    if not isinstance(rows, list):
        raise InputError("The runner returned no gene table.")
    expected, discarded = _expected_rows(text, allowed)
    if len(rows) != len(expected):
        raise InputError("The gene table does not match the generated text.")
    checked = []
    for row, (direction, symbol, rank) in zip(rows, expected, strict=True):
        if not isinstance(row, dict) or row.get("symbol") != symbol or row.get("direction") != direction:
            raise InputError("The gene table does not match the generated text.")
        if row.get("model_rank") != rank:
            raise InputError("The runner reordered a residual-gene list.")
        checked.append({
            "symbol": symbol,
            "direction": direction,
            "model_rank": rank,
            "predicted_expression": _finite(row.get("predicted_expression"), "predicted expression"),
            "predicted_lfc": _finite(row.get("predicted_lfc"), "log-fold change"),
        })
    reported = payload.get("discarded_token_count")
    if isinstance(reported, bool) or not isinstance(reported, int) or reported != discarded:
        raise InputError("The runner's discarded-token count does not match the generated text.")
    return {
        "text": text,
        "genes": checked,
        "discarded_token_count": discarded,
        "up_count": sum(row["direction"] == "up" for row in checked),
        "down_count": sum(row["direction"] == "down" for row in checked),
    }


def _mentions(text: str, allowed: set[str]) -> list[tuple[str, str]]:
    mentions = []
    for token in text.split():
        if len(token) > 1 and token[0] in "+-" and token[1:].upper() in allowed:
            mentions.append(("up" if token[0] == "+" else "down", token[1:].upper()))
    return mentions


def measure(directory: Path, settings: dict) -> dict:
    """Run the local model on one manifest and return its residual genes."""
    job = prepare_job(directory, settings)
    python = inference_python()
    worker = worker_path()
    root = checkout_root()
    if python is None or worker is None or root is None:
        raise InputError("The CellGemma environment is not installed. Run scripts/install_cellgemma.py.")
    with __import__("tempfile").TemporaryDirectory(prefix="cellgemma-") as tmp:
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
                [str(python), "-I", str(worker), "--model-dir", str(_snapshot(model_dir())), "--job", str(job_path), "--out", str(out_path)],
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
        try:
            payload = json.loads(out_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as exc:
            raise InputError("The CellGemma runner did not write a result.") from exc
    if not isinstance(payload, dict):
        raise InputError("The CellGemma runner did not write a result.")
    checked = _check_worker_payload(job, payload, set(job["genes"]))
    first = checked["genes"][0] if checked["genes"] else None
    counted = {
        key: payload[key]
        for key in ("prompt_token_count", "generated_token_count")
        if isinstance(payload.get(key), int) and not isinstance(payload.get(key), bool) and payload[key] >= 0
    }
    return {
        "status": "reported",
        "repo_id": REPO_ID,
        "revision": REVISION,
        "dataset": job["dataset"],
        "control_source": job["control_source"],
        "control_cell_id": job["cell_id"],
        "control_sha256": job["control_sha256"],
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
        **counted,
        "up_count": checked["up_count"],
        "down_count": checked["down_count"],
        "discarded_token_count": checked["discarded_token_count"],
        "first_gene": None if first is None else first["symbol"],
        "first_direction": None if first is None else ("upregulated" if first["direction"] == "up" else "downregulated"),
        "first_lfc": None if first is None else first["predicted_lfc"],
        "genes": checked["genes"],
        "text": checked["text"],
    }


class CellGemmaScreen(CatalogueScreen):
    """The catalogue card. Its manifest carries settings, not an extra filename."""

    def tracked_files(self, settings: dict) -> dict[str, str]:
        names = super().tracked_files(settings)
        control = settings.get("control_file")
        if isinstance(control, str):
            names["control_file"] = control
        return names

    @property
    def missing_input(self) -> str:
        return (
            "Supply cellgemma.json with candidate_id, dataset and perturbations. "
            "Each perturbation kind is small_molecule, gene_knockdown, cytokine or clinical. "
            "More than one entry is a combinatorial perturbation. "
            "dataset names a bundled decoder: "
            + ", ".join(DECODERS)
            + ". tahoe and k562 have bundled control cells in this snapshot; set cell_index and omit control_file. "
            "Every other decoder needs a real control_file whose genes match that decoder's mean shift."
        )


SCREEN = CellGemmaScreen(
    key=METHOD_ID,
    label="CellGemma residual gene response",
    kinds=("protein", "peptide", "ligand", "nucleic"),
    purpose=(
        "Predict residual genes for a described perturbation in one control cell, "
        "then reconstruct expression with that dataset's decoder."
    ),
    operation="compute",
    files=(),
    installed=installed,
    measure=measure,
    requirement="Install the full google/cellgemma-e4b snapshot with scripts/install_cellgemma.py.",
    validate=validate_manifest,
)
