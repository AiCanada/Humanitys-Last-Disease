"""Convert a local AnnData raw-count matrix to one documented CellGemma control.

Read only the selected matrix and annotations. Dense matrices are read in row
blocks and compressed sparse arrays stay sparse. The importer never loads a
model, modifies the source, or stores cell identifiers in the run.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import stat
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

from rfproteina.disease import cellgemma
from rfproteina.disease.catalogue_screen import InputError
from rfproteina.disease.ligand_inputs import read_regular
from rfproteina.disease.screen_input_files import publish_new_files

_BLOCK = 1_048_576
_ANNOTATION_BLOCK = 65_536
_CODING = {"protein_coding", "protein-coding", "protein-coding gene", "gene with protein product"}
_GeneIndex = dict[str, tuple[str, bool] | None]


def _hgnc_index(table: Path) -> tuple[_GeneIndex, str]:
    """Index approved symbols and stable identifiers from one local HGNC release."""
    raw = read_regular(table, 64 * 1024 * 1024, "HGNC table", InputError)
    columns = {"hgnc_id", "symbol", "status", "locus_group", "ensembl_gene_id"}
    lookup: _GeneIndex = {}
    try:
        rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t", strict=True)
        header = rows.fieldnames or []
        if not columns.issubset(header) or len(header) != len(set(header)):
            raise InputError("Use the tab-separated HGNC complete set with its original header.")
        for row in rows:
            if None in row or any(row[name] is None for name in columns):
                raise InputError("The HGNC table contains an incomplete row.")
            if row["status"] != "Approved":
                continue
            symbol = row["symbol"].strip().upper()
            identity = row["hgnc_id"].strip().upper()
            if not symbol or not row["locus_group"] or not re.fullmatch(r"HGNC:\d+", identity) or identity in lookup:
                raise InputError("The HGNC table contains an invalid or duplicate gene record.")
            record = (symbol, row["locus_group"] == "protein-coding gene")
            for name in (identity, symbol, row["ensembl_gene_id"].strip().upper()):
                if name:
                    lookup[name] = None if name in lookup else record
    except (csv.Error, UnicodeDecodeError) as exc:
        raise InputError("The HGNC table must be a UTF-8 tab-separated file.") from exc
    if not lookup:
        raise InputError("The HGNC table contains no approved symbols.")
    return lookup, hashlib.sha256(raw).hexdigest()


def _coding_symbol(token: object, index: _GeneIndex | None, annotated_coding: bool) -> str | None:
    if not isinstance(token, str) or not token or not token.isascii() or token != token.strip():
        raise InputError("The H5AD has a missing or invalid gene identifier.")
    name = token.upper()
    if index is not None:
        # The suffix is an Ensembl version, not part of the stable identifier. Keep
        # dots on symbols such as those in the historical VCC panel.
        if re.fullmatch(r"ENSG[0-9]+\.[0-9]+", name):
            name = name.split(".")[0]
        found = index.get(name)
        if found is None:
            raise InputError("The HGNC table cannot uniquely resolve an H5AD feature. Check the identifier column.")
        name, coding = found
        if not coding:
            if annotated_coding:
                raise InputError("The H5AD and the HGNC table disagree on a protein-coding annotation.")
            return None
    elif re.fullmatch(r"ENSG[0-9]+(?:\.[0-9]+)?|HGNC:\d+", name):
        raise InputError("Select an HGNC symbol column or provide --hgnc to resolve gene identifiers.")
    # The HGNC complete set also has coding entries containing an underscore
    # or ending in @. They contribute to library size even when absent from
    # every decoder. Only exact decoder labels enter the model prompt.
    if len(name) > 32 or not re.fullmatch(r"[A-Z0-9][A-Z0-9._-]*@?", name):
        raise InputError("The H5AD contains an invalid protein-coding HGNC symbol.")
    return name


def _node(group: h5py.Group, key: str) -> h5py.Group | h5py.Dataset:
    """Only read data contained in the fingerprinted H5AD file."""
    if (not isinstance(group, h5py.Group) or not isinstance(key, str) or not key or "/" in key
            or key in {".", ".."} or "\x00" in key or not isinstance(group.get(key, getlink=True), h5py.HardLink)):
        raise InputError("The requested H5AD matrix or annotation is missing or linked.")
    node = group[key]
    if isinstance(node, h5py.Dataset) and (node.is_virtual or node.external):
        raise InputError("The H5AD contains an external or virtual array.")
    return node


def _vector(group: h5py.Group, key: str, *, length: int | None = None, numeric: bool = False) -> h5py.Dataset:
    node = _node(group, key)
    if (not isinstance(node, h5py.Dataset) or node.ndim != 1 or (length is not None and len(node) != length)
            or (numeric and node.dtype.kind not in "iu")):
        raise InputError("Invalid H5AD vector dimensions or index type.")
    return node


@dataclass(frozen=True)
class _Annotation:
    """H5AD column storage. Category codes and missing-value masks stay on disk."""

    values: h5py.Dataset
    mask: h5py.Dataset | None
    codes: h5py.Dataset | None

    def expand(self, labels: np.ndarray, missing: object) -> np.ndarray:
        if self.codes is None:
            return labels
        result = np.full(len(self.codes), missing, dtype=labels.dtype)
        for start in range(0, len(self.codes), _ANNOTATION_BLOCK):
            block = slice(start, start + _ANNOTATION_BLOCK)
            codes = self.codes[block]
            if np.any(codes < -1) or np.any(codes >= len(labels)):
                raise InputError("Invalid H5AD category index.")
            present = codes != -1
            dest = result[block]
            dest[present] = labels[codes[present]]
        return result

    def strings(self) -> np.ndarray:
        if h5py.check_string_dtype(self.values.dtype) is None:
            raise InputError("Use text labels for H5AD gene identifiers and annotations.")
        values = self.values.asstr()[:].astype(object, copy=False)
        if self.mask is not None:
            values[self.mask[:]] = None
        return self.expand(values, None)

    def select(self, text: str) -> np.ndarray:
        """Compare in the stored type, expanding only a boolean mask for categories."""
        dtype = self.values.dtype
        values = self.values
        target: str | int | bool = text
        if h5py.check_string_dtype(dtype) is not None:
            values = values.asstr()
        elif dtype.kind == "b":
            if text.lower() not in ("true", "false"):
                raise InputError("For a boolean H5AD condition, select true or false.")
            target = text.lower() == "true"
        elif dtype.kind in "iu":
            if not re.fullmatch(r"0|-?[1-9][0-9]{0,19}", text):
                raise InputError("Select an integer condition using a whole number without leading zeros.")
            target = int(text)
            limits = np.iinfo(dtype)
            if not limits.min <= target <= limits.max:
                raise InputError("The requested H5AD condition is outside this column's integer range.")
        else:
            raise InputError("Select a text, integer or boolean H5AD observation column.")
        matches = np.empty(len(self.values), dtype=bool)
        for start in range(0, len(matches), _ANNOTATION_BLOCK):
            block = slice(start, start + _ANNOTATION_BLOCK)
            matches[block] = values[block] == target
            if self.mask is not None:
                matches[block] &= ~self.mask[block]
        return self.expand(matches, False)


def _annotation(group: h5py.Group, name: str | None, length: int) -> _Annotation:
    key = name if name is not None else group.attrs.get("_index", "_index")
    node = _node(group, key)
    codes = mask = None
    size: int | None = length
    if isinstance(node, h5py.Group) and node.attrs.get("encoding-type") == "categorical":
        codes = _vector(node, "codes", length=length, numeric=True)
        node = _node(node, "categories")
        size = None
    if isinstance(node, h5py.Group):
        types = {"nullable-string-array": "OS", "nullable-integer": "iu", "nullable-boolean": "b"}
        kinds = types.get(node.attrs.get("encoding-type"))
        if kinds is None:
            raise InputError("Unsupported H5AD annotation encoding.")
        values = _vector(node, "values", length=size)
        mask = _vector(node, "mask", length=len(values))
        if (mask.dtype.kind != "b" or values.dtype.kind not in kinds
                or (kinds == "OS" and h5py.check_string_dtype(values.dtype) is None)):
            raise InputError("Invalid H5AD nullable values or missing-value mask.")
    elif isinstance(node, h5py.Dataset) and node.ndim == 1 and (size is None or len(node) == size):
        values = node
    else:
        raise InputError("Invalid H5AD annotation dimensions.")
    return _Annotation(values, mask, codes)


def _counts(values: np.ndarray) -> np.ndarray:
    if values.dtype.kind not in "iuf":
        raise InputError("The selected H5AD matrix must contain numeric raw counts.")
    values = values.astype(np.float64, copy=False)
    if (not np.isfinite(values).all() or np.any(values < 0) or np.any(values != np.floor(values))
            or np.any(values >= 2**53)):
        raise InputError("Expected finite non-negative integer raw counts. Check the selected matrix or layer.")
    return values


def _sparse_blocks(pointers: h5py.Dataset, length: int) -> Iterator[tuple[int, int, np.ndarray]]:
    """Read bounded CSR rows or CSC columns, splitting long ones across data blocks."""
    previous = 0
    for offset in range(0, len(pointers) - 1, _BLOCK):
        # Adjacent blocks share one boundary. Validate unsigned offsets before casting.
        bounds = pointers[offset:offset + _BLOCK + 1]
        if int(bounds[0]) != previous or int(bounds[-1]) > length or np.any(bounds[1:] < bounds[:-1]):
            raise InputError("Invalid H5AD sparse matrix pointers.")
        previous = int(bounds[-1])
        bounds = bounds.astype(np.int64, copy=False)
        for start in range(int(bounds[0]), previous, _BLOCK):
            stop = min(previous, start + _BLOCK)
            # Repeated pointers denote empty rows or columns. Only expand the
            # part of each nonempty row or column that falls in this block.
            first = bounds.searchsorted(start, side="right") - 1
            end = bounds.searchsorted(stop, side="left")
            lengths = np.diff(np.clip(bounds[first:end + 1], start, stop))
            yield start, stop, np.repeat(np.arange(offset + first, offset + end), lengths)
    if previous != length:
        raise InputError("Invalid H5AD sparse matrix pointers.")


def _pseudobulk(matrix: h5py.Group | h5py.Dataset, selected: np.ndarray, n_genes: int) -> np.ndarray:
    """Sum raw counts across selected observations without materializing a cells-by-genes array."""
    n_cells = len(selected)
    totals = np.zeros(n_genes, dtype=np.float64)
    if isinstance(matrix, h5py.Dataset):
        step = max(1, _BLOCK // n_genes)
        for start in range(0, n_cells, step):
            mask = selected[start:start + step]
            if mask.any():
                totals += _counts(matrix[start:start + step][mask]).sum(axis=0)
        return totals

    kind = matrix.attrs.get("encoding-type")
    if kind not in {"csr_matrix", "csc_matrix"}:
        raise InputError("Use a dense, CSR or CSC count matrix.")
    csr = kind == "csr_matrix"
    major, minor = (n_cells, n_genes) if csr else (n_genes, n_cells)
    data = _vector(matrix, "data")
    indices = _vector(matrix, "indices", length=len(data), numeric=True)
    pointers = _vector(matrix, "indptr", length=major + 1, numeric=True)
    for start, stop, outer in _sparse_blocks(pointers, len(data)):
        inner = indices[start:stop]
        if np.any(inner < 0) or np.any(inner >= minor):
            raise InputError("Invalid H5AD sparse matrix index.")
        rows, cols = (outer, inner) if csr else (inner, outer)
        mask = selected[rows]
        if mask.any():
            totals += np.bincount(cols[mask].astype(np.intp), _counts(data[start:stop][mask]), minlength=n_genes)
    return totals


def _read_counts(
    handle: h5py.File, matrix_name: str, gene_column: str | None, biotype_column: str | None,
    where: tuple[str, str] | None, index: _GeneIndex | None,
) -> tuple[dict[str, float], int, int, int]:
    base = _node(handle, "raw") if matrix_name == "raw.X" else handle
    if matrix_name in {"X", "raw.X"}:
        matrix = _node(base, "X")
    elif matrix_name.startswith("layers/"):
        matrix = _node(_node(handle, "layers"), matrix_name.removeprefix("layers/"))
    else:
        raise InputError("Select X, raw.X or layers/<name> as the raw-count matrix.")
    shape = matrix.shape if isinstance(matrix, h5py.Dataset) else matrix.attrs.get("shape", ())
    if len(shape) != 2 or any(not isinstance(n, int | np.integer) or n <= 0 for n in shape):
        raise InputError("The H5AD matrix must be a nonempty cells-by-genes array.")
    n_cells, n_genes = map(int, shape)
    obs, var = _node(handle, "obs"), _node(base, "var")
    _annotation(obs, None, n_cells)
    feature_index = _annotation(var, None, n_genes)
    if where is None:
        selected = np.ones(n_cells, dtype=bool)
    else:
        selected = _annotation(obs, where[0], n_cells).select(where[1])
    if not selected.any():
        raise InputError("The H5AD selection contains no control cells.")
    symbols = (feature_index if gene_column is None else _annotation(var, gene_column, n_genes)).strings()
    biotypes = _annotation(var, biotype_column, n_genes).strings() if biotype_column else None
    if biotypes is not None and any(not value or not value.strip() for value in biotypes):
        raise InputError("Every H5AD feature needs a coding or noncoding annotation.")
    positions = {}
    for i, symbol in enumerate(symbols):
        if biotypes is not None and biotypes[i].strip().lower() not in _CODING:
            continue
        gene = _coding_symbol(symbol, index, biotypes is not None)
        if gene is None:
            continue
        if gene in positions:
            raise InputError(f"Duplicate protein-coding HGNC symbol {gene} in the H5AD.")
        positions[gene] = i
    totals = _pseudobulk(matrix, selected, n_genes)
    counts = {gene: float(totals[i]) for gene, i in positions.items()}
    return counts, int(selected.sum()), n_cells, n_genes


def prepare_control(
    source: Path, directory: Path, dataset: str, *, matrix: str, gene_column: str | None,
    biotype_column: str | None, where: tuple[str, str] | None, target_sum: float, assay_matched: bool,
    hgnc: Path | None = None, measured_only: bool = False,
) -> tuple[str, str]:
    """Publish a new control pair without replacing an existing profile or manifest."""
    if measured_only and assay_matched:
        raise InputError("A measured-only preview cannot be marked as assay-matched.")
    if dataset == "l1000":
        raise InputError("L1000 needs its platform-specific processed values. Supply a matching JSON profile.")
    if not biotype_column and hgnc is None:
        raise InputError("Specify --biotype-column or a local --hgnc table to identify protein-coding features.")
    if isinstance(target_sum, bool) or not math.isfinite(target_sum) or target_sum <= 0:
        raise InputError("Supply the positive finite library total for this assay.")
    if source.suffix.lower() != ".h5ad" or not stat.S_ISREG(source.lstat().st_mode):
        raise InputError("Select an original, regular .h5ad file.")
    if not stat.S_ISDIR(directory.lstat().st_mode):
        raise InputError("Select an existing run directory without a symbolic link.")
    mean = cellgemma.read_decoder_mean(dataset)
    index, hgnc_digest = _hgnc_index(hgnc) if hgnc is not None else (None, None)
    with source.open("rb") as stream:
        before = os.fstat(stream.fileno())
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
        stream.seek(0)
        try:
            with h5py.File(stream, "r") as handle:
                counts, selected, cells, features = _read_counts(
                    handle, matrix, gene_column, biotype_column, where, index,
                )
        except InputError:
            raise
        except (KeyError, IndexError, TypeError, ValueError, RuntimeError, OSError, OverflowError) as exc:
            raise InputError("The selected H5AD matrix or its text annotations could not be read.") from exc
        after = os.fstat(stream.fileno())
        if (not os.path.samestat(before, source.lstat()) or before.st_size != after.st_size
                or before.st_ctime_ns != after.st_ctime_ns or before.st_mtime_ns != after.st_mtime_ns):
            raise InputError("The H5AD file changed during import.")

    # Normalize over all measured coding genes, including genes outside the decoder panel.
    total = math.fsum(counts.values())
    if not 0 < total < 2**53:
        raise InputError("The protein-coding library is empty or too large for exact count aggregation.")
    genes = [gene for gene in mean.deltas if gene in counts]
    if not genes:
        raise InputError(f"The H5AD contains no measured coding genes in the {dataset} decoder panel.")
    if len(genes) != len(mean.deltas) and not measured_only:
        first = next(gene for gene in mean.deltas if gene not in counts)
        raise InputError(
            f"The H5AD lacks {len(mean.deltas) - len(genes)} coding genes required by {dataset}, including {first}. "
            "Check the gene labels and coding annotation. Use --measured-only for a signed-list preview."
        )
    profile = {
        "genes": genes,
        "expression": [cellgemma.library_log1p(counts[gene], total, target_sum) for gene in genes],
    }
    if not any(profile["expression"]):
        raise InputError("The selected cells have no positive expression on this decoder panel.")
    raw = json.dumps(profile, allow_nan=False, separators=(",", ":")).encode()
    record = {
        "dataset": dataset, "source_dataset": "custom H5AD control", "gene_count": len(genes),
        "decoder_gene_count": len(mean.deltas), "measured_only": measured_only,
        "assay_matched": assay_matched, "control_sha256": hashlib.sha256(raw).hexdigest(),
        "mean_delta_global_sha256": mean.sha256, "h5ad_sha256": digest,
        "matrix": matrix, "gene_column": gene_column, "biotype_column": biotype_column, "hgnc_sha256": hgnc_digest,
        "cell_count": cells, "selected_cell_count": selected, "feature_count": features,
        "selection_sha256": hashlib.sha256(json.dumps(where).encode()).hexdigest() if where else None,
        "coding_gene_count": len(counts), "coding_count_total": int(total), "target_sum": target_sum,
        "normalization": "log1p of library-normalized protein-coding pseudobulk counts",
    }
    control, provenance = cellgemma.h5ad_control_names(dataset, measured_only=measured_only)
    pending = {provenance: (json.dumps(record, indent=2, allow_nan=False) + "\n").encode(), control: raw}
    with publish_new_files(directory, pending, prefix=".cellgemma-import-"):
        cellgemma.read_control_pair(directory, dataset, control, provenance, list(mean.deltas))
    return control, provenance
