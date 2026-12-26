#!/usr/bin/env python3
"""Write control files for CellGemma decoders that have no bundled cell.

Each file's genes are the keys of that decoder's ``mean_delta_global.json``,
in that file's order. Expression comes from one bundled cell. A gene the cell
does not measure is copied from another symbol of the same HGNC gene when that
symbol is measured in the same cell. A gene that cell still does not measure
is taken from one DepMap 24Q4 bulk expected-count profile, or, if that table
has no count, from one GTEx v8 open-access sample. The count is library-size
normalized to that cell's total, then log1p. A gene none of those sources
measures is left unwritten, and no value is filled in.

    python scripts/build_cellgemma_controls.py

The DepMap table is CC BY 4.0, citation 10.25452/figshare.plus.27993248.v1.
It is read from ``DATA_PATH/cellgemma/reference`` and is not a training control.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import sys
from pathlib import Path

from rfproteina.disease.cellgemma import (
    DECODERS,
    build_control_document,
    bundled_cell,
    bundled_cover,
    bundled_dataset_names,
    control_from_bundled_cell,
    library_log1p,
    mean_shift_genes,
    model_dir,
    prefer_gene_id,
    read_control_pair,
    read_decoder_mean,
)

_DEPMAP_FILE = "OmicsExpressionGenesExpectedCountProfile.csv"
_DEPMAP_MD5 = "0cf3ab585fa9571186a1f5e92bc15ccb"
_DEPMAP_DOI = "10.25452/figshare.plus.27993248.v1"
# Default RNA profiles in DepMap 24Q4. Tahoe's published example is A549.
# The K562 profile is the K562 bulk line, including when the decoder's own
# cells were a different line.
_FILL_LINE = {
    "tahoe": {"cell_line": "A549", "model_id": "ACH-000681", "profile_id": "PR-Em6pVT"},
    "k562": {"cell_line": "K562", "model_id": "ACH-000551", "profile_id": "PR-jYCMWD"},
}
# GTEx v8 open-access read counts for genes the DepMap table does not quantify.
# Lung is paired with the A549 fill. Whole Blood is paired with the K562 fill.
_GTEX_FILE = "gtex_v8_sample_reads.json"
_GTEX_FOR_LINE = {
    "A549": {"sample_id": "GTEX-111CU-0326-SM-5GZXO", "tissue": "Lung"},
    "K562": {"sample_id": "GTEX-111YS-0006-SM-5NQBE", "tissue": "Whole Blood"},
}


def _unquote(value: str) -> str:
    text = value.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {"'", '"'}:
        return text[1:-1]
    return text


def _ensure_data_path() -> None:
    if os.environ.get("DATA_PATH", "").strip() or os.environ.get("CELLGEMMA_MODEL", "").strip():
        return
    env_file = Path(__file__).resolve().parent.parent / ".env.local"
    if not env_file.is_file():
        raise SystemExit("DATA_PATH is unset and .env.local does not name one.")
    for raw in env_file.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        if key.strip() == "DATA_PATH":
            os.environ["DATA_PATH"] = _unquote(value)
            return
    raise SystemExit("DATA_PATH is unset and .env.local does not name one.")


def _split_field(value: str) -> list[str]:
    if not value:
        return []
    return [part.strip().upper() for part in value.split("|") if part.strip()]


_SymbolTable = dict[str, list[str]]
_GeneRecords = dict[str, dict[str, object]]


def _load_hgnc(path: Path) -> tuple[_SymbolTable, _SymbolTable, _SymbolTable, _GeneRecords]:
    approved: dict[str, list[str]] = {}
    previous: dict[str, list[str]] = {}
    alias: dict[str, list[str]] = {}
    by_id: dict[str, dict[str, object]] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            hgnc_id = row["hgnc_id"]
            symbol = row["symbol"].upper()
            prev = _split_field(row.get("prev_symbol", ""))
            aliases = _split_field(row.get("alias_symbol", ""))
            ensembl = row.get("ensembl_gene_id", "").strip().upper()
            approved.setdefault(symbol, []).append(hgnc_id)
            for token in prev:
                previous.setdefault(token, []).append(hgnc_id)
            for token in aliases:
                alias.setdefault(token, []).append(hgnc_id)
            by_id[hgnc_id] = {
                "approved": symbol,
                "symbols": {symbol, *prev, *aliases},
                "ensembl": ensembl,
            }
    return approved, previous, alias, by_id


def _column_identity(header: str) -> tuple[str, str] | None:
    if not header.endswith(")") or "(" not in header:
        return None
    symbol, rest = header.rsplit("(", 1)
    symbol = symbol.strip().upper()
    accession = rest[:-1].strip().upper()
    if not symbol:
        return None
    return symbol, accession


def _depmap_profiles(path: Path) -> dict[str, dict[str, object]]:
    wanted = {item["profile_id"] for item in _FILL_LINE.values()}
    kept: dict[str, str] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        header_line = handle.readline()
        if not header_line:
            raise SystemExit("The DepMap expected-count table is empty.")
        for line in handle:
            profile = line.split(",", 1)[0].strip('"')
            if profile in wanted:
                kept[profile] = line
                if len(kept) == len(wanted):
                    break
    missing = wanted - set(kept)
    if missing:
        raise SystemExit(f"The DepMap table has no profile {sorted(missing)[0]}.")
    header = next(csv.reader([header_line]))
    profiles: dict[str, dict[str, object]] = {}
    for profile, line in kept.items():
        values = next(csv.reader([line]))
        if len(values) != len(header):
            raise SystemExit(f"The DepMap profile {profile} does not match its header.")
        by_symbol: dict[str, float] = {}
        by_ensembl: dict[str, float] = {}
        repeated: set[str] = set()
        total = 0.0
        for name, raw in zip(header, values, strict=True):
            identity = _column_identity(name)
            if identity is None:
                continue
            if raw.strip() == "":
                continue
            count = float(raw)
            if not math.isfinite(count) or count < 0:
                raise SystemExit(f"The DepMap profile {profile} has a count that is not a finite non-negative number.")
            symbol, accession = identity
            total += count
            if symbol in by_symbol:
                repeated.add(symbol)
            else:
                by_symbol[symbol] = count
            if accession.startswith("ENSG"):
                by_ensembl[accession] = count
        for symbol in repeated:
            by_symbol.pop(symbol, None)
        profiles[profile] = {"symbol": by_symbol, "ensembl": by_ensembl, "total": total}
    return profiles


def _depmap_count(
    counts: dict[str, object], gene: str, hgnc_id: str | None, by_id: _GeneRecords,
) -> tuple[float, str] | None:
    by_symbol = counts["symbol"]
    by_ensembl = counts["ensembl"]
    if not isinstance(by_symbol, dict) or not isinstance(by_ensembl, dict):
        return None
    if gene in by_symbol:
        return float(by_symbol[gene]), gene
    if hgnc_id is None:
        return None
    record = by_id[hgnc_id]
    ensembl = str(record["ensembl"])
    if ensembl and ensembl in by_ensembl:
        return float(by_ensembl[ensembl]), str(record["approved"])
    approved = str(record["approved"])
    if approved in by_symbol:
        return float(by_symbol[approved]), approved
    found = [symbol for symbol in record["symbols"] if symbol in by_symbol]
    if len(found) == 1:
        return float(by_symbol[found[0]]), found[0]
    return None


def _measured_same_gene(
    gene: str,
    hgnc_id: str | None,
    lookup: dict[str, float],
    by_id: dict[str, dict[str, object]],
) -> tuple[float, str] | None:
    if hgnc_id is None:
        return None
    found = [(symbol, lookup[symbol]) for symbol in by_id[hgnc_id]["symbols"] if symbol in lookup]
    if not found:
        return None
    values = {value for _symbol, value in found}
    if len(values) != 1:
        return None
    symbol, value = found[0]
    return value, symbol


def _best_base(
    dataset: str, genes: list[str], approved: _SymbolTable, previous: _SymbolTable, alias: _SymbolTable,
    by_id: _GeneRecords,
) -> tuple[str, list[str], list[float], str | None, dict[str, float]]:
    ranked: list[tuple[int, int, str]] = []
    root_names = bundled_dataset_names()
    for source in sorted(root_names):
        symbols, _values, _cell_id = bundled_cell(source, 0)
        lookup = dict(zip(symbols, _values, strict=True))
        unresolved = 0
        for gene in genes:
            if gene in lookup:
                continue
            hgnc_id = prefer_gene_id(gene, approved, previous, alias)
            if _measured_same_gene(gene, hgnc_id, lookup, by_id) is None:
                unresolved += 1
        ranked.append((unresolved, len(symbols), source))
    source = min(ranked)[2]
    symbols, values, cell_id = bundled_cell(source, 0)
    return source, symbols, values, cell_id, dict(zip(symbols, values, strict=True))


def _write_partial(
    dataset: str, destination: Path, approved: _SymbolTable, previous: _SymbolTable, alias: _SymbolTable,
    by_id: _GeneRecords, profiles: dict[str, dict[str, object]], gtex: dict,
) -> bool:
    genes = mean_shift_genes(dataset)
    source, _symbols, values, cell_id, lookup = _best_base(dataset, genes, approved, previous, alias, by_id)
    target = math.fsum(math.expm1(value) for value in values)
    fill = _FILL_LINE[source]
    counts = profiles[fill["profile_id"]]
    total = float(counts["total"])
    tissue = _GTEX_FOR_LINE[str(fill["cell_line"])]
    gtex_counts = gtex.get(tissue["sample_id"]) if gtex else None
    gtex_total = float(gtex_counts["total"]) if gtex_counts else 0.0
    expression: dict[str, float] = {}
    renamed: list[dict[str, str]] = []
    added: list[dict[str, object]] = []
    gtex_added: list[dict[str, object]] = []
    for gene in genes:
        if gene in lookup:
            expression[gene] = lookup[gene]
            continue
        hgnc_id = prefer_gene_id(gene, approved, previous, alias)
        same = _measured_same_gene(gene, hgnc_id, lookup, by_id)
        if same is not None:
            value, symbol = same
            expression[gene] = value
            renamed.append({"gene": gene, "measured_symbol": symbol, "hgnc_id": hgnc_id or ""})
            continue
        found = _depmap_count(counts, gene, hgnc_id, by_id)
        if found is not None:
            count, measured = found
            expression[gene] = library_log1p(count, total, target)
            added.append({
                "gene": gene,
                "measured_symbol": measured,
                "hgnc_id": hgnc_id or "",
                "expected_count": count,
            })
            continue
        found = _depmap_count(gtex_counts, gene, hgnc_id, by_id) if gtex_counts else None
        if found is None:
            added.append({"gene": gene, "missing": True})
            continue
        count, measured = found
        expression[gene] = library_log1p(count, gtex_total, target)
        gtex_added.append({
            "gene": gene,
            "measured_symbol": measured,
            "hgnc_id": hgnc_id or "",
            "read_count": count,
        })
    missing = [item["gene"] for item in added if item.get("missing")]
    added = [item for item in added if not item.get("missing")]
    if missing:
        print(f"blocked {dataset} no measurement for {', '.join(missing)}")
        return False
    document = build_control_document(dataset, expression)
    provenance = {
        "dataset": dataset,
        "gene_count": len(document["genes"]),
        "expression_source": "bundled cell",
        "source_dataset": source,
        "source_cell_index": 0,
        "source_cell_id": cell_id,
        "library_size_target": target,
        "same_gene_symbols": renamed,
    }
    if added:
        provenance["depmap"] = {
            "release": "DepMap 24Q4 Public",
            "doi": _DEPMAP_DOI,
            "licence": "CC BY 4.0",
            "file": _DEPMAP_FILE,
            "md5": _DEPMAP_MD5,
            "cell_line": fill["cell_line"],
            "model_id": fill["model_id"],
            "profile_id": fill["profile_id"],
            "genes": added,
        }
    if gtex_added:
        provenance["gtex"] = {
            "release": "GTEx Analysis V8",
            "file": "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz",
            "sample_id": tissue["sample_id"],
            "tissue": tissue["tissue"],
            "genes": gtex_added,
        }
    _write_new_pair(destination, dataset, document, provenance)
    print(
        f"wrote {dataset} genes={provenance['gene_count']} "
        f"from {source} cell 0 plus {len(added)} DepMap {fill['cell_line']} genes "
        f"and {len(gtex_added)} GTEx {tissue['tissue']} genes"
    )
    return True


def _write_new_pair(destination: Path, dataset: str, document: dict, provenance: dict) -> None:
    raw = json.dumps(document, separators=(",", ":"), allow_nan=False).encode("utf-8")
    receipt = {
        **provenance,
        "control_sha256": hashlib.sha256(raw).hexdigest(),
        "mean_delta_global_sha256": read_decoder_mean(dataset).sha256,
    }
    metadata = (json.dumps(receipt, indent=2, allow_nan=False) + "\n").encode("utf-8")
    # Exclusive creation also protects pairs installed after the initial scan.
    created = []
    try:
        for name, content in ((f"{dataset}.source.json", metadata), (f"{dataset}.json", raw)):
            path = destination / name
            with path.open("xb") as handle:
                created.append(path)
                handle.write(content)
    except BaseException:
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise


def _verified_pair(destination: Path, dataset: str) -> bool:
    """Return False only for a completely absent pair."""
    control_name = f"{dataset}.json"
    source = destination / f"{dataset}.source.json"
    present = (os.path.lexists(destination / control_name), os.path.lexists(source))
    if not any(present):
        return False
    if not all(present):
        missing = source.name if present[0] else control_name
        raise ValueError(f"incomplete pair, missing {missing}")
    mean = read_decoder_mean(dataset)
    read_control_pair(destination, dataset, control_name, source.name, list(mean.deltas), mean_sha256=mean.sha256)
    return True


def _reference_tables(reference: Path) -> tuple[dict, ...]:
    hgnc_path = reference / "hgnc_complete_set.txt"
    depmap_path = reference / _DEPMAP_FILE
    if not hgnc_path.is_file() or not depmap_path.is_file():
        raise SystemExit("The HGNC table or the DepMap expected-count table is not installed.")
    with depmap_path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "md5").hexdigest()
    if digest != _DEPMAP_MD5:
        raise SystemExit("The DepMap expected-count table does not match the 24Q4 file.")
    approved, previous, alias, by_id = _load_hgnc(hgnc_path)
    profiles = _depmap_profiles(depmap_path)
    gtex_path = reference / _GTEX_FILE
    gtex = json.loads(gtex_path.read_text(encoding="utf-8")) if gtex_path.is_file() else {}
    return approved, previous, alias, by_id, profiles, gtex


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build installed CellGemma references or import a run-local control.")
    parser.add_argument("--output-dir", type=Path, help="Use this directory for the controls and their source records.")
    parser.add_argument("--check", action="store_true", help="Verify every required control and source record.")
    custom = parser.add_subparsers(dest="action").add_parser(
        "from-h5ad", help="Prepare one documented control profile from a local raw-count AnnData file.",
    )
    custom.add_argument("source", type=Path, help="Trusted local .h5ad file.")
    custom.add_argument("--dataset", required=True, choices=sorted(set(DECODERS) - {"l1000"}))
    custom.add_argument("--run-dir", required=True, type=Path, help="Existing destination run directory.")
    custom.add_argument("--matrix", required=True, help="Raw-count matrix, X, raw.X or layers/<name>.")
    custom.add_argument("--gene-column", help="Gene symbol or ID column in var. Defaults to its index.")
    custom.add_argument("--biotype-column", help="Gene biotype annotation in var. Required without --hgnc.")
    custom.add_argument("--hgnc", type=Path, help="Local HGNC complete-set TSV to resolve symbols and gene IDs.")
    custom.add_argument("--target-sum", required=True, type=float, help="Library total used by this assay.")
    scope = custom.add_mutually_exclusive_group()
    scope.add_argument("--assay-matched", action="store_true", help="Confirm matching assay, cell context and scale.")
    scope.add_argument("--measured-only", action="store_true",
                       help="Preview signed mentions on measured panel genes only. No expression estimates.")
    selection = custom.add_mutually_exclusive_group(required=True)
    selection.add_argument("--where", nargs=2, metavar=("OBS_COLUMN", "VALUE"),
                           help="Match exact text, an integer or true/false. Missing values never match.")
    selection.add_argument("--all-cells", action="store_true", help="Use all rows of a controls-only file.")
    options = parser.parse_args(argv)
    if options.action and (options.output_dir is not None or options.check):
        parser.error("from-h5ad writes only to --run-dir. Use --check and --output-dir separately.")
    _ensure_data_path()
    root = model_dir()
    if root is None or not root.is_dir():
        raise SystemExit("CellGemma is not installed.")
    if options.action == "from-h5ad":
        try:
            from rfproteina.disease.cellgemma_h5ad import prepare_control
        except ModuleNotFoundError as exc:
            if exc.name != "h5py":
                raise
            raise SystemExit("H5AD import requires h5py. Install the cellgemma-h5ad extra.") from exc
        try:
            control, source = prepare_control(
                options.source, options.run_dir, options.dataset, matrix=options.matrix,
                gene_column=options.gene_column, biotype_column=options.biotype_column,
                where=tuple(options.where) if options.where else None, target_sum=options.target_sum,
                assay_matched=options.assay_matched, hgnc=options.hgnc, measured_only=options.measured_only,
            )
        except FileExistsError:
            print("A custom control or source record already exists. No files were replaced.", file=sys.stderr)
            return 1
        except OSError:
            print("Check the H5AD file and the existing, writable run directory.", file=sys.stderr)
            return 1
        except ValueError as exc:
            print(f"Could not import the control. {exc}", file=sys.stderr)
            return 1
        print(json.dumps({"dataset": options.dataset, "control_file": control, "control_source_file": source}))
        if options.measured_only:
            print("Measured-only preview. Absent genes are excluded. No expression estimates.", file=sys.stderr)
        elif not options.assay_matched:
            print("Assay match unconfirmed. This control supports signed gene lists only.", file=sys.stderr)
        return 0
    bundled = bundled_dataset_names()
    destination = options.output_dir or root.parent / "controls"
    required = [dataset for dataset in DECODERS if dataset not in bundled]
    missing = []
    verified = 0
    invalid = False
    for dataset in required:
        try:
            if _verified_pair(destination, dataset):
                print(f"verified {dataset}")
                verified += 1
            else:
                missing.append(dataset)
                if options.check:
                    print(f"missing {dataset}")
        except (OSError, ValueError, OverflowError, RecursionError) as error:
            print(f"invalid {dataset}: {error}", file=sys.stderr)
            invalid = True
    if missing and not options.check and not invalid:
        destination.mkdir(parents=True, exist_ok=True)
        tables = None
        for dataset in missing:
            try:
                source = bundled_cover(dataset)
                if source is None:
                    if tables is None:
                        tables = _reference_tables(root.parent / "reference")
                    if not _write_partial(dataset, destination, *tables):
                        continue
                else:
                    document, provenance = control_from_bundled_cell(dataset, source, 0)
                    _write_new_pair(destination, dataset, document, provenance)
                    print(f"wrote {dataset} genes={provenance['gene_count']} from {source} cell 0")
                if _verified_pair(destination, dataset):
                    verified += 1
            except (OSError, ValueError, OverflowError, RecursionError) as error:
                print(f"could not build {dataset}: {error}", file=sys.stderr)
    print(f"verified {verified} of {len(required)} required control profiles")
    return 0 if verified == len(required) else 1


if __name__ == "__main__":
    sys.exit(main())
