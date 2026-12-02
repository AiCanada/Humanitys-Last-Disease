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

import csv
import hashlib
import json
import math
import os
import sys
from pathlib import Path

from rfproteina.disease.cellgemma import (
    DECODERS,
    bundled_cell,
    bundled_cover,
    bundled_dataset_names,
    build_control_document,
    control_from_bundled_cell,
    library_log1p,
    mean_shift_genes,
    model_dir,
    prefer_gene_id,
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
    if os.environ.get("DATA_PATH", "").strip():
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


def _load_hgnc(path: Path) -> tuple[dict[str, list[str]], dict[str, list[str]], dict[str, list[str]], dict[str, dict[str, object]]]:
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


def _depmap_profiles(path: Path) -> dict[str, dict[str, float]]:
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
    profiles: dict[str, dict[str, float]] = {}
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


def _depmap_count(counts: dict[str, object], gene: str, hgnc_id: str | None, by_id: dict[str, dict[str, object]]) -> tuple[float, str] | None:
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


def _best_base(dataset: str, genes: list[str], approved, previous, alias, by_id) -> tuple[str, list[str], list[float], str | None, dict[str, float]]:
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


def _write_partial(dataset: str, destination: Path, approved, previous, alias, by_id, profiles, gtex) -> bool:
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
    (destination / f"{dataset}.json").write_text(
        json.dumps(document, separators=(",", ":")), encoding="utf-8"
    )
    (destination / f"{dataset}.source.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8"
    )
    print(
        f"wrote {dataset} genes={provenance['gene_count']} "
        f"from {source} cell 0 plus {len(added)} DepMap {fill['cell_line']} genes "
        f"and {len(gtex_added)} GTEx {tissue['tissue']} genes"
    )
    return True


def main() -> int:
    _ensure_data_path()
    root = model_dir()
    if root is None or not root.is_dir():
        raise SystemExit("CellGemma is not installed.")
    reference = root.parent / "reference"
    hgnc_path = reference / "hgnc_complete_set.txt"
    depmap_path = reference / _DEPMAP_FILE
    if not hgnc_path.is_file() or not depmap_path.is_file():
        raise SystemExit("The HGNC table or the DepMap expected-count table is not installed.")
    digest = hashlib.md5(depmap_path.read_bytes()).hexdigest()
    if digest != _DEPMAP_MD5:
        raise SystemExit("The DepMap expected-count table does not match the 24Q4 file.")
    approved, previous, alias, by_id = _load_hgnc(hgnc_path)
    profiles = _depmap_profiles(depmap_path)
    gtex_path = reference / _GTEX_FILE
    gtex = json.loads(gtex_path.read_text(encoding="utf-8")) if gtex_path.is_file() else {}
    bundled = bundled_dataset_names()
    destination = root.parent / "controls"
    destination.mkdir(parents=True, exist_ok=True)
    written = 0
    for dataset in DECODERS:
        if dataset in bundled:
            continue
        source = bundled_cover(dataset)
        if source is not None:
            document, provenance = control_from_bundled_cell(dataset, source, 0)
            (destination / f"{dataset}.json").write_text(
                json.dumps(document, separators=(",", ":")), encoding="utf-8"
            )
            (destination / f"{dataset}.source.json").write_text(
                json.dumps(provenance, indent=2) + "\n", encoding="utf-8"
            )
            print(
                f"wrote {dataset} genes={provenance['gene_count']} "
                f"from {provenance['source_dataset']} cell {provenance['source_cell_index']}"
            )
            written += 1
            continue
        if _write_partial(dataset, destination, approved, previous, alias, by_id, profiles, gtex):
            written += 1
    print(f"wrote {written}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
