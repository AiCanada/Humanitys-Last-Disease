"""Bounded MCP view of a CellGemma receipt. Reading it uses only the recorded evidence."""

from __future__ import annotations

import math
import re
from collections import Counter
from collections.abc import Mapping

from rfproteina.disease.cellgemma_infer import expression_scope_issues
from rfproteina.disease.mcp_api import _AttestationDigest, _AttestationRevision, _redact

_SHA256 = re.compile(r"[0-9a-f]{64}")
_REVISION = re.compile(r"[0-9a-f]{40}")
_SYMBOL = re.compile(r"[A-Z0-9][A-Z0-9.-]{0,31}")
_PREVIEW_ROWS = 64
_MAX_COUNT = 2**63 - 1
_DIGEST_FIELDS = (
    "manifest_sha256", "control_sha256", "mean_delta_global_sha256", "decoder_weights_sha256",
    "control_source_sha256", "ligand_candidates_sha256", "prompt_sha256",
)
_COUNTS = (
    "up_count", "down_count", "distinct_gene_count", "repeated_gene_count", "conflicting_gene_count",
    "discarded_token_count", "prompt_token_count", "generated_token_count", "cell_index", "seed",
    "perturbation_count", "max_new_tokens", "top_k",
)


def _count(value: object) -> bool:
    return type(value) is int and 0 <= value <= _MAX_COUNT


def _number(value: object) -> bool:
    return (type(value) is int and abs(value) <= _MAX_COUNT) or (type(value) is float and math.isfinite(value))


def _text(value: object, limit: int) -> str | None:
    if not isinstance(value, str) or not value.strip() or len(value) > limit:
        return None
    return " ".join(str(_redact(value)).split())[:limit] or None


def _record_revisions(source: Mapping, result: dict) -> None:
    revision = source.get("revision")
    expected = source.get("expected_revision")
    verified = source.get("revision_source") == "local Hugging Face download records"
    # Early receipts wrote the model-card pin as "revision" without examining the local files.
    if "revision_source" not in source and "expected_revision" not in source:
        expected = revision
    if isinstance(expected, str) and _REVISION.fullmatch(expected):
        result["expected_revision"] = _AttestationRevision(expected)
    if "revision_source" in source or "revision" in source:
        if verified and isinstance(revision, str) and _REVISION.fullmatch(revision):
            result.update(revision=_AttestationRevision(revision), revision_source=source["revision_source"])
        else:
            result.update(revision=None, revision_source="unverified")


def _record_genes(source: Mapping, result: dict) -> None:
    rows = source.get("genes")
    if not isinstance(rows, list):
        return
    result["genes"] = []
    if result["status"] == "untested" or len(rows) > 8192:
        if rows:
            result["gene_rows_omitted"] = len(rows)
        return
    # A repeated symbol may occur beyond the displayed page. Its reported
    # numeric estimate is ambiguous even if its first appearance fits on the page.
    symbols = Counter(
        row["symbol"] for row in rows if isinstance(row, Mapping)
        and isinstance(row.get("symbol"), str) and _SYMBOL.fullmatch(row["symbol"])
    )
    estimates = (
        result.get("ended_with_stop_token") is True and result.get("decoder_matches_perturbations") is True
        and "dataset" in result and ("perturbation_kinds" not in source or "perturbation_kinds" in result)
        and ("control_assay_matched" not in source or source["control_assay_matched"] is None
             or type(source["control_assay_matched"]) is bool)
        and not expression_scope_issues(result)
    )
    for row in rows[:_PREVIEW_ROWS]:
        if not isinstance(row, Mapping):
            continue
        symbol, direction, rank = row.get("symbol"), row.get("direction"), row.get("model_rank")
        # Apply the public filter even to a fresh receipt with locally typed labels.
        if not isinstance(symbol, str) or not _SYMBOL.fullmatch(symbol) or _redact(str(symbol)) != symbol:
            continue
        if direction not in ("up", "down") or not _count(rank):
            continue
        shown = {"symbol": symbol, "direction": direction, "model_rank": rank}
        if (estimates and symbols[symbol] == 1 and _number(row.get("predicted_expression"))
                and row["predicted_expression"] >= 0
                and _number(row.get("predicted_lfc"))):
            shown.update(predicted_expression=row["predicted_expression"], predicted_lfc=row["predicted_lfc"])
        result["genes"].append(shown)
    omitted = len(rows) - len(result["genes"])
    if omitted:
        result["gene_rows_omitted"] = omitted
    if "first_lfc" in source:
        result["first_lfc"] = None
        if result["genes"]:
            first = result["genes"][0]
            direction = {"up": "upregulated", "down": "downregulated"}[first["direction"]]
            if (first.get("predicted_lfc") is not None and _number(source["first_lfc"])
                    and source["first_lfc"] == first["predicted_lfc"] and source.get("first_gene") == first["symbol"]
                    and source.get("first_direction") == direction):
                result["first_lfc"] = first["predicted_lfc"]


def project_cellgemma(value: object) -> dict:
    """Project a current or historical saved receipt without looking up models or control files."""
    from rfproteina.disease import cellgemma, corpus_provenance
    from rfproteina.disease.screen_board import catalogue_result_lines

    if (not isinstance(value, Mapping) or value.get("method", "cellgemma") != "cellgemma"
            or value.get("status") not in ("reported", "partial", "untested")):
        return {"method": "cellgemma", "status": "untested", "blocker": "invalid_cellgemma_receipt",
                "interpretation": ["The saved CellGemma receipt could not be read."]}
    result = {"method": "cellgemma", "status": value["status"]}
    for key, allowed in (
        ("operation", ("compute",)), ("dataset", cellgemma.DECODERS.keys()), ("repo_id", (cellgemma.REPO_ID,)),
        ("decoder_family", cellgemma.DECODERS.values()), ("decoder_family_label", cellgemma._FAMILY_LABEL.values()),
        ("first_direction", ("upregulated", "downregulated")),
        ("ligand_structure_source", (
            "manifest", "ligand_candidates.tsv", "manifest with nomination verified in ligand_candidates.tsv",
        )),
    ):
        if isinstance(value.get(key), str) and value[key] in allowed:
            result[key] = value[key]
    for key, limit in (("blocker", 2048), ("candidate_id", 256), ("control_source_dataset", 200),
                       ("control_cell_id", 256)):
        cleaned = _text(value.get(key), limit)
        if cleaned is not None:
            result[key] = cleaned
    control = value.get("control_source")
    if (isinstance(control, str) and (control in ("a documented reference profile", "supplied control file")
            or re.fullmatch(r"bundled cell [0-9]{1,19}", control))):
        result["control_source"] = control
    kinds = value.get("perturbation_kinds")
    if isinstance(kinds, str) and len(kinds) < 160:
        items = kinds.split(", ")
        if len(items) <= cellgemma.MAX_PERTURBATIONS and all(kind in cellgemma._FAMILY_OF_KIND for kind in items):
            result["perturbation_kinds"] = kinds
    for key in _COUNTS:
        if _count(value.get(key)):
            result[key] = value[key]
    for key in ("do_sample", "combinatorial", "ended_with_stop_token",
                "decoder_matches_perturbations", "control_assay_matched"):
        if type(value.get(key)) is bool:
            result[key] = value[key]
    for key in ("temperature", "top_p"):
        if _number(value.get(key)):
            result[key] = value[key]
    for key in _DIGEST_FIELDS:
        digest = value.get(key)
        if isinstance(digest, str) and _SHA256.fullmatch(digest):
            result[key] = _AttestationDigest(digest)
    for key in ("control_sha256", "control_source_sha256", "control_source_dataset", "control_cell_id",
                "control_assay_matched", "ligand_candidates_sha256", "cell_index"):
        if key in value and value[key] is None:
            result[key] = None
    hashes = value.get("input_sha256")
    if isinstance(hashes, Mapping):
        result["input_sha256"] = {
            k: _AttestationDigest(hashes[k]) for k in ("control_file", "control_source_file")
            if isinstance(hashes.get(k), str) and _SHA256.fullmatch(hashes[k])
        }
    _record_revisions(value, result)
    first = value.get("first_gene")
    if (result["status"] != "untested" and isinstance(first, str) and _SYMBOL.fullmatch(first)
            and _redact(str(first)) == first):
        result["first_gene"] = first
    _record_genes(value, result)
    provenance = value.get("corpus_provenance")
    if isinstance(provenance, Mapping) and provenance.get("model") == "cellgemma":
        declared = corpus_provenance.declare("cellgemma")
        result["corpus_provenance"] = {k: v for k, v in declared.items() if provenance.get(k) == v}
    lines = catalogue_result_lines("cellgemma", result)
    result["interpretation"] = [line for line in lines if line]
    if result["status"] == "untested" and not result["interpretation"]:
        result["interpretation"] = ["The receipt does not record why the screen was untested."]
    return result
