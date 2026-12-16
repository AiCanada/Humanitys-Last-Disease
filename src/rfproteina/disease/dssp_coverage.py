"""Compare observed mmCIF positions with a complete classic DSSP table."""

from __future__ import annotations

import hashlib
import json
import math
import re
from collections import Counter
from collections.abc import Mapping
from pathlib import Path

import gemmi

from .dssp_input import _CANONICAL

_CODES = frozenset("HBEGITSP") | {"unassigned"}
_ATOMS = (
    "group_PDB label_asym_id label_seq_id label_comp_id label_atom_id label_alt_id auth_asym_id "
    "auth_seq_id auth_comp_id pdbx_PDB_ins_code pdbx_PDB_model_num Cartn_x Cartn_y Cartn_z"
).split()


def _position(chain: str, number: str, insertion: str) -> tuple[str, int, str]:
    code = "" if insertion in (".", "?") else insertion
    if not (re.fullmatch("[A-Za-z0-9]", chain) and re.fullmatch("-?[0-9]+", number)
            and len(str(int(number))) <= 5 and re.fullmatch("[A-Za-z0-9]?", code)):
        raise ValueError("Position cannot be matched to a classic DSSP row.")
    return chain, int(number), code


def _observed(path: Path) -> set:
    # mkdssp 4.2.2 uses the scheme's PDB numbering. Require it to agree
    # with the author numbering before comparing positions in either direction.
    block = gemmi.cif.read_file(str(path)).sole_block()
    scheme = {}
    authors = set()
    fields = "asym_id seq_id mon_id pdb_strand_id pdb_seq_num pdb_ins_code".split()
    for chain, seq, mon, author, number, ins in block.find("_pdbx_poly_seq_scheme.", fields):
        position = _position(author, number, ins)
        if (chain, seq) in scheme or position in authors:
            return set()
        authors.add(position)
        scheme[chain, seq] = mon, position

    observed = {}
    atoms = set()
    for group, chain, seq, mon, atom, alt, author, number, comp, ins, model, *xyz in block.find("_atom_site.", _ATOMS):
        if model != "1":
            return set()
        if group == "HETATM" and seq == ".":
            continue
        if (group != "ATOM" or comp != mon or mon not in _CANONICAL or alt != "."
                or not all(math.isfinite(gemmi.cif.as_number(x)) for x in xyz)):
            return set()
        key = _position(author, number, ins)
        if (scheme.get((chain, seq)) != (mon, key) or observed.setdefault(key, (chain, seq)) != (chain, seq)
                or (key, atom) in atoms):
            return set()
        atoms.add((key, atom))
    return set(observed)


def _digest(data: object) -> str:
    return hashlib.sha256(json.dumps(data, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def measure(path: Path, output: str, positions: dict) -> dict:
    """Keep ambiguous files, truncated output and unexpected rows count-only."""
    if not positions or path.suffix == ".pdb":
        return {}
    totals = re.findall(r"^ *([0-9]+) +[0-9]+ +[0-9]+ +[0-9]+ +[0-9]+ +TOTAL NUMBER OF RESIDUES,", output, re.M)
    if totals != [str(len(positions))]:
        return {}
    lines = iter(output.splitlines())
    if not any(line.split()[:4] == ["#", "RESIDUE", "AA", "STRUCTURE"] for line in lines):
        return {}
    for index, line in enumerate((line for line in lines if line.strip()), 1):
        if len(line) < 136 or line[:5].strip() != str(index):
            return {}
    try:
        expected = _observed(path)
    except (OSError, ValueError, RuntimeError, OverflowError, IndexError):
        return {}
    if not positions.keys() <= expected:
        return {}
    # Store only the count and digests. Do not export per-position assignments.
    return {
        "observed_count": len(expected),
        "observed_positions_sha256": _digest(sorted(expected)),
        "reported_positions_sha256": _digest(sorted(positions)),
    }


def fingerprint(report: Mapping) -> str:
    """Tie a saved coverage summary to the original candidate and assignment counts."""
    return _digest([report.get(k) for k in (
        "candidate_id", "structure_sha256", "provider_version", "residue_index", "residue_count", "observed_count",
        "chain_assignment_counts", "assignment_counts", "observed_positions_sha256", "reported_positions_sha256",
    )])


def assignments(report: Mapping) -> dict:
    """Keep the original shape totals available even on historical count-only receipts."""
    reported = report.get("residue_count")
    chains, combined = report.get("chain_assignment_counts"), report.get("assignment_counts")
    if (report.get("status") != "reported" or type(reported) is not int or not 0 < reported < 2**31
            or not isinstance(chains, Mapping) or not chains or not isinstance(combined, Mapping)):
        return {}
    total = Counter()
    for chain, counts in chains.items():
        if (not isinstance(chain, str) or not re.fullmatch("[A-Za-z0-9]?", chain)
                or not isinstance(counts, Mapping) or not counts or not counts.keys() <= _CODES
                or any(type(n) is not int or not 0 < n <= reported for n in counts.values())):
            return {}
        total.update(counts)
    if any(type(n) is not int for n in combined.values()) or dict(total) != combined or sum(total.values()) != reported:
        return {}
    return {"chain_assignment_counts": chains, "assignment_counts": combined}


def values(report: Mapping) -> dict:
    """Check chain totals and position set identities before replay or projection."""
    observed, reported = report.get("observed_count"), report.get("residue_count")
    ids = ("observed_positions_sha256", "reported_positions_sha256")
    shapes = assignments(report)
    if (not shapes or "" in shapes["chain_assignment_counts"]
            or report.get("residue_index") not in ("original", "derived")
            or not isinstance(report.get("provider_version"), str)
            or not re.fullmatch(r"4\.\d+(?:\.\d+)?", report["provider_version"])
            or not isinstance(report.get("candidate_id"), str) or not isinstance(report.get("structure_sha256"), str)
            or type(observed) is not int or not reported <= observed < 2**31
            or any(not isinstance(report.get(k), str) or not re.fullmatch("[a-f0-9]{64}", report[k]) for k in ids)
            or (observed == reported) != (report[ids[0]] == report[ids[1]])
            or fingerprint(report) != report.get("coverage_sha256")):
        return {}
    return {**shapes, **{k: report[k] for k in ("residue_index", "observed_count", "coverage_sha256", *ids)}}
