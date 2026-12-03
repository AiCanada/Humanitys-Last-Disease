#!/usr/bin/env python3
"""Design-vs-refold RMSDs, computed to the OpenAI paper's own definitions.

Two quantities, each with the atom set and alignment the paper specifies:

  target_aligned_binder_ca_rmsd
      Least-squares align on the TARGET chain's CA atoms, then RMSD over the
      BINDER's CA atoms. Paper: Section 8.2 "Target-aligned RMSD < 5 A"
      (measured "after aligning the targets", line 1442-1443) and the Section 8.3
      selection gate "Binder C-alpha RMSD < 2.2 A after target alignment".

  binder_only_backbone_rmsd
      Least-squares align on the BINDER's N, CA, C, O atoms, then RMSD over the
      same atoms. Paper: Section 8.2 "binder-only RMSD < 3 A", measured "over
      N, CA, C and O after aligning the binders" (line 1442-1443).

Method is named, not borrowed: this is a direct Kabsch superposition computed
here, NOT the repository's `refolded_*_rmsd` metric and NOT ESMFold2-scored.
Reported alongside Boltz-2 confidences, never pooled with them.

Usage: refold_rmsd.py <campaign root> [--output <scores.json>]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from biotite.file import DeserializationError
from biotite.structure.io.pdbx import CIFFile

from rfproteina.disease.design_spec import cif_text, structure_stem
from rfproteina.disease.publish import repository_relative, write_text_atomically

BACKBONE = ("N", "CA", "C", "O")
CIF_SUFFIXES = (".cif", ".cif.gz", ".cif.zst")
RUN_NAME = re.compile(r"protein_[^_]+_(.+)")


@dataclass
class Chain:
    residues: dict[int, str] = field(default_factory=dict)
    atoms: dict[tuple[int, str], np.ndarray] = field(default_factory=dict)


def _cif_text(path: Path) -> str:
    text = cif_text(path)
    if text is None:
        raise ValueError(f"unreadable CIF: {path.name}")
    return text


def _parse_backbone(text: str, name: str) -> dict[str, Chain]:
    """Parse the first model with mmCIF label IDs, not author residue numbering."""
    try:
        site = CIFFile.deserialize(text).block["atom_site"]
        columns = [
            site[name].as_array(str)
            for name in ("group_PDB", "label_atom_id", "label_asym_id", "label_seq_id", "label_comp_id")
        ]
        coords = np.column_stack([site[f"Cartn_{axis}"].as_array(float, masked_value=np.nan) for axis in "xyz"])
        if "pdbx_PDB_model_num" in site:
            models = site["pdbx_PDB_model_num"].as_array(str)
            first_model = models == models[0]
        else:
            first_model = np.ones(len(coords), dtype=bool)
    except (DeserializationError, IndexError, KeyError, ValueError) as exc:
        raise ValueError(f"invalid atom_site in {name}: {exc}") from exc

    chains: dict[str, Chain] = {}
    for (group, atom, chain_id, seq_id, resname), xyz, is_first in zip(
        zip(*columns, strict=True), coords, first_model, strict=True
    ):
        if not is_first or group != "ATOM" or not seq_id.lstrip("-").isdigit():
            continue
        chain = chains.setdefault(str(chain_id), Chain())
        residue = int(seq_id)
        if chain.residues.setdefault(residue, str(resname)) != resname:
            raise ValueError(f"conflicting residue identity at {chain_id}/{residue} in {name}")
        if atom in BACKBONE and np.isfinite(xyz).all():
            # One coordinate per backbone atom, even if alternative conformers are present.
            chain.atoms.setdefault((residue, str(atom)), xyz)
    return chains


def read_backbone(path: Path) -> dict[str, Chain]:
    return _parse_backbone(_cif_text(path), path.name)


def kabsch_rmsd(
    mobile: np.ndarray, ref: np.ndarray, apply_to: np.ndarray | None = None
) -> tuple[float, np.ndarray | None]:
    """Superpose `mobile` onto `ref` without reflection, optionally moving other points."""
    mc, rc = mobile.mean(0), ref.mean(0)
    m, r = mobile - mc, ref - rc
    v, _, wt = np.linalg.svd(m.T @ r)
    d = np.sign(np.linalg.det(v @ wt))
    rot = v @ np.diag([1.0, 1.0, d]) @ wt
    moved = None if apply_to is None else (apply_to - mc) @ rot + rc
    return rmsd_of(m @ rot, r), moved


def rmsd_of(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(((a - b) ** 2).sum(1).mean()))


def pair(design: Chain, prediction: Chain, atoms: tuple[str, ...]) -> tuple[np.ndarray, np.ndarray]:
    """Pair like atoms at the same label_seq_id, retaining only finite coordinates."""
    keys = [
        (sid, atom)
        for sid in sorted(design.residues.keys() & prediction.residues.keys())
        for atom in atoms
        if (sid, atom) in design.atoms and (sid, atom) in prediction.atoms
    ]
    return (
        np.array([design.atoms[key] for key in keys]).reshape(-1, 3),
        np.array([prediction.atoms[key] for key in keys]).reshape(-1, 3),
    )


def _compatible(design: Chain, prediction: Chain) -> bool:
    # Partial chains can establish a unique mapping, but they do not establish
    # coverage. Reject unexplained residues and changes to a known label ID.
    return bool(prediction.residues) and all(
        design.residues.get(sid) == name for sid, name in prediction.residues.items()
    )


def _pair_chains(design: dict[str, Chain], prediction: dict[str, Chain], *, preserves_ids: bool) -> dict[str, str]:
    d1, d2 = design
    p1, p2 = prediction
    candidates = [
        {d1: t1, d2: t2}
        for t1, t2 in ((p1, p2), (p2, p1))
        if _compatible(design[d1], prediction[t1]) and _compatible(design[d2], prediction[t2])
    ]
    if preserves_ids and len(candidates) > 1:
        # Boltz-2 preserves the supplied IDs, optionally appending a copy suffix.
        # Do not use this tie-breaker for OpenDDE, which can relabel the chains.
        named = [mapping for mapping in candidates if all(p in (d, f"{d}_1") for d, p in mapping.items())]
        if named:
            candidates = named
    if not candidates:
        raise ValueError("no sequence-compatible chain mapping at shared label_seq_id positions")
    if len(candidates) != 1:
        raise ValueError("ambiguous chain mapping: both assignments match the residue identities")
    return candidates[0]


def _can_align(ref: np.ndarray, mobile: np.ndarray) -> bool:
    # Fewer than three noncollinear points leave a free rotation. In particular,
    # target alignment in that case can put the binder arbitrarily far away.
    return len(ref) >= 3 and all(np.linalg.matrix_rank(x - x.mean(0)) >= 2 for x in (ref, mobile))


def _aligned_rmsd(
    ref: np.ndarray, mobile: np.ndarray, *, evaluate: tuple[np.ndarray, np.ndarray] | None = None
) -> float:
    try:
        if not _can_align(ref, mobile):
            raise ValueError("alignment needs at least three noncollinear atom pairs")
        if evaluate is None:
            value, _ = kabsch_rmsd(mobile, ref)
        else:
            evaluation_ref, evaluation_mobile = evaluate
            _, moved = kabsch_rmsd(mobile, ref, apply_to=evaluation_mobile)
            value = rmsd_of(moved, evaluation_ref)
    except np.linalg.LinAlgError as exc:
        raise ValueError("alignment did not converge") from exc
    if not math.isfinite(value):
        raise ValueError("alignment produced a nonfinite RMSD")
    return value


def score_geometry(
    design_path: Path, prediction_path: Path | None, target: str, *, boltz2: bool = False
) -> dict[str, Any]:
    """Bind the score to the actual design input and require full coverage for each metric."""
    record: dict[str, Any] = {"target_chain": target}
    try:
        # Hash the same decompressed bytes that are parsed, not a second read
        # of a path that might have been replaced since scoring.
        design_text = _cif_text(design_path)
        record["design_cif_sha256"] = hashlib.sha256(design_text.encode("utf-8")).hexdigest()
        design = _parse_backbone(design_text, design_path.name)
        record["design_chains"] = sorted(design)
        if len(design) != 2 or target not in design:
            raise ValueError("expected two design chains, including the named design target")
        binder = next(chain for chain in design if chain != target)
        nt, nb = len(design[target].residues), len(design[binder].residues)
        nbb = nb * len(BACKBONE)
        record.update(
            binder_chain=binder,
            expected_target_ca=nt,
            expected_binder_ca=nb,
            expected_binder_backbone_atoms=nbb,
        )
        if prediction_path is None:
            record.update(n_target_ca=0, n_binder_ca=0, n_binder_backbone_atoms=0)
            raise ValueError("no unique prediction CIF to score")
        prediction = read_backbone(prediction_path)
        record["prediction_chains"] = sorted(prediction)
        if len(prediction) != 2:
            raise ValueError("expected two prediction chains")
        mapping = _pair_chains(design, prediction, preserves_ids=boltz2)
    except ValueError as exc:
        return {**record, "geometry_status": "untested", "geometry_blocker": str(exc)}

    record["chain_mapping"] = mapping
    dt, pt = pair(design[target], prediction[mapping[target]], ("CA",))
    db, pb = pair(design[binder], prediction[mapping[binder]], ("CA",))
    dbb, pbb = pair(design[binder], prediction[mapping[binder]], BACKBONE)
    record.update(n_target_ca=len(dt), n_binder_ca=len(db), n_binder_backbone_atoms=len(dbb))
    blockers = []
    if len(dt) == nt and len(db) == nb:
        try:
            record["target_aligned_binder_ca_rmsd"] = _aligned_rmsd(dt, pt, evaluate=(db, pb))
        except ValueError as exc:
            blockers.append(f"target-aligned RMSD: {exc}")
    else:
        blockers.append(f"incomplete C-alpha coverage (target {len(dt)}/{nt}, binder {len(db)}/{nb})")
    if len(dbb) == nbb:
        try:
            record["binder_only_backbone_rmsd"] = _aligned_rmsd(dbb, pbb)
        except ValueError as exc:
            blockers.append(f"binder-only RMSD: {exc}")
    else:
        blockers.append(f"incomplete binder backbone coverage ({len(dbb)}/{nbb} atoms)")
    record["geometry_status"] = ("measured", "partial", "untested")[len(blockers)]
    if blockers:
        record["geometry_blocker"] = "; ".join(blockers)

    if boltz2:
        # This is a local approximation of the repository ppi leg. The refold
        # lacks the conditioning annotations the pipeline metric reads.
        dtb, ptb = pair(design[target], prediction[mapping[target]], BACKBONE)
        ntb = nt * len(BACKBONE)
        record.update(n_target_backbone_atoms=len(dtb), expected_target_backbone_atoms=ntb)
        if len(dtb) == ntb and len(db) == nb:
            try:
                rmsd = _aligned_rmsd(dtb, ptb, evaluate=(db, pb))
            except ValueError as exc:
                record["ppi_geometry_blocker"] = str(exc)
            else:
                record["target_backbone_aligned_binder_ca_rmsd_approx"] = rmsd
                record["ppi_leg_target_bb_aligned_rmsd_le_2_5_approx"] = rmsd <= 2.5
        else:
            record["ppi_geometry_blocker"] = f"incomplete target backbone ({len(dtb)}/{ntb}) or binder C-alpha"
    return record


def find_designs(run: Path, *, stem: str) -> list[Path]:
    """Match a design stem exactly, without treating it as a glob."""
    return sorted(
        path
        for path in (run / "inference_samples").rglob("*.cif*")
        if path.is_file() and path.name.endswith(CIF_SUFFIXES) and structure_stem(path) == stem
    )


def _decimal(value: Any, places: int = 2) -> str:
    return f"{value:.{places}f}" if type(value) in (int, float) else "-"


def _boltz_confidence(path: Path, record: dict[str, Any]) -> None:
    record["boltz2_confidence_path"] = repository_relative(path)
    record["ppi_status"] = "untested"
    try:
        confidence = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(confidence, dict):
            raise ValueError("expected a confidence JSON object")
    except FileNotFoundError:
        record["ppi_blocker"] = "missing Boltz-2 confidence"
        return
    except (OSError, ValueError) as exc:
        record["ppi_blocker"] = f"invalid Boltz-2 confidence: {exc}"
        return

    bounds = {
        "overall_plddt": 100.0,
        "overall_ptm": 100.0,
        "overall_iptm": 100.0,
        "ptm_coi": 100.0,
        "iptm_coi": 100.0,
        "plddt_coi": 100.0,
        "min_ipae_coi": math.inf,
        "ipae_coi": math.inf,
        "pae_coi": math.inf,
        "ranking_score": math.inf,
    }
    for key, upper in bounds.items():
        value = confidence.get(key)
        if type(value) in (int, float) and 0 <= value <= upper and value < math.inf:
            record[f"boltz2_{key}"] = value
    for key in ("oracle_name", "chain_of_interest"):
        if isinstance(confidence.get(key), str) and confidence[key]:
            record[f"boltz2_{key}"] = confidence[key]

    ip = record.get("boltz2_overall_iptm")
    if ip is not None:
        fraction = ip / 100.0  # This field comes from the repository's 0-100 scale.
        record["boltz2_iptm_fraction"] = fraction
        record["openai_iptm_ge_0_5"] = fraction >= 0.5

    coi = record.get("boltz2_chain_of_interest")
    mapping = record.get("chain_mapping")
    if not coi or not mapping:
        record["ppi_blocker"] = "binder chain of interest could not be verified"
        return
    binder, target = record["binder_chain"], record["target_chain"]
    agrees = coi in (binder, mapping[binder]) and coi not in (target, mapping[target])
    record["coi_agrees_with_inferred_binder"] = agrees
    if not agrees:
        record["ppi_blocker"] = "Boltz-2 chain of interest does not uniquely identify the design binder"
        return

    ptm, ipae = record.get("boltz2_ptm_coi"), record.get("boltz2_min_ipae_coi")
    if ptm is not None:
        record["ppi_leg_ptm_coi_ge_80"] = ptm >= 80.0
    if ipae is not None:
        record["ppi_leg_min_ipae_coi_le_1_5"] = ipae <= 1.5
    legs = [
        record.get("ppi_leg_ptm_coi_ge_80"),
        record.get("ppi_leg_min_ipae_coi_le_1_5"),
        record.get("ppi_leg_target_bb_aligned_rmsd_le_2_5_approx"),
    ]
    if any(leg is None for leg in legs):
        record["ppi_blocker"] = "missing valid binder confidence or target-backbone-aligned geometry"
        return
    # This local approximation is not the pipeline's ppi.pass.
    record["ppi_status"] = "measured"
    record["ppi_all_three_legs_local"] = all(legs)
    record["ppi_legs_met_local"] = f"{sum(legs)}/3"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Score existing Boltz-2 refolds against their input designs.")
    parser.add_argument("campaign", type=Path, help="Root directory containing the saved designs and Boltz-2 refolds")
    parser.add_argument("--output", type=Path, help="Score JSON (default: <campaign>/refold_rmsd.json)")
    args = parser.parse_args(argv)
    root = args.campaign
    if not root.is_dir():
        parser.error(f"campaign directory does not exist: {root}")
    results = []
    for refold_path in sorted(root.rglob("*_boltz2_ppi_refolded.cif")):
        # The generation archive keeps a copy of every finished run. Counting it
        # would count the same design twice, so the archive tree is skipped.
        if "generations" in refold_path.relative_to(root).parts:
            continue
        # Walk up to the run directory rather than counting path components:
        # a refold may sit at <run>/evaluation_samples/... or, from an older
        # evaluation, at <run>/<subdir>/evaluation_samples/..., and a fixed
        # parents[n] silently resolves to the wrong directory for one of them.
        run_dir = None
        for parent in refold_path.parents:
            if (parent / "inference_samples").is_dir() and parent.name.startswith("protein_"):
                run_dir = parent
                break
        rec: dict[str, Any] = {
            "refold": repository_relative(refold_path),
            "oracle": "boltz2",
            "method": "Boltz-2 prediction; Kabsch superposition computed directly from coordinates",
        }
        if run_dir is None:
            rec.update(geometry_status="untested", geometry_blocker="no run directory above refold")
            results.append(rec)
            continue
        rec["run"] = repository_relative(run_dir)
        # Match each refold to ITS OWN design. With num_replicates > 1 a run holds
        # many designs, and taking the first would score every refold against
        # design zero -- wrong, and wrong in a way that still produces numbers.
        #
        # A refold sits at evaluation_samples/<example_id>/<example_id>_boltz2_ppi_refolded.cif
        # where <example_id> is the design file's stem plus an 8-hex digest, so
        # stripping that digest gives the design stem to look for.
        example_id = refold_path.parent.name
        design_stem = re.sub(r"_[0-9a-f]{8}$", "", example_id)
        candidates = find_designs(run_dir, stem=design_stem)
        target = RUN_NAME.fullmatch(run_dir.name)
        if not target:
            rec.update(geometry_status="untested", geometry_blocker="target chain is not named by run")
        elif len(candidates) != 1:
            rec.update(
                geometry_status="untested", geometry_blocker=f"{len(candidates)} candidate designs for {design_stem}"
            )
        else:
            design_path = candidates[0]
            rec["design"] = repository_relative(design_path)
            rec.update(score_geometry(design_path, refold_path, target[1], boltz2=True))

        # --- thresholds, each named with the scale it belongs to ---------------
        ta = rec.get("target_aligned_binder_ca_rmsd")
        bo = rec.get("binder_only_backbone_rmsd")
        if ta is not None:
            rec["openai_8_2_target_aligned_lt5A"] = bool(ta < 5.0)
            rec["openai_8_3_gate_target_aligned_lt2_2A"] = bool(ta < 2.2)
        if bo is not None:
            rec["openai_8_2_binder_only_lt3A"] = bool(bo < 3.0)

        conf = refold_path.with_name(refold_path.name.removesuffix("_refolded.cif") + "_confidences.json")
        _boltz_confidence(conf, rec)
        results.append(rec)

    if not results:
        parser.exit(1, f"no Boltz-2 refolds to score under {root}\n")
    out = args.output or root / "refold_rmsd.json"
    write_text_atomically(out, json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(f"{len(results)} refold(s) scored -> {out}\n")
    print(
        f"{'run':<34}{'binder':>7}{'tgt-aln CA':>12}{'binder bb':>11}"
        f"{'ipTM':>8}{'ptm_coi':>9}{'<5A':>6}{'<3A':>6}{'ipTM>=.5':>10}"
    )
    print("-" * 103)
    for r in results:
        name = Path(r.get("run", r["refold"])).name
        print(
            f"{name:<34}{r.get('n_binder_ca', '-'):>7}"
            f"{_decimal(r.get('target_aligned_binder_ca_rmsd')):>12}"
            f"{_decimal(r.get('binder_only_backbone_rmsd')):>11}"
            f"{_decimal(r.get('boltz2_iptm_fraction'), 3):>8}{_decimal(r.get('boltz2_ptm_coi'), 1):>9}"
            f"{r.get('openai_8_2_target_aligned_lt5A', '-')!s:>6}"
            f"{r.get('openai_8_2_binder_only_lt3A', '-')!s:>6}"
            f"{r.get('openai_iptm_ge_0_5', '-')!s:>10}"
        )
    return int(not any(r["geometry_status"] in ("measured", "partial") for r in results))


if __name__ == "__main__":
    raise SystemExit(main())
