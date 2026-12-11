import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from scripts import opendde_rmsd, per_target_rates, pool_ppi, refold_rmsd, two_oracle_table

_TGT = "target_aligned_binder_ca_rmsd"
_BND = "binder_only_backbone_rmsd"
_RUN = "EXAMPLE/protein_1ABC_C"
_STEM = "binder_0_generated"
_JOB = "EXAMPLE__protein_1ABC_C__binder_0_generated"


def test_rate_reports_count_supplied_rows_and_reject_duplicate_inputs(tmp_path, capsys):
    score = {
        "oracle": "boltz2",
        "method": "synthetic test method",
        "run": r"Z:\demo\EXAMPLE\protein_1ABC_C",
        "design": r"Z:\demo\EXAMPLE\protein_1ABC_C\design.cif",
        **{key: True for key in pool_ppi.CRITERIA.values() if key},
    }
    path = tmp_path / "scores.json"
    path.write_text(json.dumps([score]), encoding="utf-8")
    assert pool_ppi.main([str(path)]) == 0
    assert "1/1 = 100.0%" in capsys.readouterr().out
    assert per_target_rates.main([str(path)]) == 0
    report = capsys.readouterr().out
    assert "| EXAMPLE/protein_1ABC_C | 1 | 1/1" in report
    assert "Coverage of the original generation runs is unknown" in report
    with pytest.raises(SystemExit):
        pool_ppi.main([str(path), str(path)])
    alias = {**score, "design": "/mnt/z/demo/EXAMPLE/protein_1ABC_C/design.cif"}
    path.write_text(json.dumps([score, alias]), encoding="utf-8")
    with pytest.raises(SystemExit):
        pool_ppi.main([str(path)])
    path.write_text(json.dumps([{**score, "run": "protein_1ABC_C"}]), encoding="utf-8")
    with pytest.raises(SystemExit):
        per_target_rates.main([str(path)])


def _structure(path, chains, *, binder_displacement=0, transformed=False, target_residues=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = (
        "group_PDB",
        "label_atom_id",
        "label_asym_id",
        "label_seq_id",
        "label_comp_id",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
    )
    rows = ["data_fixture", "#", "loop_", *(f"_atom_site.{column}" for column in columns)]
    positions = np.array([[0, 0, 0], [3, 0, 0], [0, 4, 0]])
    offsets = np.array([[0, -1, 0], [0, 0, 0], [1, 0, 0], [1, 1, 0]])
    for i, (chain, residues) in enumerate(chains):
        for seq, residue in enumerate(residues[: target_residues if i == 0 else None], start=1):
            for atom, offset in zip(refold_rmsd.BACKBONE, offsets, strict=True):
                block, position = divmod(seq - 1, len(positions))
                xyz = positions[position] + offset + [block * 11, i * 10, i * binder_displacement]
                if transformed:
                    xyz = xyz[[1, 0, 2]] * [1, -1, 1] + [11, -20, 4]
                rows.append(f"ATOM {atom} {chain} {seq} {residue} " + " ".join(map(str, xyz)))
    text = "\n".join([*rows, "#", ""])
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text, encoding="utf-8")


def _chains(target, binder):
    return [(target, ("ALA", "VAL", "LEU")), (binder, ("GLY", "SER", "TYR"))]


def _prediction(root, job=_JOB, seed=19, sample=1):
    return root / job / f"seed_{seed}" / "predictions" / f"{job}_sample_{sample}.cif"


def _sidecar(prediction, payload):
    job, _, sample = prediction.stem.rpartition("_sample_")
    path = prediction.with_name(f"{job}_summary_confidence_sample_{sample}.json")
    path.write_text(payload, encoding="utf-8")
    return path


def _design(campaign, stem=_STEM, suffix=".cif"):
    return campaign / _RUN / "inference_samples" / stem / f"{stem}{suffix}"


def test_opendde_uses_sequence_mapping_and_reads_the_same_sample_sidecar(tmp_path):
    campaign = tmp_path / "campaign"
    pred_root = tmp_path / "predictions"
    design = _design(campaign, suffix=".cif.gz")
    prediction = _prediction(pred_root)
    _structure(design, _chains("C", "A"))
    # "A" is the design binder but label A is the *target* in this prediction.
    _structure(prediction, _chains("A", "B"), binder_displacement=4, transformed=True)
    _sidecar(_prediction(pred_root, sample=0), '{"ptm": 0.12}')
    sidecar = _sidecar(prediction, '{"ptm": 0.92, "iptm": 0.81, "plddt": 87.5, "num_recycles": 8}')
    output = tmp_path / "scores.json"

    assert opendde_rmsd.main([str(pred_root), str(campaign), str(output), "--observed-only"]) == 0
    (record,) = json.loads(output.read_text(encoding="utf-8"))
    assert Path(record["design"]) == design
    assert record["seed"] == 19
    assert record["sample"] == 1
    assert "20261201" not in record["method"]
    assert record["chain_mapping"] == {"C": "A", "A": "B"}
    assert record["geometry_status"] == "measured"
    assert tuple(round(record[key], 3) for key in (_TGT, _BND)) == (4.0, 0.0)
    assert (record[_TGT], record[_BND]) == pytest.approx((4.0, 0.0), abs=1e-12)
    assert (record["n_target_ca"], record["n_binder_ca"], record["n_binder_backbone_atoms"]) == (3, 3, 12)
    assert Path(record["opendde_summary_confidence"]) == sidecar
    assert record["confidence_status"] == "measured"
    assert (record["opendde_ptm"], record["opendde_iptm"], record["opendde_plddt"]) == (0.92, 0.81, 87.5)
    assert record["opendde_num_recycles"] == 8
    assert record["opendde_provenance_status"] == "unverified"
    assert record["oracle"] == "opendde"
    assert record["design_cif_sha256"] == hashlib.sha256(gzip.decompress(design.read_bytes())).hexdigest()
    assert not any(key.startswith("ppi_") for key in record)


@pytest.mark.parametrize(
    ("payload", "status", "reason"),
    [
        (None, "untested", "missing summary"),
        ("not JSON", "untested", "invalid summary"),
        ("[]", "untested", "invalid summary"),
        ('{"ptm": true, "iptm": NaN, "plddt": 100.1}', "untested", "ptm, iptm, plddt"),
        ('{"ptm": 0.75, "iptm": 5, "plddt": 99}', "partial", "iptm"),
    ],
)
def test_bad_confidence_does_not_erase_geometry(tmp_path, payload, status, reason):
    design = _design(tmp_path)
    prediction = _prediction(tmp_path / "pred")
    _structure(design, _chains("C", "A"))
    _structure(prediction, _chains("B", "A"))
    if payload is not None:
        _sidecar(prediction, payload)

    record = opendde_rmsd.score_prediction(prediction, tmp_path)
    assert record["geometry_status"] == "measured"
    assert record["confidence_status"] == status
    assert reason in record["confidence_blocker"]
    assert "opendde_iptm" not in record


def test_design_stem_collision_is_recorded_without_picking_the_first(tmp_path):
    design = _design(tmp_path)
    duplicate = design.parent.parent / "other" / design.name
    prediction = _prediction(tmp_path / "pred")
    for path in (design, duplicate):
        _structure(path, _chains("C", "A"))
    _structure(prediction, _chains("B", "A"))

    record = opendde_rmsd.score_prediction(prediction, tmp_path)
    assert record["geometry_status"] == "untested"
    assert "2 candidate designs" in record["geometry_blocker"]
    assert "design" not in record


def test_identical_chains_are_ambiguous_without_preserved_ids(tmp_path):
    design = tmp_path / "design.cif"
    prediction = tmp_path / "prediction.cif"
    residues = ("ALA", "VAL", "LEU")
    _structure(design, [("C", residues), ("A", residues)])
    _structure(prediction, [("C_1", residues), ("A_1", residues)])

    score = refold_rmsd.score_geometry(design, prediction, "C")
    assert score["geometry_status"] == "untested"
    assert "ambiguous chain mapping" in score["geometry_blocker"]
    score = refold_rmsd.score_geometry(design, prediction, "C", boltz2=True)
    assert score["geometry_status"] == "measured"
    assert score["chain_mapping"] == {"C": "C_1", "A": "A_1"}


def test_missing_target_geometry_does_not_erase_binder_only_result(tmp_path):
    design = tmp_path / "design.cif"
    prediction = tmp_path / "prediction.cif"
    _structure(design, _chains("C", "A"))
    _structure(prediction, _chains("B", "A"), target_residues=2)
    score = refold_rmsd.score_geometry(design, prediction, "C")
    assert score["geometry_status"] == "partial"
    assert score["n_target_ca"] == 2
    assert _TGT not in score
    assert round(score[_BND], 3) == 0.0
    assert score[_BND] == pytest.approx(0.0, abs=1e-12)


def test_boltz_cli_uses_exact_design_and_known_iptm_scale(tmp_path):
    design = _design(tmp_path)
    _structure(design, _chains("C", "A"))
    for stem in (_STEM, "binder_missing_generated"):
        example = stem + "_1234abcd"
        directory = tmp_path / _RUN / "evaluation_samples" / example
        _structure(directory / f"{example}_boltz2_ppi_refolded.cif", _chains("C_1", "A_1"))
        (directory / f"{example}_other_confidences.json").write_text('{"overall_iptm": 90}', encoding="utf-8")
        (directory / f"{example}_boltz2_ppi_confidences.json").write_text('{"overall_iptm": 1}', encoding="utf-8")

    output = tmp_path / "boltz.json"
    assert refold_rmsd.main([str(tmp_path), "--output", str(output)]) == 0
    measured, missing = json.loads(output.read_text(encoding="utf-8"))
    assert measured["geometry_status"] == "measured"
    assert measured["boltz2_iptm_fraction"] == 0.01
    assert not measured["openai_iptm_ge_0_5"]
    assert missing["geometry_status"] == "untested"
    assert "0 candidate designs" in missing["geometry_blocker"]


def _row(name, **metrics):
    run = f"campaign/{_RUN}"
    return {
        "run": run,
        "design": f"{run}/inference_samples/{name}.cif",
        "design_cif_sha256": hashlib.sha256(name.encode()).hexdigest(),
        "target_chain": "C",
        "binder_chain": "A",
        "n_target_ca": 3,
        "expected_target_ca": 3,
        "n_binder_ca": 3,
        "expected_binder_ca": 3,
        "n_binder_backbone_atoms": 12,
        "expected_binder_backbone_atoms": 12,
        **metrics,
    }


def test_report_keeps_multiple_designs_and_compares_each_geometry_axis_separately():
    b = [_row("d1", **{_TGT: 4.5, _BND: 1}), _row("d2", **{_TGT: 5, _BND: 1})]
    o = [
        _row("d1", **{_TGT: 2.1, "opendde_ptm": 0.89, "opendde_iptm": 0.71, "opendde_plddt": 88.05}),
        _row("d2", **{_TGT: 4.999, _BND: 2}),
        _row("unpaired", **{_TGT: 9, _BND: 9}),
        {"geometry_status": "untested"},
    ]
    report, n = two_oracle_table.compare(b, o)

    assert n == 2
    assert "0 Boltz-2 only, 1 OpenDDE only" in report
    assert "Rows without a design identity: 0 Boltz-2, 1 OpenDDE" in report
    assert "<5 Å — 1/2, with 2/2 measured" in report
    assert "<3 Å — 1/2, with 1/2 measured" in report
    assert "Target-aligned binder C-alpha RMSD <5 Å (Boltz-2 fail, OpenDDE pass)" in report
    assert "0.890 | 0.710 | 88.05" in report


def test_report_does_not_join_different_campaigns_with_the_same_run_and_stem():
    design = _row("d1", **{_TGT: 1, _BND: 1})
    other = {**design, "design": design["design"].replace("campaign", "other"), "run": f"other/{_RUN}"}
    report, n = two_oracle_table.compare([design], [other])

    assert n == 0
    assert "1 Boltz-2 only, 1 OpenDDE only" in report


def test_report_ambiguity_requires_an_explicit_selection(tmp_path, capsys):
    b = [_row("d1", **{_TGT: 1, _BND: 1})]
    o = [
        _row("d1", seed=23, sample=0, **{_TGT: 7, _BND: 1}),
        _row("d1", seed="23", prediction="test_sample_1.cif", **{_TGT: 2, _BND: 1}),
    ]
    boltz, opendde, output = (tmp_path / name for name in ("b.json", "o.json", "report.md"))
    boltz.write_text(json.dumps(b), encoding="utf-8")
    opendde.write_text(json.dumps(o), encoding="utf-8")
    args = ["--boltz", str(boltz), "--opendde", str(opendde), "--output", str(output)]

    with pytest.raises(SystemExit, match="1"):
        two_oracle_table.main(args)
    assert "multiple results" in capsys.readouterr().err
    assert not output.exists()
    assert two_oracle_table.main([*args, "--seed", "23", "--sample", "1"]) == 0
    report = output.read_text(encoding="utf-8")
    assert "1/2 rows" in report
    assert "1.000 | 2.000 | 1.000 | 1.000 | agree" in report
    assert "23 / 1 |" in report


@pytest.mark.parametrize("input_name", ["boltz.json", "opendde.json"])
def test_report_cannot_replace_a_score_input(tmp_path, capsys, input_name):
    boltz = tmp_path / "boltz.json"
    opendde = tmp_path / "opendde.json"
    for path in (boltz, opendde):
        path.write_text("[]", encoding="utf-8")
    subdirectory = tmp_path / "reports"
    subdirectory.mkdir()
    output = subdirectory / ".." / input_name

    with pytest.raises(SystemExit, match="1"):
        two_oracle_table.main(["--boltz", str(boltz), "--opendde", str(opendde), "--output", str(output)])

    assert "Report output must be separate from both score inputs" in capsys.readouterr().err
    assert boltz.read_text(encoding="utf-8") == "[]"
    assert opendde.read_text(encoding="utf-8") == "[]"


def test_report_matches_relative_windows_and_wsl_paths(monkeypatch):
    monkeypatch.setattr(two_oracle_table, "ROOT", Path("Z:/fixture"))
    boltz = _row("same", **{_TGT: 1, _BND: 1})
    opendde = {**boltz, **{key: ("z:/fixture/" + boltz[key]).replace("/", "\\") for key in ("design", "run")}}
    assert two_oracle_table.compare([boltz], [opendde])[1] == 1
    opendde = {**boltz, **{key: f"/mnt/z/fixture/{boltz[key]}" for key in ("design", "run")}}
    assert two_oracle_table.compare([boltz], [opendde])[1] == 1


def _boltz_prediction(campaign, *, stem=_STEM, displacement=0):
    tag = stem + "_1234abcd"
    directory = campaign / _RUN / "evaluation_samples" / tag
    prediction = directory / f"{tag}_boltz2_ppi_refolded.cif"
    _structure(prediction, _chains("C_1", "A_1"), binder_displacement=displacement)
    return prediction, directory / f"{tag}_boltz2_ppi_confidences.json"


def _score_boltz(campaign):
    output = campaign / "boltz_scores.json"
    assert refold_rmsd.main([str(campaign), "--output", str(output)]) == 0
    return json.loads(output.read_text(encoding="utf-8"))


def test_truncated_prediction_does_not_pass_either_geometry_check(tmp_path):
    design = _design(tmp_path)
    prediction = _prediction(tmp_path / "pred")
    _structure(design, [("C", ("ALA",) * 100), ("A", ("GLY",) * 100)])
    _structure(prediction, [("B", ("ALA",) * 3), ("A", ("GLY",))])
    record = opendde_rmsd.score_prediction(prediction, tmp_path)
    assert (record["n_target_ca"], record["expected_target_ca"]) == (3, 100)
    assert (record["n_binder_ca"], record["expected_binder_ca"]) == (1, 100)
    assert (record["n_binder_backbone_atoms"], record["expected_binder_backbone_atoms"]) == (4, 400)
    assert record["geometry_status"] == "untested"
    assert "incomplete" in record["geometry_blocker"]
    assert _TGT not in record and _BND not in record


def test_incomplete_binder_backbone_does_not_erase_complete_ca_metric(tmp_path):
    design = _design(tmp_path)
    prediction = _prediction(tmp_path / "pred")
    _structure(design, _chains("C", "A"))
    _structure(prediction, _chains("B", "A"))
    lines = prediction.read_text(encoding="utf-8").splitlines(keepends=True)
    prediction.write_text("".join(line for line in lines if not line.startswith("ATOM O A 1 ")), encoding="utf-8")
    record = opendde_rmsd.score_prediction(prediction, tmp_path)
    assert record["geometry_status"] == "partial"
    assert record[_TGT] == pytest.approx(0.0, abs=1e-12)
    assert _BND not in record
    assert (record["n_binder_backbone_atoms"], record["expected_binder_backbone_atoms"]) == (11, 12)


def test_report_rejects_replaced_cif_at_same_path_and_legacy_path_only_rows(tmp_path):
    design = _design(tmp_path)
    prediction = _prediction(tmp_path / "pred")
    _structure(design, _chains("C", "A"))
    _structure(prediction, _chains("B", "A"))
    open_row = opendde_rmsd.score_prediction(prediction, tmp_path)
    _structure(design, _chains("C", "A"), binder_displacement=1)
    _boltz_prediction(tmp_path)
    (boltz_row,) = _score_boltz(tmp_path)

    assert open_row["design"] == boltz_row["design"]
    assert open_row["design_cif_sha256"] != boltz_row["design_cif_sha256"]
    report, count = two_oracle_table.compare([boltz_row], [open_row])
    assert count == 0
    assert "SHA-256 differs" in report
    del open_row["design_cif_sha256"]
    report, count = two_oracle_table.compare([boltz_row], [open_row])
    assert count == 0
    assert "missing design CIF SHA-256" in report


def test_report_rejects_even_the_same_digest_if_chain_roles_disagree():
    boltz = _row("same", **{_TGT: 0.0, _BND: 0.0})
    opendde = {**boltz, "binder_chain": "C", "target_chain": "A"}
    report, count = two_oracle_table.compare([boltz], [opendde])
    assert count == 0
    assert "chain roles are missing or disagree" in report


def test_planned_missing_job_survives_scoring_and_comparison(tmp_path):
    pred_root = tmp_path / "pred"
    other_stem = "binder_1_generated"
    other_job = _JOB.replace(_STEM, other_stem)
    _structure(_design(tmp_path), _chains("C", "A"))
    _structure(_design(tmp_path, stem=other_stem), _chains("C", "A"))
    _structure(_prediction(pred_root, sample=0), _chains("B", "A"))
    _boltz_prediction(tmp_path)
    jobs, scores, report = (tmp_path / name for name in ("jobs.json", "open.json", "comparison.md"))
    jobs.write_text(json.dumps([{"name": job, "modelSeeds": [19]} for job in (_JOB, other_job)]), encoding="utf-8")
    metadata = tmp_path / "runtime.json"
    metadata.write_text(
        json.dumps({"model": "opendde_v1", "release": "2.0.0", "checkpoint_sha256": "a" * 64}), encoding="utf-8"
    )
    result = opendde_rmsd.main(
        [
            str(pred_root),
            str(tmp_path),
            str(scores),
            "--jobs",
            str(jobs),
            "--samples-per-seed",
            "1",
            "--run-metadata",
            str(metadata),
        ]
    )
    assert result == 1
    present, missing = json.loads(scores.read_text(encoding="utf-8"))
    assert present["expectation"] == missing["expectation"] == "expected"
    assert present["prediction_status"] == "present"
    assert missing["prediction_status"] == "missing"
    assert missing["job"] == other_job and missing["seed"] == 19 and missing["sample"] == 0
    assert missing["design_cif_sha256"] and missing["geometry_status"] == "untested"
    assert present["oracle"] == "opendde" and present["opendde_model"] == "opendde_v1"
    assert present["opendde_provenance_status"] == "recorded"

    boltz = _score_boltz(tmp_path)
    result = two_oracle_table.main(
        ["--boltz", str(tmp_path / "boltz_scores.json"), "--opendde", str(scores), "--output", str(report)]
    )
    assert result == 1
    markdown = report.read_text(encoding="utf-8")
    assert "Selected planned samples: 2, with 1 missing CIFs" in markdown
    assert "1/2, with 1/2 measured by both" in markdown
    assert "declares opendde_v1" in markdown and "OpenDDE v2" not in markdown
    with pytest.raises(ValueError, match="expected OpenDDE rows are missing or changed"):
        two_oracle_table.compare(boltz, [present])


def test_duplicate_and_missing_seed_rank_slots_are_not_silently_selected(tmp_path):
    root = tmp_path / "pred"
    expected = _prediction(root, sample=0)
    duplicate = root / _JOB / "seed_019" / "predictions" / expected.name
    unexpected = _prediction(root, seed=44, sample=0)
    _structure(_design(tmp_path), _chains("C", "A"))
    for path in (expected, duplicate, unexpected):
        _structure(path, _chains("B", "A"))
    jobs, scores = tmp_path / "jobs.json", tmp_path / "scores.json"
    jobs.write_text(json.dumps([{"name": _JOB, "modelSeeds": [123]}]), encoding="utf-8")
    assert (
        opendde_rmsd.main(
            [
                str(root),
                str(tmp_path),
                str(scores),
                "--jobs",
                str(jobs),
                "--samples-per-seed",
                "2",
                "--seed",
                "19",
                "--seed",
                "20",
            ]
        )
        == 1
    )
    rows = json.loads(scores.read_text(encoding="utf-8"))
    planned = {(r["seed"], r["sample"]): r["prediction_status"] for r in rows if r["expectation"] == "expected"}
    assert planned == {(19, 0): "duplicate", (19, 1): "missing", (20, 0): "missing", (20, 1): "missing"}
    assert [(r["seed"], r["sample"]) for r in rows if r["expectation"] == "unexpected"] == [(44, 0)]
    assert len(rows[0]["prediction_paths"]) == 2 and _TGT not in rows[0]


@pytest.mark.parametrize(
    ("sidecar", "expected_status", "expected_agreement"),
    [
        ({"chain_of_interest": "C_1", "ptm_coi": 95, "min_ipae_coi": 0.7}, "untested", False),
        ({"ptm_coi": 95, "min_ipae_coi": 0.7}, "untested", None),
        ({"chain_of_interest": "A_1", "ptm_coi": 150, "min_ipae_coi": -3}, "untested", True),
        ([], "untested", None),
        ({"chain_of_interest": "A_1", "ptm_coi": 95, "min_ipae_coi": 0.7}, "measured", True),
    ],
)
def test_local_boltz_ppi_needs_valid_binder_confidence(tmp_path, sidecar, expected_status, expected_agreement):
    _structure(_design(tmp_path), _chains("C", "A"))
    _, confidence_path = _boltz_prediction(tmp_path)
    confidence_path.write_text(json.dumps(sidecar), encoding="utf-8")
    (record,) = _score_boltz(tmp_path)
    assert record["geometry_status"] == "measured"
    assert record["ppi_status"] == expected_status
    assert record.get("coi_agrees_with_inferred_binder") is expected_agreement
    if expected_status == "untested":
        assert record["ppi_blocker"]
        assert "ppi_all_three_legs_local" not in record
    else:
        assert record["ppi_all_three_legs_local"] is True


def test_thresholds_use_full_precision_in_score_files_and_report(tmp_path):
    _structure(_design(tmp_path), _chains("C", "A"))
    prediction = _prediction(tmp_path / "pred")
    _structure(prediction, _chains("B", "A"), binder_displacement=4.9996)
    _boltz_prediction(tmp_path, displacement=4.9996)
    opendde = opendde_rmsd.score_prediction(prediction, tmp_path)
    (boltz,) = _score_boltz(tmp_path)
    assert opendde[_TGT] == pytest.approx(4.9996, abs=1e-12)
    assert boltz["openai_8_2_target_aligned_lt5A"] is True
    report, count = two_oracle_table.compare([boltz], [opendde])
    assert count == 1 and "<5 Å — 1/1, with 1/1 measured by both" in report
    assert "4.9996" in report
    _boltz_prediction(tmp_path, displacement=2.5004)
    (boltz,) = _score_boltz(tmp_path)
    assert boltz["ppi_leg_target_bb_aligned_rmsd_le_2_5_approx"] is False


def test_matching_paths_without_comparable_geometry_return_failure(tmp_path):
    b = _row("design", **{_TGT: 1, _BND: 1})
    # Even numeric fields from an incomplete measurement are not eligible.
    o = _row("design", n_target_ca=1, n_binder_backbone_atoms=4, **{_TGT: 1, _BND: 1})
    boltz, opendde, report = (tmp_path / name for name in ("b.json", "o.json", "r.md"))
    boltz.write_text(json.dumps([b]), encoding="utf-8")
    opendde.write_text(json.dumps([o]), encoding="utf-8")
    assert two_oracle_table.main(["--boltz", str(boltz), "--opendde", str(opendde), "--output", str(report)]) == 1
    assert "No geometry metric was measured by both oracles" in report.read_text(encoding="utf-8")
