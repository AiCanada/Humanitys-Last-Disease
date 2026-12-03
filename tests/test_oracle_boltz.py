"""Tests for the Boltz-2 oracle adapter. No boltz import, no weights, no GPU."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from rfproteina.metrics.oracles import boltz_oracle
from rfproteina.metrics.oracles.boltz_oracle import Boltz2Oracle


def test_to_yaml_format():
    y = Boltz2Oracle.to_yaml({"A": "ACD", "B": "EF"})
    assert "version: 1" in y
    assert "- protein:" in y
    assert "id: A" in y
    assert 'sequence: "ACD"' in y


def _write_predictions(predictions_dir, stem, chain_key_a, chain_key_b):
    predictions_dir.mkdir(parents=True)
    (predictions_dir / f"{stem}_model_0.cif").write_text("# cif\n")
    conf = {
        "confidence_score": 0.84,
        "ptm": 0.85,
        "iptm": 0.82,
        "complex_plddt": 0.88,
        "chains_ptm": {chain_key_a: 0.86, chain_key_b: 0.84},
        "pair_chains_iptm": {
            chain_key_a: {chain_key_a: 1.0, chain_key_b: 0.82},
            chain_key_b: {chain_key_a: 0.82, chain_key_b: 1.0},
        },
    }
    (predictions_dir / f"confidence_{stem}_model_0.json").write_text(json.dumps(conf))


def test_build_output_with_chain_id_keys(tmp_path):
    pred = tmp_path / "predictions" / "design"
    _write_predictions(pred, "design", "A", "B")
    out = Boltz2Oracle.build_output(pred, "design", ["A", "B"])
    s = out.summary_confidences
    assert s["overall_plddt"] == 0.88
    assert s["ptm"] == 0.85 and s["iptm"] == 0.82
    assert s["chain_ptm"] == [0.86, 0.84]
    assert s["chain_pair_iptm"][0][1] == 0.82
    assert s["chain_pair_iptm"][0][0] is None  # diagonal


def test_build_output_with_index_keys(tmp_path):
    # Boltz may key per-chain dicts by positional index strings.
    pred = tmp_path / "predictions" / "design"
    _write_predictions(pred, "design", "0", "1")
    out = Boltz2Oracle.build_output(pred, "design", ["A", "B"])
    assert out.summary_confidences["chain_ptm"] == [0.86, 0.84]


def test_build_output_missing_cif(tmp_path):
    pred = tmp_path / "predictions" / "design"
    pred.mkdir(parents=True)
    try:
        Boltz2Oracle.build_output(pred, "design", ["A"])
    except FileNotFoundError as error:
        assert "no top-model CIF" in str(error)
    else:
        raise AssertionError("expected FileNotFoundError")


def test_parse_affinity_units(tmp_path):
    pred = tmp_path / "predictions" / "design"
    pred.mkdir(parents=True)
    (pred / "affinity_design.json").write_text(
        json.dumps({"affinity_pred_value": -1.5, "affinity_probability_binary": 0.9})
    )
    aff = boltz_oracle.parse_affinity(pred, "design")
    assert aff["affinity_log10_ic50_um"] == -1.5
    assert aff["affinity_binder_probability"] == 0.9


def test_parse_affinity_absent(tmp_path):
    pred = tmp_path / "predictions" / "design"
    pred.mkdir(parents=True)
    assert boltz_oracle.parse_affinity(pred, "design") is None


# ------------------------------------------------- the MSA declaration
#
# The shipped configuration could not return a refold: no `msa` key was written
# and `use_msa_server` is false, which Boltz rejects outright. These pin the
# declaration rather than the symptom, because the symptom was a warning line.


def test_the_default_input_declares_an_msa_source():
    """An omitted `msa` key means "generate one", not "do not use one"."""
    rendered = Boltz2Oracle.to_yaml({"A": "ACD"})
    assert "msa: empty" in rendered


def test_every_chain_carries_its_own_msa_declaration():
    """Boltz reads the key per protein entry, so one for the file will not do."""
    rendered = Boltz2Oracle.to_yaml({"A": "ACD", "B": "EF"})
    assert rendered.count("msa: empty") == 2


def test_opting_into_the_server_leaves_the_msa_key_out():
    """With --use_msa_server, Boltz builds the alignment and the key must be absent."""
    rendered = Boltz2Oracle.to_yaml({"A": "ACD"}, single_sequence=False)
    assert "msa:" not in rendered
    assert 'sequence: "ACD"' in rendered


def test_the_oracle_picks_the_declaration_from_its_own_setting(tmp_path, monkeypatch):
    """`_predict` must tie the YAML to `use_msa_server`, not to a constant."""
    seen: dict[str, str] = {}

    class _Done:
        returncode = 0
        stdout = ""
        stderr = ""

    def fake_run(cmd, **_kwargs):
        seen["cmd"] = " ".join(cmd)
        seen["yaml"] = Path(cmd[2]).read_text(encoding="utf-8")
        raise RuntimeError("stop after the input is written")

    import subprocess

    monkeypatch.setattr(subprocess, "run", fake_run)

    offline_dir = tmp_path / "offline"
    offline_dir.mkdir()
    offline = Boltz2Oracle()
    with pytest.raises(RuntimeError):
        offline._predict({"A": "ACD"}, offline_dir)
    assert "msa: empty" in seen["yaml"]
    assert "--use_msa_server" not in seen["cmd"]

    online_dir = tmp_path / "online"
    online_dir.mkdir()
    online = Boltz2Oracle(use_msa_server=True)
    with pytest.raises(RuntimeError):
        online._predict({"A": "ACD"}, online_dir)
    assert "msa:" not in seen["yaml"]
    assert "--use_msa_server" in seen["cmd"]


def _write_token_arrays(predictions_dir, stem):
    """Per-token PAE and pLDDT for two chains of 2 and 3 residues.

    ``pae[i][j] = 10 + 10 * i + j`` so every block has a distinct, hand-checkable
    minimum and mean.
    """
    import numpy as np

    pae = np.array([[10.0 + 10 * i + j for j in range(5)] for i in range(5)], dtype="float32")
    np.savez(predictions_dir / f"pae_{stem}_model_0.npz", pae=pae)
    plddt = np.array([0.9, 0.8, 0.5, 0.6, 0.7], dtype="float32")
    np.savez(predictions_dir / f"plddt_{stem}_model_0.npz", plddt=plddt)


def test_chain_lengths_unlock_the_interface_pae_the_ppi_criterion_needs(tmp_path):
    # Boltz writes a per-token PAE matrix and reports none of it in its JSON, so
    # `chain_pair_pae_min` was absent and `min_ipae_coi` -- the only interface
    # distance the `ppi` pass criterion reads -- could never be computed.
    pred = tmp_path / "predictions" / "design"
    _write_predictions(pred, "design", "A", "B")
    _write_token_arrays(pred, "design")

    out = Boltz2Oracle.build_output(pred, "design", ["A", "B"], {"A": 2, "B": 3})
    s = out.summary_confidences
    # A->B block is rows 0-1 x cols 2-4; B->A is rows 2-4 x cols 0-1.
    assert s["chain_pair_pae_min"] == [[None, 12.0], [30.0, None]]
    # A->B cells are 12,13,14,22,23,24 -> mean 18.0
    assert s["chain_pair_pae"][0][1] == pytest.approx(18.0)
    assert s["chain_pae"] == pytest.approx([15.5, 43.0])
    assert s["chain_plddt"] == pytest.approx([0.85, 0.6])

    from rfproteina.metrics.oracles.oracle_metric import extract_confidence_metrics

    # The COI reduction averages each pair's forward and reverse cell before
    # reducing, so these are not the raw matrix cells:
    #   min_ipae_coi = (12.0 + 30.0) / 2
    #   ipae_coi     = (18.0 + 40.5) / 2
    metrics = extract_confidence_metrics(s, "A", ["A", "B"])
    assert metrics["min_ipae_coi"] == pytest.approx(21.0)
    assert metrics["ipae_coi"] == pytest.approx(29.25)
    assert metrics["pae_coi"] == pytest.approx(15.5)


def test_omitting_chain_lengths_leaves_the_refold_exactly_as_it_was(tmp_path):
    # Backward compatible: every caller that does not know the token ranges still
    # gets the JSON confidences, and nothing PAE-derived is invented for it.
    pred = tmp_path / "predictions" / "design"
    _write_predictions(pred, "design", "A", "B")
    _write_token_arrays(pred, "design")

    s = Boltz2Oracle.build_output(pred, "design", ["A", "B"]).summary_confidences
    assert "chain_pair_pae_min" not in s
    assert s["chain_ptm"] == [0.86, 0.84]


def test_token_count_mismatch_reports_nothing_rather_than_a_mis_sliced_pae(tmp_path):
    # A ligand or a modified residue does not tokenise one-per-residue. Slicing
    # on the chain lengths anyway would emit a confidently wrong interface PAE,
    # so the arrays are refused instead.
    pred = tmp_path / "predictions" / "design"
    _write_predictions(pred, "design", "A", "B")
    _write_token_arrays(pred, "design")

    s = Boltz2Oracle.build_output(pred, "design", ["A", "B"], {"A": 2, "B": 99}).summary_confidences
    assert "chain_pair_pae_min" not in s
    assert "chain_pae" not in s
    assert "chain_plddt" not in s
    # The JSON-reported confidences are unaffected by the refusal.
    assert s["overall_plddt"] == 0.88
