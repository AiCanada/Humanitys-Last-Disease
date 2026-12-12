"""The post-generation Boltz screen requires actual target alignment evidence."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from rfproteina.disease import binder_refold_boltz as boltz


@pytest.fixture
def design(tmp_path):
    path = tmp_path / "pair_generated.cif"
    path.write_text(
        "data_pair\nloop_\n_entity_poly.entity_id\n_entity_poly.pdbx_strand_id\n"
        "_entity_poly.pdbx_seq_one_letter_code_can\n1 A ACK\n2 B GFD\n#\n"
        "loop_\n_atom_site.group_PDB\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
        "_atom_site.label_seq_id\n_atom_site.label_atom_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "ATOM ALA A 1 CA 0 0 0\nATOM CYS A 2 CA 1 0 0\nATOM LYS A 3 CA 0 1 0\n"
        "ATOM GLY B 1 CA 0 0 1\nATOM PHE B 2 CA 1 0 1\nATOM ASP B 3 CA 0 1 1\n#\n",
        encoding="utf-8",
    )
    return path


def _msa(design, contents):
    path = design.parent / "msa" / (hashlib.sha256(b"GFD").hexdigest() + ".a3m")
    path.parent.mkdir(exist_ok=True)
    path.write_text(contents, encoding="utf-8")
    return path


def test_alignment_requires_matching_query_and_additional_sequence(design, monkeypatch):
    monkeypatch.delenv("HLD_BOLTZ_MSA_SERVER", raising=False)
    assert boltz.missing_msa(design.parent, design, "A", ("B",)) == "target_msa_missing"
    _msa(design, ">query\nGGG\n>hit\nGFD\n")
    assert boltz.missing_msa(design.parent, design, "A", ("B",)) == "msa_query_sequence_mismatch"
    _msa(design, ">query\nGFD\n>empty\n---\n")
    assert boltz.missing_msa(design.parent, design, "A", ("B",)) == "msa_has_no_aligned_homolog"
    _msa(design, ">query\nGFD\n>hit\nGFtE\n")
    assert boltz.missing_msa(design.parent, design, "A", ("B",)) is None


def test_runtime_requires_local_model_assets(tmp_path, monkeypatch):
    monkeypatch.setattr(boltz, "_executable", lambda: "boltz")
    monkeypatch.setenv("BOLTZ_CACHE", str(tmp_path))
    assert not boltz.installed(boltz.METHOD)
    for name in ("boltz2_conf.ckpt", "boltz2_aff.ckpt", "mols.tar"):
        (tmp_path / name).touch()
    assert boltz.installed(boltz.METHOD)
    assert not boltz.installed("boltz")


def test_shared_cache_checks_query_identity_across_runs(design, tmp_path, monkeypatch):
    cache = tmp_path / "shared"
    cache.mkdir()
    monkeypatch.setenv("HLD_REFOLD_MSA_DIR", str(cache))
    file = cache / (hashlib.sha256(b"GFD").hexdigest() + ".a3m")
    file.write_text(">query\nGFD\n>hit\nGFE\n")
    assert boltz.local_alignment(tmp_path / "other", design, "B", "GFD") == file
    file.write_text(">query\nZZZ\n>hit\nGFE\n")
    with pytest.raises(ValueError, match="msa_query_sequence_mismatch"):
        boltz.local_alignment(tmp_path / "other", design, "B", "GFD")


@pytest.mark.parametrize(
    ("server", "depth", "damaged_member"),
    [(False, 2, None), (True, 2, None), (True, 1, None), (False, 2, "sequences"), (False, 2, "pae")],
)
def test_real_target_msa_is_required_in_prediction(design, monkeypatch, server, depth, damaged_member):
    from rfproteina.disease import binder_refold_metrics

    monkeypatch.setattr(boltz, "installed", lambda _: True)
    monkeypatch.setattr(boltz, "_executable", lambda: str(design))
    monkeypatch.setenv("BOLTZ_CACHE", str(design.parent))
    (design.parent / "boltz2_conf.ckpt").write_bytes(b"fixture checkpoint")
    if server:
        monkeypatch.setenv("HLD_BOLTZ_MSA_SERVER", "1")
    else:
        monkeypatch.delenv("HLD_BOLTZ_MSA_SERVER", raising=False)
        _msa(design, ">query\nGFD\n>hit\nAFD\n")

    def fake_boltz(args, cwd, **kwargs):
        assert ("--use_msa_server" in args) == server
        assert "--write_full_pae" in args
        entries = json.loads((cwd / "design.yaml").read_text())["sequences"]
        if server:
            assert all("msa" not in entry["protein"] for entry in entries)
        else:
            assert entries[0]["protein"]["msa"] == "empty"
            assert (cwd / entries[1]["protein"]["msa"]).read_text().startswith(">query")
        root = cwd / "boltz_results_design"
        processed = root / "processed"
        (processed / "records").mkdir(parents=True)
        # A backend may return a different chain order from the input.
        chains = [
            {"chain_name": "B", "num_residues": 3, "msa_id": "design_1"},
            {"chain_name": "A", "num_residues": 3, "msa_id": -1},
        ]
        (processed / "records" / "design.json").write_text(json.dumps({"chains": chains}))
        (processed / "msa").mkdir()
        msa_file = processed / "msa" / "design_1.npz"
        np.savez(msa_file, sequences=np.zeros(depth))
        pred = root / "predictions" / "design"
        pred.mkdir(parents=True)
        (pred / "design_model_0.cif").write_text(design.read_text())
        (pred / "confidence_design_model_0.json").write_text('{"iptm": 0.81}')
        pae_file = pred / "pae_design_model_0.npz"
        np.savez(pae_file, pae=np.zeros((6, 6)))
        if damaged_member == "sequences":
            msa_file.write_bytes(b"")
        elif damaged_member == "pae":
            pae_file.write_bytes(pae_file.read_bytes()[:-12])

    def score_interface(design_in, prediction, sequences, chain_mapping, binder, targets, pae, tokens, iptm):
        assert design_in == design and prediction.is_file()
        assert tokens == ["B"] * 3 + ["A"] * 3
        assert binder == "A" and targets == ("B",) and pae.shape == (6, 6)
        return {"iptm": iptm}

    monkeypatch.setattr(boltz.subprocess, "run", fake_boltz)
    monkeypatch.setattr(binder_refold_metrics, "score_interface", score_interface)
    result = boltz.run_binder_refold(
        boltz.METHOD,
        design,
        design.parent / "result",
        binder_chain="A",
        target_chains=("B",),
        run_dir=design.parent,
    )
    if damaged_member:
        assert result["status"] == "untested"
        assert result["blocker"] == f"invalid_prediction_archive_{damaged_member}"
        assert "metrics" not in result
    elif depth == 1:
        assert result["status"] == "untested"
        assert result["blocker"] == "target_msa_has_no_homolog_in_prediction"
    else:
        assert result["status"] == "scored"
        assert result["metrics"]["iptm"] == 0.81
        assert result["target_msa_depth"] == {"B": 2}
        assert all(not Path(path).is_absolute() for path in result["artifacts"].values())
