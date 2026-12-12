"""Verify model-specific inputs, chain identity, and confidence with isolated predictor output."""

import gzip
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest

from rfproteina.disease import binder_refold_adapters as adapters
from rfproteina.disease.binder_refold_metrics import chain_sequences, read_prediction_array, score_interface


def complex_cif(target="X", binder="Y", offset=0):
    header = [
        "data_complex",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
    ]
    points = [
        (target, 1, "ALA", 0, 0),
        (target, 2, "CYS", 4, 0),
        (target, 3, "ASP", 0, 4),
        (binder, 1, "GLY", offset, 8),
        (binder, 2, "GLY", 5 + offset, 8),
    ]
    return "\n".join([*header, *(f"ATOM CA {name} {c} {n} {x} {y} 0" for c, n, name, x, y in points), "#", ""])


def test_compressed_structure_and_multichain_pose(tmp_path):
    design = tmp_path / "design.cif.gz"
    design.write_bytes(gzip.compress(complex_cif().encode()))
    prediction = tmp_path / "prediction.cif"
    prediction.write_text(complex_cif("A", "B", offset=3))
    seqs = chain_sequences(design)
    assert seqs == {"X": "ACD", "Y": "GG"}
    errors = np.ones((5, 5))
    errors[:3, 3:] = 2
    m = score_interface(design, prediction, seqs, {"X": "A", "Y": "B"}, "Y", ("X",), errors, list("XXXYY"), 0.81)
    assert m["target_aligned_binder_ca_rmsd"] == pytest.approx(3)
    assert m["target_ca_rmsd"] == pytest.approx(0, abs=1e-10)
    assert m["ipsae_min"] == pytest.approx(0.2)
    assert m["ipsae_binder_to_target"] == pytest.approx(0.5)
    with pytest.raises(ValueError, match="identity"):
        score_interface(design, prediction, seqs, {"Y": "A", "X": "B"}, "Y", ("X",), errors, list("XXXYY"), 0.81)
    with pytest.raises(ValueError, match="tokens"):
        score_interface(design, prediction, seqs, {"X": "A", "Y": "B"}, "Y", ("X",), errors, list("XXYYY"), 0.81)


def test_native_boltz_placeholder_requires_matching_residue_declarations(tmp_path):
    polymer = (
        "loop_\n_entity_poly.entity_id\n_entity_poly.type\n_entity_poly.pdbx_seq_one_letter_code_can\n"
        "_entity_poly.pdbx_seq_one_letter_code\n1 polypeptide(L) XXX (ALA)(CYS)(ASP)\n"
        "2 polypeptide(L) XX (GLY)(GLY)\n#\n"
        "loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n"
        "1 1 ALA\n1 2 CYS\n1 3 ASP\n2 1 GLY\n2 2 GLY\n#\n"
    )
    structure = complex_cif().replace("loop_\n", polymer + "loop_\n", 1).replace(
        "_atom_site.label_seq_id", "_atom_site.label_entity_id\n_atom_site.label_seq_id"
    )
    structure = structure.replace(" X ", " X 1 ").replace(" Y ", " Y 2 ")
    path = tmp_path / "boltz.cif"
    path.write_text(structure)
    assert chain_sequences(path) == {"X": "ACD", "Y": "GG"}
    for original, changed in [("1 2 CYS", "1 2 GLN"), ("(ASP)", "(GLN)"), (" XXX ", " QXX ")]:
        path.write_text(structure.replace(original, changed))
        with pytest.raises(ValueError, match="differs_from_declared"):
            chain_sequences(path)


def test_sparse_residue_labels_are_rejected_without_expanding_the_gap(tmp_path):
    path = tmp_path / "invalid.cif"
    path.write_text(complex_cif().replace("ASP X 3 ", f"ASP X {2**70} "))
    with pytest.raises(ValueError, match="incomplete_c_alpha_coverage"):
        chain_sequences(path)


def test_prediction_archive_requires_an_array_member(tmp_path):
    path = tmp_path / "msa.npz"
    with ZipFile(path, "w") as archive:
        archive.writestr("sequences.npy", b"unreadable sequence records")
    with pytest.raises(ValueError, match="invalid_prediction_archive_sequences"):
        read_prediction_array(path, "sequences")


@pytest.mark.parametrize(("method", "truncated"), [("esmfold2", False), ("opendde", False), ("esmfold2", True)])
def test_real_adapter_request_and_output_contract(tmp_path, monkeypatch, method, truncated):
    design = tmp_path / "design.cif"
    design.write_text(complex_cif())
    (tmp_path / "config.json").write_text("{}")
    (tmp_path / "model.safetensors").write_bytes(b"test")
    checkpoint = tmp_path / "checkpoint.pt"
    checkpoint.write_bytes(b"test")
    monkeypatch.setattr(
        adapters, "_runtime", lambda _: (Path("stub"), tmp_path if method == "esmfold2" else checkpoint)
    )
    msa = tmp_path / "msa" / (hashlib.sha256(b"ACD").hexdigest() + ".a3m")
    msa.parent.mkdir()
    if method == "opendde":
        assert adapters.missing_msa(tmp_path, design, "Y", ("X",))
    msa.write_text(">query\nACD\n>hit\nACE\n")

    def produce(command, directory, env):
        submitted = json.loads((directory / "request.json").read_text())
        if method == "esmfold2":
            assert submitted["chains"] == {"A": "ACD", "B": "GG"}
            assert env["HF_HUB_OFFLINE"] == "1"
            (directory / "prediction.cif").write_text(complex_cif("A", "B"))
            (directory / "confidence.json").write_text('{"iptm":0.91}')
            archive = directory / "confidence.npz"
            np.savez(archive, pae=np.ones((1, 5, 5)))
            if truncated:
                archive.write_bytes(archive.read_bytes()[:-12])
        else:
            assert command[command.index("--use_msa") + 1] == "true"
            assert [e["proteinChain"]["id"] for e in submitted[0]["sequences"]] == [["A"], ["B"]]
            assert (directory / "msa_A.a3m").read_bytes() == msa.read_bytes()
            assert (directory / "msa_B.a3m").read_text() == ">query\nGG\n"
            base = directory / "output/design/seed_0/predictions"
            base.mkdir(parents=True)
            (base / "design_sample_0.cif").write_text(complex_cif("A", "B"))
            (base / "design_summary_confidence_sample_0.json").write_text('{"iptm":0.91}')
            (base / "design_full_data_sample_0.json").write_text(
                json.dumps({"token_pair_pae": np.ones((5, 5)).tolist(), "token_asym_id": [0, 0, 0, 1, 1]})
            )
        (directory / "predictor.log").touch()

    monkeypatch.setattr(adapters, "_launch", produce)
    out = tmp_path / "refold"
    row = adapters.run_binder_refold(method, design, out, binder_chain="Y", target_chains=("X",), run_dir=tmp_path)
    if truncated:
        assert row["status"] == "untested"
        assert row["blocker"] == "invalid_prediction_archive_pae"
        assert "metrics" not in row
        return
    assert row["status"] == "scored", row
    assert row["method"] == method and row["metrics"]["iptm"] == 0.91
    assert row["chain_mapping"] == {"X": "A", "Y": "B"}
    assert all((out / path).is_file() for path in row["artifacts"].values())
