"""The landing-page and MCP controls put validated atoms in the real generation input."""

import gzip
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from rfproteina.disease import cli, mcp_api
from rfproteina.disease.design_spec import write_design_spec
from rfproteina.disease.hotspots import parse_hotspots, resolve_hotspots
from rfproteina.disease.jobs import check_hotspot_destination, write_job
from rfproteina.disease.ui import OptionForm, draft_from_fields, form_from_fields, render_options, to_argv
from tests.helpers.disease import asthma_catalog, load_mcp_server, structures_json, validated

_ROW = {
    "group": "protein",
    "accession": "P04637",
    "entry_id": "1YCR",
    "chain": "B",
    "title": "Human p53",
    "predicted": False,
    "source": "rcsb",
}
_HOTSPOTS = "3:C, 3:CA, 4:CA"
_STEM = "protein_1YCR_B"


@pytest.fixture
def reference_payload():
    fixture = Path(__file__).parent / "fixtures" / "hotspot_preview" / "1YCR.cif.gz"
    return gzip.decompress(fixture.read_bytes())


def test_hotspots_are_optional_and_round_trip_on_first_page():
    blank = render_options(OptionForm())
    assert 'name="hotspots" value=""' in blank
    assert "--hotspots" not in to_argv(form_from_fields({}))
    fields = {"hotspots": [_HOTSPOTS], "binder_kind": ["protein"]}
    for form in (form_from_fields(fields), draft_from_fields(fields)):
        assert f'name="hotspots" value="{_HOTSPOTS}"' in render_options(form)
        assert cli.build_parser().parse_args(to_argv(form)).hotspots == _HOTSPOTS
    with pytest.raises(ValueError, match="only to protein and peptide"):
        form_from_fields({**fields, "binder_kind": ["ligand"]})


@pytest.mark.parametrize("value", ["A56", "0", "-1", "56,", "56:[CG,OH]", "56:OH') or sel('B"])
def test_hotspots_reject_invalid_entries(value):
    with pytest.raises(ValueError, match="comma-separated hotspot"):
        parse_hotspots(value, "protein")


def test_hotspot_request_accepts_residues_and_normalizes_duplicate_atoms():
    assert parse_hotspots(" ", "ligand") == ()
    assert parse_hotspots("56, 115:sd, 115:SD", "peptide") == ((56, None), (115, "SD"))


def test_residue_hotspots_use_only_observed_heavy_atoms_of_the_selected_chain(tmp_path, monkeypatch, reference_payload):
    import numpy as np

    from rfproteina.inference_utils import condition_spec

    parsed = SimpleNamespace(
        chain_id=np.array(["A", "A", "A", "A", "A", "B", "A"]),
        coord=np.array([[0.0, 0.0, 0.0]] * 7),
        element=np.array(["C", "C", "H", "O", "C", "O", "C"]),
        res_id=np.array([1, 1, 1, 1, 1, 1, 2]),
        res_name=np.array(["SER"] * 6 + ["GLY"]),
        atom_name=np.array(["CA", "CB", "HA", "OG", "C", "O", "CA"]),
    )
    parsed.coord[3] = np.nan
    monkeypatch.setattr(condition_spec, "load_condition_spec_inputs", lambda paths: parsed)
    source = tmp_path / "test.cif"
    source.write_bytes(reference_payload)
    patch = resolve_hotspots(source, "A", 1, 2, parse_hotspots("1, 2", "peptide"))
    assert patch.residues == ((1, ("CB",)), (2, ("CA",)))


def test_mcp_prepares_a_real_hotspot_spec_without_generation(tmp_path, monkeypatch, reference_payload):
    from rfproteina.conditions import C_HOT
    from rfproteina.inference_utils.condition_spec import build_annotated_atom_array_from_condition_spec, load_spec_file

    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    monkeypatch.setattr(cli, "fetch_structure_cif", lambda option: reference_payload)
    monkeypatch.setattr(cli, "execute_generation", lambda *args, **kwargs: pytest.fail("generation was not requested"))
    out = tmp_path / "plan"
    options = {
        "disease": "Asthma",
        "catalog": str(asthma_catalog(tmp_path)),
        "accept_only": True,
        "structures_json": str(structures_json(tmp_path, _ROW)),
        "pick": "1",
        "hotspots": _HOTSPOTS,
        "confirm_inference": True,
        "out_dir": str(out),
        "log_file": str(tmp_path / "hotspots.log"),
    }
    run_tool = next(tool for tool in load_mcp_server()._TOOLS if tool["name"] == "run")
    assert run_tool["inputSchema"]["properties"]["options"]["properties"]["hotspots"]["type"] == "string"
    assert mcp_api.list_options()["schema"]["properties"]["hotspots"]["type"] == "string"
    result = mcp_api.call_tool("run", {"options": options})
    assert result["exit_code"] == 0, result["messages"]
    validated("run", result)
    patch = {
        "condition": "C_HOT",
        "label_asym_id": "B",
        "residue_numbering": "label_seq_id",
        "residues": [
            {"label_seq_id": 3, "label_atom_ids": ["C", "CA"]},
            {"label_seq_id": 4, "label_atom_ids": ["CA"]},
        ],
    }
    assert result["hotspot_conditioning"] == {"entry_id": "1YCR", **patch}
    job = json.loads((out / f"{_STEM}.job.json").read_text(encoding="utf-8"))
    assert job["hotspot_conditioning"] == patch
    assert job["generation_started"] is False
    spec_path = out / f"{_STEM}.yaml"
    assert any(f"{_STEM}.yaml" in line and "rfd4-generate" in line for line in result["messages"])
    spec = load_spec_file(spec_path)["binder"]
    selection = job["hotspot_selection"]
    assert selection["mode"] == "manual"
    assert selection["input_sha256"] == hashlib.sha256(reference_payload).hexdigest()
    assert selection["generation_spec_sha256"] == hashlib.sha256(spec_path.read_bytes()).hexdigest()
    assert selection["generation_input_cif"] == spec["input"]
    assert spec["input"] != f"{_STEM}.cif"
    assert (out / spec["input"]).read_bytes() == reference_payload
    assert set(spec["conditions"]) == {"C_CRDGRP", "C_SEQ", "C_HOT"}
    built = build_annotated_atom_array_from_condition_spec(spec, spec_dir=out, validate=True)["atom_array"]
    hits = C_HOT.mask(built, default="generate")
    assert int(hits.sum()) == 3
    assert set(built.chain_id[hits]) == {"B"}
    assert set(zip(built.res_name[hits], built.atom_name[hits], strict=True)) == {
        ("GLU", "C"),
        ("GLU", "CA"),
        ("THR", "CA"),
    }


@pytest.mark.parametrize(
    ("value", "reason"),
    [("3:INVALID", "comma-separated"), ("3:XX", "missing or unresolved"), ("999:CA", "outside target chain")],
)
def test_an_invalid_hotspot_does_not_write_or_fall_back_to_an_unconditioned_job(tmp_path, reference_payload, value, reason):
    source = tmp_path / f"{_STEM}.cif"
    source.write_bytes(reference_payload)
    with pytest.raises(ValueError, match=reason):
        write_job(source, tmp_path, chain="B", hotspots=parse_hotspots(value, "protein"))
    assert list(tmp_path.iterdir()) == [source]


def _changed_reference(payload, change):
    from rfproteina.disease.hotspot_preview import read_cif

    cif = read_cif(payload.decode("utf-8"))
    if change == "entry":
        cif.block["entry"]["id"] = "9ZZZ"
    else:
        atoms = cif.block["atom_site"]
        xs = list(atoms["Cartn_x"].as_array(str))
        xs[-1] = str(float(xs[-1]) + 1)
        atoms["Cartn_x"] = xs
    return cif.serialize().encode("utf-8")


@pytest.mark.parametrize("change", ["entry", "coordinates"])
def test_manual_writers_verify_the_file_even_if_its_name_matches(tmp_path, reference_payload, change):
    source = tmp_path / f"{_STEM}.cif"
    source.write_bytes(_changed_reference(reference_payload, change))
    request = parse_hotspots(_HOTSPOTS, "protein")
    with pytest.raises(ValueError, match="reviewed human 1YCR"):
        resolve_hotspots(source, "B", 3, 4, request)
    with pytest.raises(ValueError, match="reviewed human 1YCR"):
        write_design_spec(source, tmp_path, chain="B", binder_kind="protein", hotspots=request)
    with pytest.raises(ValueError, match="reviewed human 1YCR"):
        write_job(source, tmp_path, chain="B", hotspots=request)
    assert list(tmp_path.iterdir()) == [source]

    # The same parseable input still supports an ordinary job with no site selected.
    job = write_job(source, tmp_path, chain="B")
    assert not job.get("hotspot_conditioning")
    assert not list(tmp_path.glob("hotspot-input-*.cif"))
    assert "C_HOT:" not in source.with_suffix(".yaml").read_text(encoding="utf-8")


def test_mcp_and_cli_refuse_manual_coordinates_from_a_modified_reference(tmp_path, monkeypatch, reference_payload, capsys):
    modified = _changed_reference(reference_payload, "coordinates")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    monkeypatch.setattr(cli, "fetch_structure_cif", lambda option: modified)
    monkeypatch.setattr(cli, "execute_generation", lambda *args, **kwargs: pytest.fail("invalid job started"))
    options = {
        "disease": "Asthma", "catalog": str(asthma_catalog(tmp_path)), "accept_only": True,
        "structures_json": str(structures_json(tmp_path, _ROW)), "pick": "1", "hotspots": _HOTSPOTS,
        "confirm_inference": True, "log_file": str(tmp_path / "test.log"),
    }
    out = tmp_path / "cli"
    assert cli.main(mcp_api.argv_from_options({**options, "out_dir": str(out)})) == 2
    assert "reviewed human 1YCR" in capsys.readouterr().err
    result = mcp_api.call_tool("run", {"options": {**options, "out_dir": str(tmp_path / "mcp")}})
    assert result["exit_code"] == 2
    assert any("reviewed human 1YCR" in line for line in result["messages"])
    assert not list(tmp_path.rglob("*.yaml"))
    assert not list(tmp_path.rglob("*.job.json"))
    assert not list(tmp_path.rglob("hotspot-input-*.cif"))


@pytest.mark.parametrize("overrides", [{"entry_id": "9ZZZ"}, {"predicted": True}, {"source": "unknown"}])
def test_manual_job_checks_selected_archive_identity(tmp_path, reference_payload, overrides):
    from rfproteina.disease.structures import StructureOption

    option = StructureOption(**{**_ROW, **overrides})
    source = tmp_path / f"protein_{option.entry_id}_B.cif"
    source.write_bytes(reference_payload)
    with pytest.raises(ValueError, match="1YCR"):
        cli._write_jobs([source], [option], tmp_path, binder_kind="protein", hotspots=parse_hotspots(_HOTSPOTS, "protein"))
    assert list(tmp_path.iterdir()) == [source]


def test_manual_job_accepts_verified_reference_bytes_under_an_upload_name(tmp_path, reference_payload):
    from rfproteina.disease.structures import StructureOption

    option = StructureOption(**{**_ROW, "entry_id": "custom", "source": "upload"})
    source = tmp_path / "protein_custom_B.cif"
    source.write_bytes(reference_payload)
    ready = cli._write_jobs(
        [source], [option], tmp_path, binder_kind="peptide", hotspots=parse_hotspots(_HOTSPOTS, "peptide"),
    )
    assert ready == [option]
    receipt = json.loads(source.with_suffix(".job.json").read_bytes())
    assert receipt["hotspot_selection"]["mode"] == "manual"
    assert receipt["hotspot_conditioning"]["label_asym_id"] == "B"
    assert (tmp_path / receipt["hotspot_selection"]["generation_input_cif"]).read_bytes() == reference_payload


def test_a_hotspot_request_cannot_apply_one_input_numbering_to_multiple_targets(tmp_path, capsys):
    result = cli.main(
        [
            "--disease",
            "Asthma",
            "--catalog",
            str(asthma_catalog(tmp_path)),
            "--accept-only",
            "--structures-json",
            str(structures_json(tmp_path, _ROW, {**_ROW, "entry_id": "5O46"})),
            "--all",
            "--hotspots",
            _HOTSPOTS,
            "--confirm-inference",
            "--out-dir",
            str(tmp_path / "run"),
            "--log-file",
            str(tmp_path / "log"),
        ],
        fetch=lambda option: pytest.fail("the ambiguous request should not download either target"),
    )
    assert result == 2
    assert "Select exactly one structure" in capsys.readouterr().err


def test_hotspot_run_cannot_reuse_target_output(tmp_path):
    (tmp_path / _STEM).mkdir()
    spec = tmp_path / f"{_STEM}.yaml"
    spec.write_text("binder:\n  conditions:\n    C_HOT:\n", encoding="utf-8")
    for requested in (False, True):
        with pytest.raises(ValueError, match="fresh output directory"):
            check_hotspot_destination(tmp_path, _STEM, requested=requested)


def test_mcp_hotspots_are_not_a_refold_option():
    with pytest.raises(ValueError, match="only to the disease generation pipeline"):
        mcp_api.run_program({"options": {"refold": "disease_runs/example", "hotspots": _HOTSPOTS}})
