"""Verify that public hotspot jobs preserve their evidence from selection through launch."""

import gzip
import hashlib
import json
from dataclasses import replace
from pathlib import Path

import pytest

from rfproteina.disease import cli
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.dispatch import execute_generation, generation_requests
from rfproteina.disease.hotspot_input import read_cif, reviewed_reference
from rfproteina.disease.hotspot_preview import HotspotPreview
from rfproteina.disease.hotspots import HotspotPatch
from rfproteina.disease.jobs import prepare_job
from rfproteina.disease.shards import shard_for_hosts
from rfproteina.disease.structures import StructureOption, structure_selector

_FIXTURES = Path(__file__).parent / "fixtures" / "hotspot_preview"
_TARGET = StructureOption("protein", "P00760", "4Y0Y", "A", "Trypsin", False, "rcsb")


@pytest.mark.parametrize("source", ["rcsb", "upload", "unverified"])
def test_other_reviewed_complex_cannot_supply_manual_hotspots(tmp_path, source):
    option = StructureOption("protein", "P0CG47", "2C7M", "B", "Ubiquitin", False, source)
    path = tmp_path / "protein_2C7M_B.cif"
    path.write_bytes(gzip.decompress((_FIXTURES / "penengo" / "2C7M.cif.gz").read_bytes()))
    assert reviewed_reference(read_cif(path.read_text())) == sources.REVIEWED_ENTRIES["2C7M"]
    # The atom is present and studied. Only the evidence route can authorize it.
    with pytest.raises(ValueError, match="1YCR"):
        cli._write_jobs([path], [option], tmp_path, binder_kind="protein", hotspots=((44, "CD1"),))
    with pytest.raises(ValueError, match="1YCR"):
        prepare_job(path, tmp_path, chain="B", hotspots=((44, "CD1"),))
    assert list(tmp_path.iterdir()) == [path]


@pytest.fixture(scope="module")
def deposited_choices(tmp_path_factory):
    directory = tmp_path_factory.mktemp("observed-interface")
    path = directory / "protein_4Y0Y_A.cif"
    raw = gzip.decompress((_FIXTURES / "reference_interfaces" / "4Y0Y.cif.gz").read_bytes())
    path.write_bytes(raw)
    pmid = "29449928"
    citation = sources.Citation("Trypsin–BPTI structural study", f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/")
    paper = sources.Publication(pmid, citation, reference_locator="Results, wild-type trypsin-BPTI water network, "
                                "Figure S14 and Table S4")
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(sources, "lookup_publications", lambda *a, **kw: sources.PublicationLookup(publications=(paper,)))
        preview = HotspotPreview([_TARGET], [path], "protein")
        preview.run()
        selector = structure_selector(_TARGET)
        full_site = preview.snapshot()[selector].recommendation["choice_id"]
        assert full_site
        view = preview.viewer_payload(selector)
        serial = next(row[0] for row in view["atoms"] if (row[1], row[2]) == (171, "OD2"))
        picked = preview.apply_viewer_choices({selector: f"{view['view_id']}|{serial}"})[selector][0]
        yield raw, preview.snapshot(), {"study": full_site, "subset": picked}


def _write(tmp_path, deposited_choices, mode):
    raw, cards, choices = deposited_choices
    path = tmp_path / "protein_4Y0Y_A.cif"
    path.write_bytes(raw)
    selector = structure_selector(_TARGET)
    assert cli._write_jobs([path], [_TARGET], tmp_path, binder_kind="protein", cards=cards,
                           hotspot_choices={selector: (choices[mode],)}) == [_TARGET]
    return path, json.loads(path.with_suffix(".job.json").read_text())


@pytest.mark.parametrize("overrides", [{"source": "unverified"}, {"predicted": True}])
def test_source_mismatch_cannot_reuse_a_genuine_evidence_choice(tmp_path, deposited_choices, overrides):
    raw, cards, choices = deposited_choices
    path = tmp_path / "protein_4Y0Y_A.cif"
    path.write_bytes(raw)
    target = replace(_TARGET, **overrides)
    selector = structure_selector(target)
    assert selector == structure_selector(_TARGET)
    with pytest.raises(ValueError):
        cli._write_jobs([path], [target], tmp_path, binder_kind="protein", cards=cards,
                        hotspot_choices={selector: (choices["study"],)})
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize("mode", ["study", "subset"])
def test_approved_evidence_reaches_dispatch_with_its_exact_atoms(tmp_path, deposited_choices, mode):
    path, job = _write(tmp_path, deposited_choices, mode)
    (choice,) = job["hotspot_selection"]["choices"]
    expected = {(171, "OD2"), (205, "O")} if mode == "study" else {(171, "OD2")}
    assert {(row["label_seq_id"], row["label_atom_id"]) for row in choice["reference_interface"]["positions"]} == expected
    assert {(row["label_seq_id"], atom) for row in job["hotspot_conditioning"]["residues"]
            for atom in row["label_atom_ids"]} == expected
    (request,) = generation_requests(shard_for_hosts([_TARGET], ["local"]), str(tmp_path))
    assert request.local_input == path.with_suffix(".yaml")
    assert request.hotspot_spec_sha256 == hashlib.sha256(request.local_input.read_bytes()).hexdigest()
    assert request.companions[0][0].read_bytes() == path.read_bytes()
    argv = []

    def runner(command):
        argv.append(command)
        return 0

    result, = execute_generation(
        [request], runner=runner, transfer=lambda *args: pytest.fail("unexpected local transfer"),
        before_start=cli._mark_generation_started,
    )
    assert result.returncode == 0 and len(argv) == 1
    assert f"inputs={request.local_input}" in argv[0]
    assert json.loads(path.with_suffix(".job.json").read_text())["generation_started"]


@pytest.mark.parametrize("defect", ["unapproved_atom", "invalid_observation"])
def test_preparation_rechecks_the_submitted_patch_and_contact_record(tmp_path, deposited_choices, defect):
    path, job = _write(tmp_path, deposited_choices, "subset")
    selection = job["hotspot_selection"]
    patch = HotspotPatch("A", ((171, ("OD2",)),))
    if defect == "unapproved_atom":
        patch = HotspotPatch("A", ((171, ("CA",)),))
    else:
        (row,) = selection["choices"][0]["reference_interface"]["positions"]
        row["observed_contact"]["partner"]["auth_asym_id"] = "wrong"
    destination = tmp_path / "second-job"
    with pytest.raises(ValueError):
        prepare_job(path, destination, binder_kind="protein", target_id=_TARGET.accession, chain="A",
                    hotspot_patch=patch, selection=selection)
    assert not list(destination.glob("*.job.json")) and not list(destination.glob("*.yaml"))


@pytest.mark.parametrize("defect", ["unapproved_atom", "invalid_observation"])
def test_dispatch_rechecks_the_saved_contact_record(tmp_path, deposited_choices, defect):
    path, job = _write(tmp_path, deposited_choices, "subset")
    choice, = job["hotspot_selection"]["choices"]
    if defect == "unapproved_atom":
        choice["positions"][0]["label_atom_ids"] = ["CA"]
    else:
        (row,) = choice["reference_interface"]["positions"]
        row["observed_contact"]["partner"]["auth_asym_id"] = "wrong"
    path.with_suffix(".job.json").write_text(json.dumps(job), encoding="utf-8")
    with pytest.raises(ValueError):
        generation_requests(shard_for_hosts([_TARGET], ["local"]), str(tmp_path))
    assert not json.loads(path.with_suffix(".job.json").read_text())["generation_started"]


def test_citation_change_during_transfer_cannot_reach_the_runner(tmp_path, deposited_choices):
    path, job = _write(tmp_path, deposited_choices, "subset")
    requests = generation_requests(shard_for_hosts([_TARGET], ["worker"]), str(tmp_path), remote_dir="runs")
    request, = requests
    assert request.hotspot_receipt_sha256
    receipt_path = path.with_suffix(".job.json")
    transferred = []

    def transfer(host, local, remote):
        transferred.append(local)
        if local == request.companions[0][0]:
            citation = job["hotspot_selection"]["choices"][0]["citation"]
            citation["title"] += " (edited after planning)"
            receipt_path.write_text(json.dumps(job), encoding="utf-8")

    with pytest.raises(ValueError, match="receipt.*changed after planning"):
        execute_generation(requests, transfer=transfer, runner=lambda argv: pytest.fail("unexpected launch"),
                           before_start=cli._mark_generation_started)
    assert transferred == [request.local_input, request.companions[0][0]]
    assert not json.loads(receipt_path.read_text())["generation_started"]
