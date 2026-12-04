"""Visual picks stay bound to a reviewed CIF, its chain, and explicit opt-in."""

import gzip
import hashlib
import json
from dataclasses import replace
from pathlib import Path

import pytest

from rfproteina.disease import cli
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import HotspotPreview, ViewerSelectionError, read_cif, validate_choices
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import BrowserSession, OptionPanel

_REFERENCE = Path(__file__).parent / "fixtures" / "hotspot_preview" / "1YCR.cif.gz"
_TARGET = StructureOption("protein", "P04637", "1YCR", "B", "Human p53", False, "rcsb")
_SELECTOR = structure_selector(_TARGET)


@pytest.fixture
def downloaded(tmp_path, monkeypatch):
    path = tmp_path / "protein_1YCR_B.cif"
    path.write_bytes(gzip.decompress(_REFERENCE.read_bytes()))

    def lookup(entry, *, inspect_text, selected_chains=(), reference_pmids=(), deposited_primary=None):
        assert entry == "1YCR" and inspect_text
        return sources.PublicationLookup(problems=("Literature lookup timed out",))

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    return path


def _viewer(path):
    preview = HotspotPreview([_TARGET], [path], "protein")
    payload = preview.viewer_payload(_SELECTOR)
    assert payload is not None
    return preview, payload


def _picked_ca(payload):
    # In the reviewed fixture, author residue 19 is label residue 5 on B.
    # Find its actual displayed CIF row, then post its view-bound serial.
    table = read_cif(payload["cif"]).block["atom_site"]
    fields = ("label_asym_id", "auth_seq_id", "label_seq_id", "label_atom_id", "label_comp_id")
    rows = zip(*(table[field].as_array(str) for field in fields), strict=True)
    serial, label_number, atom, residue = next(
        (idx, int(number), name, component)
        for idx, (chain, author, number, name, component) in enumerate(rows)
        if chain == "B" and author == "19" and name == "CA"
    )
    assert label_number == 5
    position = [float(table[key].as_array(str)[serial]) for key in ("Cartn_x", "Cartn_y", "Cartn_z")]
    assert [serial, label_number, atom, residue, *position, "B"] in payload["atoms"]
    return f"{payload['view_id']}|{serial}"


def test_visual_pick_is_exact_and_applied_only_to_the_selected_chain(downloaded):
    preview, payload = _viewer(downloaded)
    assert payload["cif"].encode() == downloaded.read_bytes()
    assert payload["sha256"] == hashlib.sha256(downloaded.read_bytes()).hexdigest()
    table = read_cif(payload["cif"]).block["atom_site"]
    chains = table["label_asym_id"].as_array(str)
    assert {chains[serial] for serial, *_ in payload["atoms"]} == {"B"}

    choices = preview.apply_viewer_choices({_SELECTOR: _picked_ca(payload)})
    cards = preview.snapshot()
    patch, evidence = validate_choices(_TARGET, downloaded, cards[_SELECTOR], choices[_SELECTOR])
    assert patch.chain == "B"
    assert patch.residues == ((5, ("CA",)),)
    assert evidence[0].source == "Picked in 3D viewer"

    cli._write_jobs(
        [downloaded], [_TARGET], downloaded.parent, binder_kind="protein", hotspot_choices=choices, cards=cards,
    )
    job = json.loads(downloaded.with_suffix(".job.json").read_text(encoding="utf-8"))
    assert job["generation_started"] is False
    assert job["hotspot_selection"]["choices"][0]["positions"] == [
        {"label_seq_id": 5, "label_atom_ids": ["CA"]},
    ]
    assert job["hotspot_selection"]["choices"][0]["source"] == "Picked in 3D viewer"


def test_viewer_refuses_atoms_outside_the_verified_choice_set(downloaded):
    preview, payload = _viewer(downloaded)
    table = read_cif(payload["cif"]).block["atom_site"]
    # Even a valid serial for the other chain cannot be used with this view ID.
    foreign = next(index for index, chain in enumerate(table["label_asym_id"].as_array(str)) if chain == "A")
    with pytest.raises(ViewerSelectionError) as refusal:
        preview.apply_viewer_choices({_SELECTOR: f"{payload['view_id']}|{foreign}"})
    assert refusal.value.selector == _SELECTOR
    assert not any(evidence.choice_id for evidence in preview.snapshot()[_SELECTOR].evidence)


def test_one_input_file_can_have_two_distinct_view_capabilities(downloaded):
    other = replace(_TARGET, chain="A")
    other_key = structure_selector(other)
    preview = HotspotPreview([_TARGET, other], [downloaded, downloaded], "protein")
    first = preview.viewer_payload(_SELECTOR)
    second = preview.viewer_payload(other_key)
    assert first["sha256"] == second["sha256"]
    assert first["view_id"] != second["view_id"]
    assert preview.viewer_payload(_SELECTOR)["view_id"] == first["view_id"]
    a_serial = second["atoms"][0][0]
    with pytest.raises(ViewerSelectionError):
        preview.apply_viewer_choices({other_key: f"{first['view_id']}|{a_serial}"})


@pytest.mark.parametrize("rows", ["", "-1", "01", "0,0", " 0", "0,", "0|1", "9" * 100])
def test_viewer_rejects_malformed_serial_lists_without_publishing_evidence(downloaded, rows):
    preview, payload = _viewer(downloaded)
    with pytest.raises(ViewerSelectionError):
        preview.apply_viewer_choices({_SELECTOR: f"{payload['view_id']}|{rows}"})
    assert not preview.snapshot()[_SELECTOR].evidence


def test_confirm_inference_accepts_an_area_as_one_exact_selection(downloaded, monkeypatch):
    preview, payload = _viewer(downloaded)
    ca = {number: serial for serial, number, atom, *_ in payload["atoms"] if atom == "CA"}
    # An area draft posts explicit atoms, never a radius that the job would
    # reinterpret. Store one picker choice with both atoms in label numbering.
    monkeypatch.setattr(HotspotPreview, "start", HotspotPreview.run)

    def exchange(page):
        assert '<option value="area">Area</option>' in page
        assert 'data-picker-radius' in page and 'data-picker-undo' in page
        assert 'data-picker-preview' in page and 'data-picker-focus' in page
        return {
            "accept": ["yes"], f"hotspot_pick_use_{_SELECTOR}": ["yes"],
            f"hotspot_pick_{_SELECTOR}": [f"{payload['view_id']}|{ca[5]},{ca[6]}"],
        }

    accepted, _, _, _, choices, _ = OptionPanel(exchange).confirm_inference(1, preview=preview)
    assert accepted and len(choices[_SELECTOR]) == 1
    patch, _ = validate_choices(_TARGET, downloaded, preview.snapshot()[_SELECTOR], choices[_SELECTOR])
    assert patch.residues == ((5, ("CA",)), (6, ("CA",)))


def test_viewer_requires_the_same_file_as_the_displayed_snapshot(downloaded):
    preview, payload = _viewer(downloaded)
    selected = _picked_ca(payload)
    downloaded.write_bytes(downloaded.read_bytes() + b"\n# edited after viewing\n")
    with pytest.raises(ValueError, match="changed"):
        preview.apply_viewer_choices({_SELECTOR: selected})
    assert not any(evidence.choice_id for evidence in preview.snapshot()[_SELECTOR].evidence)
    assert not list(downloaded.parent.glob("*.job.json"))


def test_viewer_shows_an_unreviewed_revision_without_enabling_picks(downloaded):
    cif = read_cif(downloaded.read_text(encoding="utf-8"))
    table = cif.block["atom_site"]
    xs = list(table["Cartn_x"].as_array(str))
    xs[0] = str(float(xs[0]) + 0.25)
    table["Cartn_x"] = xs
    downloaded.write_text(cif.serialize(), encoding="utf-8")

    preview, payload = _viewer(downloaded)
    assert payload["cif"].encode() == downloaded.read_bytes()
    assert not payload["atoms"]
    assert payload["view_id"] is None
    assert payload["notice"]
    with pytest.raises(ValueError):
        preview.apply_viewer_choices({_SELECTOR: f"{payload['sha256']}|0"})


def test_visual_job_reads_verified_snapshot_even_if_download_is_edited(downloaded):
    from rfproteina.disease.dispatch import GenerationRequest, execute_generation
    from rfproteina.inference_utils.condition_spec import load_spec_file

    preview, payload = _viewer(downloaded)
    choices = preview.apply_viewer_choices({_SELECTOR: _picked_ca(payload)})
    cli._write_jobs(
        [downloaded], [_TARGET], downloaded.parent, binder_kind="protein",
        hotspot_choices=choices, cards=preview.snapshot(),
    )
    spec_path = downloaded.with_suffix(".yaml")
    spec = load_spec_file(spec_path)["binder"]
    sealed = downloaded.parent / spec["input"]
    assert sealed != downloaded
    receipt = json.loads(downloaded.with_suffix(".job.json").read_text(encoding="utf-8"))
    assert Path(receipt["hotspot_selection"]["generation_input_cif"]).name == sealed.name
    downloaded.write_bytes(downloaded.read_bytes() + b"\n# edit after preparation\n")
    assert hashlib.sha256(sealed.read_bytes()).hexdigest() == payload["sha256"]
    sealed.write_bytes(b"data_changed\n")
    request = GenerationRequest("local", [], spec_path, "unused", "unused", ((sealed, sealed.name),))
    with pytest.raises(ValueError, match="verified hotspot input.*changed"):
        execute_generation(
            [request], runner=lambda argv: pytest.fail("generation must not start"),
            transfer=lambda *args: pytest.fail("input must not be transferred"),
        )


def test_preparation_never_overwrites_a_mismatched_snapshot(downloaded):
    preview, payload = _viewer(downloaded)
    choices = preview.apply_viewer_choices({_SELECTOR: _picked_ca(payload)})
    occupied = downloaded.parent / f"hotspot-input-{payload['sha256']}.cif"
    occupied.write_bytes(b"data_existing\n")
    with pytest.raises(ValueError, match="different bytes"):
        cli._write_jobs(
            [downloaded], [_TARGET], downloaded.parent, binder_kind="protein",
            hotspot_choices=choices, cards=preview.snapshot(),
        )
    assert occupied.read_bytes() == b"data_existing\n"
    assert not list(downloaded.parent.glob("*.job.json"))
    assert not list(downloaded.parent.glob("*.yaml"))


def test_no_view_response_can_leak_into_a_later_confirmation(downloaded, monkeypatch):
    preview, payload = _viewer(downloaded)
    browser = BrowserSession()
    browser.set_hotspot_preview(preview, "test")
    assert browser.hotspot_structure(f"test/{_SELECTOR}") == payload
    assert browser.hotspot_structure(f"unknown/{_SELECTOR}") is None

    def complete_after_close(*args, **kwargs):
        browser.set_hotspot_preview(None)
        return payload

    monkeypatch.setattr(preview, "viewer_payload", complete_after_close)
    assert browser.hotspot_structure(f"test/{_SELECTOR}") is None


def test_stale_picker_submission_returns_to_confirmation_and_keeps_other_picks(downloaded, monkeypatch):
    other = replace(_TARGET, chain="A", accession="Q00987")
    other_key = structure_selector(other)
    other_file = downloaded.with_name("protein_1YCR_A.cif")
    other_file.write_bytes(downloaded.read_bytes())
    preview = HotspotPreview([_TARGET, other], [downloaded, other_file], "protein")
    good = _picked_ca(preview.viewer_payload(_SELECTOR))
    viewed = preview.viewer_payload(other_key)
    bad = f"{viewed['view_id']}|{viewed['atoms'][0][0]}"
    other_file.write_bytes(other_file.read_bytes() + b"\n# stale image\n")
    monkeypatch.setattr(HotspotPreview, "start", HotspotPreview.run)
    pages = []

    def exchange(page):
        pages.append(page)
        fields = {
            "accept": ["yes"], "generate_with": ["original"], "local_workers": ["custom"],
            "local_workers_custom": ["7"], f"hotspot_pick_use_{_SELECTOR}": ["yes"],
            f"hotspot_pick_{_SELECTOR}": [good],
        }
        if len(pages) == 1:
            return {**fields, f"hotspot_pick_use_{other_key}": ["yes"], f"hotspot_pick_{other_key}": [bad]}
        assert "No jobs were written" in page and "input file changed" in page
        assert good in page and bad not in page
        assert 'name="generate_with" value="original" checked' in page
        assert 'name="local_workers_custom" min="1" step="1" value="7"' in page
        assert not any(e.source == "Picked in 3D viewer" for card in preview.snapshot().values() for e in card.evidence)
        assert not list(downloaded.parent.glob("*.job.json"))
        return {**fields, "hotspot_none": [other_key]}

    accepted, _, model, workers, choices, without = OptionPanel(exchange).confirm_inference(
        2, preview=preview, modified="checkpoint.pt",
    )
    assert len(pages) == 2 and accepted and model == "original" and workers.local == 7
    assert set(choices) == {_SELECTOR} and without == {other_key}


@pytest.mark.parametrize("use", [False, True])
def test_confirm_inference_submits_only_opted_in_viewer_picks(downloaded, monkeypatch, use):
    preview, payload = _viewer(downloaded)
    selected = _picked_ca(payload)
    monkeypatch.setattr(HotspotPreview, "start", HotspotPreview.run)

    def exchange(page):
        assert "Confirm inference" in page and "Hotspots" in page
        fields = {"accept": ["yes"], f"hotspot_pick_{_SELECTOR}": [selected]}
        if use:
            fields[f"hotspot_pick_use_{_SELECTOR}"] = ["yes"]
        return fields

    accepted, _, _, _, choices, without = OptionPanel(exchange).confirm_inference(1, preview=preview)
    assert accepted and not without
    if use:
        assert set(choices) == {_SELECTOR}
        patch, _ = validate_choices(_TARGET, downloaded, preview.snapshot()[_SELECTOR], choices[_SELECTOR])
        assert patch.residues == ((5, ("CA",)),)
    else:
        assert choices == {}
