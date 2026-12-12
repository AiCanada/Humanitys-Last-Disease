"""Visual picks stay bound to a reviewed CIF, its chain, and explicit opt-in."""

import gzip
import hashlib
import json
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import pytest

from rfproteina.disease import cli, hotspot_preview
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import HotspotPreview, ViewerSelectionError, read_cif, validate_choices
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import BrowserSession, OptionPanel, WorkerChoice
from tests.helpers.disease import asthma_catalog, structures_json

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


def test_picker_and_view_only_share_ribbon_coordinates_without_changing_the_manifest(downloaded):
    preview, picker = _viewer(downloaded)
    view = preview.viewer_payload(_SELECTOR, allow_picks=False)
    assert view["view_id"] is None and view["atoms"] == []
    assert picker["cif"] == view["cif"] == downloaded.read_bytes().decode()
    assert picker["secondary_structure"] == view["secondary_structure"]
    assert picker["secondary_residues"] == view["secondary_residues"]
    assert {row[2] for row in picker["secondary_residues"]} == {"A", "B"}
    assert {row[2] for row in picker["secondary_structure"]} >= {"H", "C"}
    assert {row[-1] for row in picker["atoms"]} == {"B"}


def test_ribbon_cache_shares_identical_files_but_rechecks_changed_bytes(tmp_path, monkeypatch):
    other = replace(_TARGET, chain="A")
    paths = [tmp_path / "one.cif", tmp_path / "two.cif"]
    for path in paths:
        path.write_text("one", encoding="utf-8")
    calls = []

    def annotate(text):
        calls.append(text)
        return {"secondary_residues": [[0, "1", text, 1, [0, 1]]]}

    monkeypatch.setattr(hotspot_preview, "secondary_structure_view", annotate)
    preview = HotspotPreview([_TARGET, other], paths, "protein")
    first = preview.viewer_payload(_SELECTOR, allow_picks=False)
    first["secondary_residues"][0][-1].clear()
    second = preview.viewer_payload(structure_selector(other), allow_picks=False)
    assert second["secondary_residues"][0][-1] == [0, 1]
    paths[0].write_text("two", encoding="utf-8")
    updated = preview.viewer_payload(_SELECTOR, allow_picks=False)
    assert updated["sha256"] != first["sha256"]
    assert updated["secondary_residues"][0][2] == "two"
    assert calls == ["one", "two"]


def test_simultaneous_cards_share_one_annotation_and_do_not_block_another_file(tmp_path, monkeypatch):
    shared, distinct = tmp_path / "one.cif", tmp_path / "two.cif"
    shared.write_text("shared", encoding="utf-8")
    distinct.write_text("distinct", encoding="utf-8")
    other, third = replace(_TARGET, chain="A"), replace(_TARGET, chain="C")
    preview = HotspotPreview([_TARGET, other, third], [shared, shared, distinct], "protein")
    started, release = threading.Event(), threading.Event()
    calls = []

    def annotate(text):
        calls.append(text)
        if text == "shared":
            started.set()
            assert release.wait(10)
        return {"secondary_structure": [[0, 1, "C", 1, 3]]}

    monkeypatch.setattr(hotspot_preview, "secondary_structure_view", annotate)
    with ThreadPoolExecutor(max_workers=3) as workers:
        first = workers.submit(preview.viewer_payload, _SELECTOR, allow_picks=False)
        try:
            assert started.wait(5)
            second = workers.submit(preview.viewer_payload, structure_selector(other), allow_picks=False)
            independent = workers.submit(preview.viewer_payload, structure_selector(third), allow_picks=False)
            assert independent.result(timeout=5)["cif"] == "distinct"
        finally:
            release.set()
        assert first.result()["secondary_structure"] == second.result()["secondary_structure"]
    assert calls == ["shared", "distinct"]


def test_ribbon_cache_is_bounded_and_retries_optional_display_failures(tmp_path, monkeypatch):
    path = tmp_path / "display.cif"
    calls = []

    def annotate(text):
        calls.append(text)
        if text == "retry" and calls.count(text) == 1:
            raise ValueError("display unavailable")
        return {"component_residues": [["x" * (100 if text == "large" else 1)]]}

    monkeypatch.setattr(hotspot_preview, "secondary_structure_view", annotate)
    monkeypatch.setattr(hotspot_preview, "_DISPLAY_CACHE_ENTRIES", 2)
    monkeypatch.setattr(hotspot_preview, "_DISPLAY_ENTRY_BYTES", 64)
    preview = HotspotPreview([_TARGET], [path], "protein")
    for text in ("a", "b", "a", "c", "b", "b", "large", "large", "retry", "retry"):
        path.write_text(text, encoding="utf-8")
        view = preview.viewer_payload(_SELECTOR, allow_picks=False)
        if text == "retry" and calls.count(text) == 1:
            assert "component_residues" not in view
        else:
            assert view["component_residues"]
    assert calls == ["a", "b", "c", "b", "large", "large", "retry", "retry"]
    preview.stop()
    assert not preview._viewer_annotations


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


@pytest.mark.parametrize("opt_in", [True, False])
def test_confirmation_edits_a_typed_list_only_on_explicit_opt_in(downloaded, monkeypatch, opt_in):
    preview = HotspotPreview([_TARGET], [downloaded], "protein")
    browser = BrowserSession()
    typed = "5,5:CA"
    browser.set_hotspot_preview(preview, "token", manual_hotspots=typed)
    view = browser.hotspot_structure(f"token/{_SELECTOR}")
    by_atom = {(row[1], row[2]): row[0] for row in view["atoms"]}
    expected = {serial for (n, atom), serial in by_atom.items() if n == 5 and atom not in {"N", "C", "O", "OXT"}}
    assert set(view["manual_serials"]) == expected and by_atom[5, "CB"] in expected
    assert browser.hotspot_structure(f"token/{_SELECTOR}")["view_id"] == view["view_id"]
    edited = [by_atom[5, "CA"], by_atom[6, "CA"]]

    def exchange(_html):
        fields = {"accept": ["yes"], f"hotspot_pick_{_SELECTOR}": [f"{view['view_id']}|" + ",".join(map(str, edited))]}
        if opt_in:
            fields[f"hotspot_pick_use_{_SELECTOR}"] = ["yes"]
        return fields

    monkeypatch.setattr(preview, "start", lambda: None)
    accepted, _, _, _, choices, without = OptionPanel(exchange).confirm_inference(1, preview=preview, hotspots=typed)
    assert accepted and not without
    if opt_in:
        cli._write_jobs([downloaded], [_TARGET], downloaded.parent, binder_kind="protein",
                        hotspot_choices=choices, cards=preview.snapshot())
        job = json.loads(downloaded.with_suffix(".job.json").read_text(encoding="utf-8"))
        assert job["hotspot_selection"]["mode"] == "selected"
        assert job["hotspot_conditioning"]["residues"] == [
            {"label_seq_id": 5, "label_atom_ids": ["CA"]}, {"label_seq_id": 6, "label_atom_ids": ["CA"]},
        ]
    else:
        assert choices == {}


def test_typed_edit_requires_the_complete_original_list_and_its_own_view(downloaded):
    preview, ordinary = _viewer(downloaded)
    with pytest.raises(ViewerSelectionError):
        preview.apply_viewer_choices({_SELECTOR: _picked_ca(ordinary)}, manual_hotspots="5:CA")
    valid = preview.viewer_payload(_SELECTOR, manual_hotspots="5:CA")
    draft = _picked_ca(valid)
    refused = preview.viewer_payload(_SELECTOR, manual_hotspots="5:CA,999:CA")
    assert refused["view_id"] is None and not refused["atoms"] and "manual_serials" not in refused
    with pytest.raises(ViewerSelectionError):
        preview.apply_viewer_choices({_SELECTOR: draft}, manual_hotspots="5:CA")
    valid = preview.viewer_payload(_SELECTOR, manual_hotspots="5:CA")
    downloaded.write_bytes(downloaded.read_bytes() + b"\n# changed after the view opened\n")
    with pytest.raises(ViewerSelectionError, match="changed"):
        preview.apply_viewer_choices({_SELECTOR: _picked_ca(valid)}, manual_hotspots="5:CA")


@pytest.mark.parametrize("edited", [True, False])
def test_cli_writes_the_confirmed_manual_selection(downloaded, monkeypatch, edited):
    folder = downloaded.parent
    out = folder / "jobs"
    monkeypatch.setattr(OptionPanel, "collect", lambda self, incoming, parser: incoming)

    def confirm(self, count, *, hotspots, preview, **kwargs):
        assert count == 1 and hotspots == "6:CA"
        view = preview.viewer_payload(_SELECTOR, manual_hotspots=hotspots)
        choices = preview.apply_viewer_choices({_SELECTOR: _picked_ca(view)}, manual_hotspots=hotspots) if edited else {}
        return True, False, "original", WorkerChoice(), choices, set()

    monkeypatch.setattr(OptionPanel, "confirm_inference", confirm)
    assert cli.main([
        "--ui", "--catalog", str(asthma_catalog(folder)), "--structures-json", str(structures_json(folder, asdict(_TARGET))),
        "--disease", "Asthma", "--accept-only", "--pick", "1", "--hotspots", "6:CA",
        "--out-dir", str(out), "--log-file", str(folder / "test.log"),
    ], fetch=lambda _: downloaded.read_bytes()) == 0
    job = json.loads((out / "protein_1YCR_B.job.json").read_text(encoding="utf-8"))
    assert job["hotspot_selection"]["mode"] == ("selected" if edited else "manual")
    assert job["hotspot_conditioning"]["residues"] == [{"label_seq_id": 5 if edited else 6, "label_atom_ids": ["CA"]}]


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
