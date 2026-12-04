"""Reference interfaces stay attached to the actual downloaded atoms through job preparation."""

import gzip
import json
from dataclasses import asdict, replace
from pathlib import Path

import pytest

from rfproteina.disease import cli, mcp_api
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import EvidenceSelectionError, HotspotPreview, validate_choices
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import OptionPanel
from tests.helpers.disease import asthma_catalog, structures_json
from tests.helpers.hotspot_archive import archive_cif

_FIXTURES = Path(__file__).parent / "fixtures" / "hotspot_preview" / "reference_interfaces"
_EXPECTED = {
    "7GY4": ("15694338", "1XQS", {(278, "OG1"), (286, "O"), (288, "OE2")}),
    "6YZC": ("29449928", "4Y0Y", {(171, "OD2"), (205, "O")}),
}


def _option(entry):
    return StructureOption("protein", "P00760" if entry == "6YZC" else "P0DMV8", entry, "A", entry, False, "rcsb")


def _lookup(entry, *, inspect_text, selected_chains, reference_pmids, deposited_primary=None):
    expected = _EXPECTED["7GY4" if entry == "7GY5" else entry]
    assert inspect_text and selected_chains == ("A",) and reference_pmids == (expected[0],)
    citation = sources.Citation("Experiment", f"https://pubmed.ncbi.nlm.nih.gov/{expected[0]}/")
    paper = sources.Publication(expected[0], citation, reference_locator="Reviewed primary figure")
    return sources.PublicationLookup(publications=(paper,), problems=("Unrelated bibliography incomplete",))


@pytest.mark.parametrize("entry", _EXPECTED)
def test_reference_interface_marks_exact_atoms_and_revalidates_download(tmp_path, monkeypatch, entry):
    monkeypatch.setattr(sources, "lookup_publications", _lookup)
    option = _option(entry)
    path = tmp_path / f"protein_{entry}_A.cif"
    path.write_bytes(archive_cif(entry))
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    assert card.coordinate_partner_check.state == "absent"
    assert card.recommendation["state"] == "recommended", card.explanation
    (evidence,) = [item for item in card.evidence if item.choice_id]
    assert evidence.source == "Reference-complex interface"
    _, reference, expected = _EXPECTED[entry]
    assert evidence.record()["reference_interface"]["reference_entry"] == reference
    assert card.recommendation["choice_id"] == evidence.choice_id
    view = preview.viewer_payload(card.selector)
    assert view["view_id"] is None and view["atoms"] == []
    assert {(n, atom) for _, n, atom, *rest in view["inspection_atoms"]} == expected
    assert all(row[-1] == "A" for row in view["inspection_atoms"])
    patch, _ = validate_choices(option, path, card, (evidence.choice_id,))
    assert {(n, atom) for n, names in patch.residues for atom in names} == expected
    path.write_bytes(path.read_bytes() + b"\n# changed\n")
    assert not preview.viewer_payload(card.selector).get("inspection_atoms")
    with pytest.raises(ValueError, match="file changed"):
        validate_choices(option, path, card, (evidence.choice_id,))


@pytest.mark.parametrize("entry", _EXPECTED)
def test_reopened_archive_copy_uses_verified_entry_and_actual_local_file(tmp_path, monkeypatch, entry):
    path = tmp_path / "saved_target.cif"
    path.write_bytes(archive_cif(entry))
    option, raw = cli._uploaded_target(path)
    pmid, reference, atoms = _EXPECTED[entry]
    calls = []

    def lookup(public_id, *, inspect_text, selected_chains, reference_pmids, deposited_primary=None):
        calls.append((public_id, inspect_text, selected_chains, reference_pmids))
        assert deposited_primary is None
        citation = sources.Citation("Experiment", f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/")
        return sources.PublicationLookup(publications=(
            sources.Publication(pmid, citation, reference_locator="Reviewed primary figure"),
        ))

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    assert calls == [(entry, True, (), (pmid,))]
    card = preview.snapshot()[structure_selector(option)]
    assert card.structure_id == "saved_target" and card.recommendation["state"] == "recommended"
    choice = card.recommendation["choice_id"]
    patch, (evidence,) = validate_choices(option, path, card, (choice,))
    assert {(n, atom) for n, names in patch.residues for atom in names} == atoms
    assert evidence.reference_interface["reference_entry"] == reference
    assert entry.lower() in evidence.reference_interface["target_sifts_url"]
    choices = {card.selector: (choice,)}
    preview.validate_evidence_choices(choices)
    assert cli._write_jobs(
        [path], [option], tmp_path, binder_kind="protein", hotspot_choices=choices, cards=preview.snapshot(),
    ) == [option]
    receipt = json.loads(path.with_suffix(".job.json").read_text())["hotspot_selection"]
    assert receipt["selector"] == card.selector and receipt["input_sha256"] == card.sha256
    assert receipt["choices"] == [evidence.record()]
    path.write_bytes(raw + b"\n# changed after preview\n")
    with pytest.raises(EvidenceSelectionError, match="file changed"):
        preview.validate_evidence_choices(choices)
    assert not preview.snapshot()[card.selector].recommendation["choice_id"]


def test_reopened_archive_keeps_inspectable_annotations_without_a_selectable_site(tmp_path, monkeypatch):
    path = tmp_path / "saved_fragment.cif"
    path.write_bytes(gzip.decompress((_FIXTURES / "3V42.cif.gz").read_bytes()))
    option, _ = cli._uploaded_target(path)

    def lookup(public_id, *, inspect_text, selected_chains, reference_pmids, deposited_primary=None):
        assert public_id == "3V42" and not inspect_text
        assert not selected_chains and not reference_pmids
        assert deposited_primary is None
        return sources.PublicationLookup()

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    assert card.status == "Bibliographic review only" and not any(item.choice_id for item in card.evidence)
    note = next(item for item in card.evidence if item.citation and "25126726" in item.citation.url)
    assert set(note.inspection_positions) == {66, 197, 202}
    view = preview.viewer_payload(card.selector)
    assert view["sha256"] == card.sha256
    assert {(66, "CA"), (197, "CA"), (202, "CA")} <= {(row[1], row[2]) for row in view["inspection_atoms"]}


@pytest.mark.parametrize(("entry", "changed", "predicted"), [
    ("6YZC", True, False), ("7GY5", False, False), ("7GY4", False, True),
])
def test_upload_name_or_compatible_construct_alone_cannot_start_public_lookup(
    tmp_path, monkeypatch, entry, changed, predicted,
):
    path = tmp_path / "7GY4.cif"
    path.write_bytes(archive_cif(entry) + (b"\n# changed\n" if changed else b""))
    option, _ = cli._uploaded_target(path)
    option = replace(option, predicted=predicted)
    monkeypatch.setattr(sources, "lookup_publications", lambda *a, **kw: pytest.fail("unexpected upload lookup"))
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    assert card.status == "Literature matching unavailable"
    assert card.recommendation["choice_id"] is None
    assert all(item.choice_id is None for item in card.evidence)


def test_same_construct_across_deposits_uses_one_study_and_two_distinct_choices(tmp_path, monkeypatch):
    monkeypatch.setattr(sources, "lookup_publications", _lookup)
    reads = []

    def archive(url, accept):
        reads.append(url)
        if url == "https://files.rcsb.org/download/7GY5.cif":
            return archive_cif("7GY5")
        assert url.endswith("/7gy5.xml.gz")
        return (_FIXTURES / "7GY5-sifts.xml.gz").read_bytes()

    monkeypatch.setattr(sources, "_get", archive)
    options = [_option("7GY4"), _option("7GY5")]
    paths = [tmp_path / f"{option.entry_id}.cif" for option in options]
    for option, path in zip(options, paths, strict=True):
        path.write_bytes(archive_cif(option.entry_id))
    preview = HotspotPreview(options, paths, "protein")
    preview.run()
    cards = [preview.snapshot()[structure_selector(option)] for option in options]
    first, second = [next(item for item in card.evidence if item.choice_id) for card in cards]
    assert len(reads) == 2
    assert first.patch == second.patch and first.choice_id != second.choice_id
    assert first.citation == second.citation
    assert all(card.recommendation["state"] == "recommended" for card in cards)
    with pytest.raises(ValueError, match="file changed"):
        validate_choices(options[1], paths[1], cards[1], (first.choice_id,))


@pytest.mark.parametrize("editorial", [False, True])
def test_required_source_unavailable_or_flagged_never_falls_back_to_a_pick(tmp_path, monkeypatch, editorial):
    def lookup(*args, **kwargs):
        result = _lookup(*args, **kwargs)
        notices = (sources.PublicationNotice("retracted", "Retraction", None),) if editorial else ()
        paper = replace(result.publications[0], notices=notices, reference_locator=None)
        return replace(result, publications=(paper,))

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    option = _option("7GY4")
    path = tmp_path / "7GY4.cif"
    path.write_bytes(archive_cif(option.entry_id))
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    assert card.recommendation["state"] == ("review_only" if editorial else "incomplete")
    assert not any(item.choice_id for item in card.evidence)
    assert not preview.viewer_payload(card.selector).get("inspection_atoms")


def test_reference_choice_matches_web_cli_mcp_and_generated_condition(tmp_path, monkeypatch, capsys):
    from rfproteina.conditions import C_HOT
    from rfproteina.inference_utils.condition_spec import build_annotated_atom_array_from_condition_spec, load_spec_file

    monkeypatch.setattr(sources, "lookup_publications", _lookup)
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    monkeypatch.setattr(cli, "fetch_structure_cif", lambda row: archive_cif(row.entry_id))
    monkeypatch.setattr(HotspotPreview, "start", HotspotPreview.run)
    target = _option("6YZC")
    out = tmp_path / "out"
    options = {
        "disease": "Asthma", "catalog": str(asthma_catalog(tmp_path)), "accept_only": True,
        "structures_json": str(structures_json(tmp_path, asdict(target))), "all": True,
        "out_dir": str(out), "log_file": str(tmp_path / "test.log"),
    }
    result = mcp_api.call_tool("preview_hotspots", {"options": options})
    assert result["exit_code"] == 0, result["messages"]
    argv = mcp_api.argv_from_options({**options, "preview_hotspots": True})
    capsys.readouterr()
    assert cli.main(argv) == 0
    assert json.loads(capsys.readouterr().out)["hotspot_preview"] == result["hotspot_preview"]
    (card,) = result["hotspot_preview"]
    selector, choice = card["selector"], card["recommendation"]["choice_id"]
    assert choice and not list(out.glob("*.job.json"))
    path = out / "protein_6YZC_A.cif"
    preview = HotspotPreview([target], [path], "protein")

    def exchange(html):
        assert choice in html and "4Y0Y" in html
        assert f'value="{choice}" checked' not in html
        return {"accept": ["yes"], f"hotspot_site_{selector}": [choice]}

    accepted, _, _, _, web_choices, _ = OptionPanel(exchange).confirm_inference(1, preview=preview)
    assert accepted and web_choices == {selector: (choice,)}
    for checked in (False, True):
        cli._write_jobs([path], [target], out, binder_kind="protein", cards=preview.snapshot(),
                        hotspot_choices=web_choices if checked else {})
        spec = load_spec_file(path.with_suffix(".yaml"))["binder"]
        array = build_annotated_atom_array_from_condition_spec(spec, spec_dir=out, validate=True)["atom_array"]
        marked = array[C_HOT.mask(array, default="generate")]
        assert set(zip(marked.res_id, marked.atom_name, strict=True)) == (_EXPECTED["6YZC"][2] if checked else set())
    web_job = json.loads(path.with_suffix(".job.json").read_text())["hotspot_selection"]
    mcp_job = mcp_api.call_tool("run", {"options": {
        **options, "confirm_inference": True, "hotspot_choices": {selector: [choice]},
    }})
    assert mcp_job["exit_code"] == 0, mcp_job["messages"]
    assert json.loads(path.with_suffix(".job.json").read_text())["hotspot_selection"] == web_job
    assert web_job["choices"][0]["reference_interface"]["reference_entry"] == "4Y0Y"
