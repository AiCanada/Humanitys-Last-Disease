"""Exercise opt-in recommendations on the downloaded complex in which the contacts were observed."""

import gzip
import json
from dataclasses import dataclass, replace
from pathlib import Path

import pytest

from rfproteina.disease import cli
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease import sources as structure_sources
from rfproteina.disease.hotspot_preview import (
    EvidenceSelectionError,
    HotspotPreview,
    ViewerSelectionError,
    read_cif,
    validate_choices,
)
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import OptionPanel

_FIXTURES = Path(__file__).parent / "fixtures" / "hotspot_preview" / "reference_interfaces"


@dataclass(frozen=True)
class Complex:
    entry: str
    target: str
    author_target: str
    partner: str
    author_partner: str
    accession: str
    partner_accession: str
    pmid: str
    atoms: frozenset[tuple[int, str]]


_COMPLEXES = (
    Complex("4Y0Y", "A", "E", "B", "I", "P00760", "P00974", "29449928",
            frozenset({(171, "OD2"), (205, "O")})),
    Complex("1XQS", "C", "C", "A", "A", "P0DMV8", "Q9NZL4", "15694338",
            frozenset({(93, "OG1"), (101, "O"), (103, "OE2")})),
    Complex("1XQS", "D", "D", "B", "B", "P0DMV8", "Q9NZL4", "15694338",
            frozenset({(93, "OG1"), (101, "O"), (103, "OE2")})),
)

# Measured from model 1 of the corresponding deposited assembly, in ångströms.
_DISTANCES = {
    ("4Y0Y", "A"): {
        171: {"target_water": 2.730, "water_partner": 2.809},
        205: {"target_water": 2.815, "water_partner": 2.900},
    },
    ("1XQS", "C"): {93: {"target_partner": 2.739}, 101: {"target_partner": 2.665}, 103: {"target_partner": 2.823}},
    ("1XQS", "D"): {93: {"target_partner": 2.570}, 101: {"target_partner": 2.669}, 103: {"target_partner": 2.685}},
}


def test_rcsb_search_lists_both_assemblies_for_each_reviewed_1xqs_entity():
    payload = {"result_set": [{"identifier": key} for key in ("1XQS_2", "1XQS_1", "4Y0Y_1")]}
    expected = [("1XQS", "C"), ("1XQS", "D"), ("1XQS", "A"), ("1XQS", "B"), ("4Y0Y", "1")]
    simple = structure_sources.options_from_rcsb(payload, accession="target", group="protein")
    resolved = structure_sources.collect_rcsb_options(
        [("target", "protein", {})], post=lambda url, query: payload, row_limit=3,
        get=lambda url: {"rcsb_entry_info": {"structure_determination_methodology": "experimental"}},
    )
    for options in (simple, resolved):
        assert [(option.entry_id, option.chain) for option in options] == expected
        assert len({structure_selector(option) for option in options}) == len(expected)


@pytest.fixture(params=_COMPLEXES, ids=lambda case: f"{case.entry}-{case.target}-{case.partner}")
def downloaded_complex(request, tmp_path, monkeypatch):
    case = request.param
    target = StructureOption("protein", case.accession, case.entry, case.target, case.entry, False, "rcsb")
    partner = replace(target, chain=case.partner, accession=case.partner_accession)
    path = tmp_path / f"protein_{case.entry}_{case.target}.cif"
    path.write_bytes(gzip.decompress((_FIXTURES / f"{case.entry}.cif.gz").read_bytes()))
    selected_chains_expected = {case.target, case.partner}
    public_lookups = []

    def publications(entry, *, inspect_text, selected_chains, reference_pmids, deposited_primary=None):
        assert entry == case.entry
        assert set(selected_chains) == selected_chains_expected
        public_lookups.append(selected_chains)
        if not reference_pmids:
            return sources.PublicationLookup()
        assert inspect_text and reference_pmids == (case.pmid,)
        citation = sources.Citation("Reviewed primary study", f"https://pubmed.ncbi.nlm.nih.gov/{case.pmid}/")
        paper = sources.Publication(case.pmid, citation, reference_locator="Reviewed experimental figure")
        return sources.PublicationLookup(publications=(paper,))

    monkeypatch.setattr(sources, "lookup_publications", publications)
    preview = HotspotPreview([target, partner], [path, path], "protein")
    preview.run()
    assert len(public_lookups) == 1
    # Preparation and dispatch only reproduce the chosen row. The partner
    # remains in the same archived CIF used to verify the contact geometry.
    selected_chains_expected = {case.target}
    return case, target, partner, path, preview


def _studied_cif_rows(case, table):
    fields = ("label_asym_id", "label_seq_id", "label_atom_id", "label_comp_id", "Cartn_x", "Cartn_y", "Cartn_z")
    rows = zip(*(table[field].as_array(str) for field in fields), strict=True)
    return [
        (index, int(number), atom, comp, float(x), float(y), float(z), chain)
        for index, (chain, number, atom, comp, x, y, z) in enumerate(rows)
        if chain == case.target and number.isdecimal() and (int(number), atom) in case.atoms
    ]


def test_observed_site_is_bound_to_the_download_and_selected_chain(downloaded_complex):
    case, target, partner, path, preview = downloaded_complex
    cards = preview.snapshot()
    card = cards[structure_selector(target)]
    assert card.coordinate_partner_check.state == "present"
    assert card.recommendation["state"] == "recommended", card.explanation
    (site,) = [item for item in card.evidence if item.choice_id]
    assert card.recommendation["choice_id"] == site.choice_id
    assert site.source == "Supported by a study"
    assert case.pmid in site.citation.url
    evidence = site.record()["reference_interface"]
    assert evidence["observed_in_download"] is True
    assert evidence["reference_sha256"] == card.sha256
    assert (evidence["reference_entry"], evidence["reference_chain"], evidence["reference_auth_chain"]) == (
        case.entry, case.target, case.author_target,
    )
    assert (evidence["reference_partner_chain"], evidence["reference_partner_auth_chain"]) == (
        case.partner, case.author_partner,
    )
    observed = [row["observed_contact"] for row in evidence["positions"]]
    assert {(row["target"]["label_seq_id"], row["target"]["atom_id"]) for row in observed} == case.atoms
    for row in observed:
        assert (row["target"]["label_asym_id"], row["partner"]["label_asym_id"]) == (case.target, case.partner)
        assert (row["assembly_id"], row["model"]) == ("2" if case.target == "D" else "1", 1)
        assert row["distances_angstrom"] == _DISTANCES[case.entry, case.target][row["target"]["label_seq_id"]]

    view = preview.viewer_payload(card.selector, allow_picks=False)
    assert view["sha256"] == card.sha256
    assert view["view_id"] is None and view["atoms"] == []
    assert {(row[-1], row[1], row[2]) for row in view["inspection_atoms"]} == {
        (case.target, number, atom) for number, atom in case.atoms
    }
    reverse = cards[structure_selector(partner)]
    assert reverse.recommendation["choice_id"] is None
    assert not any(item.choice_id for item in reverse.evidence)
    with pytest.raises(ValueError, match="another structure or chain"):
        validate_choices(partner, path, reverse, (site.choice_id,))

    choices = {card.selector: (site.choice_id,)}
    preview.validate_evidence_choices(choices)
    with path.open("ab") as handle:
        handle.write(b"\n# changed after preview\n")
    assert not preview.viewer_payload(card.selector, allow_picks=False).get("inspection_atoms")
    with pytest.raises(EvidenceSelectionError, match="file changed"):
        preview.validate_evidence_choices(choices)
    assert preview.snapshot()[card.selector].recommendation["choice_id"] is None


def test_3d_subset_keeps_its_study_and_only_the_picked_contact(downloaded_complex):
    case, target, _, path, preview = downloaded_complex
    selector = structure_selector(target)
    card = preview.snapshot()[selector]
    (study,) = [item for item in card.evidence if item.choice_id]
    view = preview.viewer_payload(selector)
    assert view["view_id"] and view["sha256"] == card.sha256
    table = read_cif(view["cif"]).block["atom_site"]
    source_rows = _studied_cif_rows(case, table)
    assert len(source_rows) == len(case.atoms)
    assert {tuple(row) for row in view["atoms"]} == set(source_rows)

    eligible_serials = {row[0] for row in source_rows}
    outside = next(i for i, chain in enumerate(table["label_asym_id"].as_array(str))
                   if chain == case.target and i not in eligible_serials)
    with pytest.raises(ViewerSelectionError, match="not eligible"):
        preview.apply_viewer_choices({selector: f"{view['view_id']}|{outside}"})
    assert preview.snapshot()[selector] == card

    serial, number, atom, *_ = source_rows[0]
    choices = preview.apply_viewer_choices({selector: f"{view['view_id']}|{serial}"})
    cards = preview.snapshot()
    patch, (picked,) = validate_choices(target, path, cards[selector], choices[selector])
    assert patch.residues == ((number, (atom,)),) and patch.chain == case.target
    assert picked.source == "Picked in 3D viewer" and picked.citation == study.citation
    selected_contact = next(row for row in study.reference_interface["positions"]
                            if (row["label_seq_id"], row["label_atom_id"]) == (number, atom))
    assert picked.reference_interface == {**study.reference_interface, "positions": [selected_contact]}
    assert cli._write_jobs([path], [target], path.parent, binder_kind="protein",
                           cards=cards, hotspot_choices=choices) == [target]
    receipt = json.loads(path.with_suffix(".job.json").read_text())["hotspot_selection"]
    assert receipt["choices"] == [picked.record()]


@pytest.mark.parametrize("checked", [False, True], ids=["unchecked", "selected"])
def test_confirmed_site_alone_marks_atoms_in_generated_input(downloaded_complex, monkeypatch, checked):
    from rfproteina.conditions import C_HOT
    from rfproteina.inference_utils.condition_spec import build_annotated_atom_array_from_condition_spec, load_spec_file

    case, target, _, path, preview = downloaded_complex
    cards = preview.snapshot()
    card = cards[structure_selector(target)]
    choice = card.recommendation["choice_id"]
    assert choice, card.explanation
    (site,) = [item for item in card.evidence if item.choice_id == choice]
    monkeypatch.setattr(preview, "start", lambda: None)  # Data are already loaded.

    def exchange(html):
        assert choice in html and f'value="{choice}" checked' not in html
        assert "Observed in this download" in html and "Contacts in assembly" in html
        assert f"Downloaded chain {case.target} mapped to" not in html
        assert "Distance (Å)" in html and "Inspect in 3D" in html
        fields = {"accept": ["yes"]}
        if checked:
            fields[f"hotspot_site_{card.selector}"] = [choice]
        return fields

    accepted, _, _, _, choices, _ = OptionPanel(exchange).confirm_inference(1, preview=preview)
    assert accepted and choices == ({card.selector: (choice,)} if checked else {})
    assert cli._write_jobs([path], [target], path.parent, binder_kind="protein",
                           cards=cards, hotspot_choices=choices) == [target]
    job = json.loads(path.with_suffix(".job.json").read_text())
    receipt = job["hotspot_selection"]
    assert (receipt["selector"], receipt["input_sha256"]) == (card.selector, card.sha256)
    assert receipt["choices"] == ([site.record()] if checked else [])
    assert receipt["mode"] == ("selected" if checked else "none")
    spec = load_spec_file(path.with_suffix(".yaml"))["binder"]
    array = build_annotated_atom_array_from_condition_spec(spec, spec_dir=path.parent, validate=True)["atom_array"]
    marked = array[C_HOT.mask(array, default="generate")]
    # Contig assembly renumbers the trimmed 1XQS target. Its observed coordinates
    # distinguish both copies even when they have the same sequence.
    raw = _studied_cif_rows(case, read_cif(path.read_text()).block["atom_site"])
    expected = {(comp, atom, x, y, z) for _, _, atom, comp, x, y, z, _ in raw}
    assert len(expected) == len(case.atoms)
    compiled = {(str(row.res_name), str(row.atom_name), *(round(float(v), 3) for v in row.coord)) for row in marked}
    assert len(marked) == len(compiled)
    assert compiled == (expected if checked else set())
