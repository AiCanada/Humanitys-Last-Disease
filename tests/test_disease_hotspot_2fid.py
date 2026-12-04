"""Verify the deposited ubiquitin/Rabex-5 interaction and its selectable evidence."""

import gzip
import hashlib
import json
import math
from dataclasses import replace
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import pytest

from rfproteina.disease import cli
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.dispatch import generation_requests
from rfproteina.disease.hotspot_preview import HotspotPreview, read_cif, validate_choices
from rfproteina.disease.shards import shard_for_hosts
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import _render_hotspot_evidence

_FIXTURE = Path(__file__).parent / "fixtures" / "hotspot_preview" / "2FID"
_UBIQUITIN = StructureOption("protein", "P0CH28", "2FID", "A", "Bovine ubiquitin", False, "rcsb")
_RABEX = StructureOption("protein", "O18973", "2FID", "B", "Bovine Rabex-5", False, "rcsb")


@pytest.fixture
def downloaded(tmp_path, monkeypatch):
    path = tmp_path / "2FID.cif"
    raw = gzip.decompress((_FIXTURE / "2FID.cif.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == "d8c1f3d93ef10e1975b21f46678ecd4c48f4478f8e587f4a82b2c703c92e3d9a"
    path.write_bytes(raw)

    def read(url, accept):
        if url == sources.RCSB + "2FID":
            return (_FIXTURE / "entry.json").read_bytes()
        if url == "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/2fid":
            return b'{"2fid":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'
        query = parse_qs(urlparse(url).query)
        if "esearch.fcgi?" in url:
            assert query["term"] == ['PDB/2FID[si] OR "2FID"[tiab]']
            return b'{"esearchresult":{"count":"1","retstart":"0","retmax":"1","idlist":["16462746"]}}'
        if "efetch.fcgi?" in url:
            assert query["id"] == ["16462746"]
            return (_FIXTURE / "pubmed.xml").read_bytes()
        pytest.fail(f"Unexpected source lookup {url}")

    monkeypatch.setattr(sources, "_get", read)
    return path


def test_2fid_evidence_and_picks_map_to_the_deposited_partner(downloaded):
    model = HotspotPreview([_UBIQUITIN, _RABEX], [downloaded, downloaded], "protein")
    model.run()
    target = structure_selector(_UBIQUITIN)
    partner = structure_selector(_RABEX)
    cards = model.snapshot()
    study, = [item for item in cards[target].evidence if item.choice_id]
    assert study.source == "Supported by a study"
    assert study.citation.url == "https://pubmed.ncbi.nlm.nih.gov/16462746/"
    assert study.record()["experimental_method"] == "X-ray crystallography"
    assert "Experimental method · X-ray crystallography" in _render_hotspot_evidence(cards[target], manual=False)
    assert "Experimental method" not in _render_hotspot_evidence(cards[partner], manual=False)
    assert not any(item.choice_id for item in cards[partner].evidence)
    patch, _ = validate_choices(_UBIQUITIN, downloaded, cards[target], (study.choice_id,))
    assert patch.chain == "A"
    assert patch.residues == ((44, ("CB", "CD1", "CG1", "CG2")),)

    # An asymmetric unit need not contain every crystal-symmetry partner from the paper.
    payload = model.viewer_payload(target)
    rows = payload["atoms"]
    assert {row[7] for row in rows} == {"A"}
    atom, = (row for row in rows if row[1:4] == [44, "CA", "ILE"])
    partner_rows = model.viewer_payload(partner)["atoms"]
    assert {row[7] for row in partner_rows} == {"B"}
    distance = min(math.dist(row[4:7], other[4:7]) for row in rows if row[1] == 44 for other in partner_rows)
    assert distance == pytest.approx(3.57, abs=0.01)

    choices = model.apply_viewer_choices({target: f"{payload['view_id']}|{atom[0]}"})
    # Issued for this fixture's CA pick before study methods became part of the receipt.
    previous_pick = "70c31f99276c977d6cc5fa4c21636ae2659b7215d892f1ca6ae28942d8f53dd5"
    assert choices[target] == (f"{cards[target].sha256}.{previous_pick}",)
    picked, _ = validate_choices(_UBIQUITIN, downloaded, model.snapshot()[target], choices[target])
    assert picked.residues == ((44, ("CA",)),)

    choices[target] = (study.choice_id, *choices[target])
    plan = downloaded.parent / "prepared"
    assert cli._write_jobs(
        [downloaded], [_UBIQUITIN], plan, binder_kind="protein", hotspot_choices=choices, cards=model.snapshot(),
    ) == [_UBIQUITIN]
    receipt = json.loads((plan / "2FID.job.json").read_bytes())
    assert receipt["generation_started"] is False
    selection = receipt["hotspot_selection"]
    assert selection["mode"] == "selected" and selection["selector"] == target
    assert selection["input_sha256"] == hashlib.sha256(downloaded.read_bytes()).hexdigest()
    assert (plan / selection["generation_input_cif"]).read_bytes() == downloaded.read_bytes()
    assert selection["generation_spec_sha256"] == hashlib.sha256((plan / "2FID.yaml").read_bytes()).hexdigest()
    assert receipt["hotspot_conditioning"]["label_asym_id"] == "A"
    assert receipt["hotspot_conditioning"]["residues"] == [
        {"label_seq_id": 44, "label_atom_ids": ["CA", "CB", "CD1", "CG1", "CG2"]},
    ]
    evidence = {item["source"]: item for item in selection["choices"]}
    assert evidence["Supported by a study"]["citation"]["url"] == study.citation.url
    assert evidence["Supported by a study"]["experimental_method"] == study.experimental_method
    assert "experimental_method" not in evidence["Picked in 3D viewer"]
    assert evidence["Picked in 3D viewer"]["positions"] == [{"label_seq_id": 44, "label_atom_ids": ["CA"]}]


def test_study_method_refresh_preserves_previously_prepared_jobs(downloaded):
    path = downloaded.with_name("protein_2FID_A.cif")
    path.write_bytes(downloaded.read_bytes())
    selector = structure_selector(_UBIQUITIN)
    preview = HotspotPreview([_UBIQUITIN], [path], "protein")
    preview.run()
    card = preview.snapshot()[selector]
    study, = (item for item in card.evidence if item.choice_id)
    original = card.bind(replace(study, choice_id=None, experimental_method=None))
    previous_study = "6a697f8690c58b6166d889703643ae295aefd69ed29ca43991706c404ee3143f"
    assert original.choice_id == f"{card.sha256}.{previous_study}"
    assert study.choice_id != original.choice_id
    with pytest.raises(ValueError, match="choice is unavailable"):
        validate_choices(_UBIQUITIN, path, card, (original.choice_id,))

    directory = path.parent / "old-job"
    cli._write_jobs(
        [path], [_UBIQUITIN], directory, binder_kind="protein",
        hotspot_choices={selector: (original.choice_id,)}, cards={selector: replace(card, evidence=(original,))},
    )
    receipt_path = directory / "protein_2FID_A.job.json"
    original_bytes = receipt_path.read_bytes()
    receipt = json.loads(original_bytes)
    assert "experimental_method" not in receipt["hotspot_selection"]["choices"][0]
    request, = generation_requests(shard_for_hosts([_UBIQUITIN], ["local"]), str(directory))
    assert request.hotspot_spec_sha256 == receipt["hotspot_selection"]["generation_spec_sha256"]
    assert receipt_path.read_bytes() == original_bytes


def test_same_site_keeps_each_supporting_finding_on_one_stable_choice(downloaded, monkeypatch):
    reference = sources.REVIEWED_ENTRIES["2FID"]
    claim, = reference.sites
    paper, = sources._articles((_FIXTURE / "pubmed.xml").read_bytes(), {claim.pmid}, inspect_text=True)
    # Fabricated article and passage only exercise grouping and provenance in this fixture.
    other = replace(
        claim, pmid="12345", locator="Fixture paragraph", anchors=("synthetic observation",),
        finding="A second observation in the fixture.", experimental_method="Synthetic test method",
    )
    fixture_paper = sources.Publication(
        other.pmid, sources.Citation("Synthetic fixture article", "https://pubmed.ncbi.nlm.nih.gov/12345/"),
        ("Synthetic observation.",),
    )
    selector = structure_selector(_UBIQUITIN)

    def preview(claims, papers):
        monkeypatch.setitem(sources.REVIEWED_ENTRIES, "2FID", replace(reference, sites=claims))
        lookup = sources.PublicationLookup(primary=paper.citation, publications=papers)
        monkeypatch.setattr(sources, "lookup_publications", lambda *args, **kwargs: lookup)
        model = HotspotPreview([_UBIQUITIN], [downloaded], "protein")
        model.run()
        card = model.snapshot()[selector]
        study, = (item for item in card.evidence if item.choice_id)
        assert card.recommendation["choice_id"] == study.choice_id
        return card, study

    _, singleton = preview((claim,), (paper,))
    _, duplicate = preview((claim, claim), (paper,))
    assert "supporting_findings" not in singleton.record()
    before_grouping = "52d695ee150bafed514035ba49a7e178953d5d046b418a5849e8a46c8dddbaf7"
    assert singleton.choice_id == f"{hashlib.sha256(downloaded.read_bytes()).hexdigest()}.{before_grouping}"
    assert duplicate.record() == singleton.record()
    another_passage = replace(other, locator="Second fixture paragraph", finding="Another finding in the same paper.")
    one_paper, paired = preview((other, another_passage, another_passage), (fixture_paper,))
    assert len(paired.supporting_findings) == 1
    one_paper_html = _render_hotspot_evidence(one_paper, manual=False)
    assert one_paper_html.count(f'href="{fixture_paper.citation.url}"') == 1
    assert another_passage.locator in one_paper_html and another_passage.finding in one_paper_html

    card, combined = preview((claim, other, other), (paper, fixture_paper))
    _, reversed_choice = preview((other, claim, claim), (fixture_paper, paper))
    assert combined.record() == reversed_choice.record()
    assert combined.choice_id != singleton.choice_id
    assert combined.citation.url == fixture_paper.citation.url and combined.explanation == other.finding
    assert combined.experimental_method == other.experimental_method
    assert combined.record()["supporting_findings"] == [{
        "citation": singleton.citation.record(), "finding": claim.finding, "experimental_method": claim.experimental_method,
    }]
    html = _render_hotspot_evidence(card, manual=False)
    for item in (singleton.citation, combined.citation):
        assert html.count(f'href="{item.url}"') == 1 and item.locator in html
    assert claim.finding in html and other.finding in html
    assert claim.experimental_method in html and other.experimental_method in html

    directory = downloaded.parent / "two-studies"
    cli._write_jobs(
        [downloaded], [_UBIQUITIN], directory, binder_kind="protein",
        hotspot_choices={selector: (combined.choice_id,)}, cards={selector: card},
    )
    receipt = json.loads((directory / "2FID.job.json").read_bytes())
    assert receipt["hotspot_selection"]["choices"] == [combined.record()]


def test_2fid_changed_coordinate_cannot_be_applied(downloaded):
    cif = read_cif(downloaded.read_text(encoding="utf-8"))
    table = cif.block["atom_site"]
    coordinates = table["Cartn_x"].as_array(str).tolist()
    coordinates[0] = "1000.000"
    table["Cartn_x"] = coordinates
    downloaded.write_text(cif.serialize(), encoding="utf-8")

    model = HotspotPreview([_UBIQUITIN], [downloaded], "protein")
    model.run()
    target = structure_selector(_UBIQUITIN)
    assert not any(item.choice_id for item in model.snapshot()[target].evidence)
    payload = model.viewer_payload(target)
    assert payload["view_id"] is None and payload["atoms"] == []
