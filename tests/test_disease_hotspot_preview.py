"""Shared hotspot evidence and opt-in against the actual condition-spec input."""

import gzip
import hashlib
import json
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from html.parser import HTMLParser
from http.client import IncompleteRead
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import pytest

from rfproteina.disease import cli, mcp_api
from rfproteina.disease import hotspot_preview as preview_module
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import HotspotPreview, read_cif, validate_choices
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import BrowserSession, OptionPanel, _render_hotspot_evidence, render_inference
from tests.helpers.disease import asthma_catalog, structures_json, validated

_FIXTURES = Path(__file__).parent / "fixtures" / "hotspot_preview"
_TARGETS = [
    StructureOption("protein", "Q00987", "1YCR", "A", "Human MDM2", False, "rcsb"),
    StructureOption("protein", "P04637", "1YCR", "B", "Human p53", False, "rcsb"),
]


@pytest.fixture
def public_read(monkeypatch):
    calls = []

    def read(url, accept):
        calls.append(url)
        if url == sources.RCSB + "1YCR":
            return (_FIXTURES / "entry.json").read_bytes()
        if url == "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/1ycr":
            return b'{"1ycr":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'
        if "esearch.fcgi?" in url:
            assert parse_qs(urlparse(url).query)["term"] == ['PDB/1YCR[si] OR "1YCR"[tiab]']
            return b'{"esearchresult":{"count":"1","retstart":"0","retmax":"1","idlist":["8875929"]}}'
        if "efetch.fcgi?" in url:
            return (_FIXTURES / "pubmed.xml").read_bytes()
        pytest.fail(f"Unexpected public source request: {url}")

    monkeypatch.setattr(sources, "_get", read)
    return calls


@pytest.fixture
def payloads():
    raw = gzip.decompress((_FIXTURES / "1YCR.cif.gz").read_bytes())
    cif = read_cif(raw.decode())
    atoms = cif.block["atom_site"]
    values = ["0"] * atoms.row_count
    number = None
    for i, (chain, atom, pos) in enumerate(zip(*(atoms[key].as_array(str) for key in (
        "label_asym_id", "label_atom_id", "label_seq_id",
    )), strict=True)):
        if chain == "A" and atom == "CA":
            values[i] = "1"
            number = int(pos)
            break
    assert number is not None
    atoms["condition_hotspot_1_atom"] = values
    return {"A": cif.serialize().encode(), "B": raw}, number


def _inputs(root, payloads):
    root.mkdir(parents=True, exist_ok=True)
    paths = [root / f"protein_1YCR_{row.chain}.cif" for row in _TARGETS]
    for row, path in zip(_TARGETS, paths, strict=True):
        path.write_bytes(payloads[0][row.chain])
    return paths


def _choices(cards):
    return {card.selector: tuple(item.choice_id for item in card.evidence if item.choice_id) for card in cards.values()}


def _preview(paths):
    model = HotspotPreview(_TARGETS, paths, "protein")
    model.run()
    return model.snapshot()


def test_one_public_lookup_and_different_evidence_per_chain(tmp_path, payloads, public_read):
    paths = _inputs(tmp_path, payloads)
    cards = _preview(paths)
    first, second = cards.values()
    assert first.chain == "A" and second.chain == "B"
    assert public_read.count(sources.RCSB + "1YCR") == 1
    assert public_read.count("https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/1ycr") == 1
    (fetch_url,) = [url for url in public_read if "efetch.fcgi?" in url]
    assert set(parse_qs(urlparse(fetch_url).query)["id"][0].split(",")) == {"8875929", "20226197"}
    assert first.evidence[0].source == "Marked in this file"
    assert first.evidence[0].patch.residues == ((payloads[1], ("CA",)),)
    published = next(item for item in second.evidence if item.choice_id)
    assert published.source == "Supported by a study"
    assert published.citation.locator.startswith("Abstract")
    assert published.citation.url == "https://pubmed.ncbi.nlm.nih.gov/8875929/"
    assert published.experimental_method == "X-ray crystallography"
    (scan,) = published.supporting_findings
    assert scan.citation.url == "https://pubmed.ncbi.nlm.nih.gov/20226197/"
    assert "Table 3" in scan.citation.locator and "surface plasmon resonance" in scan.experimental_method
    assert "beyond reliable quantification" in scan.finding
    for card in (first, second):
        cited_urls = [item.citation.url for item in card.evidence if item.citation]
        cited_urls.extend(finding.citation.url for item in card.evidence for finding in item.supporting_findings)
        assert cited_urls.count(published.citation.url) == cited_urls.count(scan.citation.url) == 1
    html = _render_hotspot_evidence(second, manual=False)
    for citation in (published.citation, scan.citation):
        assert html.count(f'href="{citation.url}"') == 1 and citation.locator in html
    assert [number for number, _ in published.patch.residues] == [5, 9, 12]
    assert published.choice_id.startswith(f"{second.sha256}.")
    assert first.recommendation["state"] == "none" and first.recommendation["choice_id"] is None
    assert second.record()["recommendation"] == {
        "state": "recommended", "choice_id": published.choice_id, "reason": published.explanation,
    }
    coverage = second.record()["search_coverage"]
    assert (coverage["matched"], coverage["returned"], coverage["fetched"]) == (1, 1, 1)
    assert first.search_coverage == second.search_coverage
    assert "1 matched · Valid IDs 1 · Usable records 1" in _render_hotspot_evidence(second, manual=False)


@pytest.mark.parametrize("finish_first", [False, True], ids=["invalidation-first", "publication-first"])
def test_late_publication_cannot_restore_evidence_for_an_invalidated_file(
    tmp_path, payloads, public_read, monkeypatch, finish_first,
):
    path = _inputs(tmp_path, payloads)[0]
    model = HotspotPreview(_TARGETS[:1], [path], "protein")
    finish = preview_module._finish

    def change_between_lookup_and_publication(local, lookup, binder_kind):
        result = finish(local, lookup, binder_kind)
        choices = _choices(model.snapshot())
        assert all(choices.values())
        path.write_bytes(path.read_bytes() + b"\n# changed after lookup\n")
        if finish_first:
            validate = preview_module.validate_choices

            def publish_during_validation(*args):
                # Confirmation already read the old card. Publish the result
                # before it detects the changed file and invalidates that card.
                model._update(result, expected=local.card)
                return validate(*args)

            monkeypatch.setattr(preview_module, "validate_choices", publish_during_validation)
        with pytest.raises(preview_module.EvidenceSelectionError, match="input file changed"):
            model.validate_evidence_choices(choices)
        return result

    monkeypatch.setattr(preview_module, "_finish", change_between_lookup_and_publication)
    model.run()
    current = model.snapshot()[structure_selector(_TARGETS[0])]
    assert current.status == "Input changed or is unavailable"
    assert current.sha256 is None and not current.evidence
    assert current.primary_reference is None
    assert current.search_coverage is None
    assert current.coordinate_partner_check is None


def test_archive_site_and_unavailable_text_never_offer_choices(tmp_path, payloads, public_read, monkeypatch):
    paths = _inputs(tmp_path, payloads)
    fixture = sources._get

    def read(url, accept):
        body = fixture(url, accept)
        if url == sources.RCSB + "1YCR":
            return json.dumps({**json.loads(body), "struct_site": [{"id": "X"}]}).encode()
        if "efetch" in url:
            return body.replace(b"<AbstractText>", b"<OtherText>").replace(b"</AbstractText>", b"</OtherText>")
        return body

    monkeypatch.setattr(sources, "_get", read)
    first, second = _preview(paths).values()
    assert any(item.source == "For review" and "archive binding-site" in item.explanation for item in first.evidence)
    assert not any(item.choice_id for item in second.evidence)
    assert second.status == "Search incomplete"
    assert "accessible primary text" in second.explanation
    assert first.status == "Choices available"


def test_conflicting_site_claims_stay_separate_from_distinct_sites(tmp_path, payloads, public_read, monkeypatch):
    paths = _inputs(tmp_path, payloads)
    reference = sources.REVIEWED_ENTRIES["1YCR"]
    claim = reference.sites[0]
    changed = replace(claim, positions=(("22", "LEU"),))
    distinct = replace(changed, site="distinct test site")
    monkeypatch.setitem(sources.REVIEWED_ENTRIES, "1YCR", replace(reference, sites=(claim, changed, distinct)))
    card = list(_preview(paths).values())[1]
    assert len([item for item in card.evidence if "disagree" in item.explanation]) == 2
    assert [item.site for item in card.evidence if item.choice_id] == ["distinct test site"]
    assert card.recommendation["state"] == "choose_site" and card.recommendation["choice_id"] is None


def test_distinct_study_sites_require_a_choice_even_when_both_map(tmp_path, payloads, public_read, monkeypatch):
    reference = sources.REVIEWED_ENTRIES["1YCR"]
    site = next(claim for claim in reference.sites if claim.pmid == "8875929")
    another = replace(site, site="second test site", positions=(("22", "LEU"),))
    monkeypatch.setitem(sources.REVIEWED_ENTRIES, "1YCR", replace(reference, sites=(another, site)))
    model = HotspotPreview(_TARGETS, _inputs(tmp_path, payloads), "protein")
    assert all(card.recommendation["state"] == "pending" for card in model.snapshot().values())
    model.run()
    card = model.snapshot()[structure_selector(_TARGETS[1])]
    assert len([item for item in card.evidence if item.choice_id]) == 2
    assert card.recommendation["state"] == "choose_site" and card.recommendation["choice_id"] is None


def test_partial_lookup_keeps_valid_study_for_individual_review(tmp_path, payloads, public_read, monkeypatch):
    fixture_read = sources._get

    def read(url, accept):
        if "esearch.fcgi?" in url:
            raise TimeoutError()
        return fixture_read(url, accept)

    monkeypatch.setattr(sources, "_get", read)
    card = _preview(_inputs(tmp_path, payloads))[structure_selector(_TARGETS[1])]
    assert any(item.source == "Supported by a study" and item.choice_id for item in card.evidence)
    recommendation = card.recommendation
    assert recommendation["state"] == "incomplete" and recommendation["choice_id"] is None
    assert "PubMed search unavailable" in recommendation["reason"]


@pytest.mark.parametrize("limitation", ["missing passage", "correction"])
def test_secondary_paper_losing_support_preserves_original_study_only(
    tmp_path, payloads, public_read, monkeypatch, limitation,
):
    paths = _inputs(tmp_path, payloads)
    key = structure_selector(_TARGETS[1])
    (combined_choice,) = _choices(_preview(paths))[key]
    read = sources._get

    def changed_paper(url, accept):
        data = read(url, accept)
        if "efetch.fcgi?" not in url:
            return data
        if limitation == "missing passage":
            return data.replace(b"ETFSDLWKLLPE", b"unavailable")
        return data.replace(
            b"<PMID>20226197</PMID>",
            b'<PMID>20226197</PMID><CommentsCorrectionsList><CommentsCorrections RefType="ErratumIn"/>'
            b'</CommentsCorrectionsList>',
        )

    monkeypatch.setattr(sources, "_get", changed_paper)
    model = HotspotPreview(_TARGETS, paths, "protein")
    model.run()
    card = model.snapshot()[key]
    (kept,) = [item for item in card.evidence if item.choice_id]
    assert kept.citation.url == "https://pubmed.ncbi.nlm.nih.gov/8875929/" and not kept.supporting_findings
    with pytest.raises(preview_module.EvidenceSelectionError, match="unavailable"):
        model.validate_evidence_choices({key: (combined_choice,)})
    if limitation == "missing passage":
        assert card.recommendation["state"] == "incomplete" and card.recommendation["choice_id"] is None
    else:
        (flagged,) = [item for item in card.evidence if item.publication_notices]
        assert flagged.citation.url == "https://pubmed.ncbi.nlm.nih.gov/20226197/" and not flagged.choice_id
        assert card.recommendation["choice_id"] == kept.choice_id


def test_new_editorial_notice_withholds_old_study_choice_on_the_same_file(tmp_path, payloads, public_read, monkeypatch):
    paths = _inputs(tmp_path, payloads)
    key = structure_selector(_TARGETS[1])
    (prior,) = _choices(_preview(paths))[key]
    read = sources._get

    def corrected_record(url, accept):
        data = read(url, accept)
        if "efetch.fcgi?" in url:
            notice = (
                b'<CommentsCorrectionsList><CommentsCorrections RefType="ErratumIn">'
                b'<RefSource>Test journal correction</RefSource><PMID>12345</PMID>'
                b'</CommentsCorrections></CommentsCorrectionsList>'
            )
            return data.replace(b"</MedlineCitation>", notice + b"</MedlineCitation>")
        return data

    monkeypatch.setattr(sources, "_get", corrected_record)
    model = HotspotPreview(_TARGETS, paths, "protein")
    model.run()
    file_card, study_card = model.snapshot().values()
    assert study_card.recommendation["state"] == "review_only" and study_card.recommendation["choice_id"] is None
    assert not any(item.choice_id for item in study_card.evidence)
    studies = [item for item in study_card.evidence if item.source == "Study needs review"]
    assert {item.citation.url for item in studies} == {
        "https://pubmed.ncbi.nlm.nih.gov/8875929/", "https://pubmed.ncbi.nlm.nih.gov/20226197/",
    }
    assert all(item.record()["publication_notices"][0]["kind"] == "correction" for item in studies)
    html = _render_hotspot_evidence(study_card, manual=False)
    assert 'href="https://pubmed.ncbi.nlm.nih.gov/12345/"' in html
    assert "data-hotspot-recommended" not in html
    with pytest.raises(preview_module.EvidenceSelectionError, match="unavailable"):
        model.validate_evidence_choices({key: (prior,)})
    assert any(item.choice_id and item.source == "Marked in this file" for item in file_card.evidence)


def test_unrelated_publication_notice_is_visible_without_suppressing_verified_study(tmp_path, payloads, monkeypatch):
    data = (_FIXTURES / "pubmed.xml").read_bytes()
    originals = sources._articles(data, {"8875929", "20226197"}, inspect_text=True)
    related = sources.Publication(
        "54321", sources.Citation("Other paper", "https://pubmed.ncbi.nlm.nih.gov/54321/"),
        notices=(sources.PublicationNotice("retracted", "PubMed identifies this paper as retracted."),),
    )
    monkeypatch.setattr(sources, "lookup_publications", lambda *a, **kw: sources.PublicationLookup(
        primary=related.citation, publications=(related, *originals),
    ))
    card = _preview(_inputs(tmp_path, payloads))[structure_selector(_TARGETS[1])]
    assert card.recommendation["state"] == "recommended"
    (flagged,) = [item for item in card.evidence if item.publication_notices]
    assert flagged.citation == related.citation and flagged.choice_id is None
    assert "retracted" in _render_hotspot_evidence(card, manual=False)


def test_malformed_and_slow_downloads_do_not_block_another_recommendation(tmp_path, payloads, public_read, monkeypatch):
    reference = _TARGETS[1]
    malformed = replace(reference, entry_id="8XYZ")
    slow = replace(reference, entry_id="9XYZ")
    malformed_path = tmp_path / "broken.cif"
    malformed_path.write_text(
        "data_bad\nloop_\n_entry.id\n_entry.details\n8XYZ\n#\n_atom_site.group_PDB ATOM\n", encoding="utf-8",
    )
    slow_path = tmp_path / "other.cif"
    slow_path.write_bytes(payloads[0]["B"].replace(b"1YCR", b"9XYZ"))
    model = HotspotPreview(
        [malformed, slow, reference], [malformed_path, slow_path, _inputs(tmp_path, payloads)[1]], "protein",
    )
    slow_started, release_slow, fast_published = threading.Event(), threading.Event(), threading.Event()
    lookup = sources.lookup_publications
    update = model._update

    def lookup_entry(entry, *, inspect_text, **options):
        if entry == slow.entry_id:
            assert not inspect_text
            slow_started.set()
            assert release_slow.wait(15)
            return sources.PublicationLookup()
        return lookup(entry, inspect_text=inspect_text, **options)

    def observe_update(card, *, expected=None):
        update(card, expected=expected)
        if card.recommendation["state"] == "recommended":
            fast_published.set()

    monkeypatch.setattr(sources, "lookup_publications", lookup_entry)
    monkeypatch.setattr(model, "_update", observe_update)
    with ThreadPoolExecutor(max_workers=1) as worker:
        running = worker.submit(model.run)
        try:
            assert slow_started.wait(10) and fast_published.wait(10)
            snapshot = model.snapshot()
            assert list(snapshot) == [structure_selector(row) for row in (malformed, slow, reference)]
            assert snapshot[structure_selector(malformed)].recommendation["state"] == "incomplete"
            assert snapshot[structure_selector(slow)].recommendation["state"] == "pending"
            assert snapshot[structure_selector(reference)].recommendation["choice_id"]
        finally:
            release_slow.set()
        running.result(timeout=10)
    assert model.snapshot()[structure_selector(slow)].recommendation["state"] == "review_only"


def test_timeout_is_not_no_documented_match(tmp_path, payloads, public_read, monkeypatch):
    paths = _inputs(tmp_path, payloads)
    paths[0].write_bytes(payloads[0]["B"])
    first, _ = _preview(paths).values()
    assert first.status == "No documented hotspot found"

    def timeout(*args):
        raise TimeoutError()

    monkeypatch.setattr(sources, "_get", timeout)
    assert all(card.status == "Search incomplete" for card in _preview(paths).values())


@pytest.mark.parametrize(("failed_endpoint", "problem"), [
    (sources.RCSB, "RCSB entry or primary citation unavailable"),
    ("esearch.fcgi?", "PubMed search unavailable"),
    ("efetch.fcgi?", "PubMed publication records unavailable for PMID 8875929, 20226197 (incomplete response)"),
])
def test_interrupted_source_response_preserves_other_results(public_read, failed_endpoint, problem):
    def read(url, accept):
        if failed_endpoint in url:
            raise IncompleteRead(b"unfinished", 12)
        return sources._get(url, accept)

    lookup = sources.lookup_publications("1YCR", inspect_text=True, read=read)
    assert lookup.problems == (problem,)
    assert (lookup.primary is None) == (failed_endpoint == sources.RCSB)
    if failed_endpoint == "efetch.fcgi?":
        assert not lookup.publications
    else:
        papers = {paper.pmid: paper for paper in lookup.publications}
        assert set(papers) == {"8875929", "20226197"}
        assert all(papers[claim.pmid].supports(claim) for claim in sources.REVIEWED_ENTRIES["1YCR"].sites)


def test_unknown_publication_encoding_settles_cards_and_preserves_file_annotations(
    tmp_path, payloads, public_read, monkeypatch,
):
    fixture = sources._get

    def read(url, accept):
        body = fixture(url, accept)
        if "efetch.fcgi?" in url:
            return b'<?xml version="1.0" encoding="unknown-test-encoding"?>' + body
        return body

    monkeypatch.setattr(sources, "_get", read)
    file_card, study_card = _preview(_inputs(tmp_path, payloads)).values()
    for card in (file_card, study_card):
        assert card.status == "Search incomplete"
        assert "PubMed publication records unavailable" in card.explanation
        assert any(item.citation and item.citation.locator == "RCSB primary citation" for item in card.evidence)
    assert [item.source for item in file_card.evidence if item.choice_id] == ["Marked in this file"]
    assert not any(item.choice_id for item in study_card.evidence)


def test_upload_without_verified_identity_is_local_only(tmp_path, payloads, monkeypatch):
    cif = read_cif(payloads[0]["A"].decode())
    cif.block["entry"]["id"] = "9ZZZ"
    path = tmp_path / "1YCR.cif"
    path.write_text(cif.serialize(), encoding="utf-8")
    monkeypatch.setattr(sources, "_get", lambda *args: pytest.fail("an upload name is not a public identifier"))
    model = HotspotPreview([replace(_TARGETS[0], source="upload")], [path], "protein")
    model.run()
    card = next(iter(model.snapshot().values()))
    assert card.status == "Literature matching unavailable"
    assert card.recommendation["state"] == "review_only" and card.recommendation["choice_id"] is None
    assert card.evidence[0].source == "Marked in this file"
    assert card.evidence[0].choice_id is None and card.evidence[0].patch is None
    reference = next(item for item in card.evidence if item.source == "Cited in this file")
    assert reference.citation.url == "https://pubmed.ncbi.nlm.nih.gov/8875929/"
    assert reference.choice_id is None and reference.patch is None


def test_nonpolymer_upload_keeps_valid_citations_without_a_chain_or_network(tmp_path, monkeypatch):
    path = tmp_path / "ligand.cif"
    path.write_text(
        "data_local\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O1\n"
        "loop_\n_citation.id\n_citation.title\n_citation.pdbx_database_id_PubMed\n_citation.pdbx_database_id_DOI\n"
        "1 'First article' 12345 .\n2 Duplicate 12345 .\n3 Unknown . ?\n4 Bad junk https://example.org/\n"
        "5 ? 9876 .\n6 'DOI only' ? 10.5555/test(2)\n7 Duplicate . https://doi.org/10.5555/test(2)\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(sources, "_get", lambda *args: pytest.fail("upload bibliography is local"))
    option = replace(_TARGETS[0], source="upload", entry_id="local")
    preview = HotspotPreview([option], [path], "ligand")
    preview.run()
    (card,) = preview.snapshot().values()
    assert card.chain is None
    assert [(item.citation.title, item.citation.url) for item in card.evidence] == [
        ("First article", "https://pubmed.ncbi.nlm.nih.gov/12345/"),
        ("PubMed 9876", "https://pubmed.ncbi.nlm.nih.gov/9876/"),
        ("DOI only", "https://doi.org/10.5555/test%282%29"),
    ]
    assert all(item.choice_id is None and item.patch is None for item in card.evidence)


def test_citation_marks_are_unique_to_each_selected_download_and_chain():
    class ReviewInputs(HTMLParser):
        def __init__(self, card):
            super().__init__()
            self.inputs = []
            self.feed(_render_hotspot_evidence(card, manual=False))

        def handle_starttag(self, tag, attrs):
            attributes = dict(attrs)
            if tag == "input" and "data-citation-review" in attributes:
                self.inputs.append(attributes)

    reference = preview_module.Evidence(
        "Cited in this file", "Listed in the input.",
        sources.Citation('Title with <tags> & "quotes"', "https://pubmed.ncbi.nlm.nih.gov/12345/"),
    )
    card = preview_module.Card("one", "download-one", "A", chain="A", sha256="a" * 64, evidence=(reference, reference))
    keys = set()
    for variant in (card, replace(card, sha256="b" * 64), replace(card, chain="B"), replace(card, selector="two")):
        (control,) = ReviewInputs(variant).inputs
        assert "checked" not in control and "name" not in control
        assert "data-hotspot-choice" not in control
        assert reference.citation.title in control["aria-label"]
        keys.add(control["value"])
    assert len(keys) == 4
    assert ReviewInputs(replace(card, sha256=None)).inputs == []


def test_each_selected_download_gets_its_own_evidence_and_3d_input(tmp_path, payloads, public_read):
    reference = _TARGETS[1]
    other = replace(reference, source="upload", entry_id="another-download", chain="L")
    known_file = _inputs(tmp_path, payloads)[1]
    other_file = tmp_path / "ligand.cif"
    other_file.write_text(
        "data_ligand\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O1\n"
        "_citation.id primary\n_citation.pdbx_database_id_DOI 10.5555/ligand\n", encoding="utf-8",
    )
    model = HotspotPreview([other, reference], [other_file, known_file], "protein")
    model.run()
    cards = model.snapshot()
    for option, path in ((other, other_file), (reference, known_file)):
        key = structure_selector(option)
        card = cards[key]
        view = model.viewer_payload(key)
        assert view["cif"].encode() == path.read_bytes()
        assert view["sha256"] == card.sha256 == hashlib.sha256(path.read_bytes()).hexdigest()
        if option == reference:
            assert view["view_id"] and any(item.choice_id for item in card.evidence)
        else:
            citation, = card.evidence
            assert citation.citation.url == "https://doi.org/10.5555/ligand"
            assert view["view_id"] is None and citation.choice_id is None
    assert model.viewer_payload(structure_selector(_TARGETS[0])) is None


def test_public_entry_citation_is_available_without_a_protein_chain(tmp_path, monkeypatch):
    option = replace(_TARGETS[0], entry_id="9XYZ", chain="L")
    path = tmp_path / "9XYZ.cif"
    path.write_text("data_9XYZ\n_entry.id 9XYZ\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O1\n")
    paper = sources.Citation("Example entry citation", "https://pubmed.ncbi.nlm.nih.gov/12345/")

    def lookup(entry, *, inspect_text, selected_chains=(), reference_pmids=(), deposited_primary=None):
        assert entry == option.entry_id and not inspect_text
        return sources.PublicationLookup(primary=paper)

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    model = HotspotPreview([option], [path], "ligand")
    model.run()
    card = model.snapshot()[structure_selector(option)]
    assert card.chain is None
    assert "Could not resolve a protein chain" in card.explanation
    assert any(item.citation == paper for item in card.evidence)
    assert card.record()["primary_reference"] == paper.record()
    assert not any(item.patch or item.choice_id for item in card.evidence)


def test_archive_primary_citation_can_link_to_a_doi_without_pubmed_or_a_title():
    def read(url, accept):
        if url == sources.RCSB + "9XYZ":
            return json.dumps({
                "rcsb_id": "9XYZ", "rcsb_primary_citation": {"pdbx_database_id_DOI": "doi:10.5555/test(2)"},
            }).encode()
        if url == "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/9xyz":
            return b'{"9xyz":{"appears_without_citation":{"Articles":[],"Reviews":[]}}}'
        assert "esearch.fcgi?" in url
        return b'{"esearchresult":{"count":"0","retstart":"0","retmax":"0","idlist":[]}}'

    response = sources.lookup_publications("9XYZ", inspect_text=False, read=read)
    assert response.problems == ()
    assert response.primary == sources.Citation(
        "10.5555/test(2)", "https://doi.org/10.5555/test%282%29", "RCSB primary citation",
    )


@pytest.mark.parametrize("metadata", [{"source": "prediction", "predicted": True}, {"entry_id": "9ZZZ"}])
def test_mismatched_source_can_inspect_exact_coordinates_and_file_citations_only(tmp_path, payloads, metadata, monkeypatch):
    path = _inputs(tmp_path, payloads)[1]
    monkeypatch.setattr(sources, "_get", lambda *args: pytest.fail("mismatched source must stay local"))
    option = replace(_TARGETS[1], **metadata)
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    selector = structure_selector(option)
    card = preview.snapshot()[selector]
    assert any(item.source == "Cited in this file" for item in card.evidence)
    assert not any(item.choice_id for item in card.evidence)
    view = preview.viewer_payload(selector)
    assert view["cif"] == path.read_text(encoding="utf-8")
    assert view["view_id"] is None and view["atoms"] == []


def test_batch_checks_last_choice_and_destinations_before_writing(tmp_path, payloads, public_read):
    paths = _inputs(tmp_path, payloads)
    cards = _preview(paths)
    choices = _choices(cards)
    last = structure_selector(_TARGETS[-1])
    forged = {**choices, last: (choices[last][0][:65] + "0" * 64,)}
    with pytest.raises(ValueError, match="choice is unavailable"):
        cli._write_jobs(paths, _TARGETS, tmp_path, binder_kind="protein", hotspot_choices=forged, cards=cards)
    assert not list(tmp_path.glob("*.job.json"))
    assert not list(tmp_path.glob("*.yaml"))
    (tmp_path / "protein_1YCR_B.job.json").mkdir()
    with pytest.raises(ValueError, match="wrong type"):
        cli._write_jobs(paths, _TARGETS, tmp_path, binder_kind="protein", hotspot_choices=choices, cards=cards)
    assert not (tmp_path / "protein_1YCR_A.job.json").exists()
    assert not list(tmp_path.glob("*.annotated.cif"))


def test_selection_follows_selector_not_order_and_stales_after_any_file_edit(tmp_path, payloads, public_read):
    paths = _inputs(tmp_path, payloads)
    cards = _preview(paths)
    choices = _choices(cards)
    reversed_paths = list(reversed(paths))
    reversed_targets = list(reversed(_TARGETS))
    cli._write_jobs(reversed_paths, reversed_targets, tmp_path, binder_kind="protein", hotspot_choices=choices, cards=cards)
    for option, path in zip(_TARGETS, paths, strict=True):
        record = json.loads(path.with_suffix(".job.json").read_text())
        assert record["hotspot_selection"]["choices"][0]["choice_id"] == choices[structure_selector(option)][0]
        if option.chain == "B":
            (study,) = record["hotspot_selection"]["choices"]
            (scan,) = study["supporting_findings"]
            assert scan["citation"]["url"] == "https://pubmed.ncbi.nlm.nih.gov/20226197/"
            assert "Table 3" in scan["citation"]["locator"]
            assert "surface plasmon resonance" in scan["experimental_method"]
    paths[-1].write_bytes(paths[-1].read_bytes() + b"\n# edited\n")
    key = structure_selector(_TARGETS[-1])
    with pytest.raises(ValueError, match="input file changed"):
        validate_choices(_TARGETS[-1], paths[-1], cards[key], choices[key])


def test_unchecked_marks_are_inactive_in_both_generation_input_formats(tmp_path, payloads, public_read):
    from rfproteina.conditions import C_HOT
    from rfproteina.inference_utils.condition_spec import build_annotated_atom_array_from_condition_spec, load_spec_file

    paths = _inputs(tmp_path, payloads)
    cards = _preview(paths)
    card = next(iter(cards.values()))
    html = render_inference(2, hotspot_cards=cards.values(), hotspot_token="test")
    assert 'name="hotspot_none"' in html and "Generate without hotspots" in html
    assert "Marked in this file" in html and "Supported by a study" in html
    assert 'data-hotspot-choice name="hotspot_site_' in html
    assert f'value="{_choices(cards)[card.selector][0]}" checked' not in html

    cli._write_jobs(paths, _TARGETS, tmp_path, binder_kind="protein", cards=cards)
    annotated = paths[0].with_suffix(".annotated.cif")
    assert "condition_hotspot_1_atom" not in read_cif(annotated.read_text()).block["atom_site"]
    assert "condition_hotspot_1_atom" in read_cif(paths[0].read_text()).block["atom_site"]
    spec = load_spec_file(paths[0].with_suffix(".yaml"))["binder"]
    built = build_annotated_atom_array_from_condition_spec(spec, spec_dir=tmp_path, validate=True)["atom_array"]
    assert not C_HOT.mask(built, default="generate").any()

    cli._write_jobs(paths, _TARGETS, tmp_path, binder_kind="protein", hotspot_choices=_choices(cards), cards=cards)
    spec = load_spec_file(paths[0].with_suffix(".yaml"))["binder"]
    built = build_annotated_atom_array_from_condition_spec(spec, spec_dir=tmp_path, validate=True)["atom_array"]
    hits = C_HOT.mask(built, default="generate")
    assert built.atom_name[hits].tolist() == ["CA"]
    assert built.chain_id[hits].tolist() == ["A"]


def test_web_cli_and_mcp_apply_same_choice_without_automatically_starting_jobs(
    tmp_path, monkeypatch, payloads, public_read, capsys,
):
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))
    monkeypatch.setattr(cli, "fetch_structure_cif", lambda row: payloads[0][row.chain])
    monkeypatch.setattr(cli, "execute_generation", lambda *a, **kw: pytest.fail("generation was not requested"))
    monkeypatch.setattr(HotspotPreview, "start", HotspotPreview.run)
    out = tmp_path / "out"
    options = {
        "disease": "Asthma", "catalog": str(asthma_catalog(tmp_path)), "accept_only": True,
        "structures_json": str(structures_json(tmp_path, *[row.__dict__ for row in _TARGETS])),
        "all": True, "out_dir": str(out), "log_file": str(tmp_path / "test.log"),
    }
    mcp = mcp_api.call_tool("preview_hotspots", {"options": options})
    assert mcp["exit_code"] == 0, mcp["messages"]
    validated("preview_hotspots", mcp)
    assert not list(out.glob("*.job.json"))
    argv = mcp_api.argv_from_options({**options, "preview_hotspots": True})
    capsys.readouterr()
    assert cli.main(argv) == 0
    assert json.loads(capsys.readouterr().out)["hotspot_preview"] == mcp["hotspot_preview"]

    card = next(row for row in mcp["hotspot_preview"] if row["label_asym_id"] == "A")
    choice = next(e["choice_id"] for e in card["evidence"] if e["choice_id"])
    key = card["selector"]
    paths = [out / f"protein_1YCR_{row.chain}.cif" for row in _TARGETS]
    model = HotspotPreview(_TARGETS, paths, "protein")

    def exchange(html):
        assert choice in html
        return {"accept": ["yes"], f"hotspot_site_{key}": [choice]}

    panel = OptionPanel(exchange)
    accepted, _, _, _, web_choices, _ = panel.confirm_inference(2, preview=model)
    assert accepted and web_choices == {key: (choice,)}
    cli._write_jobs(paths, _TARGETS, out, binder_kind="protein", hotspot_choices=web_choices, cards=model.snapshot())
    web_job = json.loads(paths[0].with_suffix(".job.json").read_text())["hotspot_selection"]

    receipt = mcp_api.call_tool("run", {"options": {**options, "confirm_inference": True, "hotspot_choices": {key: [choice]}}})
    assert receipt["exit_code"] == 0, receipt["messages"]
    validated("run", receipt)
    mcp_job = json.loads(paths[0].with_suffix(".job.json").read_text())["hotspot_selection"]
    assert web_job == mcp_job
    none = json.loads(paths[1].with_suffix(".job.json").read_text())["hotspot_selection"]
    assert none["mode"] == "none"
    assert receipt["hotspot_selections"][0]["choices"] == mcp_job["choices"]

    # The headless client must validate against the existing preview copy, not
    # re-download the old bytes and hide a local edit.
    paths[0].write_bytes(paths[0].read_bytes() + b"\n# local edit\n")
    refused = mcp_api.call_tool("run", {"options": {**options, "confirm_inference": True, "hotspot_choices": {key: [choice]}}})
    assert refused["exit_code"] == 2 and any("file changed" in line for line in refused["messages"])
    assert paths[0].read_bytes().endswith(b"# local edit\n")
    assert json.loads(paths[0].with_suffix(".job.json").read_text())["hotspot_selection"] == mcp_job


def test_same_name_upload_validates_current_bytes_and_preserves_edited_copies(
    tmp_path, payloads, public_read, capsys,
):
    supplied = tmp_path / "custom.cif"
    old = payloads[0]["A"]
    supplied.write_bytes(old)
    output = tmp_path / "output"
    downloads = tmp_path / "downloads"
    base = [
        "--catalog", str(asthma_catalog(tmp_path)), "--structures-json", str(structures_json(tmp_path)),
        "--disease", "Asthma", "--accept-only", "--all", "--target-structure", str(supplied),
        "--out-dir", str(output), "--download-dir", str(downloads), "--log-file", str(tmp_path / "test.log"),
    ]

    def run(*options, expected=0):
        def no_public_fetch(_):
            pytest.fail("The explicitly supplied upload must supply the preview coordinates.")

        assert cli.main([*base, *options], fetch=no_public_fetch) == expected
        return capsys.readouterr()

    first, = json.loads(run("--preview-hotspots").out)["hotspot_preview"]
    choice = next(item["choice_id"] for item in first["evidence"] if item["choice_id"])
    cached = output / "protein_custom_A.cif"
    archived = output / "uploads" / supplied.name
    downloaded = downloads / cached.name
    updated = old + b"\n# new upload, same name\n"
    supplied.write_bytes(updated)
    refused = run("--confirm-inference", "--hotspot-choice", f"{first['selector']}={choice}", expected=2)
    assert "upload file changed" in refused.err
    assert archived.read_bytes() == cached.read_bytes() == downloaded.read_bytes() == old
    assert not list(output.glob("*.job.json"))

    refreshed, = json.loads(run("--preview-hotspots").out)["hotspot_preview"]
    assert refreshed["selector"] == first["selector"]
    assert refreshed["input_sha256"] == hashlib.sha256(updated).hexdigest() != first["input_sha256"]
    assert archived.read_bytes() == cached.read_bytes() == downloaded.read_bytes() == updated
    assert choice not in {item["choice_id"] for item in refreshed["evidence"]}

    edited = updated + b"\n# working copy edited by the user\n"
    cached.write_bytes(edited)
    supplied.write_bytes(updated + b"\n# another same-name upload\n")
    record = downloaded.with_suffix(".source.json")
    saved_record = record.read_bytes()
    refused = run("--preview-hotspots", expected=2)
    assert "fresh output directory" in refused.err
    assert "download directory" in refused.err
    assert cached.read_bytes() == edited
    assert archived.read_bytes() == downloaded.read_bytes() == updated
    assert record.read_bytes() == saved_record
    assert not list(output.glob("*.job.json"))

    supplied.write_bytes(updated)
    cached.write_bytes(updated)
    current_choice = next(item["choice_id"] for item in refreshed["evidence"] if item["choice_id"])
    run("--confirm-inference", "--hotspot-choice", f"{refreshed['selector']}={current_choice}")
    job = cached.with_suffix(".job.json")
    approved_job = job.read_bytes()
    assert json.loads(approved_job)["hotspot_selection"]["input_sha256"] == refreshed["input_sha256"]
    supplied.write_bytes(updated + b"\n# newer upload after job preparation\n")
    assert "fresh output directory" in run("--preview-hotspots", expected=2).err
    assert archived.read_bytes() == downloaded.read_bytes() == cached.read_bytes() == updated
    assert job.read_bytes() == approved_job and record.read_bytes() == saved_record


def test_upload_choice_preserves_edited_download_when_placed_copy_is_missing(tmp_path):
    supplied = b"data_original\n"
    placed = tmp_path / "output" / "protein_custom_A.cif"
    downloaded = tmp_path / placed.name
    edited = b"data_edited\n"
    downloaded.write_bytes(edited)
    choice = hashlib.sha256(supplied).hexdigest() + "." + "0" * 64
    with pytest.raises(ValueError, match="changed since hotspot preview"):
        cli._refresh_upload_preview(supplied, placed, downloaded, downloaded.with_suffix(".source.json"), (choice,))
    assert downloaded.read_bytes() == edited and not placed.exists()


def test_web_can_continue_while_lookup_is_pending_without_late_selection(tmp_path, payloads, monkeypatch):
    paths = _inputs(tmp_path, payloads)
    waiting = threading.Event()
    release = threading.Event()
    finished = threading.Event()

    def lookup(*args, **kwargs):
        waiting.set()
        release.wait(8)
        return sources.PublicationLookup(problems=("test lookup was late",))

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    model = HotspotPreview(_TARGETS, paths, "protein")
    run = model.run

    def complete():
        try:
            run()
        finally:
            finished.set()

    monkeypatch.setattr(model, "run", complete)
    key = structure_selector(_TARGETS[0])
    browser = BrowserSession()
    browser.set_hotspot_preview(model, "test")

    def exchange(html):
        assert waiting.wait(8)
        assert "Searching" in html
        progress = browser.progress()["hotspots"]
        evidence = json.loads(browser.hotspot_evidence("test"))
        assert progress == {"token": "test", "revision": evidence["revision"]}
        assert "Marked in this file" in evidence["cards"][key]
        assert " disabled" in evidence["cards"][key]
        return {"accept": ["yes"], "hotspot_none": [key]}

    # Use the manual display in the progress view too. The deliberate no-hotspots
    # choice wins over the manual entry and any late evidence.
    browser.set_hotspot_preview(model, "test", manual=True)
    panel = OptionPanel(exchange)
    try:
        accepted, _, _, _, choices, without = panel.confirm_inference(2, preview=model, hotspots="20:CA")
        assert accepted and not choices and without == {key}
        before = model.snapshot()
    finally:
        release.set()
    assert finished.wait(8)
    assert model.snapshot() == before
