"""Regression coverage for recoverable, card-scoped hotspot confirmation errors."""

import gzip
import json
import re
import threading
from dataclasses import replace
from html import unescape
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pytest

from rfproteina.disease.hotspot_preview import Card, Evidence, HotspotPreview, validate_choices
from rfproteina.disease.hotspot_sources import Citation, ProteinSearch, SearchCoverage
from rfproteina.disease.hotspots import HotspotPatch
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import BrowserSession, OptionPanel, _render_hotspot_cards, render_inference

_REFERENCE = Path(__file__).parent / "fixtures" / "hotspot_preview" / "1YCR.cif.gz"


def _issued_evidence(preview: HotspotPreview, target: StructureOption) -> tuple[str, str]:
    selector = structure_selector(target)
    view = preview.viewer_payload(selector)
    assert view is not None and view["view_id"]
    serial, number, name, *_, chain = view["atoms"][0]
    card = Card(selector, target.entry_id, target.chain, chain=chain, sha256=view["sha256"])
    item = card.bind(Evidence(
        "Marked in file", "Reviewed test evidence.", patch=HotspotPatch(chain, ((number, (name,)),)),
    ))
    assert item.choice_id
    preview._update(replace(card, evidence=(item,)))
    return item.choice_id, f"{view['view_id']}|{serial}"


def test_stale_evidence_retries_before_freezing_valid_browser_picks(tmp_path, monkeypatch):
    raw = gzip.decompress(_REFERENCE.read_bytes())
    paths = [tmp_path / "protein_1YCR_A.cif", tmp_path / "protein_1YCR_B.cif"]
    for path in paths:
        path.write_bytes(raw)
    targets = [
        StructureOption("protein", "Q00987", "1YCR", "A", "Human MDM2", False, "rcsb"),
        StructureOption("protein", "P04637", "1YCR", "B", "Human p53", False, "rcsb"),
    ]
    preview = HotspotPreview(targets, paths, "protein")
    monkeypatch.setattr(preview, "start", lambda: None)
    a, b = (structure_selector(target) for target in targets)
    stale, stale_pick = _issued_evidence(preview, targets[0])
    valid, pick = _issued_evidence(preview, targets[1])
    paths[0].write_bytes(raw + b"\n# modified after the evidence was issued\n")
    attempts = []

    def exchange(page):
        attempts.append(page)
        fields = {
            "accept": ["yes"], "generate_with": ["original"], "local_workers": ["custom"],
            "local_workers_custom": ["7"], f"hotspot_site_{b}": [valid],
            f"hotspot_pick_use_{b}": ["yes"], f"hotspot_pick_{b}": [pick],
        }
        if len(attempts) == 1:
            return {
                **fields, "generations_per_structure": ["7"],
                f"hotspot_site_{a}": [stale], f"hotspot_pick_{a}": [stale_pick],
            }
        assert not preview._stop.is_set()
        rejected_card = page.partition(f'data-hotspot-selector="{a}"')[2].partition("</article>")[0]
        assert "input file changed" in rejected_card
        assert "No jobs were written" in rejected_card and "Review the current evidence" in rejected_card
        assert stale not in rejected_card and stale_pick not in rejected_card
        assert f'value="{valid}" checked' in page
        assert pick in page and 'name="local_workers_custom" min="1" step="1" value="7"' in page
        retry_count = re.search(r'<input\b[^>]*\bname="generations_per_structure"[^>]*>', page)
        assert retry_count is not None and 'value="7"' in retry_count[0]
        assert not list(tmp_path.glob("*.job.json"))
        return fields

    panel = OptionPanel(exchange)
    accepted, _, model, workers, choices, _ = panel.confirm_inference(2, preview=preview, modified="checkpoint.pt")
    assert accepted and model == "original" and workers.local == 7 and len(attempts) == 2
    assert panel.generations_per_structure == 7
    assert set(choices) == {b}
    _, evidence = validate_choices(targets[1], paths[1], preview.snapshot()[b], choices[b])
    assert {item.source for item in evidence} == {"Marked in file", "Picked in 3D viewer"}


@pytest.mark.parametrize("use_draft", [False, True])
@pytest.mark.parametrize("duplicate", [False, True], ids=["malformed-choice", "duplicate-choice"])
def test_retry_preserves_a_same_card_draft_and_its_explicit_opt_in(tmp_path, monkeypatch, use_draft, duplicate):
    target = StructureOption("protein", "P04637", "1YCR", "B", "Human p53", False, "rcsb")
    path = tmp_path / "protein_1YCR_B.cif"
    path.write_bytes(gzip.decompress(_REFERENCE.read_bytes()))
    preview = HotspotPreview([target], [path], "protein")
    monkeypatch.setattr(preview, "start", lambda: None)
    selector = structure_selector(target)
    valid, draft = _issued_evidence(preview, target)
    fields = {"accept": ["yes"], f"hotspot_pick_{selector}": [draft]}
    if use_draft:
        fields[f"hotspot_pick_use_{selector}"] = ["yes"]
    pages = []

    def exchange(page):
        pages.append(page)
        if len(pages) == 1:
            bad = [valid, valid] if duplicate else ["obsolete-choice-format"]
            return {**fields, f"hotspot_site_{selector}": bad}
        assert "No jobs were written" in page and draft in page
        assert ("more than once" if duplicate else "CHOICE_ID") in page
        assert f'value="{valid}" checked' not in page
        assert (f'name="hotspot_pick_use_{selector}" value="yes" data-picker-use checked' in page) == use_draft
        assert ("Opted in" if use_draft else "Draft") in page
        return fields

    accepted, _, _, _, choices, _ = OptionPanel(exchange).confirm_inference(1, preview=preview)
    assert len(pages) == 2 and accepted
    assert set(choices) == ({selector} if use_draft else set())
    assert not list(tmp_path.glob("*.job.json"))


@pytest.mark.parametrize("manual", [False, True])
def test_hotspot_exclusion_shares_the_top_ribbon_controls_and_remains_available_when_closed(manual):
    cards = [Card(chain, "fixture", chain) for chain in ("A", "B")]
    html = _render_hotspot_cards(cards, "token", revision=0, manual=manual)
    assert html.count('name="hotspot_none"') == len(cards)
    for card in cards:
        article = html.partition(f'data-hotspot-selector="{card.selector}"')[2].partition("</article>")[0]
        strip = article.partition('<div class="hotspot-picker-display">')[2].partition("</div>")[0]
        assert f'name="hotspot_none" value="{card.selector}"> Generate without hotspots' in strip
        assert 'data-picker-ribbons' in strip and 'Show protein ribbons' in strip
        assert '<button type="button" data-picker-atomic aria-pressed="false" hidden>Alternate Display</button>' in strip
        assert article.index('data-picker-atomic ') < article.index('class="hotspot-picker-stage"')
        assert article.index('name="hotspot_none"') < article.index("<details") < article.index("data-hotspot-evidence")


@pytest.mark.parametrize("confirmed", [False, True])
def test_model_choice_follows_inference_confirmation(confirmed):
    html = render_inference(2, confirmed=confirmed)
    controls = html.split('name="accept"', 1)[1].split('name="generate_with"', 1)[0]
    assert "<h3>Generate with</h3>" in controls
    assert "<details" not in controls and "<output" not in controls
    assert 'name="generate_with" value="original"' in html
    assert 'name="generate_with" value="modified"' in html
    assert 'type="checkbox" name="accept"' not in html
    assert "Run inference on" not in html


@pytest.mark.parametrize("manual", [False, True])
def test_each_structure_has_a_labelled_count_outside_the_replaceable_evidence(manual):
    cards = [Card(chain, "shared-id", chain) for chain in ("A", "B")]
    page = render_inference(2, hotspot_cards=cards, hotspots="example" if manual else None, generations_per_structure=7)
    assert 'type="hidden" name="accept" value="count"' in page
    assert page.count('<input type="text" id="generation-count-') == 2
    assert len(re.findall(r'<input [^>]*name="generations_per_structure"', page)) == 1
    for index, card in enumerate(cards, 1):
        article = page.partition(f'data-hotspot-selector="{card.selector}"')[2].partition("</article>")[0]
        field_id = f"generation-count-{index}"
        assert f'id="structure-title-{index}">shared-id · Chain {card.requested_chain}</h3>' in article
        assert f'for="{field_id}">Generations per structure</label>' in article
        assert f'aria-labelledby="{field_id}-label structure-title-{index}"' in article
        assert f'aria-describedby="{field_id}-note"' in article
        assert 'value="7" required' in article
        assert "Each of the 2 selected structures is generated this many times. 0 skips all." in article
        assert article.index(f'id="{field_id}"') < article.index("<details") < article.index("data-hotspot-evidence")


@pytest.mark.parametrize("value", ["0", "000"])
def test_zero_keeps_downloads_without_applying_any_draft(value):
    panel = OptionPanel(lambda _: {
        "accept": ["count"], "generations_per_structure": [value], "hotspot_pick_use_unavailable": ["yes"],
    })
    accepted, start, _, _, choices, without = panel.confirm_inference(2, confirmed=True)
    assert not accepted and not start and not choices and not without
    assert panel.generations_per_structure == 0


@pytest.mark.parametrize("values", [None, [""], ["-1"], ["1.5"], ["2", "3"]])
def test_count_confirmation_requires_one_valid_value(values):
    posted = {"accept": ["count"]}
    if values is not None:
        posted["generations_per_structure"] = values
    with pytest.raises(ValueError, match="zero or a positive whole number"):
        OptionPanel(lambda _: posted).confirm_inference(2)


def test_count_confirmation_preserves_a_positive_count():
    panel = OptionPanel(lambda _: {"accept": ["count"], "generations_per_structure": ["4"]})
    assert panel.confirm_inference(2)[:2] == (True, True)
    assert panel.generations_per_structure == 4


@pytest.mark.parametrize("posted_count, expected", [(None, 1), ("7", 7)], ids=["default", "changed"])
def test_inference_confirmation_accepts_generations_per_structure(posted_count, expected):
    def exchange(page):
        field = re.search(r'<input\b[^>]*\bname="generations_per_structure"[^>]*>', page)
        assert field is not None
        assert 'inputmode="numeric"' in field[0] and 'value="1"' in field[0]
        fields = {"accept": ["yes"]}
        if posted_count is not None:
            fields["generations_per_structure"] = [posted_count]
        return fields

    panel = OptionPanel(exchange)
    accepted, start, _, _, _, _ = panel.confirm_inference(2)
    assert accepted and start
    assert panel.generations_per_structure == expected


@pytest.mark.parametrize("posted_count", [[""], ["0"], ["-1"], ["1.5"], ["2", "3"]])
def test_inference_confirmation_rejects_invalid_generations_per_structure(posted_count):
    panel = OptionPanel(lambda page: {"accept": ["yes"], "generations_per_structure": posted_count})
    with pytest.raises(ValueError, match="Generations per structure must be a positive whole number"):
        panel.confirm_inference(2)


def test_batch_markup_offers_only_one_complete_study_choice_and_starts_unchecked():
    def card_with_sites(selector, status, sites):
        card = Card(selector, "1YCR", "B", status=status, chain="B", sha256="d" * 64)
        patch = HotspotPatch("B", ((1, ("CA",)),))
        annotation = card.bind(Evidence("Marked in this file", "Fixture annotation.", patch=patch))
        studies = [
            card.bind(Evidence(
                "Supported by a study", "Fixture passage.", Citation("Fixture study", "https://example.org/study"),
                patch, site=f"Fixture site {index}",
            ))
            for index in range(sites)
        ]
        return replace(card, evidence=(annotation, *studies))

    eligible = card_with_sites("one", "Choices available", 1)
    cards = [
        eligible,
        card_with_sites("ambiguous", "Choices available", 2),
        card_with_sites("file-only", "Choices available", 0),
        card_with_sites("incomplete", "Search incomplete", 1),
    ]
    html = _render_hotspot_cards(cards, "token", revision=4, manual=False)
    marked = re.findall(r"<input [^>]*data-hotspot-recommended[^>]*>", html)
    assert len(marked) == 1 and f'value="{eligible.evidence[1].choice_id}"' in marked[0]
    assert 'type="checkbox"' in marked[0] and " checked" not in marked[0]
    assert re.search(r'<button type="button"[^>]*data-hotspot-select-recommended', html)
    assert 'data-hotspot-select-recommended aria-pressed="false"' in html
    assert "data-hotspot-clear-recommended hidden" in html
    assert 'data-picker-show-all aria-pressed="false">Show all structures (4)' in html
    assert html.count("data-picker-evidence-toggle") == len(cards)
    assert html.count("data-hotspot-card-status") == len(cards)
    assert html.count('data-hotspot-outcome="recommended"') == 1
    assert 'data-hotspot-outcome="choose_site"' in html
    assert 'data-hotspot-outcome="incomplete"' in html
    editable = re.findall(r'data-hotspot-edit="([^"]+)" data-edit-recommended', html)
    assert [json.loads(unescape(site)) for site in editable] == [{
        "sha256": eligible.sha256,
        "chain": "B",
        "choice": eligible.evidence[1].choice_id,
        "positions": [{"label_seq_id": 1, "label_atom_ids": ["CA"]}],
    }]
    assert cards[1].recommendation["reason"] in html and cards[2].recommendation["reason"] in html
    manual = _render_hotspot_cards(cards, "token", revision=4, manual=True)
    assert "data-hotspot-recommended" not in manual and "data-hotspot-select-recommended" not in manual
    assert "data-hotspot-declined" not in manual
    assert "data-hotspot-outcome" not in manual and "data-hotspot-card-status" not in manual
    assert "data-hotspot-edit" not in manual and "data-picker-edit-recommended" not in manual
    assert "data-picker-show-all" in manual


def test_primary_reference_marks_only_the_first_matching_link_on_a_review_card():
    primary = Citation("Deposited paper", "https://example.org/primary")
    supplement = Citation("Supplement", "https://example.org/supplement")
    card = Card(
        "review", "fixture", "A", status="Bibliographic review only", sha256="f" * 64,
        evidence=(
            Evidence("Cited in this file", "Additional reference.", supplement),
            Evidence("For review", "The archive's primary citation.", replace(primary, title="Archive record")),
            Evidence("Cited in this file", "Also listed in the file.", primary),
        ),
        primary_reference=primary,
    )
    html = _render_hotspot_cards([card], "token", revision=1, manual=False)
    assert html.count("Primary reference") == 1
    assert "Archive record</a> · <small>Primary reference</small>" in html
    assert html.count("data-citation-review") == 2
    assert "data-hotspot-recommended" not in html and "data-hotspot-choice" not in html
    assert "data-picker-show-all" not in html and "data-hotspot-edit" not in html
    unmarked = _render_hotspot_cards([replace(card, primary_reference=None)], "token", revision=1, manual=False)
    assert "Primary reference" not in unmarked and unmarked.count("data-citation-review") == 2


def test_reference_and_annotation_highlights_are_scoped_form_neutral_controls():
    card = Card("target", "6YZC", "A", status="Choices available", chain="A", sha256="d" * 64)
    patch = HotspotPatch("A", ((205, ("O",)),))
    interface = {"reference_entry": "4Y0Y", "reference_chain": "A", "reference_partner_chain": "B",
                 "partner": "BPTI", "assay_subject": "Variants of the inhibitor",
                 "positions": [{"comp_id": "VAL", "auth_seq_id": 227, "label_seq_id": 205, "label_atom_id": "O",
                                "reference_auth_seq_id": 225, "reference_label_seq_id": 205,
                                "reference_partner_atom": "LYS 15 NZ", "reference_water": "E 511 O"}]}
    site = card.bind(Evidence("Reference-complex interface", "A water-mediated contact.", patch=patch,
                              site="Reviewed pocket", reference_interface=interface))
    note = Evidence("Study annotation", "Two measured positions.", inspection_positions=(20, 45))
    html = _render_hotspot_cards([replace(card, evidence=(site, note))], "token", revision=1, manual=False)
    assert 'href="https://www.rcsb.org/structure/4Y0Y"' in html
    assert "BPTI on chain B" in html and "Variants of the inhibitor" in html and "VAL 227 → 205" in html
    assert "225 → 205" in html and "LYS 15 NZ via water E 511 O" in html
    buttons = re.findall(r'<button type="button" data-hotspot-highlight="([^"]+)">([^<]+)</button>', html)
    assert [text for _, text in buttons] == ["Inspect in 3D", "Inspect CIF residue 20 in 3D", "Inspect CIF residue 45 in 3D"]
    highlights = [json.loads(unescape(data)) for data, _ in buttons]
    assert all(h["chain"] == "A" and h["sha256"] == card.sha256 for h in highlights)
    assert [h["positions"] for h in highlights] == [
        [{"label_seq_id": 205, "label_atom_ids": ["O"]}],
        [{"label_seq_id": 20, "label_atom_ids": ["CA"]}],
        [{"label_seq_id": 45, "label_atom_ids": ["CA"]}],
    ]
    choices = re.findall(r"<input [^>]*data-hotspot-choice[^>]*>", html)
    assert len(choices) == 1 and site.choice_id in choices[0] and " checked" not in choices[0]


def test_protein_search_displays_construct_coverage_and_reports_an_unavailable_search_once():
    protein = ProteinSearch(("A",), "P0DMV8", "Homo sapiens", ((1, 90), (124, 380)),
                            SearchCoverage(37, 8, 7), problem="One PubMed record was unavailable",
                            name="HSP72", query='"HSP72"[Title] AND "Homo sapiens"')
    card = Card("target", "7GY4", "A", status="Searching", chain="A", protein_searches=(protein,),
                discovery_problem=protein.problem)
    html = _render_hotspot_cards([card], "token", revision=1, manual=False)
    assert "HSP72 · P0DMV8 · Homo sapiens · UniProt residues in this construct 1–90, 124–380" in html
    assert "https://pubmed.ncbi.nlm.nih.gov/?" + urlencode({"term": protein.query}) in html
    assert "37 matched · Valid IDs 8 · Usable records 7" in html
    assert html.count(protein.problem) == 1
    missing = replace(protein, coverage=None, problem="Protein search timed out")
    html = _render_hotspot_cards([replace(card, discovery_problem=None, protein_searches=(missing,))], "t",
                                 revision=2, manual=False)
    assert "Search incomplete" in html and missing.problem in html and "0 matched" not in html


def test_declined_choice_survives_correction_only_on_the_card_that_issued_it(tmp_path, monkeypatch):
    targets = [
        StructureOption("protein", "Q00987", "1YCR", "A", "Human MDM2", False, "rcsb"),
        StructureOption("protein", "P04637", "1YCR", "B", "Human p53", False, "rcsb"),
    ]
    paths = [tmp_path / f"protein_1YCR_{target.chain}.cif" for target in targets]
    raw = gzip.decompress(_REFERENCE.read_bytes())
    for path in paths:
        path.write_bytes(raw)
    preview = HotspotPreview(targets, paths, "protein")
    monkeypatch.setattr(preview, "start", lambda: None)
    a, b = map(structure_selector, targets)
    declined, _ = _issued_evidence(preview, targets[0])
    other, _ = _issued_evidence(preview, targets[1])
    pages = []

    def exchange(page):
        pages.append(page)
        if len(pages) == 1:
            # An opted-in picker with no draft forces a recoverable correction.
            return {
                "accept": ["yes"], f"hotspot_pick_use_{b}": ["yes"],
                "hotspot_none": [a],
                f"hotspot_declined_{a}": [f"{declined} {other} unknown"],
                f"hotspot_declined_{b}": [declined],
            }
        assert f'name="hotspot_declined_{a}" data-hotspot-declined value="{declined}"' in page
        assert f'name="hotspot_declined_{b}" data-hotspot-declined value=""' in page
        assert f'name="hotspot_none" value="{a}" checked' in page
        assert f'name="hotspot_none" value="{b}" checked' not in page
        return {"accept": ["yes"]}

    accepted, _, _, _, choices, _ = OptionPanel(exchange).confirm_inference(2, preview=preview)
    assert accepted and len(pages) == 2 and choices == {}


def test_browser_rejects_retired_or_missing_confirmation_tokens():
    opened = threading.Event()
    addresses = []
    decisions = []

    def opener(url):
        addresses.append(url)
        opened.set()

    session = BrowserSession(opener=opener)
    panel = OptionPanel()
    panel._session = session

    def ask_twice():
        try:
            decisions.append(panel.confirm_inference(1)[0])
            decisions.append(panel.confirm_inference(1)[0])
        finally:
            session.close()

    worker = threading.Thread(target=ask_twice, daemon=True)
    worker.start()

    def token(page: str) -> str:
        field = re.search(r'name="__inference_confirmation" value="([0-9a-f]{32})"', page)
        assert field is not None
        return field[1]

    def post(fields):
        request = Request(addresses[0], data=urlencode(fields).encode())
        with urlopen(request, timeout=5) as reply:
            return reply.read().decode()

    try:
        assert opened.wait(5)
        with urlopen(addresses[0], timeout=5) as reply:
            first = token(reply.read().decode())
        current = token(post({"__inference_confirmation": first}))
        assert current != first
        assert token(post({"accept": "yes", "__inference_confirmation": first})) == current
        assert token(post({"accept": "yes"})) == current
        assert decisions == [False]
        post({"accept": "yes", "__inference_confirmation": current})
        assert decisions == [False, True]
    finally:
        worker.join(timeout=6)
        if worker.is_alive():
            session.close()
    assert not worker.is_alive()
