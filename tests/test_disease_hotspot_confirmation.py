"""Regression coverage for recoverable, card-scoped hotspot confirmation errors."""

import gzip
import re
import threading
from dataclasses import replace
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pytest

from rfproteina.disease.hotspot_preview import Card, Evidence, HotspotPreview, validate_choices
from rfproteina.disease.hotspots import HotspotPatch
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import BrowserSession, OptionPanel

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
            return {**fields, f"hotspot_site_{a}": [stale], f"hotspot_pick_{a}": [stale_pick]}
        assert not preview._stop.is_set()
        rejected_card = page.partition(f'data-hotspot-selector="{a}"')[2].partition("</article>")[0]
        assert "input file changed" in rejected_card
        assert "No jobs were written" in rejected_card and "Review the current evidence" in rejected_card
        assert stale not in rejected_card and stale_pick not in rejected_card
        assert f'value="{valid}" checked' in page
        assert pick in page and 'name="local_workers_custom" min="1" step="1" value="7"' in page
        assert not list(tmp_path.glob("*.job.json"))
        return fields

    accepted, _, model, workers, choices, _ = OptionPanel(exchange).confirm_inference(
        2, preview=preview, modified="checkpoint.pt",
    )
    assert accepted and model == "original" and workers.local == 7 and len(attempts) == 2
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
