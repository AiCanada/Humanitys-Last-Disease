"""Confirmation polling and the lifetime of session-bound evidence responses."""

import json
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from urllib.error import HTTPError
from urllib.request import urlopen

import pytest

from rfproteina.disease import ui
from rfproteina.disease.hotspot_preview import Card, HotspotPreview


def test_evidence_is_rendered_on_demand_and_cached_across_tabs(monkeypatch):
    model = HotspotPreview([], [], "protein")
    first = Card("first", "1YCR", "A")
    second = Card("second", "1YCR", "B")
    model._update(first)
    model._update(second)
    snapshots = []
    rendered = []
    snapshot = model.snapshot_with_revision
    render = ui._render_hotspot_evidence

    def counted_snapshot():
        snapshots.append(True)
        return snapshot()

    def counted_render(card, **kwargs):
        rendered.append(card.selector)
        return render(card, **kwargs)

    monkeypatch.setattr(model, "snapshot_with_revision", counted_snapshot)
    monkeypatch.setattr(ui, "_render_hotspot_evidence", counted_render)
    session = ui.BrowserSession()
    session.set_hotspot_preview(model, "current")
    session._ensure()
    base = f"http://127.0.0.1:{session._server.server_port}"
    evidence_path = "/structure/hotspot-evidence/current"

    def get(path):
        with urlopen(base + path, timeout=5) as response:
            assert response.headers.get_content_type() == "application/json"
            assert response.headers["Cache-Control"] == "no-store"
            return json.load(response)

    try:
        assert get("/progress")["hotspots"] == {"token": "current", "revision": 2}
        assert not snapshots and not rendered
        with ThreadPoolExecutor(max_workers=4) as pool:
            pages = list(pool.map(get, [evidence_path] * 4))
        assert all(page == pages[0] for page in pages)
        assert pages[0]["token"] == "current" and pages[0]["revision"] == 2
        assert set(pages[0]["cards"]) == {"first", "second"}
        assert len(snapshots) == 1 and rendered == ["first", "second"]

        model._update(replace(first, explanation="New & reviewed"))
        assert get("/progress")["hotspots"]["revision"] == 3
        update = get(evidence_path)
        assert update["revision"] == 3 and "New &amp; reviewed" in update["cards"]["first"]
        assert update["cards"]["second"] == pages[0]["cards"]["second"]
        assert len(snapshots) == 2 and rendered == ["first", "second", "first"]

        session.set_hotspot_preview(None)
        assert "hotspots" not in get("/progress")
        for path in (evidence_path, "/structure/hotspot-evidence/unknown"):
            with pytest.raises(HTTPError) as error:
                get(path)
            assert error.value.code == 404
            error.value.close()
    finally:
        session.mark_sent()
        session.close()


def test_evidence_render_cannot_block_polling_or_publish_after_replacement(monkeypatch):
    entered = threading.Event()
    release = threading.Event()
    model = HotspotPreview([], [], "protein")
    model._update(Card("old-card", "1YCR", "A"))
    session = ui.BrowserSession()
    session.set_hotspot_preview(model, "old")
    render = ui._render_hotspot_evidence

    def slow_render(card, **kwargs):
        entered.set()
        assert release.wait(5)
        return render(card, **kwargs)

    monkeypatch.setattr(ui, "_render_hotspot_evidence", slow_render)
    with ThreadPoolExecutor(max_workers=2) as pool:
        pending = pool.submit(session.hotspot_evidence, "old")
        try:
            assert entered.wait(5)
            assert pool.submit(session.progress).result(timeout=3)["hotspots"]["revision"] == 1
            replacement = HotspotPreview([], [], "protein")
            session.set_hotspot_preview(replacement, "new")
            fresh = json.loads(session.hotspot_evidence("new"))
            assert fresh == {"token": "new", "revision": 0, "cards": {}}
        finally:
            release.set()
        assert pending.result(timeout=5) is None
    assert session.hotspot_evidence("old") is None


def test_initial_html_revision_identifies_the_snapshot_actually_rendered(monkeypatch):
    model = HotspotPreview([], [], "protein")
    card = Card("first", "1YCR", "A", explanation="Initial evidence")
    model._update(card)
    snapshot = model.snapshot_with_revision

    def concurrent_update():
        current = snapshot()
        model._update(replace(card, explanation="Later evidence"))
        return current

    monkeypatch.setattr(model, "start", lambda: None)
    monkeypatch.setattr(model, "snapshot_with_revision", concurrent_update)
    pages = []

    def exchange(page):
        pages.append(page)
        return {}

    ui.OptionPanel(exchange).confirm_inference(1, preview=model)
    assert 'data-hotspot-revision="1"' in pages[0]
    assert "Initial evidence" in pages[0] and "Later evidence" not in pages[0]
    assert model.revision == 2
