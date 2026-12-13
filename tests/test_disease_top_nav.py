"""Panel navigation stays visible without offering an unsafe replay."""

from __future__ import annotations

import re

import pytest

from rfproteina.disease import cli, ui
from rfproteina.disease.ui import BrowserSession, OptionForm, OptionPanel, _page, render_options, with_nav


def _buttons(page: str) -> list[str]:
    nav = '<nav class="step-nav" aria-label="Panel steps">'
    assert page.count(nav) == 1
    assert page.index('class="title-row"') < page.index(nav) < page.index("section", page.index("<form "))
    controls = page.split(nav, 1)[1].split("</nav>", 1)[0]
    buttons = re.findall(r"<button .*?</button>", controls)
    assert [re.sub("<[^>]+>", "", button) for button in buttons] == ["Back", "Forward"]
    return buttons


@pytest.mark.parametrize("back", [False, True])
@pytest.mark.parametrize("forward", [False, True])
def test_title_row_offers_only_available_moves(back: bool, forward: bool) -> None:
    page = with_nav(_page("Step", '<section><input required></section>', "Continue"), back=back, forward=forward)
    previous, following = _buttons(page)
    for button, enabled, name in ((previous, back, "back"), (following, forward, "forward")):
        if enabled:
            assert 'type="submit"' in button
            assert f'name="__nav" value="{name}" formnovalidate' in button
            assert "disabled" not in button
        else:
            assert 'type="button"' in button and "disabled" in button
            assert "name=" not in button and "value=" not in button
    assert page[page.rindex('<button type="submit"'):].startswith('<button type="submit">Continue</button>')


def test_standalone_landing_results_and_sealed_steps_show_disabled_navigation() -> None:
    shown = []
    panel = OptionPanel(lambda page: shown.append(page) or {})
    page = _page("Review", "<section>Review</section>", "Continue")
    panel.ask(page)
    panel.ask(page)
    assert 'value="back"' in _buttons(shown[-1])[0]
    panel.seal()
    panel.ask(page)
    for html in (render_options(OptionForm()), BrowserSession().done_page(), shown[0], shown[-1]):
        for button in _buttons(html):
            assert "disabled" in button
            assert "__nav" not in button


def test_refresh_without_saved_step_shows_uploads_without_reading_old_reports(monkeypatch) -> None:
    monkeypatch.setattr(ui, "_screen_readout", lambda _: pytest.fail("Unexpected report scan during reload"))
    page = ui._main_page()
    assert 'name="target_structure"' in page and 'name="structures_csv"' in page
    assert all("disabled" in button for button in _buttons(page))


def test_back_from_confirmation_reuses_files_and_keeps_rows_without_hotspots(tmp_path, monkeypatch) -> None:
    """Back edits the current checklist without repeating a search, confirmation or download."""
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    csv = tmp_path / "structures.csv"
    csv.write_text("ID\n1EMA\nAF-P42212-F1\nP69905\n", encoding="utf-8")
    out, downloads = tmp_path / "work", tmp_path / "downloads"
    fetched, steps, prepared = [], [], []
    working = out / "protein_1EMA_A.cif"
    reviewed = b"data_reviewed\n#\n"

    def exchange(page):
        # The shared script references inputs from other pages too.
        page = page.partition("</form>")[0]
        if 'name="binder_kind"' in page:
            assert not steps
            steps.append("landing")
            return {
                "structures_csv": [str(csv)], "binder_kind": ["protein"],
                "out_dir": [str(out)], "download_dir": [str(downloads)],
            }
        if 'type="checkbox" name="pick"' in page:
            if steps == ["landing"]:
                steps.append("choose")
                return {"pick": ["1", "2"]}
            assert not prepared
            assert 'name="__nav" value="forward"' in page
            assert 'name="accept"' not in page
            assert re.findall(r'name="pick" value="(\d+)" checked', page) == ["1", "2"]
            if steps[-1] == "back":
                steps.append("empty")
                return {}
            assert "Select at least one structure" in page
            steps.append("revise")
            return {"__nav": ["forward"], "pick": ["1", "3"]}
        assert 'name="generate_with"' in page and not prepared
        assert 'name="__nav" value="review_selection" formnovalidate>Back to structures' in page
        keys = re.findall(r'name="hotspot_none" value="([^"]+)"', page)
        assert len(keys) == 2
        fields = {"accept": ["count"], "generations_per_structure": ["3"], "hotspot_none": keys}
        if steps[-1] == "choose":
            working.write_bytes(reviewed)
            steps.append("back")
            return {**fields, "__nav": ["review_selection"]}
        assert working.read_bytes() == reviewed
        assert f'name="hotspot_none" value="{keys[0]}" checked' in page
        assert f'name="hotspot_none" value="{keys[1]}" checked' not in page
        assert re.search(r'name="generations_per_structure"[^>]*value="3"', page)
        steps.append("confirm")
        return fields

    def download(row):
        fetched.append(row.entry_id)
        return b"data_original\n#\n"

    def capture_batch(files, rows, *args, **kwargs):
        assert steps[-1] == "confirm"
        assert not kwargs["hotspot_choices"] and not kwargs["hotspots"]
        assert files[0].read_bytes() == reviewed
        prepared.extend(row.entry_id for row in rows)
        return []

    def unexpected(*args, **kwargs):
        pytest.fail("Unexpected external lookup or launch")

    monkeypatch.setattr(cli, "_write_jobs", capture_batch)
    result = cli.main(
        ["--ui"], exchange=exchange, fetch=download, runner=unexpected, post=unexpected,
        get=unexpected, read_json=unexpected, read_line=unexpected,
    )
    assert result == 0
    assert steps == ["landing", "choose", "back", "empty", "revise", "confirm"]
    assert fetched == ["1EMA", "AF-P42212-F1", "AF-P69905-F1"]
    assert prepared == ["1EMA", "AF-P69905-F1"]
    assert (downloads / working.name).read_bytes() == b"data_original\n#\n"
