"""A completed PDF stays available only for the browser run that produced it."""

import re
import urllib.error
import urllib.request

import pytest

from rfproteina.disease.ui import BrowserSession, OptionPanel

_PDF = b"%PDF-1.7\n%\xff\xfe\x00\x80\n%%EOF\n"


def _links(page):
    return re.findall(r'href="(/structure/report/[0-9a-f]+)" download="([^"]+)"', page)


def test_report_download_is_binary_and_scoped_to_one_browser_run(tmp_path, monkeypatch):
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    panel = OptionPanel()
    session = BrowserSession(opener=lambda _: None)
    panel._session = session
    panel.note_generation_report('private\\source/run"\r\nX-Extra: injected.pdf', _PDF)
    page = session.done_page()
    assert "Download generation report (PDF)" in page
    assert "Return to the terminal." not in page
    assert "private" not in page and "%PDF-" not in page
    [(path, name)] = _links(page)
    assert name == "run_X-Extra_injected.pdf"
    token = path.rsplit("/", 1)[1]
    assert session.structure_bytes(token) is None
    assert BrowserSession().generation_report(token) is None

    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    session._ensure()
    try:
        base = f"http://127.0.0.1:{session._server.server_address[1]}"

        def missing(route):
            with pytest.raises(urllib.error.HTTPError) as error:
                opener.open(base + route, timeout=5)
            with error.value as response:
                assert response.code == 404
                assert response.headers["Cache-Control"] == "no-store"

        with opener.open(base + path, timeout=5) as response:
            assert response.headers.get_content_type() == "application/pdf"
            assert response.headers.get_content_disposition() == "attachment"
            assert response.headers.get_filename() == name
            assert "X-Extra" not in response.headers
            assert response.headers["Cache-Control"] == "no-store"
            assert int(response.headers["Content-Length"]) == len(_PDF)
            assert response.read() == _PDF
        missing("/structure/report/unknown")
        missing("/structure/report/" + session.token_for_text("data_test"))
        missing("/structure/" + token)
        panel.prepare_saved_start()
        assert not _links(session.done_page())
        missing(path)
    finally:
        session.mark_sent()
        panel.close()


def test_report_links_survive_results_actions_and_expire_on_restart(tmp_path, monkeypatch):
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    panel = OptionPanel()
    session = BrowserSession()
    panel._session = session
    panel.note_generation_report("empty.pdf", b"")
    assert not _links(session.done_page())
    panel.note_generation_report("../first.pdf", _PDF)
    panel.note_generation_report(".../", _PDF)
    links = _links(session.done_page())
    assert [name for _, name in links] == ["first.pdf", "generation-report.pdf"]
    assert links[0][0] != links[1][0]
    session.note_result("Done")
    session.note_closing(["Screening finished."])
    assert _links(session.done_page()) == links
    panel.prepare_fresh_start()
    assert not _links(session.done_page())
    for path, _ in links:
        assert session.generation_report(path.rsplit("/", 1)[1]) is None
