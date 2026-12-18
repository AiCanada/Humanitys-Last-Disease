"""Regression checks for the panel's directory browser and HTTP responses."""

from http.client import HTTPConnection
from io import BytesIO
from pathlib import Path

import pytest

from rfproteina.disease import screen, ui


def test_multipart_short_reads_preserve_binary_and_repeated_fields(tmp_path):
    payload = bytes(range(256)) * 512 + b"\r\n"
    raw = (
        b'--xyz\r\nContent-Disposition: form-data; name="label"\r\n\r\ncaf\xc3\xa9\r\n'
        b'--xyz\r\nContent-Disposition: form-data; name="label"\r\n\r\n\r\n'
        b'--xyz\r\nContent-Disposition: form-data; name="file"; filename="data.bin"\r\n'
        b"Content-Type: application/octet-stream\r\n\r\n" + payload + b"\r\n--xyz--\r\n"
    )

    class ShortReader(BytesIO):
        def read(self, size=-1):
            assert 0 < size <= 64 * 1024
            # Split the headers, a multibyte character and CRLF across reads.
            return super().read(min(size, 1 if self.tell() < 256 else 997))

    reader = ShortReader(raw + b"next request")
    fields = ui._read_submission(reader, len(raw), "multipart/form-data; boundary=xyz", tmp_path)
    assert reader.tell() == len(raw)
    assert fields["label"] == ["café", ""]
    assert Path(fields["file"][0]).read_bytes() == payload


def test_urlencoded_form_stops_at_declared_length():
    raw = b"label=a+b&label=&value=%2B"
    reader = BytesIO(raw + b"&other=ignored")
    fields = ui._read_submission(reader, len(raw), "application/x-www-form-urlencoded", None)
    assert fields == {"label": ["a b", ""], "value": ["+"]}
    assert reader.read() == b"&other=ignored"


def test_history_walk_skips_plain_file_link_checks_and_keeps_read_errors(tmp_path, monkeypatch):
    for folder in ("z", "a", "a/inner", "blocked", "node_modules", ".git"):
        (tmp_path / folder).mkdir()
    for i in range(32):
        (tmp_path / "a" / f"{i}.txt").touch()
    scan = screen.os.scandir
    blocked = tmp_path / "blocked"
    error = PermissionError("unreadable")

    def guarded_scan(path):
        if path == blocked:
            raise error
        return scan(path)

    checked = []
    errors = []
    monkeypatch.setattr(screen.os, "scandir", guarded_scan)
    monkeypatch.setattr(screen, "_is_linked_dir", checked.append)
    rows = list(screen.walk_for_screens(tmp_path, on_error=errors.append))
    assert [path.relative_to(tmp_path).as_posix() for path, _ in rows] == ["a", "a/inner", "z"]
    assert set(rows[0][1]) == {f"{i}.txt" for i in range(32)}
    assert checked == [] and errors == [error]


def test_directory_page_checks_only_visible_rows_and_rechecks_on_refresh(tmp_path, monkeypatch):
    (tmp_path / "Folder").mkdir()
    for name in ("b", "A", "denied", "z"):
        (tmp_path / name).touch()
    checked = []
    original = Path.is_dir

    def check(path):
        if path.parent == tmp_path:
            checked.append(path.name)
            if path.name == "denied":
                raise PermissionError
        return original(path)

    monkeypatch.setattr(Path, "is_dir", check)
    directory = str(tmp_path)
    assert ui.list_output_entries(directory, limit=2) == (
        ("parent", str(tmp_path.parent)),
        ("dir", str(tmp_path / "Folder")),
        ("file", str(tmp_path / "A")),
    )
    assert checked == ["Folder", "A"]
    (tmp_path / "A").unlink()
    (tmp_path / "c").touch()
    assert [Path(path).name for _, path in ui.list_output_entries(directory)[1:]] == ["Folder", "b", "c", "z"]
    monkeypatch.setattr(ui, "_SCAN_CAP", 2)
    assert len(ui.list_output_entries(directory)) <= 3


def test_directory_buttons_keep_resolved_targets_and_display_labels(tmp_path):
    folder = tmp_path / "Here"
    folder.mkdir()
    target = tmp_path / "Elsewhere"
    target.mkdir()
    document = target / "notes.txt"
    document.touch()
    try:
        (folder / "alias").symlink_to(target, target_is_directory=True)
        (folder / "alias.txt").symlink_to(document)
    except OSError as error:
        pytest.skip(f"Filesystem does not support links here ({error.errno})")
    rows = ui.list_output_entries(str(folder))
    assert rows[1:] == (("dir", str(target.resolve())), ("file", str(document.resolve())))
    buttons = ui._output_file_buttons(rows, str(document))
    assert buttons.count('aria-pressed="true"') == 1
    assert ui.display_directory(str(document)) in buttons
    assert ui.display_directory("/mnt/a/Folder/Item", already_resolved=True) == "A:/Folder/Item"
    assert ui.display_directory("//share/root", already_resolved=True) == "//share/root"


def test_search_preserves_directory_priority_case_folding_and_traversal_limits(tmp_path, monkeypatch):
    for name in ("zMATCH", "Match", "other", ".hidden", "node_modules"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "child-match").touch()
    for name in ("aMatch", "MATCH-file", "Straße", "unrelated"):
        (tmp_path / name).touch()
    directory = str(tmp_path)
    assert ui.list_output_entries(directory, " STRASSE ")[1:] == (("file", str(tmp_path / "Straße")),)
    expected = ["Match", "zMATCH", "aMatch", "MATCH-file"]
    all_matches = [Path(path) for _, path in ui.list_output_entries(directory, "match")[1:]]
    assert [p.name for p in all_matches[:4]] == expected
    assert {p.parent.name for p in all_matches[4:]} == {"zMATCH", "Match", "other"}
    assert len(ui.list_output_entries(directory, "match", limit=2)) == 3
    monkeypatch.setattr(ui, "_WALK_CAP", 1)
    assert [Path(p).name for _, p in ui.list_output_entries(directory, "match")[1:]] == expected


def test_panel_json_routes_reject_invalid_requests_before_dispatch():
    session = ui.BrowserSession(opener=lambda _: None)
    session._ensure()
    try:
        for route in ("edit", "sequence", "refine"):
            for query, body, headers, expected in (
                ("?unknown", b"{}", {}, 400),
                ("", b"", {"Content-Length": str(ui.MAX_EDIT_BYTES + 1)}, 413),
                ("", b"{}", {"Content-Type": "text/plain"}, 415),
                ("", b"{", {}, 400),
            ):
                client = HTTPConnection(*session._server.server_address, timeout=5)
                try:
                    path = f"/structure/{route}/absent{query}"
                    client.request("POST", path, body, {"Content-Type": "application/json", **headers})
                    reply = client.getresponse()
                    assert reply.status == expected and reply.read() == b""
                    assert reply.headers["Cache-Control"] == "no-store"
                finally:
                    client.close()
    finally:
        session.mark_sent()
        session.close()


def test_only_bundled_javascript_can_be_revalidated(monkeypatch):
    script = b"first bundle"
    monkeypatch.setattr(ui, "viewer_javascript", lambda: script)
    session = ui.BrowserSession(opener=lambda _: None)
    session._ensure()
    path = "/viewer/3dmol.js"

    def get(route, tag=""):
        client = HTTPConnection(*session._server.server_address, timeout=5)
        try:
            client.request("GET", route, headers={"If-None-Match": tag} if tag else {})
            response = client.getresponse()
            return response.status, response.headers, response.read()
        finally:
            client.close()

    try:
        status, headers, body = get(path)
        assert status == 200 and body == script
        assert headers["Cache-Control"] == "private, no-cache"
        tag = headers["ETag"]
        assert tag
        for match in (tag, f'"older", W/{tag}', "*"):
            status, headers, body = get(path, match)
            assert status == 304 and body == b""
            assert "Content-Length" not in headers
            assert headers["ETag"] == tag
        script = b"new bundle"
        status, headers, body = get(path, tag)
        assert status == 200 and body == script and headers["ETag"] != tag
        script = None
        status, headers, _ = get(path, "*")
        assert status == 404 and headers["Cache-Control"] == "no-store"
        session.remember("<form action='/'>private</form>")
        for route in ("/progress", "/step/0"):
            status, headers, body = get(route, "*")
            assert status == 200 and body
            assert headers["Cache-Control"] == "no-store" and "ETag" not in headers
    finally:
        session.mark_sent()
        session.close()
