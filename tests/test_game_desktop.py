"""Exercise the two local HTTP servers with inert forms and no external calls."""

import json
import os
import re
import sys
import threading
import unittest
from http.client import HTTPConnection
from pathlib import Path
from queue import Queue
from unittest.mock import patch
from urllib.parse import urlsplit

from rfproteina.disease import cli, game_desktop, ui


class DesktopTest(unittest.TestCase):
    def setUp(self) -> None:
        self.enterContext(patch.dict(os.environ, {"HUMAN_PANEL_CLIENT": ""}))

    def test_console_modes_preserve_arguments_and_skip_headless_or_external_clients(self) -> None:
        seen = []

        def capture(argv, *, panel, **kwargs):
            seen.append((argv, panel._embedded, panel._desktop is not None))
            return 0

        with (
            patch.object(cli, "start_log", return_value=None),
            patch.object(cli, "stop_log"),
            patch.object(cli, "_run", side_effect=capture),
            patch.object(game_desktop, "GameDesktop") as desktop,
        ):
            for args in ([], ["--ui", "--catalog", "two words"], ["--validate-output=sample"], ["--validate-o", "a"]):
                with patch.object(sys, "argv", ["human", *args]):
                    self.assertEqual(cli.main(), 0)
                self.assertEqual(seen[-1], (args, True, True))
            self.assertEqual(desktop.return_value.close.call_count, 4)
            for client, args in (("cell", []), ("standalone", ["--ui"]), ("", ["--help"]), ("", ["--catalog", "a"])):
                with patch.dict(os.environ, {"HUMAN_PANEL_CLIENT": client}), patch.object(sys, "argv", ["human", *args]):
                    self.assertEqual(cli.main(), 0)
                self.assertEqual(seen[-1], (args, False, False))
            with patch.object(sys, "argv", ["human", "--ui", "--panel-embed"]):
                self.assertEqual(cli.main(), 0)
            self.assertEqual(seen[-1], (["--ui"], True, False))
            self.assertEqual(desktop.call_count, 4)

    def test_attached_window_posts_once_rejects_stale_close_and_cancels_without_submitting(self) -> None:
        desktop = game_desktop.GameDesktop()
        self.addCleanup(desktop.close)
        opened = Queue()
        session = ui.BrowserSession(opener=opened.put, desktop=desktop)
        self.addCleanup(session.close)
        self.addCleanup(session.mark_sent)
        answers = []
        closed = threading.Event()

        def two_pages():
            answers.append(session.exchange(ui._page("First", '<input name="example">', "Next")))
            try:
                answers.append(session.exchange(ui._page("Second", "", "Finish"), step=1))
            except ui.DesktopClosedError:
                closed.set()

        worker = threading.Thread(target=two_pages, daemon=True)
        worker.start()
        page = urlsplit(opened.get(timeout=5))
        self.assertEqual((page.hostname, page.fragment), ("127.0.0.1", "disease"))
        origin = f"http://{page.netloc}"

        def request(path, body=None, *, api=True, expected=200):
            connection = HTTPConnection(page.hostname, page.port, timeout=5)
            try:
                headers = {"Origin": origin, "X-Game-UI": "1"}
                if api:
                    headers["Content-Type"] = "application/json"
                else:
                    headers["Content-Type"] = "application/x-www-form-urlencoded"
                connection.request("GET" if body is None else "POST", path, body, headers)
                reply = connection.getresponse()
                self.assertEqual(reply.status, expected)
                data = reply.read()
                if expected == 303:
                    return reply.getheader("Location")
                return json.loads(data) if api else data.decode()
            finally:
                connection.close()

        self.assertIn("data-attached-workflow", request("/", api=False))
        state = request("/api/workflow", "{}")
        self.assertTrue(state["attached"])
        self.assertEqual(state, request("/api/workflow", "{}"))
        token = state["session"]
        prefix = f"/workflow/live/{token}/"
        self.assertEqual(request(state["url"] + "?session=" + token, api=False, expected=303), prefix + "step/0")
        first = request(prefix + "step/0", api=False)
        self.assertIn(f'action="{prefix}"', first)
        revision, = re.findall(r'name="__workflow_revision" value="(\d+)"', first)
        destination = request(prefix, f"__workflow_revision={revision}&example=draft", api=False, expected=303)
        self.assertEqual(destination, prefix + "step/1")
        self.assertIn("Second", request(destination, api=False))
        request("/api/workflow/stop", '{"session":"expired"}', expected=409)
        self.assertFalse(closed.is_set())
        stopped = request("/api/workflow/stop", json.dumps({"session": token}))
        self.assertFalse(stopped["running"])
        worker.join(timeout=3)
        self.assertTrue(closed.is_set())
        self.assertEqual(answers, [{"example": ["draft"]}])
        request("/api/workflow", "{}", expected=503)

    def test_closing_results_preserves_the_command_exit_status(self) -> None:
        with (
            patch.object(cli, "start_log", return_value=None),
            patch.object(cli, "stop_log"),
            patch.object(cli, "_run", return_value=7),
            patch.object(ui.OptionPanel, "browser_open", return_value=True),
            patch.object(ui.OptionPanel, "finish_choice", side_effect=ui.DesktopClosedError),
            patch.object(game_desktop, "GameDesktop"),
            patch.object(sys, "argv", ["human", "--ui"]),
        ):
            self.assertEqual(cli.main(), 7)

    def test_missing_editor_keeps_the_compatibility_form_available(self) -> None:
        with patch.object(game_desktop, "_load_server") as module:
            module.return_value.STATIC = {"/editor.js": (Path("missing-editor.js"), "application/javascript")}
            self.assertIsNone(game_desktop.desktop_for_command(["--ui"]))
        module.return_value.GameServer.assert_not_called()
